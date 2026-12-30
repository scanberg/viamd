#include "camera_utils.h"
#include <core/md_common.h>
#include <core/md_vec_math.h>
#include <md_camera.h>

#include <math.h>

static md_float4_t projection_extents(float fov_y, int width, int height, float texel_offset_x, float texel_offset_y) {
    const float aspect_ratio = (float)width / (float)height;
    const float half_h = tanf(fov_y * 0.5f);
    const float half_w = aspect_ratio * half_h;
    const float texel_size_x = half_w / (float)(0.5f * width);
    const float texel_size_y = half_h / (float)(0.5f * height);
    const float jitter_x = texel_size_x * texel_offset_x;
    const float jitter_y = texel_size_y * texel_offset_y;

    // xy = frustum extents at distance 1, zw = jitter at distance 1
    return {half_w, half_h, jitter_x, jitter_y};
}

md_float4x4_t camera_view_to_world_matrix(const ViewTransform& transform) {
    md_float4x4_t M = md_float4x4_from_quat(transform.orientation);
    M.col[3] = md_float4_from_float3(transform.position, 1);
    return M;
}

md_float4x4_t camera_world_to_view_matrix(const ViewTransform& transform) {
    const md_float4x4_t R = md_float4x4_from_quat(md_quat_conj(transform.orientation));
    const md_float4x4_t T = md_float4x4_translate(-transform.position.x, -transform.position.y, -transform.position.z);
    return R * T;
}

md_float4x4_t camera_view_to_clip_matrix_persp(const Camera& camera, float aspect_ratio) {
    return md_float4x4_persp(camera.fov_y, aspect_ratio, camera.near_plane, camera.far_plane);
}

md_float4x4_t camera_clip_to_view_matrix_persp(const Camera& camera, float aspect_ratio) {
    return md_float4x4_persp_inv(camera.fov_y, aspect_ratio, camera.near_plane, camera.far_plane);
}

md_float4x4_t camera_view_to_clip_matrix_persp(const Camera& camera, int width, int height, float texel_offset_x, float texel_offset_y) {
    const md_float4_t ext = projection_extents(camera.fov_y, width, height, texel_offset_x, texel_offset_y);

    const float cn = camera.near_plane;
    const float cf = camera.far_plane;
    const float xm = ext.z - ext.x;
    const float xp = ext.z + ext.x;
    const float ym = ext.w - ext.y;
    const float yp = ext.w + ext.y;

    return md_float4x4_frustum(xm * cn, xp * cn, ym * cn, yp * cn, cn, cf);
}

md_float4x4_t camera_clip_to_view_matrix_persp(const Camera& camera, int width, int height, float texel_offset_x, float texel_offset_y) {
    const md_float4_t ext = projection_extents(camera.fov_y, width, height, texel_offset_x, texel_offset_y);

    const float cn = camera.near_plane;
    const float cf = camera.far_plane;
    const float xm = ext.z - ext.x;
    const float xp = ext.z + ext.x;
    const float ym = ext.w - ext.y;
    const float yp = ext.w + ext.y;

    return md_float4x4_frustum_inv(xm * cn, xp * cn, ym * cn, yp * cn, cn, cf);
}

md_float4x4_t camera_view_to_clip_matrix_ortho(float l, float r, float b, float t) {
    return md_float4x4_ortho_2d(l, r, b, t);
}

md_float4x4_t camera_clip_to_view_matrix_ortho(float l, float r, float b, float t) {
    return md_float4x4_ortho_2d_inv(l, r, b, t);
}

md_float4x4_t camera_view_to_clip_matrix_ortho(float l, float r, float b, float t, float n, float f) {
    return md_float4x4_ortho(l, r, b, t, n, f);
}

md_float4x4_t camera_clip_to_view_matrix_ortho(float l, float r, float b, float t, float n, float f) {
    return md_float4x4_ortho_inv(l, r, b, t, n, f);
}

md_float4x4_t look_at(md_float3_t look_from, md_float3_t look_at, md_float3_t look_up) {
    const md_float3_t f = md_float3_normalize(look_at - look_from);
    const md_float3_t s = md_float3_normalize(md_float3_cross(f, look_up));
    const md_float3_t u = md_float3_cross(s, f);
	const md_float4x4_t M = {
            s.x, u.x, -f.x, 0.0f,
            s.y, u.y, -f.y, 0.0f,
            s.z, u.z, -f.z, 0.0f,
            -md_float3_dot(s, look_from), -md_float3_dot(u, look_from), md_float3_dot(f, look_from), 1.0f,
    };
    return M;
}

static inline float project_to_sphere(float r, md_float2_t v) {
    const float d = md_float2_length(v);
    if (d < r * 0.70710678118654752440f) {
        // On sphere
        return sqrtf(r * r - d * d);
    } else {
        // On hyperbola
        float t = r / 1.41421356237309504880f;
        return t * t / d;
    }
}

static inline md_quat_t trackball(md_float2_t prev_ndc, md_float2_t curr_ndc) {
    static const float TRACKBALLSIZE = 0.8f;
    if (md_float2_dot(curr_ndc - prev_ndc, curr_ndc - prev_ndc) == 0.f) return md_quat_t{1, 0, 0, 0};

    const md_float3_t p1 = md_float3_from_float2(prev_ndc, project_to_sphere(TRACKBALLSIZE, prev_ndc));
    const md_float3_t p2 = md_float3_from_float2(curr_ndc, project_to_sphere(TRACKBALLSIZE, curr_ndc));

    const md_float3_t axis = md_float3_normalize(md_float3_cross(p2, p1));
    float t = MD_CLAMP(md_float3_length(p1 - p2) / (2.0f * TRACKBALLSIZE), -1.f, 1.f);
    float angle = 2.f * asinf(t);

    return md_quat_axis_angle(axis, angle);
}

void camera_trackball(Camera* camera, md_float2_t prev_ndc, md_float2_t curr_ndc) {
    MD_ASSERT(camera);
    const md_quat_t q = trackball(prev_ndc, curr_ndc);
    camera->orientation = camera->orientation * q;
}

void camera_move(Camera* camera, md_float3_t t) {
    MD_ASSERT(camera);
    camera->position = camera->position + camera->orientation * t;
}

md_float3_t camera_get_look_at(const ViewTransform& transform) {
    return transform.position - transform.orientation * md_float3_t{0, 0, transform.distance};
}

md_float3_t camera_position_from_look_at(const md_float3_t& look_at, const md_quat_t& orientation, float distance) {
    return look_at + orientation * md_float3_t{0, 0, distance};
}

// high precision version
static inline md_float3_t highp_quat_vec3_mul(const md_quat_t& q, const md_float3_t& v) {
    double u[4] = {q.x, q.y, q.z, q.w};
    double t[3] = {
        2.0 * (u[1] * (double)v.z - (double)v.y * u[2]),
        2.0 * (u[2] * (double)v.x - (double)v.z * u[0]),
        2.0 * (u[0] * (double)v.y - (double)v.x * u[1]),
    };
    double res[3] = {
        v.x + t[0] * u[3] + (u[1] * t[2] - t[1] * u[2]),
        v.y + t[1] * u[3] + (u[2] * t[0] - t[2] * u[0]),
        v.z + t[2] * u[3] + (u[0] * t[1] - t[0] * u[1]),
    };
    return md_float3_set((float)res[0], (float)res[1], (float)res[2]);
}

// We want to interpolate along an arc which is formed by maintaining a distance to the look_at position and smoothly interpolating the orientation,
// We linearly interpolate a look_at position which is implicitly defined by position, orientation and distance
// There is some precision errors creeping into the posision because we transform back and forth to look at using the orientation
void camera_interpolate_look_at(md_float3_t* out_pos, md_quat_t* out_ori, float* out_dist, md_float3_t in_pos[2], md_quat_t in_ori[2], float in_dist[2], double t) {

    // This is to combat floating point inaccuracies when interpolating in this arc like fashion
    // If we are close enough, we just set it to that
    const double quat_epsilon = 1.0e-7;
    const double pos_epsilon = 1.0e-7;
    const double dist_epsilon = 1.0e-7;

    md_quat_t ori;
    md_float3_t pos;
    float dist;

    const float qd = md_quat_dot(in_ori[0], in_ori[1]);
    if (fabsf(qd) > 1.0 - quat_epsilon) {
        ori = in_ori[1];
    } else {
        // Due to the inherent rotational duality of quaternions we want to make sure we rotate along the shortest 'path'
        md_quat_t qa = qd < 0.0f ? md_quat_mul1(in_ori[0], -1.0f) : in_ori[0];
        md_quat_t qb = in_ori[1];
        ori = md_quat_normalize(md_quat_slerp(qa, qb, (float)t));
    }

    if (fabs((double)in_dist[0] - (double)in_dist[1]) < dist_epsilon) {
        dist = in_dist[1];
    } else {
        dist = (float)lerp(in_dist[0], in_dist[1], t);
    }

    double dx = in_pos[0].x - in_pos[1].x;
    double dy = in_pos[0].y - in_pos[1].y;
    double dz = in_pos[0].z - in_pos[1].z;
    double d2 = sqrt(dx*dx + dy*dy + dz*dz);
    if (d2 < pos_epsilon) {
        pos = in_pos[1];
    } else {
        md_float3_t l0 = in_pos[0] - highp_quat_vec3_mul(in_ori[0], md_float3_set(0, 0, in_dist[0]));
        md_float3_t l1 = in_pos[1] - highp_quat_vec3_mul(in_ori[1], md_float3_set(0, 0, in_dist[1]));
        md_float3_t look_at = {
            lerp(l0.x, l1.x, t),
            lerp(l0.y, l1.y, t),
            lerp(l0.z, l1.z, t),
        };
        pos = camera_position_from_look_at(look_at, ori, dist);
    }

    *out_pos = pos;
    *out_ori = ori;
    *out_dist = dist;
}

bool camera_controller_trackball(ViewTransform* transform, const TrackballControllerInput& input, const TrackballControllerParam& param, TrackballFlags flags) {
    MD_ASSERT(transform);

    const md_float2_t half_res = input.screen_size * 0.5f;
    const md_float2_t ndc_prev = (md_float2_t{input.mouse_coord_prev.x, input.screen_size.y - input.mouse_coord_prev.y} - half_res) / half_res;
    const md_float2_t ndc_curr = (md_float2_t{input.mouse_coord_curr.x, input.screen_size.y - input.mouse_coord_curr.y} - half_res) / half_res;
    const md_float2_t mouse_coord_delta = input.mouse_coord_curr - input.mouse_coord_prev;
    const bool mouse_move = mouse_coord_delta != md_float2_t{0, 0};

    if ((flags & TrackballFlags_RotateEnabled) && input.rotate_button && mouse_move) {
        const md_quat_t q = trackball(ndc_prev, ndc_curr);
        const md_float3_t look_at = camera_get_look_at(*transform);
        transform->orientation = md_quat_normalize(transform->orientation * q);
        transform->position = camera_position_from_look_at(look_at, transform->orientation, transform->distance);
        if (flags & TrackballFlags_RotateReturnsTrue) return true;
    } else if ((flags & TrackballFlags_PanEnabled) && input.pan_button && mouse_move) {
        const float aspect_ratio = input.screen_size.x / input.screen_size.y;
        const float scl = tanf(input.fov_y * 0.5f);
        const md_float2_t delta = (ndc_curr - ndc_prev) * md_float2_t{1, -1} * md_float2_t{aspect_ratio * scl, scl};
        const md_float3_t move = transform->orientation * md_float3_t{-delta.x, delta.y, 0} * powf(transform->distance * param.pan_scale, param.pan_exponent);
        transform->position = transform->position + move;
        if (flags & TrackballFlags_PanReturnsTrue) return true;
    } else if ((flags & TrackballFlags_DollyEnabled) && ((input.dolly_button && mouse_move) || input.dolly_delta != 0.f)) {
        float delta = -(input.mouse_coord_curr.y - input.mouse_coord_prev.y) * powf(transform->distance * param.dolly_drag_scale, param.dolly_drag_exponent);
        delta -= input.dolly_delta * powf(transform->distance * param.dolly_delta_scale, param.dolly_delta_exponent);
        const md_float3_t look_at = camera_get_look_at(*transform);
        transform->distance = MD_CLAMP(transform->distance + delta, param.min_distance, param.max_distance);
        transform->position = camera_position_from_look_at(look_at, transform->orientation, transform->distance);
        if (flags & TrackballFlags_DollyReturnsTrue) return true;
    }
    return false;
}

ViewTransform compute_optimal_view(const md_float3_t& center, const md_float3_t& half_ext, const md_float3x3_t& basis, float distance_scale) {
    const float len = MD_MAX(md_float3_length(half_ext * 0.5f), 5.0f);
    const float max_ext = MD_MAX(MD_MAX(half_ext.x, half_ext.y), half_ext.z);
    const float min_ext = MD_MIN(MD_MIN(half_ext.x, half_ext.y), half_ext.z);

	md_float3_t up  = md_float3_set(0, 0, 1);
    md_float3_t dir = md_float3_normalize(md_float3_set(0.6f, 0.5f, 1.0f));
    if (max_ext > 0.0f) {
        const float aniso_ext = max_ext / min_ext;

        // We want to align the view such that we the longest axis of the aabb align with the X-axis, the mid axis with the Y-axis
        int l[3] = { 0, 1, 2 };
        auto swap = [](int& a, int& b) { int t = a; a = b; b = t; };
        if (aniso_ext > 1.1f) {
            // The aabb is not uniform, so we sort the axes by length
            if (half_ext[l[0]] < half_ext[l[1]]) swap(l[0], l[1]);
            if (half_ext[l[1]] < half_ext[l[2]]) swap(l[1], l[2]);
            if (half_ext[l[0]] < half_ext[l[1]]) swap(l[0], l[1]);
            // Now the axes are sorted with respect to the length l[0] > l[1] > l[2]
        }

               up    = basis[l[1]];
        md_float3_t right = basis[l[0]];
        md_float3_t out   = basis[l[2]];
        dir = md_float3_normalize(right * dir.x + up * dir.y + out * dir.z);
    }

    const md_float3_t pos = center + dir * len * distance_scale;

    ViewTransform result = {
        .orientation = md_quat_from_float4x4(md_float4x4_look_at(pos, center, up)),
        .position = pos,
        .distance = md_float3_length(pos - center),
	};
    
    return result;
}

// The part of the way a step of dt goes: exactly exponential, so that n steps of dt / n go as far as one of dt (what is
// left after them, exp(-rate dt), whatever n); a long frame (a hitch) goes nearly all the way rather than past it
static double animate_interpolation_factor(double dt, double rate) {
    if (!(dt > 0.0) || !(rate > 0.0)) return 0.0;
    return 1.0 - exp(-rate * dt);
}

// Within these of the target, an animation is at the target: the exponential approach would go on in the last bits
// for ever, and a view that never stops moving is never still enough to keep (lazy rendering). Far below a pixel.
static const double SNAP_RELATIVE = 1.0e-5;     // of the position and the distance, relative to the distance
static const double SNAP_ANGLE    = 1.0e-5;     // of the orientation, in radians (a pixel is about 1e-4 at most)

void camera_animate(ViewTransform* current, const ViewTransform& target, double dt, double rate) {
    MD_ASSERT(current);

    double interpolation_factor = animate_interpolation_factor(dt, rate);

    md_float3_t pos[2] = {current->position, target.position};
    md_quat_t ori[2] = {current->orientation, target.orientation};
    float dist[2] = {current->distance, target.distance};
    camera_interpolate_look_at(&current->position, &current->orientation, &current->distance, pos, ori, dist, interpolation_factor);

    // At the target when within a fraction of a pixel of it. The angle between the orientations by the length of their
    // difference (about half the angle), which floats resolve where the dot product does not.
    const double scale = MD_MAX((double)target.distance, 1.0e-3);
    double d_pos = 0.0, dot = 0.0, d_ori_minus = 0.0, d_ori_plus = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double d = (double)current->position.elem[i] - (double)target.position.elem[i];
        d_pos += d * d;
    }
    for (int i = 0; i < 4; ++i) {
        const double a = current->orientation.elem[i], b = target.orientation.elem[i];
        dot += a * b;
        d_ori_minus += (a - b) * (a - b);
        d_ori_plus  += (a + b) * (a + b);
    }
    const double angle = 2.0 * sqrt(dot < 0.0 ? d_ori_plus : d_ori_minus);
    if (sqrt(d_pos) < SNAP_RELATIVE * scale && fabs((double)current->distance - (double)target.distance) < SNAP_RELATIVE * scale &&
        angle < SNAP_ANGLE) {
        *current = target;
    }
}

// The camera is mdlib's (md_camera.h); this is the view of the application
ViewTransform camera_compute_default_view(const md_float3_t* xyz, size_t num_atoms, const int32_t* indices, size_t count, const md_unitcell_t* cell, float fov_y, float aspect_ratio) {
    const md_camera_t camera = md_camera_default_view(xyz, num_atoms, indices, count, cell, fov_y, aspect_ratio);
    ViewTransform result;
    result.orientation = camera.orientation;
    result.position    = camera.position;
    result.distance    = camera.distance;
    return result;
}
