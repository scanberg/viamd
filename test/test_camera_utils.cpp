#include "utest.h"

#include <gfx/camera_utils.h>
#include <gfx/camera.h>

#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>

/* camera_utils is where a sign or a transposition goes unnoticed for a long time: a projection that
 * is subtly wrong still renders something, and the picture only looks off at the extremes. So these
 * tests check the properties rather than the entries - a matrix and its stated inverse must compose
 * to the identity, and a point sent through a projection must come back.
 *
 * Every camera here is off-axis and off-origin. With an identity orientation at the origin most of
 * these compositions hold for the wrong reasons. */

static float max_abs_diff(md_float4x4_t A, md_float4x4_t B) {
    float m = 0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            const float d = fabsf(A.elem[i][j] - B.elem[i][j]);
            if (d > m) m = d;
        }
    return m;
}

static Camera test_camera(void) {
    Camera c;
    c.orientation = md_quat_normalize(md_quat_axis_angle(md_float3_normalize(md_float3_set(0.3f, 1.0f, -0.2f)), 0.7f));
    c.position    = md_float3_set(2.5f, -1.25f, 8.0f);
    c.distance    = 12.0f;
    c.near_plane  = 0.5f;
    c.far_plane   = 250.0f;
    c.fov_y       = 1.0471975512f;   /* 60 degrees */
    return c;
}

UTEST(viamd_camera, view_and_world_transforms_are_inverses) {
    const Camera c = test_camera();

    const md_float4x4_t w2v = camera_world_to_view_matrix(c);
    const md_float4x4_t v2w = camera_view_to_world_matrix(c);

    EXPECT_LT(max_abs_diff(md_float4x4_mul(w2v, v2w), md_float4x4_ident()), 1.0e-4f);
    EXPECT_LT(max_abs_diff(md_float4x4_mul(v2w, w2v), md_float4x4_ident()), 1.0e-4f);

    /* The camera sits at the origin of its own view space. */
    const md_float4_t eye = md_float4x4_mul_float4(w2v, md_float4_set(c.position.x, c.position.y, c.position.z, 1.0f));
    EXPECT_NEAR(0.0f, eye.x, 1.0e-4f);
    EXPECT_NEAR(0.0f, eye.y, 1.0e-4f);
    EXPECT_NEAR(0.0f, eye.z, 1.0e-4f);
}

UTEST(viamd_camera, perspective_clip_and_view_are_inverses) {
    const Camera c = test_camera();
    const float aspect = 16.0f / 9.0f;

    const md_float4x4_t v2c = camera_view_to_clip_matrix_persp(c, aspect);
    const md_float4x4_t c2v = camera_clip_to_view_matrix_persp(c, aspect);

    EXPECT_LT(max_abs_diff(md_float4x4_mul(v2c, c2v), md_float4x4_ident()), 1.0e-4f);
    EXPECT_LT(max_abs_diff(md_float4x4_mul(c2v, v2c), md_float4x4_ident()), 1.0e-4f);
}

UTEST(viamd_camera, perspective_maps_the_clip_planes_to_the_depth_range) {
    const Camera c = test_camera();
    const md_float4x4_t v2c = camera_view_to_clip_matrix_persp(c, 1.0f);

    /* Looking down -z in view space. The near plane lands at one end of the depth range and the far
     * plane at the other. The span is what identifies the convention: 2 is OpenGL's [-1,1] clip
     * space, 1 would be the [0,1] that D3D and Vulkan use. mdlib's md_float4x4_persp builds the GL form and
     * viamd's shaders read it back that way, so the two have to keep agreeing. */
    const md_float4_t n = md_float4x4_mul_float4(v2c, md_float4_set(0, 0, -c.near_plane, 1.0f));
    const md_float4_t f = md_float4x4_mul_float4(v2c, md_float4_set(0, 0, -c.far_plane,  1.0f));

    ASSERT_GT(fabsf(n.w), 1.0e-6f);
    ASSERT_GT(fabsf(f.w), 1.0e-6f);
    const float zn = n.z / n.w;
    const float zf = f.z / f.w;

    EXPECT_TRUE(isfinite(zn));
    EXPECT_TRUE(isfinite(zf));
    EXPECT_NEAR(2.0f, fabsf(zf - zn), 1.0e-3f);   /* [-1,1], not [0,1] */
    EXPECT_NEAR(1.0f, fabsf(zn), 1.0e-3f);
    EXPECT_NEAR(1.0f, fabsf(zf), 1.0e-3f);

    /* A point on the axis stays on the axis. */
    EXPECT_NEAR(0.0f, n.x / n.w, 1.0e-5f);
    EXPECT_NEAR(0.0f, n.y / n.w, 1.0e-5f);
}

UTEST(viamd_camera, perspective_by_aspect_and_by_resolution_agree) {
    const Camera c = test_camera();

    /* Two spellings of the same projection: one takes an aspect ratio, the other a pixel size with
     * a jitter offset. With no jitter they have to produce the same matrix, or temporal
     * antialiasing silently renders a different frustum from everything else. */
    const md_float4x4_t by_aspect = camera_view_to_clip_matrix_persp(c, 1920.0f / 1080.0f);
    const md_float4x4_t by_size   = camera_view_to_clip_matrix_persp(c, 1920, 1080, 0.0f, 0.0f);

    EXPECT_LT(max_abs_diff(by_aspect, by_size), 1.0e-5f);
}

UTEST(viamd_camera, orthographic_clip_and_view_are_inverses) {
    /* Deliberately asymmetric bounds - a symmetric box hides a swapped pair. */
    const float l = -3.0f, r = 5.0f, b = -1.5f, t = 4.5f;

    {
        const md_float4x4_t v2c = camera_view_to_clip_matrix_ortho(l, r, b, t);
        const md_float4x4_t c2v = camera_clip_to_view_matrix_ortho(l, r, b, t);
        EXPECT_LT(max_abs_diff(md_float4x4_mul(v2c, c2v), md_float4x4_ident()), 1.0e-5f);
        EXPECT_LT(max_abs_diff(md_float4x4_mul(c2v, v2c), md_float4x4_ident()), 1.0e-5f);
    }
    {
        const md_float4x4_t v2c = camera_view_to_clip_matrix_ortho(l, r, b, t, 0.25f, 100.0f);
        const md_float4x4_t c2v = camera_clip_to_view_matrix_ortho(l, r, b, t, 0.25f, 100.0f);
        EXPECT_LT(max_abs_diff(md_float4x4_mul(v2c, c2v), md_float4x4_ident()), 1.0e-5f);
        EXPECT_LT(max_abs_diff(md_float4x4_mul(c2v, v2c), md_float4x4_ident()), 1.0e-5f);
    }
}

UTEST(viamd_camera, orthographic_corners_map_to_the_clip_cube) {
    const float l = -3.0f, r = 5.0f, b = -1.5f, t = 4.5f;
    const md_float4x4_t v2c = camera_view_to_clip_matrix_ortho(l, r, b, t);

    const md_float4_t lo = md_float4x4_mul_float4(v2c, md_float4_set(l, b, 0, 1));
    const md_float4_t hi = md_float4x4_mul_float4(v2c, md_float4_set(r, t, 0, 1));

    EXPECT_NEAR(-1.0f, lo.x, 1.0e-5f);
    EXPECT_NEAR(-1.0f, lo.y, 1.0e-5f);
    EXPECT_NEAR( 1.0f, hi.x, 1.0e-5f);
    EXPECT_NEAR( 1.0f, hi.y, 1.0e-5f);
}

UTEST(viamd_camera, look_at_and_position_are_inverses) {
    const Camera c = test_camera();

    /* The camera is described by a position plus a distance to what it orbits; the look-at point is
     * derived from those, and the position is derivable back from it. Trackball navigation leans on
     * that round trip every frame. */
    const md_float3_t look_at = camera_get_look_at(c);
    const md_float3_t pos     = camera_position_from_look_at(look_at, c.orientation, c.distance);

    EXPECT_NEAR(c.position.x, pos.x, 1.0e-3f);
    EXPECT_NEAR(c.position.y, pos.y, 1.0e-3f);
    EXPECT_NEAR(c.position.z, pos.z, 1.0e-3f);

    /* And the look-at point really is 'distance' away. */
    EXPECT_NEAR(c.distance, md_float3_length(md_float3_sub(look_at, c.position)), 1.0e-3f);
}

UTEST(viamd_camera, interpolation_reproduces_its_endpoints) {
    const Camera a = test_camera();
    Camera b = test_camera();
    b.position    = md_float3_set(-4.0f, 6.0f, 1.0f);
    b.distance    = 30.0f;
    b.orientation = md_quat_normalize(md_quat_axis_angle(md_float3_set(0, 1, 0), 2.1f));

    md_float3_t in_pos[2] = { a.position,    b.position };
    md_quat_t in_ori[2] = { a.orientation, b.orientation };
    float  in_dst[2] = { a.distance,    b.distance };

    md_float3_t pos; md_quat_t ori; float dst;

    camera_interpolate_look_at(&pos, &ori, &dst, in_pos, in_ori, in_dst, 0.0);
    EXPECT_NEAR(a.position.x, pos.x, 1.0e-4f);
    EXPECT_NEAR(a.distance,   dst,   1.0e-4f);

    camera_interpolate_look_at(&pos, &ori, &dst, in_pos, in_ori, in_dst, 1.0);
    EXPECT_NEAR(b.position.x, pos.x, 1.0e-4f);
    EXPECT_NEAR(b.distance,   dst,   1.0e-4f);

    /* Halfway stays between the two, and the orientation stays a unit quaternion - a normalisation
     * dropped from the blend shows up as a slowly growing scale in the view matrix. */
    camera_interpolate_look_at(&pos, &ori, &dst, in_pos, in_ori, in_dst, 0.5);
    EXPECT_GT(dst, a.distance);
    EXPECT_LT(dst, b.distance);
    const float len = sqrtf(ori.x*ori.x + ori.y*ori.y + ori.z*ori.z + ori.w*ori.w);
    EXPECT_NEAR(1.0f, len, 1.0e-4f);
}

/* Default view. These pin the behaviour rather than the numbers: what is up, what faces the viewer, and
 * that everything fits. Synthetic systems, deterministic (a fixed LCG, not rand()). */

struct DvSys {
    md_float3_t xyz[4096];
    size_t n = 0;
    void add(md_float3_t p) { xyz[n++] = p; }
};

static float dv_rand(uint32_t* s) { *s = *s * 1664525u + 1013904223u; return (float)(*s >> 8) / 16777216.0f; }

static md_float3_t dv_view_dir(const ViewTransform& v) { return md_quat_mul_float3(v.orientation, md_float3_set(0, 0, 1)); }
static md_float3_t dv_view_up (const ViewTransform& v) { return md_quat_mul_float3(v.orientation, md_float3_set(0, 1, 0)); }

static bool dv_all_in_view(const DvSys& s, const ViewTransform& v, float fov_y) {
    const md_float4x4_t V = camera_world_to_view_matrix(v);
    const float t = tanf(fov_y * 0.5f);
    for (size_t i = 0; i < s.n; ++i) {
        const md_float4_t p = md_float4x4_mul_float4(V, md_float4_from_float3(s.xyz[i], 1.0f));
        if (p.z >= 0.0f) return false;
        if (fabsf(p.x) > t * -p.z || fabsf(p.y) > t * -p.z) return false;
    }
    return true;
}

UTEST(viamd_camera, default_view_of_a_filled_box_is_the_world_view) {
    static DvSys s; s.n = 0;
    uint32_t seed = 1;
    for (int i = 0; i < 4000; ++i) s.add(md_float3_set(60 * dv_rand(&seed), 60 * dv_rand(&seed), 60 * dv_rand(&seed)));
    md_float3x3_t A = {};
    A.elem[0][0] = A.elem[1][1] = A.elem[2][2] = 60.0f;
    const float fov = 0.785f;
    const ViewTransform v = camera_compute_default_view(s.xyz, s.n, NULL, s.n, &A, fov);
    const md_float3_t b = dv_view_dir(v);   /* towards the camera */
    const md_float3_t u = dv_view_up(v);
    EXPECT_GT(u.z, 0.9f);              /* Z up */
    EXPECT_GT(b.x, 0.8f);              /* X towards the viewer... */
    EXPECT_GT(b.y, 0.0f);              /* ...and to the left: the camera is swung towards +Y */
    EXPECT_GT(b.z, 0.0f);              /* seen a little from above */
    EXPECT_TRUE(dv_all_in_view(s, v, fov));
}

UTEST(viamd_camera, default_view_of_a_membrane_without_a_cell_keeps_its_normal_up) {
    /* A bilayer-sized slab whose normal is 10 degrees off Z: snapped to Z, seen from the side */
    static DvSys s; s.n = 0;
    uint32_t seed = 2;
    const float c = cosf(0.1745f), sn = sinf(0.1745f);
    for (int i = 0; i < 4000; ++i) {
        const float px = 80 * dv_rand(&seed), py = 80 * dv_rand(&seed) - 40, pz = 40 * dv_rand(&seed) - 20;
        s.add(md_float3_set(px, c * py - sn * pz, sn * py + c * pz));
    }
    const ViewTransform v = camera_compute_default_view(s.xyz, s.n, NULL, s.n, NULL, 0.785f);
    EXPECT_GT(dv_view_up(v).z, 0.9f);
    EXPECT_LT(fabsf(dv_view_dir(v).z), 0.5f);
}

UTEST(viamd_camera, default_view_of_a_planar_molecule_is_face_on) {
    /* Benzene, in an arbitrary orientation */
    static DvSys s; s.n = 0;
    const md_float3_t n  = md_float3_normalize(md_float3_set(0.3f, -0.5f, 0.8f));
    const md_float3_t e1 = md_float3_normalize(md_float3_cross(n, md_float3_set(1, 0, 0)));
    const md_float3_t e2 = md_float3_cross(n, e1);
    for (int k = 0; k < 6; ++k) {
        const float a = k * 1.0471976f;
        s.add(md_float3_add(md_float3_mul1(e1, 1.39f * cosf(a)), md_float3_mul1(e2, 1.39f * sinf(a))));
        s.add(md_float3_add(md_float3_mul1(e1, 2.47f * cosf(a)), md_float3_mul1(e2, 2.47f * sinf(a))));
    }
    const ViewTransform v = camera_compute_default_view(s.xyz, s.n, NULL, s.n, NULL, 0.785f);
    EXPECT_GT(fabsf(md_float3_dot(dv_view_dir(v), n)), 0.99f);
}

UTEST(viamd_camera, default_view_does_not_look_down_a_bond) {
    /* Staggered ethane: looking down C-C hides one carbon behind the other */
    static DvSys s; s.n = 0;
    const md_float3_t ax = md_float3_normalize(md_float3_set(0.6f, 0.2f, -0.7f));
    const md_float3_t e1 = md_float3_normalize(md_float3_cross(ax, md_float3_set(0, 1, 0)));
    const md_float3_t e2 = md_float3_cross(ax, e1);
    for (int c = 0; c < 2; ++c) {
        const float h = c ? 0.765f : -0.765f;
        s.add(md_float3_mul1(ax, h));
        for (int k = 0; k < 3; ++k) {
            const float a = k * 2.0943951f + (c ? 1.0471976f : 0.0f);
            s.add(md_float3_add(md_float3_mul1(ax, h + (c ? 0.36f : -0.36f)), md_float3_add(md_float3_mul1(e1, 1.03f * cosf(a)), md_float3_mul1(e2, 1.03f * sinf(a)))));
        }
    }
    const ViewTransform v = camera_compute_default_view(s.xyz, s.n, NULL, s.n, NULL, 0.785f);
    EXPECT_LT(fabsf(md_float3_dot(dv_view_dir(v), ax)), 0.8f);
}

UTEST(viamd_camera, default_view_is_independent_of_the_structure_sign) {
    /* The same elongated structure mirrored through its center must not flip the view upside down */
    static DvSys s; s.n = 0;
    static DvSys m; m.n = 0;
    uint32_t seed = 3;
    for (int i = 0; i < 2000; ++i) {
        const md_float3_t p = md_float3_set(40 * (dv_rand(&seed) - 0.5f), 20 * (dv_rand(&seed) - 0.5f), 10 * (dv_rand(&seed) - 0.5f));
        s.add(p);
        m.add(md_float3_mul1(p, -1.0f));
    }
    const ViewTransform a = camera_compute_default_view(s.xyz, s.n, NULL, s.n, NULL, 0.785f);
    const ViewTransform b = camera_compute_default_view(m.xyz, m.n, NULL, m.n, NULL, 0.785f);
    EXPECT_GT(md_float3_dot(dv_view_up(a), dv_view_up(b)), 0.99f);
    EXPECT_GT(md_float3_dot(dv_view_dir(a), dv_view_dir(b)), 0.99f);
}

/* Framing in a view of an aspect: in the largest square in its middle, whichever way the view is longer - a wide
 * view, and a tall one (the view narrowed by windows docked beside it). */

static md_float2_t dv_project(const ViewTransform& v, const md_float4x4_t& P, md_float3_t x) {
    const md_float4_t p = md_float4x4_mul_float4(P * camera_world_to_view_matrix(v), md_float4_from_float3(x, 1.0f));
    return md_float2_set(p.x / p.w, p.y / p.w);
}

UTEST(viamd_camera, default_view_fits_in_a_view_of_its_aspect) {
    static DvSys s; s.n = 0;
    uint32_t seed = 4;
    for (int i = 0; i < 2000; ++i) {
        s.add(md_float3_set(60 * (dv_rand(&seed) - 0.5f), 25 * (dv_rand(&seed) - 0.5f), 25 * (dv_rand(&seed) - 0.5f)));
    }
    const float fov = 0.785f;
    const float aspects[2] = {16.0f / 9.0f, 0.4f};
    for (float aspect : aspects) {
        const md_float4x4_t P = md_float4x4_persp(fov, aspect, 1.0f, 10000.0f);
        const ViewTransform v = camera_compute_default_view(s.xyz, s.n, NULL, s.n, NULL, fov, aspect);
        md_float2_t lo = md_float2_set( FLT_MAX,  FLT_MAX);
        md_float2_t hi = md_float2_set(-FLT_MAX, -FLT_MAX);
        for (size_t i = 0; i < s.n; ++i) {
            const md_float2_t p = dv_project(v, P, s.xyz[i]);
            lo = md_float2_set(fminf(lo.x, p.x), fminf(lo.y, p.y));
            hi = md_float2_set(fmaxf(hi.x, p.x), fmaxf(hi.y, p.y));
        }
        /* The largest square in the middle of the view, in its normalized device coordinates */
        const float sx = fminf(1.0f, 1.0f / aspect), sy = fminf(1.0f, aspect);
        EXPECT_GE(lo.x, -sx);
        EXPECT_GE(lo.y, -sy);
        EXPECT_LE(hi.x,  sx);
        EXPECT_LE(hi.y,  sy);
        /* In the middle of it, and not lost in it */
        const md_float2_t mid = (lo + hi) * 0.5f;
        EXPECT_LT(fabsf(mid.x), 0.1f);
        EXPECT_LT(fabsf(mid.y), 0.1f);
        EXPECT_GT(fmaxf((hi.x - lo.x) / (2.0f * sx), (hi.y - lo.y) / (2.0f * sy)), 0.5f);
    }
}

// An animated view goes as far in a given time at any frame rate: a third of a second at 30 frames a second and at 240
// leaves it at the same place, distance and orientation, and what is left of the way is exp(-rate t) of it
UTEST(viamd_camera, animation_is_independent_of_the_frame_rate) {
    ViewTransform start = {};
    start.position = md_float3_set(0.0f, 0.0f, 50.0f);
    start.orientation = md_quat_ident();
    start.distance = 50.0f;
    ViewTransform target = {};
    target.position = md_float3_set(10.0f, -4.0f, 30.0f);
    target.orientation = md_quat_axis_angle(md_float3_normalize(md_float3_set(0.3f, 1.0f, 0.2f)), 1.2f);
    target.distance = 32.0f;
    const double T = 1.0 / 3.0;
    ViewTransform a = start, b = start;
    for (int i = 0; i < 10; ++i) camera_animate(&a, target, T / 10.0);
    for (int i = 0; i < 80; ++i) camera_animate(&b, target, T / 80.0);
    const double left = exp(-CAMERA_ANIMATE_RATE * T);
    EXPECT_NEAR(target.distance + (start.distance - target.distance) * left, a.distance, 1e-3);
    EXPECT_NEAR(a.distance, b.distance, 1e-3);
    for (int k = 0; k < 3; ++k) EXPECT_NEAR(a.position.elem[k], b.position.elem[k], 1e-3);
    EXPECT_GT(fabsf(md_quat_dot(a.orientation, b.orientation)), 1.0f - 1e-6f);
    // and not at the target yet, nor where it began
    EXPECT_GT(fabs(a.distance - target.distance), 1e-6);
    EXPECT_LT(fabs(a.distance - target.distance), fabs(start.distance - target.distance));
}

// q and -q are one orientation, and which of the two a target comes as says nothing: turned more than half way round by
// the mouse a view has w < 0, what is made from a matrix (a reset, an axis picked) never has. It turns the short way there
// for either, closer with every step
UTEST(viamd_camera, animation_turns_the_short_way_whatever_the_signs) {
    const md_float3_t axis = md_float3_normalize(md_float3_set(0.3f, 1.0f, 0.2f));
    for (int sign = -1; sign <= 1; sign += 2) {
        ViewTransform view = {};
        view.orientation = md_quat_axis_angle(axis, 1.0f);
        view.distance = 50.0f;
        view.position = view.orientation * md_float3_set(0.0f, 0.0f, view.distance);
        ViewTransform target = view;
        target.orientation = md_quat_mul1(md_quat_axis_angle(axis, 1.7f), (float)sign);
        target.position = target.orientation * md_float3_set(0.0f, 0.0f, target.distance);
        double left = 0.7;
        for (int i = 1; i <= 6; ++i) {
            camera_animate(&view, target, 1.0 / 60.0);
            const double angle = 2.0 * acos(MD_MIN(fabs((double)md_quat_dot(view.orientation, target.orientation)), 1.0));
            EXPECT_LT(angle, left);
            EXPECT_NEAR(0.7 * exp(-CAMERA_ANIMATE_RATE * i / 60.0), angle, 2e-3);
            left = angle;
        }
    }
}
