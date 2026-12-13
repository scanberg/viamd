#include <es_planes.h>
#include <plane_gizmo.h>

#include <viamd.h>
#include <gpu_volume.h>
#include <representation.h>

#include <imgui.h>
#include <imgui_internal.h>
#include <implot.h>

#include <math.h>
#include <float.h>
#include <core/md_vec_math.h>
#include <core/md_geom.h>

static inline md_float3_t transform_point(const md_float4x4_t& m, md_float3_t p) {
    const md_float4_t r = md_float4x4_mul_float4(m, md_float4_set(p.x, p.y, p.z, 1.0f));
    return md_float3_set(r.x, r.y, r.z);
}


bool es_volume_box(md_float4x4_t* box_to_world, const ElectronicStructureRepresentation& es) {
    if (!es.has_box) return false;
    *box_to_world = es.box_to_world;
    return true;
}

// The rectangle around where the plane cuts the box, with its first side along 'right' (as near as the plane allows);
// where the plane misses the box, a square about the box's middle, as wide as the box's widest side
static void slice_fit_box(ElectronicStructurePlane* p, const md_float4x4_t& box, md_float3_t right) {
    md_float3_t u, v;
    plane_frame(&u, &v, p->plane, right);
    md_float3_t poly[6];
    const int n = plane_box_polygon(poly, p->plane, box);
    float r[4] = {FLT_MAX, -FLT_MAX, FLT_MAX, -FLT_MAX};
    if (n >= 3) {
        for (int k = 0; k < n; ++k) {
            const float s = md_float3_dot(poly[k], u), t = md_float3_dot(poly[k], v);
            r[0] = MD_MIN(r[0], s); r[1] = MD_MAX(r[1], s);
            r[2] = MD_MIN(r[2], t); r[3] = MD_MAX(r[3], t);
        }
    } else {
        const md_float3_t c = plane_project(p->plane, transform_point(box, md_float3_set(0.5f, 0.5f, 0.5f)));
        float side = 0.0f;
        for (int k = 0; k < 3; ++k) side = MD_MAX(side, md_float3_length(md_float3_set(box.elem[k][0], box.elem[k][1], box.elem[k][2])));
        r[0] = md_float3_dot(c, u) - 0.5f * side; r[1] = r[0] + side;
        r[2] = md_float3_dot(c, v) - 0.5f * side; r[3] = r[2] + side;
    }
    // the plane's point nearest the origin, and from it along u and v to the rectangle's middle
    const md_float3_t on = md_float3_mul1(p->plane.normal, -p->plane.d);
    p->center = md_float3_add(on, md_float3_add(md_float3_mul1(u, 0.5f * (r[0] + r[1])), md_float3_mul1(v, 0.5f * (r[2] + r[3]))));
    p->axis = u;
    p->extent = md_float2_set(MD_MAX(0.5f * (r[1] - r[0]), 0.1f), MD_MAX(0.5f * (r[3] - r[2]), 0.1f));
}

void es_slices_conform(ElectronicStructureRepresentation* es) {
    md_float4x4_t box;
    const bool have_box = es_volume_box(&box, *es);
    for (int i = 0; i < es->slices.count && i < ES_MAX_PLANES; ++i) {
        ElectronicStructurePlane& p = es->slices.items[i];
        if (!(p.extent.x > 0.0f && p.extent.y > 0.0f)) {
            // by the box's first axis, not the view: as it was before slices had rectangles of their own
            if (have_box) slice_fit_box(&p, box, md_float3_set(box.elem[0][0], box.elem[0][1], box.elem[0][2]));
            continue;
        }
        // only what is off by more than rounding: a slice already on its plane is left exactly as it is (what the
        // scene's hash and its image's key are of)
        const float dist = plane_distance(p.plane, p.center);
        if (fabsf(dist) > 1.0e-5f) p.center = md_float3_sub(p.center, md_float3_mul1(p.plane.normal, dist));
        const float along = md_float3_dot(p.axis, p.plane.normal);
        const float len = md_float3_length(p.axis);
        if (fabsf(along) > 1.0e-5f || fabsf(len - 1.0f) > 1.0e-5f) {
            md_float3_t u, v;
            plane_frame(&u, &v, p.plane, p.axis);
            p.axis = u;
        }
    }
}

bool es_slice_frame(EsSliceFrame* f, const ElectronicStructurePlane& p) {
    if (!(p.extent.x > 0.0f && p.extent.y > 0.0f)) return false;
    // Which way the normal points is of no matter to the image (a slice's is turned to the camera as it is seen): one
    // of the two, so that turning it does not make the image again
    md_float3_t n = p.plane.normal;
    if (md_float3_dot(n, md_float3_set(0.5773f, 0.6172f, 0.5345f)) < 0.0f) n = md_float3_mul1(n, -1.0f);
    f->n = n;
    f->u = p.axis;
    f->v = md_float3_cross(n, p.axis);
    f->c = p.center;
    f->hu = p.extent.x;
    f->hv = p.extent.y;
    return true;
}

md_float4x4_t es_slice_rect_from_world(const EsSliceFrame& f) {
    // md_float4x4_t's elem[column][row]
    md_float4x4_t m = {};
    const md_float3_t ax[3] = {md_float3_mul1(f.u, 0.5f / f.hu), md_float3_mul1(f.v, 0.5f / f.hv), f.n};
    for (int r = 0; r < 3; ++r) {
        for (int k = 0; k < 3; ++k) m.elem[k][r] = ax[r].elem[k];
        m.elem[3][r] = -md_float3_dot(ax[r], f.c) + (r < 2 ? 0.5f : 0.0f);
    }
    m.elem[3][3] = 1.0f;
    return m;
}

void es_slice_image_grid(md_grid_t* grid, const EsSliceFrame& f, float spacing) {
    const int w = MD_CLAMP((int)ceilf(2.0f * f.hu / spacing), 1, GPU_PLANE_DIM);
    const int h = MD_CLAMP((int)ceilf(2.0f * f.hv / spacing), 1, GPU_PLANE_DIM);
    // the pixels' edges on the rectangle's: each axis its own spacing, near the one asked
    const float su = 2.0f * f.hu / (float)w, sv = 2.0f * f.hv / (float)h, sn = MD_MIN(su, sv);
    // Pixel centres on the plane: the one layer's centre (the kernels sample at voxel centres) a half spacing along n
    // from the corner
    const md_float3_t corner = md_float3_sub(md_float3_sub(md_float3_sub(f.c, md_float3_mul1(f.u, f.hu)), md_float3_mul1(f.v, f.hv)), md_float3_mul1(f.n, 0.5f * sn));
    const float to_bohr = (float)(1.0 / BOHR_TO_ANGSTROM);
    *grid = md_grid_t{};
    grid->orientation = md_float3x3_t{};
    for (int k = 0; k < 3; ++k) {
        grid->orientation.elem[0][k] = f.u.elem[k];
        grid->orientation.elem[1][k] = f.v.elem[k];
        grid->orientation.elem[2][k] = f.n.elem[k];
    }
    grid->origin  = md_float3_mul1(corner, to_bohr);
    grid->spacing = md_float3_set(su * to_bohr, sv * to_bohr, sn * to_bohr);
    grid->dim[0] = w;
    grid->dim[1] = h;
    grid->dim[2] = 1;
}

static bool faces_camera(const ApplicationState* state, const Plane& p);

int es_planes_add(ApplicationState* state, ElectronicStructureRepresentation* es, uint32_t rep_id) {
    md_float4x4_t box;
    ElectronicStructurePlaneSet& set = electronic_structure_planes(*es);
    if (set.count >= ES_MAX_PLANES || !es_volume_box(&box, *es)) return -1;
    const md_float3_t centre = transform_point(box, md_float3_set(0.5f, 0.5f, 0.5f));
    const md_float3_t forward = md_quat_mul_float3(state->view.camera.orientation, md_float3_set(0, 0, -1));
    const md_float3_t right = md_quat_mul_float3(state->view.camera.orientation, md_float3_set(1, 0, 0));
    const bool slice = es->display == ElectronicStructureDisplay::Planes;
    const int i = set.count++;
    // a cut facing away from the camera keeps the half behind it; a slice faces the camera, its rectangle around where
    // it cuts the box, square to the view
    ElectronicStructurePlane& p = set.items[i];
    p = ElectronicStructurePlane{};
    p.plane = plane_from_point_normal(centre, slice ? md_float3_mul1(forward, -1.0f) : forward);
    if (slice) {
        if (!faces_camera(state, p.plane)) plane_flip(&p.plane);
        slice_fit_box(&p, box, right);
    }
    state->representation.gizmo.rep_id = rep_id;
    state->representation.gizmo.plane = i;
    return i;
}

Plane es_plane_fit_selection(const ApplicationState* state, const Plane& plane, PlaneFitInfo* info, md_float3_t* out_centre) {
    const md_system_state_t& st = state->mold.state;
    const size_t count = md_bitmask_count(&state->selection.selection_mask);
    if (count == 0 || !st.xyz) {
        if (info) *info = PlaneFitInfo{};
        return plane;
    }
    md_temp_scope_t temp = md_temp_begin();
    md_float3_t* pts = (md_float3_t*)md_temp_alloc(temp, sizeof(md_float3_t) * count);
    size_t n = 0;
    md_bitset_iter_t it = md_bitmask_iter(&state->selection.selection_mask);
    while (md_bitset_iter_next(&it) && n < count) {
        if (it.idx < st.num_atoms) pts[n++] = st.xyz[it.idx];
    }
    if (n > 1 && md_unitcell_flags(&st.unitcell) != 0) {
        // across the boundary: each the image nearest to the first
        for (size_t i = 1; i < n; ++i) pts[i] = md_float3_sub(pts[i], pts[0]);
        md_geom_min_image((float*)(pts + 1), 0, n - 1, &st.unitcell);
        for (size_t i = 1; i < n; ++i) pts[i] = md_float3_add(pts[i], pts[0]);
    }
    const Plane fitted = plane_fit(plane, pts, n, info);
    if (out_centre && n > 0) {
        md_float3_t c = md_float3_zero();
        for (size_t i = 0; i < n; ++i) c = md_float3_add(c, pts[i]);
        *out_centre = md_float3_mul1(c, 1.0f / (float)n);
    }
    md_temp_end(temp);
    return fitted;
}

md_float4_t es_volume_plane(const ElectronicStructureRepresentation& es, const Plane& plane) {
    // n . (A p + t) + d = (A^T n) . p + (n . t + d), with p in the texture's unit cube
    const md_float4x4_t& m = es.box_to_world;
    const md_float3_t n = plane.normal;
    const md_float3_t c0 = md_float3_set(m.elem[0][0], m.elem[0][1], m.elem[0][2]);
    const md_float3_t c1 = md_float3_set(m.elem[1][0], m.elem[1][1], m.elem[1][2]);
    const md_float3_t c2 = md_float3_set(m.elem[2][0], m.elem[2][1], m.elem[2][2]);
    const md_float3_t t  = md_float3_set(m.elem[3][0], m.elem[3][1], m.elem[3][2]);
    return md_float4_set(md_float3_dot(c0, n), md_float3_dot(c1, n), md_float3_dot(c2, n), md_float3_dot(n, t) + plane.d);
}

md_float4_t es_slice_edge_color(const ApplicationState* state, uint32_t rep_id, int i, bool enabled) {
    const bool offscreen = !md_str_empty(state->screenshot.path_to_file) && state->screenshot.hide_gui;
    if (offscreen) return md_float4_set(0, 0, 0, 0);
    if (state->representation.gizmo.rep_id == rep_id && state->representation.gizmo.plane == i) return md_float4_set(0, 0, 0, 0);
    return enabled ? md_float4_set(1.0f, 1.0f, 1.0f, 0.85f) : md_float4_set(0.78f, 0.78f, 0.78f, 0.4f);
}

int es_volume_clip_planes(md_float4_t* out, const ElectronicStructureRepresentation& es) {
    int k = 0;
    for (int i = 0; i < es.cuts.count && i < ES_MAX_PLANES; ++i) {
        if (es.cuts.items[i].enabled) out[k++] = es_volume_plane(es, es.cuts.items[i].plane);
    }
    return k;
}

int es_volume_slices(md_float4_t* out_plane, float* out_opacity, md_float4x4_t* out_rect_from_model, const ElectronicStructureRepresentation& es) {
    const int count = MD_MIN(es.slices.count, ES_MAX_PLANES);
    for (int i = 0; i < count; ++i) {
        const ElectronicStructurePlane& p = es.slices.items[i];
        out_plane[i] = es_volume_plane(es, p.plane);
        EsSliceFrame f;
        if (es_slice_frame(&f, p)) {
            out_opacity[i] = p.enabled ? MD_CLAMP(p.opacity, 0.0f, 1.0f) : 0.0f;
            out_rect_from_model[i] = es_slice_rect_from_world(f) * es.box_to_world;
        } else {
            // no rectangle yet: nowhere
            out_opacity[i] = 0.0f;
            out_rect_from_model[i] = md_float4x4_t{};
            out_rect_from_model[i].elem[3][0] = -1.0f;
            out_rect_from_model[i].elem[3][1] = -1.0f;
            out_rect_from_model[i].elem[3][3] = 1.0f;
        }
    }
    return count;
}

// ---------------------------------------------------------------------------------------------------------------
// The gizmo
// ---------------------------------------------------------------------------------------------------------------

// The gizmo of the picked plane (plane_gizmo.h), at its anchor: a cut's, the middle of where it cuts its box (or where
// the last drag left it, while that is in the box); a slice's, the middle of its rectangle. It snaps (shift) to the
// representation's box: its faces' normals, and steps of its extent along the normal.

static PlaneGizmoDrag es_drag;

static inline uint64_t es_plane_id(uint32_t rep_id, int plane) { return ((uint64_t)rep_id << 32) | (uint32_t)plane; }

bool es_planes_dragging(uint32_t rep_id, int plane) {
    return plane_gizmo_dragging(es_drag, es_plane_id(rep_id, plane));
}

// Where the last drag left a cut's anchor, of this plane
static struct {
    uint32_t rep_id = 0;
    int      plane = -1;
    md_float3_t   point = {};
} gizmo_anchor;

void es_planes_remove(ApplicationState* state, Representation* rep, int i) {
    ElectronicStructureRepresentation& es = rep->electronic_structure;
    ElectronicStructurePlaneSet& set = electronic_structure_planes(es);
    if (i < 0 || i >= set.count) return;
    for (int k = i; k + 1 < set.count; ++k) set.items[k] = set.items[k + 1];
    set.items[set.count - 1] = ElectronicStructurePlane{};
    set.count -= 1;
    if (&set == &es.slices) {
        // its image with it: what is being evaluated into it first let finish
        ElectronicStructurePlaneImage& im = es.plane_images[i];
        bool any = false;
        for (Volume& v : im.img) {
            if (v.gpu) {
                gpu_volume_job_cancel(state, v.gpu);
                any = true;
            }
        }
        if (any) gpu_volume_jobs_drain(state);
#if MD_ENABLE_GPU
        for (Volume& v : im.img) gpu_volume_destroy(&v.gpu);
#endif
        for (int k = i; k + 1 < ES_MAX_PLANES; ++k) es.plane_images[k] = es.plane_images[k + 1];
        es.plane_images[ES_MAX_PLANES - 1] = ElectronicStructurePlaneImage{};
    }
    const uint32_t id = rep->node.id;
    auto& sel = state->representation.gizmo;
    if (sel.rep_id == id) {
        if (sel.plane == i) sel.plane = -1;
        else if (sel.plane > i) sel.plane -= 1;
    }
    if ((uint32_t)(es_drag.id >> 32) == id) es_drag.part = PlaneGizmoPart_None;
    if (gizmo_anchor.rep_id == id) {
        if (gizmo_anchor.plane == i) gizmo_anchor.plane = -1;
        else if (gizmo_anchor.plane > i) gizmo_anchor.plane -= 1;
    }
}

static inline bool project(ImVec2* out, const md_float4x4_t& world_to_clip, md_float3_t p, md_float2_t canvas_min, md_float2_t canvas_size) {
    const md_float4_t c = md_float4x4_mul_float4(world_to_clip, md_float4_set(p.x, p.y, p.z, 1.0f));
    if (c.w <= 1.0e-6f) return false;
    const float x = c.x / c.w, y = c.y / c.w;
    out->x = canvas_min.x + (x * 0.5f + 0.5f) * canvas_size.x;
    out->y = canvas_min.y + (1.0f - (y * 0.5f + 0.5f)) * canvas_size.y;
    return true;
}

static inline float segment_distance(ImVec2 p, ImVec2 a, ImVec2 b) {
    const ImVec2 ab = b - a, ap = p - a;
    const float l2 = ab.x * ab.x + ab.y * ab.y;
    const float t = l2 > 0.0f ? MD_CLAMP((ap.x * ab.x + ap.y * ab.y) / l2, 0.0f, 1.0f) : 0.0f;
    const ImVec2 d = ap - ab * t;
    return sqrtf(d.x * d.x + d.y * d.y);
}

// Which way p faces the camera: true when the camera is on the side its normal points to. In perspective, by where the
// camera is (the side of the plane it is on), so that it turns exactly as the plane is seen edge on; in orthographic,
// by the direction it looks along, as every point sees the plane alike. In the space the planes are in (the view
// matrix's world).
static bool faces_camera(const ApplicationState* state, const Plane& p) {
    const md_float4x4_t inv = md_float4x4_inverse(state->view.param.matrix.curr.view);
    if (state->view.mode == CameraMode::Orthographic) {
        const md_float4_t back = md_float4x4_mul_float4(inv, md_float4_set(0, 0, 1, 0));
        return md_float3_dot(p.normal, md_float3_set(back.x, back.y, back.z)) >= 0.0f;
    }
    const md_float4_t eye = md_float4x4_mul_float4(inv, md_float4_set(0, 0, 0, 1));
    return plane_distance(p, md_float3_set(eye.x, eye.y, eye.z)) >= 0.0f;
}

// The outlines es_planes_gizmo found this frame, as segments in the world, for es_planes_overlay; the gizmo's own
// parts are drawn by ImGui, over everything. Every cut's (they are not
// drawn otherwise), and the picked slice's: the others' edges are drawn with the slices (the volume rendering), behind
// what of them is in front.
struct OutlineSegment {
    md_float3_t a, b;
    ImU32  col, halo;
    float  width;      // points
};
static OutlineSegment outline_segs[256];
static int            outline_count = 0;

static Representation* gizmo_target(ApplicationState* state, uint32_t rep_id, int plane) {
    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
        Representation& rep = state->representation.reps[i];
        if (rep.node.id != rep_id) continue;
        const ElectronicStructureRepresentation& es = rep.electronic_structure;
        if (rep.type != RepresentationType::ElectronicStructure || !representation_shown(*state, rep) ||
            es.display == ElectronicStructureDisplay::Isosurface || plane < 0 || plane >= electronic_structure_planes(es).count) {
            return nullptr;
        }
        return &rep;
    }
    return nullptr;
}

// A slice's rectangle's corners, in order around it: (-u -v), (+u -v), (+u +v), (-u +v)
static void slice_corners(md_float3_t out[4], const ElectronicStructurePlane& p) {
    const md_float3_t u = md_float3_mul1(p.axis, p.extent.x);
    const md_float3_t v = md_float3_mul1(md_float3_cross(p.plane.normal, p.axis), p.extent.y);
    out[0] = md_float3_sub(md_float3_sub(p.center, u), v);
    out[1] = md_float3_sub(md_float3_add(p.center, u), v);
    out[2] = md_float3_add(md_float3_add(p.center, u), v);
    out[3] = md_float3_add(md_float3_sub(p.center, u), v);
}

static inline bool slice_has_rect(const ElectronicStructurePlane& p) { return p.extent.x > 0.0f && p.extent.y > 0.0f; }

bool es_planes_gizmo(ApplicationState* state, md_float2_t canvas_min, md_float2_t canvas_size) {
    const ImGuiIO& io = ImGui::GetIO();
    const md_float4x4_t& view = state->view.param.matrix.curr.view;
    const md_float4x4_t& proj = state->view.param.matrix.curr.proj_no_jitter;
    const md_float4x4_t world_to_clip = proj * view;
    const ImVec2 mouse = ImGui::GetMousePos();
    const bool canvas_hovered = ImGui::IsWindowHovered(ImGuiHoveredFlags_AllowWhenBlockedByActiveItem);
    // Something else has the mouse (the view being turned, a slider being dragged): what started first keeps it, so the
    // planes neither take it nor pick, though the mouse passes over them. ActiveId is that of the frame before here,
    // as the view's surface is submitted after this.
    const bool dragging = plane_gizmo_dragging(es_drag);
    const bool mouse_taken = ImGui::GetActiveID() != 0 && !dragging;

    // every slice with its rectangle, on its plane
    for (size_t r = 0; r < md_array_size(state->representation.reps); ++r) {
        Representation& rep = state->representation.reps[r];
        if (rep.type == RepresentationType::ElectronicStructure) es_slices_conform(&rep.electronic_structure);
    }

    auto& sel = state->representation.gizmo;
    Representation* target = gizmo_target(state, sel.rep_id, sel.plane);
    if (!target) {
        sel.plane = -1;
        es_drag.part = PlaneGizmoPart_None;
    }

    // Delete (backspace, as macOS calls it delete) removes the picked plane, where no text is being typed
    if (target && !dragging && !io.WantTextInput && ImGui::GetActiveID() == 0 &&
        (ImGui::IsKeyPressed(ImGuiKey_Delete, false) || ImGui::IsKeyPressed(ImGuiKey_Backspace, false))) {
        es_planes_remove(state, target, sel.plane);
        target = nullptr;
    }

    // The outlines, and the one the mouse is on
    outline_count = 0;
    uint32_t hover_rep = 0;
    int hover_plane = -1;
    float hover_dist = 6.0f;
    md_float3_t centre = md_float3_zero();
    bool centre_valid = false;
    for (size_t r = 0; r < md_array_size(state->representation.reps); ++r) {
        const Representation& rep = state->representation.reps[r];
        if (rep.type != RepresentationType::ElectronicStructure || !representation_shown(*state, rep) || !rep.type_is_valid) continue;
        const ElectronicStructureRepresentation& es = rep.electronic_structure;
        if (es.display == ElectronicStructureDisplay::Isosurface) continue;
        md_float4x4_t box;
        if (!es_volume_box(&box, es)) continue;
        const bool slices = es.display == ElectronicStructureDisplay::Planes;
        const ElectronicStructurePlaneSet& set = electronic_structure_planes(es);
        for (int i = 0; i < set.count; ++i) {
            const bool selected = target == &rep && sel.plane == i;
            // a slice's rectangle, a cut's polygon where it cuts the box
            md_float3_t poly[6];
            int n = 0;
            if (slices) {
                if (!slice_has_rect(set.items[i])) continue;
                slice_corners(poly, set.items[i]);
                n = 4;
            } else {
                n = plane_box_polygon(poly, set.items[i].plane, box);
            }
            if (n == 0) continue;
            if (selected) {
                if (slices) {
                    centre = set.items[i].center;
                } else {
                    for (int k = 0; k < n; ++k) centre = md_float3_add(centre, poly[k]);
                    centre = md_float3_mul1(centre, 1.0f / (float)n);
                }
                centre_valid = true;
            }
            ImVec2 sp[6];
            bool all = true;
            for (int k = 0; k < n; ++k) all &= project(&sp[k], world_to_clip, poly[k], canvas_min, canvas_size);
            if (!all) continue;
            if (!slices || selected) {
                const bool enabled = set.items[i].enabled;
                // a light line on a dark halo: seen over a light background and a dark one alike; hidden behind what
                // is in front of it (es_planes_overlay)
                const ImU32 col = selected ? IM_COL32(255, 200, 40, 255) : enabled ? IM_COL32(255, 255, 255, 220) : IM_COL32(200, 200, 200, 130);
                const ImU32 halo = enabled || selected ? IM_COL32(0, 0, 0, 110) : IM_COL32(0, 0, 0, 60);
                const float width = selected ? 2.0f : 1.5f;
                for (int k = 0; k < n && outline_count < (int)MD_COUNTOF(outline_segs); ++k) {
                    outline_segs[outline_count++] = OutlineSegment{poly[k], poly[(k + 1) % n], col, halo, width};
                }
            }
            for (int k = 0; k < n; ++k) {
                const float d = segment_distance(mouse, sp[k], sp[(k + 1) % n]);
                if (d < hover_dist) {
                    hover_dist = d;
                    hover_rep = rep.node.id;
                    hover_plane = i;
                }
            }
        }
    }

    bool capture = false;
    if (target && (centre_valid || dragging)) {
        ElectronicStructurePlane& item = electronic_structure_planes(target->electronic_structure).items[sel.plane];
        Plane& plane = item.plane;
        const bool slice = target->electronic_structure.display == ElectronicStructureDisplay::Planes;
        const uint64_t id = es_plane_id(sel.rep_id, sel.plane);
        const bool ours = plane_gizmo_dragging(es_drag, id);
        // A slice's normal is of no matter which way it points: it is turned to the camera, so that the arrow is
        // seen and taken hold of (not while it is dragged, which reads it)
        if (slice && !ours && !faces_camera(state, plane)) plane_flip(&plane);
        md_float3_t anchor = slice ? item.center : plane_project(plane, centre);
        md_float4x4_t box = md_float4x4_ident();
        const bool has_box = es_volume_box(&box, target->electronic_structure);
        if (!slice && !ours && gizmo_anchor.rep_id == sel.rep_id && gizmo_anchor.plane == sel.plane && has_box) {
            const md_float3_t p = plane_project(plane, gizmo_anchor.point);
            const md_float4_t u = md_float4x4_mul_float4(md_float4x4_inverse(box), md_float4_set(p.x, p.y, p.z, 1.0f));
            if (u.x >= 0.0f && u.x <= 1.0f && u.y >= 0.0f && u.y <= 1.0f && u.z >= 0.0f && u.z <= 1.0f) anchor = p;
        }
        PlaneGizmoCamera cam;
        cam.view = view;
        cam.proj = proj;
        cam.orthographic = state->view.mode == CameraMode::Orthographic;
        cam.canvas_min = canvas_min;
        cam.canvas_size = canvas_size;
        PlaneGizmoSnap snap;
        if (has_box) snap.box_to_world = box;
        else snap.step = 0.0f;
        PlaneGizmoRect rect = {&item.center, &item.axis, &item.extent};
        const PlaneGizmoResult r = plane_gizmo(&es_drag, id, cam, &plane, slice ? &rect : nullptr, anchor, snap, canvas_hovered && !mouse_taken);
        if (r.released && !slice) {
            gizmo_anchor.rep_id = sel.rep_id;
            gizmo_anchor.plane = sel.plane;
            gizmo_anchor.point = r.anchor;
        }
        if (r.moved && slice) es_slices_conform(&target->electronic_structure);
        capture = r.capture;
    }

    // A click on an outline picks its plane
    if (!capture && !mouse_taken && canvas_hovered && hover_plane >= 0) {
        ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
        if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
            sel.rep_id = hover_rep;
            sel.plane = hover_plane;
            es_drag.part = PlaneGizmoPart_None;
            capture = true;
        }
    }
    return capture;
}

// ---------------------------------------------------------------------------------------------------------------------
// The outlines drawn: over the image presented, in the main view's overlay, each segment of its width in points, the
// halos under the lines, hidden where the scene is in front of them. Not part of the scene: they change nothing in it,
// as the gizmo does not.

void es_planes_overlay(Overlay* o) {
    for (int pass = 0; pass < 2; ++pass) {
        for (int i = 0; i < outline_count; ++i) {
            const OutlineSegment& sg = outline_segs[i];
            OverlayItem it = {};
            it.shape  = OverlayShape::Segment;
            it.p[0]   = sg.a;
            it.p[1]   = sg.b;
            it.size   = 0.5f * (pass == 0 ? sg.width + 2.0f : sg.width) * o->px_per_point;
            it.color  = pass == 0 ? sg.halo : sg.col;
            it.pixels = true;
            it.depth  = true;
            overlay_add(o, it);
        }
    }
}
