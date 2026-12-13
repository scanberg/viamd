#include <plane_gizmo.h>

#define IMGUI_DEFINE_MATH_OPERATORS
#include <imgui.h>
#include <imgui_internal.h>

#include <math.h>
#include <float.h>
#include <core/md_vec_math.h>

// ---------------------------------------------------------------------------------------------------------------
// The screen and the world

static inline ImVec2 iv(md_float2_t p) { return ImVec2(p.x, p.y); }
static inline md_float2_t fv(ImVec2 p) { return md_float2_set(p.x, p.y); }

bool plane_gizmo_project(md_float2_t* out, const PlaneGizmoCamera& cam, md_float3_t p) {
    const md_float4x4_t world_to_clip = cam.proj * cam.view;
    const md_float4_t c = md_float4x4_mul_float4(world_to_clip, md_float4_set(p.x, p.y, p.z, 1.0f));
    if (c.w <= 1.0e-6f) return false;
    const float x = c.x / c.w, y = c.y / c.w;
    out->x = cam.canvas_min.x + (x * 0.5f + 0.5f) * cam.canvas_size.x;
    out->y = cam.canvas_min.y + (1.0f - (y * 0.5f + 0.5f)) * cam.canvas_size.y;
    return true;
}

static inline bool project(ImVec2* out, const PlaneGizmoCamera& cam, md_float3_t p) {
    md_float2_t q;
    if (!plane_gizmo_project(&q, cam, p)) return false;
    *out = iv(q);
    return true;
}

static inline float segment_distance(ImVec2 p, ImVec2 a, ImVec2 b) {
    const ImVec2 ab = b - a, ap = p - a;
    const float l2 = ab.x * ab.x + ab.y * ab.y;
    const float t = l2 > 0.0f ? MD_CLAMP((ap.x * ab.x + ap.y * ab.y) / l2, 0.0f, 1.0f) : 0.0f;
    const ImVec2 d = ap - ab * t;
    return sqrtf(d.x * d.x + d.y * d.y);
}

float plane_gizmo_segment_distance(md_float2_t p, md_float2_t a, md_float2_t b) {
    return segment_distance(iv(p), iv(a), iv(b));
}

static inline float point_distance(ImVec2 a, ImVec2 b) {
    return sqrtf((a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y));
}

bool plane_gizmo_faces_camera(const PlaneGizmoCamera& cam, const Plane& p) {
    const md_float4x4_t inv = md_float4x4_inverse(cam.view);
    if (cam.orthographic) {
        const md_float4_t back = md_float4x4_mul_float4(inv, md_float4_set(0, 0, 1, 0));
        return md_float3_dot(p.normal, md_float3_set(back.x, back.y, back.z)) >= 0.0f;
    }
    const md_float4_t eye = md_float4x4_mul_float4(inv, md_float4_set(0, 0, 0, 1));
    return plane_distance(p, md_float3_set(eye.x, eye.y, eye.z)) >= 0.0f;
}

void plane_gizmo_mouse_ray(md_float3_t* origin, md_float3_t* dir, const PlaneGizmoCamera& cam, md_float2_t mouse) {
    const md_float4x4_t inv = md_float4x4_inverse(cam.proj * cam.view);
    const float x = (mouse.x - cam.canvas_min.x) / cam.canvas_size.x * 2.0f - 1.0f;
    const float y = 1.0f - (mouse.y - cam.canvas_min.y) / cam.canvas_size.y * 2.0f;
    md_float4_t a = md_float4x4_mul_float4(inv, md_float4_set(x, y, -1.0f, 1.0f));
    md_float4_t b = md_float4x4_mul_float4(inv, md_float4_set(x, y,  1.0f, 1.0f));
    const md_float3_t pa = md_float3_set(a.x / a.w, a.y / a.w, a.z / a.w);
    const md_float3_t pb = md_float3_set(b.x / b.w, b.y / b.w, b.z / b.w);
    *origin = pa;
    *dir = md_float3_normalize(md_float3_sub(pb, pa));
}

static inline void mouse_ray(md_float3_t* origin, md_float3_t* dir, const PlaneGizmoCamera& cam, ImVec2 mouse) {
    plane_gizmo_mouse_ray(origin, dir, cam, fv(mouse));
}

// Along the line c + t n (n unit), where the ray o + s r passes closest: false when the two are (nearly) parallel
static bool line_ray_closest(float* t, md_float3_t c, md_float3_t n, md_float3_t o, md_float3_t r) {
    const md_float3_t w = md_float3_sub(c, o);
    const float b = md_float3_dot(n, r);
    const float den = 1.0f - b * b;
    if (den < 1.0e-3f) return false;
    *t = (b * md_float3_dot(r, w) - md_float3_dot(n, w)) / den;
    return true;
}

// Where the ray o + s r (r unit) meets the plane ahead of o: false where it meets it at a grazing angle (within about
// 3 degrees: where it does, the point runs away as the mouse moves a pixel) or behind
static bool ray_plane(md_float3_t* out, const Plane& p, md_float3_t o, md_float3_t r) {
    const float b = md_float3_dot(p.normal, r);
    if (fabsf(b) < 0.05f) return false;
    const float s = -plane_distance(p, o) / b;
    if (s < 0.0f) return false;
    *out = md_float3_add(o, md_float3_mul1(r, s));
    return true;
}

// v turned about the unit axis by angle (Rodrigues)
static md_float3_t rotate_about(md_float3_t v, md_float3_t axis, float angle) {
    const float c = cosf(angle), s = sinf(angle);
    return md_float3_add(md_float3_add(md_float3_mul1(v, c), md_float3_mul1(md_float3_cross(axis, v), s)), md_float3_mul1(axis, md_float3_dot(axis, v) * (1.0f - c)));
}

// ---------------------------------------------------------------------------------------------------------------
// Snapping

// The box's edges (its axes, box_to_world's columns) and the normals of its faces across them: face k is spanned by
// the other two edges, so that a plane of normal f[k] is parallel to the layers of voxels along edge k
static void box_frame(md_float3_t edge[3], md_float3_t face[3], const md_float4x4_t& B) {
    for (int k = 0; k < 3; ++k) edge[k] = md_float3_set(B.col[k].x, B.col[k].y, B.col[k].z);
    for (int k = 0; k < 3; ++k) {
        const md_float3_t f = md_float3_cross(edge[(k + 1) % 3], edge[(k + 2) % 3]);
        const float l = md_float3_length(f);
        face[k] = l > 0.0f ? md_float3_mul1(f, 1.0f / l) : md_float3_zero();
        // pointing along its edge, not against it
        if (md_float3_dot(face[k], edge[k]) < 0.0f) face[k] = md_float3_mul1(face[k], -1.0f);
    }
}

md_float3_t plane_snap_normal(md_float3_t n, const PlaneGizmoSnap& snap) {
    md_float3_t edge[3], face[3];
    box_frame(edge, face, snap.box_to_world);
    int k = -1;
    float best = cosf(10.0f * 3.14159265f / 180.0f);
    for (int i = 0; i < 3; ++i) {
        const float c = fabsf(md_float3_dot(n, face[i]));
        if (c >= best) {
            best = c;
            k = i;
        }
    }
    if (k < 0) return n;
    return md_float3_dot(n, face[k]) < 0.0f ? md_float3_mul1(face[k], -1.0f) : face[k];
}

Plane plane_snap_slide(const Plane& p, const PlaneGizmoSnap& snap) {
    if (!(snap.step > 0.0f)) return p;
    const float f = plane_box_fraction(p, snap.box_to_world);
    if (f != f) return p;
    return plane_at_box_fraction(p.normal, roundf(f / snap.step) * snap.step, snap.box_to_world);
}

// ---------------------------------------------------------------------------------------------------------------
// The gizmo

// The handles of a slice's rectangle: its 4 corners, the middles of its 4 sides, and the knob that turns it
struct RectHandle {
    md_float3_t world;
    int    su, sv;
};

PlaneGizmoResult plane_gizmo(PlaneGizmoDrag* g, uint64_t id, const PlaneGizmoCamera& cam, Plane* plane_io, const PlaneGizmoRect* rect,
                             md_float3_t anchor_in, const PlaneGizmoSnap& snap, bool mouse_free) {
    PlaneGizmoResult res;
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const ImGuiIO& io = ImGui::GetIO();
    const ImVec2 mouse = ImGui::GetMousePos();
    Plane& plane = *plane_io;
    const bool slice = rect != nullptr;
    const bool has_rect = slice && rect->extent->x > 0.0f && rect->extent->y > 0.0f;
    bool dragging = g->part != PlaneGizmoPart_None;
    const bool ours = dragging && g->id == id;
    if (dragging && !ours) {
        g->part = PlaneGizmoPart_None;
        dragging = false;
    }
    const md_float3_t anchor = ours && !slice ? g->anchor : anchor_in;
    const md_float3_t n = plane.normal;
    const md_float4x4_t view_inv = md_float4x4_inverse(cam.view);
    const md_float3_t cam_right = md_float3_set(view_inv.col[0].x, view_inv.col[0].y, view_inv.col[0].z);
    const md_float3_t cam_up    = md_float3_set(view_inv.col[1].x, view_inv.col[1].y, view_inv.col[1].z);

    // its size on screen, and the normal's length in the world that makes the arrow as long as the ring's radius
    const float ring_radius = 64.0f;
    ImVec2 sc, sr;
    const bool visible = project(&sc, cam, anchor) && project(&sr, cam, md_float3_add(anchor, md_float3_normalize(cam_right)));
    const float px_per_unit = visible ? point_distance(sr, sc) : 0.0f;
    if (!visible || !(px_per_unit > 0.0f)) {
        if (ours) {
            // off screen while dragged: the drag ends with the button
            if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
                g->part = PlaneGizmoPart_None;
                res.released = true;
                res.anchor = g->anchor;
            }
            res.capture = true;
        }
        return res;
    }

    const float arrow_len = ring_radius / px_per_unit;
    ImVec2 tip;
    project(&tip, cam, md_float3_add(anchor, md_float3_mul1(n, arrow_len)));
    const float arrow_px = point_distance(tip, sc);
    const bool facing = plane_gizmo_faces_camera(cam, plane);
    md_float3_t mo, mr;
    mouse_ray(&mo, &mr, cam, mouse);

    // A slice's handles, where its plane is not seen edge on (along the ray to its middle)
    RectHandle handles[9];
    ImVec2 hs[9];
    int num_handles = 0;
    if (has_rect) {
        md_float3_t co, cr;
        mouse_ray(&co, &cr, cam, sc);
        const bool in_plane = fabsf(md_float3_dot(n, cr)) > 0.15f;
        const md_float3_t u = md_float3_mul1(*rect->axis, rect->extent->x);
        const md_float3_t v = md_float3_mul1(md_float3_cross(n, *rect->axis), rect->extent->y);
        static const int sides[8][2] = {{-1,-1},{1,-1},{1,1},{-1,1},{1,0},{-1,0},{0,1},{0,-1}};
        bool all = in_plane;
        for (int k = 0; k < 8 && all; ++k) {
            handles[k].world = md_float3_add(*rect->center, md_float3_add(md_float3_mul1(u, (float)sides[k][0]), md_float3_mul1(v, (float)sides[k][1])));
            handles[k].su = sides[k][0];
            handles[k].sv = sides[k][1];
            all &= project(&hs[k], cam, handles[k].world);
        }
        if (all) {
            num_handles = 8;
            // the knob past the +u side's middle, out from the middle on screen
            const ImVec2 d = hs[4] - sc;
            const float len = point_distance(hs[4], sc);
            if (len > 1.0f) {
                hs[8] = hs[4] + d * (22.0f / len);
                handles[8] = RectHandle{handles[4].world, 0, 0};
                num_handles = 9;
            }
        }
    }

    // what the mouse is over: a slice's middle, its knob, its corners, the arrow's head, its sides; the arrow, then the
    // ring's disc
    PlaneGizmoPart hover_part = PlaneGizmoPart_None;
    int hover_su = 0, hover_sv = 0;
    const float md = point_distance(mouse, sc);
    const bool slide_by_ctrl = io.KeyCtrl;
    if (!dragging && mouse_free) {
        if (md <= 8.0f) {
            hover_part = num_handles > 0 && !slide_by_ctrl ? PlaneGizmoPart_Move : PlaneGizmoPart_Slide;
        } else if (num_handles == 9 && point_distance(mouse, hs[8]) <= 7.0f) {
            hover_part = PlaneGizmoPart_Twist;
        }
        for (int k = 0; k < 4 && num_handles > 0 && hover_part == PlaneGizmoPart_None; ++k) {
            if (point_distance(mouse, hs[k]) <= 7.0f) {
                hover_part = PlaneGizmoPart_Resize;
                hover_su = handles[k].su;
                hover_sv = handles[k].sv;
            }
        }
        if (hover_part == PlaneGizmoPart_None && arrow_px > 12.0f && point_distance(mouse, tip) <= 9.0f) hover_part = PlaneGizmoPart_Slide;
        if (hover_part == PlaneGizmoPart_None && num_handles > 0) {
            // the sides: corners 0-1 the -v side, 1-2 +u, 2-3 +v, 3-0 -u
            static const int side_of[4][2] = {{0,-1},{1,0},{0,1},{-1,0}};
            float best = 5.0f;
            for (int k = 0; k < 4; ++k) {
                const float d = segment_distance(mouse, hs[k], hs[(k + 1) % 4]);
                if (d <= best) {
                    best = d;
                    hover_part = PlaneGizmoPart_Resize;
                    hover_su = side_of[k][0];
                    hover_sv = side_of[k][1];
                }
            }
        }
        if (hover_part == PlaneGizmoPart_None && arrow_px > 12.0f && segment_distance(mouse, sc, tip) <= 6.0f) hover_part = PlaneGizmoPart_Slide;
        if (hover_part == PlaneGizmoPart_None && md <= ring_radius + 4.0f) hover_part = PlaneGizmoPart_Rotate;
    }
    const PlaneGizmoPart lit = ours ? g->part : hover_part;
    const int lit_su = ours ? g->su : hover_su, lit_sv = ours ? g->sv : hover_sv;

    // the ring
    const ImU32 ring_col = lit == PlaneGizmoPart_Rotate ? IM_COL32(255, 220, 90, 255) : IM_COL32(255, 200, 40, 170);
    if (lit == PlaneGizmoPart_Rotate) dl->AddCircleFilled(sc, ring_radius, IM_COL32(255, 200, 40, 28), 48);
    dl->AddCircle(sc, ring_radius, IM_COL32(0, 0, 0, 90), 48, 4.0f);
    dl->AddCircle(sc, ring_radius, ring_col, 48, 2.0f);
    // the normal: an arrow, faint behind the plane (pointing away)
    const ImU32 arrow_col = lit == PlaneGizmoPart_Slide ? IM_COL32(120, 200, 255, 255) : facing ? IM_COL32(60, 150, 255, 235) : IM_COL32(60, 150, 255, 110);
    if (arrow_px > 2.0f) {
        const ImVec2 d = ImVec2((tip.x - sc.x) / arrow_px, (tip.y - sc.y) / arrow_px);
        const ImVec2 o = ImVec2(-d.y, d.x);
        const float head = MD_MIN(12.0f, 0.4f * arrow_px);
        const ImVec2 base = ImVec2(tip.x - d.x * head, tip.y - d.y * head);
        dl->AddLine(sc, base, IM_COL32(0, 0, 0, 110), 5.0f);
        dl->AddLine(sc, base, arrow_col, 3.0f);
        dl->AddTriangleFilled(tip, ImVec2(base.x + o.x * head * 0.5f, base.y + o.y * head * 0.5f),
                              ImVec2(base.x - o.x * head * 0.5f, base.y - o.y * head * 0.5f), arrow_col);
    }
    const ImU32 handle_col = IM_COL32(255, 200, 40, 255), handle_lit = IM_COL32(255, 240, 160, 255), handle_edge = IM_COL32(0, 0, 0, 150);
    auto square = [&](ImVec2 p, float h, ImU32 col) {
        dl->AddRectFilled(ImVec2(p.x - h - 1.0f, p.y - h - 1.0f), ImVec2(p.x + h + 1.0f, p.y + h + 1.0f), handle_edge);
        dl->AddRectFilled(ImVec2(p.x - h, p.y - h), ImVec2(p.x + h, p.y + h), col);
    };
    if (num_handles > 0) {
        for (int k = 0; k < 8; ++k) {
            const bool on = lit == PlaneGizmoPart_Resize && handles[k].su == lit_su && handles[k].sv == lit_sv;
            square(hs[k], on ? 5.0f : 3.5f, on ? handle_lit : handle_col);
        }
        if (num_handles == 9) {
            const bool on = lit == PlaneGizmoPart_Twist;
            dl->AddLine(hs[4], hs[8], handle_edge, 3.0f);
            dl->AddLine(hs[4], hs[8], handle_col, 1.5f);
            dl->AddCircleFilled(hs[8], on ? 7.0f : 6.0f, handle_edge, 16);
            dl->AddCircleFilled(hs[8], on ? 6.0f : 5.0f, on ? handle_lit : handle_col, 16);
        }
        // the middle: moves it (with ctrl, slides it as the arrow does)
        const bool on = lit == PlaneGizmoPart_Move || (lit == PlaneGizmoPart_Slide && slide_by_ctrl);
        square(sc, on ? 6.0f : 5.0f, lit == PlaneGizmoPart_Slide ? arrow_col : on ? handle_lit : handle_col);
    } else {
        dl->AddCircleFilled(sc, 6.0f, IM_COL32(0, 0, 0, 120), 16);
        dl->AddCircleFilled(sc, 4.5f, arrow_col, 16);
    }

    // a drag begun
    if (!dragging && hover_part != PlaneGizmoPart_None && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        g->part = hover_part;
        g->id = id;
        g->anchor = anchor;
        g->last_mouse = fv(mouse);
        g->slide_a0 = anchor;
        g->slide_n = n;
        g->slide_d0 = plane.d;
        g->slide_off = 0.0f;
        float t = 0.0f;
        g->slide_t = line_ray_closest(&t, anchor, n, mo, mr) && arrow_px > 12.0f ? t : NAN;
        g->plane0 = plane;
        if (slice) {
            g->c0 = *rect->center;
            g->u0 = *rect->axis;
            g->v0 = md_float3_cross(n, *rect->axis);
            g->hu0 = rect->extent->x;
            g->hv0 = rect->extent->y;
        }
        g->su = hover_su;
        g->sv = hover_sv;
        // where on the plane it was taken: the handle itself where the mouse's ray misses the plane (it does not: the
        // handles are not there then)
        if (!ray_plane(&g->grab, plane, mo, mr)) g->grab = anchor;
        const md_float3_t gd = md_float3_sub(g->grab, g->c0);
        g->twist0 = atan2f(md_float3_dot(gd, g->v0), md_float3_dot(gd, g->u0));
    }
    // a drag going on
    if (g->part != PlaneGizmoPart_None && g->id == id) {
        const ImVec2 last = iv(g->last_mouse);
        if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
            g->part = PlaneGizmoPart_None;
            res.released = true;
            res.anchor = g->anchor;
        } else if (g->part == PlaneGizmoPart_Rotate) {
            const ImVec2 dm = ImVec2(mouse.x - last.x, mouse.y - last.y);
            const float len = sqrtf(dm.x * dm.x + dm.y * dm.y);
            const md_float3_t pivot = slice ? *rect->center : g->anchor;
            if (len > 0.0f) {
                // the front of a ball under the mouse moves with it: about (dy, dx, 0) in the view, by len / radius
                const md_float3_t axis = md_float3_normalize(md_float3_add(md_float3_mul1(cam_right, dm.y), md_float3_mul1(cam_up, dm.x)));
                const float angle = len / ring_radius;
                plane = plane_from_point_normal(pivot, md_float3_normalize(rotate_about(plane.normal, axis, angle)));
                // the rectangle turned with it
                if (slice) *rect->axis = rotate_about(*rect->axis, axis, angle);
            }
            if (io.KeyShift) plane = plane_from_point_normal(pivot, plane_snap_normal(plane.normal, snap));
            res.moved = true;
        } else if (g->part == PlaneGizmoPart_Slide) {
            // along the normal it was taken with, from where it was taken
            const md_float3_t sn = g->slide_n;
            float t = 0.0f;
            if (g->slide_t == g->slide_t && line_ray_closest(&t, g->slide_a0, sn, mo, mr)) {
                t -= g->slide_t;
            } else {
                // seen along the normal: up the screen is along it
                g->slide_off += (last.y - mouse.y) / px_per_unit;
                t = g->slide_off;
            }
            plane.normal = sn;
            plane.d = g->slide_d0 - t;
            if (io.KeyShift) {
                plane = plane_snap_slide(plane, snap);
                t = g->slide_d0 - plane.d;
            }
            g->anchor = md_float3_add(g->slide_a0, md_float3_mul1(sn, t));
            if (slice) *rect->center = md_float3_add(g->c0, md_float3_mul1(sn, t));
            res.moved = true;
        } else if (slice) {
            // along the plane as it was taken: where the mouse's ray meets it, from where it was taken
            md_float3_t p;
            if (ray_plane(&p, g->plane0, mo, mr)) {
                const md_float3_t d = md_float3_sub(p, g->grab);
                const md_float3_t u0 = g->u0, v0 = g->v0;
                if (g->part == PlaneGizmoPart_Move) {
                    *rect->center = md_float3_add(g->c0, d);
                } else if (g->part == PlaneGizmoPart_Resize) {
                    // each side taken follows the mouse, the opposite one staying (with shift, both moving)
                    const float min_half = 0.05f;
                    const float ds = md_float3_dot(d, u0), dt = md_float3_dot(d, v0);
                    float hu = g->hu0, hv = g->hv0, ou = 0.0f, ov = 0.0f;
                    if (g->su != 0) {
                        const float grow = (float)g->su * ds;
                        hu = MD_MAX(min_half, io.KeyShift ? g->hu0 + grow : g->hu0 + 0.5f * grow);
                        ou = io.KeyShift ? 0.0f : (float)g->su * (hu - g->hu0);
                    }
                    if (g->sv != 0) {
                        const float grow = (float)g->sv * dt;
                        hv = MD_MAX(min_half, io.KeyShift ? g->hv0 + grow : g->hv0 + 0.5f * grow);
                        ov = io.KeyShift ? 0.0f : (float)g->sv * (hv - g->hv0);
                    }
                    *rect->extent = md_float2_set(hu, hv);
                    *rect->center = md_float3_add(g->c0, md_float3_add(md_float3_mul1(u0, ou), md_float3_mul1(v0, ov)));
                } else if (g->part == PlaneGizmoPart_Twist) {
                    const md_float3_t gd = md_float3_sub(p, g->c0);
                    float a = atan2f(md_float3_dot(gd, v0), md_float3_dot(gd, u0)) - g->twist0;
                    if (io.KeyShift) {
                        const float step = 15.0f * 3.14159265f / 180.0f;
                        a = roundf(a / step) * step;
                    }
                    *rect->axis = md_float3_normalize(rotate_about(u0, g->plane0.normal, a));
                }
                res.moved = true;
            }
        }
        g->last_mouse = fv(mouse);
        res.capture = true;
    }
    if (hover_part != PlaneGizmoPart_None) {
        res.capture = true;
        ImGuiMouseCursor cursor = ImGuiMouseCursor_Hand;
        if (hover_part == PlaneGizmoPart_Slide) cursor = ImGuiMouseCursor_ResizeNS;
        if (hover_part == PlaneGizmoPart_Move) cursor = ImGuiMouseCursor_ResizeAll;
        if (hover_part == PlaneGizmoPart_Resize) {
            // across the side (or along the corner's diagonal) on screen
            int k = 0;
            while (k < 8 && !(handles[k].su == hover_su && handles[k].sv == hover_sv)) ++k;
            const ImVec2 d = (k < 8 ? hs[k] : mouse) - sc;
            if (hover_su != 0 && hover_sv != 0) cursor = d.x * d.y > 0.0f ? ImGuiMouseCursor_ResizeNWSE : ImGuiMouseCursor_ResizeNESW;
            else cursor = fabsf(d.x) > fabsf(d.y) ? ImGuiMouseCursor_ResizeEW : ImGuiMouseCursor_ResizeNS;
        }
        ImGui::SetMouseCursor(cursor);
    }
    return res;
}
