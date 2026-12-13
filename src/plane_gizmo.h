#pragma once

// The gizmo on a picked plane, drawn in screen space over a view (ImGui's window draw list) at its anchor, as the
// electronic structure representations' planes have it (es_planes.h) and the Density Volume window's cuts:
//
//   - a ring: dragging within it turns the normal as a trackball turns, about the axis in the view across the drag,
//     by the drag's length over the ring's radius (a slice's rectangle turns with it, about its middle). With shift,
//     the normal snaps to the nearest of the box's axes (PlaneGizmoSnap), either way along it, within 10 degrees.
//   - the normal, an arrow from the anchor: dragging it slides the plane along the normal, by where the mouse's ray
//     passes closest to the normal's line; when the normal points (nearly) at the viewer, by the mouse's vertical
//     movement instead. Drawn faint when it points away from the viewer. With shift, the plane snaps to steps of the
//     box's extent along the normal (plane_box_fraction): 0 where it meets the box's first corner along it, 1 its last.
//   - a cut's handle at the anchor slides it as the arrow does. A slice's moves its rectangle along the plane (with
//     ctrl: slides it as the arrow does, which is how a slice seen face on, its arrow too short to take, is slid).
//   - a slice's rectangle: its sides and corners resize it, the opposite side staying (with shift: about its middle);
//     the knob past its first side turns it about the normal (with shift: by 15 degrees).
//
// What moves along the plane is not offered where the plane is seen (nearly) edge on: the mouse's ray meets it nowhere
// near where it is pointed. A cut's anchor is held while a drag lasts: the plane turns about it, and slides along its
// normal through it; the caller keeps where a drag left it (PlaneGizmoResult::released, anchor) if it likes.

#include <plane.h>
#include <stdint.h>

// The view the gizmo is drawn over: its camera, and where it is on the screen (ImGui's coordinates)
struct PlaneGizmoCamera {
    md_float4x4_t view = {};            // world to view
    md_float4x4_t proj = {};            // view to clip, without a jitter
    bool          orthographic = false;
    md_float2_t   canvas_min = {}, canvas_size = {};
};

// A slice's rectangle on its plane (es_planes.h's ElectronicStructurePlane): its centre, its first side's direction
// (unit, along the plane) and its half sizes; a cut has none
struct PlaneGizmoRect {
    md_float3_t* center = nullptr;
    md_float3_t* axis = nullptr;
    md_float2_t* extent = nullptr;
};

enum PlaneGizmoPart { PlaneGizmoPart_None, PlaneGizmoPart_Rotate, PlaneGizmoPart_Slide, PlaneGizmoPart_Move, PlaneGizmoPart_Resize, PlaneGizmoPart_Twist };

// A drag of the gizmo, kept by its caller (one for the planes it shows): of the plane of id
struct PlaneGizmoDrag {
    PlaneGizmoPart part = PlaneGizmoPart_None;  // of the drag under way, None when there is none
    uint64_t  id = 0;
    md_float3_t anchor = {};            // on the plane, held while the drag lasts
    md_float2_t last_mouse = {};
    // a slide: the anchor, the normal and the plane's d when it began; where along the normal from that anchor the
    // mouse took it (NaN: by the mouse's vertical movement, the normal pointing at the viewer), and that movement
    md_float3_t slide_a0 = {};
    md_float3_t slide_n = {};
    float     slide_d0 = 0.0f;
    float     slide_t = 0.0f;
    float     slide_off = 0.0f;
    // a slice's plane and rectangle when it began (u0 and v0 as its handles were: v0 = n x u0 of the normal then), and
    // where on that plane the mouse took it: what a move, a resize and a turn about the normal go from
    Plane     plane0 = {};
    md_float3_t c0 = {}, u0 = {}, v0 = {};
    float     hu0 = 0.0f, hv0 = 0.0f;
    md_float3_t grab = {};
    int       su = 0, sv = 0;           // the sides resized: -1, +1 the one along -u, +u (-v, +v); 0 neither
    float     twist0 = 0.0f;            // the angle about the centre, from u0 to v0, the mouse took it at
};

static inline bool plane_gizmo_dragging(const PlaneGizmoDrag& g) { return g.part != PlaneGizmoPart_None; }
static inline bool plane_gizmo_dragging(const PlaneGizmoDrag& g, uint64_t id) { return g.part != PlaneGizmoPart_None && g.id == id; }

struct PlaneGizmoResult {
    bool capture = false;               // the mouse is the gizmo's this frame (over it, or dragging it)
    bool moved = false;                 // the plane (or its rectangle) changed
    bool released = false;              // a drag of it ended this frame; anchor: where it left a cut's anchor
    md_float3_t anchor = {};
};

struct PlaneGizmoSnap;

// The gizmo on the plane of id, at anchor (a cut's: on the plane, where it cuts what it is drawn over; a slice's: its
// rectangle's centre); while a drag of it lasts, a cut's anchor is the drag's. snap: what shift snaps it to.
// mouse_free: the mouse is over the view and nothing else has it.
PlaneGizmoResult plane_gizmo(PlaneGizmoDrag* drag, uint64_t id, const PlaneGizmoCamera& cam, Plane* plane, const PlaneGizmoRect* rect,
                             md_float3_t anchor, const PlaneGizmoSnap& snap, bool mouse_free);

// What the gizmo snaps to (with shift): a box, the unit cube of box_to_world (affine): a turned normal to the normals of
// its faces, a slid plane to steps (step, of 1) of the box's extent along its normal
struct PlaneGizmoSnap {
    md_float4x4_t box_to_world = md_float4x4_ident();
    float step = 0.05f;     // 0: a slide not snapped
};

// The plane slid along its normal to the nearest step of the box's extent along it (PlaneGizmoSnap, plane_box_fraction)
Plane plane_snap_slide(const Plane& p, const PlaneGizmoSnap& snap);
// The nearest of the box's axes to n within 10 degrees (either way along it, unit), or n
md_float3_t plane_snap_normal(md_float3_t n, const PlaneGizmoSnap& snap);

// What a caller finds its planes' outlines and picks with: a point of the world on the screen (false: behind the
// camera), a point's distance to a segment on the screen, the mouse's ray, and whether the camera is on the side of p
// its normal points to (in perspective, by where the camera is; orthographic, by the direction it looks along)
bool  plane_gizmo_project(md_float2_t* out, const PlaneGizmoCamera& cam, md_float3_t p);
float plane_gizmo_segment_distance(md_float2_t p, md_float2_t a, md_float2_t b);
void  plane_gizmo_mouse_ray(md_float3_t* origin, md_float3_t* dir, const PlaneGizmoCamera& cam, md_float2_t mouse);
bool  plane_gizmo_faces_camera(const PlaneGizmoCamera& cam, const Plane& p);
