#pragma once

// VIEWS IN PANELS
//
// The windows of components which show the system on their own terms: an opaque image, the atoms, which a number of panels share,
// and in each panel surfaces of its own over it. A window with one view is one panel.
//
//   view_panels_resize(&panels, width, height, count);         before the images go into a draw list, which records their names
//   view_panels_draw_atoms(&panels, state, color, view, proj, true);
//   for each panel i
//       <render surfaces into panels.surfaces[i], testing panels.gbuffer.depth>
//       view_panels_finish(&panels, state, i, written, settings, view, proj);
//
// They are lit and shown as the main view is, without what it does in screen space (shadows, ambient occlusion).

#include <md_gl_gbuffer.h>
#include <md_gl_post.h>

#include <core/md_vec.h>

#include <stdint.h>

struct ApplicationState;
struct md_gl_buffer_t;

struct ViewPanels {
    static constexpr int MAX = 16;
    int width = 0;
    int height = 0;
    md_gl_gbuffer_t gbuffer = {};
    md_gl_marks_t   marks = {};
    bool            marked = false;     // There are marks, of the image last drawn
    uint32_t        fbo = 0;
    uint32_t        surfaces[MAX] = {}; // RGBA16F: what is over the atoms, premultiplied linear radiance
    uint32_t        image[MAX] = {};    // RGBA8:   the finished panels
};

void view_panels_resize(ViewPanels* panels, int width, int height, int count);
void view_panels_free(ViewPanels* panels);

// Clears the G-buffer and draws the atoms of the system into it as balls and sticks, in the colours given (RGBA8 per atom), picking as they do in
// the main view. marks: those of the selection and the highlight, if there is any
void view_panels_draw_atoms(ViewPanels* panels, ApplicationState* state, const md_gl_buffer_t& color, const md_float4x4_t& view, const md_float4x4_t& proj, bool marks);

// Panel i: the G-buffer with its overlay, its surfaces where they were written, and the marks. Leaves the default framebuffer bound.
void view_panels_finish(ViewPanels* panels, const ApplicationState& state, int i, bool surfaces_written, const md_gl_post_settings_t& settings, const md_float4x4_t& view, const md_float4x4_t& proj);

// Of what they show of the state: the atoms, what they pick as, how it is lit and shown. A window which only redraws when something changed
// hashes its own things on top.
uint64_t view_panels_hash(const ApplicationState& state);
