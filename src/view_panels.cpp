#include <view_panels.h>

#include <viamd.h>
#include <representation.h>
#include <gfx/gl_utils.h>

#include <md_gl_mol.h>

#include <core/md_array.h>
#include <core/md_bitset.h>
#include <core/md_hash.h>

#include <imgui.h>

#include <math.h>

void view_panels_free(ViewPanels* panels) {
    MD_ASSERT(panels);
    for (int i = 0; i < ViewPanels::MAX; ++i) {
        if (panels->surfaces[i]) gl::free_texture(&panels->surfaces[i]);
        if (panels->image[i])    gl::free_texture(&panels->image[i]);
    }
    if (panels->fbo) glDeleteFramebuffers(1, &panels->fbo);
    md_gl_gbuffer_free(&panels->gbuffer);
    md_gl_marks_free(&panels->marks);
    *panels = {};
}

void view_panels_resize(ViewPanels* panels, int width, int height, int count) {
    MD_ASSERT(panels);
    MD_ASSERT(count <= ViewPanels::MAX);
    if (panels->width != width || panels->height != height) {
        view_panels_free(panels);
        panels->width  = width;
        panels->height = height;
        glGenFramebuffers(1, &panels->fbo);
        md_gl_gbuffer_resize(&panels->gbuffer, width, height);
    }
    for (int i = 0; i < count; ++i) {
        if (!panels->surfaces[i]) gl::init_texture_2D(&panels->surfaces[i], width, height, GL_RGBA16F);
        if (!panels->image[i])    gl::init_texture_2D(&panels->image[i],    width, height, GL_RGBA8);
    }
}

void view_panels_draw_atoms(ViewPanels* panels, ApplicationState* state, const md_gl_buffer_t& color, const md_float4x4_t& view, const md_float4x4_t& proj, bool marks) {
    MD_ASSERT(panels);
    MD_ASSERT(state);
    md_gl_gbuffer_begin(&panels->gbuffer);
    panels->marked = false;
    if (color.count != state->mold.gl_mol.atoms.count) return;  // Not coloured yet, of this system

    md_gl_rep_t rep = {
        .type = MD_GL_REP_BALL_AND_STICK,
        .color = color,
        .ball = 1.0f,
        .stick = 1.0f,
        .bond_orders = true,
    };
    representation_picking(&rep, *state);
    const size_t batch_cap = md_gl_mol_batch_count(&state->mold.gl_mol, &rep);
    md_gl_batch_t* batches = (md_gl_batch_t*)md_alloc(state->allocator.frame, batch_cap * sizeof(md_gl_batch_t));
    const size_t batch_count = md_gl_mol_batches(batches, batch_cap, &state->mold.gl_mol, &rep);

    const md_gl_frame_t frame = {
        .camera      = { .view = &view.elem[0][0], .proj = &proj.elem[0][0] },
        .saturation  = state->selection.color.saturation,
        .batches     = batches,
        .batch_count = batch_count,
    };
    md_gl_draw(&frame);

    if (marks && !(md_bitmask_empty(&state->selection.selection_mask) && md_bitmask_empty(&state->selection.highlight_mask))) {
        md_gl_marks_resize(&panels->marks, panels->width, panels->height);
        md_gl_marks_begin(&panels->marks, &panels->gbuffer);
        md_gl_draw_marks(&frame);
        md_gl_marks_end();
        panels->marked = true;
    }
}

void view_panels_finish(ViewPanels* panels, const ApplicationState& state, int i, bool surfaces_written, const md_gl_post_settings_t& settings, const md_float4x4_t& view, const md_float4x4_t& proj) {
    MD_ASSERT(panels);
    MD_ASSERT(0 <= i && i < ViewPanels::MAX && panels->image[i]);

    const md_gl_marks_style_t style = marks_style(state, 1.0f, MD_MAX(1, (int)roundf(ImGui::GetIO().DisplayFramebufferScale.x)));
    const md_gl_post_input_t input = {
        .gbuffer     = &panels->gbuffer,
        .camera      = { .view = &view.elem[0][0], .proj = &proj.elem[0][0] },
        .radiance    = surfaces_written ? panels->surfaces[i] : 0,
        .marks       = panels->marked ? &panels->marks : nullptr,
        .marks_style = &style,
    };

    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, panels->fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, panels->image[i], 0);
    glDrawBuffer(GL_COLOR_ATTACHMENT0);
    glViewport(0, 0, panels->width, panels->height);
    glColorMask(1, 1, 1, 1);
    md_gl_post_process(state.gl.post, &input, &settings);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, 0);
    glDrawBuffer(GL_BACK);
}

uint64_t view_panels_hash(const ApplicationState& state) {
    uint64_t h = md_hash64(&state.mold.gpu_buffers_version, sizeof(state.mold.gpu_buffers_version), 0);
    md_gl_rep_t rep = {};
    representation_picking(&rep, state);    // Baked into the image, which hovering reads
    h = md_hash64(&rep.pick, sizeof(rep.pick), h);
    h = md_hash64(&state.visuals.background,  sizeof(state.visuals.background),  h);
    h = md_hash64(&state.visuals.tonemapping, sizeof(state.visuals.tonemapping), h);
    h = md_hash64(&state.visuals.shading,     sizeof(state.visuals.shading),     h);
    h = md_hash64(&state.selection.color,     sizeof(state.selection.color),     h);
    return h;
}
