#pragma once

#include <core/md_vec.h>
#include <md_gl_gbuffer.h>

struct ViewParam {
    struct Block {
        md_float4x4_t view;
        md_float4x4_t proj;
        md_float4x4_t norm;
        md_float4x4_t proj_no_jitter;
    };

    struct {
        Block curr;
        Block inv;
        Block prev;
        md_float4x4_t layers_proj;      // Of the translucent: isosurface meshes as they are drawn, and all of them as they are traced (raytrace.h)
    } matrix;

    struct {
        md_float2_t curr;
        md_float2_t prev;
    } jitter;

    struct {
        float near;
        float far;
    } clip_planes;

    md_float2_t resolution;
    float fov_y;
};

// The view as md_gl takes it, pointing into it. Unjittered for what is put over the image made from the jittered frames, which
// shows the scene still
static inline md_gl_camera_t gl_camera(const ViewParam& view, bool jittered = true) {
    const auto& m = view.matrix;
    return {
        .view      = &m.curr.view.elem[0][0],
        .proj      = jittered ? &m.curr.proj.elem[0][0] : &m.curr.proj_no_jitter.elem[0][0],
        .prev_view = &m.prev.view.elem[0][0],
        .prev_proj = &m.prev.proj.elem[0][0],
    };
}
