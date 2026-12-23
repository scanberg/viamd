#pragma once

#include <stdint.h>
#include <stddef.h>

#include <core/md_vec.h>
#include <md_gl.h>
#include <md_gl_post.h>

struct ViewParam;

// RAY TRACING
//
// The light at the surfaces of the G-buffer of a view that stands still: the shadows, the ambient occlusion and what light the
// surfaces pass on to each other, by paths through the whole of the scene (raytrace.frag) rather than what of it is on screen.
// Everything runs in fragment shaders, as OpenGL 4.1 has nothing else.
//
// It goes on from frame to frame: samples are added to those there are for as long as nothing changes. What it gives comes with
// how much of it to use, by how certain it is, so that the light found in screen space is where it starts from
// (md_gl_post_input_t::traced), and its noise is filtered until there is none (raytrace_filter.frag).

namespace raytrace {

struct Settings {
    bool  enabled = false;
    int   bounces = 3;          // Surfaces a path may meet, 0: shadows and ambient occlusion alone
    int   samples = 512;        // Per pixel, then it is done
    float frame_ms = 30.0f;     // The frames are to take: as many samples in each as fit
    bool  denoise = true;
};

// ### THE SCENE ###

// The solids of all that is drawn (md_gl_capture_begin), given again whenever any of it changes. The end builds the hierarchy
void scene_begin();
void scene_add(void* unused, const md_gl_solid_t* solids, size_t count);    // md_gl_capture_fn
void scene_end();

struct SceneInfo {
    size_t spheres = 0, capsules = 0, triangles = 0;
    size_t bytes = 0;           // On the GPU
    float  build_ms = 0;        // From the begin to the end
};
const SceneInfo& scene_info();

// ### THE LIGHT ###

struct Desc {
    const md_gl_gbuffer_t* gbuffer = nullptr;
    const ViewParam*       view = nullptr;
    md_gl_shading_t        shading = {};
    float light_radius = 0.0f;      // The angular radius of the key light, radians
    bool  shadows = true;           // Those of the key light at the surfaces seen, else they are lit as if there were none
    float occlusion_power = 1.0f;   // Of the ambient occlusion, 1: as it is
    uint64_t scene_key = 0;         // Of the scene: another starts it over, as does another view or light
    int   bounces = 0;
    int   samples = 1;              // Per pixel and frame
    int   parts   = 1;              // Those of a frame over so many: one part of the image in each
    int   samples_max = 1024;
    bool  denoise = true;
    bool  prior = true;             // Screen space until it is certain; else all of it from the start
};

struct Light {
    uint32_t light = 0;             // md_gl_post_input_t::traced
    uint32_t visibility = 0;
    int      samples = 0;           // Per pixel so far, in all parts of the image
    bool     done = false;
};

// Adds samples for the surfaces of the G-buffer. There is no light until all parts of the image have some. Leaves the framebuffer and the viewport as they were
Light trace(const Desc& desc);

// Forgets the samples there are
void restart();

// Frees all it has, the scene too, for as long as it is not used
void shutdown();

}  // namespace raytrace
