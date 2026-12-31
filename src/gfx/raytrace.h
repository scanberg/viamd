#pragma once

#include <stdint.h>
#include <stddef.h>

#include <core/md_vec.h>
#include <md_gl.h>
#include <md_gl_rt.h>
#include <md_gl_surface.h>

// RAY TRACING
//
// The light at the surfaces of the G-buffer of the main view, by paths through the whole of the scene: the ray tracer of mdlib (md_gl_rt.h), and
// here what goes on around it in an application. A scene is made of what is drawn on the threads of the pool (task_system.h), while what
// there was before is traced on, or it is made anew in every frame that the atoms move in.

namespace raytrace {

struct Settings {
    bool  enabled = false;
    int   bounces = 3;          // Surfaces a path may meet, 0: shadows and ambient occlusion alone
    float bounce_light = 1.0f;  // How much they pass on of the light that their color reflects
    int   samples = 512;        // Per pixel, then it is done
    float frame_ms = 30.0f;     // The frames are to take: as many samples in each as fit
};

using Tolerance = md_gl_rt_tolerance_t;
using Volume    = md_gl_rt_volume_t;
using Desc      = md_gl_rt_desc_t;
using Light     = md_gl_rt_light_t;

// ### THE SCENE ###

// Not every scene does: of so many solids
bool scene_fits(size_t solid_count);
// The solids of all that is drawn (md_gl_capture_begin), given again whenever any of it changes. From the end on it is made into a
// hierarchy, on other threads: what there was before is traced until it is taken in its place
void scene_begin();
// md_gl_capture_fn. What is in copies is kept once, with where these are (md_gl_capture_desc_t copies)
void scene_add(void* unused, const md_gl_solid_t* solids, size_t count, const md_gl_copies_t* copies);
void scene_add_surfaces(const md_gl_surface_t* surfaces, size_t count);
void scene_add_spheres(const md_gl_rt_spheres_t& spheres);
// Its textures are read whenever something is traced, and when the scene is taken
void scene_add_volume(const Volume& volume);
void scene_end(const Tolerance& tolerance = {});
bool scene_made(bool wait = false);         // Whether it can be taken
void scene_take();
void scene_drop();                          // Or not
// In place of the end and the taking, for one frame in which the atoms move: at once, and slower to trace. The volumes stay, and so do
// the meshes unless there are other ones
void scene_follow(const Tolerance& tolerance = {});
// Before that: these. They are read here and made on other threads, scene_follow waits for them
void surfaces_follow(const md_gl_surface_t* surfaces, size_t count);

// Of what is traced
const md_gl_rt_info_t& scene_info();
float scene_build_ms();         // From the begin to when it was made

// ### THE LIGHT ###

// As those of mdlib
bool  between_parts();
Light trace(const Desc& desc);
void  shade_layers(const Light& light, uint32_t radiance);
void  restart(int first_sample = 0);
void  drop_beside();

// Frees all it has, the scene too, for as long as it is not used
void shutdown();

}  // namespace raytrace
