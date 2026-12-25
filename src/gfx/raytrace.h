#pragma once

#include <stdint.h>
#include <stddef.h>

#include <functional>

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
//
// When the view moves the samples go along with the surfaces they were found at, for as long as they are worth something: the lights
// turn with the view (Desc::carry, raytrace.cpp).
//
// What light passes through (translucent surfaces and what they enclose, volumes through a transfer function) takes part as all
// else does. It is not in the G-buffer but drawn over it, into its radiance, and what it is lit by is put there once it has been
// drawn (shade_layers): the image of it is scaled by its light as traced over that with nothing in the way.

namespace raytrace {

constexpr int GRID_SCALE_MAX = 4;           // Desc::moving_scale

struct Settings {
    bool  enabled = false;
    int   bounces = 3;          // Surfaces a path may meet, 0: shadows and ambient occlusion alone
    float bounce_light = 0.7f;  // How much they pass on of the light that their color reflects. At 1 what lies between surfaces of a
                                // bright color is flooded with it, and glows
    int   samples = 512;        // Per pixel, then it is done
    float frame_ms = 30.0f;     // The frames are to take: as many samples in each as fit
    bool  denoise = true;
    bool  carry = true;         // The samples go along when the view moves
};

// ### THE SCENE ###

// How far what is given may be from what is drawn (md_gl_capture_desc_t), which the light starts at: it leaves by as much more
struct Tolerance {
    float error = 0.0f;
    float error_distance = 0.0f;            // Per Å from the eye
    float error_max = 0.0f;
    md_float3_t eye = {};
};

// The solids of all that is drawn (md_gl_capture_begin), given again whenever any of it changes. From the end on it is made into a
// hierarchy, on another thread: what there was before is traced until it is taken in its place
void scene_begin(size_t solid_count = 0);   // About so many
// md_gl_capture_fn. What is in copies is kept once, with where these are (md_gl_capture_desc_t copies)
void scene_add(void* unused, const md_gl_solid_t* solids, size_t count, const md_gl_copies_t* copies);
// Triangles in world space, counter-clockwise seen from outside
struct Mesh {
    const float*    positions = nullptr;    // xyz
    const float*    normals   = nullptr;    // xyz, of length 1
    const uint32_t* indices   = nullptr;
    const uint32_t* colors    = nullptr;    // Of each triangle, alpha: its opacity. Less than all: light passes
    size_t vertex_count   = 0;
    size_t triangle_count = 0;
    float  density = 0.0f;                  // Of what they enclose: how much of the light is stopped per Å, by the color of the triangles
};
void scene_add_mesh(const Mesh& mesh);

// A volume seen through a transfer function (volume::render_dvr): a medium that stops light by its opacity, and scatters it in all
// directions by its color. Its textures are read whenever something is traced, and here
struct Volume {
    uint32_t values   = 0;                  // 3D
    uint32_t transfer = 0;                  // 2D, N x 1: a color and an opacity
    float    range_beg = 0.0f, range_end = 1.0f;
    md_float4x4_t texture_to_world = {};
    md_float4_t planes[8] = {};             // Texture space: what is behind any is cut off
    int      plane_count = 0;
};
constexpr int VOLUMES_MAX = 3;              // More are left out
void scene_add_volume(const Volume& volume);
void scene_end(const Tolerance& tolerance = {});
bool scene_made(bool wait = false);         // Whether it can be taken
void scene_take();
void scene_drop();                          // Or not
// In place of the end, from frame to frame as the atoms move: the solids given (scene_add) are those traced, but elsewhere by now, and
// so may their copies be. They stay grouped as they are, where they are as many, which takes a fraction of the time. The meshes and the
// volumes stay, and are not given again. False when there is no scene yet: then it has to be made
bool scene_follow(const Tolerance& tolerance = {});
// Before that: other meshes in the place of those there are, by scene_add_mesh from give, which is called on another thread. They are
// made there too, more quickly than those of the end and slower to trace. scene_follow waits for them
void meshes_follow(std::function<void()> give);

// Whether it needs them, although they are the same: a scene that has not followed the atoms yet
bool scene_wants_meshes();

struct SceneInfo {
    size_t spheres = 0, capsules = 0, triangles = 0;
    size_t translucent = 0;     // Of the triangles
    size_t copies = 0;          // Of what is in any, which is counted once
    size_t volumes = 0;
    size_t bytes = 0;           // On the GPU
    float  build_ms = 0;        // From the begin to when it was made
    md_float3_t box[2] = {};    // Around the solids, in all copies
};
const SceneInfo& scene_info();  // Of what is traced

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
    float bounce_light = 1.0f;      // As Settings
    int   samples = 1;              // Per pixel,
    int   parts   = 1;              // over so many: one part of the image each time
    bool (*more)(void* user) = nullptr;     // Asked after those, of a view that stands still: whether there is time for as many again,
    void* user = nullptr;                   // in this frame too. They are filtered once, at the end
    int   samples_max = 1024;
    bool  denoise = true;
    bool  prior = true;             // Screen space until it is certain; else all of it from the start
    bool  carry = false;            // From another view of the same: with what was found from it, where that is in this one
    int   carry_most = 24;          // Samples that is worth, at most: they stay among those of this view
    bool  followed = false;         // The scene is another one than the last frame's, but the same elsewhere: with what was found all the same
    float moved = 0.0f;             // About how far, Å
    bool  moving = false;           // Another view is to come: samples for one part of the image and for what was not seen before,
                                    // and a quicker filter
    int   moving_scale = 2;         // While it moves: all of it for one pixel in so many along either side,
    float needed = 0.5f;            // the samples a pixel has to have, else it has one whichever part it is in,
    int   key_samples = 1;          // and those of the key light, of all pixels: little of what was found before is still true
    bool  beside = false;           // Seen from a point beside that of the last view, which stands still and stays the last: the light is
                                    // what was found for that one, and samples are only of what it did not see
};

struct Light {
    uint32_t light = 0;             // md_gl_post_input_t::traced
    uint32_t visibility = 0;
    uint32_t layers = 0;            // For shade_layers, 0 without any
    int      layers_scale = 1;
    int      samples = 0;           // Per pixel so far, in all parts of the image. None while the view moves
    bool     done = false;
};

// Adds samples for the surfaces of the G-buffer. There is no light until all parts of the image have some. Leaves the framebuffer and the viewport as they were
Light trace(const Desc& desc);

// Lights what was drawn of the translucent into the radiance of the G-buffer
void shade_layers(const Light& light, uint32_t radiance);

// Forgets the samples there are
void restart(int first_sample = 0);     // Of the sequence of random numbers

// Frees what views beside are made in (Desc::beside), for as long as there are none
void drop_beside();

// Frees all it has, the scene too, for as long as it is not used
void shutdown();

}  // namespace raytrace
