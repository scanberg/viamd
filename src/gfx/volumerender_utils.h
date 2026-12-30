#pragma once

#include <core/md_vec.h>
#include <md_gl_volume.h>

// The volumes shown, which mdlib draws (md_gl_volume.h). One context for all of them, so that whoever changes the texels of one can
// say so without knowing where it is drawn.
namespace volume {

void initialize();      // Or anew, with the shaders compiled again
void shutdown();

// What mdlib's functions take. NULL when its shaders do not compile, with which nothing is drawn
md_gl_volumes_t* context();

// To be called after every upload into (or evaluation onto) a volume's texture, and after (re)allocating one. What is known of its
// values, by which empty space is skipped, is of the texels at the last call.
void notify_data_changed(uint32_t volume_texture);

// Changes every time notify_data_changed() is called for the texture, and never repeats; 0 for a texture never
// announced. For callers that cache what they render from a volume.
uint64_t data_version(uint32_t volume_texture);
// The same for any texture: for a view that caches what it renders from the volumes it shows
uint64_t data_version_any();

// Of a volume that fills a box along the axes
md_float4x4_t compute_model_to_world_matrix(md_float3_t min_world_aabb, md_float3_t max_world_aabb);

// A colour map with an alpha that rises to a level at its start: a texture of resolution x 1, RGBA8
void compute_transfer_function_texture_simple(uint32_t* texture, int colormap, float alpha_scale = 1.0f, int resolution = 128);

}  // namespace volume
