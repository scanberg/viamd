#pragma once

#include <core/md_vec_math.h>

#include <stdint.h>

// THE MEAN OF A LENS: a view that stands still with its depth of field as a camera has it, the mean of images of the scene from many
// points of the lens (ApplicationState::view.lens). Nothing has to be guessed, as what a blurred edge lets through was seen from some
// of them. The mean is of light, not of the values of the display.
namespace lens_mean {

// Of images from there on: the one of display colors given is what is shown until there are enough of them. Their alpha is how much of
// this background they hide (md_gl_post_settings_t::matte), or 1. False if it can not
bool begin(uint32_t image, int width, int height, const md_float3_t& background);
void add(uint32_t image, float weight);
// Into the framebuffer bound, from its first pixel on: so much of the mean over the image it began with
void draw(float share);

// Frees all it has, for as long as it is not used
void shutdown();

}  // namespace lens_mean
