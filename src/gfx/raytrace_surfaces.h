#pragma once

#include <gfx/raytrace.h>
#include <md_gl_surface.h>

#include <stddef.h>

#include <functional>

namespace raytrace {

// The triangles of surfaces (md_gl_surface.h) in world space, the opaque and the translucent, each with the color at its middle and
// what it encloses. They are read back from the GPU, and what is returned gives them, on any thread
std::function<void(MeshFn)> surfaces_read(const md_gl_surface_t* surfaces, size_t count);

}  // namespace raytrace
