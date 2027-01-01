#pragma once

// The box that the orbitals and densities of a molecule are evaluated in, along the principal axes of its atoms

#include <core/md_grid.h>
#include <core/md_vec_math.h>

#include <stddef.h>

// The principal axes of the points, the longest first: the columns of a rotation
md_float3x3_t mat3_PCA(const md_float4_t* xyzw, size_t count);

// The extent of the points along the columns of orientation, with a margin. It is in that frame: orientation * p is where a point p of it is
void calculate_bounds(float out_min[3], float out_max[3], const md_float4_t* xyzw, size_t count, const md_float3x3_t& orientation = md_float3x3_ident());

// Attempts to compute fitting volume dimensions given an input extent and a suggested number of samples per length unit
void compute_dim(int out_dim[3], const md_float3_t& in_ext, double samples_per_unit_length);

// Grid units are BOHR, matching what md_gto evaluates in; a Volume's transforms are Angstrom,
// matching the world the camera lives in. init_volume is where the two meet, and it is the only
// place that conversion belongs.
void init_grid(md_grid_t* grid, const md_float3x3_t& orientation, const md_float3_t& min_ext, const md_float3_t& max_ext, double samples_per_unit_length);
