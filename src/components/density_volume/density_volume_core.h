#pragma once

// Comparing a volume with another made elsewhere: another run, another system (a mutant against its wild type).
//
// A volume may come as a Gaussian cube file, as viamd exports one (or any cube with atoms): its grid, its values, and
// the reference structure it was made around, placed in its frame. Two reference structures need not be the same:
// which atoms of one play the part of which of the other is found by their maximum common substructure (md_mcs, by
// element: a cube has no names), and one is superposed on the other over those atoms (Kabsch, by mass). A volume is
// sampled at another's voxels, so the two can be subtracted.
//
// Free of ImGui, OpenGL and ApplicationState: tested in tests/.

#include <core/md_str.h>
#include <core/md_vec_math.h>

#include <stddef.h>
#include <stdint.h>

struct md_allocator_i;
struct md_system_t;
struct md_system_state_t;

namespace density_volume {

// Values on a grid: voxel [i][j][k] spans origin + (i..i+1) basis[0] + (j..j+1) basis[1] + (k..k+1) basis[2], in Å;
// values[i][j][k], k fastest. As VIAL publishes a volume (/origin, /basis).
struct Grid {
    uint32_t     dim[3] = {};
    md_float3_t       origin = {};
    md_float3_t       basis[3] = {};
    const float* values = nullptr;
};

// A cube file as read: its grid in Å (a cube's origin is the first voxel's centre: here it is that voxel's corner),
// its atoms in the grid's frame, and the bulk density viamd writes in its first line, NaN when it has none
struct Cube {
    Grid            grid;
    float*          values = nullptr;
    size_t          num_atoms = 0;
    int*            atomic_numbers = nullptr;
    md_float3_t*         xyz = nullptr;
    double          bulk = 0;
    md_allocator_i* alloc = nullptr;
};

// False, with a reason in err, when text is not a cube with at least one voxel
bool cube_parse(Cube* out, md_str_t text, md_allocator_i* alloc, char* err = nullptr, size_t err_cap = 0);
bool cube_read(Cube* out, md_str_t path, md_allocator_i* alloc, char* err = nullptr, size_t err_cap = 0);
void cube_free(Cube* cube);

// The other's frame onto this one: x_this = R x_other + t
struct Alignment {
    md_float3x3_t R = md_float3x3_ident();
    md_float3_t t = {};
    size_t matched = 0;         // Heavy atoms paired
    size_t this_heavy = 0;      // Of this structure's and the other's heavy atoms
    size_t other_heavy = 0;
    double rmsd = 0;            // Å, of the pairs superposed
    bool   incomplete = false;  // The search gave up: matched is the most it found
};

// A structure: atoms of sys, at xyz, the positions of every atom of sys (indexed by atom)
struct Structure {
    const md_system_t* sys = nullptr;
    const int32_t*     atoms = nullptr;
    size_t             count = 0;
    const md_float3_t* xyz = nullptr;
};

// b superposed on a: x_a = R x_b + t, by mass over the heavy atoms they pair. Paired in order when the two have the same
// heavy atoms in the same order (copies of a molecule), else by their maximum common substructure (md_mcs). False with
// a reason when fewer than three heavy atoms pair.
bool superpose(Alignment* out, const Structure& a, const Structure& b, char* err = nullptr, size_t err_cap = 0);

// A cube's atoms as a system of their own, in sys (its allocator set by the caller), at their positions in the cube's
// frame (state): their elements and the bonds their distances give. False when it has none or they cannot be read.
bool cube_system(md_system_t* sys, md_system_state_t* state, const Cube& cube);

// from's values at the centres of to's voxels, through al (to's frame is this one's), trilinearly; 0 where from does
// not reach. Returns the fraction of to's voxels it reaches.
double resample(float* out, const Grid& to, const Grid& from, const Alignment& al);

// A half space (n . x + d >= 0 kept; x, y, z: n, w: d) of one space in another, which M (affine, invertible) takes the
// first to: its normal of unit length in the second
md_float4_t plane_transform(md_float4_t plane, const md_float4x4_t& M);

// The half spaces keeping the box [lo, hi] of a texture space ([0, 1]^3), facing into it, in the space box_to_space
// takes that texture space to: every side's (all), or those that cut it (lo > 0, hi < 1 along an axis). Returns how
// many, at most 6.
uint32_t box_side_planes(md_float4_t out[6], const md_float4x4_t& box_to_space, md_float3_t lo, md_float3_t hi, bool all);

}  // namespace density_volume
