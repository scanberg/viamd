#include "utest.h"

#include <molecule_box.h>

#include <core/md_grid.h>
#include <core/md_vec_math.h>

#include <math.h>

/* The box that orbitals and densities are evaluated in lies along the principal axes of the atoms. Axes that are
 * transposed still give a box that holds every atom, but one that is larger than it has to be, and by how much depends on
 * how the molecule is turned. So what is tested is that it does not. */

enum { NUM_ATOMS = 24 };

// An open coil, of a different extent along each of its axes
static void make_atoms(md_float4_t out[NUM_ATOMS], md_quat_t turn, md_float3_t move) {
    for (int i = 0; i < NUM_ATOMS; ++i) {
        const float a = 0.2f * (float)i;
        const md_float3_t p = turn * md_float3_set(14.0f * cosf(a), 7.0f * sinf(a), 0.2f * (float)i) + move;
        out[i] = md_float4_set(p.x, p.y, p.z, 1.0f);
    }
}

UTEST(molecule_box, does_not_depend_on_how_the_molecule_is_turned) {
    const md_float3_t move = md_float3_set(3.0f, -20.0f, 11.0f);
    md_float3_t first = {};

    for (int k = 0; k < 64; ++k) {
        const md_float3_t axis = md_float3_normalize(md_float3_set(sinf(1.0f + 2.0f * k), cosf(3.0f * k), sinf(2.0f + 5.0f * k) + 0.1f));
        md_float4_t atoms[NUM_ATOMS];
        make_atoms(atoms, md_quat_axis_angle(axis, 0.37f * (float)k), move);

        const md_float3x3_t R = mat3_PCA(atoms, NUM_ATOMS);
        EXPECT_NEAR(md_float3_dot(md_float3_cross(R.col[0], R.col[1]), R.col[2]), 1.0f, 1.0e-4f);

        md_float3_t lo, hi;
        calculate_bounds(lo.elem, hi.elem, atoms, NUM_ATOMS, R);
        const md_float3_t ext = hi - lo;
        if (k == 0) first = ext;

        // The longest axis first
        EXPECT_GT(ext.x, ext.y);
        EXPECT_GT(ext.y, ext.z);
        EXPECT_NEAR(ext.x, first.x, 0.01f);
        EXPECT_NEAR(ext.y, first.y, 0.01f);
        EXPECT_NEAR(ext.z, first.z, 0.01f);

        // The grid of it holds the atoms where they are, in the middle
        md_grid_t grid = {};
        init_grid(&grid, R, lo, hi, 2.0);
        const md_float3_t size = md_grid_extent(&grid);
        int inside = 0;
        for (int i = 0; i < NUM_ATOMS; ++i) {
            const md_float3_t d = md_float3_from_float4(atoms[i]) - grid.origin;
            bool in = true;
            for (int j = 0; j < 3; ++j) {
                const float t = md_float3_dot(d, R.col[j]);
                in = in && t > 5.9f && t < size.elem[j] - 5.9f;     // calculate_bounds has a margin of 6
            }
            inside += in;
        }
        EXPECT_EQ(inside, (int)NUM_ATOMS);
    }
}

UTEST(molecule_box, of_atoms_without_principal_axes) {
    // One atom, and two along a diagonal: nothing says where the other axes are, but they are axes
    const md_float4_t atoms[2] = {{1.0f, 2.0f, 3.0f, 1.0f}, {2.0f, 3.0f, 4.0f, 1.0f}};
    for (size_t n = 1; n <= 2; ++n) {
        const md_float3x3_t R = mat3_PCA(atoms, n);
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                EXPECT_NEAR(md_float3_dot(R.col[i], R.col[j]), i == j ? 1.0f : 0.0f, 1.0e-5f);
            }
        }
        md_float3_t lo, hi;
        calculate_bounds(lo.elem, hi.elem, atoms, n, R);
        EXPECT_NEAR(hi.x - lo.x, 12.0f + (n == 2 ? sqrtf(3.0f) : 0.0f), 1.0e-4f);
        EXPECT_NEAR(hi.y - lo.y, 12.0f, 1.0e-4f);
        EXPECT_NEAR(hi.z - lo.z, 12.0f, 1.0e-4f);
    }
}
