#include "utest.h"

#include "../density_volume_core.h"

#include <md_system.h>
#include <md_infer.h>
#include <md_pdb.h>
#include <core/md_arena_allocator.h>
#include <core/md_allocator.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <string.h>
#include <string>
#include <vector>

/* Comparing a volume with one from a cube file: reading it, placing it by the common substructure, sampling it. */

using namespace density_volume;

UTEST(density_volume_core, cube_parse) {
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    // Two atoms in bohr, a 2 x 3 x 4 grid of 0.5 bohr steps, the values counting up, x outermost and z innermost
    std::string text = "EXPORTED DENSITY VOLUME FROM VIAMD, UNITS IN BOHR, BULK 0.0334\n"
                       "OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z\n"
                       "    2     1.000000     2.000000     3.000000\n"
                       "    2     0.500000     0.000000     0.000000\n"
                       "    3     0.000000     0.500000     0.000000\n"
                       "    4     0.000000     0.000000     0.500000\n"
                       "    8     8.000000     1.000000     0.000000     0.000000\n"
                       "    1     1.000000     0.000000     1.000000     0.000000\n";
    for (int i = 0; i < 24; ++i) text += " " + std::to_string(i) + ((i % 6 == 5) ? "\n" : "");
    Cube c;
    char err[128] = "";
    ASSERT_TRUE(cube_parse(&c, {text.data(), text.size()}, alloc, err, sizeof(err)));
    const float b = 0.529177210903f;
    EXPECT_EQ(2u, c.grid.dim[0]);
    EXPECT_EQ(3u, c.grid.dim[1]);
    EXPECT_EQ(4u, c.grid.dim[2]);
    EXPECT_NEAR(0.5f * b, c.grid.basis[0].x, 1e-6f);
    EXPECT_NEAR(0.5f * b, c.grid.basis[2].z, 1e-6f);
    // The cube's origin is the first point; the grid's is that voxel's corner, half a step back
    EXPECT_NEAR((1.0f - 0.25f) * b, c.grid.origin.x, 1e-5f);
    EXPECT_NEAR((2.0f - 0.25f) * b, c.grid.origin.y, 1e-5f);
    EXPECT_NEAR((3.0f - 0.25f) * b, c.grid.origin.z, 1e-5f);
    ASSERT_EQ(2u, c.num_atoms);
    EXPECT_EQ(8, c.atomic_numbers[0]);
    EXPECT_NEAR(1.0f * b, c.xyz[0].x, 1e-5f);
    EXPECT_NEAR(1.0f * b, c.xyz[1].y, 1e-5f);
    // [i][j][k], k fastest
    EXPECT_EQ(23.0f, c.values[(1 * 3 + 2) * 4 + 3]);
    EXPECT_EQ(5.0f, c.values[(0 * 3 + 1) * 4 + 1]);
    EXPECT_NEAR(0.0334, c.bulk, 1e-9);

    // Too few values; not a cube
    std::string cut = text.substr(0, text.size() - 8);
    EXPECT_FALSE(cube_parse(&c, {cut.data(), cut.size()}, alloc, err, sizeof(err)));
    EXPECT_TRUE(strstr(err, "values") != nullptr);
    EXPECT_FALSE(cube_parse(&c, MD_STR_LIT("hello\nworld\n"), alloc, err, sizeof(err)));
    md_arena_allocator_destroy(alloc);
}

namespace {
struct Peptide {
    md_allocator_i* alloc = nullptr;
    md_system_t sys = {};
    md_system_state_t state = {};
};
const Peptide* peptide() {
    static Peptide p;
    static bool ok = false;
    if (!p.alloc) {
        p.alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(8));
        p.sys = {.alloc = p.alloc};
        p.state = {.alloc = p.alloc};
        ok = md_pdb_system_init_from_file(&p.sys, &p.state, MD_STR_LIT(VIAMD_TEST_DATA_DIR "/1ALA-560ns.pdb"), NULL) &&
             md_system_infer(&p.sys, &p.state, NULL);
    }
    return ok ? &p : nullptr;
}

md_float3x3_t rotation(float ax, float ay, float az) {
    auto m = [](md_float3_t c0, md_float3_t c1, md_float3_t c2) { md_float3x3_t M; M.col[0] = c0; M.col[1] = c1; M.col[2] = c2; return M; };
    const md_float3x3_t X = m({1, 0, 0}, {0, cosf(ax), sinf(ax)}, {0, -sinf(ax), cosf(ax)});
    const md_float3x3_t Y = m({cosf(ay), 0, -sinf(ay)}, {0, 1, 0}, {sinf(ay), 0, cosf(ay)});
    const md_float3x3_t Z = m({cosf(az), sinf(az), 0}, {-sinf(az), cosf(az), 0}, {0, 0, 1});
    return md_float3x3_mul(Z, md_float3x3_mul(Y, X));
}
}  // namespace

// A cube's structure is this one turned and moved, with an atom less (a mutation of sorts): as a system of its own,
// superposed back exactly by what the two have in common
UTEST(density_volume_core, cube_system) {
    const Peptide* p = peptide();
    ASSERT_TRUE(p != nullptr);
    md_allocator_i* alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    // The first three residues
    std::vector<int32_t> atoms;
    for (size_t r = 0; r < 3; ++r) {
        const md_urange_t ar = md_system_residue_atom_range(&p->sys, r);
        for (uint32_t i = ar.beg; i < ar.end; ++i) atoms.push_back((int32_t)i);
    }
    ASSERT_GT(atoms.size(), 10u);
    const md_float3_t* xyz = (const md_float3_t*)p->state.xyz;
    const md_float3x3_t R0 = rotation(0.3f, -1.1f, 2.0f);
    const md_float3_t t0 = {5.0f, -3.0f, 12.0f};
    // The cube's: R0 x + t0, without the last heavy atom
    size_t drop = atoms.size();
    for (size_t i = atoms.size(); i-- > 0;) if (md_atom_atomic_number(&p->sys.atom, atoms[i]) > 1) { drop = i; break; }
    std::vector<int> z;
    std::vector<md_float3_t> ox;
    std::vector<int32_t> kept;
    for (size_t i = 0; i < atoms.size(); ++i) {
        if (i == drop) continue;
        z.push_back(md_atom_atomic_number(&p->sys.atom, atoms[i]));
        ox.push_back(md_float3_add(md_float3x3_mul_float3(R0, xyz[atoms[i]]), t0));
        kept.push_back(atoms[i]);
    }
    Cube cube;
    cube.num_atoms = z.size();
    cube.atomic_numbers = z.data();
    cube.xyz = ox.data();
    md_system_t csys = {.alloc = alloc};
    md_system_state_t cstate = {.alloc = alloc};
    ASSERT_TRUE(cube_system(&csys, &cstate, cube));
    ASSERT_EQ(z.size(), md_system_atom_count(&csys));
    std::vector<int32_t> catoms(z.size());
    for (size_t i = 0; i < catoms.size(); ++i) catoms[i] = (int32_t)i;

    Alignment al;
    char err[128] = "";
    ASSERT_TRUE(superpose(&al, Structure{&p->sys, atoms.data(), atoms.size(), xyz},
                          Structure{&csys, catoms.data(), catoms.size(), (const md_float3_t*)cstate.xyz}, err, sizeof(err)));
    EXPECT_FALSE(al.incomplete);
    EXPECT_EQ(al.this_heavy - 1, al.matched);
    EXPECT_EQ(al.other_heavy, al.matched);
    EXPECT_LT(al.rmsd, 1e-3);
    // Every atom of the cube lands on its own
    for (size_t i = 0; i < kept.size(); ++i) {
        const md_float3_t back = md_float3_add(md_float3x3_mul_float3(al.R, ox[i]), al.t);
        EXPECT_LT(md_float3_length(md_float3_sub(back, xyz[kept[i]])), 2e-3f);
    }
    // No atoms: no system. Nothing in common: nothing superposed.
    Cube none;
    md_system_t nsys = {.alloc = alloc};
    md_system_state_t nstate = {.alloc = alloc};
    EXPECT_FALSE(cube_system(&nsys, &nstate, none));
    int lone_z[2] = {26, 26};
    md_float3_t lone_x[2] = {{0, 0, 0}, {10, 0, 0}};
    Cube lone;
    lone.num_atoms = 2;
    lone.atomic_numbers = lone_z;
    lone.xyz = lone_x;
    md_system_t lsys = {.alloc = alloc};
    md_system_state_t lstate = {.alloc = alloc};
    ASSERT_TRUE(cube_system(&lsys, &lstate, lone));
    const int32_t lone_atoms[2] = {0, 1};
    EXPECT_FALSE(superpose(&al, Structure{&p->sys, atoms.data(), atoms.size(), xyz},
                           Structure{&lsys, lone_atoms, 2, (const md_float3_t*)lstate.xyz}, err, sizeof(err)));
    EXPECT_TRUE(strstr(err, "common") != nullptr);
    md_arena_allocator_destroy(alloc);
}

// Two copies of a structure, one turned and moved: superposed back exactly, paired in order; and with an atom less in
// one, paired by their common substructure, as exactly
UTEST(density_volume_core, superpose) {
    const Peptide* p = peptide();
    ASSERT_TRUE(p != nullptr);
    std::vector<int32_t> atoms;
    for (size_t r = 0; r < 3; ++r) {
        const md_urange_t ar = md_system_residue_atom_range(&p->sys, r);
        for (uint32_t i = ar.beg; i < ar.end; ++i) atoms.push_back((int32_t)i);
    }
    const size_t n = p->state.num_atoms;
    const md_float3_t* xyz = (const md_float3_t*)p->state.xyz;
    const md_float3x3_t R0 = rotation(-0.7f, 0.4f, 2.5f);
    const md_float3_t t0 = {-8.0f, 2.0f, 4.0f};
    std::vector<md_float3_t> moved(n);
    for (size_t i = 0; i < n; ++i) moved[i] = md_float3_add(md_float3x3_mul_float3(R0, xyz[i]), t0);

    const Structure a = {&p->sys, atoms.data(), atoms.size(), xyz};
    Alignment al;
    char err[128] = "";
    ASSERT_TRUE(superpose(&al, a, Structure{&p->sys, atoms.data(), atoms.size(), moved.data()}, err, sizeof(err)));
    EXPECT_EQ(al.this_heavy, al.matched);
    EXPECT_LT(al.rmsd, 1e-3);
    for (int32_t i : atoms) {
        const md_float3_t back = md_float3_add(md_float3x3_mul_float3(al.R, moved[i]), al.t);
        EXPECT_LT(md_float3_length(md_float3_sub(back, xyz[i])), 2e-3f);
    }

    // Without its first heavy atom: no longer in order
    std::vector<int32_t> fewer;
    bool dropped = false;
    for (int32_t i : atoms) {
        if (!dropped && md_atom_atomic_number(&p->sys.atom, i) > 1) { dropped = true; continue; }
        fewer.push_back(i);
    }
    ASSERT_TRUE(superpose(&al, a, Structure{&p->sys, fewer.data(), fewer.size(), moved.data()}, err, sizeof(err)));
    EXPECT_EQ(al.other_heavy, al.matched);
    EXPECT_LT(al.rmsd, 1e-3);
    for (int32_t i : fewer) {
        const md_float3_t back = md_float3_add(md_float3x3_mul_float3(al.R, moved[i]), al.t);
        EXPECT_LT(md_float3_length(md_float3_sub(back, xyz[i])), 2e-3f);
    }

    // Nothing to superpose
    EXPECT_FALSE(superpose(&al, a, Structure{}, err, sizeof(err)));
}

// A field linear in space is sampled exactly by trilinear interpolation: through a turn and a move, from a grid of
// other steps, the values are the field's where the other grid reaches and 0 where it does not
UTEST(density_volume_core, resample) {
    const md_float3_t g = {0.7f, -0.2f, 0.4f};
    const float c0 = 3.0f;
    auto field = [&](md_float3_t x) { return md_float3_dot(g, x) + c0; };

    Grid from;
    from.dim[0] = 20; from.dim[1] = 24; from.dim[2] = 28;
    from.origin = {-5.0f, -6.0f, -7.0f};
    from.basis[0] = {0.5f, 0.0f, 0.0f};
    from.basis[1] = {0.05f, 0.5f, 0.0f};
    from.basis[2] = {0.0f, 0.0f, 0.5f};
    std::vector<float> fv((size_t)from.dim[0] * from.dim[1] * from.dim[2]);
    for (uint32_t i = 0; i < from.dim[0]; ++i) for (uint32_t j = 0; j < from.dim[1]; ++j) for (uint32_t k = 0; k < from.dim[2]; ++k) {
        const md_float3_t x = md_float3_add(from.origin, md_float3_add(md_float3_mul1(from.basis[0], i + 0.5f), md_float3_add(md_float3_mul1(from.basis[1], j + 0.5f), md_float3_mul1(from.basis[2], k + 0.5f))));
        fv[((size_t)i * from.dim[1] + j) * from.dim[2] + k] = field(x);
    }
    from.values = fv.data();

    Alignment al;
    al.R = rotation(0.2f, 0.5f, -0.4f);
    al.t = {1.0f, -0.5f, 2.0f};

    Grid to;
    to.dim[0] = 16; to.dim[1] = 16; to.dim[2] = 16;
    to.origin = {-4.0f, -3.0f, -2.0f};
    to.basis[0] = {0.6f, 0.0f, 0.0f};
    to.basis[1] = {0.0f, 0.6f, 0.0f};
    to.basis[2] = {0.0f, 0.0f, 0.6f};
    std::vector<float> out((size_t)16 * 16 * 16);
    const double covered = resample(out.data(), to, from, al);
    EXPECT_GT(covered, 0.2);
    EXPECT_LT(covered, 1.0);
    // Where from reaches, the field at R^T (p - t); elsewhere 0
    md_float3x3_t B = {};
    for (int a = 0; a < 3; ++a) B.col[a] = from.basis[a];
    const md_float3x3_t Binv = md_float3x3_inverse(B);
    size_t inside = 0, checked = 0;
    for (uint32_t i = 0; i < 16; ++i) for (uint32_t j = 0; j < 16; ++j) for (uint32_t k = 0; k < 16; ++k) {
        const md_float3_t p = md_float3_add(to.origin, md_float3_add(md_float3_mul1(to.basis[0], i + 0.5f), md_float3_add(md_float3_mul1(to.basis[1], j + 0.5f), md_float3_mul1(to.basis[2], k + 0.5f))));
        const md_float3_t q = md_float3x3_mul_float3(md_float3x3_transpose(al.R), md_float3_sub(p, al.t));
        const md_float3_t f = md_float3_sub(md_float3x3_mul_float3(Binv, md_float3_sub(q, from.origin)), md_float3_set1(0.5f));
        const float v = out[((size_t)i * 16 + j) * 16 + k];
        // Within the outer centres, exact; past them by up to half a voxel, the outer voxels' values; beyond, 0
        const bool in = f.x >= 0 && f.y >= 0 && f.z >= 0 && f.x <= from.dim[0] - 1 && f.y <= from.dim[1] - 1 && f.z <= from.dim[2] - 1;
        const bool out_ = f.x < -0.5f || f.y < -0.5f || f.z < -0.5f || f.x > from.dim[0] - 0.5f || f.y > from.dim[1] - 0.5f || f.z > from.dim[2] - 0.5f;
        if (in) { EXPECT_NEAR(field(q), v, 1e-3f); inside += 1; }
        if (out_) EXPECT_EQ(0.0f, v);
        checked += 1;
    }
    EXPECT_GT(inside, 500u);
}

// A box turned and moved in the world, clipped to part of itself by the planes of its sides in its own frame (a base
// taking that to the world): of points of an axis aligned texture space about it, those the planes keep, taken into
// that space (plane_transform), are those within the part, and none past a side at the box's face is cut
UTEST(density_volume_core, box_side_planes) {
    // The space: a 30 Å cube at (-15, -12, -10)
    md_float4x4_t S = md_float4x4_ident();
    for (int k = 0; k < 3; ++k) S.col[k].elem[k] = 30.0f;
    S.col[3] = md_float4_t{-15.0f, -12.0f, -10.0f, 1.0f};
    // The box: 10 x 14 x 8 Å, turned about z by 30 degrees and about x by 20, its corner at (-3, 2, -1)
    const float c1 = cosf(0.5235988f), s1 = sinf(0.5235988f), c2 = cosf(0.3490659f), s2 = sinf(0.3490659f);
    md_float4x4_t Rz = md_float4x4_ident(), Rx = md_float4x4_ident();
    Rz.col[0] = md_float4_t{c1, s1, 0, 0}; Rz.col[1] = md_float4_t{-s1, c1, 0, 0};
    Rx.col[1] = md_float4_t{0, c2, s2, 0}; Rx.col[2] = md_float4_t{0, -s2, c2, 0};
    md_float4x4_t D = md_float4x4_ident();
    D.col[0].x = 10.0f; D.col[1].y = 14.0f; D.col[2].z = 8.0f;
    // its own frame (texture to it: Bl) and its base (to the world: L)
    md_float4x4_t Bl = D;
    Bl.col[3] = md_float4_t{1.0f, -2.0f, 0.5f, 1.0f};
    md_float4x4_t L = Rz * Rx;
    L.col[3] = md_float4_t{-4.0f, 4.0f, -1.5f, 1.0f};
    const md_float4x4_t B = L * Bl;
    const md_float4x4_t Binv = md_float4x4_inverse(B);

    struct Case { md_float3_t lo, hi; uint32_t planes; };
    const Case cases[] = {
        {{0, 0, 0}, {1, 1, 1}, 0},
        {{0.2f, 0, 0}, {1, 1, 1}, 1},
        {{0.1f, 0.25f, 0.3f}, {0.8f, 0.9f, 0.6f}, 6},
        {{0, 0.4f, 0}, {1, 1, 0.7f}, 2},
    };
    uint32_t seed = 12345;
    auto rnd = [&]() { seed = seed * 1664525u + 1013904223u; return (float)(seed >> 8) / 16777216.0f; };
    for (const Case& c : cases) {
        md_float4_t local[6], pl[6];
        const uint32_t n = density_volume::box_side_planes(local, Bl, c.lo, c.hi, false);
        EXPECT_EQ(c.planes, n);
        // its own frame to the texture space: S^-1 L
        for (uint32_t q = 0; q < n; ++q) {
            pl[q] = density_volume::plane_transform(local[q], md_float4x4_inverse(S) * L);
            EXPECT_NEAR(1.0f, sqrtf(local[q].x * local[q].x + local[q].y * local[q].y + local[q].z * local[q].z), 1e-5f);
        }
        uint32_t kept = 0, wrong = 0;
        for (int i = 0; i < 20000; ++i) {
            const md_float3_t x = {rnd(), rnd(), rnd()};
            bool in = true;
            for (uint32_t q = 0; q < n; ++q) in = in && (pl[q].x * x.x + pl[q].y * x.y + pl[q].z * x.z + pl[q].w >= 0.0f);
            // Where it is in the box's texture space: within the part, on the sides that are cut
            const md_float3_t w = md_float4x4_mul_float3(S, x, 1.0f);
            const md_float3_t u = md_float4x4_mul_float3(Binv, w, 1.0f);
            bool want = true;
            for (int k = 0; k < 3; ++k) {
                if (c.lo.elem[k] > 0.0f && u.elem[k] < c.lo.elem[k]) want = false;
                if (c.hi.elem[k] < 1.0f && u.elem[k] > c.hi.elem[k]) want = false;
            }
            kept += in;
            wrong += in != want;
        }
        EXPECT_EQ(0u, wrong);
        if (n) EXPECT_GT(kept, 50u);
    }
}

// Every side of a box, facing in: the box's own corners kept, points just outside each side not
UTEST(density_volume_core, box_side_planes_all) {
    md_float4x4_t B = md_float4x4_ident();
    B.col[0] = md_float4_t{6.0f, 1.0f, 0.0f, 0.0f};      // a sheared box
    B.col[1] = md_float4_t{0.5f, 5.0f, 0.0f, 0.0f};
    B.col[2] = md_float4_t{0.0f, 1.0f, 4.0f, 0.0f};
    B.col[3] = md_float4_t{2.0f, -1.0f, 3.0f, 1.0f};
    md_float4_t pl[6];
    ASSERT_EQ(6u, density_volume::box_side_planes(pl, B, {0, 0, 0}, {1, 1, 1}, true));
    for (int c = 0; c < 27; ++c) {
        const float u[3] = {0.5f * (float)(c % 3), 0.5f * (float)((c / 3) % 3), 0.5f * (float)(c / 9)};
        for (int out = 0; out < 2; ++out) {
            md_float3_t t = {u[0], u[1], u[2]};
            // pushed out of the box along the axes it is on a face of
            for (int k = 0; out && k < 3; ++k) {
                if (t.elem[k] == 0.0f) t.elem[k] = -0.01f;
                else if (t.elem[k] == 1.0f) t.elem[k] = 1.01f;
            }
            const bool on_face = u[0] != 0.5f || u[1] != 0.5f || u[2] != 0.5f;
            const md_float3_t x = md_float4x4_mul_float3(B, t, 1.0f);
            bool in = true;
            for (int q = 0; q < 6; ++q) in = in && pl[q].x * x.x + pl[q].y * x.y + pl[q].z * x.z + pl[q].w >= -1e-4f;
            EXPECT_EQ(!(out && on_face), in);
        }
    }
}
