#include "utest.h"
#include <density_cache.h>
#include <loader.h>
#include <task_system.h>

#include <md_system.h>
#include <md_qm.h>
#include <md_gto.h>
#include <md_gto_dmat.h>
#include <core/md_allocator.h>
#include <core/md_str.h>
#include <core/md_unit.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <vector>

// The pool, once for the process (it has no re-entrant initialize): whichever test brings it up first
static void density_test_task_system() {
    if (!task_system::executor()) {
        task_system::initialize(4);
        atexit([]() { task_system::shutdown(); });
    }
}

// A density's tiles: built from its factors (here an SCF density's orbitals) once (the same as md_gto_dmat_t's own build), handed out again while the
// orbitals and the atoms' places hold, built again once an atom has moved more than half the margin
UTEST(density_cache, tiles_are_built_once_and_follow_the_atoms) {
    density_test_task_system();
    const md_str_t file = MD_STR_LIT(VIAMD_TEST_DATA_DIR "/molden/h2o_ccpvdz.molden");
    loader::LoaderState reader = {};
    loader::init(&reader, file);
    md_allocator_i* heap = md_get_heap_allocator();
    md_system_t sys = {.alloc = heap};
    md_system_state_t state = {.alloc = heap};
    ASSERT_TRUE(loader::load(&sys, &state, file, reader));
    md_gto_basis_t basis = {};
    ASSERT_TRUE(md_gto_basis_extract_attributes(&basis, &sys.attributes, heap));
    const size_t na = md_gto_basis_num_atoms(&basis);
    float* xyz = (float*)md_alloc(heap, sizeof(float) * 3 * na);
    double* c = (double*)md_alloc(heap, sizeof(double) * 3 * na);
    const md_attribute_t* ca = md_attributes_find(&sys.attributes, MD_STR_LIT("qm/atom/coordinate"));     // Angstrom
    ASSERT_TRUE(ca != nullptr);
    ASSERT_EQ(3 * na, md_attribute_extract_f64(c, 3 * na, &sys.attributes, ca, md_attribute_slice_all(), md_unit_none()));
    for (size_t i = 0; i < 3 * na; ++i) xyz[i] = (float)(c[i] * 1.8897261246257702);

    md_str_t path = MD_STR_LIT("orbital/total/density");
    if (!md_qm_density_factors_available(&sys, path)) path = MD_STR_LIT("orbital/alpha/density");
    DensityCache* cache = density_cache_create();
    std::shared_ptr<const DensityTiles> a = density_cache_tiles(cache, sys, path, nullptr, &basis, xyz, 0);
    ASSERT_TRUE(a != nullptr);
    EXPECT_EQ(DENSITY_TILES_CUTOFF, a->dm.cutoff);
    EXPECT_EQ(DENSITY_TILES_MARGIN, a->dm.margin);
    EXPECT_EQ(sizeof(double) * 256 * a->dm.num_tiles, density_cache_bytes(cache));

    // the same as a build of its own
    double* rows = nullptr; double* w = nullptr; size_t nao = 0;
    const size_t nmo = md_qm_density_orbitals(&rows, &w, &nao, &sys, path, heap);
    ASSERT_GT(nmo, 0u);
    md_gto_dmat_t ref = {};
    const md_gto_dmat_desc_t desc = { .basis = &basis, .atom_xyz = xyz, .cutoff = DENSITY_TILES_CUTOFF, .margin = DENSITY_TILES_MARGIN };
    ASSERT_TRUE(md_gto_dmat_init(&ref, &desc, heap));
    ASSERT_TRUE(md_gto_dmat_build(&ref, rows, nao, 1, w, nmo, nullptr));
    ASSERT_EQ(ref.num_tiles, a->dm.num_tiles);
    EXPECT_EQ(0, memcmp(ref.tiles, a->dm.tiles, sizeof(double) * 256 * ref.num_tiles));

    // within half the margin: the same tiles; past it: built again
    xyz[0] += 0.4f;
    EXPECT_EQ(a.get(), density_cache_tiles(cache, sys, path, nullptr, &basis, xyz, 0).get());
    xyz[0] += 0.2f;
    std::shared_ptr<const DensityTiles> b = density_cache_tiles(cache, sys, path, nullptr, &basis, xyz, 0);
    ASSERT_TRUE(b != nullptr);
    EXPECT_NE(a.get(), b.get());
    EXPECT_EQ(sizeof(double) * 256 * b->dm.num_tiles, density_cache_bytes(cache));     // one entry per path

    // no factors for that density: none
    EXPECT_TRUE(density_cache_tiles(cache, sys, MD_STR_LIT("orbital/no/density"), nullptr, &basis, xyz, 0) == nullptr);

    density_cache_clear(cache);
    EXPECT_EQ(0u, density_cache_bytes(cache));
    density_cache_destroy(cache);
    md_gto_dmat_free(&ref);
    md_free(heap, rows, sizeof(double) * nmo * nao);
    md_free(heap, w, sizeof(double) * nmo);
    md_free(heap, xyz, sizeof(float) * 3 * na);
    md_free(heap, c, sizeof(double) * 3 * na);
    md_gto_basis_free(&basis, heap);
    md_system_state_free(&state);
    md_system_free(&sys);
}

// Tiles that were kept with the results are taken in place of a build, while the atoms are where they were made and the
// orbitals are not newer than them
UTEST(density_cache, kept_tiles_are_taken) {
    density_test_task_system();
    const md_str_t file = MD_STR_LIT(VIAMD_TEST_DATA_DIR "/molden/h2o_ccpvdz.molden");
    loader::LoaderState reader = {};
    loader::init(&reader, file);
    md_allocator_i* heap = md_get_heap_allocator();
    md_system_t sys = {.alloc = heap};
    md_system_state_t state = {.alloc = heap};
    ASSERT_TRUE(loader::load(&sys, &state, file, reader));
    md_gto_basis_t basis = {};
    ASSERT_TRUE(md_gto_basis_extract_attributes(&basis, &sys.attributes, heap));
    const size_t na = md_gto_basis_num_atoms(&basis);
    std::vector<double> c(3 * na);
    std::vector<float> xyz(3 * na);
    const md_attribute_t* ca = md_attributes_find(&sys.attributes, MD_STR_LIT("qm/atom/coordinate"));     // Angstrom
    ASSERT_TRUE(ca != nullptr);
    ASSERT_EQ(3 * na, md_attribute_extract_f64(c.data(), 3 * na, &sys.attributes, ca, md_attribute_slice_all(), md_unit_none()));
    for (size_t i = 0; i < 3 * na; ++i) xyz[i] = (float)(c[i] * 1.8897261246257702);

    const bool total = md_qm_density_factors_available(&sys, MD_STR_LIT("orbital/total/density"));
    const md_str_t path = total ? MD_STR_LIT("orbital/total/density") : MD_STR_LIT("orbital/alpha/density");
    const md_str_t kept = total ? MD_STR_LIT("orbital/total/density/tiles") : MD_STR_LIT("orbital/alpha/density/tiles");
    DensityCache* cache = density_cache_create();
    std::shared_ptr<const DensityTiles> built = density_cache_tiles(cache, sys, path, nullptr, &basis, xyz.data(), 0);
    ASSERT_TRUE(built != nullptr);

    // in coarse steps, by which they are known from those that are built, and without a margin, as they are kept
    md_gto_dmat_t dm = {};
    const md_gto_dmat_desc_t desc = { .basis = &basis, .atom_xyz = xyz.data(), .cutoff = DENSITY_TILES_CUTOFF, .margin = 0.0 };
    ASSERT_TRUE(md_gto_dmat_init(&dm, &desc, heap));
    ASSERT_TRUE(md_qm_density_dmat_build(&dm, &sys, path, nullptr, 0, nullptr) > 0);
    const double step = 1.0 / 1024.0;
    std::vector<uint32_t> words(md_gto_dmat_pack_size(&dm, step));
    ASSERT_GT(words.size(), 0u);
    md_gto_dmat_pack(words.data(), &dm, step);
    const md_attribute_format_t format = { .type = MD_ATTRIBUTE_TYPE_U32, .components = 1, .rank = 1, .shape = { (uint32_t)words.size() } };
    ASSERT_TRUE(md_qm_publish(&sys, kept, MD_STR_LIT("Tiles"), md_unit_none(), format, words.data(), sizeof(uint32_t) * words.size()) != MD_ATTRIBUTE_INVALID);

    density_cache_clear(cache);
    std::shared_ptr<const DensityTiles> a = density_cache_tiles(cache, sys, path, nullptr, &basis, xyz.data(), 0);
    ASSERT_TRUE(a != nullptr);
    ASSERT_EQ(dm.num_tiles, a->dm.num_tiles);
    double worst = 0.0, off = 0.0;
    for (size_t i = 0; i < 256 * (size_t)dm.num_tiles; ++i) {
        worst = fmax(worst, fabs(a->dm.tiles[i] - dm.tiles[i]));
        off   = fmax(off, fabs(a->dm.tiles[i] / step - round(a->dm.tiles[i] / step)));
    }
    EXPECT_TRUE(worst > 0.0 && worst <= 0.5 * step);
    EXPECT_EQ(0.0, off);

    // asked for where the atoms are but for some rounding: the same ones. Where they have moved: built, with the margin
    std::vector<float> moved = xyz;
    moved[1] += 2.0e-4f;
    EXPECT_EQ(a.get(), density_cache_tiles(cache, sys, path, nullptr, &basis, moved.data(), 0).get());
    moved[1] += 0.1f;
    std::shared_ptr<const DensityTiles> b = density_cache_tiles(cache, sys, path, nullptr, &basis, moved.data(), 0);
    ASSERT_TRUE(b != nullptr);
    EXPECT_EQ(DENSITY_TILES_MARGIN, b->dm.margin);
    moved[1] += 0.1f;
    EXPECT_EQ(b.get(), density_cache_tiles(cache, sys, path, nullptr, &basis, moved.data(), 0).get());

    // other orbitals than when they were kept: built from those
    const md_attribute_t* coeff = md_attributes_find(&sys.attributes, MD_STR_LIT("orbital/alpha/coefficient"));
    ASSERT_TRUE(coeff != nullptr);
    ASSERT_TRUE(md_attributes_touch(&sys.attributes, coeff->id) != 0);
    std::shared_ptr<const DensityTiles> d = density_cache_tiles(cache, sys, path, nullptr, &basis, xyz.data(), 0);
    ASSERT_TRUE(d != nullptr);
    ASSERT_EQ(built->dm.num_tiles, d->dm.num_tiles);
    EXPECT_EQ(0, memcmp(built->dm.tiles, d->dm.tiles, sizeof(double) * 256 * built->dm.num_tiles));

    density_cache_destroy(cache);
    md_gto_dmat_free(&dm);
    md_gto_basis_free(&basis, heap);
    md_system_state_free(&state);
    md_system_free(&sys);
}

// The build at load (density_cache_preload): on the pool, into the cache, where a consumer at the same places then
// finds it
UTEST(density_cache, preload_builds_the_tiles_on_the_pool) {
    density_test_task_system();
    const md_str_t file = MD_STR_LIT(VIAMD_TEST_DATA_DIR "/molden/h2o_ccpvdz.molden");
    loader::LoaderState reader = {};
    loader::init(&reader, file);
    md_allocator_i* heap = md_get_heap_allocator();
    md_system_t sys = {.alloc = heap};
    md_system_state_t state = {.alloc = heap};
    ASSERT_TRUE(loader::load(&sys, &state, file, reader));
    md_gto_basis_t basis = {};
    ASSERT_TRUE(md_gto_basis_extract_attributes(&basis, &sys.attributes, heap));
    const size_t na = md_gto_basis_num_atoms(&basis);
    md_float3_t* xyz = (md_float3_t*)md_alloc(heap, sizeof(md_float3_t) * na);
    double* c = (double*)md_alloc(heap, sizeof(double) * 3 * na);
    const md_attribute_t* ca = md_attributes_find(&sys.attributes, MD_STR_LIT("qm/atom/coordinate"));     // Angstrom
    ASSERT_TRUE(ca != nullptr);
    ASSERT_EQ(3 * na, md_attribute_extract_f64(c, 3 * na, &sys.attributes, ca, md_attribute_slice_all(), md_unit_none()));
    for (size_t i = 0; i < na; ++i) {
        xyz[i] = {(float)(c[3 * i + 0] * 1.8897261246257702), (float)(c[3 * i + 1] * 1.8897261246257702), (float)(c[3 * i + 2] * 1.8897261246257702)};
    }

    md_str_t path = MD_STR_LIT("orbital/total/density");
    if (!md_qm_density_factors_available(&sys, path)) path = MD_STR_LIT("orbital/alpha/density");
    DensityCache* cache = density_cache_create();
    density_cache_preload(cache, sys, path, xyz, na);
    task_system::wait_all();
    const size_t bytes = density_cache_bytes(cache);
    EXPECT_GT(bytes, 0u);
    std::shared_ptr<const DensityTiles> a = density_cache_tiles(cache, sys, path, nullptr, &basis, xyz[0].elem, sizeof(md_float3_t));
    ASSERT_TRUE(a != nullptr);
    EXPECT_EQ(sizeof(double) * 256 * a->dm.num_tiles, bytes);     // the preloaded one, not a second
    EXPECT_EQ(a.get(), density_cache_tiles(cache, sys, path, nullptr, &basis, xyz[0].elem, sizeof(md_float3_t)).get());

    density_cache_clear(cache);
    density_cache_preload(cache, sys, MD_STR_LIT("orbital/no/density"), xyz, na);      // no orbitals for it: nothing kept
    task_system::wait_all();
    EXPECT_EQ(0u, density_cache_bytes(cache));
    density_cache_preload(cache, sys, path, nullptr, 0);                               // no places: nothing started
    task_system::wait_all();
    EXPECT_EQ(0u, density_cache_bytes(cache));

    // cancelled (a load), before it began or part of the way: all of the tiles kept or none, and who asks next gets them
    for (int i = 0; i < 50; ++i) {
        density_cache_clear(cache);
        density_cache_preload(cache, sys, path, xyz, na);
        task_system::cancel_all();
        task_system::wait_all();
        const size_t kept = density_cache_bytes(cache);
        EXPECT_TRUE(kept == 0u || kept == bytes);
        std::shared_ptr<const DensityTiles> t = density_cache_tiles(cache, sys, path, nullptr, &basis, xyz[0].elem, sizeof(md_float3_t));
        ASSERT_TRUE(t != nullptr);
        ASSERT_EQ(a->dm.num_tiles, t->dm.num_tiles);
        EXPECT_EQ(0, memcmp(a->dm.tiles, t->dm.tiles, sizeof(double) * 256 * a->dm.num_tiles));
    }

    density_cache_destroy(cache);
    md_free(heap, xyz, sizeof(md_float3_t) * na);
    md_free(heap, c, sizeof(double) * 3 * na);
    md_gto_basis_free(&basis, heap);
    md_system_state_free(&state);
    md_system_free(&sys);
}

// An excited state's densities: tiles of the state's factors (md_qm_density_factors, sliced by the state), an entry of
// their own beside the SCF densities'. (The test files hold one state each: that the DENSITY_CACHE_MAX_SLICED last
// used are kept is not tried here.) The states come from a VeloxChem file, whose reader needs HDF5 (VIAMD_ENABLE_QM).
#if MD_HDF5
UTEST(density_cache, excited_state_tiles_are_of_the_states_factors) {
    density_test_task_system();
    const md_str_t file = MD_STR_LIT(VIAMD_TEST_DATA_DIR "/vlx/h2o.h5");
    loader::LoaderState reader = {};
    loader::init(&reader, file);
    md_allocator_i* heap = md_get_heap_allocator();
    md_system_t sys = {.alloc = heap};
    md_system_state_t state = {.alloc = heap};
    ASSERT_TRUE(loader::load(&sys, &state, file, reader));
    md_gto_basis_t basis = {};
    ASSERT_TRUE(md_gto_basis_extract_attributes(&basis, &sys.attributes, heap));
    const size_t na = md_gto_basis_num_atoms(&basis);
    float* xyz = (float*)md_alloc(heap, sizeof(float) * 3 * na);
    double* c = (double*)md_alloc(heap, sizeof(double) * 3 * na);
    const md_attribute_t* ca = md_attributes_find(&sys.attributes, MD_STR_LIT("qm/atom/coordinate"));     // Angstrom
    ASSERT_TRUE(ca != nullptr);
    ASSERT_EQ(3 * na, md_attribute_extract_f64(c, 3 * na, &sys.attributes, ca, md_attribute_slice_all(), md_unit_none()));
    for (size_t i = 0; i < 3 * na; ++i) xyz[i] = (float)(c[i] * 1.8897261246257702);

    static const md_str_t paths[3] = {
        MD_STR_INIT("vlx/rsp/transition_density/attachment"), MD_STR_INIT("vlx/rsp/transition_density/detachment"),
        MD_STR_INIT("vlx/rsp/transition_density/difference"),
    };
    const md_attribute_slice_t slice = md_attribute_slice_1(0);
    DensityCache* cache = density_cache_create();
    std::shared_ptr<const DensityTiles> t[3];
    for (int k = 0; k < 3; ++k) {
        ASSERT_TRUE(md_qm_density_factors_available(&sys, paths[k]));
        t[k] = density_cache_tiles(cache, sys, paths[k], &slice, &basis, xyz, 0);
        ASSERT_TRUE(t[k] != nullptr);
        // the same as a build of the state's factors
        double* rows = nullptr; double* w = nullptr; size_t nao = 0;
        const size_t n = md_qm_density_factors(&rows, &w, &nao, &sys, paths[k], &slice, heap);
        ASSERT_GT(n, 0u);
        md_gto_dmat_t ref = {};
        const md_gto_dmat_desc_t desc = { .basis = &basis, .atom_xyz = xyz, .cutoff = DENSITY_TILES_CUTOFF, .margin = DENSITY_TILES_MARGIN };
        ASSERT_TRUE(md_gto_dmat_init(&ref, &desc, heap));
        ASSERT_TRUE(md_gto_dmat_build(&ref, rows, nao, 1, w, n, nullptr));
        ASSERT_EQ(ref.num_tiles, t[k]->dm.num_tiles);
        EXPECT_EQ(0, memcmp(ref.tiles, t[k]->dm.tiles, sizeof(double) * 256 * ref.num_tiles));
        md_gto_dmat_free(&ref);
        md_free(heap, rows, sizeof(double) * n * nao);
        md_free(heap, w, sizeof(double) * n);
        // kept: handed out again
        EXPECT_EQ(t[k].get(), density_cache_tiles(cache, sys, paths[k], &slice, &basis, xyz, 0).get());
    }
    // the difference is the attachment less the detachment
    double worst = 0.0;
    for (size_t i = 0; i < 256 * t[0]->dm.num_tiles; ++i) {
        worst = fmax(worst, fabs(t[2]->dm.tiles[i] - (t[0]->dm.tiles[i] - t[1]->dm.tiles[i])));
    }
    EXPECT_LT(worst, 1.0e-12);
    // a state the file does not have: none, and no slice is not the state's
    const md_attribute_slice_t past = md_attribute_slice_1(1000);
    EXPECT_TRUE(density_cache_tiles(cache, sys, paths[0], &past, &basis, xyz, 0) == nullptr);
    // an SCF density beside them
    md_str_t scf = MD_STR_LIT("orbital/total/density");
    if (!md_qm_density_factors_available(&sys, scf)) scf = MD_STR_LIT("orbital/alpha/density");
    ASSERT_TRUE(density_cache_tiles(cache, sys, scf, nullptr, &basis, xyz, 0) != nullptr);
    EXPECT_EQ(4 * sizeof(double) * 256 * t[0]->dm.num_tiles, density_cache_bytes(cache));

    density_cache_destroy(cache);
    md_free(heap, xyz, sizeof(float) * 3 * na);
    md_free(heap, c, sizeof(double) * 3 * na);
    md_gto_basis_free(&basis, heap);
    md_system_state_free(&state);
    md_system_free(&sys);
}
#endif
