#include "utest.h"
#include <loader.h>
#include <task_system.h>

#include <md_gto.h>
#include <md_gto_iso.h>
#include <md_qm.h>
#include <md_system.h>
#include <core/md_allocator.h>
#include <core/md_os.h>
#include <core/md_str.h>
#include <core/md_unit.h>

#include <atomic>
#include <stdlib.h>
#include <string.h>

// The isosurfaces of iso_meshes.cpp without a GPU: mdlib makes them, its loops on the pool (task_system::executor)

static bool same_mesh(const md_gto_iso_mesh_t& a, const md_gto_iso_mesh_t& b) {
    return a.vertex_count == b.vertex_count && a.index_count == b.index_count
        && memcmp(a.sheet_vertex_count, b.sheet_vertex_count, sizeof(a.sheet_vertex_count)) == 0
        && memcmp(a.position, b.position, sizeof(float) * 3 * a.vertex_count) == 0
        && memcmp(a.normal, b.normal, sizeof(float) * 3 * a.vertex_count) == 0
        && memcmp(a.index, b.index, sizeof(uint32_t) * a.index_count) == 0;
}

// The same surfaces over the pool as on one thread, from the main thread and from a job; and none of a job that was cancelled
UTEST(viamd_iso_threads, the_same_over_the_pool_and_none_when_cancelled) {
    if (!task_system::executor()) {     // once for the process: whichever test brings it up first
        task_system::initialize(4);
        atexit([]() { task_system::shutdown(); });
    }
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
    double* rows = nullptr; double* w = nullptr; size_t nao = 0;
    const size_t nmo = md_qm_density_orbitals(&rows, &w, &nao, &sys, path, heap);
    ASSERT_GT(nmo, 0u);
    md_gto_iso_field_t* field[2] = {
        md_gto_iso_field_create(&basis, xyz, 0, rows + (nmo - 1) * nao, heap),              // an orbital, on both sides of 0
        md_gto_iso_field_create_products(&basis, xyz, 0, rows, nullptr, w, nmo, heap),      // and the density
    };
    const double iso[2] = {0.05, 0.002};

    for (int k = 0; k < 2; ++k) {
        ASSERT_TRUE(field[k] != nullptr);
        md_gto_iso_cache_desc_t cd = {};
        cd.cell_size = 0.2;
        cd.iso_min = iso[k] * 0.5;
        cd.iso_max = iso[k] * 4.0;
        md_gto_iso_mesh_desc_t md = {};
        md.iso = iso[k];
        md.project_iterations = 8;
        md.relax_iterations = 3;
        md.split_tol = 0.05 * cd.cell_size;
        md_gto_iso_cache_t* ref_cache = md_gto_iso_cache_create(field[k], &cd, heap);
        ASSERT_TRUE(ref_cache != nullptr);
        md_gto_iso_mesh_t ref = {};
        ASSERT_TRUE(md_gto_iso_mesh_extract(&ref, ref_cache, &md, heap));
        ASSERT_GT(ref.index_count, 0u);

        cd.executor = md.executor = task_system::executor();
        const auto check = [&]() {
            md_gto_iso_cache_t* cache = md_gto_iso_cache_create(field[k], &cd, heap);
            md_gto_iso_mesh_t mesh = {};
            const bool ok = cache && md_gto_iso_mesh_extract(&mesh, cache, &md, heap) && same_mesh(mesh, ref);
            md_gto_iso_mesh_free(&mesh);
            md_gto_iso_cache_destroy(cache);
            return ok;
        };
        EXPECT_TRUE(check());
        bool in_job = false;
        task_system::Job job;
        job.start({}, [&]() { in_job = check(); });
        job.wait();
        EXPECT_TRUE(in_job);

        std::atomic<bool> began(false);
        bool no_cache = false, no_mesh = false;
        job.start({}, [&]() {
            began = true;
            while (!task_system::cancelled()) md_thread_sleep(1);
            no_cache = md_gto_iso_cache_create(field[k], &cd, heap) == nullptr;
            md_gto_iso_mesh_t mesh = {};
            no_mesh = !md_gto_iso_mesh_extract(&mesh, ref_cache, &md, heap) && mesh.position == nullptr && mesh.vertex_count == 0;
        });
        while (!began) md_thread_sleep(1);
        job.cancel();
        job.wait();
        EXPECT_TRUE(no_cache);
        EXPECT_TRUE(no_mesh);

        md_gto_iso_mesh_free(&ref);
        md_gto_iso_cache_destroy(ref_cache);
        md_gto_iso_field_destroy(field[k]);
    }

    md_free(heap, rows, sizeof(double) * nmo * nao);
    md_free(heap, w, sizeof(double) * nmo);
    md_free(heap, xyz, sizeof(float) * 3 * na);
    md_free(heap, c, sizeof(double) * 3 * na);
    md_gto_basis_free(&basis, heap);
    md_system_state_free(&state);
    md_system_free(&sys);
}
