#include <iso_meshes.h>

#include <viamd.h>
#include <representation.h>
#include <task_system.h>
#include <surface_field.h>
#include <gostshyp.h>
#include <density_cache.h>

#include <md_gto_iso.h>
#include <md_qm.h>
#include <core/md_allocator.h>
#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_os.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <stdlib.h>
#include <mutex>
#include <vector>

// Newton steps onto the surface, tangential relaxation passes, and how far the surface may be from an edge's middle, in
// cells, before the edge is split: display quality (md_gto_iso_mesh_desc_t)
static constexpr uint32_t PROJECT_ITERATIONS = 8;
static constexpr uint32_t RELAX_ITERATIONS   = 3;
static constexpr double   SPLIT_CELLS        = 0.05;

md_float4x4_t iso_meshes_model_matrix() {
    const float s = (float)BOHR_TO_ANGSTROM;
    return md_float4x4_scale(s, s, s);
}

double iso_meshes_cell_size(VolumeResolution resolution) {
    switch (resolution) {
    case VolumeResolution::Low:  return 0.30;
    case VolumeResolution::High: return 0.12;
    case VolumeResolution::Mid:
    default:                     return 0.20;
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Fields
// ---------------------------------------------------------------------------------------------------------------

struct FieldContext {
    md_gto_basis_t basis = {};
    const md_float3_t*  atom_xyz = nullptr;   // bohr
    size_t         num_atoms = 0;
};

// The current frame's: what the public functions below make fields of
static IsoFieldGeometry current_geometry(md_temp_scope_t temp, const ApplicationState* state) {
    IsoFieldGeometry g;
    g.sys = &state->mold.sys;
    g.atom_xyz = basis_atom_positions_extract(&g.num_atoms, temp, state->mold.sys, state->mold.state);
    return g;
}

static bool field_context(FieldContext* ctx, md_temp_scope_t temp, const IsoFieldGeometry& g) {
    if (!g.sys || !md_gto_basis_extract_attributes(&ctx->basis, &g.sys->attributes, md_temp_allocator(temp))) {
        return false;
    }
    ctx->atom_xyz = g.atom_xyz;
    ctx->num_atoms = g.num_atoms;
    if (!ctx->atom_xyz || ctx->num_atoms != md_gto_basis_num_atoms(&ctx->basis)) {
        MD_LOG_ERROR("Isosurface meshes: the basis and the atom positions do not agree");
        return false;
    }
    return true;
}

static md_gto_iso_field_t* field_create_orbital(const IsoFieldGeometry& g, md_str_t coefficient_path, const md_attribute_slice_t* slice) {
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    FieldContext ctx;
    if (!field_context(&ctx, temp, g)) return nullptr;
    size_t num_ao = 0;
    const double* coeffs = orbital_coefficients_extract(&num_ao, temp, *g.sys, coefficient_path, slice);
    if (!coeffs) return nullptr;
    if (num_ao != md_gto_basis_num_ao(&ctx.basis)) {
        MD_LOG_ERROR("Isosurface meshes: the basis spans %zu atomic orbitals and '" MD_STR_FMT "' %zu", md_gto_basis_num_ao(&ctx.basis), MD_STR_ARG(coefficient_path), num_ao);
        return nullptr;
    }
    return md_gto_iso_field_create(&ctx.basis, (const float*)ctx.atom_xyz, sizeof(md_float3_t), coeffs, md_get_heap_allocator());
}

md_gto_iso_field_t* iso_field_create_orbital(const ApplicationState* state, md_str_t coefficient_path, const md_attribute_slice_t* slice) {
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    return field_create_orbital(current_geometry(temp, state), coefficient_path, slice);
}

md_gto_iso_field_t* iso_field_create_coefficients(const IsoFieldGeometry& g, const double* coeffs, size_t num_ao) {
    if (!coeffs || num_ao == 0) return nullptr;
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    FieldContext ctx;
    if (!field_context(&ctx, temp, g)) return nullptr;
    if (num_ao != md_gto_basis_num_ao(&ctx.basis)) {
        MD_LOG_ERROR("Isosurface meshes: the basis spans %zu atomic orbitals and the orbital %zu", md_gto_basis_num_ao(&ctx.basis), num_ao);
        return nullptr;
    }
    return md_gto_iso_field_create(&ctx.basis, (const float*)ctx.atom_xyz, sizeof(md_float3_t), coeffs, md_get_heap_allocator());
}

md_gto_iso_field_t* iso_field_create_products(const IsoFieldGeometry& g, const double* left, const double* right, const double* weight,
                                              size_t count, size_t num_ao) {
    if (!left || !weight || count == 0 || num_ao == 0) return nullptr;
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    FieldContext ctx;
    if (!field_context(&ctx, temp, g)) return nullptr;
    if (num_ao != md_gto_basis_num_ao(&ctx.basis)) {
        MD_LOG_ERROR("Isosurface meshes: the basis spans %zu atomic orbitals and the orbitals %zu", md_gto_basis_num_ao(&ctx.basis), num_ao);
        return nullptr;
    }
    return md_gto_iso_field_create_products(&ctx.basis, (const float*)ctx.atom_xyz, sizeof(md_float3_t), left, right, weight, count, md_get_heap_allocator());
}

// A density from the factors it is the sum of (md_qm_density_factors: an SCF density's orbitals, slice NULL; an
// excited state's attachment, detachment or difference factors, slice its state): the field takes them as they are,
// where from a matrix it would factorize it again, which for a protein's density is minutes rather than a second. Of
// more than DENSITY_FIELD_PRODUCTS_MAX of them, which the GPU evaluates in the D form from the density's tiles anyway,
// where g allows it: a field of those tiles (md_gto_iso_field_create_dmat), the cache's, into out_tiles, which the field
// needs as long as it lives: neither the factors nor a copy of them are held (a protein of 100k AOs: 16 GB of its
// occupied orbitals, twice). NULL when the system does not publish them, or the density is zero.
static md_gto_iso_field_t* field_create_density(const IsoFieldGeometry& g, md_str_t density_path, const md_attribute_slice_t* slice,
                                                std::shared_ptr<const void>* out_tiles) {
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    FieldContext ctx;
    if (!field_context(&ctx, temp, g)) return nullptr;
    bool nonnegative = false;
    const size_t num_factors = md_qm_density_factor_count(g.sys, density_path, slice, &nonnegative);
    if (num_factors == 0) return nullptr;
    if (num_factors > DENSITY_FIELD_PRODUCTS_MAX && g.density_tiles && g.density_cache && out_tiles) {
        std::shared_ptr<const DensityTiles> t = density_cache_tiles(g.density_cache, *g.sys, density_path, slice, &ctx.basis,
                                                                    (const float*)ctx.atom_xyz, sizeof(md_float3_t));
        if (!t) return nullptr;
        md_gto_iso_field_t* f = md_gto_iso_field_create_dmat(&ctx.basis, (const float*)ctx.atom_xyz, sizeof(md_float3_t), &t->dm, nonnegative,
                                                             md_get_heap_allocator());
        if (f) *out_tiles = std::move(t);
        return f;
    }
    double* rows = nullptr;
    double* weights = nullptr;
    size_t num_ao = 0;
    const size_t count = md_qm_density_factors(&rows, &weights, &num_ao, g.sys, density_path, slice, md_temp_allocator(temp));
    if (count == 0) return nullptr;
    if (num_ao != md_gto_basis_num_ao(&ctx.basis)) {
        MD_LOG_ERROR("Isosurface meshes: the basis spans %zu atomic orbitals and the factors of '" MD_STR_FMT "' %zu", md_gto_basis_num_ao(&ctx.basis), MD_STR_ARG(density_path), num_ao);
        return nullptr;
    }
    return md_gto_iso_field_create_products(&ctx.basis, (const float*)ctx.atom_xyz, sizeof(md_float3_t), rows, nullptr, weights, count, md_get_heap_allocator());
}

// Whether a density's field may be its tiles: they are extracted on the GPU only
static bool density_tiles_allowed(const ApplicationState* state) {
#if MD_ENABLE_GPU
    return state->gpu_device && state->gpu_stream;
#else
    (void)state;
    return false;
#endif
}

static void field_tiles_add(const md_gto_iso_field_t* f, std::shared_ptr<const void> tiles);

md_gto_iso_field_t* iso_field_create_density(ApplicationState* state, md_str_t density_path, const md_attribute_slice_t* slice) {
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    IsoFieldGeometry g = current_geometry(temp, state);
    g.density_cache = density_cache_of(state);
    g.density_tiles = density_tiles_allowed(state);
    std::shared_ptr<const void> tiles;
    md_gto_iso_field_t* f = field_create_density(g, density_path, slice, &tiles);
    if (f && tiles) field_tiles_add(f, std::move(tiles));
    return f;
}

// ---------------------------------------------------------------------------------------------------------------
// Meshes
// ---------------------------------------------------------------------------------------------------------------

#if MD_ENABLE_GPU
// The extraction under way, as a step job (task_system.h). Its mesh is the extraction's own until it is done: the step
// then takes it out (md_gto_iso_gpu_job_end) into mesh, which job_poll takes over; failed or cancelled, end drops the
// extraction, no mesh
struct IsoMeshJob {
    md_gto_iso_gpu_job_t* gpu = nullptr;
    md_gto_iso_gpu_mesh_t mesh = {};
    md_gpu_stream_t       stream = nullptr;
    task_system::Job      task;
};

// Drops the job under way, if any: what it made is lost, the mesh shown stays
static void job_cancel(IsoMeshes* m) {
    if (!m->job) return;
    IsoMeshJob* j = m->job;
    j->task.cancel();       // what it has in flight completes
    md_gto_iso_gpu_mesh_free(j->stream, &j->mesh);  // done before it was looked at: its mesh
    delete j;
    m->job = nullptr;
    m->job_key = 0;
    m->job_slots = 0;
}
#endif

// ---------------------------------------------------------------------------------------------------------------
// Made on worker threads
// ---------------------------------------------------------------------------------------------------------------
// A large density's field and its set on the device take seconds of CPU: the orbitals copied, the field made
// of them, and for a set of more functions than the factored kernels take the density matrix D = C W C^T and
// its upload (md_gto_iso_gpu_set_create). They are made by pool tasks, the set on a stream of its own that the
// task destroys once its uploads are done, while the meshes shown stay what they were.
//
// So is a mesh extracted on the CPU (without a device, or of fields the GPU path does not take).
//
// What a task reads must outlive it: the system's attributes do (a load waits for the pool), the positions are
// its own copy, and the fields a set or a mesh is made of are held for it - a field let go of while a set of it is being
// made (iso_field_release) goes when that task ends. A task whose result is no longer wanted is orphaned and
// cleaned up once it ends (iso_meshes_collect); nothing here waits for one, but iso_meshes_shutdown.

struct IsoBuild {
    enum Kind { Field, Set, Mesh } kind = Field;
    task_system::Job task;       // a cancelled one (a load) made nothing to be taken
    bool      orphan = false;    // nobody wants what it makes
    md_tick_t t0 = 0;
    uint64_t  key = 0;
    const md_system_t* sys = nullptr;
    md_float3_t*   xyz = nullptr;     // bohr, its copy
    size_t    num_atoms = 0;
    DensityCache* density_cache = nullptr;  // IsoFieldGeometry's
    bool      density_tiles = false;
    // Field
    FieldRef spec = {};
    md_gto_iso_field_t* field = nullptr;
    std::shared_ptr<const void> tiles;      // what a field of densities' tiles reads (field_create_density, LOL and ELF of tiles)
    // Set, Mesh
    const md_gto_iso_field_t* fields[ISO_MESHES_MAX_SLOTS] = {};
    uint32_t  num_fields = 0;
    // Mesh: the slots (of fields) extracted on the CPU, all in one mesh
    IsoMeshSlot slots[ISO_MESHES_MAX_SLOTS];
    double    cell_size = 0.0;
    uint64_t  key_any_iso = 0;      // the key without the isovalues
    bool      again = false;        // stopped by a load, not from the overlay (iso_meshes_interrupt)
    IsoMeshes::Caches caches;
    float*    position = nullptr;   // bohr, packed float3
    float*    normal = nullptr;
    uint32_t* index = nullptr;
    uint32_t  vertex_count = 0, index_count = 0;
    uint32_t  index_offset[ISO_MESHES_MAX_SLOTS][2] = {}, index_count_of[ISO_MESHES_MAX_SLOTS][2] = {};
    double    seconds = 0.0;
    bool      ok = false;
#if MD_ENABLE_GPU
    // The stream the set is made on, the task's; destroyed by the task once its work is done (giving back its
    // staging, the density matrix's upload: tens of ms on the GL thread). The GL thread's stream frees a set
    // nobody took.
    md_gpu_stream_t stream = nullptr;
    md_gpu_stream_t gl_stream = nullptr;
    void* set = nullptr;              // md_gto_iso_gpu_set_t
    std::shared_ptr<const void> keep[ISO_MESHES_MAX_SLOTS];    // what the fields' hints point at (iso_field_hold): the set's
#endif
};

// What the fields' hints on the device point at (iso_field_hold): main thread
static std::vector<std::pair<const md_gto_iso_field_t*, std::shared_ptr<const void>>> g_field_keep;

static std::shared_ptr<const void> field_keep(const md_gto_iso_field_t* f) {
    for (const auto& e : g_field_keep) if (e.first == f) return e.second;
    return {};
}

void iso_field_hold(const md_gto_iso_field_t* field, std::shared_ptr<const void> keep) {
    if (!field) return;
    for (auto& e : g_field_keep) {
        if (e.first == field) {
            e.second = std::move(keep);
            return;
        }
    }
    g_field_keep.push_back({field, std::move(keep)});
}

// Before the field goes, so that a field made later at its address is not taken for it
static void field_keep_remove(const md_gto_iso_field_t* f) {
    for (size_t i = 0; i < g_field_keep.size(); ++i) {
        if (g_field_keep[i].first == f) {
            g_field_keep[i] = std::move(g_field_keep.back());
            g_field_keep.pop_back();
            return;
        }
    }
}

// The host's tiles of the fields made of them (md_gto_iso_field_create_dmat), which they read for as long as they live:
// main thread
static std::vector<std::pair<const md_gto_iso_field_t*, std::shared_ptr<const void>>> g_field_tiles;

static void field_tiles_add(const md_gto_iso_field_t* f, std::shared_ptr<const void> tiles) {
    if (f && tiles) g_field_tiles.push_back({f, std::move(tiles)});
}

// When the field goes (its destruction reads none of them)
static void field_tiles_remove(const md_gto_iso_field_t* f) {
    for (size_t i = 0; i < g_field_tiles.size(); ++i) {
        if (g_field_tiles[i].first == f) {
            g_field_tiles[i] = std::move(g_field_tiles.back());
            g_field_tiles.pop_back();
            return;
        }
    }
}

static IsoBuild* g_builds[256];
static uint32_t  g_num_builds = 0;
static md_gto_iso_field_t* g_dead_fields[256];   // let go of while a set or a mesh of them was being made
static uint32_t  g_num_dead = 0;

static md_gto_iso_field_t* field_make(const IsoFieldGeometry& g, const FieldRef& spec, std::shared_ptr<const void>* out_tiles);
static bool extract_cpu(IsoBuild* b);

// Fields over a basis of their own rather than the system's (the GOSTSHYP wall's, on its tesserae): the basis a set
// of one is made over on the device. Made by pool tasks, looked up by them: under a lock.
struct OwnBasis {
    const md_gto_iso_field_t* field;
    GostshypOrbital* orbital;
};
static std::mutex g_own_lock;
static std::vector<OwnBasis> g_own;

static void own_basis_add(const md_gto_iso_field_t* f, GostshypOrbital* o) {
    std::lock_guard<std::mutex> lock(g_own_lock);
    g_own.push_back({f, o});
}

static const GostshypOrbital* own_basis(const md_gto_iso_field_t* f) {
    std::lock_guard<std::mutex> lock(g_own_lock);
    for (const OwnBasis& e : g_own) if (e.field == f) return e.orbital;
    return nullptr;
}

// Before the field goes, so that a field made later at its address is not taken for it
static void own_basis_remove(const md_gto_iso_field_t* f) {
    std::lock_guard<std::mutex> lock(g_own_lock);
    for (size_t i = 0; i < g_own.size(); ++i) {
        if (g_own[i].field == f) {
            delete g_own[i].orbital;
            g_own[i] = g_own.back();
            g_own.pop_back();
            return;
        }
    }
}

static IsoBuild* build_new(IsoBuild::Kind kind, uint64_t key, const md_system_t* sys, const md_float3_t* xyz, size_t num_atoms) {
    if (g_num_builds == MD_COUNTOF(g_builds)) return nullptr;
    IsoBuild* b = new IsoBuild();
    b->kind = kind;
    b->key = key;
    b->sys = sys;
    b->t0 = md_tick_now();
    if (xyz && num_atoms) {
        b->xyz = (md_float3_t*)malloc(sizeof(md_float3_t) * num_atoms);
        if (b->xyz) {
            md_memcpy(b->xyz, xyz, sizeof(md_float3_t) * num_atoms);
            b->num_atoms = num_atoms;
        }
    }
    g_builds[g_num_builds++] = b;
    return b;
}

static bool build_running(const IsoBuild* b) {
    return b && b->task.running();
}

// It made what it was for: not cancelled before (or while) it ran
static bool build_made(const IsoBuild* b) {
    return b->task.status() == task_system::Status::Completed;
}

// On a worker thread
static void build_run(IsoBuild* b) {
    IsoFieldGeometry g;
    g.sys = b->sys;
    g.atom_xyz = b->xyz;
    g.num_atoms = b->num_atoms;
    g.density_cache = b->density_cache;
    g.density_tiles = b->density_tiles;
    if (b->kind == IsoBuild::Field) {
        b->field = field_make(g, b->spec, &b->tiles);
        return;
    }
    if (b->kind == IsoBuild::Mesh) {
        const md_tick_t t0 = md_tick_now();
        b->ok = extract_cpu(b);
        b->seconds = md_tick_to_milliseconds(md_tick_now() - t0) * 1.0e-3;
        return;
    }
#if MD_ENABLE_GPU
    md_temp_scope_t temp = md_temp_begin();
    FieldContext ctx;
    if (const GostshypOrbital* o = b->num_fields == 1 ? own_basis(b->fields[0]) : nullptr) {
        b->set = md_gto_iso_gpu_set_create(b->stream, &o->basis, (const float*)o->centres.data(), sizeof(md_float3_t), b->fields, 1, md_get_heap_allocator());
    } else if (field_context(&ctx, temp, g)) {
        b->set = md_gto_iso_gpu_set_create(b->stream, &ctx.basis, (const float*)ctx.atom_xyz, sizeof(md_float3_t), b->fields, b->num_fields, md_get_heap_allocator());
    }
    md_temp_end(temp);
    md_gpu_stream_destroy(b->stream);   // once its uploads are done: the set is then ready for any stream
    b->stream = nullptr;
#endif
}

static void build_start(IsoBuild* b) {
    // listed while it runs (a protein's density is seconds of it), and the worker's temp arenas given back after: a
    // density's orbitals are read there, hundreds of MB that a pool thread would otherwise hold until it exits
    const md_str_t label = b->kind == IsoBuild::Field ? MD_STR_LIT("Isosurface field: preparing") :
                           b->kind == IsoBuild::Set   ? MD_STR_LIT("Isosurface mesh: preparing") : MD_STR_LIT("Isosurface mesh");
    b->task.start(label,
                  [b]() { build_run(b); md_temp_trim(); });
}

static bool field_held(const md_gto_iso_field_t* f) {
    for (uint32_t i = 0; i < g_num_builds; ++i) {
        const IsoBuild* b = g_builds[i];
        if (b->kind == IsoBuild::Field || !build_running(b)) continue;
        for (uint32_t k = 0; k < b->num_fields; ++k) if (b->fields[k] == f) return true;
    }
    return false;
}

// Fields destroyed on the pool: a protein's density field is a few hundred MB in large blocks, tens of ms to
// give back, at the frame that takes the next one
static void field_destroy(md_gto_iso_field_t* field) {
    own_basis_remove(field);
    field_keep_remove(field);
    field_tiles_remove(field);
    task_system::detach({}, [field]() { md_gto_iso_field_destroy(field); });
}

void iso_field_release(md_gto_iso_field_t* field) {
    if (!field) return;
    if (field_held(field) && g_num_dead < MD_COUNTOF(g_dead_fields)) {
        g_dead_fields[g_num_dead++] = field;
        return;
    }
    if (field_held(field)) {
        // no room to defer it: the task is waited for, which is rare and only costs the time it has left
        for (uint32_t i = 0; i < g_num_builds; ++i) g_builds[i]->task.wait();
    }
    field_destroy(field);
}

// What a finished build made, dropped
static void build_destroy(IsoBuild* b) {
    if (b->field) field_destroy(b->field);
#if MD_ENABLE_GPU
    if (b->set) md_gto_iso_gpu_set_destroy(b->gl_stream, (md_gto_iso_gpu_set_t*)b->set);
    if (b->stream) md_gpu_stream_destroy(b->stream);   // of a task cancelled before it ran: nothing on it
#endif
    free(b->xyz);
    free(b->position);
    free(b->normal);
    free(b->index);
    delete b;
}

static void build_remove(IsoBuild* b) {
    for (uint32_t i = 0; i < g_num_builds; ++i) {
        if (g_builds[i] == b) {
            g_builds[i] = g_builds[--g_num_builds];
            return;
        }
    }
}

// The orphans that have ended, the fields let go of that no task holds any more
static void builds_collect() {
    for (uint32_t i = 0; i < g_num_builds;) {
        IsoBuild* b = g_builds[i];
        if (b->orphan && !build_running(b)) {
            g_builds[i] = g_builds[--g_num_builds];
            build_destroy(b);
            continue;
        }
        ++i;
    }
    for (uint32_t i = 0; i < g_num_dead;) {
        if (!field_held(g_dead_fields[i])) {
            field_destroy(g_dead_fields[i]);
            g_dead_fields[i] = g_dead_fields[--g_num_dead];
            continue;
        }
        ++i;
    }
}

static void build_orphan(IsoBuild* b) {
    if (b) b->orphan = true;
}

void iso_meshes_collect() {
    builds_collect();
}

void iso_meshes_interrupt() {
    for (uint32_t i = 0; i < g_num_builds; ++i) {
        IsoBuild* b = g_builds[i];
        if (b->kind != IsoBuild::Mesh || !build_running(b)) continue;
        b->again = true;
        b->task.cancel();
    }
}

void iso_meshes_shutdown(ApplicationState* state) {
    for (uint32_t i = 0; i < g_num_builds; ++i) g_builds[i]->task.wait();
    for (uint32_t i = 0; i < g_num_builds; ++i) g_builds[i]->orphan = true;
    builds_collect();
    // and the fields given back on the pool
    task_system::wait_all();
    (void)state;
}


// Drops the CPU extraction under way, if any: stopped, and cleaned up once it has ended. The mesh shown stays
static void mesh_build_drop(IsoMeshes* m) {
    IsoBuild* b = (IsoBuild*)m->mesh_build;
    if (!b) return;
    b->task.cancel();
    build_orphan(b);
    m->mesh_build = nullptr;
}

static void release_extraction_state(IsoMeshes* m, ApplicationState* state) {
    mesh_build_drop(m);
#if MD_ENABLE_GPU
    job_cancel(m);      // it holds the set
    if (m->gpu_set) {
        md_gto_iso_gpu_set_destroy(state->gpu_stream, (md_gto_iso_gpu_set_t*)m->gpu_set);
    }
    m->gpu_set_keep.clear();    // after the set: what it read goes on the same stream, after it
#else
    (void)state;
#endif
    // a set under way of the fields that were stays m->set_build: set_ensure lets it end before it begins another
    m->set_failed_key = 0;
    m->gpu_set = nullptr;
    m->caches = {};
    m->fields_key = 0;
}

// The vertices on the host, for what is evaluated at them
static void keep_xyz(IsoMeshes* m, const float* pos, size_t stride, uint32_t count) {
    free(m->xyz);
    m->xyz = count ? (float*)malloc(sizeof(float) * 3 * count) : nullptr;
    m->xyz_count = m->xyz ? count : 0;
    for (uint32_t i = 0; i < m->xyz_count; ++i) {
        for (int k = 0; k < 3; ++k) m->xyz[3 * i + k] = pos[stride * i + k];
    }
}

// The triangles on the host, for the gradient of what is evaluated at the vertices
static void keep_index(IsoMeshes* m, const uint32_t* idx, uint32_t count) {
    free(m->tri_index);
    m->tri_index = count ? (uint32_t*)malloc(sizeof(uint32_t) * count) : nullptr;
    m->tri_index_count = m->tri_index ? count : 0;
    if (m->tri_index) md_memcpy(m->tri_index, idx, sizeof(uint32_t) * count);
}

// The device copy of the vertices, which goes with the mesh it is of
static void drop_gpu_xyz(IsoMeshes* m, ApplicationState* state) {
#if MD_ENABLE_GPU
    if (m->gpu_xyz && state->gpu_stream) md_gpu_free(state->gpu_stream, m->gpu_xyz);
#else
    (void)state;
#endif
    m->gpu_xyz = 0;
}

void iso_meshes_free(IsoMeshes* m, ApplicationState* state) {
    MD_ASSERT(m);
    release_extraction_state(m, state);
    build_orphan((IsoBuild*)m->set_build);
    drop_gpu_xyz(m, state);
    md_gl_surface_mesh_free(&m->mesh);
    free(m->xyz);
    free(m->tri_index);
    const uint64_t version = m->mesh.version;
    *m = {};
    m->mesh.version = version;
}

static void set_ranges(IsoMeshes* m, uint32_t num_slots, const uint32_t offset[][2], const uint32_t count[][2]) {
    m->num_slots = num_slots;
    for (uint32_t k = 0; k < ISO_MESHES_MAX_SLOTS; ++k) {
        for (int s = 0; s < 2; ++s) {
            m->index_offset[k][s] = k < num_slots ? offset[k][s] : 0;
            m->index_count[k][s]  = k < num_slots ? count[k][s]  : 0;
        }
    }
}

#if MD_ENABLE_GPU
// Starts the extraction of the slots as a job on the GPU; false when it cannot be (no device, no set for these
// fields)
// The slots' fields on the device (m->gpu_set), made by a pool task on a stream of its own (IsoBuild): 1 when
// they are there, 0 while they are being made, -1 when they cannot be (no device, fields the GPU path does
// not take). g: where the fields' atoms are.
static int set_ensure(IsoMeshes* m, ApplicationState* state, const IsoMeshSlot* slots, uint32_t n, const IsoFieldGeometry& g) {
    if (!state->gpu_device || !state->gpu_stream) return -1;
    // a field made of other fields (ELF, LOL), or over a basis of its own (the GOSTSHYP wall's), is a set of its own
    // on the device: with others, on the CPU
    for (uint32_t k = 0; k < n && n > 1; ++k) {
        md_gto_iso_field_info_t info;
        md_gto_iso_field_info(&info, slots[k].field);
        if (info.kind == MD_GTO_ISO_FIELD_COMPOSITE || own_basis(slots[k].field)) return -1;
    }
    if (m->gpu_set) return 1;
    if (m->set_failed_key == m->fields_key) return -1;
    IsoBuild* b = (IsoBuild*)m->set_build;
    if (b) {
        // One at a time, also of fields that have since gone: for a large density each holds the density
        // matrix, hundreds of MB on the host and on the device, and a frame played every second would pile them up
        if (build_running(b)) return 0;
        m->set_build = nullptr;
        build_remove(b);
        if (b->key == m->fields_key && build_made(b)) {
            if (b->set) {
                // its uploads are done: the task waited for them before it ended (destroying its stream)
                m->gpu_set = b->set;
                b->set = nullptr;
                m->gpu_set_keep.assign(b->keep, b->keep + n);
                MD_LOG_DEBUG("Isosurface meshes: %u fields on the device in %.1f ms (on a worker thread)", n, md_tick_to_milliseconds(md_tick_now() - b->t0));
            } else {
                m->set_failed_key = m->fields_key;
                MD_LOG_DEBUG("Isosurface meshes: no GPU set for these fields, extracting on the CPU");
            }
        }
        build_destroy(b);
        if (m->gpu_set) return 1;
        if (m->set_failed_key == m->fields_key) return -1;
        // of other fields, or cancelled before it was done: one for these
    }
    IsoBuild* nb = build_new(IsoBuild::Set, m->fields_key, g.sys, g.atom_xyz, g.num_atoms);
    if (!nb) return -1;
    nb->num_fields = n;
    for (uint32_t k = 0; k < n; ++k) {
        nb->fields[k] = slots[k].field;     // held: iso_field_release
        nb->keep[k] = field_keep(slots[k].field);
    }
    nb->stream = md_gpu_stream_create(state->gpu_device, MD_GPU_STREAM_COMPUTE, "isosurface fields");
    nb->gl_stream = state->gpu_stream;
    if (!nb->stream) {
        build_remove(nb);
        build_destroy(nb);
        return -1;
    }
    build_start(nb);
    m->set_build = nb;
    return 0;
}

static bool job_start(IsoMeshes* m, ApplicationState* state, const IsoMeshSlot* slots, uint32_t n, double cell_size, uint64_t key) {
    if (!state->gpu_device || !state->gpu_stream || !m->gpu_set) return false;
    md_gto_iso_gpu_desc_t desc = {};
    desc.cell_size = cell_size;
    desc.project_iterations = PROJECT_ITERATIONS;
    desc.relax_iterations = RELAX_ITERATIONS;
    desc.split_tol = SPLIT_CELLS * cell_size;
    desc.read_back = true;      // the mesh comes to the host with the job, for GL
    for (uint32_t k = 0; k < n; ++k) {
        desc.iso[k] = slots[k].iso;
        desc.sheets[k] = slots[k].sheets;
    }
    md_gto_iso_gpu_job_t* job = md_gto_iso_gpu_job_begin(state->gpu_stream, (const md_gto_iso_gpu_set_t*)m->gpu_set, &desc);
    if (!job) return false;
    IsoMeshJob* j = new IsoMeshJob();
    j->gpu = job;
    j->stream = state->gpu_stream;
    m->job = j;
    m->job_key = key;
    m->job_slots = n;
    // a job of a few milliseconds is done within its first step, a longer one goes on over frames
    j->task.start_steps(MD_STR_LIT("Isosurface mesh"),
        [j](double budget_ms) {
            const md_gto_iso_gpu_job_status_t st = md_gto_iso_gpu_job_poll(j->gpu, budget_ms);
            task_system::set_progress(md_gto_iso_gpu_job_progress(j->gpu));
            if (st == MD_GTO_ISO_GPU_JOB_RUNNING) return task_system::Status::Running;
            const bool done = md_gto_iso_gpu_job_end(j->gpu, &j->mesh);     // the mesh, when done
            j->gpu = nullptr;
            return done ? task_system::Status::Completed : task_system::Status::Failed;
        },
        [j]() {
            if (j->gpu) md_gto_iso_gpu_job_end(j->gpu, nullptr);
            j->gpu = nullptr;
        });
    return true;
}

// Advances the job. Done: its mesh replaces the one shown (m->key becomes the job's). Returns 1 while it runs,
// 2 when it is done, 0 when it failed, 3 when it was stopped from the overlay (the mesh shown is kept)
static int job_poll(IsoMeshes* m, ApplicationState* state) {
    // advanced once a frame with every step job (task_system::poll)
    IsoMeshJob* j = m->job;
    if (j->task.running()) return 1;
    const task_system::Status st = j->task.status();
    const bool done = st == task_system::Status::Completed;
    md_gto_iso_gpu_mesh_t gm = j->mesh;     // ours now
    delete j;
    if (!done) md_gto_iso_gpu_mesh_free(state->gpu_stream, &gm);    // cancelled once it had it
    const uint64_t key = m->job_key;
    const uint32_t n = m->job_slots;
    m->job = nullptr;
    m->job_key = 0;
    m->job_slots = 0;
    if (!done) return st == task_system::Status::Cancelled ? 3 : 0;
    drop_gpu_xyz(m, state);
    const bool ok = md_gl_surface_mesh_set(&m->mesh, gm.host_position, gm.host_normal, 4, gm.vertex_count, gm.host_index, gm.index_count);
    if (ok) {
        set_ranges(m, n, gm.index_offset, gm.index_count_of);
        keep_xyz(m, gm.host_position, 4, gm.vertex_count);
        keep_index(m, gm.host_index, gm.index_count);
        // the positions stay on the device for what is evaluated at them
        m->gpu_xyz = gm.position;
        gm.position = 0;
    }
    m->seconds = gm.seconds_total;
    md_gto_iso_gpu_mesh_free(state->gpu_stream, &gm);
    m->key = key;
    m->ok = ok;
    m->on_gpu = true;
    m->interim = false;
    if (ok) {
        MD_LOG_DEBUG("Isosurface meshes: %u slots, %u vertices, %u triangles in %.1f ms (GPU, over frames)", n, m->mesh.vertex_count,
                     m->mesh.index_count / 3, m->seconds * 1.0e3);
    } else {
        MD_LOG_ERROR("Isosurface meshes: the upload failed");
    }
    return 2;
}

#endif

// The cache of a field that serves 'iso' at this spacing, made if there is none: over [iso/2, 4 iso], so a
// value dragged within that range costs only the mesh
static const md_gto_iso_cache_t* cpu_cache(IsoMeshes::Caches* caches, const md_gto_iso_field_t* field, double iso, double cell_size) {
    if (caches->cell_size != cell_size) {
        *caches = {};
        caches->cell_size = cell_size;
    }
    IsoMeshes::Caches::Cache* slot = nullptr;
    for (auto& c : caches->of) {
        if (c.field == field && c.cache) {
            if (iso >= c.lo && iso <= c.hi) return c.cache.get();
            slot = &c;  // the field's, rebuilt for the new range
            break;
        }
    }
    if (!slot) {
        for (auto& c : caches->of) {
            if (!c.cache) { slot = &c; break; }
        }
    }
    if (!slot) return nullptr;
    *slot = {};

    md_gto_iso_cache_desc_t desc = {};
    desc.cell_size = cell_size;
    desc.iso_min = iso * 0.5;
    desc.iso_max = iso * 4.0;
    desc.executor = task_system::executor();
    md_gto_iso_cache_t* cache = md_gto_iso_cache_create(field, &desc, md_get_heap_allocator());
    if (!cache) return nullptr;

    slot->field = field;
    slot->cache = std::shared_ptr<const md_gto_iso_cache_t>(cache, [](const md_gto_iso_cache_t* c) { md_gto_iso_cache_destroy(const_cast<md_gto_iso_cache_t*>(c)); });
    slot->lo = desc.iso_min;
    slot->hi = desc.iso_max;
    return cache;
}

// The build's slots in one mesh. On a worker thread, its loops on the others too: false once it is stopped
static bool extract_cpu(IsoBuild* b) {
    md_gto_iso_mesh_t meshes[ISO_MESHES_MAX_SLOTS] = {};
    const uint32_t n = b->num_fields;
    size_t nv = 0, ni = 0;
    bool ok = true;
    for (uint32_t k = 0; k < n && ok; ++k) {
        if (n > 1) task_system::set_progress((float)k / (float)n);
        const IsoMeshSlot& slot = b->slots[k];
        const md_gto_iso_cache_t* cache = cpu_cache(&b->caches, slot.field, slot.iso, b->cell_size);
        md_gto_iso_mesh_desc_t desc = {};
        desc.iso = slot.iso;
        desc.sheets = slot.sheets;
        desc.project_iterations = PROJECT_ITERATIONS;
        desc.relax_iterations = RELAX_ITERATIONS;
        desc.split_tol = SPLIT_CELLS * b->cell_size;
        desc.executor = task_system::executor();
        ok = cache && md_gto_iso_mesh_extract(&meshes[k], cache, &desc, md_get_heap_allocator());
        if (ok) {
            for (int s = 0; s < 2; ++s) {
                b->index_offset[k][s]   = (uint32_t)ni + meshes[k].sheet_index_offset[s];
                b->index_count_of[k][s] = meshes[k].sheet_index_count[s];
            }
            nv += meshes[k].vertex_count;
            ni += meshes[k].index_count;
        }
    }
    if (ok) {
        float*    pos = (float*)calloc(3 * (nv + 1), sizeof(float));
        float*    nrm = (float*)calloc(3 * (nv + 1), sizeof(float));
        uint32_t* idx = (uint32_t*)calloc(ni + 1, sizeof(uint32_t));
        size_t v0 = 0, i0 = 0;
        for (uint32_t k = 0; k < n && pos && nrm && idx; ++k) {
            const md_gto_iso_mesh_t& mk = meshes[k];
            md_memcpy(pos + 3 * v0, mk.position, sizeof(float) * 3 * mk.vertex_count);
            md_memcpy(nrm + 3 * v0, mk.normal,   sizeof(float) * 3 * mk.vertex_count);
            for (uint32_t i = 0; i < mk.index_count; ++i) idx[i0 + i] = mk.index[i] + (uint32_t)v0;
            v0 += mk.vertex_count;
            i0 += mk.index_count;
        }
        ok = pos && nrm && idx;
        b->position = pos;      // the build's, whatever comes of it
        b->normal = nrm;
        b->index = idx;
        b->vertex_count = (uint32_t)nv;
        b->index_count = (uint32_t)ni;
    }
    for (uint32_t k = 0; k < n; ++k) {
        if (meshes[k].alloc) md_gto_iso_mesh_free(&meshes[k]);
    }
    return ok;
}

// Begins the extraction of the slots on the CPU, on worker threads: without a device, or for fields the GPU path does not
// take. The mesh shown stays until it is taken (mesh_build_take). Of no slots, the empty mesh is there at once.
static bool extract_begin(IsoMeshes* m, ApplicationState* state, const IsoMeshSlot* slots, uint32_t n, double cell_size, uint64_t key, uint64_t key_any_iso) {
    if (n == 0) {
        drop_gpu_xyz(m, state);
        m->key = key;
        m->ok = md_gl_surface_mesh_set(&m->mesh, nullptr, nullptr, 3, 0, nullptr, 0);
        m->on_gpu = false;
        m->interim = false;
        m->seconds = 0.0;
        set_ranges(m, 0, nullptr, nullptr);
        keep_xyz(m, nullptr, 3, 0);
        keep_index(m, nullptr, 0);
        return m->ok;
    }
    IsoBuild* b = build_new(IsoBuild::Mesh, key, nullptr, nullptr, 0);
    if (!b) return m->ok;       // no room among those under way: at the next update
    if (m->caches.cell_size != cell_size) m->caches = {};   // of no use to it: not held for as long as it runs
    b->caches = m->caches;
    b->key_any_iso = key_any_iso;
    b->cell_size = cell_size;
    b->num_fields = n;
    for (uint32_t k = 0; k < n; ++k) {
        b->slots[k] = slots[k];
        b->fields[k] = slots[k].field;      // held: iso_field_release
    }
    build_start(b);
    m->mesh_build = b;
    return m->ok;
}

// Takes what the CPU extraction which has ended made: its mesh replaces the one shown, and its caches those of m. wanted:
// it is of what is wanted now, and then settles it, if it failed as well (not retried until something else is wanted).
// Returns whether its mesh is the one shown now
static bool mesh_build_take(IsoMeshes* m, ApplicationState* state, bool wanted) {
    IsoBuild* b = (IsoBuild*)m->mesh_build;
    m->mesh_build = nullptr;
    build_remove(b);
    bool taken = false;
    if (!build_made(b)) {
        // From the overlay: the mesh shown stays for what is wanted. By a load: begun again
        if (wanted && !b->again) {
            m->key = b->key;
            m->interim = false;
        }
    } else {
        m->caches = std::move(b->caches);
        taken = b->ok && md_gl_surface_mesh_set(&m->mesh, b->position, b->normal, 3, b->vertex_count, b->index, b->index_count);
        if (taken) {
            drop_gpu_xyz(m, state);
            set_ranges(m, b->num_fields, b->index_offset, b->index_count_of);
            keep_xyz(m, b->position, 3, b->vertex_count);
            keep_index(m, b->index, b->index_count);
            MD_LOG_DEBUG("Isosurface meshes: %u slots, %u vertices, %u triangles in %.1f ms (CPU, on worker threads)", b->num_fields, b->vertex_count,
                         b->index_count / 3, b->seconds * 1.0e3);
        } else {
            MD_LOG_ERROR("Isosurface meshes: the extraction failed");
        }
        if (taken || wanted) {
            m->key = b->key;
            m->ok = taken;
            m->on_gpu = false;
            m->interim = false;
            m->seconds = b->seconds;
        }
    }
    build_destroy(b);
    return taken;
}

uint64_t iso_meshes_slots_key(const IsoMeshSlot* slots, uint32_t num_slots, double cell_size, uint64_t fields_key) {
    const uint32_t n = MD_MIN(num_slots, ISO_MESHES_MAX_SLOTS);
    uint64_t key = md_hash64(&cell_size, sizeof(cell_size), fields_key);
    for (uint32_t k = 0; k < n; ++k) {
        key = md_hash64(&slots[k].field, sizeof(slots[k].field), key);
        key = md_hash64(&slots[k].iso, sizeof(slots[k].iso), key);
        key = md_hash64(&slots[k].sheets, sizeof(slots[k].sheets), key);
    }
    key = md_hash64(&n, sizeof(n), key);
    return key ? key : 1;
}

// The key without the isovalues: slots that share it differ in nothing else
static uint64_t slots_key_any_iso(const IsoMeshSlot* slots, uint32_t n, double cell_size, uint64_t fields_key) {
    IsoMeshSlot s[ISO_MESHES_MAX_SLOTS];
    for (uint32_t k = 0; k < n; ++k) {
        s[k] = slots[k];
        s[k].iso = 0.0;
    }
    return iso_meshes_slots_key(s, n, cell_size, fields_key);
}

bool iso_meshes_current(const IsoMeshes* m, uint64_t slots_key) {
    return m && m->key == slots_key && !m->job && !m->mesh_build;
}

bool iso_meshes_update(IsoMeshes* m, ApplicationState* state, const IsoMeshSlot* slots, uint32_t num_slots, double cell_size, uint64_t fields_key,
                       const IsoFieldGeometry* geometry) {
    MD_ASSERT(m);
    MD_ASSERT(state);
    const uint32_t n = MD_MIN(num_slots, ISO_MESHES_MAX_SLOTS);
    builds_collect();

    uint64_t fkey = md_hash64(&n, sizeof(n), fields_key);
    for (uint32_t k = 0; k < n; ++k) {
        fkey = md_hash64(&slots[k].field, sizeof(slots[k].field), fkey);
    }
    const uint64_t key = iso_meshes_slots_key(slots, n, cell_size, fields_key);
    fkey = fkey ? fkey : 1;
    const uint64_t key_any_iso = slots_key_any_iso(slots, n, cell_size, fields_key);
#if MD_ENABLE_GPU
    // A job under way: on with it if it makes what is wanted, or that at an earlier isovalue, whose mesh is shown on
    // the way: an isovalue dragged changes every frame, and dropping the job for each would show none of them until
    // the drag pauses. Dropped for anything else, and when the mesh shown is what is wanted again (the mesh shown
    // stays until the next one is done)
    if (m->job && m->job_key != key && (m->job_key_any_iso != key_any_iso || m->key == key)) job_cancel(m);
    if (m->job) {
        const bool wanted = m->job_key == key;
        const int  status = job_poll(m, state);
        if (status == 1) return m->ok;
        if (wanted) {
            if (status == 2) return m->ok;
            if (status == 3) {
                // stopped from the overlay: the mesh shown stays for what is wanted
                m->key = key;
                m->interim = false;
                return m->ok;
            }
            // it failed: the CPU takes over
            return extract_begin(m, state, slots, n, cell_size, key, key_any_iso);
        }
        // of an earlier isovalue: on to the one wanted, whether or not it failed
        if (status == 2) m->interim = true;
    }
#endif
    // One on the CPU, to the same rules
    if (const IsoBuild* b = (const IsoBuild*)m->mesh_build) {
        const bool wanted = b->key == key;
        if (!wanted && (b->key_any_iso != key_any_iso || m->key == key)) {
            mesh_build_drop(m);
        } else if (build_running(b)) {
            return m->ok;
        } else {
            const bool taken = mesh_build_take(m, state, wanted);
            if (wanted && m->key == key) return m->ok;
            if (taken) m->interim = true;
        }
    }
    if (key == m->key) {
        m->interim = false;
        return m->ok;
    }

    for (uint32_t k = 0; k < n; ++k) {
        if (!slots[k].field || !(slots[k].iso > 0.0)) {
            m->key = key;
            m->ok  = false;
            drop_gpu_xyz(m, state);
            return false;
        }
    }
    if (fkey != m->fields_key) {
        release_extraction_state(m, state);
        m->fields_key = fkey;
    }
#if MD_ENABLE_GPU
    // on the GPU as a job, over frames if it takes long, once the fields are on the device
    if (n > 0) {
        md_temp_scope_t temp = md_temp_begin();
        const IsoFieldGeometry g = geometry ? *geometry : current_geometry(temp, state);
        const int set = set_ensure(m, state, slots, n, g);
        md_temp_end(temp);
        if (set == 0) return m->ok;     // being made: the meshes shown stay
        if (set > 0 && job_start(m, state, slots, n, cell_size, key)) {
            m->job_key_any_iso = key_any_iso;
            if (job_poll(m, state) != 0) return m->ok;
        }
        // no set or no job: on the CPU
    }
#else
    (void)geometry;
#endif
    return extract_begin(m, state, slots, n, cell_size, key, key_any_iso);
}

// ---------------------------------------------------------------------------------------------------------------
// Electronic structure representations
// ---------------------------------------------------------------------------------------------------------------

// What the meshes hold of their fields (the set, the caches, a job), let go of before the fields are: the mesh
// shown stays until one of the new fields is extracted
void iso_meshes_drop_fields(IsoMeshes* m, ApplicationState* state) {
    release_extraction_state(m, state);
}

// Whether a mesh is being made: its fields' set on a worker thread, a job on the GPU, or on the CPU's worker threads
bool iso_meshes_busy(const IsoMeshes* m) {
    return m->job || m->mesh_build || build_running((const IsoBuild*)m->set_build);
}

struct EsIsoMesh {
    uint64_t field_key = 0;
    md_gto_iso_field_t* field = nullptr;
    FieldRef field_spec = {};   // what it is of
    bool field_failed = false;
    md_float3_t*  field_xyz = nullptr;   // where the field's atoms are (bohr): what its set on the device is made at
    size_t   field_num_atoms = 0;
    IsoBuild* field_build = nullptr;    // the field of another key, being made on a worker thread
    uint64_t field_build_key = 0;       // the key of the last one begun
    IsoMeshes meshes = {};
    double coarser = 1.0;           // so much larger are its cells while the atoms move (moving_coarser)

    // A field at the vertices (SurfaceColoring::Field)
    SurfaceFieldPoints field_points = {};
    uint64_t values_key = 0;        // of the mesh and the field the values are of
    ColorScaleSpan span = {};
};

// While the atoms move the mesh is made again as soon as it is done, which takes the GPU from the image: then it has cells so much
// larger that it is of about as many vertices as this, where that is fewer. But only as far as it can be drawn as it is from where it
// is seen: to curve it would take longer. Not where they jump from one of the trajectory to the next every few frames, for which
// there is time
static double moving_coarser(const EsIsoMesh& em, const ApplicationState* state) {
    constexpr uint32_t MOVING_FRAMES = 4, VERTICES = 40000;
    constexpr double   COARSER_MAX = 1.7;
    if (state->render.atoms_moving < MOVING_FRAMES) return 1.0;
    if (em.coarser > 1.0) return em.coarser;    // by the mesh of those at rest
    const auto& m = state->view.param.matrix.curr;
    const md_float4x4_t  model  = iso_meshes_model_matrix();
    const md_gl_camera_t camera = {.view = &m.view.elem[0][0], .proj = &m.proj.elem[0][0]};
    const double flat = md_gl_surface_mesh_coarser(&em.meshes.mesh, &model.elem[0][0], &camera, state->gbuffer.height);
    return MD_CLAMP(MD_MIN(sqrt((double)em.meshes.mesh.vertex_count / (double)VERTICES), flat), 1.0, COARSER_MAX);
}

static bool field_spec_equal(const FieldRef& a, const FieldRef& b) {
    return a.source == b.source && a.spin == b.spin && a.nto_component == b.nto_component &&
           a.transition_density_component == b.transition_density_component && a.orbital_idx == b.orbital_idx &&
           a.excited_state_idx == b.excited_state_idx && a.nto_lambda_idx == b.nto_lambda_idx;
}

// What a representation's field is of, copied for the task that makes it: the field (FieldRef), as that is all a
// field of the electronic structure is
static FieldRef field_spec_of(const ElectronicStructureRepresentation& es) {
    return es.shown;
}

// Where ELF and LOL are meshed at all: they are 0 where the density is below this, which bounds their surfaces
// (both fall to 0 in a gaussian basis' tails by themselves, so it changes nothing an isovalue of interest shows;
// the volume takes them without)
static constexpr double LOCALIZATION_MESH_RHO_MIN = 1.0e-6;

// The densities LOL and ELF are made of: the total for a closed shell, else alpha and beta. Their count, 0 where a
// spin has no electrons (then of products: a composite of tiles takes both spins' densities).
static int localization_paths(md_str_t out[2], const md_system_t& sys) {
    if (md_qm_density_spins_closed(&sys)) {
        out[0] = es_path::total_density;
        return md_qm_density_factor_count(&sys, out[0], nullptr, nullptr) ? 1 : 0;
    }
    out[0] = es_path::alpha_density;
    out[1] = es_path::beta_density;
    return md_qm_density_factor_count(&sys, out[0], nullptr, nullptr) && md_qm_density_factor_count(&sys, out[1], nullptr, nullptr) ? 2 : 0;
}

// Whether LOL or ELF is made of its densities' tiles (md_gto_iso_field_create_lol, _elf with tau NULL), evaluated in
// the D form on the GPU: where there is a device (allowed) and the products' composite would not fit the GPU's
// factored kernels (DENSITY_FIELD_PRODUCTS_MAX functions: six an orbital for ELF, four for LOL), which the CPU would
// then take
static bool localization_of_tiles(const md_system_t& sys, bool elf, bool allowed) {
    md_str_t paths[2];
    const int ns = allowed ? localization_paths(paths, sys) : 0;
    size_t n = 0;
    for (int s = 0; s < ns; ++s) n += md_qm_density_factor_count(&sys, paths[s], nullptr, nullptr);
    return ns > 0 && n * (elf ? 6u : 4u) > DENSITY_FIELD_PRODUCTS_MAX;
}

// A field of the GOSTSHYP wall: an orbital over its tesserae (gostshyp_wall_orbital), placed where g's atoms are,
// which are the QM atoms the cavity is of
static md_gto_iso_field_t* field_create_gostshyp(const IsoFieldGeometry& g, GostshypField which) {
    GostshypTesserae t;
    GostshypPlacement pl;
    if (!g.sys || !gostshyp_read(&t, *g.sys) || !gostshyp_place(&pl, t, g.atom_xyz, g.num_atoms, nullptr, 1.0 / 0.52917721092)) return nullptr;
    GostshypWall* w = gostshyp_wall_create(t, pl);
    GostshypOrbital* o = new GostshypOrbital();
    const bool ok = gostshyp_wall_orbital(o, w, which);
    gostshyp_wall_destroy(w);
    md_gto_iso_field_t* f = ok ? md_gto_iso_field_create(&o->basis, (const float*)o->centres.data(), sizeof(md_float3_t), o->ao.data(), md_get_heap_allocator()) : nullptr;
    if (!f) {
        delete o;
        return nullptr;
    }
    own_basis_add(f, o);
    return f;
}

// The field of a representation at the positions of g. Reads only the system's attributes and g: a pool task
// makes it (IsoBuild).
static md_gto_iso_field_t* field_make(const IsoFieldGeometry& g, const FieldRef& es, std::shared_ptr<const void>* out_tiles) {
    switch (es.source) {
    case ElectronicStructureSource::MolecularOrbital: {
        const md_attribute_slice_t slice = md_attribute_slice_1((uint32_t)es.orbital_idx);
        return field_create_orbital(g, es_orbital_path(es.spin), &slice);
    }
    case ElectronicStructureSource::NaturalTransitionOrbital: {
        const md_attribute_slice_t slice = md_attribute_slice_2((uint32_t)es.excited_state_idx, (uint32_t)es.nto_lambda_idx);
        return field_create_orbital(g, es_nto_path(es.nto_component), &slice);
    }
    case ElectronicStructureSource::TransitionDensity: {
        const md_attribute_slice_t slice = md_attribute_slice_1((uint32_t)es.excited_state_idx);
        return field_create_density(g, es_transition_density_path(es.transition_density_component), &slice, out_tiles);
    }
    case ElectronicStructureSource::ElectronDensity: {
        // from its orbitals. Its maxima are at the nuclei: the GPU extraction evaluates it only around the surface
        // (the flood)
        md_gto_iso_field_t* f = field_create_density(g, es_electron_density_path(es.spin), nullptr, out_tiles);
        md_gto_iso_field_set_maxima_at_atoms(f, true);
        return f;
    }
    case ElectronicStructureSource::ElectronLocalization:
    case ElectronicStructureSource::LocalizedOrbitalLocator: {
        const bool elf = es.source == ElectronicStructureSource::ElectronLocalization;
        md_allocator_i* heap = md_get_heap_allocator();
        if (out_tiles && g.density_cache && localization_of_tiles(*g.sys, elf, g.density_tiles)) {
            // of each spin's tiles, the cache's (held in out_tiles while the field lives): no orbitals held
            md_temp_scope_t temp = md_temp_begin();
            MD_DEFER { md_temp_end(temp); };
            FieldContext ctx;
            if (!field_context(&ctx, temp, g)) return nullptr;
            md_str_t paths[2];
            const int ns = localization_paths(paths, *g.sys);
            std::shared_ptr<const DensityTiles> t[2];
            md_gto_iso_field_t* rho[2] = {};
            bool ok = true;
            for (int s = 0; s < ns && ok; ++s) {
                t[s] = density_cache_tiles(g.density_cache, *g.sys, paths[s], nullptr, &ctx.basis, (const float*)ctx.atom_xyz, sizeof(md_float3_t));
                rho[s] = t[s] ? md_gto_iso_field_create_dmat(&ctx.basis, (const float*)ctx.atom_xyz, sizeof(md_float3_t), &t[s]->dm, true, heap) : nullptr;
                ok = rho[s] != nullptr;
            }
            md_gto_iso_field_t* f = !ok ? nullptr : elf ? md_gto_iso_field_create_elf(rho[0], nullptr, rho[1], nullptr, LOCALIZATION_MESH_RHO_MIN, MD_QM_ELF_D_MIN, heap)
                                                        : md_gto_iso_field_create_lol(rho[0], nullptr, rho[1], nullptr, LOCALIZATION_MESH_RHO_MIN, heap);
            if (!f) {
                for (int s = 0; s < 2; ++s) md_gto_iso_field_destroy(rho[s]);
                return nullptr;
            }
            *out_tiles = std::make_shared<std::pair<std::shared_ptr<const DensityTiles>, std::shared_ptr<const DensityTiles>>>(t[0], t[1]);
            return f;
        }
        // made of each spin's density and kinetic energy density, which it takes; bounded through theirs
        md_gto_iso_field_t *rho[2], *tau[2];
        const int ns = localization_fields_create(rho, tau, *g.sys, g.atom_xyz, g.num_atoms);
        if (!ns) return nullptr;
        md_gto_iso_field_t* rb = ns == 2 ? rho[1] : nullptr;
        md_gto_iso_field_t* tb = ns == 2 ? tau[1] : nullptr;
        md_gto_iso_field_t* f = elf ?
            md_gto_iso_field_create_elf(rho[0], tau[0], rb, tb, LOCALIZATION_MESH_RHO_MIN, MD_QM_ELF_D_MIN, heap) :
            md_gto_iso_field_create_lol(rho[0], tau[0], rb, tb, LOCALIZATION_MESH_RHO_MIN, heap);
        if (!f) {
            for (int s = 0; s < 2; ++s) {
                md_gto_iso_field_destroy(rho[s]);
                md_gto_iso_field_destroy(tau[s]);
            }
        }
        return f;
    }
    case ElectronicStructureSource::GostshypWallPotential:
    case ElectronicStructureSource::GostshypEffectivePotential:
        return field_create_gostshyp(g, es.source == ElectronicStructureSource::GostshypEffectivePotential ? GostshypField::EffectivePotential : GostshypField::WallPotential);
    default:
        return nullptr;
    }
}

// What names the field: what it is of and where the atoms are
static uint64_t electronic_structure_field_key(const ApplicationState* state, const ElectronicStructureRepresentation& es) {
    uint64_t h = atom_positions_hash(*state);
    h = md_hash64(&es.shown.source, sizeof(es.shown.source), h);
    h = md_hash64(&es.shown.spin, sizeof(es.shown.spin), h);
    h = md_hash64(&es.shown.nto_component, sizeof(es.shown.nto_component), h);
    h = md_hash64(&es.shown.transition_density_component, sizeof(es.shown.transition_density_component), h);
    h = md_hash64(&es.shown.orbital_idx, sizeof(es.shown.orbital_idx), h);
    h = md_hash64(&es.shown.excited_state_idx, sizeof(es.shown.excited_state_idx), h);
    h = md_hash64(&es.shown.nto_lambda_idx, sizeof(es.shown.nto_lambda_idx), h);
    return h ? h : 1;
}

void electronic_structure_mesh_free(ApplicationState* state, ElectronicStructureRepresentation* es) {
    MD_ASSERT(es);
    if (!es->iso_mesh) return;
    iso_meshes_free(&es->iso_mesh->meshes, state);
    iso_field_release(es->iso_mesh->field);     // when no set of it is being made
    build_orphan(es->iso_mesh->field_build);
    free(es->iso_mesh->field_xyz);
    surface_field_points_free(&es->iso_mesh->field_points);
    delete es->iso_mesh;
    es->iso_mesh = nullptr;
}

// The field of what is wanted now, begun on a worker thread when none is being made, and not while the set of the
// one shown is (so after the meshes' update, which begins that): for a large density each is seconds of the CPU and
// a few hundred MB (the field's orbitals, the set's density matrix), and one at a time keeps both to what one
// extraction needs; the next field is made while the GPU extracts the last
// A density's tiles on the device (density_gpu_tiles_prepare), the copy every GPU path reads, which the set of its
// field reads in place rather than building tiles of its own: 1 there (into out), 0 being made (begun here), -1 not to
// be had (no GPU, not such a density)
// LOL and ELF of tiles: each spin's (the total for a closed shell: out alone), out_b beta's. 1 when all are there, 0
// while one is being made, -1 when they are not to be had (nor needed: a field of products)
static int es_density_tiles(ApplicationState* state, const FieldRef& spec, std::shared_ptr<const DensityGpuTiles>* out,
                            std::shared_ptr<const DensityGpuTiles>* out_b = nullptr) {
    if (out_b) out_b->reset();
#if MD_ENABLE_GPU
    if (spec.source == ElectronicStructureSource::ElectronLocalization || spec.source == ElectronicStructureSource::LocalizedOrbitalLocator) {
        const md_system_t& sys = state->mold.sys;
        md_str_t paths[2];
        const int ns = localization_of_tiles(sys, spec.source == ElectronicStructureSource::ElectronLocalization, density_tiles_allowed(state)) ?
                       localization_paths(paths, sys) : 0;
        if (ns == 0) {
            if (out) out->reset();
            return -1;
        }
        std::shared_ptr<const DensityGpuTiles>* outs[2] = { out, out_b };
        int r = 1;
        for (int s = 0; s < ns; ++s) {
            const int rs = density_gpu_tiles_prepare(state, paths[s], nullptr, outs[s]);
            r = rs < 0 ? -1 : (r < 0 ? -1 : MD_MIN(r, rs));
        }
        return r;
    }
    if (spec.source == ElectronicStructureSource::ElectronDensity) return density_gpu_tiles_prepare(state, es_electron_density_path(spec.spin), nullptr, out);
    if (spec.source == ElectronicStructureSource::TransitionDensity) {
        const md_attribute_slice_t slice = md_attribute_slice_1((uint32_t)spec.excited_state_idx);
        return density_gpu_tiles_prepare(state, es_transition_density_path(spec.transition_density_component), &slice, out);
    }
#else
    (void)state; (void)spec;
#endif
    if (out) out->reset();
    return -1;
}

static void field_build_begin(EsIsoMesh& em, ApplicationState* state, uint64_t field_key, const FieldRef& spec) {
    if (field_key != em.field_key && field_key != em.field_build_key) es_density_tiles(state, spec, nullptr);   // made beside the field
    if (field_key != em.field_key && !em.field_build && !build_running((const IsoBuild*)em.meshes.set_build) &&
        // a natural transition orbital: not until its state has been read (on a worker thread, es_nto_ready)
        (spec.source != ElectronicStructureSource::NaturalTransitionOrbital || es_nto_ready(state, (size_t)spec.excited_state_idx))) {
        md_temp_scope_t temp = md_temp_begin();
        const IsoFieldGeometry g = current_geometry(temp, state);
        IsoBuild* b = build_new(IsoBuild::Field, field_key, g.sys, g.atom_xyz, g.num_atoms);
        md_temp_end(temp);
        if (b) {
            b->density_cache = density_cache_of(state);
            b->density_tiles = density_tiles_allowed(state);
            b->spec = spec;
            build_start(b);
            em.field_build = b;
            em.field_build_key = field_key;
        }
    }
}

size_t electronic_structure_mesh_surfaces(md_gl_surface_t* out, size_t cap, ApplicationState* state, Representation* rep, const IsoDesc& iso) {
    MD_ASSERT(state);
    MD_ASSERT(rep);
    ElectronicStructureRepresentation& es = rep->electronic_structure;
    if (!es.iso_mesh) es.iso_mesh = new EsIsoMesh();
    EsIsoMesh& em = *es.iso_mesh;

    // The field, made on a worker thread: the old one and its meshes stay until the new one is there. A field
    // of what is wanted at other positions (a frame since played) is taken all the same, as the newest there is,
    // but not while the mesh of the one shown is being made, if that is of the same: dropping its work for a
    // field that will itself be out of date by the time its mesh is would, on a trajectory played faster than
    // a mesh is made, leave the surface where it was. A field of something else (another orbital) is not taken.
    const uint64_t field_key = electronic_structure_field_key(state, es);
    const FieldRef spec = field_spec_of(es);
    const bool shown_is_wanted = em.field && field_spec_equal(em.field_spec, spec);
    // a density's field not before its tiles on the device are there, which its set reads (or are not to be had)
    std::shared_ptr<const DensityGpuTiles> field_tiles, field_tiles_b;
    if (em.field_build && !build_running(em.field_build) &&
        !(build_made(em.field_build) && field_spec_equal(em.field_build->spec, spec) && shown_is_wanted && iso_meshes_busy(&em.meshes)) &&
        !(build_made(em.field_build) && es_density_tiles(state, em.field_build->spec, &field_tiles, &field_tiles_b) == 0)) {
        IsoBuild* b = em.field_build;
        em.field_build = nullptr;
        build_remove(b);
        if (build_made(b) && field_spec_equal(b->spec, spec)) {
            // in: the meshes of the old field go with their state on the device (their set holds it)
            iso_meshes_drop_fields(&em.meshes, state);
            iso_field_release(em.field);
            em.field = b->field;
            b->field = nullptr;
            field_tiles_add(em.field, std::move(b->tiles));
            free(em.field_xyz);
            em.field_xyz = b->xyz;
            em.field_num_atoms = b->num_atoms;
            b->xyz = nullptr;
            b->num_atoms = 0;
            em.field_key = b->key;
            em.field_spec = b->spec;
            em.field_failed = em.field == nullptr;
#if MD_ENABLE_GPU
            if (em.field && field_tiles) {
                if (md_gto_iso_field_t* ra = md_gto_iso_field_composite_density(em.field, 0)) {
                    // LOL or ELF of tiles: its densities' (a set of them needs them)
                    md_gto_iso_field_set_gpu_dmat(ra, field_tiles->dm);
                    md_gto_iso_field_t* rb = md_gto_iso_field_composite_density(em.field, 1);
                    if (rb && field_tiles_b) md_gto_iso_field_set_gpu_dmat(rb, field_tiles_b->dm);
                    iso_field_hold(em.field, std::make_shared<std::pair<std::shared_ptr<const DensityGpuTiles>, std::shared_ptr<const DensityGpuTiles>>>(field_tiles, field_tiles_b));
                } else {
                    md_gto_iso_field_set_gpu_dmat(em.field, field_tiles->dm);
                    iso_field_hold(em.field, field_tiles);
                }
            }
#endif
            if (em.field_failed) {
                MD_LOG_ERROR("Isosurface meshes: no field for the representation '%s'", rep->name);
            } else {
                MD_LOG_DEBUG("Isosurface meshes: the field of '%s' made in %.1f ms (on a worker thread)", rep->name, md_tick_to_milliseconds(md_tick_now() - b->t0));
            }
        }
        build_destroy(b);   // of another field, or cancelled before it was done: made again below
    }
    if (!em.field) {
        field_build_begin(em, state, field_key, spec);
        return 0;
    }

    // One slot per distinct isovalue, its sheets those of the entries that share it: the + and - surfaces of
    // an orbital are the two sheets of one slot. A magnitude |f| = v is both sheets of f at v.
    const bool magnitude = electronic_structure_uses_magnitude_toggle(es) && es.shown.use_magnitude;
    IsoMeshSlot slots[ISO_MESHES_MAX_SLOTS];
    uint32_t num_slots = 0;
    int      entry_slot[8];
    uint32_t entry_sheets[8];
    const size_t count = MD_MIN(iso.count, (size_t)8);
    for (size_t i = 0; i < count; ++i) {
        entry_slot[i] = -1;
        const double v = (double)iso.values[i];
        const double a = fabs(v);
        if (!(a > 0.0)) continue;
        const uint32_t sheets = magnitude ? MD_GTO_ISO_SHEET_BOTH : (v > 0.0 ? MD_GTO_ISO_SHEET_POSITIVE : MD_GTO_ISO_SHEET_NEGATIVE);
        int slot = -1;
        for (uint32_t k = 0; k < num_slots; ++k) {
            if (slots[k].iso == a) { slot = (int)k; break; }
        }
        if (slot < 0) {
            slot = (int)num_slots++;
            slots[slot] = {em.field, a, 0};
        }
        slots[slot].sheets |= sheets;
        entry_slot[i] = slot;
        entry_sheets[i] = sheets;
    }

    IsoFieldGeometry geometry;
    geometry.sys = &state->mold.sys;
    geometry.atom_xyz = em.field_xyz;
    geometry.num_atoms = em.field_num_atoms;
    em.coarser = moving_coarser(em, state);
    em.meshes.mesh.passing = em.coarser > 1.0;
    const bool ok = iso_meshes_update(&em.meshes, state, slots, num_slots, em.coarser * iso_meshes_cell_size(es.resolution), em.field_key, &geometry);
    field_build_begin(em, state, field_key, spec);
    if (!ok) return 0;

    // Coloured by a field: the field at the vertices. Not of a mesh shown on the way to another isovalue, which goes
    // uncoloured: its values would be late or come and go with every mesh, and take the GPU from the next one
    bool vertex_field = false;
    if (em.meshes.interim) {
        em.values_key = 0;
        em.span = {};
    } else if (es.coloring == SurfaceColoring::Field && surface_field_available(es.field_kind, state->mold.sys)) {
        // What the values are of: the field (its kind, the frame) and the vertices
        uint64_t source = md_hash64(&es.field_kind, sizeof(es.field_kind), 0x5f1e1d);
        source = md_hash64(&state->animation.frame, sizeof(state->animation.frame), source);
        source = md_hash64_combine(source, atom_positions_hash(*state));
        const uint64_t values_key = md_hash64_combine(source, em.meshes.key);
        if (values_key != em.values_key) {
            // Begun now, taken below once it is done: the surfaces go uncoloured until then
            em.values_key = values_key;
            em.span = {};
            md_temp_scope_t temp = md_temp_begin();
            SurfaceFieldDesc desc = {};
            desc.kind        = es.field_kind;
            desc.sys         = &state->mold.sys;
            desc.state       = &state->mold.state;
            desc.source_hash = source;
            desc.density_cache = density_cache_of(state);
            if (surface_field_uses_basis(es.field_kind)) {
                desc.basis_atom_xyz = basis_atom_positions_extract(&desc.num_basis_atoms, temp, state->mold.sys, state->mold.state);
            }
#if MD_ENABLE_GPU
            desc.gpu_stream = state->gpu_stream;
            if (surface_field_is_orbital_ratio(desc.kind)) density_gpu_tiles_prepare(state, es_path::total_density, nullptr, &desc.gpu_density_tiles);
#endif
            SurfaceFieldPointSet points = {};
            points.xyz        = em.meshes.xyz;
            points.gpu_xyz    = em.meshes.gpu_xyz;
            points.gpu_stride = sizeof(float) * 4;
            points.count      = em.meshes.xyz_count;
            if (!surface_field_points_begin(&em.field_points, points, desc)) {
                md_gl_surface_mesh_set_values(&em.meshes.mesh, nullptr, nullptr, 0);
            }
            md_temp_end(temp);
        }
        const float* values = nullptr;
        size_t nv = 0;
        if (surface_field_points_poll(&em.field_points, &values, &nv) == SurfaceFieldPointsStatus::Done && values && nv == em.meshes.xyz_count) {
            // and its gradient along the surface, which the isolines take their width from
            md_temp_scope_t temp = md_temp_begin();
            float* gradients = (float*)md_temp_alloc(temp, sizeof(float) * 3 * MD_MAX(nv, (size_t)1));
            md_gl_surface_field_gradient(gradients, em.meshes.xyz, values, (uint32_t)nv, em.meshes.tri_index, em.meshes.tri_index_count);
            if (md_gl_surface_mesh_set_values(&em.meshes.mesh, values, gradients, (uint32_t)nv)) {
                em.span = surface_field_span_of(values, nv);
                color_scale_update_range(&es.field_map, em.span);
                MD_LOG_DEBUG("Isosurface meshes: %s at %zu vertices in %.1f ms (%s, over frames)", surface_field_kind_info(es.field_kind).label, nv,
                             em.field_points.seconds * 1.0e3, em.field_points.on_gpu ? "GPU" : "CPU");
            } else {
                md_gl_surface_mesh_set_values(&em.meshes.mesh, nullptr, nullptr, 0);
            }
            md_temp_end(temp);
        }
        vertex_field = em.span.valid;
    }

    const md_float4x4_t model = iso_meshes_model_matrix();
    size_t n = 0;
    for (size_t i = 0; i < count; ++i) {
        if (entry_slot[i] < 0) continue;
        const int k = entry_slot[i];
        for (int s = 0; s < 2; ++s) {
            if (!(entry_sheets[i] & (1u << s)) || em.meshes.index_count[k][s] == 0 || n >= cap) continue;
            md_gl_surface_t& surf = out[n++];
            surf = {};
            surf.mesh = &em.meshes.mesh;
            surf.index_offset = em.meshes.index_offset[k][s];
            surf.index_count  = em.meshes.index_count[k][s];
            surf.model = model;
            surf.color = iso.colors[i];
            surf.optical_density = iso.optical_densities[i];
            if (vertex_field) surf.coloring = MD_GL_SURFACE_VERTEX_FIELD;
        }
    }
    return n;
}

// Whether the representation has meshes to draw, as draw_representations_transparent_mesh draws them
static bool has_meshes(const ApplicationState* state, const Representation* rep) {
    if (rep->type != RepresentationType::ElectronicStructure || !rep->type_is_valid || !representation_shown(*state, *rep)) return false;
    const ElectronicStructureRepresentation& es = rep->electronic_structure;
    return electronic_structure_source_meshable(es.shown.source) && state->mold.sys.atom.count != 0 && es.display == ElectronicStructureDisplay::Isosurface;
}

bool electronic_structure_meshes_pending(const ApplicationState* state, const Representation* rep) {
    MD_ASSERT(state);
    MD_ASSERT(rep);
    const ElectronicStructureRepresentation& es = rep->electronic_structure;
    if (!has_meshes(state, rep) || !es.iso_mesh) return false;
    const EsIsoMesh& em = *es.iso_mesh;
    if (em.field_build || iso_meshes_busy(&em.meshes)) return true;
    // The values they are coloured by, where electronic_structure_mesh_surfaces brings them on
    return em.meshes.ok && !em.meshes.interim && es.coloring == SurfaceColoring::Field && surface_field_available(es.field_kind, state->mold.sys) &&
           surface_field_points_busy(em.field_points);
}

void electronic_structure_meshes_update(ApplicationState* state, Representation* rep) {
    MD_ASSERT(state);
    MD_ASSERT(rep);
    if (!has_meshes(state, rep)) return;
    ElectronicStructureRepresentation& es = rep->electronic_structure;
    IsoDesc iso;
    electronic_structure_iso_desc_init(&iso, es);
    md_gl_surface_t surfaces[16];      // 8 values, 2 sheets each
    electronic_structure_mesh_surfaces(surfaces, MD_COUNTOF(surfaces), state, rep, iso);
}

uint64_t electronic_structure_mesh_key(const ElectronicStructureRepresentation& es) {
    if (!es.iso_mesh) return 0;
    const EsIsoMesh& em = *es.iso_mesh;
    const uint64_t v[4] = {(uint64_t)(uintptr_t)&em, em.meshes.mesh.version, (uint64_t)em.meshes.ok | ((uint64_t)em.span.valid << 1),
                           em.meshes.num_slots};
    return md_hash64(v, sizeof(v), 0x150e5);
}

ColorScaleSpan electronic_structure_mesh_field_span(const ElectronicStructureRepresentation& es) {
    return es.iso_mesh ? es.iso_mesh->span : ColorScaleSpan{};
}
