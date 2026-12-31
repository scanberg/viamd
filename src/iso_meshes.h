#pragma once

// Isosurface meshes of the electronic structure, extracted from the fields themselves (md_gto_iso) rather than
// from a volume (md_gl_surface.h for the drawing).
//
// A set of meshes is up to ISO_MESHES_MAX_SLOTS slots, each a field at an isovalue (one or both sheets), all in
// one GL mesh. On the GPU (md_gto_iso_gpu) the slots are extracted together - the corner values are shared,
// a field in several slots costs its functions once - and the result is read back once; without a GPU device
// the double precision CPU path (md_gto_iso cache + mesh) does the same, slower. On the GPU the extraction is a
// job (md_gto_iso_gpu_job_t, run as a step job: task_system.h) advanced once a frame: the mesh shown stays the
// previous one until the job is done, so a long extraction never stalls the frame (the overlay tells how
// far it is). An isovalue changed meanwhile does not drop the job: its mesh is shown, then the newest value's is
// extracted. The CPU path is a pool task, over the pool's threads, to the same rules. One stopped from the overlay is
// not begun again until something else is wanted: the mesh shown stays.
//
// Before a job, the fields go to the device (md_gto_iso_gpu_set_t), which for a large density is seconds of CPU
// (its density matrix): a pool task does it, on a GPU stream of its own, while the mesh shown stays. The fields
// of an electronic structure representation are made by pool tasks too. A field that a pool task may be reading
// is let go of with iso_field_release, never md_gto_iso_field_destroy.
//
// Positions are in bohr, at the atoms of the current frame: the meshes go to world space by a scale of
// BOHR_TO_ANGSTROM (iso_meshes_model_matrix).

#include <md_gl_surface.h>
#include <color_scale.h>
#include <core/md_vec.h>
#include <core/md_str.h>
#include <core/md_gpu.h>

#include <stdint.h>
#include <stddef.h>
#include <memory>
#include <vector>

struct ApplicationState;
struct ElectronicStructureRepresentation;
struct Representation;
struct IsoDesc;
struct md_gto_iso_field_t;
struct md_gto_iso_cache_t;
struct md_attribute_slice_t;
struct md_system_t;
struct DensityCache;
enum class VolumeResolution;

static constexpr uint32_t ISO_MESHES_MAX_SLOTS = 16;

struct IsoMeshSlot {
    const md_gto_iso_field_t* field = nullptr;
    double   iso    = 0.0;      // > 0
    uint32_t sheets = 0;        // MD_GTO_ISO_SHEET_*
};

// Where a field's atoms are: the system whose attributes it is made of, and the positions (bohr) of its basis atoms.
// density_tiles: a density of more products than DENSITY_FIELD_PRODUCTS_MAX (density_cache.h) is made a field of its
// tiles, density_cache's, which only the GPU extracts (there is a device): neither the host nor the device then holds
// its products.
struct IsoFieldGeometry {
    const md_system_t* sys = nullptr;
    const md_float3_t* atom_xyz = nullptr;
    size_t num_atoms = 0;
    DensityCache* density_cache = nullptr;
    bool density_tiles = false;
};


struct IsoMeshes {
    md_gl_surface_mesh_t mesh = {};
    uint32_t num_slots = 0;
    uint32_t index_offset[ISO_MESHES_MAX_SLOTS][2] = {};   // [slot][0] the positive sheet, [1] the negative
    uint32_t index_count [ISO_MESHES_MAX_SLOTS][2] = {};
    uint64_t key = 0;           // of what the mesh is of
    bool     ok  = false;       // whether the last extraction succeeded (a failed one is not retried until the key changes)
    bool     on_gpu = false;    // which path made it
    bool     interim = false;   // of an earlier isovalue than the one wanted, shown on the way to it
    double   seconds = 0.0;     // what the last extraction took
    // The vertices, bohr, where a field is evaluated (surface_field_evaluate_points): on the host, packed
    // float3, and after a GPU extraction also where the extraction left them on the device (float4 per
    // vertex), so the evaluation reads them there instead of uploading them again
    float*   xyz = nullptr;
    uint32_t xyz_count = 0;
    uint32_t* tri_index = nullptr;  // the triangles on the host too, three per triangle, for the field's gradient
    uint32_t tri_index_count = 0;   // along the surface (md_gl_surface_field_gradient)
    md_gpu_addr_t gpu_xyz = 0;

    // The GPU extraction under way (a step job of an md_gto_iso_gpu_job_t: task_system.h, listed in the overlay while
    // it runs), of the slots whose key is job_key: until it is done the mesh above is the previous one
    struct IsoMeshJob* job = nullptr;
    uint64_t job_key = 0;
    uint64_t job_key_any_iso = 0;   // the key without the isovalues
    uint32_t job_slots = 0;

    // Kept between extractions of the same fields
    uint64_t fields_key = 0;
    void*    gpu_set = nullptr;     // md_gto_iso_gpu_set_t
    std::vector<std::shared_ptr<const void>> gpu_set_keep;    // what its fields' hints point at (iso_field_hold), while it lives
    void*    set_build = nullptr;   // the set being made on a worker thread (of these fields, or of the ones before)
    uint64_t set_failed_key = 0;    // the fields no set could be made of: extracted on the CPU
    void*    mesh_build = nullptr;  // the CPU extraction under way on worker threads: until it is taken the mesh above is the previous one
    // What the CPU cuts the meshes from, for a range of isovalues each. An extraction under way shares them (it only
    // reads them) and brings those it made once it is taken
    struct Caches {
        struct Cache {
            const md_gto_iso_field_t* field = nullptr;
            std::shared_ptr<const md_gto_iso_cache_t> cache;
            double lo = 0.0, hi = 0.0;
        } of[ISO_MESHES_MAX_SLOTS];
        double cell_size = 0.0;
    } caches;
};

// Brings the mesh up to date with the slots: extracts unless it already holds them. fields_key names the
// contents of the fields (a field can be freed and another made at the same address). geometry: where the
// fields' atoms are, the current frame's when NULL. Returns m->ok.
bool iso_meshes_update(IsoMeshes* m, ApplicationState* state, const IsoMeshSlot* slots, uint32_t num_slots, double cell_size, uint64_t fields_key,
                       const IsoFieldGeometry* geometry = nullptr);
void iso_meshes_free(IsoMeshes* m, ApplicationState* state);

// What the meshes hold of their fields, let go of before the fields are, while the mesh shown stays until one of the
// new fields is extracted: for fields of the same at other positions
void iso_meshes_drop_fields(IsoMeshes* m, ApplicationState* state);
// Whether a mesh is being made: its fields' set on a worker thread, a job on the GPU, or on the CPU's worker threads
bool iso_meshes_busy(const IsoMeshes* m);

// The key iso_meshes_update gives the mesh of these slots: the mesh is of them when it is m->key and no
// extraction is under way (iso_meshes_current)
uint64_t iso_meshes_slots_key(const IsoMeshSlot* slots, uint32_t num_slots, double cell_size, uint64_t fields_key);
bool     iso_meshes_current(const IsoMeshes* m, uint64_t slots_key);

// A field no longer used: destroyed now, or when the pool task that reads it ends
void iso_field_release(md_gto_iso_field_t* field);

// What the field's hint on the device points at (md_gto_iso_field_set_gpu_dmat: a density's tiles, which a set of it
// reads in place), held by every set made of the field for as long as that set lives, and by the field until it goes.
// Main thread.
void iso_field_hold(const md_gto_iso_field_t* field, std::shared_ptr<const void> keep);

// Frees what the pool tasks that are no longer wanted left behind, once they end: once a frame, whether or not any
// meshes are drawn (a representation's field let go of in the volume rendering mode is held until then).
void iso_meshes_collect();

// Stops the CPU extractions for a load, which stops every pool task: they are made again after it, unlike those stopped
// from the overlay. Before task_system::cancel_all.
void iso_meshes_interrupt();

// Waits for the pool tasks under way and frees what they made. Before the GPU device and the task system go.
void iso_meshes_shutdown(ApplicationState* state);

md_float4x4_t iso_meshes_model_matrix();

// Lattice spacing in bohr for a volume resolution: the same three steps of detail as the volumes
double iso_meshes_cell_size(VolumeResolution resolution);

// Fields at the atoms of the current frame. NULL on failure. Free with iso_field_release once given to meshes.
md_gto_iso_field_t* iso_field_create_orbital(const ApplicationState* state, md_str_t coefficient_path, const md_attribute_slice_t* slice);
// A density from the factors it is the sum of (md_qm_density_factors): an SCF density's orbitals (slice NULL), an
// excited state's attachment, detachment or difference factors (slice its state); of more than
// DENSITY_FIELD_PRODUCTS_MAX of them, where there is a device, from its tiles (IsoFieldGeometry.density_tiles), which
// the field holds. Main thread.
md_gto_iso_field_t* iso_field_create_density(ApplicationState* state, md_str_t density_path, const md_attribute_slice_t* slice);
// At a geometry the caller gives (a worker thread's copy of the positions, say), from data the caller holds: an
// orbital from its AO coefficients, a density as a sum of orbital products (md_gto_iso_field_create_products:
// right NULL for squares). Safe on any thread while g.sys lives.
md_gto_iso_field_t* iso_field_create_coefficients(const IsoFieldGeometry& g, const double* coeffs, size_t num_ao);
md_gto_iso_field_t* iso_field_create_products(const IsoFieldGeometry& g, const double* left, const double* right, const double* weight,
                                              size_t count, size_t num_ao);

// The surfaces of an electronic structure representation as meshes: the field its volume is evaluated from,
// cut at the values of 'iso' (electronic_structure_iso_desc_init). Fills 'out' (mesh, range, model matrix,
// colour, optical density; the caller sets the colouring) and returns how many there are; 0 when there is
// nothing to draw or the extraction failed.
//
// Coloured by a field (SurfaceColoring::Field), the field is evaluated at the vertices of the meshes
// (surface_field_evaluate_points: on the GPU where it can be) and the surfaces come with
// MD_GL_SURFACE_VERTEX_FIELD; the caller sets the colour map and the range. The colour scale's range follows
// the values on the vertices when it is automatic.
size_t electronic_structure_mesh_surfaces(md_gl_surface_t* out, size_t cap, ApplicationState* state, Representation* rep, const IsoDesc& iso);

// Brings a representation's meshes up to date, once a frame whether or not the view is drawn: lazy rendering draws
// the scene only when its key changes, and what electronic_structure_mesh_surfaces takes over frames (the field from
// its worker thread, the extraction's job, the field at the vertices) is to arrive all the same. Nothing for a
// representation without meshes to draw (hidden, another display, a field they are not made of).
void electronic_structure_meshes_update(ApplicationState* state, Representation* rep);

// Whether what the representation draws is still being made: the field of its meshes, the meshes themselves or the values
// they are coloured by (a screenshot waits for them). false for a representation without meshes to draw.
bool electronic_structure_meshes_pending(const ApplicationState* state, const Representation* rep);

// What the representation's meshes are as drawn (their geometry and the values at their vertices), for the key of the
// view: 0 without any
uint64_t electronic_structure_mesh_key(const ElectronicStructureRepresentation& es);

// The spread of the field over the vertices of the representation's meshes; not valid without any
ColorScaleSpan electronic_structure_mesh_field_span(const ElectronicStructureRepresentation& es);
void   electronic_structure_mesh_free(ApplicationState* state, ElectronicStructureRepresentation* es);
