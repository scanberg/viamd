#include <core/md_arena_allocator.h>
#include <core/md_bitset.h>
#include <core/md_hash.h>
#include <core/md_vec_math.h>

#include <viamd_event.h>
#include <window_menu.h>
#include <viamd.h>
#include <serialization_utils.h>
#include <representation.h>
#include <color_scale.h>
#include <property_grid.h>
#include <filter_input.h>

#include <color_utils.h>
#include <gpu_volume.h>
#include <md_render_bridge.h>
#include <app/imgui_impl_md_gpu.h>

#include <imgui_internal.h>
#include <imgui_widgets.h>

#include <implot_internal.h>
#include <implot_widgets.h>

#include <string.h>

#include "density_volume_core.h"

constexpr uint64_t interaction_surface_density_vol = HASH_STR_LIT64("interaction surface density volume");

enum LegendColorMapMode_ {
    LegendColorMapMode_Opaque,
    LegendColorMapMode_Transparent,
    LegendColorMapMode_Split,
};

// Of an ensemble of reference structures, at most this many are drawn: each is a part of the molecule per
// representation, drawn under its own transform
constexpr size_t DENSITY_VOLUME_MAX_SHOWN_STRUCTURES = 256;

// The datasets shown together in the window: as many volumes as a panel composites (PanelSurfaces, md_compose)
constexpr size_t DENSITY_VOLUME_MAX_DATASETS = 4;

// A representation of the reference structures. Its settings, name, filter and colours are those of a representation of
// the Representations window: the same Representation, edited with the same code (representation.h) and drawn as the
// main view draws it (md_render_bridge.h's panels). Its filter is evaluated within each reference structure, which is
// its context as a group's filter is the context of what is in the group: 'all' is the structure, residue(1) its first
// residue, and 'out' reaches outside of it. What it picks within each structure shown is drawn under the transform of
// that structure; a Cartoon's of it the lipids and nucleic acids too.
struct DensityVolumeRep {
    Representation rep = {};
    md_array(md_bitset_t) picked = nullptr;       // [structures shown] What the filter picks within each (heap)
    md_array(uint32_t) colors = nullptr;          // Its colours, per atom of the system, opaque
    md_array(uint32_t) faded = nullptr;           // Those of the structures after the first (ensemble_fade); empty: none
    bool dirty = true;                            // What its filter picks within the structures to be found again, then its colours
    bool colors_dirty = true;                     // Its colours to be made again

    // What the parts and colours were made for
    uint64_t built_version = 0;                   // DensityVolume::structures_version
    size_t   built_shown = 0;
    float    built_fade = 0.0f;
};

// An empty filter, or 'all' (v1's) or 'particles' (VIAL's), picks all of a structure: nothing to evaluate
static bool filter_is_all(const char* text) {
    md_str_t s = md_str_trim(md_str_from_cstr(text));
    return md_str_empty(s) || md_str_eq(s, MD_STR_LIT("all")) || md_str_eq(s, MD_STR_LIT("particles"));
}

// A dataset of the window: a volume of the script, how it is drawn, its reference structures and their
// representations, and where it is placed in the window's space: its base transform, which puts its own frame (its
// reference structure's, for an sdf) there, the identity by default, or what superimposes it on another dataset.
struct DensityDataset {
    uint32_t id = 0;
    bool     visible = true;
    md_float4x4_t base = md_float4x4_ident();

    // The volume property shown, by path; empty for none. Of an array of volumes, one of them: v[member + 1].
    SeriesKey volume_key = {};
    uint32_t  volume_member = 0;

    struct {
        bool enabled = true;
        struct {
            uint32_t lut[PANEL_TRANSFER_RES] = {};   // RGBA8 (ImU32): md_compose's transfer function, and the legend's
            float alpha_scale = 1.f;
            int colormap = DEFAULT_COLORMAP;
            bool dirty = true;
            float min_val = 0.0f;
            float max_val = 1.0f;
        } tf;
    } dvr;

    struct {
        bool enabled = false;
        float values[8] = {};
        md_float4_t colors[8] = {};
        size_t count = 0;
    } iso;

    // The volume on the GPU (gpu_volume.h), and where it was put when it was written: base * model_mat
    uint32_t      volume_gpu = 0;
    md_float4x4_t volume_model = {};

    struct {
        md_float3_t min = {0, 0, 0};
        md_float3_t max = {1, 1, 1};
    } clip_volume;
    md_float4_t clip_volume_color = {1,0,0,1};

    md_float3_t voxel_spacing = {1.0f, 1.0f, 1.0f};
    // v2's volumes are absolute densities: shown divided by the bulk density, where the script gives one, they read
    // as how many times bulk, 1 being bulk
    bool relative_to_bulk = false;
    double volume_bulk = NAN;

    // Compared with a volume from a cube file: another run's, or another system's, such as a mutant's against its wild
    // type's (density_volume_core.h). Its reference structure is placed on this one's by what the two have in common,
    // and it is sampled at this volume's voxels.
    enum CompareShow { CompareShow_This = 0, CompareShow_Difference, CompareShow_Other };
    struct {
        char    path[1024] = "";
        bool    load = false;                 // path to be read
        density_volume::Cube cube = {};
        bool    loaded = false;
        uint64_t generation = 0;              // of the cube: another read
        int     show = CompareShow_This;
        // Placed and sampled for what is shown, keyed by it (compare_key)
        uint64_t key = 0;
        bool    placed = false;
        bool    same_frame = false;           // Placed as it is: neither has a structure to place it by
        density_volume::Alignment al = {};
        double  covered = 0;
        float*  sampled = nullptr;            // the other at this volume's voxels
        size_t  sampled_count = 0;
        char    err[256] = "";
    } cmp;

    bool show_reference_structures = true;
    bool show_reference_ensemble = false;
    // The structures after the first of an ensemble, faded towards the background by this much: the first stands out
    float ensemble_fade = 0.5f;

    bool dirty_rep = true;      // The reference structures are to be evaluated again
    bool dirty_vol = true;
    bool wants_view = false;    // Another volume is shown: the view goes to the datasets once their extent is known
    bool has_extent = false;    // model_mat says where its voxels are

    // What the last update saw, which tells another volume, other data or another member apart
    SeriesKey seen_key = {};
    bool      seen_any = false;
    uint64_t  seen_data_version = 0;
    uint32_t  seen_member = 0;

    // How the volume shown stands against the script (series_state), what it is called ("v", "v[2]"), and how many
    // volumes its property has, as of the last update
    SeriesState volume_state = {};
    char volume_label[64] = "";
    uint32_t volume_count = 0;

    // The representations of the reference structures, in the order they are listed and drawn
    md_array(DensityVolumeRep) reps = nullptr;
    uint32_t next_rep_id = 1;

    // The reference structures as last evaluated: the atoms of each (kept, up to DENSITY_VOLUME_MAX_SHOWN_STRUCTURES),
    // where each is moved to align with the reference, and how many the script gives in all
    md_array(md_bitset_t) structures = nullptr;
    md_array(md_float4x4_t) structure_mats = nullptr;
    size_t   structure_count = 0;
    uint64_t structures_hash = 0;
    uint64_t structures_version = 1;   // Changes with the atoms of the structures

    // Reading a workspace: how many representations it says there are (-1 for a workspace from before it said)
    int workspace_rep_count = -1;

    // The volume's texture space to its own frame, where its voxels are
    md_float4x4_t model_mat = md_float4x4_ident();

    ApplicationState* app = nullptr;

    bool selected() const { return volume_key.path[0] != '\0'; }

    // Its texture space in the window's space
    md_float4x4_t world_model() const { return base * model_mat; }

    // The box of its voxels in the window's space; false before it is known
    bool world_bounds(md_float3_t* lo, md_float3_t* hi) const {
        if (!has_extent || !selected()) return false;
        const md_float4x4_t W = world_model();
        for (int c = 0; c < 8; ++c) {
            const md_float3_t t = {(c & 1) ? 1.0f : 0.0f, (c & 2) ? 1.0f : 0.0f, (c & 4) ? 1.0f : 0.0f};
            const md_float3_t p = md_float4x4_mul_float3(W, t, 1.0f);
            *lo = c ? md_float3_min(*lo, p) : p;
            *hi = c ? md_float3_max(*hi, p) : p;
        }
        return true;
    }

    // ## Representations of the reference structures

    DensityVolumeRep* add_rep(RepresentationType type = RepresentationType::BallAndStick, ColorMapping mapping = ColorMapping::Type) {
        DensityVolumeRep r = {};
        r.rep.type = type;
        r.rep.color_mapping = mapping;
        r.rep.node.id = next_rep_id++;
        snprintf(r.rep.name, sizeof(r.rep.name), "%s", "structure");
        md_array_push(reps, r, md_get_heap_allocator());
        return md_array_last(reps);
    }

    // What a representation holds of its evaluation, which belongs to the molecule of the system: it is made again
    // from its settings when it is drawn next
    static void release_picked(DensityVolumeRep& r) {
        md_allocator_i* heap = md_get_heap_allocator();
        for (size_t i = 0; i < md_array_size(r.picked); ++i) {
            md_bitset_free(&r.picked[i], heap);
        }
        md_array_shrink(r.picked, 0);
    }

    static void release_rep_resources(DensityVolumeRep& r) {
        md_allocator_i* heap = md_get_heap_allocator();
        release_picked(r);
        md_array_free(r.picked, heap);
        md_array_free(r.colors, heap);
        md_array_free(r.faded, heap);
        r.picked = nullptr;
        r.colors = nullptr;
        r.faded = nullptr;
        md_bitset_free(&r.rep.atom_mask, heap);
        r.dirty = true;
        r.colors_dirty = true;
    }

    void remove_rep(size_t idx) {
        MD_ASSERT(idx < md_array_size(reps));
        release_rep_resources(reps[idx]);
        for (size_t i = idx; i + 1 < md_array_size(reps); ++i) {
            reps[i] = reps[i + 1];
        }
        md_array_pop(reps);
    }

    void clone_rep(size_t idx) {
        MD_ASSERT(idx < md_array_size(reps));
        DensityVolumeRep copy = {};
        copy.rep = reps[idx].rep;
        // Its own atoms and colours, made when it is drawn
        copy.rep.atom_mask = {};
        copy.rep.node.id = next_rep_id++;
        md_array_push(reps, copy, md_get_heap_allocator());
        // Just after the original
        for (size_t i = md_array_size(reps) - 1; i > idx + 1; --i) {
            const DensityVolumeRep tmp = reps[i];
            reps[i] = reps[i - 1];
            reps[i - 1] = tmp;
        }
    }

    void remove_all_reps() {
        while (md_array_size(reps) > 0) {
            remove_rep(md_array_size(reps) - 1);
        }
    }

    void release_all_rep_resources() {
        for (size_t i = 0; i < md_array_size(reps); ++i) {
            release_rep_resources(reps[i]);
        }
    }

    // The atoms of the structures and where each goes. Those of the atoms are kept only when they changed: the
    // transforms change with every frame, the atoms seldom.
    void set_structures(const md_bitset_t* structs, const md_float4x4_t* mats, size_t count) {
        md_allocator_i* heap = md_get_heap_allocator();
        structure_count = count;
        const size_t kept = MD_MIN(count, DENSITY_VOLUME_MAX_SHOWN_STRUCTURES);

        md_array_resize(structure_mats, kept, heap);
        if (kept) md_memcpy(structure_mats, mats, kept * sizeof(md_float4x4_t));

        uint64_t hash = md_hash64(&kept, sizeof(kept), 0);
        for (size_t i = 0; i < kept; ++i) {
            hash = md_bitset_hash64(structs[i], hash);
        }
        if (hash != structures_hash || md_array_size(structures) != kept) {
            for (size_t i = 0; i < md_array_size(structures); ++i) {
                md_bitset_free(&structures[i], heap);
            }
            md_array_resize(structures, kept, heap);
            for (size_t i = 0; i < kept; ++i) {
                structures[i] = md_bitset_copy(structs[i], heap);
            }
            structures_hash = hash;
            structures_version += 1;
        }
    }

    void clear_structures() {
        md_allocator_i* heap = md_get_heap_allocator();
        for (size_t i = 0; i < md_array_size(structures); ++i) {
            md_bitset_free(&structures[i], heap);
        }
        md_array_shrink(structures, 0);
        md_array_shrink(structure_mats, 0);
        structure_count = 0;
        structures_hash = 0;
        structures_version += 1;
    }

    // The structures drawn: the first, or all that are kept of an ensemble
    size_t shown_structures() const {
        const size_t n = md_array_size(structures);
        return show_reference_ensemble ? n : MD_MIN(n, (size_t)1);
    }

    // What a representation's filter picks within each structure shown
    void build_picked(ApplicationState* state, DensityVolumeRep& r, size_t shown) {
        md_allocator_i* heap = md_get_heap_allocator();
        md_allocator_i* frame = state->allocator.frame;
        md_temp_scope_t temp = md_temp_begin_in(frame);
        MD_DEFER { md_temp_end(temp); };

        Representation& rep = r.rep;
        rep.type_is_valid = representation_particle_type_valid(*state, rep.type);

        // Within each structure what the filter picks, the structure its context. The first that fails says why.
        const bool all = filter_is_all(rep.filter.text);
        script::FilterResult failure = {};
        bool failed = false;
        bool dynamic = false;
        md_bitset_t picked_all = md_bitset_empty_set();
        release_picked(r);
        for (size_t i = 0; i < shown; ++i) {
            md_bitset_t picked = structures[i];
            if (!all) {
                script::FilterCtx ctx = filter_context(state);
                ctx.atoms = &structures[i];
                md_bitset_t out = md_bitset_empty_set();
                filter_evaluate(&rep.filter, &out, state->script.language, ctx, frame);
                dynamic |= rep.filter.result.is_dynamic;
                if (rep.filter.result.success) {
                    picked = out;
                } else {
                    picked = md_bitset_empty_set();
                    if (!failed) {
                        failure = rep.filter.result;
                        failed = true;
                    }
                }
            }
            md_array_push(r.picked, md_bitset_copy(picked, heap), heap);
            picked_all = md_bitset_or(picked_all, picked, frame);
        }

        if (all) {
            rep.filter.result = {};
            rep.filter.result.success = true;
        } else if (shown == 0) {
            // No structure to evaluate it within: whether it is valid at all, within the whole system
            md_bitset_t out = md_bitset_empty_set();
            filter_evaluate(&rep.filter, &out, state->script.language, filter_context(state), frame);
        } else if (failed) {
            rep.filter.result = failure;
            rep.filter.result.is_dynamic = dynamic;
        } else {
            rep.filter.result.is_dynamic = dynamic;
        }
        // What it shows in all: the span of the colour scale of an attribute
        md_bitset_assign(&rep.atom_mask, picked_all, heap);

        r.built_version = structures_version;
        r.built_shown = shown;
        r.dirty = false;
        r.colors_dirty = true;
    }

    // The colours of a representation, and those of the structures after the first of an ensemble, faded
    void build_colors(ApplicationState* state, DensityVolumeRep& r, size_t shown, float fade) {
        md_allocator_i* heap = md_get_heap_allocator();
        const size_t num_atoms = md_system_atom_count(&state->mold.sys);
        Representation& rep = r.rep;

        // Opaque: what is drawn is what the filter picks
        md_array_resize(r.colors, num_atoms, heap);
        representation_atom_colors(r.colors, num_atoms, state, &rep, &rep.atom_mask);
        for (size_t i = 0; i < num_atoms; ++i) {
            r.colors[i] |= 0xFF000000u;
        }

        // The other structures of an ensemble, towards the background
        md_array_shrink(r.faded, 0);
        if (shown > 1 && fade > 0.0f) {
            md_array_resize(r.faded, num_atoms, heap);
            const md_float3_t bg = state->visuals.background.color;
            const float t = MD_CLAMP(fade, 0.0f, 1.0f);
            for (size_t i = 0; i < num_atoms; ++i) {
                md_float4_t c = convert_color(r.colors[i]);
                c.x = c.x + (bg.x - c.x) * t;
                c.y = c.y + (bg.y - c.y) * t;
                c.z = c.z + (bg.z - c.z) * t;
                r.faded[i] = convert_color(c);
            }
        }

        r.built_fade = fade;
        r.colors_dirty = false;
    }

    // Those that need it, of those shown
    void update_reps(ApplicationState* state, bool frame_changed) {
        if (md_system_atom_count(&state->mold.sys) == 0 || !show_reference_structures) return;
        const size_t shown = shown_structures();
        const float fade = shown > 1 ? ensemble_fade : 0.0f;
        for (size_t i = 0; i < md_array_size(reps); ++i) {
            DensityVolumeRep& r = reps[i];
            if (r.built_version != structures_version || r.built_shown != shown) r.dirty = true;
            if (r.built_fade != fade) r.colors_dirty = true;
            if (frame_changed) {
                if (r.rep.filter.result.is_dynamic) r.dirty = true;
                if (r.rep.color_mapping == ColorMapping::SecondaryStructure || r.rep.color_mapping == ColorMapping::Attribute) r.colors_dirty = true;
            }
            if (!r.rep.enabled) continue;
            if (r.dirty) build_picked(state, r, shown);
            if (r.colors_dirty) build_colors(state, r, shown, fade);
        }
    }

    // ## Workspace: which volume is shown, and how

    static constexpr const char* const compare_show_names[] = { "This", "Difference", "Other" };

    // Its settings by path (serialization_utils.h): [DensityVolumeDataset], or [DensityVolume] of a workspace from
    // before there were datasets, whose keys these are
    void write_settings(viamd::serialization_state_t& s) {
        viamd::PathPrefix p;
        // The volume shown, by the series it is of
        if (volume_key.path[0] != '\0') {
            viamd::PathPrefix q = p.sub("Property");
            viamd::write_str(s, q("Source"), md_str_from_cstr(series_source_name(volume_key.source)));
            viamd::write_str(s, q("Path"), md_str_from_cstr(volume_key.path));
            if (volume_key.period != 0) viamd::write_int(s, q("Period"), (int)volume_key.period);
            if (volume_member != 0)     viamd::write_int(s, q("Member"), (int)volume_member);
        }
        viamd::write_bool(s, p("Visible"), visible);
        viamd::write_flt_vec(s, p("Base"), base.elem[0], 16);
        viamd::PathPrefix d = p.sub("Dvr");
        viamd::write_bool(s, d("Enabled"), dvr.enabled);
        viamd::write_named(s, d("Colormap"), dvr.tf.colormap, color_scale_colormap_name);
        viamd::write_flt(s, d("AlphaScale"), dvr.tf.alpha_scale);
        const float range[2] = { dvr.tf.min_val, dvr.tf.max_val };
        viamd::write_flt_vec(s, d("Range"), range, 2);

        viamd::PathPrefix i = p.sub("Iso");
        viamd::write_bool(s, i("Enabled"), iso.enabled);
        viamd::write_int(s, i("Level"), (int)iso.count);
        for (size_t k = 0; k < iso.count; ++k) {
            viamd::PathPrefix q = i.sub("Level", (int)k);
            viamd::write_flt(s, q("Value"), iso.values[k]);
            viamd::write_vec4(s, q("Color"), iso.colors[k]);
        }
        viamd::PathPrefix c = p.sub("Clip");
        viamd::write_vec3(s, c("Min"), clip_volume.min);
        viamd::write_vec3(s, c("Max"), clip_volume.max);
        viamd::write_vec4(s, c("Color"), clip_volume_color);

        viamd::write_bool(s, p("RelativeToBulk"), relative_to_bulk);
        // The volume compared with, when there is one
        if (cmp.path[0] != '\0') {
            viamd::PathPrefix q = p.sub("Compare");
            viamd::write_str(s, q("File"), md_str_from_cstr(cmp.path));
            viamd::write_enum(s, q("Show"), cmp.show, viamd::enum_names(compare_show_names));
        }
        viamd::write_bool(s, p("ShowReferenceStructures"), show_reference_structures);
        viamd::write_bool(s, p("ShowReferenceEnsemble"), show_reference_ensemble);
        viamd::write_flt(s, p("EnsembleFade"), ensemble_fade);
        // The [DensityVolumeRepresentation] sections after this one, said even when there are none
        viamd::write_int(s, p("RepresentationCount"), (int)md_array_size(reps));
    }

    void read_settings(viamd::Entries& e) {
        viamd::PathPrefix p;
        viamd::PathPrefix q = p.sub("Property");
        md_str_t path = {};
        if (viamd::get(e, q("Path"), path)) {
            SeriesSource source = SeriesSource_Script;
            uint32_t period = 0;
            md_str_t name;
            if (viamd::get(e, q("Source"), name)) series_source_from_name(&source, name, &period);
            int v = 0;
            if (viamd::get(e, q("Period"), v)) period = (uint32_t)MD_MAX(v, 0);
            int member = 0;
            viamd::get(e, q("Member"), member);
            volume_key = series_key(source, path, SeriesVariant_Values, period);
            volume_member = (uint32_t)MD_MAX(member, 0);
        }
        viamd::get(e, p("Visible"), visible);
        float b[16];
        if (viamd::get(e, p("Base"), b, 16)) md_memcpy(base.elem, b, sizeof(b));
        viamd::PathPrefix d = p.sub("Dvr");
        viamd::get(e, d("Enabled"), dvr.enabled);
        viamd::get_named(e, d("Colormap"), dvr.tf.colormap, color_scale_colormap_index);
        viamd::get(e, d("AlphaScale"), dvr.tf.alpha_scale);
        float range[2];
        if (viamd::get(e, d("Range"), range, 2)) {
            dvr.tf.min_val = range[0];
            dvr.tf.max_val = range[1];
        }
        viamd::PathPrefix i = p.sub("Iso");
        viamd::get(e, i("Enabled"), iso.enabled);
        int count = (int)iso.count;
        viamd::get_count(e, i("Level"), count, (int)MD_COUNTOF(iso.values));
        iso.count = (size_t)count;
        for (size_t k = 0; k < iso.count; ++k) {
            viamd::PathPrefix l = i.sub("Level", (int)k);
            viamd::get(e, l("Value"), iso.values[k]);
            viamd::get(e, l("Color"), iso.colors[k]);
        }
        viamd::PathPrefix c = p.sub("Clip");
        viamd::get(e, c("Min"), clip_volume.min);
        viamd::get(e, c("Max"), clip_volume.max);
        viamd::get(e, c("Color"), clip_volume_color);

        viamd::get(e, p("RelativeToBulk"), relative_to_bulk);
        viamd::PathPrefix m = p.sub("Compare");
        if (viamd::get(e, m("File"), cmp.path, sizeof(cmp.path))) cmp.load = true;
        viamd::get_enum(e, m("Show"), cmp.show, viamd::enum_names(compare_show_names));
        viamd::get(e, p("ShowReferenceStructures"), show_reference_structures);
        viamd::get(e, p("ShowReferenceEnsemble"), show_reference_ensemble);
        viamd::get(e, p("EnsembleFade"), ensemble_fade);
        int rep_count = 0;
        if (viamd::get(e, p("RepresentationCount"), rep_count)) workspace_rep_count = MD_MAX(rep_count, 0);

        // Workspaces from before the two were exclusive can have both on: DVR wins, as it did by default
        if (dvr.enabled && iso.enabled) iso.enabled = false;
        ensemble_fade = MD_CLAMP(ensemble_fade, 0.0f, 1.0f);
        dvr.tf.dirty = true;
        dirty_rep = true;
        dirty_vol = true;
    }

    void serialize(viamd::serialization_state_t& state) {
        viamd::write_section_header(state, MD_STR_LIT("DensityVolumeDataset"));
        write_settings(state);
        // Each representation of the reference structures in a section of its own after this one, with the entries
        // of a representation of the Representations window
        for (size_t i = 0; i < md_array_size(reps); ++i) {
            viamd::write_section_header(state, MD_STR_LIT("DensityVolumeRepresentation"));
            representation_write_entries(state, app, reps[i].rep);
        }
    }

    // The representation the entries of a workspace from before there were several are of
    DensityVolumeRep* legacy_rep() {
        if (md_array_size(reps) == 0) add_rep();
        return reps;
    }

    // The keys of workspaces from before the paths whose meaning changed: of the one representation there was
    void read_legacy(viamd::Entries& e) {
        if (const md_str_t* v = viamd::get_value(e, MD_STR_LIT("RepType"))) {
            viamd::extract_enum(legacy_rep()->rep.type, *v, (int)RepresentationType::Cartoon + 1);
        }
        if (const md_str_t* v = viamd::get_value(e, MD_STR_LIT("RepColorMapping"))) {
            viamd::extract_enum(legacy_rep()->rep.color_mapping, *v, (int)ColorMapping::Count);
        }
        if (const md_str_t* v = viamd::get_value(e, MD_STR_LIT("RepParam"))) {
            // Its parameters were the scales, in the order of a representation's
            viamd::extract_flt_vec(legacy_rep()->rep.scale.elem, 4, *v);
        }
        if (const md_str_t* v = viamd::get_value(e, MD_STR_LIT("RepColor"))) {
            viamd::extract_vec4(legacy_rep()->rep.base_color, *v);
        }
    }

    void deserialize_rep(viamd::deserialization_state_t& state) {
        DensityVolumeRep* r = add_rep();
        representation_read(&r->rep, state, MD_STR_LIT("DensityVolumeRepresentation"));
        // Only representations of atoms are drawn here
        if (r->rep.type > RepresentationType::Cartoon) {
            r->rep.type = RepresentationType::BallAndStick;
        }
    }

    void deserialize_end() {
        // A workspace from before there were several, or from before there was a choice: one as there always was
        if (workspace_rep_count < 0 && md_array_size(reps) == 0) {
            add_rep();
        }
    }

    // What it holds, let go: the GPU's volume, its structures, its representations' resources, the cube compared with
    void free_all() {
#if MD_ENABLE_GPU
        gpu_volume_destroy(&volume_gpu);
#endif
        remove_all_reps();
        md_array_free(reps, md_get_heap_allocator());
        clear_structures();
        md_array_free(structures, md_get_heap_allocator());
        md_array_free(structure_mats, md_get_heap_allocator());
        compare_clear();
    }

    void update(ApplicationState* state, bool frame_changed_in, bool program_changed) {
        md_allocator_i* temp_arena = state->allocator.frame;
        md_temp_scope_t temp_scope = md_temp_begin_in(temp_arena);
        MD_DEFER { md_temp_end(temp_scope); };

        if (dvr.tf.dirty) {
            dvr.tf.dirty = false;
            // The colour map's colours, and an opacity rising with the value to a third (that of a slab 1/150 of the
            // box thick), scaled
            for (int i = 0; i < PANEL_TRANSFER_RES; ++i) {
                const float t = (float)i / (float)(PANEL_TRANSFER_RES - 1);
                ImVec4 c = ImPlot::SampleColormap(t, dvr.tf.colormap);
                c.w = MD_CLAMP(MD_MIN(160.0f * t * t, 0.341176f) * dvr.tf.alpha_scale, 0.0f, 1.0f);
                dvr.tf.lut[i] = ImGui::ColorConvertFloat4ToU32(c);
            }
        }

        // Resolved by path every frame: the evaluation's table is rebuilt when the script recompiles
        const bool selected = volume_key.path[0] != '\0';
        SeriesVolumeView vol_view = {};
        const bool resolved = selected && series_resolve_volume(&vol_view, state, volume_key, volume_member);
        if (resolved) {
            // Of an array which became shorter, the last of it
            volume_member = vol_view.member;
        }

        const float* vol_data = resolved ? vol_view.data : NULL;
        const uint32_t* vol_dim = vol_view.dim;
        volume_state = resolved ? vol_view.state : SeriesState{};
        volume_count = resolved ? vol_view.count : 0;
        md_str_copy_to_char_buf(volume_label, sizeof(volume_label), md_str_from_cstr(vol_view.label));
        const script::Ref vis_ref = vol_view.vis_ref;
        const uint64_t data_version = vol_view.version;

        if (!seen_any || !series_key_equal(seen_key, volume_key)) {
            // Another volume, or the first: looked at whole when its extent is known, wherever the view was
            if (selected) wants_view = true;
            seen_any = true;
            seen_key = volume_key;
            has_extent = false;
            dirty_vol = true;
            dirty_rep = true;
        }

        if (program_changed) {
            dirty_vol = true;
            dirty_rep = true;
        }

        if (seen_data_version != data_version) {
            seen_data_version = data_version;
            dirty_vol = true;
        }

        // Another volume of the array: other data, and other reference structures
        if (seen_member != volume_member) {
            seen_member = volume_member;
            dirty_vol = true;
            dirty_rep = true;
        }

        const bool frame_changed = frame_changed_in;
        if (frame_changed) dirty_rep = true;

        if (dirty_rep) {
            if (vol_data && !script::ref_empty(vis_ref)) {
                dirty_rep = false;
                bool result = false;
                script::Drawing vis = {};

                if (script::valid(state->script.eval_ir)) {
                    script::drawing_init(&vis, state->allocator.frame);
                    // The run: v2 places an sdf's structures by fitting them onto its reference, frame 0 of the run
                    script::DrawCtx ctx = {
                        .prog = state->script.eval_ir,
                        .sys = &state->mold.sys,
                        .state = &state->mold.state,
                        .eval = state->script.eval,
                        .run = md_str_from_cstr(state->mold.run),
                    };
                    // The structures of the member shown: subidx i is the i-th volume of an array, 0 the one volume
                    result = script::draw_ref(&vis, vis_ref, (int)vol_view.member, ctx, script::DRAW_SDF);
                }

                // Where the voxels are, as the script published it (v2), whether or not it has structures to draw
                {
                    if (vol_view.placed) {
                        // Where the voxels are, as the script published it: the texture's u runs along the data's
                        // innermost axis, w along its outermost
                        const md_float3_t a0 = md_float3_mul1(vol_view.basis[2], (float)vol_dim[2]);
                        const md_float3_t a1 = md_float3_mul1(vol_view.basis[1], (float)vol_dim[1]);
                        const md_float3_t a2 = md_float3_mul1(vol_view.basis[0], (float)vol_dim[0]);
                        model_mat = md_float4x4_ident();
                        model_mat.col[0] = md_float4_from_float3(a0, 0.0f);
                        model_mat.col[1] = md_float4_from_float3(a1, 0.0f);
                        model_mat.col[2] = md_float4_from_float3(a2, 0.0f);
                        model_mat.col[3] = md_float4_from_float3(vol_view.origin, 1.0f);
                        voxel_spacing = md_float3_t{md_float3_length(vol_view.basis[2]), md_float3_length(vol_view.basis[1]), md_float3_length(vol_view.basis[0])};
                        has_extent = true;
                    }
                }
                if (result) {
                    if (!vol_view.placed && vis.sdf.extent) {
                        // v1: a cube of half extent extent
                        const float s = vis.sdf.extent;
                        md_float3_t min_aabb = md_float3_set1(-s);
                        md_float3_t max_aabb = md_float3_set1( s);
                        const md_float3_t ext = max_aabb - min_aabb;
                        model_mat = md_float4x4_ident();
                        model_mat.col[0].x = ext.x;
                        model_mat.col[1].y = ext.y;
                        model_mat.col[2].z = ext.z;
                        model_mat.col[3] = md_float4_from_float3(min_aabb, 1.0f);
                        voxel_spacing = md_float3_t{2*s / vol_dim[0], 2*s / vol_dim[1], 2*s / vol_dim[2]};
                        has_extent = true;
                    }
                    const size_t count = MD_MIN(md_array_size(vis.sdf.structures), md_array_size(vis.sdf.matrices));
                    set_structures(vis.sdf.structures, vis.sdf.matrices, count);
                } else {
                    clear_structures();
                }
            }
        }

        update_reps(state, frame_changed);

        volume_bulk = resolved ? vol_view.bulk : NAN;
        if (cmp.load) {
            cmp.load = false;
            compare_read();
        }
        if (cmp.loaded && vol_data) {
            const uint64_t key = compare_key(state, vol_view);
            if (key != cmp.key) {
                cmp.key = key;
                compare_place(state, vol_view, temp_arena);
                dirty_vol = true;
            }
        }
        // Put elsewhere (its voxels, or its base): written again, where it is now
        const md_float4x4_t world = world_model();
        if (md_memcmp(&volume_model, &world, sizeof(world)) != 0) dirty_vol = true;
        if (dirty_vol) {
            if (vol_data) {
                dirty_vol = false;
                // Its innermost axis is the texture's width
                const int dim[3] = { (int)vol_dim[2], (int)vol_dim[1], (int)vol_dim[0] };
                const size_t n = (size_t)dim[0] * dim[1] * dim[2];
                const bool compared = cmp.placed && cmp.show != CompareShow_This && cmp.sampled_count == n;
                // Relative to bulk: each by its own bulk density; the other's from its file, which has it when viamd
                // wrote it. Without it, both as they are.
                const bool rel = relative_to_bulk && volume_bulk > 0.0 && (!compared || cmp.cube.bulk > 0.0);
                const float s_this  = rel ? (float)(1.0 / volume_bulk) : 1.0f;
                const float s_other = rel && compared ? (float)(1.0 / cmp.cube.bulk) : 1.0f;
                const float* data = vol_data;
                if (compared || s_this != 1.0f) {
                    float* out = (float*)md_alloc(temp_arena, n * sizeof(float));
                    if (!compared) {
                        for (size_t i = 0; i < n; ++i) out[i] = vol_data[i] * s_this;
                    } else if (cmp.show == CompareShow_Difference) {
                        for (size_t i = 0; i < n; ++i) out[i] = vol_data[i] * s_this - cmp.sampled[i] * s_other;
                    } else {
                        for (size_t i = 0; i < n; ++i) out[i] = cmp.sampled[i] * s_other;
                    }
                    data = out;
                }
                volume_model = world;
#if MD_ENABLE_GPU
                if (!gpu_volume_upload(gpu_volume_ensure(&volume_gpu), MD_GPU_FORMAT_R32_FLOAT, dim, data, world)) {
                    MD_LOG_ERROR("Density Volume: the volume (%d x %d x %d) could not be put on the GPU", dim[0], dim[1], dim[2]);
                }
#endif
            }
        }
    }

    // ## Comparing

    void compare_clear() {
        density_volume::cube_free(&cmp.cube);
        if (cmp.sampled) md_free(md_get_heap_allocator(), cmp.sampled, cmp.sampled_count * sizeof(float));
        const int show = cmp.show;
        cmp = {};
        cmp.show = show;
        dirty_vol = true;
    }

    void compare_read() {
        char path[sizeof(cmp.path)];
        md_memcpy(path, cmp.path, sizeof(path));
        compare_clear();
        md_memcpy(cmp.path, path, sizeof(path));
        if (!path[0]) return;
        cmp.loaded = density_volume::cube_read(&cmp.cube, md_str_from_cstr(path), md_get_heap_allocator(), cmp.err, sizeof(cmp.err));
        cmp.generation += 1;
        cmp.key = 0;
    }

    // What placing and sampling the other depends on: this volume (which, its data, its grid) and the cube
    uint64_t compare_key(const ApplicationState* state, const SeriesVolumeView& v) {
        uint64_t h = md_hash64(&volume_key, sizeof(volume_key), cmp.generation + 1);
        h = md_hash64(&v.member, sizeof(v.member), h);
        h = md_hash64(&v.version, sizeof(v.version), h);
        h = md_hash64(v.dim, sizeof(v.dim), h);
        h = md_hash64(&v.origin, sizeof(v.origin), h);
        h = md_hash64(v.basis, sizeof(v.basis), h);
        const uint64_t fp = script::fingerprint(state->script.eval_ir);
        h = md_hash64(&fp, sizeof(fp), h);
        return h ? h : 1;
    }

    // The other placed on this volume by the two reference structures, this one's at frame 0 as the volume is made,
    // and sampled at this volume's voxels
    void compare_place(ApplicationState* state, const SeriesVolumeView& v, md_allocator_i* temp) {
        cmp.placed = false;
        cmp.same_frame = false;
        cmp.err[0] = 0;
        if (!v.placed) {
            snprintf(cmp.err, sizeof(cmp.err), "only VIAL's volumes say where their voxels are");
            return;
        }
        // This volume's first structure where the volume is made: frame 0, in the volume's frame
        md_system_state_t st0 = {.alloc = temp};
        md_system_state_init(&st0, state->mold.sys.atom.count);
        md_array(int32_t) atoms = nullptr;
        md_float3_t* xyz = nullptr;
        if (script::valid(state->script.eval_ir) && extract_frame(state, 0, &st0)) {
            script::Drawing vis = {};
            script::drawing_init(&vis, temp);
            script::DrawCtx ctx = {
                .prog = state->script.eval_ir,
                .sys = &state->mold.sys,
                .state = &st0,
                .eval = state->script.eval,
                .run = md_str_from_cstr(state->mold.run),
            };
            if (script::draw_ref(&vis, v.vis_ref, (int)v.member, ctx, script::DRAW_SDF) && md_array_size(vis.sdf.structures) > 0 &&
                md_array_size(vis.sdf.matrices) > 0) {
                const md_float4x4_t M = vis.sdf.matrices[0];
                xyz = (md_float3_t*)md_alloc(temp, st0.num_atoms * sizeof(md_float3_t));
                md_memcpy(xyz, st0.xyz, st0.num_atoms * sizeof(md_float3_t));
                md_bitset_iter_t it = md_bitset_iter(vis.sdf.structures[0]);
                while (md_bitset_iter_next(&it)) {
                    md_array_push(atoms, (int32_t)it.idx, temp);
                    xyz[it.idx] = md_float4x4_mul_float3(M, xyz[it.idx], 1.0f);
                }
            }
        }
        if (md_array_size(atoms) == 0 && cmp.cube.num_atoms == 0) {
            // Two densities of the run's frame (density()): as they are
            cmp.al = density_volume::Alignment{};
            cmp.same_frame = true;
        } else if (!density_volume::align(&cmp.al, &state->mold.sys, atoms, md_array_size(atoms), xyz, cmp.cube, temp, cmp.err, sizeof(cmp.err))) {
            return;
        }
        const size_t n = (size_t)v.dim[0] * v.dim[1] * v.dim[2];
        if (cmp.sampled_count != n) {
            if (cmp.sampled) md_free(md_get_heap_allocator(), cmp.sampled, cmp.sampled_count * sizeof(float));
            cmp.sampled = (float*)md_alloc(md_get_heap_allocator(), n * sizeof(float));
            cmp.sampled_count = n;
        }
        density_volume::Grid to;
        md_memcpy(to.dim, v.dim, sizeof(to.dim));
        to.origin = v.origin;
        md_memcpy(to.basis, v.basis, sizeof(to.basis));
        cmp.covered = density_volume::resample(cmp.sampled, to, cmp.cube.grid, cmp.al);
        cmp.placed = true;
    }

    void draw_section_compare(ApplicationState* state) {
        if (!prop::section("Compare")) return;
        prop::row("with", "A volume exported from another run or system (File > Export > Gaussian Cube): placed on this one by what their reference structures have in common");
        {
            const md_str_t name = cmp.path[0] ? md_str_from_cstr(cmp.path) : md_str_t{};
            const char* base = cmp.path;
            for (const char* c = cmp.path; *c; ++c) if (*c == '/' || *c == '\\') base = c + 1;
            const float w = prop::control_width();
            const float bw = ImGui::GetFrameHeight();
            if (ImGui::Button(name.len ? base : "Open a cube file...", ImVec2(cmp.path[0] ? w - bw - ImGui::GetStyle().ItemSpacing.x : w, 0))) {
                char buf[sizeof(cmp.path)] = "";
                if (application::file_dialog(buf, sizeof(buf), application::FileDialogFlag_Open, MD_STR_LIT("cube"))) {
                    md_memcpy(cmp.path, buf, sizeof(buf));
                    cmp.load = true;
                }
            }
            if (cmp.path[0]) {
                ImGui::SetItemTooltip("%s", cmp.path);
                ImGui::SameLine();
                if (ImGui::Button("x##compare_clear", ImVec2(bw, 0))) {
                    compare_clear();
                }
                ImGui::SetItemTooltip("Compare with nothing");
            }
        }
        if (cmp.loaded) {
            const char* modes[] = {"this", "this \xE2\x88\x92 other", "other"};
            prop::row("show", "This volume, the difference, or the other sampled at this one's voxels; set a colormap and range around 0 for the difference");
            if (ImGui::Combo("##compare_show", &cmp.show, modes, IM_ARRAYSIZE(modes))) dirty_vol = true;
            if (cmp.placed) {
                if (cmp.same_frame) {
                    prop::hint("Neither has a structure: placed as it is, in the same frame");
                } else {
                    prop::hint("Placed by %zu of %zu heavy atoms (the other has %zu), %.2f \xC3\x85 apart%s; covers %.0f%% of this volume",
                               cmp.al.matched, cmp.al.this_heavy, cmp.al.other_heavy, cmp.al.rmsd,
                               cmp.al.incomplete ? ", the search gave up" : "", 100.0 * cmp.covered);
                }
                if (relative_to_bulk && volume_bulk > 0.0 && cmp.show != CompareShow_This && !(cmp.cube.bulk > 0.0)) {
                    prop::hint("The other's file has no bulk density: both are shown as they are");
                }
            }
        }
        if (cmp.err[0]) {
            prop::hint("%s", cmp.err);
        }
        (void)state;
        prop::section_end();
    }

    // ## Settings

    // The volume properties of the script, one to pick: picking one replaces the other, picking it again hides it
    void draw_volume_choices(ApplicationState* state) {
        int candidate_count = 0;
        auto list = [&](uint32_t period) {
            series_for_each_script_property(state, SeriesSource_Script, script::OUTPUT_VOLUME, [&](const SeriesKey& over_all) {
                SeriesKey key = over_all;
                key.period = period;
                char label[96];
                series_label(label, sizeof(label), state, key);
                const uint32_t count = series_volume_count(state, key);
                if (count > 1) {
                    const size_t len = strnlen(label, sizeof(label));
                    snprintf(label + len, sizeof(label) - len, " \xC2\xB7 %u volumes", count);
                }
                const bool is_selected = series_key_equal(key, volume_key);
                ImGui::PushID((int)period);
                ImPlot::ItemIcon(series_default_color(state, key)); ImGui::SameLine();
                if (ImGui::Selectable(label, is_selected)) {
                    volume_key = is_selected ? SeriesKey{} : key;
                    volume_member = 0;
                }
                if (ImGui::IsItemHovered()) {
                    const md_str_t ident = series_script_ident(key);
                    script_visualize_ref(state, script::output_ref(state->script.eval_ir, ident), -1, script::DRAW_DEFAULT);
                    script_set_hovered_property(state, ident);
                }
                ImGui::PopID();
                candidate_count += 1;
            });
        };
        // Over every frame, and over each timeline period: "v (Production)"
        list(0);
        for (int i = 0; i < state->timeline.periods.count && candidate_count > 0; ++i) {
            if (i == 0) ImGui::SeparatorText("Over a period");
            list(state->timeline.periods.items[i].id);
        }
        if (candidate_count == 0) {
            ImGui::TextDisabled("No volume properties in the script.");
        }
    }

    // Of an array of volumes ('sdf(...) in residue(1:n)'), the one shown, as the script names them
    void draw_member_slider(ApplicationState* state, float width) {
        const md_str_t ident = series_script_ident(volume_key);
        int m = (int)volume_member + 1;
        char fmt[96];
        snprintf(fmt, sizeof(fmt), MD_STR_FMT "[%%d] of %u", MD_STR_ARG(ident), volume_count);
        ImGui::SetNextItemWidth(width);
        if (ImGui::SliderInt("##member", &m, 1, (int)volume_count, fmt, ImGuiSliderFlags_AlwaysClamp)) {
            volume_member = (uint32_t)(m - 1);
        }
        if (ImGui::IsItemHovered() || ImGui::IsItemActive()) {
            // Whose volume it is: the reference structures of that one
            script_visualize_ref(state, script::output_ref(state->script.eval_ir, ident), (int)volume_member, script::DRAW_DEFAULT);
            script_set_hovered_property(state, ident);
        }
    }

    void draw_section_volume(ApplicationState* state) {
        if (!prop::section("Volume")) return;
        char preview[96] = "none";
        if (volume_key.path[0] != '\0') {
            series_label(preview, sizeof(preview), state, volume_key);
        }
        prop::row("property", "A volume of the script (sdf(...) and the like), which can also be dragged here from its mark in the script editor");
        if (ImGui::BeginCombo("##property", preview, ImGuiComboFlags_HeightLarge)) {
            draw_volume_choices(state);
            ImGui::EndCombo();
        }
        if (volume_count > 1) {
            prop::row("volume", "Of the array of volumes, the one shown");
            draw_member_slider(state, -FLT_MIN);
        }
        if (volume_bulk > 0.0) {
            prop::row("relative to bulk", "The density divided by the same particles' density over the unit cell: 1 is bulk, 2 twice it");
            if (ImGui::Checkbox("##relative_to_bulk", &relative_to_bulk)) dirty_vol = true;
        }
        if (volume_key.path[0] != '\0' && volume_state.status != SeriesStatus_Current) {
            char tip[256];
            series_state_describe(tip, sizeof(tip), volume_state);
            if (tip[0]) prop::hint("%s", tip);
        }
        prop::section_end();
    }

    void draw_section_rendering() {
        if (!prop::section("Rendering")) return;
        // One or the other (or neither): the two are separate renderers and never mixed
        const char* modes[] = {"Off", "Direct volume rendering", "Isosurfaces"};
        int mode = dvr.enabled ? 1 : iso.enabled ? 2 : 0;
        prop::row("mode");
        if (ImGui::Combo("##mode", &mode, modes, IM_ARRAYSIZE(modes))) {
            dvr.enabled = mode == 1;
            iso.enabled = mode == 2;
        }
        if (dvr.enabled) {
            prop::row("colormap");
            const ImVec2 size = {prop::control_width(), ImGui::GetFrameHeight()};
            if (ImPlot::ColormapButton(ImPlot::GetColormapName(dvr.tf.colormap), size, dvr.tf.colormap)) {
                ImGui::OpenPopup("Colormap Selector");
            }
            if (ImGui::BeginPopup("Colormap Selector")) {
                for (int map = 4; map < ImPlot::GetColormapCount(); ++map) {
                    if (ImPlot::ColormapButton(ImPlot::GetColormapName(map), size, map)) {
                        dvr.tf.colormap = map;
                        dvr.tf.dirty = true;
                        ImGui::CloseCurrentPopup();
                    }
                }
                ImGui::EndPopup();
            }
            prop::row("opacity", "Scale of the opacity of the transfer function");
            if (ImGui::SliderFloat("##alpha_scale", &dvr.tf.alpha_scale, 0.001f, 10.f, "%.3f", ImGuiSliderFlags_Logarithmic)) {
                dvr.tf.dirty = true;
            }
            const float tf_min = 0.0f;
            const float tf_max = 1000.0f;
            prop::row("min value", "The value at the start of the colormap");
            ImGui::SliderFloat("##tf_min", &dvr.tf.min_val, tf_min, dvr.tf.max_val, "%.3f", ImGuiSliderFlags_Logarithmic);
            prop::row("max value", "The value at the end of the colormap");
            ImGui::SliderFloat("##tf_max", &dvr.tf.max_val, dvr.tf.min_val, tf_max, "%.3f", ImGuiSliderFlags_Logarithmic);
        }
        if (iso.enabled) {
            // Each isosurface: its value and colour
            const float gap = ImGui::GetStyle().ItemInnerSpacing.x;
            const float btn = ImGui::GetFrameHeight();
            int remove = -1;
            for (int i = 0; i < (int)iso.count; ++i) {
                ImGui::PushID(i);
                prop::row(i == 0 ? "isovalues" : "");
                ImGui::SetNextItemWidth(MD_MAX(prop::control_width() - 2.0f * (btn + gap), 1.0f));
                ImGui::SliderFloat("##isovalue", &iso.values[i], 0.0f, 10.f, "%.3f", ImGuiSliderFlags_Logarithmic);
                ImGui::SameLine(0.0f, gap);
                ImGui::ColorEdit4Minimal("##color", iso.colors[i].elem);
                ImGui::SameLine(0.0f, gap);
                if (ImGui::DeleteButton(ICON_FA_XMARK, ImVec2(btn, btn))) {
                    remove = i;
                }
                ImGui::SetItemTooltip("Remove the isosurface");
                ImGui::PopID();
            }
            if (remove >= 0) {
                for (int j = remove; j < (int)iso.count - 1; ++j) {
                    iso.colors[j] = iso.colors[j+1];
                    iso.values[j] = iso.values[j+1];
                }
                iso.count -= 1;
            }
            prop::row(iso.count == 0 ? "isovalues" : "");
            ImGui::BeginDisabled(iso.count >= MD_COUNTOF(iso.values));
            if (ImGui::Button(ICON_FA_PLUS " add")) {
                size_t idx = iso.count++;
                iso.values[idx] = 0.1f;
                iso.colors[idx] = { 0.2f, 0.1f, 0.9f, 1.0f };
            }
            ImGui::EndDisabled();
            ImGui::SameLine();
            ImGui::BeginDisabled(iso.count == 0);
            if (ImGui::Button("clear")) {
                iso.count = 0;
            }
            ImGui::EndDisabled();
        }
        prop::section_end();
    }

    void draw_section_clipping() {
        if (!prop::section("Clipping", false)) return;
        // The part of the volume drawn, as fractions of its box along each axis
        const char* axes[3] = {"x", "y", "z"};
        for (int k = 0; k < 3; ++k) {
            ImGui::PushID(k);
            prop::row(axes[k]);
            ImGui::RangeSliderFloat("##range", &clip_volume.min.elem[k], &clip_volume.max.elem[k], 0.0f, 1.0f, "(%.2f, %.2f)");
            ImGui::PopID();
        }
        prop::row("");
        const bool clipped = clip_volume.min.x > 0 || clip_volume.min.y > 0 || clip_volume.min.z > 0 ||
                             clip_volume.max.x < 1 || clip_volume.max.y < 1 || clip_volume.max.z < 1;
        ImGui::BeginDisabled(!clipped);
        if (ImGui::Button("reset")) {
            clip_volume.min = {0, 0, 0};
            clip_volume.max = {1, 1, 1};
        }
        ImGui::EndDisabled();
        prop::section_end();
    }

    // A representation of the reference structures: its row (the arrow, its name, its buttons), and below it when it
    // is open its properties, as in the Representations window
    void draw_rep(ApplicationState* state, size_t idx, size_t* remove, size_t* clone) {
        DensityVolumeRep& r = reps[idx];
        Representation& rep = r.rep;
        ImGui::PushID((int)rep.node.id);

        const float btn = ImGui::GetFrameHeight();
        const float gap = ImGui::GetStyle().ItemInnerSpacing.x;
        const float right_x = ImGui::GetCursorPosX() + ImGui::GetContentRegionAvail().x;

        const bool open = ImGui::TreeNodeEx("##node", ImGuiTreeNodeFlags_FramePadding | ImGuiTreeNodeFlags_DefaultOpen | ImGuiTreeNodeFlags_AllowOverlap);
        ImGui::SameLine();
        const float buttons = 3.0f * btn + 3.0f * gap;
        ImGui::SetNextItemWidth(MD_MAX(right_x - ImGui::GetCursorPosX() - buttons, 1.0f));
        const bool invalid = !rep.filter.result.success && !r.dirty && rep.filter.text[0] != '\0';
        if (invalid) ImGui::PushInvalid();
        ImGui::InputText("##name", rep.name, sizeof(rep.name));
        if (invalid) {
            ImGui::PopInvalid();
            ImGui::SetItemTooltip("%s", rep.filter.result.error);
        }
        ImGui::SameLine(right_x - buttons + gap, 0.0f);
        if (ImGui::Button(rep.enabled ? ICON_FA_EYE : ICON_FA_EYE_SLASH, ImVec2(btn, btn))) {
            rep.enabled = !rep.enabled;
        }
        ImGui::SetItemTooltip("Show/Hide");
        ImGui::SameLine(0.0f, gap);
        if (ImGui::Button(ICON_FA_COPY, ImVec2(btn, btn))) {
            *clone = idx;
        }
        ImGui::SetItemTooltip("Duplicate");
        ImGui::SameLine(0.0f, gap);
        if (ImGui::DeleteButton(ICON_FA_XMARK, ImVec2(btn, btn))) {
            *remove = idx;
        }
        ImGui::SetItemTooltip("Remove");

        if (open) {
            // Its type and geometry only say how what it picks is drawn: nothing is found again
            if (draw_representation_type(state, rep, true)) {
                rep.type_is_valid = representation_particle_type_valid(*state, rep.type);
            }

            // Completed within the first structure, as each is evaluated within its own
            script::FilterCtx ctx = filter_context(state);
            if (md_array_size(structures) > 0) ctx.atoms = &structures[0];
            prop::row("filter", "Evaluated within each reference structure: all is the structure, residue(1) its first residue.\n"
                                "'out' reaches outside of it, as in a script: within(5, out resname(\"LIG\")).");
            if (filter_input("##filter", &rep.filter, state->script.language, ctx, 0, nullptr, "all: the whole structure")) {
                r.dirty = true;
            }

            const bool one_row = representation_geometry_is_one_row(rep);
            if (one_row) draw_representation_geometry(state, rep);
            if (prop::section("Color")) {
                if (draw_representation_coloring(state, rep)) {
                    r.colors_dirty = true;
                }
                prop::section_end();
            }
            if (!one_row && prop::section("Geometry", false)) {
                draw_representation_geometry(state, rep);
                prop::section_end();
            }
            ImGui::Spacing();
            ImGui::TreePop();
        }
        ImGui::PopID();
    }

    void draw_section_structures(ApplicationState* state) {
        if (!prop::section_toggle("Reference structures", &show_reference_structures, nullptr, true,
                                  "The structures the volume is accumulated around, aligned with it")) {
            return;
        }
        const size_t shown = shown_structures();
        prop::row("superimposed", "Every structure the volume was accumulated over, each where it aligns with the reference, rather than the first only");
        ImGui::Checkbox("##ensemble", &show_reference_ensemble);
        if (structure_count > 0) {
            ImGui::SameLine();
            if (show_reference_ensemble && structure_count > shown) {
                ImGui::TextDisabled("%zu of %zu shown", shown, structure_count);
            } else {
                ImGui::TextDisabled("%zu structure%s", structure_count, structure_count == 1 ? "" : "s");
            }
        }
        if (show_reference_ensemble && structure_count > 1) {
            prop::row("fade others", "How far the structures after the first go towards the background, which sets the first apart");
            ImGui::SliderFloat("##fade", &ensemble_fade, 0.0f, 1.0f, "%.2f", ImGuiSliderFlags_AlwaysClamp);
        }

        size_t remove = SIZE_MAX;
        size_t clone = SIZE_MAX;
        for (size_t i = 0; i < md_array_size(reps); ++i) {
            draw_rep(state, i, &remove, &clone);
        }
        if (remove != SIZE_MAX) {
            remove_rep(remove);
        } else if (clone != SIZE_MAX) {
            clone_rep(clone);
        }
        if (ImGui::Button(ICON_FA_PLUS " representation")) {
            add_rep();
        }
        ImGui::SetItemTooltip("Another representation of the reference structures, a part of them picked by its filter");
        prop::section_end();
    }

    // The edges of a box of the volume's texture space, in the colour, over the view, where its base puts it
    void box_edges(md_array(OverlayItem)* out, md_float3_t lo, md_float3_t hi, md_float4_t color, float half_px, md_allocator_i* alloc) const {
        md_float3_t c[8];
        for (int k = 0; k < 8; ++k) {
            const md_float3_t t = {(k & 1) ? hi.x : lo.x, (k & 2) ? hi.y : lo.y, (k & 4) ? hi.z : lo.z};
            c[k] = md_float4x4_mul_float3(world_model(), t, 1.0f);
        }
        // the corners differing in one axis
        for (int k = 0; k < 8; ++k) {
            for (int a = 1; a < 8; a <<= 1) {
                if (k & a) continue;
                OverlayItem it = {};
                it.shape  = OverlayShape::Segment;
                it.p[0]   = c[k];
                it.p[1]   = c[k | a];
                it.size   = half_px;
                it.color  = convert_color(color);
                it.pixels = true;
                it.depth  = true;
                md_array_push(*out, it, alloc);
            }
        }
    }

};

struct DensityVolume : viamd::EventHandler {
    bool show_window = false;
    bool enabled = false;

    ApplicationState* app = nullptr;
    md_allocator_i* arena = nullptr;

    // The datasets, in the order they are listed, at most DENSITY_VOLUME_MAX_DATASETS; the one whose settings are shown
    md_array(DensityDataset) datasets = nullptr;
    uint32_t selected = 0;
    uint32_t next_dataset_id = 1;

    struct {
        bool enabled = true;
        bool checkerboard = true;
        int  colormap_mode = LegendColorMapMode_Split;
    } legend;

    float resolution_scale = 2.0f;
    md_float4_t bounding_box_color = {0,0,0,1};

    bool show_bounding_box = true;
    bool show_coordinate_system_widget = true;

    // The settings beside the view, and how wide they are
    bool  show_panel = true;
    float panel_width = 320.0f;

    bool frame_moved = false;   // The frame shown changed since the last update (EventType_ViamdAnimationFrameChanged)
    bool program_moved = true;  // And what is evaluated: another evaluation, or none (EventType_ViamdScriptEvalInit, Free)
    bool view_pending = true;   // The view goes to the datasets once their extent is known

    // Reading a workspace: the dataset its representation sections are of
    int reading = -1;

    MdRenderPanels* view = nullptr;     // The view: one panel (md_render_bridge.h)
    Camera camera = {};
    ViewTransform target = {};
    ViewTransform default_view = {};

    DensityVolume() {
        viamd::event_system_register_handler(*this);
    }

    // ## Datasets

    DensityDataset* add_dataset(bool with_rep = true) {
        if (md_array_size(datasets) >= DENSITY_VOLUME_MAX_DATASETS) return nullptr;
        DensityDataset d = {};
        d.id = next_dataset_id++;
        d.app = app;
        md_array_push(datasets, d, md_get_heap_allocator());
        DensityDataset* p = md_array_last(datasets);
        if (with_rep) p->add_rep();
        return p;
    }

    void remove_dataset(size_t idx) {
        MD_ASSERT(idx < md_array_size(datasets));
        datasets[idx].free_all();
        for (size_t i = idx; i + 1 < md_array_size(datasets); ++i) datasets[i] = datasets[i + 1];
        md_array_pop(datasets);
        if (selected >= md_array_size(datasets)) selected = md_array_size(datasets) ? (uint32_t)md_array_size(datasets) - 1 : 0;
        view_pending = true;
    }

    void remove_all_datasets() {
        while (md_array_size(datasets) > 0) remove_dataset(md_array_size(datasets) - 1);
        selected = 0;
    }

    // The dataset whose settings are shown; NULL when there is none
    DensityDataset* current() {
        return selected < md_array_size(datasets) ? &datasets[selected] : nullptr;
    }

    bool any_selected() const {
        for (size_t i = 0; i < md_array_size(datasets); ++i) if (datasets[i].selected()) return true;
        return false;
    }

    // A volume dragged into the window: shown by the dataset shown when it shows nothing, else by a new one where there
    // is room, else in place of the one shown
    void drop_volume(const SeriesKey& key) {
        DensityDataset* d = current();
        if (d && d->selected()) {
            DensityDataset* n = add_dataset();
            if (n) {
                selected = (uint32_t)md_array_size(datasets) - 1;
                d = n;
            }
        }
        if (!d) d = add_dataset();
        if (!d) return;
        d->volume_key = key;
        d->volume_member = 0;
    }

    // ## Workspace: which datasets, and how the window shows them

    static constexpr const char* const legend_mode_names[]  = { "Opaque", "Transparent", "Split" };

    void reset_workspace_settings() {
        remove_all_datasets();
        legend.enabled = true;
        legend.checkerboard = true;
        legend.colormap_mode = LegendColorMapMode_Split;
        resolution_scale = 2.0f;
        bounding_box_color = {0,0,0,1};
        show_bounding_box = true;
        show_coordinate_system_widget = true;
        show_panel = true;
        panel_width = 320.0f;
        reading = -1;
        view_pending = true;
    }

    // The window's settings of [DensityVolume], by path (serialization_utils.h)
    void write_settings(viamd::serialization_state_t& s) {
        viamd::PathPrefix p;
        viamd::PathPrefix l = p.sub("Legend");
        viamd::write_bool(s, l("Enabled"), legend.enabled);
        viamd::write_bool(s, l("Checkerboard"), legend.checkerboard);
        viamd::write_enum(s, l("ColormapMode"), legend.colormap_mode, viamd::enum_names(legend_mode_names));
        viamd::write_flt(s, p("ResolutionScale"), resolution_scale);
        viamd::write_vec4(s, p("BoundingBoxColor"), bounding_box_color);
        viamd::write_bool(s, p("ShowBoundingBox"), show_bounding_box);
        viamd::write_bool(s, p("ShowCoordinateSystem"), show_coordinate_system_widget);
        viamd::write_bool(s, p("ShowPanel"), show_panel);
        viamd::write_flt(s, p("PanelWidth"), panel_width);
        // The [DensityVolumeDataset] sections after this one
        viamd::write_int(s, p("DatasetCount"), (int)md_array_size(datasets));
        viamd::write_int(s, p("Selected"), (int)selected);
    }

    void read_settings(viamd::Entries& e) {
        viamd::PathPrefix p;
        viamd::PathPrefix l = p.sub("Legend");
        viamd::get(e, l("Enabled"), legend.enabled);
        viamd::get(e, l("Checkerboard"), legend.checkerboard);
        viamd::get_enum(e, l("ColormapMode"), legend.colormap_mode, viamd::enum_names(legend_mode_names));
        viamd::get(e, p("ResolutionScale"), resolution_scale);
        viamd::get(e, p("BoundingBoxColor"), bounding_box_color);
        viamd::get(e, p("ShowBoundingBox"), show_bounding_box);
        viamd::get(e, p("ShowCoordinateSystem"), show_coordinate_system_widget);
        viamd::get(e, p("ShowPanel"), show_panel);
        viamd::get(e, p("PanelWidth"), panel_width);
        int sel = 0;
        if (viamd::get(e, p("Selected"), sel)) selected = (uint32_t)MD_MAX(sel, 0);
        int count = 0;
        viamd::get(e, p("DatasetCount"), count);
        panel_width = MD_MAX(panel_width, 100.0f);
    }

    void serialize(viamd::serialization_state_t& state) {
        viamd::write_section_header(state, MD_STR_LIT("DensityVolume"));
        write_settings(state);
        // Each dataset in a section of its own after this one, its representations after it
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            datasets[i].serialize(state);
        }
    }

    void deserialize(viamd::deserialization_state_t& state) {
        // Where the keys of workspaces from before the paths are now, of those that only moved
        static const viamd::PathAlias aliases[] = {
            { "PropertySource",     "Property.Source" },
            { "PropertyPath",       "Property.Path" },
            { "PropertyPeriod",     "Property.Period" },
            { "PropertyMember",     "Property.Member" },
            { "DvrEnabled",         "Dvr.Enabled" },
            { "DvrColormap",        "Dvr.Colormap" },
            { "DvrAlphaScale",      "Dvr.AlphaScale" },
            { "DvrRange",           "Dvr.Range" },
            { "IsoEnabled",         "Iso.Enabled" },
            { "IsoCount",           "Iso.Level" },
            { "IsoValue#",          "Iso.Level.#.Value" },
            { "IsoColor#",          "Iso.Level.#.Color" },
            { "ClipMin",            "Clip.Min" },
            { "ClipMax",            "Clip.Max" },
            { "ClipVolumeColor",    "Clip.Color" },
            { "LegendEnabled",      "Legend.Enabled" },
            { "LegendCheckerboard", "Legend.Checkerboard" },
            { "LegendColormapMode", "Legend.ColormapMode" },
            { "CompareFile",        "Compare.File" },
            { "CompareShow",        "Compare.Show" },
        };

        md_temp_scope_t temp = md_temp_begin();
        MD_DEFER { md_temp_end(temp); };
        viamd::Entries e = viamd::read_entries(state, aliases, md_temp_allocator(temp));
        read_settings(e);
        // A workspace from before there were datasets: the one volume, and its settings, in this section
        if (!viamd::get_value(e, MD_STR_LIT("DatasetCount"))) {
            if (DensityDataset* d = add_dataset(false)) {
                d->read_settings(e);
                d->read_legacy(e);
                reading = (int)md_array_size(datasets) - 1;
            }
        }
        viamd::entries_unread(e, MD_STR_LIT("DensityVolume"));
    }

    void deserialize_dataset(viamd::deserialization_state_t& state) {
        md_temp_scope_t temp = md_temp_begin();
        MD_DEFER { md_temp_end(temp); };
        viamd::Entries e = viamd::read_entries(state, md_temp_allocator(temp));
        DensityDataset* d = add_dataset(false);
        if (d) {
            d->read_settings(e);
            reading = (int)md_array_size(datasets) - 1;
        } else {
            reading = -1;
        }
        viamd::entries_unread(e, MD_STR_LIT("DensityVolumeDataset"));
    }

    void deserialize_rep(viamd::deserialization_state_t& state) {
        if (reading < 0 || (size_t)reading >= md_array_size(datasets)) return;
        datasets[reading].deserialize_rep(state);
    }

    void deserialize_end() {
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            DensityDataset& d = datasets[i];
            // Over the timeline filter, from before there were periods: over the period it followed
            if (app) d.volume_key.period = series_legacy_period(app, d.volume_key.period);
            d.deserialize_end();
        }
        if (md_array_size(datasets) == 0) add_dataset();
        if (selected >= md_array_size(datasets)) selected = 0;
        reading = -1;
        view_pending = true;
    }

    // ## Updating: each dataset, then the view, once they say where they are

    void update(ApplicationState* state) {
        const bool frame_changed = frame_moved;
        const bool program_changed = program_moved;
        frame_moved = false;
        program_moved = false;
        bool wants_view = view_pending;
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            DensityDataset& d = datasets[i];
            d.app = state;
            d.update(state, frame_changed, program_changed);
            wants_view |= d.wants_view;
        }
        // Where the datasets shown are, all of them: the view looks at that, and goes there when it is asked to
        md_float3_t lo = {}, hi = {};
        bool any = false;
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            const DensityDataset& d = datasets[i];
            md_float3_t a, b;
            if (!d.visible || !d.world_bounds(&a, &b)) continue;
            lo = any ? md_float3_min(lo, a) : a;
            hi = any ? md_float3_max(hi, b) : b;
            any = true;
        }
        if (any) {
            default_view = compute_optimal_view((lo + hi) * 0.5f, (hi - lo) * 0.5f);
            if (wants_view) {
                target = default_view;
                camera = default_view;
                view_pending = false;
                for (size_t i = 0; i < md_array_size(datasets); ++i) datasets[i].wants_view = false;
            }
        }
    }

    void draw_section_overlays() {
        if (!prop::section("Overlays", false)) return;
        const float gap = ImGui::GetStyle().ItemInnerSpacing.x;
        prop::row("bounding box", "The box of the volume, and of the part of it drawn (Clipping)");
        ImGui::Checkbox("##bounding_box", &show_bounding_box);
        if (show_bounding_box) {
            ImGui::SameLine(0.0f, gap);
            ImGui::ColorEdit4("##bounding_box_color", bounding_box_color.elem, ImGuiColorEditFlags_NoInputs | ImGuiColorEditFlags_NoLabel);
        }
        prop::row("legend", "The colormap of the direct volume rendering, in the corner of the view");
        ImGui::Checkbox("##legend", &legend.enabled);
        if (legend.enabled) {
            const char* colormap_modes[] = {"Opaque", "Transparent", "Split"};
            prop::row("legend colors", "The colormap as it is, as it is with the opacity of the transfer function, or both");
            ImGui::Combo("##legend_mode", &legend.colormap_mode, colormap_modes, IM_ARRAYSIZE(colormap_modes));
            prop::row("checkerboard", "A checkerboard behind the transparent part of the legend");
            ImGui::Checkbox("##checkerboard", &legend.checkerboard);
        }
        prop::row("axes", "The axes of the view, in the corner; a click on one looks along it");
        ImGui::Checkbox("##axes", &show_coordinate_system_widget);
        prop::section_end();
    }

    // The datasets: one row each, its eye, its name (a click shows its settings below), and a button that removes it
    void draw_section_datasets(ApplicationState* state) {
        if (!prop::section("Datasets")) return;
        const float btn = ImGui::GetFrameHeight();
        const float gap = ImGui::GetStyle().ItemInnerSpacing.x;
        size_t remove = SIZE_MAX;
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            DensityDataset& d = datasets[i];
            ImGui::PushID((int)d.id);
            if (ImGui::Button(d.visible ? ICON_FA_EYE : ICON_FA_EYE_SLASH, ImVec2(btn, btn))) {
                d.visible = !d.visible;
            }
            ImGui::SetItemTooltip(d.visible ? "Hide" : "Show");
            ImGui::SameLine(0.0f, gap);
            char label[96];
            if (d.selected()) series_label(label, sizeof(label), state, d.volume_key);
            else snprintf(label, sizeof(label), "(no volume)");
            const float right_x = ImGui::GetCursorPosX() + ImGui::GetContentRegionAvail().x;
            if (ImGui::Selectable(label, selected == i, ImGuiSelectableFlags_AllowOverlap, ImVec2(MD_MAX(right_x - ImGui::GetCursorPosX() - btn - gap, 1.0f), btn))) {
                selected = (uint32_t)i;
            }
            ImGui::SameLine(right_x - btn, 0.0f);
            if (ImGui::DeleteButton(ICON_FA_XMARK, ImVec2(btn, btn))) remove = i;
            ImGui::SetItemTooltip("Remove the dataset");
            ImGui::PopID();
        }
        if (remove != SIZE_MAX) remove_dataset(remove);
        ImGui::BeginDisabled(md_array_size(datasets) >= DENSITY_VOLUME_MAX_DATASETS);
        if (ImGui::Button(ICON_FA_PLUS " dataset")) {
            if (add_dataset()) selected = (uint32_t)md_array_size(datasets) - 1;
        }
        ImGui::EndDisabled();
        ImGui::SetItemTooltip("Another volume shown with the others, with its own reference structures (at most %d)", (int)DENSITY_VOLUME_MAX_DATASETS);
        prop::section_end();
    }

    void draw_panel(ApplicationState* state) {
        prop::begin("density_volume");
        draw_section_datasets(state);
        if (DensityDataset* d = current()) {
            ImGui::PushID((int)d->id);
            d->draw_section_volume(state);
            d->draw_section_compare(state);
            d->draw_section_rendering();
            d->draw_section_structures(state);
            d->draw_section_clipping();
            ImGui::PopID();
        }
        draw_section_overlays();
        prop::end();
    }

    // The view (md_render_bridge.h's panels, one): of each dataset shown, each representation once per structure shown,
    // what its filter picks within that structure where the structure aligns with the reference (a rigid transform)
    // under the dataset's base transform; its volume within its clip box, through its transfer function or as its
    // isosurfaces; and the edges of its boxes over them
    void draw_view(ApplicationState* state, const md_float4x4_t& world_to_view, const md_float4x4_t& view_to_clip, uint32_t width, uint32_t height) {
        md_allocator_i* temp = state->allocator.frame;
        const size_t num_atoms = md_system_atom_count(&state->mold.sys);

        md_array(const uint32_t*) colors = nullptr;
        md_array(PanelRep) panel_reps = nullptr;
        PanelVolume vols[DENSITY_VOLUME_MAX_DATASETS] = {};
        uint32_t vol_count = 0;
        md_array(OverlayItem) overlay = nullptr;
        const float half_px = 0.5f * ImGui::GetIO().DisplayFramebufferScale.x;

        for (size_t k = 0; k < md_array_size(datasets); ++k) {
            const DensityDataset& ds = datasets[k];
            if (!ds.visible || !ds.selected()) continue;
            if (ds.show_reference_structures) {
                // Each structure where it aligns with the reference, then where the dataset's base puts it
                const size_t ns = md_array_size(ds.structure_mats);
                md_float4x4_t* mats = ns ? (md_float4x4_t*)md_alloc(temp, ns * sizeof(md_float4x4_t)) : nullptr;
                for (size_t j = 0; j < ns; ++j) mats[j] = ds.base * ds.structure_mats[j];
                for (size_t i = 0; i < md_array_size(ds.reps); ++i) {
                    const DensityVolumeRep& r = ds.reps[i];
                    if (!r.rep.enabled || !r.rep.type_is_valid || r.dirty || md_array_size(r.colors) != num_atoms) continue;
                    const uint32_t first = (uint32_t)md_array_size(colors);
                    md_array_push(colors, r.colors, temp);
                    const bool faded = md_array_size(r.faded) == num_atoms;
                    if (faded) md_array_push(colors, r.faded, temp);
                    const size_t n = MD_MIN(md_array_size(r.picked), ns);
                    for (size_t j = 0; j < n; ++j) {
                        const PanelRep pr = {&r.rep, (j > 0 && faded) ? first + 1 : first, &r.picked[j], &mats[j]};
                        md_array_push(panel_reps, pr, temp);
                    }
                }
            }
            if (ds.volume_gpu && (ds.dvr.enabled || ds.iso.enabled) && vol_count < DENSITY_VOLUME_MAX_DATASETS) {
                PanelVolume& vol = vols[vol_count++];
                vol.volume = ds.volume_gpu;
                vol.clip_min = ds.clip_volume.min;
                vol.clip_max = ds.clip_volume.max;
                if (ds.dvr.enabled) {
                    vol.transfer = ds.dvr.tf.lut;
                    vol.transfer_range[0] = ds.dvr.tf.min_val;
                    vol.transfer_range[1] = ds.dvr.tf.max_val;
                } else {
                    vol.iso_count = (uint32_t)ds.iso.count;
                    vol.iso_values = ds.iso.values;
                    vol.iso_colors = ds.iso.colors;
                }
            }
            if (show_bounding_box) {
                ds.box_edges(&overlay, {0, 0, 0}, {1, 1, 1}, bounding_box_color, half_px, temp);
                ds.box_edges(&overlay, ds.clip_volume.min, ds.clip_volume.max, ds.clip_volume_color, half_px, temp);
            }
        }

        PanelSurfaces surfaces = {};
        surfaces.volumes = vols;
        surfaces.volume_count = vol_count;

        postprocess_pipeline::Settings settings;
        panel_view_settings(&settings, *state, state->visuals.background.color);
        PanelsDesc d = {};
        d.view = world_to_view;
        d.proj = view_to_clip;
        d.width = width;
        d.height = height;
        d.count = 1;
        d.columns = 1;
        d.panels = &surfaces;
        d.colors = colors;
        d.color_count = (uint32_t)md_array_size(colors);
        d.reps = panel_reps;
        d.rep_count = (uint32_t)md_array_size(panel_reps);
        d.overlay = overlay;
        d.overlay_count = (uint32_t)md_array_size(overlay);
        d.settings = &settings;
        md_render_bridge_panels_draw(state, &view, d);
    }

    void draw(ApplicationState* state) {
        if (!show_window) return;

        md_allocator_i* temp_arena = state->allocator.frame;
        md_temp_scope_t temp_scope = md_temp_begin_in(temp_arena);
        MD_DEFER { md_temp_end(temp_scope); };

        ImGui::SetNextWindowSize(ImVec2(800, 500), ImGuiCond_FirstUseEver);
        if (ImGui::Begin("Density Volume", &show_window, ImGuiWindowFlags_MenuBar | ImGuiWindowFlags_NoFocusOnAppearing)) {
            // (Space plays and pauses from here as from anywhere: main())

            if (ImGui::BeginMenuBar()) {
                if (ImGui::BeginMenu("Property")) {
                    // Of the dataset shown in the settings
                    if (DensityDataset* d = current()) {
                        d->draw_volume_choices(state);
                        if (d->volume_count > 1) {
                            ImGui::SeparatorText("Volume of the array");
                            d->draw_member_slider(state, 160.0f);
                        }
                    }
                    ImGui::EndMenu();
                }
                // The settings beside the view, at the right end of the bar
                const char* label = ICON_FA_SLIDERS;
                const float w = ImGui::CalcTextSize(label).x + 2.0f * ImGui::GetStyle().ItemSpacing.x;
                ImGui::SetCursorPosX(ImGui::GetCursorPosX() + MD_MAX(ImGui::GetContentRegionAvail().x - w, 0.0f));
                if (ImGui::MenuItem(label, nullptr, show_panel)) {
                    show_panel = !show_panel;
                }
                ImGui::SetItemTooltip(show_panel ? "Hide the settings" : "Show the settings");
                ImGui::EndMenuBar();
            }

            update(state);

            // The view on the left, the settings on the right, a splitter between them which sets their width
            const ImVec2 origin = ImGui::GetCursorScreenPos();
            const ImVec2 avail = ImGui::GetContentRegionAvail();
            const float splitter_w = 6.0f;
            float panel_w = 0.0f;
            if (show_panel) {
                panel_w = MD_CLAMP(panel_width, 200.0f, MD_MAX(avail.x - 150.0f, 200.0f));
                const float canvas_w = MD_MAX(avail.x - panel_w - splitter_w, 50.0f);

                ImGui::SetCursorScreenPos(ImVec2(origin.x + canvas_w, origin.y));
                ImGui::InvisibleButton("##splitter", ImVec2(splitter_w, MD_MAX(avail.y, 1.0f)));
                if (ImGui::IsItemActive()) {
                    panel_width = MD_CLAMP(panel_w - ImGui::GetIO().MouseDelta.x, 200.0f, MD_MAX(avail.x - 150.0f, 200.0f));
                }
                if (ImGui::IsItemHovered() || ImGui::IsItemActive()) {
                    ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeEW);
                }
                const float x = origin.x + canvas_w + 0.5f * splitter_w;
                ImGui::GetWindowDrawList()->AddLine(ImVec2(x, origin.y), ImVec2(x, origin.y + avail.y),
                                                    ImGui::GetColorU32(ImGui::IsItemHovered() || ImGui::IsItemActive() ? ImGuiCol_SeparatorHovered : ImGuiCol_Separator));

                ImGui::SetCursorScreenPos(ImVec2(origin.x + canvas_w + splitter_w, origin.y));
                if (ImGui::BeginChild("##panel", ImVec2(panel_w, MD_MAX(avail.y, 1.0f)), ImGuiChildFlags_None)) {
                    draw_panel(state);
                }
                ImGui::EndChild();
                ImGui::SetCursorScreenPos(origin);
                panel_w += splitter_w;
            }

            // Animate camera towards targets
            camera_animate(&camera, target, state->app.timing.delta_s);

            const ImVec2 canvas_sz = ImMax(ImVec2(avail.x - panel_w, avail.y), ImVec2(50.0f, 50.0f));

            const int width  = MD_MAX((int)(canvas_sz.x * ImGui::GetIO().DisplayFramebufferScale.x), 1);
            const int height = MD_MAX((int)(canvas_sz.y * ImGui::GetIO().DisplayFramebufferScale.y), 1);

            const float aspect_ratio = canvas_sz.x / canvas_sz.y;
            const md_float4x4_t world_to_view = camera_world_to_view_matrix(camera);
            const md_float4x4_t view_to_world = camera_view_to_world_matrix(camera);

            const md_float4x4_t view_to_clip  = camera_view_to_clip_matrix_persp(camera, aspect_ratio);
            const md_float4x4_t clip_to_view  = camera_clip_to_view_matrix_persp(camera, aspect_ratio);

            const md_float4x4_t world_to_clip = view_to_clip * world_to_view;
            const md_float4x4_t clip_to_world = view_to_world * clip_to_view;

            const TrackballControllerParam trackball_param = {
                .min_distance = 1.0,
                .max_distance = 1000.0,
            };

            const InteractionSurfaceFlags surface_flags = InteractionSurfaceFlags_NoRegionSelect;
            InteractionSurfaceState surface_state = interaction_surface(interaction_surface_density_vol, vec_cast(canvas_sz), surface_flags);
            const ImVec2 canvas_p0 = ImGui::GetItemRectMin();
            const ImVec2 canvas_p1 = ImGui::GetItemRectMax();
            const ImRect canvas_rect = ImRect(canvas_p0, canvas_p1);
            PickingHit hit = {};

            // A volume dragged here (from its mark in the script editor) is shown, by a dataset of its own where there is room
            if (ImGui::BeginDragDropTarget()) {
                if (const ImGuiPayload* payload = ImGui::AcceptDragDropPayload(VOLUME_SERIES_DND)) {
                    drop_volume(((const SeriesDragPayload*)payload->Data)->key);
                }
                ImGui::EndDragDropTarget();
            }

            // The view, drawn before it goes into the draw list: it records the image's texture, which a size changed
            // later in the frame would replace
            draw_view(state, world_to_view, view_to_clip, (uint32_t)width, (uint32_t)height);

            if (surface_state.hovered) {
                md_render_bridge_panels_surface_hit(&hit, state, view, 0, surface_state, interaction_surface_density_vol, clip_to_world, width, height);

                InteractionSurfaceEvent event = {};
                interaction_surface_event_extract(&event, surface_state, hit);

                event.clip_to_world = clip_to_world;
                event.world_to_clip = world_to_clip;

                if (event.kind != InteractionSurfaceEventKind::RegionSelect) {
                    viamd::event_system_broadcast_event(viamd::EventType_ViamdInteractionSurface, viamd::EventPayloadType_InteractionSurfaceEvent, &event);
                }
            }

            InteractionSurfaceViewTransformArgs view_args = {
                .camera = camera,
                .trackball_param = trackball_param,
            };

            InteractionSurfaceViewTransformResult view_result = interaction_surface_view_transform_apply(&target, surface_state, view_args);
            if (view_result.reset_requested) {
                ViewTransform reset_transform = default_view;
                if (hit.depth < 1.0f) {
                    reset_transform.distance = target.distance;
                    reset_transform.orientation = camera.orientation;
                    reset_transform.position = hit.world_pos + camera.orientation * md_float3_set(0, 0, target.distance);
                }
                target = reset_transform;
            }

            // The view, or its background while there is none, and a border
            ImDrawList* draw_list = ImGui::GetWindowDrawList();
            {
                md_gpu_texture_t tex = nullptr;
                md_float2_t uv0, uv1;
                if (md_render_bridge_panels_image(view, 0, &tex, &uv0, &uv1)) {
                    draw_list->AddImage(ImGui_ImplMdGpu_TextureID(tex), canvas_p0, canvas_p1, vec_cast(uv0), vec_cast(uv1));
                } else {
                    const md_float3_t bg = state->visuals.background.color;
                    draw_list->AddRectFilled(canvas_p0, canvas_p1, ImGui::ColorConvertFloat4ToU32(ImVec4(bg.x, bg.y, bg.z, 1.0f)));
                }
            }
            draw_list->AddRect(canvas_p0, canvas_p1, IM_COL32(50, 50, 50, 255));

            if (!any_selected()) {
                // Nothing shown: where to get something to show
                const char* text = "Pick a volume property of the script (Property),\nor drag one here from the script editor";
                const ImVec2 sz = ImGui::CalcTextSize(text);
                draw_list->AddText(canvas_rect.GetCenter() - sz * 0.5f, ImGui::GetColorU32(ImGuiCol_TextDisabled), text);
            }

            // What is shown is not all of what the script says: how each dataset stands, a line each in the corner. Of an
            // array of volumes, which one it is ("v[2]") as well.
            {
                const ImVec2 pad = ImGui::GetStyle().FramePadding;
                float y = canvas_p0.y + pad.y;
                for (size_t k = 0; k < md_array_size(datasets); ++k) {
                    const DensityDataset& ds = datasets[k];
                    if (!ds.selected() || (ds.volume_state.status == SeriesStatus_Current && ds.volume_count <= 1)) continue;
                    char suffix[32], text[128], tip[256];
                    series_state_suffix(suffix, sizeof(suffix), ds.volume_state);
                    snprintf(text, sizeof(text), "%s%s", ds.volume_label, suffix);
                    const ImVec2 p0 = ImVec2(canvas_p0.x + pad.x, y);
                    const ImVec2 p1 = p0 + ImGui::CalcTextSize(text) + pad * 2.0f;
                    const bool outdated = ds.volume_state.status >= SeriesStatus_Outdated;
                    draw_list->AddRectFilled(p0, p1, outdated ? IM_COL32(120, 80, 20, 220) : IM_COL32(40, 40, 40, 200), ImGui::GetStyle().FrameRounding);
                    draw_list->AddText(p0 + pad, IM_COL32(255, 255, 255, 255), text);
                    if (ImGui::IsMouseHoveringRect(p0, p1)) {
                        series_state_describe(tip, sizeof(tip), ds.volume_state);
                        if (ds.volume_count > 1) {
                            const size_t len = strnlen(tip, sizeof(tip));
                            snprintf(tip + len, sizeof(tip) - len, "%sVolume %u of the %u in the array: another is picked under Volume",
                                     len ? "\n" : "", ds.volume_member + 1, ds.volume_count);
                        }
                        ImGui::SetTooltip("%s", tip);
                    }
                    y = p1.y + pad.y;
                }
            }

            int legend_row = 0;
            for (size_t k = 0; legend.enabled && k < md_array_size(datasets); ++k) {
                const DensityDataset& ds = datasets[k];
                if (!ds.visible || !ds.selected() || !ds.dvr.enabled) continue;
                ImVec2 canvas_ext = canvas_p1 - canvas_p0;
                ImVec2 cmap_ext = {MD_MIN(canvas_ext.x * 0.5f, 250.0f), MD_MIN(canvas_ext.y * 0.25f, 30.0f)};
                ImVec2 cmap_pad = {10, 10};
                ImVec2 cmap_pos = canvas_p1 - ImVec2(cmap_ext.x, cmap_ext.y) - cmap_pad - ImVec2(0.0f, (float)legend_row * (cmap_ext.y + cmap_pad.y));
                legend_row += 1;
                ImPlotColormap cmap = ds.dvr.tf.colormap;
                ImPlotContext& gp = *ImPlot::GetCurrentContext();
                ImU32 checker_bg = IM_COL32(255, 255, 255, 255);
                ImU32 checker_fg = IM_COL32(128, 128, 128, 255);
                float checker_size = 8.0f;
                ImVec2 checker_offset = ImVec2(0,0);

                int mode = legend.colormap_mode;

                ImVec2 opaque_scl = ImVec2(1,1);
                ImVec2 transp_scl = ImVec2(0,0);

                if (mode == LegendColorMapMode_Split) {
                    opaque_scl = ImVec2(1.0f, 0.5f);
                    transp_scl = ImVec2(0.0f, 0.5f);
                }

                ImRect opaque_rect = ImRect(cmap_pos, cmap_pos + cmap_ext * opaque_scl);
                ImRect transp_rect = ImRect(cmap_pos + cmap_ext * transp_scl, cmap_pos + cmap_ext);

                // Opaque
                if (mode == LegendColorMapMode_Opaque || mode == LegendColorMapMode_Split) {
                    ImPlot::RenderColorBar(gp.ColormapData.GetKeys(cmap),gp.ColormapData.GetKeyCount(cmap),*draw_list,opaque_rect,false,false,!gp.ColormapData.IsQual(cmap));
                }

                if (mode == LegendColorMapMode_Transparent || mode == LegendColorMapMode_Split) {
                    if (legend.checkerboard) {
                        // Checkerboard
                        ImGui::DrawCheckerboard(draw_list, transp_rect.Min, transp_rect.Max, checker_bg, checker_fg, checker_size, checker_offset);
                    }
                    // Transparent: the transfer function's colours and opacities, each texel to the next
                    const float x0 = transp_rect.Min.x, dx = transp_rect.GetWidth() / (float)(PANEL_TRANSFER_RES - 1);
                    for (int i = 0; i + 1 < PANEL_TRANSFER_RES; ++i) {
                        const ImU32 a = ds.dvr.tf.lut[i], b = ds.dvr.tf.lut[i + 1];
                        draw_list->AddRectFilledMultiColor(ImVec2(x0 + dx * (float)i, transp_rect.Min.y), ImVec2(x0 + dx * (float)(i + 1), transp_rect.Max.y), a, b, b, a);
                    }
                }

                // Boarder
                draw_list->AddRect(cmap_pos, cmap_pos + cmap_ext, IM_COL32(0, 0, 0, 255), 0.0f, 0, 0.1f);
            }

            if (show_coordinate_system_widget) {
                float  ext = MD_MIN(canvas_rect.GetWidth(), canvas_rect.GetHeight()) * 0.2f;
                float  pad = 0.1f * ext;
			    ImVec2 size = { ext, ext };

			    ImGui::SetCursorScreenPos(ImVec2(canvas_p0.x + pad, canvas_p1.y - ext - pad));

                md_quat_t out_orientation = target.orientation;
                if (ImGui::CoordinateSystemWidget(&out_orientation, camera.orientation, size)) {
                    const md_float3_t look_at = camera_get_look_at(target);
                    target.orientation = md_quat_normalize(out_orientation);
                    target.position = camera_position_from_look_at(look_at, target.orientation, target.distance);
                }
            }

        }

        ImGui::End();
    }

    void process_events(const viamd::Event* events, size_t num_events) final {
        for (size_t i = 0; i < num_events; ++i) {
            const viamd::Event e = events[i];
            switch (e.type) {
            case viamd::EventType_ViamdInitialize: {
                // Initialize component
                MD_ASSERT(e.payload_type == viamd::EventPayloadType_ApplicationState);
                ApplicationState* state = (ApplicationState*)e.payload;
                app = state;
                arena = md_arena_allocator_create(state->allocator.persistent, MD_MEGABYTES(1));
                workspace_register_window("DensityVolume", &show_window);
                add_dataset();
                break;
            }
            case viamd::EventType_ViamdSerialize:
                serialize(*(viamd::serialization_state_t*)e.payload);
                break;
            case viamd::EventType_ViamdDeserializeBegin:
                reset_workspace_settings();
                break;
            case viamd::EventType_ViamdDeserialize: {
                viamd::deserialization_state_t& state = *(viamd::deserialization_state_t*)e.payload;
                const md_str_t section = viamd::section_header(state);
                if (md_str_eq(section, MD_STR_LIT("DensityVolume"))) {
                    deserialize(state);
                } else if (md_str_eq(section, MD_STR_LIT("DensityVolumeDataset"))) {
                    deserialize_dataset(state);
                } else if (md_str_eq(section, MD_STR_LIT("DensityVolumeRepresentation"))) {
                    deserialize_rep(state);
                }
                break;
            }
            case viamd::EventType_ViamdDeserializeEnd:
                deserialize_end();
                break;
            case viamd::EventType_ViamdShutdown: {
                // Cleanup component
                if (app) md_render_bridge_panels_destroy(app, &view);
                for (size_t k = 0; k < md_array_size(datasets); ++k) datasets[k].free_all();
                md_array_free(datasets, md_get_heap_allocator());
                md_arena_allocator_destroy(arena);
                break;
            }
            case viamd::EventType_ViamdSystemInit: {
                // Also when the system is refreshed after its structure was inferred (system_inferred_refresh), when
                // there is no ViamdSystemFree first: what the representations hold is of a molecule that is gone
                for (size_t k = 0; k < md_array_size(datasets); ++k) {
                    datasets[k].release_all_rep_resources();
                    datasets[k].dirty_rep = true;
                }
                break;
            }
            case viamd::EventType_ViamdSystemFree: {
                // What the representations hold is of the molecule that goes; their settings stay
                for (size_t k = 0; k < md_array_size(datasets); ++k) {
                    datasets[k].release_all_rep_resources();
                    datasets[k].clear_structures();
                    datasets[k].model_mat = {0};
                    datasets[k].has_extent = false;
                }
                break;
            }
            case viamd::EventType_ViamdFrameTick: {
                MD_ASSERT(e.payload_type == viamd::EventPayloadType_ApplicationState);
                ApplicationState* state = (ApplicationState*)e.payload;
                draw(state);
                break;
            }
            case viamd::EventType_ViamdAnimationFrameChanged:
                frame_moved = true;
                break;
            case viamd::EventType_ViamdScriptEvalInit:
            case viamd::EventType_ViamdScriptEvalFree:
                program_moved = true;
                break;
            case viamd::EventType_ViamdWindowMenuRequest:
                viamd::window_menu_add(e, "Analysis/Density Volume", &show_window, {.order = 40});
                break;
            default:
                break;
            }
        }
    }
};

static DensityVolume instance;
