#include <core/md_arena_allocator.h>
#include <core/md_bitset.h>
#include <core/md_hash.h>
#include <core/md_vec_math.h>

#include <viamd_event.h>
#include <window_menu.h>
#include <viamd.h>
#include <float.h>
#include <serialization_utils.h>
#include <representation.h>
#include <color_scale.h>
#include <property_grid.h>
#include <filter_input.h>

#include <color_utils.h>
#include <gpu_volume.h>
#include <md_render_bridge.h>
#include <plane_gizmo.h>
#if MD_ENABLE_GPU
#include <md_point_cloud_gpu.h>
#endif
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
// The most voxels of the field of the point clouds (DensityVolume::field): about 36 bytes each on the GPU (its RGBA16F
// texture, its channels in 32-bit floats and what a deposit works in), 600 MB
constexpr size_t DENSITY_FIELD_MAX_VOXELS = (size_t)1 << 24;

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

// A group of the representations of the reference structures, as in the Representations window: what is within it is
// shown only while it is, and its filter, when it has one, is the context of what is within it - evaluated within each
// structure, within the context the group is in itself
struct DensityVolumeGroup {
    RepresentationGroup group = {};
    md_array(md_bitset_t) picked = nullptr;       // [structures shown] What its filter picks within each (heap); empty without one
    bool dirty = true;
};

// A representation or a group of a dataset's tree, by what names it. Also what is dragged: within its dataset only.
struct DensityNodeRef {
    uint32_t dataset = 0;
    uint32_t id = 0;        // 0 for none, or the top level as a target
    bool     group = false;
};
#define DENSITY_NODE_DND "VIAMD_DENSITY_VOLUME_NODE"

// What the panel does to a dataset's tree, once it is drawn: while the rows are drawn the arrays are walked, and nothing
// may add to them, remove from them or reorder them
struct DensityTreeActions {
    struct {
        DensityNodeRef node;
        DensityNodeRef target;     // id 0: the top level
        RepresentationDrop drop = RepresentationDrop_IntoLast;
    } move;
    DensityNodeRef clone;
    DensityNodeRef remove;
    DensityNodeRef wrap;           // into a new group, in its place
    uint32_t ungroup = 0;
    bool add_rep = false;
    bool add_group = false;
    uint32_t add_into = 0;         // the group to add into, 0 for the top level
};

// An empty filter, or 'all' (v1's) or 'particles' (VIAL's), picks all of a structure: nothing to evaluate
static bool filter_is_all(const char* text) {
    md_str_t s = md_str_trim(md_str_from_cstr(text));
    return md_str_empty(s) || md_str_eq(s, MD_STR_LIT("all")) || md_str_eq(s, MD_STR_LIT("particles"));
}

// How a volume is drawn: through a transfer function (direct volume rendering) or as isosurfaces, within a clip box.
// Of a dataset, and of a comparison of two. Signed values (a difference) are drawn through a diverging colormap whose
// middle is to be 0: transparent there, opaque away from it either way.
// A density's transfer function to start from, as a representation's (es_volume_map_update): the colour map, the
// opacity rising from 0 over the range
static TransferFunction density_tf_default() {
    TransferFunction tf = {};
    tf.colormap = DEFAULT_COLORMAP;
    transfer_function_ramp(&tf, 0.0f);
    return tf;
}

// The bins of the histogram behind a transfer function's editor
constexpr int DENSITY_TF_HIST_BINS = 128;

// The most cuts of a look: md_compose's planes of a volume
constexpr int DENSITY_MAX_CUTS = 8;

struct DensityLook {
    // Direct volume rendering: a transfer function (transfer_function.h), edited as a representation's is
    // (transfer_function_widget.h), over a histogram of what is drawn
    struct {
        bool enabled = true;
        TransferFunction tf = density_tf_default();
        TransferFunctionView view = {};
        bool range_auto = true;                     // its range to be taken from the values when they come (new ones)
        uint32_t lut[PANEL_TRANSFER_RES] = {};      // RGBA8 (ImU32): tf baked, md_compose's and the legend's
        uint64_t lut_hash = 0;                      // of the tf it was baked of
    } dvr;

    // What the editor shows of the values drawn from the field (DensityVolume::look_values): their range and histogram
    // over the view, and what they are of (keys of the field's version and the mix, and of the view)
    struct {
        uint64_t key = 0;
        float    lo = 0.0f, hi = 0.0f;
        uint64_t hist_key = 0;
        float    counts[DENSITY_TF_HIST_BINS] = {};
    } stats;

    struct {
        bool enabled = false;
        float values[8] = {};
        md_float4_t colors[8] = {};
        size_t count = 0;
    } iso;

    // Cuts: half spaces the volume is drawn in (n . x + d >= 0 kept), in the frame it is placed in: a dataset's own (its
    // base takes it to the window's), a comparison's dataset A's. A box's six (add_box) are cuts as any other.
    struct Cut {
        Plane plane = {};
        bool  enabled = true;
    };
    Cut cuts[DENSITY_MAX_CUTS] = {};
    int cut_count = 0;
    md_float4_t cut_color = {1, 0, 0, 1};
    // A clip box of a workspace from before the cuts ([min, max] of its box's texture space), made cuts once the box
    // is known (convert_clip)
    bool clip_pending = false;
    md_float3_t clip_min = {0, 0, 0}, clip_max = {1, 1, 1};

    // A cut more (false: no room)
    bool add_cut(const Plane& p) {
        if (cut_count >= DENSITY_MAX_CUTS) return false;
        cuts[cut_count++] = Cut{p, true};
        return true;
    }
    void remove_cut(int i) {
        if (i < 0 || i >= cut_count) return;
        for (int k = i; k + 1 < cut_count; ++k) cuts[k] = cuts[k + 1];
        cut_count -= 1;
        cuts[cut_count] = Cut{};
    }
    // The box's six sides, facing in (box_to_local: its texture space to its frame): false when there is no room
    bool add_box(const md_float4x4_t& box_to_local) {
        if (cut_count + 6 > DENSITY_MAX_CUTS) return false;
        md_float4_t pl[6];
        const uint32_t n = density_volume::box_side_planes(pl, box_to_local, {0, 0, 0}, {1, 1, 1}, true);
        for (uint32_t q = 0; q < n; ++q) add_cut(Plane{{pl[q].x, pl[q].y, pl[q].z}, pl[q].w});
        return true;
    }
    // A clip box of an old workspace as the cuts of the sides it cuts, its box now known
    void convert_clip(const md_float4x4_t& box_to_local) {
        if (!clip_pending) return;
        clip_pending = false;
        md_float4_t pl[6];
        const uint32_t n = density_volume::box_side_planes(pl, box_to_local, clip_min, clip_max, false);
        for (uint32_t q = 0; q < n; ++q) add_cut(Plane{{pl[q].x, pl[q].y, pl[q].z}, pl[q].w});
    }
    // The enabled cuts in a volume's texture space (texture_to_world), its frame placed by local_to_world: what
    // md_compose clips it to. Returns how many.
    uint32_t texture_planes(md_float4_t out[DENSITY_MAX_CUTS], const md_float4x4_t& local_to_world, const md_float4x4_t& texture_to_world) const {
        const md_float4x4_t M = md_float4x4_inverse(texture_to_world) * local_to_world;
        uint32_t n = 0;
        for (int i = 0; i < cut_count; ++i) {
            if (!cuts[i].enabled) continue;
            out[n++] = density_volume::plane_transform(plane_vec4(cuts[i].plane), M);
        }
        return n;
    }

    bool signed_values = false;     // set up for values about 0 (set_signed)
    bool signed_only = false;       // always (a comparison's)

    // The transfer function baked into the table md_compose reads, as a representation's is (tf_texture,
    // md_render_bridge.cpp): the colour map's sRGB colour, the opacity of a slab 1/150 of the box thick
    void update_transfer() {
        const uint64_t h = transfer_function_hash(dvr.tf);
        if (h == dvr.lut_hash) return;
        dvr.lut_hash = h;
        float f[PANEL_TRANSFER_RES * 4];
        transfer_function_bake_rgba(dvr.tf, f, PANEL_TRANSFER_RES);
        for (int i = 0; i < PANEL_TRANSFER_RES; ++i) {
            uint32_t c = 0;
            for (int k = 0; k < 4; ++k) c |= (uint32_t)(MD_CLAMP(f[4 * i + k], 0.0f, 1.0f) * 255.0f + 0.5f) << (8 * k);
            dvr.lut[i] = c;
        }
    }

    // Set up for values about 0 (signed): symmetric about it, the colour map diverging, transparent at 0
    void set_signed(float r) {
        signed_values = true;
        dvr.tf.symmetric = true;
        dvr.tf.colormap = COLOR_SCALE_COLORMAP_RDBU;
        transfer_function_set_range(&dvr.tf, -r, r);
        transfer_function_ramp_magnitude(&dvr.tf, 0.1f);
    }

    // The range from the values [lo, hi], once, when they come: about 0 where they are of either sign (set up for that,
    // as a representation's signed field is), else from 0 (or from lo, when the values are all past 0) to hi
    bool take_range(float lo, float hi) {
        if (!(hi > lo)) return false;
        dvr.range_auto = false;
        const float r = MD_MAX(fabsf(lo), fabsf(hi));
        if (signed_only || (lo < 0.0f && hi > 0.0f)) {
            if (signed_values) transfer_function_set_range(&dvr.tf, -r, r);
            else set_signed(r);
        } else {
            if (signed_values) {
                // Of one sign now: set up as a density's again
                signed_values = false;
                const TransferFunction d = density_tf_default();
                dvr.tf.symmetric = false;
                dvr.tf.colormap = d.colormap;
                transfer_function_ramp(&dvr.tf, 0.0f);
            }
            transfer_function_set_range(&dvr.tf, lo > 0.0f ? 0.0f : lo, hi > 0.0f ? hi : 0.0f);
        }
        dvr.view.fit = 1;
        return true;
    }

    // A value of the volume: logarithmic from 0 for densities, linear either way of 0 for signed values
    bool value_slider(const char* id, float* v, float lo, float hi) {
        if (signed_values) {
            const float speed = MD_MAX(fabsf(hi - lo) * 0.002f, 1e-5f);
            return ImGui::DragFloat(id, v, speed, lo, hi, "%.4g");
        }
        return ImGui::SliderFloat(id, v, lo, hi, "%.3f", ImGuiSliderFlags_Logarithmic);
    }

    // hist: the histogram of what is drawn over the editor's view (dvr.view), may be null; data_lo, data_hi: the
    // values' range, equal when not known
    void draw_section_rendering(const TransferFunctionHistogram* hist, float data_lo, float data_hi) {
        if (!prop::section("Rendering")) return;
        // One or the other (or neither): the two are separate renderers and never mixed
        const char* modes[] = {"Off", "Direct volume rendering", "Isosurfaces"};
        int mode = dvr.enabled ? 1 : iso.enabled ? 2 : 0;
        prop::row("mode");
        if (ImGui::Combo("##mode", &mode, modes, IM_ARRAYSIZE(modes))) {
            dvr.enabled = mode == 1;
            iso.enabled = mode == 2;
        }
        // The span of the sliders: densities from 0, signed values about 0
        const float tf_mag = MD_MAX(fabsf(dvr.tf.range_beg), fabsf(dvr.tf.range_end));
        const float span = signed_values ? MD_MAX(tf_mag * 4.0f, 1e-3f) : 1000.0f;
        if (dvr.enabled) {
            // The transfer function's editor, as a representation's volume has it
            ImGui::Indent(ImGui::GetStyle().IndentSpacing * 0.5f);
            transfer_function_editor("##tf", &dvr.tf, &dvr.view, hist, data_lo, data_hi, false, ImGui::GetContentRegionAvail().x, 150.0f);
            ImGui::Unindent(ImGui::GetStyle().IndentSpacing * 0.5f);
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
                value_slider("##isovalue", &iso.values[i], signed_values ? -span : 0.0f, signed_values ? span : 10.0f);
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
                iso.values[idx] = signed_values ? tf_mag * 0.5f : 0.1f;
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

    // Its keys (Dvr.*, Iso.*, Clip.*) under the prefix
    void write_look(viamd::serialization_state_t& s, viamd::PathPrefix p) const {
        viamd::PathPrefix d = p.sub("Dvr");
        viamd::write_bool(s, d("Enabled"), dvr.enabled);
        write_transfer_function(s, d, dvr.tf);
        viamd::PathPrefix i = p.sub("Iso");
        viamd::write_bool(s, i("Enabled"), iso.enabled);
        viamd::write_int(s, i("Level"), (int)iso.count);
        for (size_t k = 0; k < iso.count; ++k) {
            viamd::PathPrefix q = i.sub("Level", (int)k);
            viamd::write_flt(s, q("Value"), iso.values[k]);
            viamd::write_vec4(s, q("Color"), iso.colors[k]);
        }
        viamd::PathPrefix c = p.sub("Clip");
        viamd::write_vec4(s, c("Color"), cut_color);
        viamd::write_int(s, c("Cut"), cut_count);
        for (int k = 0; k < cut_count; ++k) {
            viamd::PathPrefix q = c.sub("Cut", k);
            viamd::write_vec3(s, q("Normal"), cuts[k].plane.normal);
            viamd::write_flt(s, q("D"), cuts[k].plane.d);
            viamd::write_bool(s, q("Enabled"), cuts[k].enabled);
        }
        // An old clip box not made cuts yet (its box never known): kept as it was
        if (clip_pending) {
            viamd::write_vec3(s, c("Min"), clip_min);
            viamd::write_vec3(s, c("Max"), clip_max);
        }
    }

    void read_look(viamd::Entries& e, viamd::PathPrefix p) {
        viamd::PathPrefix d = p.sub("Dvr");
        viamd::get(e, d("Enabled"), dvr.enabled);
        // Workspaces from before the editor: an opacity scale of a curve rising to a third of a slab's at 5% of the
        // range (from the middle either way, signed) and flat after
        float alpha_scale = 0.0f;
        if (viamd::get(e, d("AlphaScale"), alpha_scale)) {
            dvr.tf.opacity = MD_CLAMP(0.341176f * alpha_scale, 0.0f, 1.0f);
            if (signed_values) {
                const TransferFunctionPoint pts[5] = {{0.0f, 1.0f}, {0.477f, 1.0f}, {0.5f, 0.0f}, {0.523f, 1.0f}, {1.0f, 1.0f}};
                dvr.tf.num_points = 5;
                for (int k = 0; k < 5; ++k) dvr.tf.points[k] = pts[k];
            } else {
                dvr.tf.num_points = 3;
                dvr.tf.points[0] = {0.0f, 0.0f}; dvr.tf.points[1] = {0.046f, 1.0f}; dvr.tf.points[2] = {1.0f, 1.0f};
            }
        }
        float range[2];
        if (viamd::get(e, d("Range"), range, 2)) dvr.range_auto = false;
        read_transfer_function(e, d, dvr.tf);
        signed_values = signed_only || dvr.tf.symmetric;
        dvr.view.fit = 1;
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
        viamd::get(e, c("Color"), cut_color);
        int ncut = 0;
        viamd::get_count(e, c("Cut"), ncut, DENSITY_MAX_CUTS);
        cut_count = 0;
        for (int k = 0; k < ncut; ++k) {
            viamd::PathPrefix q = c.sub("Cut", k);
            Cut cut;
            viamd::get(e, q("Normal"), cut.plane.normal);
            viamd::get(e, q("D"), cut.plane.d);
            viamd::get(e, q("Enabled"), cut.enabled);
            const float l = md_float3_length(cut.plane.normal);
            if (!(l > 0.0f)) continue;
            cut.plane.normal = md_float3_mul1(cut.plane.normal, 1.0f / l);
            cut.plane.d /= l;
            cuts[cut_count++] = cut;
        }
        // A clip box (of workspaces from before the cuts): its sides made cuts once the box is known
        md_float3_t lo = {0, 0, 0}, hi = {1, 1, 1};
        viamd::get(e, c("Min"), lo);
        viamd::get(e, c("Max"), hi);
        if (lo.x > 0 || lo.y > 0 || lo.z > 0 || hi.x < 1 || hi.y < 1 || hi.z < 1) {
            clip_pending = true;
            clip_min = lo;
            clip_max = hi;
        }
        // Workspaces from before the two were exclusive can have both on: DVR wins, as it did by default
        if (dvr.enabled && iso.enabled) iso.enabled = false;
    }
};

// The edges of a box of a volume's texture space ([lo, hi] of [0, 1]^3), placed by W, in the colour, in the view's scene
static void box_edges(md_array(PanelEdge)* out, const md_float4x4_t& W, md_float3_t lo, md_float3_t hi, md_float4_t color, md_allocator_i* alloc) {
    md_float3_t c[8];
    for (int k = 0; k < 8; ++k) {
        const md_float3_t t = {(k & 1) ? hi.x : lo.x, (k & 2) ? hi.y : lo.y, (k & 4) ? hi.z : lo.z};
        c[k] = md_float4x4_mul_float3(W, t, 1.0f);
    }
    // the corners differing in one axis
    for (int k = 0; k < 8; ++k) {
        for (int a = 1; a < 8; a <<= 1) {
            if (k & a) continue;
            PanelEdge e;
            e.p0 = c[k];
            e.p1 = c[k | a];
            e.color = color;
            md_array_push(*out, e, alloc);
        }
    }
}

// The grid of a volume whose texture space model puts where it is, of these dims (outermost first, as VIAL publishes
// them): the texture's u runs along the innermost axis
static density_volume::Grid grid_of(const md_float4x4_t& model, const uint32_t dim[3], const float* values) {
    density_volume::Grid g;
    md_memcpy(g.dim, dim, sizeof(g.dim));
    g.origin = md_float3_t{model.col[3].x, model.col[3].y, model.col[3].z};
    g.basis[0] = md_float3_mul1(md_float3_t{model.col[2].x, model.col[2].y, model.col[2].z}, 1.0f / (float)MD_MAX(dim[0], 1u));
    g.basis[1] = md_float3_mul1(md_float3_t{model.col[1].x, model.col[1].y, model.col[1].z}, 1.0f / (float)MD_MAX(dim[1], 1u));
    g.basis[2] = md_float3_mul1(md_float3_t{model.col[0].x, model.col[0].y, model.col[0].z}, 1.0f / (float)MD_MAX(dim[2], 1u));
    g.values = values;
    return g;
}

// The texture space of a grid: the inverse of grid_of
static md_float4x4_t model_of(const density_volume::Grid& g) {
    md_float4x4_t M = md_float4x4_ident();
    M.col[0] = md_float4_from_float3(md_float3_mul1(g.basis[2], (float)g.dim[2]), 0.0f);
    M.col[1] = md_float4_from_float3(md_float3_mul1(g.basis[1], (float)g.dim[1]), 0.0f);
    M.col[2] = md_float4_from_float3(md_float3_mul1(g.basis[0], (float)g.dim[0]), 0.0f);
    M.col[3] = md_float4_from_float3(g.origin, 1.0f);
    return M;
}

// A dataset of the window: a volume of the script, how it is drawn, its reference structures and their
// representations, and where it is placed in the window's space: its base transform, which puts its own frame (its
// reference structure's, for an sdf) there, the identity by default, or what superimposes it on another dataset.
struct DensityDataset : DensityLook {
    uint32_t id = 0;
    bool     visible = true;
    md_float4x4_t base = md_float4x4_ident();

    // The volume property shown, by path; empty for none. Of an array of volumes, one of them: v[member + 1].
    SeriesKey volume_key = {};
    uint32_t  volume_member = 0;

    // The volume on the GPU (gpu_volume.h), and where it was put when it was written: base * model_mat
    uint32_t      volume_gpu = 0;
    md_float4x4_t volume_model = {};
    md_float4x4_t volume_model_own = {};    // ... and its model_mat then, which the texels were written for

    md_float3_t voxel_spacing = {1.0f, 1.0f, 1.0f};
    // v2's volumes are absolute densities: shown divided by the bulk density, where the script gives one, they read
    // as how many times bulk, 1 being bulk
    bool relative_to_bulk = false;
    double volume_bulk = NAN;

    // Where its volume comes from: a volume property of the script, or a cube file (as viamd exports one, or any cube),
    // another run's or another system's. A cube's atoms are a system of their own, which it is superimposed by; they
    // are not drawn (the view draws the loaded system's molecule alone).
    enum Source { Source_Script = 0, Source_Cube };
    int source = Source_Script;
    struct {
        char    path[1024] = "";
        bool    load = false;                 // path to be read
        density_volume::Cube cube = {};
        bool    loaded = false;
        uint64_t generation = 0;              // of what was read: another read
        md_allocator_i* arena = nullptr;      // of its atoms' system
        md_system_t sys = {};
        md_system_state_t state = {};
        bool    has_sys = false;
        char    err[256] = "";
    } cube;
    uint64_t seen_generation = 0;
    int      seen_source = -1;

    // The volume as resolved in the last update, for a comparison to read in the same one: its grid in its own frame
    // (no values: none), its bulk density (NaN: none) and a version that changes with any of it
    density_volume::Grid host = {};
    double   host_bulk = NAN;
    uint64_t host_version = 0;

    // A point cloud's volume, with a GPU: its points deposited into a channel of the window's field (DensityVolume::field)
    // rather than made here. Whether it is (as of the last update), the cloud as resolved then (its arrays good for that
    // frame) and the frames it is of, its dims, its points on the GPU and the version of the cloud they are of, its
    // channel (-1: none) and what that holds (a key of all a deposit is made of)
    bool     on_field = false;
    md_point_cloud_t cloud = {};
    uint32_t frame_beg = 0, frame_end = 0;
    uint32_t vol_dim[3] = {};
#if MD_ENABLE_GPU
    md_point_cloud_gpu_t* points_gpu = nullptr;
#endif
    uint64_t points_version = 0;
    int      channel = -1;
    uint64_t deposit_key = 0;
    const char* field_status = "";          // why it has no channel, when it is on_field and has none
    // The most its channel holds, read back on asking (the Volume node open), and the deposit it is of
    float    channel_max = NAN;
    uint64_t channel_max_key = 0;
    // Its channel read back onto its own grid, for a comparison with a volume not in the field (a cube), and the deposit
    // it was read of
    md_array(float) host_values = nullptr;
    uint64_t host_values_key = 0;

    // A cloud's smoothing (Å): > 0 every group's, else the script's (its sigma=, else each group's own, from the vdW radii)
    float sigma = 0.0f;

    // Of what it shows (its source, property, member, cube file, relative to bulk or not): another, and the transfer
    // function's range is taken from its values again. 0 until the first update, which only notes it (as it is loaded).
    uint64_t shown_key = 0;
    uint64_t range_from = 0;    // the version of its values (values_version) the range is not to be taken from: the old ones

    // Of its values as they are drawn: its deposit in the field, or its volume on the GPU
    uint64_t values_version() const {
#if MD_ENABLE_GPU
        return on_field ? deposit_key : gpu_volume_version(volume_gpu);
#else
        return 0;
#endif
    }

    bool show_reference_structures = true;
    bool show_reference_ensemble = false;
    bool show_volume = true;        // Its volume drawn (its eye in the tree), in whichever way it is rendered

    // Superimposing it onto another dataset: the other's id (0 for none picked), the atoms of each first reference
    // structure it is fitted by, and how the last fit went
    uint32_t   fit_onto = 0;
    AtomFilter fit_filter = {};
    char       fit_msg[192] = "";
    bool       fit_failed = false;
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
    // The groups they are in; where each representation and group is in the tree is on its node (representation_tree.h)
    md_array(DensityVolumeGroup) groups = nullptr;
    uint32_t next_group_id = 1;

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

    bool selected() const { return source == Source_Cube ? cube.path[0] != '\0' : volume_key.path[0] != '\0'; }

    // The narrowest smoothing of its cloud's groups that add anything (Å), as its deposit has it; 0 for none
    double min_sigma() const {
        if (sigma > 0.0f) return sigma;
        if (!isnan(cloud.sigma)) return cloud.sigma;
        double m = 0.0;
        for (uint32_t g = 0; cloud.group_sigmas && g < cloud.num_groups; ++g) {
            if (cloud.group_weights && cloud.group_weights[g] == 0.0) continue;
            const double s = cloud.group_sigmas[g];
            if (s > 0.0 && (m == 0.0 || s < m)) m = s;
        }
        return m;
    }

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

    // ## The tree of the representations of the reference structures

    struct Tree {
        RepresentationNode** nodes = nullptr;
        size_t count = 0;
        size_t num_reps = 0;        // The representations first, then the groups
    };

    // Reading the tree does not change it, which is all the const_cast is for
    Tree tree(md_allocator_i* alloc) const {
        Tree t;
        t.num_reps = md_array_size(reps);
        t.count = t.num_reps + md_array_size(groups);
        t.nodes = (RepresentationNode**)md_alloc(alloc, sizeof(RepresentationNode*) * MD_MAX(t.count, (size_t)1));
        for (size_t i = 0; i < t.num_reps; ++i) t.nodes[i] = const_cast<RepresentationNode*>(&reps[i].rep.node);
        for (size_t i = 0; i < md_array_size(groups); ++i) t.nodes[t.num_reps + i] = const_cast<RepresentationNode*>(&groups[i].group.node);
        return t;
    }

    void tree_normalize() {
        md_temp_scope_t temp = md_temp_begin();
        const Tree t = tree(md_temp_allocator(temp));
        representation_tree_normalize(t.nodes, t.count);
        md_temp_end(temp);
    }

    int find_rep(uint32_t id) const {
        for (size_t i = 0; i < md_array_size(reps); ++i) if (reps[i].rep.node.id == id) return (int)i;
        return -1;
    }
    int find_group(uint32_t id) const {
        for (size_t i = 0; i < md_array_size(groups); ++i) if (groups[i].group.node.id == id) return (int)i;
        return -1;
    }

    static bool group_has_filter(const DensityVolumeGroup& g) { return !filter_is_all(g.group.filter.text); }

    // Every group around it shown, from the group 'parent' outwards
    bool groups_enabled(uint32_t parent) const {
        for (size_t steps = 0; parent != 0 && steps <= md_array_size(groups); ++steps) {
            const int g = find_group(parent);
            if (g < 0) break;
            if (!groups[g].group.enabled) return false;
            parent = groups[g].group.node.parent;
        }
        return true;
    }
    bool rep_shown(const DensityVolumeRep& r) const { return r.rep.enabled && groups_enabled(r.rep.node.parent); }

    // The atoms a filter within the group 'parent' is evaluated within, in structure i: what the innermost group around
    // it with a filter picks there, or the structure. NULL, valid false, while that group's filter is not valid.
    const md_bitset_t* context_atoms(uint32_t parent, size_t i, bool* valid) const {
        *valid = true;
        for (size_t steps = 0; parent != 0 && steps <= md_array_size(groups); ++steps) {
            const int gi = find_group(parent);
            if (gi < 0) break;
            const DensityVolumeGroup& g = groups[gi];
            if (group_has_filter(g)) {
                if (g.dirty || !g.group.filter.result.success || i >= md_array_size(g.picked)) {
                    *valid = false;
                    return nullptr;
                }
                return &g.picked[i];
            }
            parent = g.group.node.parent;
        }
        return i < md_array_size(structures) ? &structures[i] : nullptr;
    }

    // The innermost group with a filter around the group 'parent', NULL for none: the structure is the context
    const DensityVolumeGroup* context_group(uint32_t parent) const {
        for (size_t steps = 0; parent != 0 && steps <= md_array_size(groups); ++steps) {
            const int gi = find_group(parent);
            if (gi < 0) break;
            if (group_has_filter(groups[gi])) return &groups[gi];
            parent = groups[gi].group.node.parent;
        }
        return nullptr;
    }

    // Everything is evaluated again: what a group picks is the context of what is within it
    void tree_dirty() {
        for (size_t i = 0; i < md_array_size(groups); ++i) groups[i].dirty = true;
        for (size_t i = 0; i < md_array_size(reps); ++i) reps[i].dirty = true;
    }

    DensityVolumeRep* add_rep(RepresentationType type = RepresentationType::BallAndStick, ColorMapping mapping = ColorMapping::Type, uint32_t parent = 0) {
        DensityVolumeRep r = {};
        r.rep.type = type;
        r.rep.color_mapping = mapping;
        r.rep.node.id = next_rep_id++;
        r.rep.node.parent = parent;
        r.rep.node.order = INT32_MAX;   // Last where it is
        snprintf(r.rep.name, sizeof(r.rep.name), "%s", "structure");
        md_array_push(reps, r, md_get_heap_allocator());
        const uint32_t id = r.rep.node.id;
        tree_normalize();
        return &reps[find_rep(id)];
    }

    DensityVolumeGroup* add_group(uint32_t parent = 0) {
        DensityVolumeGroup g = {};
        g.group.node.id = next_group_id++;
        g.group.node.parent = parent;
        g.group.node.group = true;
        g.group.node.order = INT32_MAX;
        snprintf(g.group.name, sizeof(g.group.name), "%s", "group");
        md_array_push(groups, g, md_get_heap_allocator());
        const uint32_t id = g.group.node.id;
        tree_normalize();
        return &groups[find_group(id)];
    }

    // What a representation holds of its evaluation, which belongs to the molecule of the system: it is made again
    // from its settings when it is drawn next
    static void release_sets(md_array(md_bitset_t)* sets) {
        md_allocator_i* heap = md_get_heap_allocator();
        for (size_t i = 0; i < md_array_size(*sets); ++i) md_bitset_free(&(*sets)[i], heap);
        md_array_shrink(*sets, 0);
    }
    static void release_picked(DensityVolumeRep& r) { release_sets(&r.picked); }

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

    static void release_group_resources(DensityVolumeGroup& g) {
        release_sets(&g.picked);
        md_array_free(g.picked, md_get_heap_allocator());
        g.picked = nullptr;
        g.dirty = true;
    }

    void remove_rep(size_t idx) {
        MD_ASSERT(idx < md_array_size(reps));
        release_rep_resources(reps[idx]);
        for (size_t i = idx; i + 1 < md_array_size(reps); ++i) reps[i] = reps[i + 1];
        md_array_pop(reps);
    }

    void remove_group_only(size_t idx) {
        MD_ASSERT(idx < md_array_size(groups));
        release_group_resources(groups[idx]);
        for (size_t i = idx; i + 1 < md_array_size(groups); ++i) groups[i] = groups[i + 1];
        md_array_pop(groups);
    }

    // A group and everything within it
    void remove_group(uint32_t id) {
        md_temp_scope_t temp = md_temp_begin();
        const Tree t = tree(md_temp_allocator(temp));
        md_array(uint32_t) rep_ids = nullptr;
        md_array(uint32_t) group_ids = nullptr;
        for (size_t k = 0; k < t.count; ++k) {
            if (!representation_tree_is_within(t.nodes, t.count, k, id)) continue;
            if (k < t.num_reps) md_array_push(rep_ids, t.nodes[k]->id, md_temp_allocator(temp));
            else                md_array_push(group_ids, t.nodes[k]->id, md_temp_allocator(temp));
        }
        md_array_push(group_ids, id, md_temp_allocator(temp));
        for (size_t i = 0; i < md_array_size(rep_ids); ++i) {
            const int r = find_rep(rep_ids[i]);
            if (r >= 0) remove_rep((size_t)r);
        }
        for (size_t i = 0; i < md_array_size(group_ids); ++i) {
            const int g = find_group(group_ids[i]);
            if (g >= 0) remove_group_only((size_t)g);
        }
        md_temp_end(temp);
        tree_normalize();
        tree_dirty();
    }

    // A copy of a representation, of the settings alone, just after the original in the same group
    DensityVolumeRep* clone_rep_as(const DensityVolumeRep& src, uint32_t parent, int32_t order) {
        DensityVolumeRep copy = {};
        copy.rep = src.rep;
        // Its own atoms and colours, made when it is drawn
        copy.rep.atom_mask = {};
        copy.rep.node.id = next_rep_id++;
        copy.rep.node.parent = parent;
        copy.rep.node.order = order;
        md_array_push(reps, copy, md_get_heap_allocator());
        return md_array_last(reps);
    }

    void clone_rep(size_t idx) {
        MD_ASSERT(idx < md_array_size(reps));
        const DensityVolumeRep src = reps[idx];
        clone_rep_as(src, src.rep.node.parent, src.rep.node.order + 1);
        tree_normalize();
    }

    // A copy of a group and of everything within it, just after it
    void clone_group(uint32_t id) {
        const int gi = find_group(id);
        if (gi < 0) return;
        md_temp_scope_t temp = md_temp_begin();
        md_allocator_i* ta = md_temp_allocator(temp);
        const Tree t = tree(ta);
        // Old group ids to new ones; the nodes within, in the order they were (depth first)
        md_array(uint32_t) from = nullptr;
        md_array(uint32_t) to = nullptr;
        DensityVolumeGroup g = {};
        g.group = groups[gi].group;
        g.group.atom_mask = {};
        g.group.node.id = next_group_id++;
        g.group.node.order = groups[gi].group.node.order + 1;
        md_array_push(from, id, ta);
        md_array_push(to, g.group.node.id, ta);
        md_array(DensityVolumeGroup) new_groups = nullptr;
        md_array_push(new_groups, g, ta);
        md_array(DensityVolumeRep) src_reps = nullptr;
        for (size_t k = 0; k < t.count; ++k) {
            if (!representation_tree_is_within(t.nodes, t.count, k, id)) continue;
            if (k < t.num_reps) {
                md_array_push(src_reps, reps[k], ta);
            } else {
                DensityVolumeGroup c = {};
                c.group = groups[k - t.num_reps].group;
                c.group.atom_mask = {};
                md_array_push(from, c.group.node.id, ta);
                c.group.node.id = next_group_id++;
                md_array_push(to, c.group.node.id, ta);
                md_array_push(new_groups, c, ta);
            }
        }
        auto map = [&](uint32_t old) {
            for (size_t i = 0; i < md_array_size(from); ++i) if (from[i] == old) return to[i];
            return old;
        };
        for (size_t i = 0; i < md_array_size(new_groups); ++i) {
            DensityVolumeGroup c = new_groups[i];
            if (i > 0) c.group.node.parent = map(c.group.node.parent);
            md_array_push(groups, c, md_get_heap_allocator());
        }
        for (size_t i = 0; i < md_array_size(src_reps); ++i) {
            clone_rep_as(src_reps[i], map(src_reps[i].rep.node.parent), src_reps[i].rep.node.order);
        }
        md_temp_end(temp);
        tree_normalize();
        tree_dirty();
    }

    // Into a new group, in its place
    RepresentationNode* node_of(DensityNodeRef node) {
        if (node.group) { const int g = find_group(node.id); return g >= 0 ? &groups[g].group.node : nullptr; }
        const int r = find_rep(node.id);
        return r >= 0 ? &reps[r].rep.node : nullptr;
    }

    void wrap(DensityNodeRef node) {
        if (!node_of(node)) return;
        DensityVolumeGroup* g = add_group(node_of(node)->parent);
        const uint32_t gid = g->group.node.id;
        // Just before it, as of the order adding the group left (it renumbers), then it within the group
        RepresentationNode* n = node_of(node);
        g->group.node.order = n->order - 1;
        n->parent = gid;
        tree_normalize();
        tree_dirty();
    }

    // The group gone, what was in it where it was
    void ungroup(uint32_t id) {
        const int gi = find_group(id);
        if (gi < 0) return;
        const uint32_t parent = groups[gi].group.node.parent;
        for (size_t i = 0; i < md_array_size(reps); ++i)   if (reps[i].rep.node.parent == id) reps[i].rep.node.parent = parent;
        for (size_t i = 0; i < md_array_size(groups); ++i) if (groups[i].group.node.parent == id) groups[i].group.node.parent = parent;
        remove_group_only((size_t)gi);
        tree_normalize();
        tree_dirty();
    }

    int node_index(const Tree& t, DensityNodeRef node) const {
        return representation_tree_find(t.nodes, t.count, node.group, node.id);
    }

    bool can_move(DensityNodeRef node, DensityNodeRef target, RepresentationDrop drop) const {
        md_temp_scope_t temp = md_temp_begin();
        const Tree t = tree(md_temp_allocator(temp));
        const int idx = node_index(t, node);
        const int tgt = target.id ? node_index(t, target) : -1;
        const bool ok = idx >= 0 && (target.id == 0 || tgt >= 0) && representation_tree_can_move(t.nodes, t.count, (size_t)idx, tgt, drop);
        md_temp_end(temp);
        return ok;
    }

    void move(DensityNodeRef node, DensityNodeRef target, RepresentationDrop drop) {
        md_temp_scope_t temp = md_temp_begin();
        const Tree t = tree(md_temp_allocator(temp));
        const int idx = node_index(t, node);
        const int tgt = target.id ? node_index(t, target) : -1;
        if (idx >= 0 && (target.id == 0 || tgt >= 0)) {
            const uint32_t before = t.nodes[idx]->parent;
            if (representation_tree_move(t.nodes, t.count, (size_t)idx, tgt, drop) && t.nodes[idx]->parent != before) tree_dirty();
        }
        md_temp_end(temp);
    }

    void apply(const DensityTreeActions& act) {
        if (act.move.node.id) move(act.move.node, act.move.target, act.move.drop);
        if (act.clone.id) {
            if (act.clone.group) clone_group(act.clone.id);
            else if (const int r = find_rep(act.clone.id); r >= 0) clone_rep((size_t)r);
        }
        if (act.remove.id) {
            if (act.remove.group) remove_group(act.remove.id);
            else if (const int r = find_rep(act.remove.id); r >= 0) remove_rep((size_t)r);
        }
        if (act.wrap.id) wrap(act.wrap);
        if (act.ungroup) ungroup(act.ungroup);
        if (act.add_rep) add_rep(RepresentationType::BallAndStick, ColorMapping::Type, act.add_into);
        if (act.add_group) add_group(act.add_into);
    }

    void remove_all_reps() {
        while (md_array_size(reps) > 0) remove_rep(md_array_size(reps) - 1);
        while (md_array_size(groups) > 0) remove_group_only(md_array_size(groups) - 1);
    }

    void release_all_rep_resources() {
        for (size_t i = 0; i < md_array_size(reps); ++i) release_rep_resources(reps[i]);
        for (size_t i = 0; i < md_array_size(groups); ++i) release_group_resources(groups[i]);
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

    // What a filter within the group 'parent' picks within each structure shown, in its context there (context_atoms),
    // into out, and all of it into picked_all. The first failure says why; in a context that is not valid it picks nothing.
    void evaluate_within(ApplicationState* state, AtomFilter& filter, uint32_t parent, size_t shown, md_array(md_bitset_t)* out, md_bitset_t* picked_all) {
        md_allocator_i* heap = md_get_heap_allocator();
        md_allocator_i* frame = state->allocator.frame;

        const bool all = filter_is_all(filter.text);
        const DensityVolumeGroup* ctx_group = context_group(parent);
        script::FilterResult failure = {};
        bool failed = false;
        bool dynamic = ctx_group && ctx_group->group.filter.result.is_dynamic;
        release_sets(out);
        *picked_all = md_bitset_empty_set();
        for (size_t i = 0; i < shown; ++i) {
            bool valid = true;
            const md_bitset_t* within = context_atoms(parent, i, &valid);
            md_bitset_t picked = md_bitset_empty_set();
            if (!valid || !within) {
                if (!failed) {
                    failure = {};
                    snprintf(failure.error, sizeof(failure.error), "The context it is in, the filter of the group '%s', is not valid",
                             ctx_group ? ctx_group->group.name : "");
                    failed = true;
                }
            } else if (all) {
                picked = *within;
            } else {
                script::FilterCtx ctx = filter_context(state);
                ctx.atoms = within;
                md_bitset_t res = md_bitset_empty_set();
                filter_evaluate(&filter, &res, state->script.language, ctx, frame);
                dynamic |= filter.result.is_dynamic;
                if (filter.result.success) {
                    picked = res;
                } else if (!failed) {
                    failure = filter.result;
                    failed = true;
                }
            }
            md_array_push(*out, md_bitset_copy(picked, heap), heap);
            *picked_all = md_bitset_or(*picked_all, picked, frame);
        }

        if (failed) {
            filter.result = failure;
            filter.result.success = false;
        } else if (all) {
            filter.result = {};
            filter.result.success = true;
        } else if (shown == 0) {
            // No structure to evaluate it within: whether it is valid at all, within the whole system
            md_bitset_t res = md_bitset_empty_set();
            filter_evaluate(&filter, &res, state->script.language, filter_context(state), frame);
        }
        filter.result.is_dynamic = dynamic || filter.result.is_dynamic;
    }

    // What a representation's filter picks within each structure shown
    void build_picked(ApplicationState* state, DensityVolumeRep& r, size_t shown) {
        Representation& rep = r.rep;
        rep.type_is_valid = representation_particle_type_valid(*state, rep.type);
        md_bitset_t picked_all = md_bitset_empty_set();
        evaluate_within(state, rep.filter, rep.node.parent, shown, &r.picked, &picked_all);
        // What it shows in all: the span of the colour scale of an attribute
        md_bitset_assign(&rep.atom_mask, picked_all, md_get_heap_allocator());

        r.built_version = structures_version;
        r.built_shown = shown;
        r.dirty = false;
        r.colors_dirty = true;
    }

    // The groups within the group 'parent', depth first: each one's context is made before what is within it
    void build_groups(ApplicationState* state, const Tree& t, uint32_t parent, size_t shown, size_t depth) {
        if (depth > t.count) return;
        md_temp_scope_t temp = md_temp_begin_in(state->allocator.frame);
        int* kids = (int*)md_alloc(md_temp_allocator(temp), sizeof(int) * MD_MAX(t.count, (size_t)1));
        const size_t n = representation_tree_children(kids, t.count, t.nodes, t.count, parent);
        for (size_t i = 0; i < n; ++i) {
            const size_t k = (size_t)kids[i];
            if (k < t.num_reps) continue;
            DensityVolumeGroup& g = groups[k - t.num_reps];
            if (group_has_filter(g)) {
                md_bitset_t all = md_bitset_empty_set();
                evaluate_within(state, g.group.filter, g.group.node.parent, shown, &g.picked, &all);
            } else {
                release_sets(&g.picked);
                g.group.filter.result = {};
                g.group.filter.result.success = true;
            }
            g.dirty = false;
            build_groups(state, t, g.group.node.id, shown, depth + 1);
        }
        md_temp_end(temp);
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
    uint64_t groups_built_version = 0;     // structures_version the groups were last evaluated against
    bool r_version_changed(const DensityVolumeGroup&) const { return groups_built_version != structures_version; }

    void update_reps(ApplicationState* state, bool frame_changed) {
        if (md_system_atom_count(&state->mold.sys) == 0 || !show_reference_structures || !visible) return;
        const size_t shown = shown_structures();
        const float fade = shown > 1 ? ensemble_fade : 0.0f;

        // The groups first, the contexts of what is within them. Any of them evaluated again, everything is.
        bool groups_dirty = false;
        for (size_t i = 0; i < md_array_size(groups); ++i) {
            DensityVolumeGroup& g = groups[i];
            if (md_array_size(g.picked) != (group_has_filter(g) ? shown : 0) || r_version_changed(g)) g.dirty = true;
            if (frame_changed && g.group.filter.result.is_dynamic) g.dirty = true;
            groups_dirty |= g.dirty;
        }
        groups_built_version = structures_version;
        if (groups_dirty) {
            tree_dirty();
            md_temp_scope_t temp = md_temp_begin_in(state->allocator.frame);
            const Tree t = tree(md_temp_allocator(temp));
            build_groups(state, t, 0, shown, 0);
            md_temp_end(temp);
        }

        for (size_t i = 0; i < md_array_size(reps); ++i) {
            DensityVolumeRep& r = reps[i];
            if (r.built_version != structures_version || r.built_shown != shown) r.dirty = true;
            if (r.built_fade != fade) r.colors_dirty = true;
            if (frame_changed) {
                if (r.rep.filter.result.is_dynamic) r.dirty = true;
                if (r.rep.color_mapping == ColorMapping::SecondaryStructure || r.rep.color_mapping == ColorMapping::Attribute) r.colors_dirty = true;
            }
            if (!rep_shown(r)) continue;
            if (r.dirty) build_picked(state, r, shown);
            if (r.colors_dirty) build_colors(state, r, shown, fade);
        }
    }

    // ## Workspace: which volume is shown, and how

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
        write_look(s, p);
        viamd::write_bool(s, p("RelativeToBulk"), relative_to_bulk);
        if (sigma > 0.0f) viamd::write_flt(s, p("Sigma"), sigma);
        if (source == Source_Cube) viamd::write_str(s, p("CubeFile"), md_str_from_cstr(cube.path));
        viamd::write_bool(s, p("ShowVolume"), show_volume);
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
        read_look(e, p);
        viamd::get(e, p("RelativeToBulk"), relative_to_bulk);
        viamd::get(e, p("Sigma"), sigma);
        sigma = MD_MAX(sigma, 0.0f);
        if (viamd::get(e, p("CubeFile"), cube.path, sizeof(cube.path))) {
            source = Source_Cube;
            cube.load = true;
        }
        viamd::get(e, p("ShowVolume"), show_volume);
        viamd::get(e, p("ShowReferenceStructures"), show_reference_structures);
        viamd::get(e, p("ShowReferenceEnsemble"), show_reference_ensemble);
        viamd::get(e, p("EnsembleFade"), ensemble_fade);
        int rep_count = 0;
        if (viamd::get(e, p("RepresentationCount"), rep_count)) workspace_rep_count = MD_MAX(rep_count, 0);

        ensemble_fade = MD_CLAMP(ensemble_fade, 0.0f, 1.0f);
        dirty_rep = true;
        dirty_vol = true;
    }

    // The tree within the group 'parent', depth first: a group before what is within it, which names it (Group)
    void serialize_level(viamd::serialization_state_t& state, const Tree& t, uint32_t parent, size_t depth) {
        if (depth > t.count) return;
        md_temp_scope_t temp = md_temp_begin();
        int* kids = (int*)md_temp_alloc(temp, sizeof(int) * MD_MAX(t.count, (size_t)1));
        const size_t n = representation_tree_children(kids, t.count, t.nodes, t.count, parent);
        for (size_t i = 0; i < n; ++i) {
            const size_t k = (size_t)kids[i];
            if (k < t.num_reps) {
                const Representation& rep = reps[k].rep;
                viamd::write_section_header(state, MD_STR_LIT("DensityVolumeRepresentation"));
                if (rep.node.parent) viamd::write_int(state, MD_STR_LIT("Group"), (int)rep.node.parent);
                representation_write_entries(state, app, rep);
            } else {
                const RepresentationGroup& g = groups[k - t.num_reps].group;
                viamd::write_section_header(state, MD_STR_LIT("DensityVolumeGroup"));
                viamd::write_int(state, MD_STR_LIT("Id"), (int)g.node.id);
                if (g.node.parent) viamd::write_int(state, MD_STR_LIT("Group"), (int)g.node.parent);
                viamd::write_str(state, MD_STR_LIT("Name"), md_str_from_cstr(g.name));
                viamd::write_str(state, MD_STR_LIT("Filter"), md_str_from_cstr(g.filter.text));
                viamd::write_bool(state, MD_STR_LIT("Enabled"), g.enabled);
                serialize_level(state, t, g.node.id, depth + 1);
            }
        }
        md_temp_end(temp);
    }

    void serialize(viamd::serialization_state_t& state) {
        viamd::write_section_header(state, MD_STR_LIT("DensityVolumeDataset"));
        write_settings(state);
        // Its representations of the reference structures and their groups, each in a section of its own after this
        // one, a representation with the entries of one of the Representations window
        md_temp_scope_t temp = md_temp_begin();
        serialize_level(state, tree(md_temp_allocator(temp)), 0, 0);
        md_temp_end(temp);
    }

    // [DensityVolumeGroup]: last within the group it names, of those read before it (the sections are depth first)
    void deserialize_group(viamd::deserialization_state_t& state) {
        md_temp_scope_t temp = md_temp_begin();
        MD_DEFER { md_temp_end(temp); };
        viamd::Entries e = viamd::read_entries(state, md_temp_allocator(temp));
        int gid = 0, parent = 0;
        viamd::get(e, MD_STR_LIT("Id"), gid);
        viamd::get(e, MD_STR_LIT("Group"), parent);
        DensityVolumeGroup* g = add_group(parent > 0 && find_group((uint32_t)parent) >= 0 ? (uint32_t)parent : 0);
        // By the id the workspace gives it, which what is within it names, unless another has it
        if (gid > 0 && find_group((uint32_t)gid) < 0) {
            g->group.node.id = (uint32_t)gid;
            next_group_id = MD_MAX(next_group_id, (uint32_t)gid + 1);
        }
        viamd::get(e, MD_STR_LIT("Name"), g->group.name, sizeof(g->group.name));
        viamd::get(e, MD_STR_LIT("Filter"), g->group.filter.text, sizeof(g->group.filter.text));
        viamd::get(e, MD_STR_LIT("Enabled"), g->group.enabled);
        viamd::entries_unread(e, MD_STR_LIT("DensityVolumeGroup"));
        tree_normalize();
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
        md_temp_scope_t temp = md_temp_begin();
        MD_DEFER { md_temp_end(temp); };
        viamd::Entries e;
        representation_entries(&e, state, md_temp_allocator(temp));
        int parent = 0;
        viamd::get(e, MD_STR_LIT("Group"), parent);
        DensityVolumeRep* r = add_rep(RepresentationType::BallAndStick, ColorMapping::Type, parent > 0 && find_group((uint32_t)parent) >= 0 ? (uint32_t)parent : 0);
        const RepresentationNode node = r->rep.node;
        representation_read_entries(&r->rep, e);
        r->rep.node = node;
        viamd::entries_unread(e, MD_STR_LIT("DensityVolumeRepresentation"));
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
        if (points_gpu) md_point_cloud_gpu_destroy(points_gpu);
        points_gpu = nullptr;
#endif
        points_version = 0;
        md_array_free(host_values, md_get_heap_allocator());
        host_values = nullptr;
        remove_all_reps();
        md_array_free(reps, md_get_heap_allocator());
        clear_structures();
        md_array_free(structures, md_get_heap_allocator());
        md_array_free(structure_mats, md_get_heap_allocator());
        cube_clear();
    }

    // field: a cloud's volume is deposited into the window's field (on the GPU) rather than made here
    void update(ApplicationState* state, bool frame_changed_in, bool program_changed, bool field) {
        md_allocator_i* temp_arena = state->allocator.frame;
        md_temp_scope_t temp_scope = md_temp_begin_in(temp_arena);
        MD_DEFER { md_temp_end(temp_scope); };

        update_transfer();

        {
            uint64_t k = md_hash64(&source, sizeof(source), 0x5b0e);
            k = md_hash64(volume_key.path, strnlen(volume_key.path, sizeof(volume_key.path)), k);
            k = md_hash64(&volume_key.source, sizeof(volume_key.source), k);
            k = md_hash64(&volume_key.period, sizeof(volume_key.period), k);
            k = md_hash64(&volume_member, sizeof(volume_member), k);
            k = md_hash64(cube.path, strnlen(cube.path, sizeof(cube.path)), k);
            k = md_hash64(&relative_to_bulk, sizeof(relative_to_bulk), k);
            k |= 1;
            if (shown_key && k != shown_key) {
                dvr.range_auto = true;
                range_from = values_version();
            }
            shown_key = k;
        }

        if (cube.load) {
            cube.load = false;
            cube_read();
        }
        const bool from_cube = source == Source_Cube;

        // Resolved by path every frame: the evaluation's table is rebuilt when the script recompiles
        const bool selected = !from_cube && volume_key.path[0] != '\0';
        SeriesVolumeView vol_view = {};
        const bool resolved = selected && series_resolve_volume(&vol_view, state, volume_key, volume_member, !field);
        if (resolved) {
            // Of an array which became shorter, the last of it
            volume_member = vol_view.member;
        }

        // A cloud deposited into the field: no values here
        const bool was_on_field = on_field;
        on_field = field && resolved && vol_view.cloud;
        cloud = on_field ? vol_view.points : md_point_cloud_t{};
        frame_beg = vol_view.frame_beg;
        frame_end = vol_view.frame_end;
        if (on_field != was_on_field) {
            dirty_vol = true;
            deposit_key = 0;
        }
        const float* vol_data = from_cube ? (cube.loaded ? cube.cube.values : NULL) : resolved ? vol_view.data : NULL;
        const uint32_t* vol_dim = from_cube ? cube.cube.grid.dim : vol_view.dim;
        const bool has_data = vol_data || on_field;
        for (int a = 0; a < 3; ++a) this->vol_dim[a] = has_data ? vol_dim[a] : 0;
        volume_state = resolved ? vol_view.state : SeriesState{};
        volume_count = resolved ? vol_view.count : 0;
        md_str_copy_to_char_buf(volume_label, sizeof(volume_label), md_str_from_cstr(vol_view.label));
        const script::Ref vis_ref = vol_view.vis_ref;
        const uint64_t data_version = from_cube ? cube.generation : vol_view.version;

        // Another source, or another cube read: another volume
        if (seen_source != source || (from_cube && seen_generation != cube.generation)) {
            seen_source = source;
            seen_generation = cube.generation;
            seen_any = false;
        }

        if (!seen_any || !series_key_equal(seen_key, volume_key)) {
            // Another volume, or the first: looked at whole when its extent is known, wherever the view was
            if (selected || (from_cube && cube.loaded)) wants_view = true;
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

        if (from_cube) {
            // Its voxels where its file has them; no structures of the system
            dirty_rep = false;
            if (vol_data) {
                model_mat = model_of(cube.cube.grid);
                const md_float3_t* b = cube.cube.grid.basis;
                voxel_spacing = md_float3_t{md_float3_length(b[2]), md_float3_length(b[1]), md_float3_length(b[0])};
                has_extent = true;
            }
            if (structure_count > 0 || md_array_size(structures) > 0) clear_structures();
        } else if (dirty_rep) {
            if (has_data && !script::ref_empty(vis_ref)) {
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

        volume_bulk = from_cube ? (cube.cube.bulk > 0.0 ? cube.cube.bulk : NAN) : resolved ? vol_view.bulk : NAN;

#if MD_ENABLE_GPU
        // Its points on the GPU, uploaded again when the cloud is published again
        if (on_field && (!points_gpu || points_version != vol_view.version)) {
            if (points_gpu) md_point_cloud_gpu_destroy(points_gpu);
            points_gpu = md_point_cloud_gpu_create(state->app.gpu.stream, &cloud);
            points_version = vol_view.version;
            deposit_key = 0;
        } else if (!on_field && points_gpu) {
            md_point_cloud_gpu_destroy(points_gpu);
            points_gpu = nullptr;
            points_version = 0;
        }
#endif
        if (on_field) {
            // What it is drawn from, and what a comparison reads of it, are the window's to make (update_field)
#if MD_ENABLE_GPU
            gpu_volume_destroy(&volume_gpu);
#endif
            dirty_vol = false;
            return;
        }
        channel = -1;

        // What a comparison reads of it
        if (vol_data && has_extent) {
            host = grid_of(model_mat, vol_dim, vol_data);
            host_bulk = volume_bulk;
            uint64_t h = md_hash64(&data_version, sizeof(data_version), (uint64_t)source + 1);
            h = md_hash64(&volume_key, sizeof(volume_key), h);
            h = md_hash64(&volume_member, sizeof(volume_member), h);
            h = md_hash64(&model_mat, sizeof(model_mat), h);
            h = md_hash64(vol_dim, 3 * sizeof(uint32_t), h);
            host_version = h ? h : 1;
        } else {
            host = {};
            host_bulk = NAN;
            host_version = 0;
        }

        // Put elsewhere: its texels written again when its voxels moved within its own frame (model_mat), only moved
        // when its base moved it (as the base changes while it is dragged)
        const md_float4x4_t world = world_model();
        if (md_memcmp(&volume_model_own, &model_mat, sizeof(model_mat)) != 0) dirty_vol = true;
        if (!dirty_vol && md_memcmp(&volume_model, &world, sizeof(world)) != 0) {
            volume_model = world;
#if MD_ENABLE_GPU
            if (volume_gpu) gpu_volume_place(volume_gpu, world);
#endif
        }
        if (dirty_vol) {
            if (vol_data) {
                dirty_vol = false;
                // Its innermost axis is the texture's width
                const int dim[3] = { (int)vol_dim[2], (int)vol_dim[1], (int)vol_dim[0] };
                const size_t n = (size_t)dim[0] * dim[1] * dim[2];
                // Relative to bulk: divided by its bulk density
                const float s_this = relative_to_bulk && volume_bulk > 0.0 ? (float)(1.0 / volume_bulk) : 1.0f;
                const float* data = vol_data;
                if (s_this != 1.0f) {
                    float* out = (float*)md_alloc(temp_arena, n * sizeof(float));
                    for (size_t i = 0; i < n; ++i) out[i] = vol_data[i] * s_this;
                    data = out;
                }
                volume_model = world;
                volume_model_own = model_mat;
#if MD_ENABLE_GPU
                if (!gpu_volume_upload(gpu_volume_ensure(&volume_gpu), MD_GPU_FORMAT_R32_FLOAT, dim, data, world)) {
                    MD_LOG_ERROR("Density Volume: the volume (%d x %d x %d) could not be put on the GPU", dim[0], dim[1], dim[2]);
                }
#endif
            }
        }
    }

    // ## A cube file as the source

    void cube_clear() {
        density_volume::cube_free(&cube.cube);
        if (cube.arena) md_arena_allocator_destroy(cube.arena);
        cube.arena = nullptr;
        cube.sys = {};
        cube.state = {};
        cube.has_sys = false;
        cube.loaded = false;
        cube.err[0] = '\0';
        dirty_vol = true;
    }

    void cube_read() {
        cube_clear();
        cube.generation += 1;
        if (!cube.path[0]) return;
        cube.loaded = density_volume::cube_read(&cube.cube, md_str_from_cstr(cube.path), md_get_heap_allocator(), cube.err, sizeof(cube.err));
        if (cube.loaded && cube.cube.num_atoms > 0) {
            cube.arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
            cube.sys = {.alloc = cube.arena};
            cube.state = {.alloc = cube.arena};
            cube.has_sys = density_volume::cube_system(&cube.sys, &cube.state, cube.cube);
        }
    }

    // The file's name, without its directory
    const char* cube_name() const {
        const char* base = cube.path;
        for (const char* c = cube.path; *c; ++c) if (*c == '/' || *c == '\\') base = c + 1;
        return base;
    }

    // ## Settings

    void draw_cube_source() {
        prop::row("file");
        const float w = prop::control_width();
        const float bw = ImGui::GetFrameHeight();
        if (ImGui::Button(cube.path[0] ? cube_name() : "Open a cube file...", ImVec2(cube.path[0] ? w - bw - ImGui::GetStyle().ItemSpacing.x : w, 0))) {
            char buf[sizeof(cube.path)] = "";
            if (application::file_dialog(buf, sizeof(buf), application::FileDialogFlag_Open, MD_STR_LIT("cube"))) {
                md_memcpy(cube.path, buf, sizeof(buf));
                cube.load = true;
            }
        }
        if (cube.path[0]) {
            ImGui::SetItemTooltip("%s", cube.path);
            ImGui::SameLine();
            if (ImGui::Button(ICON_FA_ROTATE_RIGHT "##reload", ImVec2(bw, 0))) cube.load = true;
            ImGui::SetItemTooltip("Read the file again");
        }
        if (cube.loaded) {
            const uint32_t* d = cube.cube.grid.dim;
            prop::hint("%u x %u x %u voxels, %zu atoms%s", d[0], d[1], d[2], cube.cube.num_atoms,
                       cube.cube.num_atoms ? " (not drawn: superimposed by)" : "");
        }
        if (volume_bulk > 0.0) {
            prop::row("relative to bulk", "The density divided by its bulk density, as its file gives it: 1 is bulk");
            if (ImGui::Checkbox("##relative_to_bulk", &relative_to_bulk)) dirty_vol = true;
        }
        if (cube.err[0]) prop::hint("%s", cube.err);
    }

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
                const bool is_selected = source == Source_Script && series_key_equal(key, volume_key);
                ImGui::PushID((int)period);
                ImPlot::ItemIcon(series_default_color(state, key)); ImGui::SameLine();
                if (ImGui::Selectable(label, is_selected)) {
                    // Of the script: the source it is now
                    volume_key = is_selected ? SeriesKey{} : key;
                    volume_member = 0;
                    source = Source_Script;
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
        if (!prop::section("Source")) return;
        const char* sources[] = {"Script property", "Cube file"};
        prop::row("from", "A volume property of the script, or a cube file: another run's or another system's (File > Export > Gaussian Cube)");
        if (ImGui::Combo("##source", &source, sources, IM_ARRAYSIZE(sources))) {
            dirty_vol = true;
            dirty_rep = true;
        }
        if (source == Source_Cube) {
            draw_cube_source();
            prop::section_end();
            return;
        }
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
        if (on_field) {
            // A cloud's smoothing: the script's, or one for every group
            prop::row("smoothing", "The width (sigma) of the Gaussian each point is spread by. The script's: its sigma=, else each group's "
                                   "own, from its atoms' van der Waals radii (90% of an atom within its radius)");
            bool own = sigma > 0.0f;
            if (ImGui::Checkbox("##sigma_own", &own)) {
                sigma = own ? (float)MD_MAX(cloud.sigma > 0.0 ? cloud.sigma : min_sigma(), 0.1) : 0.0f;
            }
            ImGui::SetItemTooltip("Its own, every group's, in place of the script's");
            ImGui::SameLine(0.0f, ImGui::GetStyle().ItemInnerSpacing.x);
            if (own) {
                ImGui::SetNextItemWidth(-FLT_MIN);
                ImGui::SliderFloat("##sigma", &sigma, 0.05f, 4.0f, "%.2f \xc3\x85", ImGuiSliderFlags_Logarithmic);
                sigma = MD_MAX(sigma, 0.01f);
            } else {
                const double m = min_sigma();
                if (cloud.num_groups > 1 && isnan(cloud.sigma)) ImGui::TextDisabled("the script's, per group (from %.2f \xc3\x85)", m);
                else ImGui::TextDisabled("the script's (%.2f \xc3\x85)", m);
            }
        }
        if (volume_key.path[0] != '\0' && volume_state.status != SeriesStatus_Current) {
            char tip[256];
            series_state_describe(tip, sizeof(tip), volume_state);
            if (tip[0]) prop::hint("%s", tip);
        }
        prop::section_end();
    }

    // ## The tree, drawn: rows as in the Representations window - a handle to drag it by, its name, show/hide, duplicate
    // and remove - and below a row when it is open its properties, in a grid of its own

    struct TreeStyle {
        float btn = 0.0f;
        float gap = 0.0f;
        float handle_w = 0.0f;     // The same on every row, whatever its icon, so that the names line up
    };

    static TreeStyle tree_style() {
        TreeStyle st;
        st.btn = ImGui::GetFrameHeight();
        st.gap = ImGui::GetStyle().ItemInnerSpacing.x;
        st.handle_w = MD_MAX(ImGui::CalcTextSize(ICON_FA_GRIP_VERTICAL).x,
                      MD_MAX(ImGui::CalcTextSize(ICON_FA_FOLDER).x, ImGui::CalcTextSize(ICON_FA_FOLDER_OPEN).x)) + 6.0f;
        return st;
    }

    // The menu of a row, or of the reference structures' (node.id 0: the top level)
    static void draw_tree_menu(DensityNodeRef node, DensityTreeActions* act) {
        const bool group = node.id && node.group;
        if (node.id == 0 || group) {
            if (ImGui::MenuItem(ICON_FA_PLUS " Add representation")) {
                act->add_rep = true;
                act->add_into = group ? node.id : 0;
            }
            if (ImGui::MenuItem(ICON_FA_FOLDER_PLUS " Add representation group")) {
                act->add_group = true;
                act->add_into = group ? node.id : 0;
            }
        }
        if (node.id == 0) return;
        if (group) ImGui::Separator();
        if (ImGui::MenuItem(ICON_FA_OBJECT_GROUP " Group")) act->wrap = node;
        ImGui::SetItemTooltip("Put it in a new representation group, in its place");
        if (group) {
            if (ImGui::MenuItem(ICON_FA_OBJECT_UNGROUP " Ungroup")) act->ungroup = node.id;
            ImGui::SetItemTooltip("Remove the representation group and keep what is in it, in its place");
        }
        ImGui::Separator();
        if (ImGui::MenuItem(ICON_FA_COPY " Duplicate")) act->clone = node;
        if (ImGui::MenuItem(ICON_FA_XMARK " Remove")) act->remove = node;
    }

    // The handle the row is dragged by, the first thing on it; whether it is hovered or held
    static bool drag_handle(const TreeStyle& st, DensityNodeRef node, const char* name, ImVec2* min) {
        ImGui::InvisibleButton("##handle", ImVec2(st.handle_w, st.btn));
        *min = ImGui::GetItemRectMin();
        const bool hovered = ImGui::IsItemHovered();
        const bool hot = hovered || ImGui::IsItemActive();
        if (hot) ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeAll);
        if (ImGui::BeginDragDropSource(ImGuiDragDropFlags_None)) {
            ImGui::SetDragDropPayload(DENSITY_NODE_DND, &node, sizeof(node));
            if (node.group) ImGui::Text("%s %s", ICON_FA_FOLDER, name);
            else            ImGui::TextUnformatted(name);
            ImGui::EndDragDropSource();
        } else if (hovered) {
            ImGui::SetTooltip("Drag to move it: between others, or onto a representation group to put it in");
        }
        return hot;
    }

    static void handle_icon(const TreeStyle& st, ImVec2 min, const char* icon, ImU32 col) {
        const ImVec2 size = ImGui::CalcTextSize(icon);
        ImGui::GetWindowDrawList()->AddText(ImFloor(min + (ImVec2(st.handle_w, st.btn) - size) * 0.5f), col, icon);
    }

    // Where on a row something dropped goes: above it, below it or into it, by the height the mouse is at
    static RepresentationDrop drop_zone(float t, bool group, bool open) {
        if (group) {
            if (t < 0.25f) return RepresentationDrop_Before;
            if (t > 0.75f) return open ? RepresentationDrop_IntoFirst : RepresentationDrop_After;
            return RepresentationDrop_IntoLast;
        }
        return t < 0.5f ? RepresentationDrop_Before : RepresentationDrop_After;
    }

    // The whole row as a place to drop on, of what is dragged within this dataset; x0 is where the row starts
    void drop_target(DensityNodeRef node, bool open, const ImRect& row, float x0, DensityTreeActions* act) const {
        if (!ImGui::BeginDragDropTargetCustom(row, ImGui::GetID("##drop"))) return;
        const ImGuiPayload* payload = ImGui::AcceptDragDropPayload(DENSITY_NODE_DND, ImGuiDragDropFlags_AcceptBeforeDelivery | ImGuiDragDropFlags_AcceptNoDrawDefaultRect);
        if (payload && payload->DataSize == (int)sizeof(DensityNodeRef)) {
            DensityNodeRef src;
            md_memcpy(&src, payload->Data, sizeof(src));
            const float t = (ImGui::GetMousePos().y - row.Min.y) / MD_MAX(row.GetHeight(), 1.0f);
            const RepresentationDrop drop = drop_zone(t, node.group, open);
            if (src.dataset == id && can_move(src, node, drop)) {
                ImDrawList* dl = ImGui::GetWindowDrawList();
                const ImU32 col = ImGui::GetColorU32(ImGuiCol_DragDropTarget);
                switch (drop) {
                case RepresentationDrop_Before:    dl->AddLine({x0, row.Min.y}, {row.Max.x, row.Min.y}, col, 2.0f); break;
                case RepresentationDrop_After:     dl->AddLine({x0, row.Max.y}, {row.Max.x, row.Max.y}, col, 2.0f); break;
                case RepresentationDrop_IntoFirst: dl->AddLine({x0 + ImGui::GetStyle().IndentSpacing, row.Max.y}, {row.Max.x, row.Max.y}, col, 2.0f); break;
                case RepresentationDrop_IntoLast:  dl->AddRect({x0, row.Min.y}, row.Max, col, ImGui::GetStyle().FrameRounding, 0, 2.0f); break;
                }
                if (payload->IsDelivery()) {
                    act->move.node = src;
                    act->move.target = node;
                    act->move.drop = drop;
                }
            }
        }
        ImGui::EndDragDropTarget();
    }

    // Show/hide, duplicate, remove, placed from the right edge
    void row_buttons(const TreeStyle& st, bool* enabled, float right_x, DensityNodeRef node, DensityTreeActions* act) {
        const ImVec2 size = {st.btn, st.btn};
        ImGui::SameLine(right_x - 3.0f * (st.btn + st.gap), st.gap);
        if (ImGui::Button(*enabled ? ICON_FA_EYE : ICON_FA_EYE_SLASH, size)) {
            *enabled = !*enabled;
            // What was hidden was not kept up to date
            if (*enabled) tree_dirty();
        }
        ImGui::SetItemTooltip(node.group ? "Show/Hide the representation group and everything in it" : "Show/Hide");
        ImGui::SameLine(0, st.gap);
        if (ImGui::Button(ICON_FA_COPY, size)) act->clone = node;
        ImGui::SetItemTooltip(node.group ? "Duplicate the representation group and everything in it" : "Duplicate");
        ImGui::SameLine(0, st.gap);
        if (ImGui::DeleteButton(ICON_FA_XMARK, size)) act->remove = node;
        ImGui::SetItemTooltip(node.group ? "Remove the representation group and everything in it" : "Remove");
    }

    // A right click on the row opens its menu
    void row_menu(const ImRect& row, DensityNodeRef node, DensityTreeActions* act) {
        if (ImGui::IsMouseReleased(ImGuiMouseButton_Right) && ImGui::IsWindowHovered() && row.Contains(ImGui::GetMousePos())) {
            ImGui::OpenPopup("##menu");
        }
        if (ImGui::BeginPopup("##menu")) {
            draw_tree_menu(node, act);
            ImGui::EndPopup();
        }
    }

    void draw_rep_row(ApplicationState* state, const TreeStyle& st, DensityVolumeRep& r, DensityTreeActions* act) {
        Representation& rep = r.rep;
        const DensityNodeRef node = {id, rep.node.id, false};
        ImGui::PushID("rep");
        ImGui::PushID((int)rep.node.id);

        const ImVec2 row_min = ImGui::GetCursorScreenPos();
        const float avail = ImGui::GetContentRegionAvail().x;
        const float right_x = ImGui::GetCursorPosX() + avail;
        ImVec2 hmin;
        const bool hot = drag_handle(st, node, rep.name, &hmin);
        handle_icon(st, hmin, ICON_FA_GRIP_VERTICAL, ImGui::GetColorU32(hot ? ImGuiCol_Text : ImGuiCol_TextDisabled));
        ImGui::SameLine(0, 0);
        const bool open = ImGui::TreeNodeEx("##node", ImGuiTreeNodeFlags_FramePadding | ImGuiTreeNodeFlags_AllowOverlap);
        ImGui::SameLine();
        ImGui::SetNextItemWidth(MD_MAX(row_min.x + avail - ImGui::GetCursorScreenPos().x - 3.0f * (st.btn + st.gap) - st.gap, 1.0f));
        const bool invalid = !rep.filter.result.success && !r.dirty && (rep.filter.text[0] != '\0' || rep.filter.result.error[0]);
        if (invalid) ImGui::PushInvalid();
        ImGui::InputText("##name", rep.name, sizeof(rep.name));
        if (invalid) {
            ImGui::PopInvalid();
            ImGui::SetItemTooltip("%s", rep.filter.result.error);
        }
        row_buttons(st, &rep.enabled, right_x, node, act);
        const ImRect row = {row_min, {row_min.x + avail, ImGui::GetItemRectMax().y}};
        drop_target(node, open, row, row_min.x, act);
        row_menu(row, node, act);

        if (open) {
            prop::begin("density_representation");
            // Its type and geometry only say how what it picks is drawn: nothing is found again
            if (draw_representation_type(state, rep, true)) {
                rep.type_is_valid = representation_particle_type_valid(*state, rep.type);
            }
            // Completed within its context in the first structure, as each is evaluated within its own
            script::FilterCtx ctx = filter_context(state);
            bool valid = true;
            ctx.atoms = context_atoms(rep.node.parent, 0, &valid);
            const DensityVolumeGroup* g = context_group(rep.node.parent);
            prop::row("filter", g ? "Evaluated within what its group's filter picks in each reference structure: all is that, residue(1) its first residue"
                                  : "Evaluated within each reference structure: all is the structure, residue(1) its first residue.\n"
                                    "'out' reaches outside of it, as in a script: within(5, out resname(\"LIG\")).");
            if (filter_input("##filter", &rep.filter, state->script.language, ctx, 0, nullptr, g ? "all: what its group picks" : "all: the whole structure")) {
                r.dirty = true;
            }
            const bool one_row = representation_geometry_is_one_row(rep);
            if (one_row) draw_representation_geometry(state, rep);
            if (prop::section("Color")) {
                if (draw_representation_coloring(state, rep)) r.colors_dirty = true;
                prop::section_end();
            }
            if (!one_row && prop::section("Geometry", false)) {
                draw_representation_geometry(state, rep);
                prop::section_end();
            }
            prop::end();
            ImGui::Spacing();
            ImGui::TreePop();
        }
        ImGui::PopID();
        ImGui::PopID();
    }

    void draw_group_row(ApplicationState* state, const TreeStyle& st, const Tree& t, DensityVolumeGroup& g, size_t depth, DensityTreeActions* act) {
        RepresentationGroup& group = g.group;
        const DensityNodeRef node = {id, group.node.id, true};
        ImGui::PushID("group");
        ImGui::PushID((int)group.node.id);

        const ImVec2 row_min = ImGui::GetCursorScreenPos();
        const float avail = ImGui::GetContentRegionAvail().x;
        const float right_x = ImGui::GetCursorPosX() + avail;
        ImVec2 hmin;
        const bool hot = drag_handle(st, node, group.name, &hmin);
        ImGui::SameLine(0, 0);
        ImGui::SetNextItemOpen(true, ImGuiCond_Once);
        const bool open = ImGui::TreeNodeEx("##node", ImGuiTreeNodeFlags_FramePadding | ImGuiTreeNodeFlags_AllowOverlap);
        // The folder: in the accent colour with a context of its own, in red one that does not evaluate
        const bool has_filter = group_has_filter(g);
        const bool invalid = has_filter && !group.filter.result.success && !g.dirty;
        const ImU32 icon_col = invalid    ? ImGui::GetColorU32(ImVec4(0.9f, 0.3f, 0.3f, 1.0f))
                             : has_filter ? ImGui::GetColorU32(ImGuiCol_CheckMark)
                             : ImGui::GetColorU32(hot ? ImGuiCol_Text : ImGuiCol_TextDisabled);
        handle_icon(st, hmin, open ? ICON_FA_FOLDER_OPEN : ICON_FA_FOLDER, icon_col);
        ImGui::SameLine();
        ImGui::SetNextItemWidth(MD_MAX(row_min.x + avail - ImGui::GetCursorScreenPos().x - 3.0f * (st.btn + st.gap) - st.gap, 1.0f));
        ImGui::InputText("##name", group.name, sizeof(group.name));
        if (has_filter) ImGui::SetItemTooltip("Context: %s%s%s", group.filter.text, invalid ? "\n" : "", invalid ? group.filter.result.error : "");
        row_buttons(st, &group.enabled, right_x, node, act);
        const ImRect row = {row_min, {row_min.x + avail, ImGui::GetItemRectMax().y}};
        drop_target(node, open, row, row_min.x, act);
        row_menu(row, node, act);

        if (open) {
            // Its filter, the first line within it, completed within the context it is in
            char grid[48];
            snprintf(grid, sizeof(grid), "density_group_%u_%u", id, group.node.id);
            prop::begin(grid);
            prop::row("context", "The filters within this group are evaluated within the atoms this picks in each reference structure,\n"
                                 "as the left of 'in' in a script. Without one, it only groups.");
            script::FilterCtx ctx = filter_context(state);
            bool valid = true;
            ctx.atoms = context_atoms(group.node.parent, 0, &valid);
            if (filter_input("##context", &group.filter, state->script.language, ctx, 0, nullptr, "none: what is within sees the whole structure")) {
                g.dirty = true;
            }
            prop::end();

            // What is within a hidden group is drawn dimmed: hidden too, whatever its own eye says
            const bool dim = !group.enabled;
            if (dim) ImGui::PushStyleVar(ImGuiStyleVar_Alpha, ImGui::GetStyle().Alpha * 0.5f);
            draw_tree_level(state, st, t, group.node.id, depth + 1, act);
            if (dim) ImGui::PopStyleVar();
            ImGui::TreePop();
        }
        ImGui::PopID();
        ImGui::PopID();
    }

    void draw_tree_level(ApplicationState* state, const TreeStyle& st, const Tree& t, uint32_t parent, size_t depth, DensityTreeActions* act) {
        if (depth > t.count) return;    // A cycle; normalizing breaks those
        int* kids = (int*)md_alloc(state->allocator.frame, sizeof(int) * MD_MAX(t.count, (size_t)1));
        const size_t n = representation_tree_children(kids, t.count, t.nodes, t.count, parent);
        for (size_t i = 0; i < n; ++i) {
            const size_t k = (size_t)kids[i];
            if (k < t.num_reps) draw_rep_row(state, st, reps[k], act);
            else                draw_group_row(state, st, t, groups[k - t.num_reps], depth, act);
        }
    }

    // The rows of the reference structures: how they are shown (in a grid of its own, grid), then their tree
    void draw_structures(ApplicationState* state, DensityTreeActions* act) {
        const size_t shown = shown_structures();
        prop::row("superimposed", "Every structure the volume was accumulated over, each where it aligns with the reference, rather than the first only");
        ImGui::Checkbox("##ensemble", &show_reference_ensemble);
        if (structure_count > 0) {
            ImGui::SameLine();
            if (show_reference_ensemble && structure_count > shown) ImGui::TextDisabled("%zu of %zu shown", shown, structure_count);
            else ImGui::TextDisabled("%zu structure%s", structure_count, structure_count == 1 ? "" : "s");
        }
        if (show_reference_ensemble && structure_count > 1) {
            prop::row("fade others", "How far the structures after the first go towards the background, which sets the first apart");
            ImGui::SliderFloat("##fade", &ensemble_fade, 0.0f, 1.0f, "%.2f", ImGuiSliderFlags_AlwaysClamp);
        }
        (void)state;
        (void)act;
    }

    void draw_tree(ApplicationState* state, DensityTreeActions* act) {
        // The arrays are only read while the rows are drawn - every change waits in act - so the nodes hold till the end
        const TreeStyle st = tree_style();
        const Tree t = tree(state->allocator.frame);
        if (t.count == 0) ImGui::TextDisabled("No representation: add one from " ICON_FA_ELLIPSIS_VERTICAL);
        draw_tree_level(state, st, t, 0, 0, act);
    }

    // The edges of a box of the volume's texture space, in the colour, over the view, where its base puts it
    void box_edges(md_array(PanelEdge)* out, md_float3_t lo, md_float3_t hi, md_float4_t color, md_allocator_i* alloc) const {
        ::box_edges(out, world_model(), lo, hi, color, alloc);
    }

};

// A comparison of two datasets: A - B on A's grid, where A is. B is sampled at A's voxels where the two datasets'
// placements put it (superimposing B onto A first is what makes the two comparable), 0 where it does not reach.
struct DensityComparison : DensityLook {
    uint32_t id = 0;
    bool     visible = true;
    uint32_t a = 0, b = 0;              // The datasets, by id
    // Each divided by its own bulk density, where both have one: how many times bulk, A's less B's
    bool     relative_to_bulk = false;

    // The difference on the GPU, where it was put (A's base * A's model), and what it was made of
    uint32_t      volume_gpu = 0;
    md_float4x4_t volume_model = {};
    uint64_t      key = 0;
    bool          has_extent = false;
    double        covered = 0;          // Of A's voxels, the fraction B reaches
    char          msg[192] = "";
    // Of two datasets in the window's field: drawn from it, A's channel less B's (mix), in A's box
    bool          mixed = false;
    float         mix[4] = {};

    DensityComparison() {
        signed_only = true;
        set_signed(1.0f);
    }
};

struct DensityVolume : viamd::EventHandler {
    bool show_window = false;
    bool enabled = false;

    ApplicationState* app = nullptr;
    md_allocator_i* arena = nullptr;

    // The datasets, in the order they are listed, at most DENSITY_VOLUME_MAX_DATASETS; the one whose settings are shown
    md_array(DensityDataset) datasets = nullptr;
    // The comparisons of two of them, listed after them
    md_array(DensityComparison) comparisons = nullptr;
    uint32_t next_comparison_id = 1;
    uint32_t selected = 0;
    uint32_t next_dataset_id = 1;

    struct {
        bool enabled = true;
        bool checkerboard = true;
        int  colormap_mode = LegendColorMapMode_Split;
    } legend;

    float resolution_scale = 2.0f;
    // The volumes' quality against their cost: the steps along a ray per voxel (md_compose; the field's voxel is a third
    // of the narrowest smoothing, so 0.5 is a step of two thirds of it)
    float volume_steps = 0.5f;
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

    // The datasets of point clouds, deposited each into a channel of one field on the GPU: a grid of cubic voxels in the
    // window's space over the boxes of them all, its voxel a third of the narrowest smoothing (or the clouds' own voxel
    // without smoothing), coarser where that would be more voxels than DENSITY_FIELD_MAX_VOXELS. Its box is laid in steps
    // of 16 voxels and is kept while what it must hold is within it (as a base is dragged), so only the deposits are made
    // again. Deposited on the stream the views draw with, so a texture they read is never written under them. The field
    // drawn through a volume that borrows its texture (gpu_volume.h).
    struct {
#if MD_ENABLE_GPU
        md_point_cloud_field_t* field = nullptr;
#endif
        md_point_cloud_field_desc_t desc = {};
        uint32_t volume_gpu = 0;
        md_float4x4_t model = md_float4x4_ident();  // its texture space in the window's
        uint64_t generation = 0;                    // another field: every channel to be deposited again
        uint32_t used = 0;                          // the channels holding a deposit
        // The field read back, for what needs its values on the host: of this version of it
        md_array(float) host = nullptr;
        uint64_t host_version = 0;
        uint64_t version = 0;                       // counts its writes
        char msg[160] = "";
#if MD_ENABLE_GPU
        bool field_ok() const { return field != nullptr; }
#else
        bool field_ok() const { return false; }
#endif
    } field;

    // The cut picked for the gizmo (plane_gizmo.h): of a dataset or a comparison, by id; the drag of it, and where the
    // last drag left its anchor (kept while it is within the box)
    struct {
        bool     comparison = false;
        uint32_t id = 0;
        int      cut = -1;
    } cut_sel;
    PlaneGizmoDrag cut_drag;
    struct {
        uint64_t    key = 0;
        md_float3_t point = {};
    } cut_anchor;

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
        for (size_t i = 0; i < md_array_size(comparisons); ++i) {
            if (comparisons[i].a == datasets[idx].id) comparisons[i].a = 0;
            if (comparisons[i].b == datasets[idx].id) comparisons[i].b = 0;
        }
        datasets[idx].free_all();
        for (size_t i = idx; i + 1 < md_array_size(datasets); ++i) datasets[i] = datasets[i + 1];
        md_array_pop(datasets);
        if (selected >= md_array_size(datasets)) selected = md_array_size(datasets) ? (uint32_t)md_array_size(datasets) - 1 : 0;
        view_pending = true;
    }

    DensityDataset* find_dataset(uint32_t did) {
        for (size_t i = 0; i < md_array_size(datasets); ++i) if (datasets[i].id == did) return &datasets[i];
        return nullptr;
    }

    // Of the first two datasets, or of none yet
    DensityComparison* add_comparison() {
        if (md_array_size(comparisons) >= DENSITY_VOLUME_MAX_DATASETS) return nullptr;
        DensityComparison c;
        c.id = next_comparison_id++;
        if (md_array_size(datasets) > 0) c.a = datasets[0].id;
        if (md_array_size(datasets) > 1) c.b = datasets[1].id;
        md_array_push(comparisons, c, md_get_heap_allocator());
        return md_array_last(comparisons);
    }

    void remove_comparison(size_t idx) {
        MD_ASSERT(idx < md_array_size(comparisons));
#if MD_ENABLE_GPU
        gpu_volume_destroy(&comparisons[idx].volume_gpu);
#endif
        for (size_t i = idx; i + 1 < md_array_size(comparisons); ++i) comparisons[i] = comparisons[i + 1];
        md_array_pop(comparisons);
    }

    void remove_all_comparisons() {
        while (md_array_size(comparisons) > 0) remove_comparison(md_array_size(comparisons) - 1);
    }

    // The difference made again when what it is made of changed, moved when only where A is did
    void update_comparison(ApplicationState* state, DensityComparison& c) {
        c.update_transfer();
        const DensityDataset* A = find_dataset(c.a);
        const DensityDataset* B = find_dataset(c.b);
        c.msg[0] = '\0';
        c.mixed = false;
        if (!A || !B || A == B) {
            snprintf(c.msg, sizeof(c.msg), "Pick two datasets to compare");
            c.has_extent = false;
            return;
        }
        // Both in the field: drawn from it, A's channel less B's, in A's box; nothing made
        if (A->channel >= 0 && B->channel >= 0 && field.volume_gpu && A->has_extent) {
            const bool rel = c.relative_to_bulk && A->volume_bulk > 0.0 && B->volume_bulk > 0.0;
            for (int k = 0; k < 4; ++k) c.mix[k] = 0.0f;
            c.mix[A->channel] += rel ? (float)(1.0 / A->volume_bulk) : 1.0f;
            c.mix[B->channel] -= rel ? (float)(1.0 / B->volume_bulk) : 1.0f;
            c.mixed = true;
            c.has_extent = true;
            c.covered = NAN;
#if MD_ENABLE_GPU
            gpu_volume_destroy(&c.volume_gpu);
#endif
            c.volume_model = A->world_model();
            // Its range taken from the values with the others' (update_ranges)
            if (c.relative_to_bulk && !rel) snprintf(c.msg, sizeof(c.msg), "Not both have a bulk density: compared as they are");
            return;
        }
        if (!A->host.values || !B->host.values) {
            char label[96];
            dataset_label(label, sizeof(label), state, A->host.values ? *B : *A);
            snprintf(c.msg, sizeof(c.msg), "%s has no volume yet", label);
            c.has_extent = false;
            return;
        }
        // B's frame onto A's: where the two placements put them
        const md_float4x4_t T = md_float4x4_inverse(A->base) * B->base;
        density_volume::Alignment al;
        for (int k = 0; k < 3; ++k) al.R.col[k] = md_float3_t{T.col[k].x, T.col[k].y, T.col[k].z};
        al.t = md_float3_t{T.col[3].x, T.col[3].y, T.col[3].z};
        const bool rel = c.relative_to_bulk && A->host_bulk > 0.0 && B->host_bulk > 0.0;
        const float sa = rel ? (float)(1.0 / A->host_bulk) : 1.0f;
        const float sb = rel ? (float)(1.0 / B->host_bulk) : 1.0f;

        uint64_t key = md_hash64(&A->host_version, sizeof(uint64_t), 17);
        key = md_hash64(&B->host_version, sizeof(uint64_t), key);
        key = md_hash64(&T, sizeof(T), key);
        key = md_hash64(&sa, sizeof(sa), key);
        key = md_hash64(&sb, sizeof(sb), key);
        key = key ? key : 1;
        const md_float4x4_t world = A->world_model();
        c.has_extent = true;
        if (key != c.key) {
            c.key = key;
            const density_volume::Grid& g = A->host;
            const size_t n = (size_t)g.dim[0] * g.dim[1] * g.dim[2];
            md_temp_scope_t temp = md_temp_begin_in(state->allocator.frame);
            float* out = (float*)md_alloc(md_temp_allocator(temp), n * sizeof(float));
            c.covered = density_volume::resample(out, g, B->host, al);
            float max_abs = 0.0f;
            for (size_t i = 0; i < n; ++i) {
                out[i] = g.values[i] * sa - out[i] * sb;
                max_abs = MD_MAX(max_abs, fabsf(out[i]));
            }
            if (c.dvr.range_auto) c.take_range(-max_abs, max_abs);
            c.volume_model = world;
#if MD_ENABLE_GPU
            const int dim[3] = { (int)g.dim[2], (int)g.dim[1], (int)g.dim[0] };
            if (!gpu_volume_upload(gpu_volume_ensure(&c.volume_gpu), MD_GPU_FORMAT_R32_FLOAT, dim, out, world)) {
                MD_LOG_ERROR("Density Volume: the comparison (%d x %d x %d) could not be put on the GPU", dim[0], dim[1], dim[2]);
            }
#endif
            md_temp_end(temp);
        } else if (md_memcmp(&c.volume_model, &world, sizeof(world)) != 0) {
            c.volume_model = world;
#if MD_ENABLE_GPU
            if (c.volume_gpu) gpu_volume_place(c.volume_gpu, world);
#endif
        }
        if (c.relative_to_bulk && !rel) snprintf(c.msg, sizeof(c.msg), "Not both have a bulk density: compared as they are");
    }

    // ## The values a look draws: their range and histogram, for its transfer function

    // An R32F volume on the GPU (gpu_volume's range and histogram, as a representation's), or the field's channels mixed
    struct LookValues {
        uint32_t gpu = 0;
        bool     field = false;
        float    mix[4] = {};
    };

    LookValues look_values(const DensityDataset& d) const {
        LookValues v;
        if (d.channel >= 0 && field.volume_gpu) {
            v.field = true;
            v.mix[d.channel] = d.relative_to_bulk && d.volume_bulk > 0.0 ? (float)(1.0 / d.volume_bulk) : 1.0f;
        } else {
            v.gpu = d.volume_gpu;
        }
        return v;
    }

    LookValues look_values(const DensityComparison& c) const {
        LookValues v;
        if (c.mixed) {
            v.field = true;
            for (int k = 0; k < 4; ++k) v.mix[k] = c.mix[k];
        } else {
            v.gpu = c.volume_gpu;
        }
        return v;
    }

    // The range of its values: false when they are not there
    bool look_range(ApplicationState* state, DensityLook& L, const LookValues& v, float* lo, float* hi) {
#if MD_ENABLE_GPU
        if (v.gpu) return gpu_volume_value_range(v.gpu, lo, hi);
        if (!v.field || !field.field) return false;
        uint64_t key = md_hash64(&field.version, sizeof(field.version), 0x1a9e);
        key = md_hash64(v.mix, sizeof(v.mix), key) | 1;
        if (L.stats.key != key) {
            const float* rgba = field_host(state);
            if (!rgba) return false;
            const size_t n = (size_t)field.desc.dims[0] * field.desc.dims[1] * field.desc.dims[2];
            float a = FLT_MAX, b = -FLT_MAX;
            for (size_t i = 0; i < n; ++i) {
                const float* t = rgba + 4 * i;
                const float x = v.mix[0] * t[0] + v.mix[1] * t[1] + v.mix[2] * t[2] + v.mix[3] * t[3];
                a = MD_MIN(a, x);
                b = MD_MAX(b, x);
            }
            L.stats.lo = a;
            L.stats.hi = b;
            L.stats.key = key;
            L.stats.hist_key = 0;
        }
        *lo = L.stats.lo;
        *hi = L.stats.hi;
        return L.stats.lo <= L.stats.hi;
#else
        (void)state; (void)L; (void)v; (void)lo; (void)hi;
        return false;
#endif
    }

    // Its histogram over [lo, hi], DENSITY_TF_HIST_BINS bins: null when its values are not there
    const float* look_histogram(ApplicationState* state, DensityLook& L, const LookValues& v, float lo, float hi) {
#if MD_ENABLE_GPU
        if (!(hi > lo)) return nullptr;
        if (v.gpu) return gpu_volume_histogram(v.gpu, lo, hi, DENSITY_TF_HIST_BINS);
        float a, b;
        if (!look_range(state, L, v, &a, &b)) return nullptr;
        uint64_t key = md_hash64(&L.stats.key, sizeof(L.stats.key), 0x4157);
        key = md_hash64(&lo, sizeof(lo), key);
        key = md_hash64(&hi, sizeof(hi), key) | 1;
        if (L.stats.hist_key != key) {
            const float* rgba = field_host(state);
            if (!rgba) return nullptr;
            const size_t n = (size_t)field.desc.dims[0] * field.desc.dims[1] * field.desc.dims[2];
            for (int i = 0; i < DENSITY_TF_HIST_BINS; ++i) L.stats.counts[i] = 0.0f;
            const float scale = (float)DENSITY_TF_HIST_BINS / (hi - lo);
            for (size_t i = 0; i < n; ++i) {
                const float* t = rgba + 4 * i;
                const float x = (v.mix[0] * t[0] + v.mix[1] * t[1] + v.mix[2] * t[2] + v.mix[3] * t[3] - lo) * scale;
                if (x >= 0.0f && x < (float)DENSITY_TF_HIST_BINS) L.stats.counts[(int)x] += 1.0f;
            }
            L.stats.hist_key = key;
        }
        return L.stats.counts;
#else
        (void)state; (void)L; (void)v; (void)lo; (void)hi;
        return nullptr;
#endif
    }

    // The ranges to be taken from the values (new ones) taken, once they are there: a dataset's from values other than
    // those it had when what it shows changed; a comparison made on the CPU takes its own as it is made
    void update_ranges(ApplicationState* state) {
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            DensityDataset& d = datasets[i];
            if (!d.dvr.range_auto || !d.has_extent) continue;
            const uint64_t ver = d.values_version();
            if (!ver || ver == d.range_from) continue;
            float lo, hi;
            if (look_range(state, d, look_values(d), &lo, &hi)) d.take_range(lo, hi);
        }
        for (size_t i = 0; i < md_array_size(comparisons); ++i) {
            DensityComparison& c = comparisons[i];
            if (!c.dvr.range_auto || !c.mixed) continue;
            float lo, hi;
            if (look_range(state, c, look_values(c), &lo, &hi)) c.take_range(lo, hi);
        }
    }

    // A look's Rendering section, its transfer function's editor over the histogram of its values
    void draw_look_rendering(ApplicationState* state, DensityLook& L, const LookValues& v) {
        float lo = 0.0f, hi = 0.0f;
        const bool have = L.dvr.enabled && look_range(state, L, v, &lo, &hi);
        const float* counts = have ? look_histogram(state, L, v, (float)L.dvr.view.x_min, (float)L.dvr.view.x_max) : nullptr;
        TransferFunctionHistogram hist = {};
        if (counts) {
            hist.counts = counts;
            hist.bins = DENSITY_TF_HIST_BINS;
            hist.lo = (float)L.dvr.view.x_min;
            hist.hi = (float)L.dvr.view.x_max;
        }
        L.draw_section_rendering(counts ? &hist : nullptr, have ? lo : 0.0f, have ? hi : 0.0f);
    }

    // ## Cuts

    // A look's frame (to the window's space: local_to_world) and its box in it (its texture space to that frame): a
    // dataset's own, before its base; a comparison's dataset A's. False when it has none yet.
    bool look_frame(const DensityDataset& d, md_float4x4_t* local_to_world, md_float4x4_t* box_to_local) const {
        if (!d.has_extent) return false;
        *local_to_world = d.base;
        *box_to_local = d.model_mat;
        return true;
    }
    bool look_frame(const DensityComparison& c, md_float4x4_t* local_to_world, md_float4x4_t* box_to_local) const {
        const DensityDataset* A = nullptr;
        for (size_t i = 0; i < md_array_size(datasets) && !A; ++i) if (datasets[i].id == c.a) A = &datasets[i];
        if (!A || !A->has_extent || !c.has_extent) return false;
        *local_to_world = A->base;
        *box_to_local = A->model_mat;
        return true;
    }

    static uint64_t cut_key(bool comparison, uint32_t id, int cut) {
        return ((uint64_t)(comparison ? 1 : 0) << 63) | ((uint64_t)id << 16) | (uint64_t)(uint16_t)cut;
    }

    // The look picked, its frame and box; null when there is none (or no frame yet)
    DensityLook* cut_sel_look(md_float4x4_t* local_to_world, md_float4x4_t* box_to_local) {
        if (cut_sel.cut < 0) return nullptr;
        if (cut_sel.comparison) {
            for (size_t i = 0; i < md_array_size(comparisons); ++i) {
                DensityComparison& c = comparisons[i];
                if (c.id == cut_sel.id) return c.visible && cut_sel.cut < c.cut_count && look_frame(c, local_to_world, box_to_local) ? &c : nullptr;
            }
            return nullptr;
        }
        DensityDataset* d = find_dataset(cut_sel.id);
        return d && d->visible && d->show_volume && cut_sel.cut < d->cut_count && look_frame(*d, local_to_world, box_to_local) ? d : nullptr;
    }

    // The Clipping section of a look: its cuts, each enabled or not, where it is across the box along its normal, turned
    // over, picked for the gizmo, removed; a cut more through the middle facing away from the view, or the box's six
    void draw_look_clipping(DensityLook& L, bool comparison, uint32_t id, bool has_frame, const md_float4x4_t& local_to_world, const md_float4x4_t& box_to_local) {
        if (!prop::section("Clipping", false)) return;
        prop::row("cuts", "Half spaces the volume is drawn in, the side the normal points to kept. Picked (its row's target, or a click "
                          "on its outline in the view), a cut is turned by the ring and slid by the arrow; with shift, it snaps to the box's "
                          "faces as it turns and to steps of 5% of the box as it slides. Delete removes the picked one.");
        ImGui::BeginDisabled(!has_frame || L.cut_count >= DENSITY_MAX_CUTS);
        if (ImGui::Button(ICON_FA_PLUS " cut")) {
            // through the middle of the box, facing away from the view: the half in front removed
            const md_float3_t fwd = md_quat_mul_float3(camera.orientation, md_float3_set(0, 0, -1));
            const md_float3_t mid = md_float4x4_mul_float3(local_to_world * box_to_local, md_float3_set(0.5f, 0.5f, 0.5f), 1.0f);
            const md_float4_t world = plane_vec4(plane_from_point_normal(mid, fwd));
            const md_float4_t local = density_volume::plane_transform(world, md_float4x4_inverse(local_to_world));
            if (L.add_cut(Plane{{local.x, local.y, local.z}, local.w})) {
                cut_sel.comparison = comparison;
                cut_sel.id = id;
                cut_sel.cut = L.cut_count - 1;
            }
        }
        ImGui::EndDisabled();
        ImGui::SetItemTooltip("A cut through the middle of the box, facing away from the view: the half in front is removed");
        ImGui::SameLine();
        ImGui::BeginDisabled(!has_frame || L.cut_count + 6 > DENSITY_MAX_CUTS);
        if (ImGui::Button(ICON_FA_PLUS " box")) L.add_box(box_to_local);
        ImGui::EndDisabled();
        ImGui::SetItemTooltip("The box's six sides as cuts, facing in, to be slid in from each side (at most %d cuts)", DENSITY_MAX_CUTS);
        ImGui::SameLine();
        ImGui::ColorEdit4("##cut_color", L.cut_color.elem, ImGuiColorEditFlags_NoInputs | ImGuiColorEditFlags_NoLabel | ImGuiColorEditFlags_NoAlpha);
        ImGui::SetItemTooltip("The colour of the cuts' outlines in the view");
        if (L.clip_pending) prop::hint("The workspace's clip box becomes cuts once the volume is there");
        int remove = -1;
        const float btn = ImGui::GetFrameHeight();
        for (int k = 0; k < L.cut_count; ++k) {
            DensityLook::Cut& cut = L.cuts[k];
            ImGui::PushID(k);
            char label[32];
            snprintf(label, sizeof(label), "cut %d", k + 1);
            prop::row(label);
            ImGui::Checkbox("##enabled", &cut.enabled);
            ImGui::SetItemTooltip("Whether it cuts");
            ImGui::SameLine(0, ImGui::GetStyle().ItemInnerSpacing.x);
            const bool picked = cut_sel.comparison == comparison && cut_sel.id == id && cut_sel.cut == k;
            if (picked) ImGui::PushStyleColor(ImGuiCol_Button, ImGui::GetStyleColorVec4(ImGuiCol_ButtonActive));
            if (ImGui::Button(ICON_FA_CROSSHAIRS, ImVec2(btn, btn))) {
                if (picked) {
                    cut_sel.cut = -1;
                } else {
                    cut_sel.comparison = comparison;
                    cut_sel.id = id;
                    cut_sel.cut = k;
                }
                cut_drag.part = PlaneGizmoPart_None;
            }
            if (picked) ImGui::PopStyleColor();
            ImGui::SetItemTooltip(picked ? "Let go of it" : "Pick it for the gizmo in the view");
            ImGui::SameLine(0, ImGui::GetStyle().ItemInnerSpacing.x);
            if (ImGui::Button(ICON_FA_RIGHT_LEFT, ImVec2(btn, btn))) plane_flip(&cut.plane);
            ImGui::SetItemTooltip("Turn it over: the other side kept");
            ImGui::SameLine(0, ImGui::GetStyle().ItemInnerSpacing.x);
            if (ImGui::DeleteButton(ICON_FA_XMARK, ImVec2(btn, btn))) remove = k;
            ImGui::SetItemTooltip("Remove it");
            ImGui::SameLine(0, ImGui::GetStyle().ItemInnerSpacing.x);
            // where it is across the box along its normal, as the gizmo snaps it
            float f = has_frame ? plane_box_fraction(cut.plane, box_to_local) : NAN;
            ImGui::SetNextItemWidth(-FLT_MIN);
            ImGui::BeginDisabled(f != f);
            float pct = f == f ? 100.0f * f : 0.0f;
            if (ImGui::SliderFloat("##at", &pct, 0.0f, 100.0f, "%.0f%%") && f == f) {
                cut.plane = plane_at_box_fraction(cut.plane.normal, pct / 100.0f, box_to_local);
            }
            ImGui::EndDisabled();
            ImGui::SetItemTooltip("Where it is across the box along its normal: 0%% where it meets the box's first corner, 100%% its last");
            ImGui::PopID();
        }
        if (remove >= 0) remove_look_cut(L, comparison, id, remove);
        prop::section_end();
    }

    // A look's cut removed, the pick and the gizmo's drag and anchor kept on the cuts they were on
    void remove_look_cut(DensityLook& L, bool comparison, uint32_t id, int k) {
        L.remove_cut(k);
        if (cut_sel.comparison == comparison && cut_sel.id == id) {
            if (cut_sel.cut == k) cut_sel.cut = -1;
            else if (cut_sel.cut > k) cut_sel.cut -= 1;
        }
        cut_drag.part = PlaneGizmoPart_None;
        cut_anchor.key = 0;
    }

    // A look's cuts' outlines where they cut its box, in the window's space: into the scene's edges, but the picked one's
    // (drawn over the view by draw_cuts_gizmo)
    void look_cut_edges(md_array(PanelEdge)* edges, const DensityLook& L, bool comparison, uint32_t id, const md_float4x4_t& local_to_world,
                        const md_float4x4_t& box_to_local, md_allocator_i* alloc) const {
        const md_float4x4_t box = local_to_world * box_to_local;
        for (int k = 0; k < L.cut_count; ++k) {
            if (cut_sel.comparison == comparison && cut_sel.id == id && cut_sel.cut == k) continue;
            const md_float4_t w = density_volume::plane_transform(plane_vec4(L.cuts[k].plane), local_to_world);
            md_float3_t poly[6];
            const int n = plane_box_polygon(poly, Plane{{w.x, w.y, w.z}, w.w}, box);
            md_float4_t col = L.cut_color;
            if (!L.cuts[k].enabled) {
                // a cut that does not cut: greyed
                for (int c = 0; c < 3; ++c) col.elem[c] = 0.35f * col.elem[c] + 0.65f * 0.55f;
            }
            for (int q = 0; q < n; ++q) {
                PanelEdge e;
                e.p0 = poly[q];
                e.p1 = poly[(q + 1) % n];
                e.color = col;
                md_array_push(*edges, e, alloc);
            }
        }
    }

    // Over the view: the picked cut's outline and its gizmo, the picking of a cut by a click on its outline, Delete.
    // True when the mouse is the cuts' this frame (the view then neither turns nor picks with it).
    bool draw_cuts_gizmo(const PlaneGizmoCamera& cam, bool window_hovered, bool window_focused) {
        ImDrawList* dl = ImGui::GetWindowDrawList();
        const ImGuiIO& io = ImGui::GetIO();
        const bool dragging = plane_gizmo_dragging(cut_drag);
        const bool mouse_taken = ImGui::GetActiveID() != 0 && !dragging;
        const md_float2_t mouse = md_float2_set(ImGui::GetMousePos().x, ImGui::GetMousePos().y);
        const bool in_canvas = mouse.x >= cam.canvas_min.x && mouse.y >= cam.canvas_min.y && mouse.x < cam.canvas_min.x + cam.canvas_size.x &&
                               mouse.y < cam.canvas_min.y + cam.canvas_size.y;
        const bool mouse_free = window_hovered && in_canvas && !mouse_taken;

        md_float4x4_t sel_l2w, sel_b2l;
        DensityLook* sel = cut_sel_look(&sel_l2w, &sel_b2l);
        if (!sel) {
            cut_sel.cut = -1;
            if (dragging) cut_drag.part = PlaneGizmoPart_None;
        }
        // Delete (backspace, as macOS calls it) removes the picked cut, the window focused and no text being typed
        if (sel && window_focused && !dragging && !io.WantTextInput && ImGui::GetActiveID() == 0 &&
            (ImGui::IsKeyPressed(ImGuiKey_Delete, false) || ImGui::IsKeyPressed(ImGuiKey_Backspace, false))) {
            remove_look_cut(*sel, cut_sel.comparison, cut_sel.id, cut_sel.cut);
            sel = nullptr;
        }

        // The outlines on the screen, and the one the mouse is on
        bool hover_cmp = false;
        uint32_t hover_id = 0;
        int hover_cut = -1;
        float hover_dist = 6.0f;
        auto outlines = [&](const DensityLook& L, bool comparison, uint32_t id, const md_float4x4_t& l2w, const md_float4x4_t& b2l) {
            const md_float4x4_t box = l2w * b2l;
            for (int k = 0; k < L.cut_count; ++k) {
                const md_float4_t w = density_volume::plane_transform(plane_vec4(L.cuts[k].plane), l2w);
                md_float3_t poly[6];
                const int n = plane_box_polygon(poly, Plane{{w.x, w.y, w.z}, w.w}, box);
                md_float2_t sp[6];
                bool all = n > 0;
                for (int q = 0; q < n && all; ++q) all = plane_gizmo_project(&sp[q], cam, poly[q]);
                if (!all) continue;
                const bool picked = cut_sel.comparison == comparison && cut_sel.id == id && cut_sel.cut == k;
                if (picked) {
                    // a light line on a dark halo, over the view
                    for (int q = 0; q < n; ++q) dl->AddLine(ImVec2(sp[q].x, sp[q].y), ImVec2(sp[(q + 1) % n].x, sp[(q + 1) % n].y), IM_COL32(0, 0, 0, 110), 4.0f);
                    for (int q = 0; q < n; ++q) dl->AddLine(ImVec2(sp[q].x, sp[q].y), ImVec2(sp[(q + 1) % n].x, sp[(q + 1) % n].y), IM_COL32(255, 200, 40, 255), 2.0f);
                }
                for (int q = 0; q < n; ++q) {
                    const float d = plane_gizmo_segment_distance(mouse, sp[q], sp[(q + 1) % n]);
                    if (d < hover_dist) {
                        hover_dist = d;
                        hover_cmp = comparison;
                        hover_id = id;
                        hover_cut = k;
                    }
                }
            }
        };
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            const DensityDataset& d = datasets[i];
            md_float4x4_t l, b;
            if (d.visible && d.show_volume && d.cut_count && look_frame(d, &l, &b)) outlines(d, false, d.id, l, b);
        }
        for (size_t i = 0; i < md_array_size(comparisons); ++i) {
            const DensityComparison& c = comparisons[i];
            md_float4x4_t l, b;
            if (c.visible && c.cut_count && look_frame(c, &l, &b)) outlines(c, true, c.id, l, b);
        }

        // The gizmo on the picked one, at the middle of where it cuts the box (or where its last drag left it)
        bool capture = false;
        if (sel) {
            DensityLook::Cut& cut = sel->cuts[cut_sel.cut];
            const md_float4x4_t box = sel_l2w * sel_b2l;
            const md_float4_t w = density_volume::plane_transform(plane_vec4(cut.plane), sel_l2w);
            Plane plane = Plane{{w.x, w.y, w.z}, w.w};
            md_float3_t poly[6];
            const int n = plane_box_polygon(poly, plane, box);
            const uint64_t key = cut_key(cut_sel.comparison, cut_sel.id, cut_sel.cut);
            if (n > 0 || plane_gizmo_dragging(cut_drag, key)) {
                md_float3_t anchor = md_float3_zero();
                for (int q = 0; q < n; ++q) anchor = md_float3_add(anchor, poly[q]);
                if (n > 0) anchor = md_float3_mul1(anchor, 1.0f / (float)n);
                if (cut_anchor.key == key) {
                    const md_float3_t p = plane_project(plane, cut_anchor.point);
                    const md_float3_t u = md_float4x4_mul_float3(md_float4x4_inverse(box), p, 1.0f);
                    if (u.x >= 0.0f && u.x <= 1.0f && u.y >= 0.0f && u.y <= 1.0f && u.z >= 0.0f && u.z <= 1.0f) anchor = p;
                }
                PlaneGizmoSnap snap;
                snap.box_to_world = box;
                const PlaneGizmoResult r = plane_gizmo(&cut_drag, key, cam, &plane, nullptr, anchor, snap, mouse_free);
                if (r.moved) {
                    const md_float4_t l = density_volume::plane_transform(plane_vec4(plane), md_float4x4_inverse(sel_l2w));
                    cut.plane = Plane{{l.x, l.y, l.z}, l.w};
                }
                if (r.released) {
                    cut_anchor.key = key;
                    cut_anchor.point = r.anchor;
                }
                capture = r.capture;
            }
        }

        // A click on an outline picks its cut
        if (!capture && mouse_free && hover_cut >= 0) {
            ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
            if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
                cut_sel.comparison = hover_cmp;
                cut_sel.id = hover_id;
                cut_sel.cut = hover_cut;
                cut_drag.part = PlaneGizmoPart_None;
                capture = true;
            }
        }
        return capture;
    }

    // ## The field of the point clouds

    void field_free() {
#if MD_ENABLE_GPU
        if (field.volume_gpu) gpu_volume_set_borrowed(field.volume_gpu, nullptr, field.model, md_gpu_sync_none());
        gpu_volume_destroy(&field.volume_gpu);
        if (field.field) md_point_cloud_field_destroy(field.field);
        field.field = nullptr;
#endif
        field.desc = {};
        field.used = 0;
        md_array_free(field.host, md_get_heap_allocator());
        field.host = nullptr;
        field.host_version = 0;
    }

    // The field, read back once a version: RGBA, x fastest; null when it cannot be
    const float* field_host(ApplicationState* state) {
#if MD_ENABLE_GPU
        if (!field.field) return nullptr;
        if (field.host && field.host_version == field.version) return field.host;
        md_gpu_stream_t s = state->app.gpu.stream;
        if (!s) return nullptr;
        // its channels as deposited, in 32-bit floats, whatever its texture's format
        const size_t n = (size_t)field.desc.dims[0] * field.desc.dims[1] * field.desc.dims[2] * 4;
        md_array_resize(field.host, n, md_get_heap_allocator());
        if (!md_point_cloud_field_read(field.field, s, field.host)) return nullptr;
        field.host_version = field.version;
        return field.host;
#else
        (void)state;
        return nullptr;
#endif
    }

    // The most a dataset's channel holds, read back once a deposit (NAN when it cannot be)
    float channel_max(ApplicationState* state, DensityDataset& d) {
        if (d.channel < 0) return NAN;
        if (d.channel_max_key == d.deposit_key) return d.channel_max;
        const float* rgba = field_host(state);
        if (!rgba) return NAN;
        const size_t n = (size_t)field.desc.dims[0] * field.desc.dims[1] * field.desc.dims[2];
        float m = 0.0f;
        for (size_t i = 0; i < n; ++i) m = MD_MAX(m, rgba[4 * i + d.channel]);
        d.channel_max = m;
        d.channel_max_key = d.deposit_key;
        return m;
    }

    // The field's grid (density_volume::Grid, values one channel's), as a comparison reads a volume
    density_volume::Grid field_grid(const float* values) const {
        density_volume::Grid g;
        g.dim[0] = field.desc.dims[2];
        g.dim[1] = field.desc.dims[1];
        g.dim[2] = field.desc.dims[0];
        g.origin = field.desc.origin;
        g.basis[0] = md_float3_t{0, 0, field.desc.voxel};
        g.basis[1] = md_float3_t{0, field.desc.voxel, 0};
        g.basis[2] = md_float3_t{field.desc.voxel, 0, 0};
        g.values = values;
        return g;
    }

    // The datasets of clouds a channel each, the field laid over them, what changed deposited again; and of those a
    // comparison with a volume outside the field reads, their channel read back onto their own grid
    void update_field(ApplicationState* state) {
#if MD_ENABLE_GPU
        md_gpu_stream_t stream = state->app.gpu.stream;
        field.msg[0] = '\0';
        // The datasets in it, in order, and the box and voxel they want
        md_float3_t lo = {}, hi = {};
        double voxel = 0.0;
        int count = 0;
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            DensityDataset& d = datasets[i];
            md_float3_t a, b;
            d.field_status = "";
            if (!d.on_field) { d.channel = -1; continue; }
            if (!d.points_gpu)               d.field_status = "Its points could not be put on the GPU (see the log)";
            else if (!d.world_bounds(&a, &b)) d.field_status = "Where its voxels are is not known yet";
            else if (count >= 4)             d.field_status = "More than 4 point clouds: it has no channel";
            if (d.field_status[0]) {
                d.channel = -1;
                continue;
            }
            d.channel = count++;
            lo = d.channel ? md_float3_min(lo, a) : a;
            hi = d.channel ? md_float3_max(hi, b) : b;
            const double sg = d.min_sigma();
            const double v = sg > 0.0 ? sg / 3.0 : MD_MIN(d.voxel_spacing.x, MD_MIN(d.voxel_spacing.y, d.voxel_spacing.z));
            if (v > 0.0) voxel = voxel > 0.0 ? MD_MIN(voxel, v) : v;
        }
        if (count == 0 || !(voxel > 0.0) || !stream) {
            if (field.field) field_free();
            return;
        }
        const md_float3_t ext = hi - lo;
        const double vol = MD_MAX((double)ext.x, 1e-3) * MD_MAX((double)ext.y, 1e-3) * MD_MAX((double)ext.z, 1e-3);
        voxel = MD_MAX(voxel, cbrt(vol / (double)DENSITY_FIELD_MAX_VOXELS));
        // In steps of an eighth of an octave, so that one dragged does not make another every frame
        voxel = exp2(ceil(log2(voxel) * 8.0) / 8.0);
        const float vx = (float)voxel, step = 16.0f * vx;
        md_point_cloud_field_desc_t want = {};
        want.voxel = vx;
        // Sampled in 16-bit floats: half the bytes, at the filtering rate of half floats, as precise as densities need
        // (its values, which the histograms read, kept in 32 bits)
        want.format = MD_GPU_FORMAT_RGBA16_FLOAT;
        want.origin = md_float3_t{floorf(lo.x / step) * step, floorf(lo.y / step) * step, floorf(lo.z / step) * step};
        for (int k = 0; k < 3; ++k) {
            const float top = ceilf(hi.elem[k] / step) * step;
            want.dims[k] = (uint32_t)MD_MAX(lroundf((top - want.origin.elem[k]) / vx), 16l);
        }
        // Kept while it holds what it must, at the same voxel, and is not more than twice what it needs
        const md_point_cloud_field_desc_t& cur = field.desc;
        bool keep = field.field && cur.voxel == want.voxel;
        const double n_cur = (double)cur.dims[0] * cur.dims[1] * cur.dims[2];
        const double n_want = (double)want.dims[0] * want.dims[1] * want.dims[2];
        for (int k = 0; k < 3 && keep; ++k) {
            keep = cur.origin.elem[k] <= lo.elem[k] && cur.origin.elem[k] + cur.dims[k] * cur.voxel >= hi.elem[k];
        }
        keep = keep && n_cur <= 2.0 * n_want;
        if (!keep) {
            if (field.field) md_point_cloud_field_destroy(field.field);
            field.field = md_point_cloud_field_create(stream, &want);
            field.generation += 1;
            field.used = 0;
            if (!field.field) {
                snprintf(field.msg, sizeof(field.msg), "The field of %u x %u x %u voxels could not be made", want.dims[0], want.dims[1], want.dims[2]);
                field.desc = {};
                if (field.volume_gpu) gpu_volume_set_borrowed(field.volume_gpu, nullptr, field.model, md_gpu_sync_none());
                return;
            }
            MD_LOG_INFO("Density Volume: a field of %u x %u x %u voxels of %.3f \xc3\x85 for %d point cloud(s)", want.dims[0], want.dims[1],
                        want.dims[2], want.voxel, count);
            field.desc = want;
            field.model = md_float4x4_ident();
            for (int k = 0; k < 3; ++k) field.model.col[k].elem[k] = want.dims[k] * want.voxel;
            field.model.col[3] = md_float4_from_float3(want.origin, 1.0f);
        }

        // Each channel deposited again when anything it is made of changed
        bool wrote = !keep;
        uint32_t used = 0;
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            DensityDataset& d = datasets[i];
            if (d.channel < 0) continue;
            used |= 1u << d.channel;
            uint64_t key = md_hash64(&field.generation, sizeof(field.generation), 0xf1e1d);
            key = md_hash64(&d.points_gpu, sizeof(d.points_gpu), key);
            key = md_hash64(&d.points_version, sizeof(d.points_version), key);
            key = md_hash64(&d.channel, sizeof(d.channel), key);
            key = md_hash64(&d.frame_beg, sizeof(d.frame_beg), key);
            key = md_hash64(&d.frame_end, sizeof(d.frame_end), key);
            key = md_hash64(&d.base, sizeof(d.base), key);
            key = md_hash64(&d.sigma, sizeof(d.sigma), key);
            key |= 1;
            if (key == d.deposit_key) continue;
            md_point_cloud_deposit_desc_t dd = {};
            dd.points = d.points_gpu;
            dd.channel = (uint32_t)d.channel;
            dd.frame_beg = d.frame_beg;
            dd.frame_end = d.frame_end;
            dd.transform = &d.base;
            dd.sigma_given = d.sigma > 0.0f;
            dd.sigma = d.sigma;
            if (!md_point_cloud_field_deposit(field.field, stream, &dd)) {
                md_point_cloud_field_clear(field.field, stream, (uint32_t)d.channel);
                snprintf(field.msg, sizeof(field.msg), "A cloud could not be deposited (see the log)");
            } else {
                const uint64_t np = d.cloud.offsets ? d.cloud.offsets[MD_MIN((int64_t)d.frame_end, d.cloud.num_frames)] - d.cloud.offsets[MD_MIN((int64_t)d.frame_beg, d.cloud.num_frames)] : 0;
                MD_LOG_INFO("Density Volume: %llu points of frames [%u, %u) deposited into channel %d (smoothing %s %.2f \xc3\x85)",
                            (unsigned long long)np, d.frame_beg, d.frame_end, d.channel, d.sigma > 0.0f ? "fixed" : "from", d.min_sigma());
            }
            d.deposit_key = key;
            wrote = true;
        }
        for (uint32_t c = 0; c < 4; ++c) {
            if ((field.used & ~used) & (1u << c)) {
                md_point_cloud_field_clear(field.field, stream, c);
                wrote = true;
            }
        }
        field.used = used;
        if (wrote) {
            field.version += 1;
            gpu_volume_set_borrowed(gpu_volume_ensure(&field.volume_gpu), md_point_cloud_field_texture(field.field), field.model,
                                    md_gpu_stream_record(stream));
        }

        // What a comparison with a volume outside the field reads of a dataset in it: its channel on its own grid
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            DensityDataset& d = datasets[i];
            if (!d.on_field) continue;
            bool wanted = false;
            for (size_t k = 0; k < md_array_size(comparisons) && !wanted; ++k) {
                const DensityComparison& c = comparisons[k];
                if (!c.visible || (c.a != d.id && c.b != d.id)) continue;
                const DensityDataset* o = find_dataset(c.a == d.id ? c.b : c.a);
                wanted = o && o != &d && o->channel < 0;
            }
            if (!wanted || d.channel < 0 || !d.has_extent) {
                d.host = {};
                d.host_bulk = NAN;
                d.host_version = 0;
                continue;
            }
            if (d.host_values_key != d.deposit_key) {
                const float* rgba = field_host(state);
                if (!rgba) continue;
                const size_t nf = (size_t)field.desc.dims[0] * field.desc.dims[1] * field.desc.dims[2];
                const size_t nd = (size_t)d.vol_dim[0] * d.vol_dim[1] * d.vol_dim[2];
                md_temp_scope_t temp = md_temp_begin_in(state->allocator.frame);
                float* ch = (float*)md_alloc(md_temp_allocator(temp), nf * sizeof(float));
                for (size_t v = 0; v < nf; ++v) ch[v] = rgba[4 * v + d.channel];
                md_array_resize(d.host_values, nd, md_get_heap_allocator());
                // At the centres of its own voxels, in the window's space
                const density_volume::Grid to = grid_of(d.world_model(), d.vol_dim, d.host_values);
                density_volume::resample(d.host_values, to, field_grid(ch), density_volume::Alignment{});
                md_temp_end(temp);
                d.host_values_key = d.deposit_key;
            }
            d.host = grid_of(d.model_mat, d.vol_dim, d.host_values);
            d.host_bulk = d.volume_bulk;
            uint64_t h = md_hash64(&d.host_values_key, sizeof(uint64_t), 0x40c7);
            h = md_hash64(&d.model_mat, sizeof(d.model_mat), h);
            d.host_version = h | 1;
        }
#else
        (void)state;
#endif
    }

    void remove_all_datasets() {
        remove_all_comparisons();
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
        d->source = DensityDataset::Source_Script;
    }

    // ## Workspace: which datasets, and how the window shows them

    static constexpr const char* const legend_mode_names[]  = { "Opaque", "Transparent", "Split" };

    void reset_workspace_settings() {
        remove_all_datasets();
        legend.enabled = true;
        legend.checkerboard = true;
        legend.colormap_mode = LegendColorMapMode_Split;
        resolution_scale = 2.0f;
        volume_steps = 0.5f;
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
        viamd::write_flt(s, p("VolumeSteps"), volume_steps);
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
        viamd::get(e, p("VolumeSteps"), volume_steps);
        volume_steps = MD_CLAMP(volume_steps, 0.1f, 4.0f);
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

    int dataset_index(uint32_t did) const {
        for (size_t i = 0; i < md_array_size(datasets); ++i) if (datasets[i].id == did) return (int)i;
        return -1;
    }

    void serialize(viamd::serialization_state_t& state) {
        viamd::write_section_header(state, MD_STR_LIT("DensityVolume"));
        write_settings(state);
        // Each dataset in a section of its own after this one, its representations after it
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            datasets[i].serialize(state);
        }
        // Then each comparison, naming the two by where they are among them
        for (size_t i = 0; i < md_array_size(comparisons); ++i) {
            const DensityComparison& c = comparisons[i];
            viamd::write_section_header(state, MD_STR_LIT("DensityVolumeComparison"));
            viamd::PathPrefix p;
            viamd::write_int(state, p("A"), dataset_index(c.a));
            viamd::write_int(state, p("B"), dataset_index(c.b));
            viamd::write_bool(state, p("Visible"), c.visible);
            viamd::write_bool(state, p("RelativeToBulk"), c.relative_to_bulk);
            c.write_look(state, p);
        }
    }

    void deserialize_comparison(viamd::deserialization_state_t& state) {
        md_temp_scope_t temp = md_temp_begin();
        MD_DEFER { md_temp_end(temp); };
        viamd::Entries e = viamd::read_entries(state, md_temp_allocator(temp));
        DensityComparison* c = add_comparison();
        if (c) {
            viamd::PathPrefix p;
            int ia = -1, ib = -1;
            viamd::get(e, p("A"), ia);
            viamd::get(e, p("B"), ib);
            c->a = ia >= 0 && (size_t)ia < md_array_size(datasets) ? datasets[ia].id : 0;
            c->b = ib >= 0 && (size_t)ib < md_array_size(datasets) ? datasets[ib].id : 0;
            viamd::get(e, p("Visible"), c->visible);
            viamd::get(e, p("RelativeToBulk"), c->relative_to_bulk);
            c->read_look(e, p);
            c->dvr.range_auto = false;
        }
        viamd::entries_unread(e, MD_STR_LIT("DensityVolumeComparison"));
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

    void deserialize_group(viamd::deserialization_state_t& state) {
        if (reading < 0 || (size_t)reading >= md_array_size(datasets)) return;
        datasets[reading].deserialize_group(state);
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
#if MD_ENABLE_GPU
        const bool on_gpu = state->app.gpu.stream != nullptr;
#else
        const bool on_gpu = false;
#endif
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            DensityDataset& d = datasets[i];
            d.app = state;
            d.update(state, frame_changed, program_changed, on_gpu);
            wants_view |= d.wants_view;
        }
        update_field(state);
        for (size_t i = 0; i < md_array_size(comparisons); ++i) {
            update_comparison(state, comparisons[i]);
        }
        update_ranges(state);
        // The clip boxes of an old workspace made cuts, once their boxes are known
        for (size_t i = 0; i < md_array_size(datasets); ++i) {
            md_float4x4_t l, b;
            if (datasets[i].clip_pending && look_frame(datasets[i], &l, &b)) datasets[i].convert_clip(b);
        }
        for (size_t i = 0; i < md_array_size(comparisons); ++i) {
            md_float4x4_t l, b;
            if (comparisons[i].clip_pending && look_frame(comparisons[i], &l, &b)) comparisons[i].convert_clip(b);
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

    // How the volumes are drawn: their quality against their cost
    void draw_section_quality() {
        if (!prop::section("Quality", false)) return;
        prop::row("steps per voxel", "The steps along a ray through a volume, per voxel of its field: fewer are faster, and noisier while "
                                     "the view moves (each step is jittered, the jitter another each frame, so a still view averages "
                                     "the noise out). The field of the point clouds has voxels a third of the narrowest smoothing.");
        ImGui::SliderFloat("##volume_steps", &volume_steps, 0.1f, 4.0f, "%.2f", ImGuiSliderFlags_Logarithmic);
        volume_steps = MD_CLAMP(volume_steps, 0.1f, 4.0f);
        prop::section_end();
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

    // ## The scene: each dataset, its volume, and its reference structures with their representations

    // What a dataset is called: the volume it shows
    static void dataset_label(char* buf, size_t cap, ApplicationState* state, const DensityDataset& d) {
        if (d.source == DensityDataset::Source_Cube) snprintf(buf, cap, "%s", d.cube.path[0] ? d.cube_name() : "(no cube file)");
        else if (d.selected()) series_label(buf, cap, state, d.volume_key);
        else snprintf(buf, cap, "(no volume)");
    }

    // Where a dataset is turned about by its placement: the centre of its volume's box, in its own frame
    static md_float3_t dataset_pivot(const DensityDataset& d) {
        if (!d.has_extent) return md_float3_t{0, 0, 0};
        return md_float4x4_mul_float3(d.model_mat, md_float3_t{0.5f, 0.5f, 0.5f}, 1.0f);
    }

    // The placement as an offset and turns about x, y and z (degrees, applied in that order) about the pivot, and back
    static void placement_decompose(md_float3_t* offset, md_float3_t* degrees, const md_float4x4_t& M, md_float3_t pivot) {
        // R(i, j) is M.elem[j][i]: column major
        const float r20 = M.elem[0][2], r21 = M.elem[1][2], r22 = M.elem[2][2], r10 = M.elem[0][1], r00 = M.elem[0][0];
        const float to_deg = 180.0f / 3.14159265f;
        // + 0: no -0 shown
        degrees->x = atan2f(r21, r22) * to_deg + 0.0f;
        degrees->y = asinf(MD_CLAMP(-r20, -1.0f, 1.0f)) * to_deg + 0.0f;
        degrees->z = atan2f(r10, r00) * to_deg + 0.0f;
        // M p = R (p - c) + c + offset: the translation of M is c + offset - R c
        const md_float3_t Rc = md_float4x4_mul_float3(M, pivot, 0.0f);
        const md_float3_t t  = md_float3_t{M.elem[3][0], M.elem[3][1], M.elem[3][2]};
        *offset = md_float3_add(md_float3_sub(t, pivot), Rc);
    }

    static md_float4x4_t placement_compose(md_float3_t offset, md_float3_t degrees, md_float3_t pivot) {
        const float to_rad = 3.14159265f / 180.0f;
        const md_quat_t q = md_quat_mul(md_quat_axis_angle(md_float3_t{0, 0, 1}, degrees.z * to_rad),
                            md_quat_mul(md_quat_axis_angle(md_float3_t{0, 1, 0}, degrees.y * to_rad),
                                        md_quat_axis_angle(md_float3_t{1, 0, 0}, degrees.x * to_rad)));
        const md_float4x4_t R = md_float4x4_from_quat(q);
        return md_float4x4_mul(md_float4x4_translate_float3(md_float3_add(pivot, offset)), md_float4x4_mul(R, md_float4x4_translate_float3(md_float3_mul1(pivot, -1.0f))));
    }

    // The first reference structure of a dataset at the frame shown, where M puts it: the atoms the filter picks of it (all
    // of it when it is empty), and the positions of every atom of the system, those of the structure moved by M
    bool fit_structure(ApplicationState* state, const DensityDataset& d, AtomFilter& filter, const md_float4x4_t& M,
                       density_volume::Structure* out, md_allocator_i* alloc, char* err, size_t cap) {
        if (d.source == DensityDataset::Source_Cube) {
            // Its atoms, all of them: a system of their own, which no filter of the script is evaluated in
            if (!d.cube.has_sys) {
                snprintf(err, cap, "%s has no atoms to fit by", d.cube.path[0] ? d.cube_name() : "The cube dataset");
                return false;
            }
            const size_t n = md_system_atom_count(&d.cube.sys);
            const md_float3_t* src = (const md_float3_t*)d.cube.state.xyz;
            md_float3_t* xyz = (md_float3_t*)md_alloc(alloc, n * sizeof(md_float3_t));
            int32_t* atoms = (int32_t*)md_alloc(alloc, n * sizeof(int32_t));
            for (size_t i = 0; i < n; ++i) {
                atoms[i] = (int32_t)i;
                xyz[i] = md_float4x4_mul_float3(M, src[i], 1.0f);
            }
            *out = density_volume::Structure{&d.cube.sys, atoms, n, xyz};
            return true;
        }
        if (md_array_size(d.structures) == 0 || md_array_size(d.structure_mats) == 0) {
            char label[96];
            dataset_label(label, sizeof(label), state, d);
            snprintf(err, cap, "%s has no reference structure to fit by", label);
            return false;
        }
        const size_t n = md_system_atom_count(&state->mold.sys);
        const md_float3_t* src = (const md_float3_t*)state->mold.state.xyz;
        if (!src || n == 0) {
            snprintf(err, cap, "no coordinates");
            return false;
        }
        md_bitset_t picked = d.structures[0];
        if (!filter_is_all(filter.text)) {
            script::FilterCtx ctx = filter_context(state);
            ctx.atoms = &d.structures[0];
            md_bitset_t res = md_bitset_empty_set();
            if (!filter_evaluate(&filter, &res, state->script.language, ctx, alloc)) {
                snprintf(err, cap, "%s", filter.result.error);
                return false;
            }
            picked = res;
        }
        const md_float4x4_t W = M * d.structure_mats[0];
        md_float3_t* xyz = (md_float3_t*)md_alloc(alloc, n * sizeof(md_float3_t));
        md_memcpy(xyz, src, n * sizeof(md_float3_t));
        md_array(int32_t) atoms = nullptr;
        md_bitset_iter_t it = md_bitset_iter(picked);
        while (md_bitset_iter_next(&it)) {
            md_array_push(atoms, (int32_t)it.idx, alloc);
            xyz[it.idx] = md_float4x4_mul_float3(W, src[it.idx], 1.0f);
        }
        *out = density_volume::Structure{&state->mold.sys, atoms, md_array_size(atoms), xyz};
        return true;
    }

    // Superimposes d onto the dataset it is to be fitted onto: its base becomes what puts its first reference structure on
    // the other's, where the other is, by the atoms its fit filter picks of each (Kabsch by mass)
    void fit(ApplicationState* state, DensityDataset& d) {
        d.fit_failed = true;
        d.fit_msg[0] = '\0';
        const DensityDataset* onto = nullptr;
        for (size_t i = 0; i < md_array_size(datasets); ++i) if (datasets[i].id == d.fit_onto && &datasets[i] != &d) onto = &datasets[i];
        if (!onto) {
            snprintf(d.fit_msg, sizeof(d.fit_msg), "No dataset to superimpose it onto");
            return;
        }
        md_temp_scope_t temp = md_temp_begin();
        md_allocator_i* ta = md_temp_allocator(temp);
        density_volume::Structure a, b;
        density_volume::Alignment al;
        if (fit_structure(state, *onto, d.fit_filter, onto->base, &a, ta, d.fit_msg, sizeof(d.fit_msg)) &&
            fit_structure(state, d, d.fit_filter, md_float4x4_ident(), &b, ta, d.fit_msg, sizeof(d.fit_msg)) &&
            density_volume::superpose(&al, a, b, d.fit_msg, sizeof(d.fit_msg))) {
            md_float4x4_t B = md_float4x4_from_float3x3(al.R);
            B.col[3] = md_float4_from_float3(al.t, 1.0f);
            d.base = B;
            d.fit_failed = false;
            snprintf(d.fit_msg, sizeof(d.fit_msg), "Fitted by %zu heavy atoms (of %zu and %zu), %.2f \xC3\x85 apart%s",
                     al.matched, al.other_heavy, al.this_heavy, al.rmsd, al.incomplete ? "; the search gave up" : "");
        }
        md_temp_end(temp);
    }

    // Where the dataset is in the window's space: moved and turned by hand, or superimposed on another
    void draw_placement(ApplicationState* state, DensityDataset& d) {
        const md_float3_t pivot = dataset_pivot(d);
        md_float3_t offset, degrees;
        placement_decompose(&offset, &degrees, d.base, pivot);
        bool changed = false;
        prop::row("offset (\xC3\x85)", "Where it is moved to, from where its volume and structures are");
        changed |= ImGui::DragFloat3("##offset", offset.elem, 0.1f, 0.0f, 0.0f, "%.2f");
        prop::row("turn (deg)", "Turned about x, then y, then z, about the centre of its volume");
        changed |= ImGui::DragFloat3("##turn", degrees.elem, 0.5f, -180.0f, 180.0f, "%.1f");
        if (changed) d.base = placement_compose(offset, degrees, pivot);

        // Onto another: the combo, the atoms it fits by, and the button
        const size_t count = md_array_size(datasets);
        prop::row("superimpose onto", "Another dataset: its first reference structure and this one's put on each other, by the atoms 'by' picks of each.\n"
                                      "Copies of a molecule pair in order; others by what they have in common.");
        char preview[96] = "none";
        for (size_t i = 0; i < count; ++i) if (datasets[i].id == d.fit_onto && &datasets[i] != &d) dataset_label(preview, sizeof(preview), state, datasets[i]);
        if (ImGui::BeginCombo("##onto", preview)) {
            for (size_t i = 0; i < count; ++i) {
                if (&datasets[i] == &d) continue;
                char label[112];
                dataset_label(label, sizeof(label), state, datasets[i]);
                ImGui::PushID((int)datasets[i].id);
                if (ImGui::Selectable(label, datasets[i].id == d.fit_onto)) d.fit_onto = datasets[i].id;
                ImGui::PopID();
            }
            if (count < 2) ImGui::TextDisabled("Add another dataset to superimpose onto");
            ImGui::EndCombo();
        }
        prop::row("by", "The atoms of each first reference structure it is fitted by, within the structure: all of it when empty.\n"
                        "Of a cube's dataset, all of its atoms, paired with the other's by what they have in common.");
        script::FilterCtx ctx = filter_context(state);
        if (md_array_size(d.structures) > 0) ctx.atoms = &d.structures[0];
        filter_input("##fit_by", &d.fit_filter, state->script.language, ctx, 0, nullptr, "all: the whole structure");

        prop::row("");
        bool onto_ok = false;
        for (size_t i = 0; i < count; ++i) onto_ok |= datasets[i].id == d.fit_onto && &datasets[i] != &d;
        const float w = (prop::control_width() - ImGui::GetStyle().ItemSpacing.x) * 0.5f;
        ImGui::BeginDisabled(!onto_ok);
        if (ImGui::Button(ICON_FA_CROSSHAIRS " Fit", ImVec2(w, 0))) fit(state, d);
        ImGui::EndDisabled();
        ImGui::SetItemTooltip("Places it once: it stays where it is put until it is fitted or moved again");
        ImGui::SameLine();
        if (ImGui::Button("Reset", ImVec2(w, 0))) {
            d.base = md_float4x4_ident();
            d.fit_msg[0] = '\0';
        }
        ImGui::SetItemTooltip("Where its volume and structures are, over the other datasets");
        if (d.fit_msg[0]) prop::hint("%s", d.fit_msg);
    }

    // A row of the scene that is not a representation: an icon and a name, folding what is below it, and buttons at its
    // right end (n of them, drawn by the caller after it). Returns whether it is open.
    static bool scene_row(const char* id, const char* text, bool selected, int buttons, bool default_open = true) {
        ImGuiTreeNodeFlags flags = ImGuiTreeNodeFlags_FramePadding | ImGuiTreeNodeFlags_AllowOverlap | ImGuiTreeNodeFlags_SpanAvailWidth;
        if (default_open) flags |= ImGuiTreeNodeFlags_DefaultOpen;
        if (selected) flags |= ImGuiTreeNodeFlags_Selected;
        (void)buttons;
        return ImGui::TreeNodeEx(id, flags, "%s", text);
    }

    // The buttons at the right end of the row just drawn, from the left: n of them
    static void scene_row_buttons_at(int n) {
        const float btn = ImGui::GetFrameHeight();
        const float gap = ImGui::GetStyle().ItemInnerSpacing.x;
        const float right = ImGui::GetItemRectMax().x;
        ImGui::SameLine();
        ImGui::SetCursorScreenPos(ImVec2(right - (float)n * (btn + gap) + gap, ImGui::GetItemRectMin().y));
    }

    void draw_volume_node(ApplicationState* state, DensityDataset& d) {
        const float btn = ImGui::GetFrameHeight();
        const bool open = scene_row("##volume", ICON_FA_CUBE "  Volume", false, 1);
        scene_row_buttons_at(1);
        if (ImGui::Button(d.show_volume ? ICON_FA_EYE : ICON_FA_EYE_SLASH, ImVec2(btn, btn))) d.show_volume = !d.show_volume;
        ImGui::SetItemTooltip("Show/Hide the volume");
        if (open) {
            prop::begin("density_volume_settings");
            d.draw_section_volume(state);
            if (d.on_field) {
                if (field.msg[0]) prop::hint("%s", field.msg);
                if (d.field_status[0]) {
                    prop::hint("%s", d.field_status);
                } else if (d.channel >= 0 && field.field_ok()) {
                    const float m = channel_max(state, d);
                    const double rel = d.relative_to_bulk && d.volume_bulk > 0.0 ? 1.0 / d.volume_bulk : 1.0;
                    prop::hint("Deposited on the GPU: channel %d of %u x %u x %u voxels of %.3f \xc3\x85, at most %.3g", d.channel,
                               field.desc.dims[0], field.desc.dims[1], field.desc.dims[2], field.desc.voxel, m * rel);
                }
            }
            draw_look_rendering(state, d, look_values(d));
            {
                md_float4x4_t l = md_float4x4_ident(), b = md_float4x4_ident();
                const bool has = look_frame(d, &l, &b);
                draw_look_clipping(d, false, d.id, has, l, b);
            }
            prop::end();
            ImGui::TreePop();
        }
    }

    // Of a cube's dataset: where it is, its atoms not drawn (the view draws the loaded system's molecule alone)
    void draw_cube_placement_node(ApplicationState* state, DensityDataset& d) {
        const bool open = scene_row("##placement", ICON_FA_CROSSHAIRS "  Placement", false, 0, false);
        ImGui::SetItemTooltip("Where the cube's volume is: moved by hand, or superimposed by its atoms onto another dataset's structure");
        if (open) {
            prop::begin("density_reference");
            draw_placement(state, d);
            prop::end();
            ImGui::TreePop();
        }
    }

    void draw_reference_node(ApplicationState* state, DensityDataset& d) {
        if (d.source == DensityDataset::Source_Cube) {
            draw_cube_placement_node(state, d);
            return;
        }
        const float btn = ImGui::GetFrameHeight();
        const float gap = ImGui::GetStyle().ItemInnerSpacing.x;
        DensityTreeActions act;
        const bool open = scene_row("##reference", ICON_FA_ATOM "  Reference structures", false, 2);
        const ImRect row = {ImGui::GetItemRectMin(), ImGui::GetItemRectMax()};
        // Dropped on the row: last at the top level of its tree
        if (ImGui::BeginDragDropTargetCustom(row, ImGui::GetID("##drop_top"))) {
            const ImGuiPayload* payload = ImGui::AcceptDragDropPayload(DENSITY_NODE_DND, ImGuiDragDropFlags_AcceptBeforeDelivery | ImGuiDragDropFlags_AcceptNoDrawDefaultRect);
            if (payload && payload->DataSize == (int)sizeof(DensityNodeRef)) {
                DensityNodeRef src;
                md_memcpy(&src, payload->Data, sizeof(src));
                const DensityNodeRef top = {d.id, 0, false};
                if (src.dataset == d.id && d.can_move(src, top, RepresentationDrop_IntoLast)) {
                    ImGui::GetWindowDrawList()->AddRect(row.Min, row.Max, ImGui::GetColorU32(ImGuiCol_DragDropTarget), ImGui::GetStyle().FrameRounding, 0, 2.0f);
                    if (payload->IsDelivery()) {
                        act.move.node = src;
                        act.move.target = top;
                        act.move.drop = RepresentationDrop_IntoLast;
                    }
                }
            }
            ImGui::EndDragDropTarget();
        }
        scene_row_buttons_at(2);
        if (ImGui::Button(ICON_FA_ELLIPSIS_VERTICAL "##add", ImVec2(btn, btn))) ImGui::OpenPopup("##reference_menu");
        ImGui::SetItemTooltip("Add a representation, or a group of them, whose filter is the context of what is in it");
        if (ImGui::BeginPopup("##reference_menu")) {
            DensityDataset::draw_tree_menu(DensityNodeRef{d.id, 0, false}, &act);
            ImGui::EndPopup();
        }
        ImGui::SameLine(0, gap);
        if (ImGui::Button(d.show_reference_structures ? ICON_FA_EYE : ICON_FA_EYE_SLASH, ImVec2(btn, btn))) {
            d.show_reference_structures = !d.show_reference_structures;
            if (d.show_reference_structures) d.tree_dirty();
        }
        ImGui::SetItemTooltip("Show/Hide the structures the volume is accumulated around, aligned with it");
        if (open) {
            prop::begin("density_reference");
            d.draw_structures(state, &act);
            if (prop::section("Placement", false)) {
                draw_placement(state, d);
                prop::section_end();
            }
            prop::end();
            d.draw_tree(state, &act);
            ImGui::TreePop();
        }
        d.apply(act);
    }

    void draw_dataset(ApplicationState* state, size_t k, size_t* remove) {
        DensityDataset& d = datasets[k];
        const float btn = ImGui::GetFrameHeight();
        const float gap = ImGui::GetStyle().ItemInnerSpacing.x;
        ImGui::PushID((int)d.id);
        char label[128], text[160];
        dataset_label(label, sizeof(label), state, d);
        snprintf(text, sizeof(text), ICON_FA_LAYER_GROUP "  %s", label);
        const bool open = scene_row("##dataset", text, selected == k, 3);
        if (ImGui::IsItemClicked() && !ImGui::IsItemToggledOpen()) selected = (uint32_t)k;
        ImGui::SetItemTooltip("A dataset: a volume and the structures it is accumulated around, placed in the view. The menu bar's\n"
                              "Property, and a volume dropped on the view, go to the one selected.");
        // A volume dragged onto the row is the one it shows
        if (ImGui::BeginDragDropTarget()) {
            if (const ImGuiPayload* payload = ImGui::AcceptDragDropPayload(VOLUME_SERIES_DND)) {
                d.volume_key = ((const SeriesDragPayload*)payload->Data)->key;
                d.volume_member = 0;
                d.source = DensityDataset::Source_Script;
                selected = (uint32_t)k;
            }
            ImGui::EndDragDropTarget();
        }
        scene_row_buttons_at(3);
        if (ImGui::Button(d.visible ? ICON_FA_EYE : ICON_FA_EYE_SLASH, ImVec2(btn, btn))) {
            d.visible = !d.visible;
            if (d.visible) d.tree_dirty();
        }
        ImGui::SetItemTooltip("Show/Hide the dataset");
        ImGui::SameLine(0, gap);
        if (ImGui::Button(ICON_FA_ELLIPSIS_VERTICAL "##menu", ImVec2(btn, btn))) ImGui::OpenPopup("##dataset_menu");
        ImGui::SetItemTooltip("The volume it shows");
        if (ImGui::BeginPopup("##dataset_menu")) {
            ImGui::SeparatorText("Volume");
            d.draw_volume_choices(state);
            if (d.volume_count > 1) {
                ImGui::SeparatorText("Volume of the array");
                d.draw_member_slider(state, 160.0f);
            }
            ImGui::EndPopup();
        }
        ImGui::SameLine(0, gap);
        if (ImGui::DeleteButton(ICON_FA_XMARK, ImVec2(btn, btn))) *remove = k;
        ImGui::SetItemTooltip("Remove the dataset");

        if (open) {
            const bool dim = !d.visible;
            if (dim) ImGui::PushStyleVar(ImGuiStyleVar_Alpha, ImGui::GetStyle().Alpha * 0.5f);
            draw_volume_node(state, d);
            draw_reference_node(state, d);
            if (dim) ImGui::PopStyleVar();
            ImGui::TreePop();
        }
        ImGui::PopID();
    }

    // A dataset picked by id, of those there are
    bool dataset_combo(ApplicationState* state, const char* id, uint32_t* did) {
        char preview[112] = "none";
        if (const DensityDataset* d = find_dataset(*did)) dataset_label(preview, sizeof(preview), state, *d);
        bool changed = false;
        if (ImGui::BeginCombo(id, preview)) {
            for (size_t i = 0; i < md_array_size(datasets); ++i) {
                char label[112];
                dataset_label(label, sizeof(label), state, datasets[i]);
                ImGui::PushID((int)datasets[i].id);
                if (ImGui::Selectable(label, datasets[i].id == *did)) {
                    *did = datasets[i].id;
                    changed = true;
                }
                ImGui::PopID();
            }
            ImGui::EndCombo();
        }
        return changed;
    }

    void draw_comparison(ApplicationState* state, size_t k, size_t* remove) {
        DensityComparison& c = comparisons[k];
        const float btn = ImGui::GetFrameHeight();
        const float gap = ImGui::GetStyle().ItemInnerSpacing.x;
        ImGui::PushID("comparison");
        ImGui::PushID((int)c.id);
        char la[96] = "?", lb[96] = "?", text[224];
        if (const DensityDataset* A = find_dataset(c.a)) dataset_label(la, sizeof(la), state, *A);
        if (const DensityDataset* B = find_dataset(c.b)) dataset_label(lb, sizeof(lb), state, *B);
        snprintf(text, sizeof(text), ICON_FA_CODE_COMPARE "  %s \xE2\x88\x92 %s", la, lb);
        const bool open = scene_row("##comparison", text, false, 2);
        ImGui::SetItemTooltip("A comparison: the first dataset less the second, on the first's voxels, the second where the two\n"
                              "placements put it (superimpose it onto the first to compare like with like)");
        scene_row_buttons_at(2);
        if (ImGui::Button(c.visible ? ICON_FA_EYE : ICON_FA_EYE_SLASH, ImVec2(btn, btn))) c.visible = !c.visible;
        ImGui::SetItemTooltip("Show/Hide the comparison");
        ImGui::SameLine(0, gap);
        if (ImGui::DeleteButton(ICON_FA_XMARK, ImVec2(btn, btn))) *remove = k;
        ImGui::SetItemTooltip("Remove the comparison");
        if (open) {
            prop::begin("density_comparison");
            prop::row("A", "The dataset compared, whose voxels and placement the comparison has");
            if (dataset_combo(state, "##a", &c.a)) c.dvr.range_auto = true;
            prop::row("less B", "The dataset subtracted, sampled at A's voxels");
            if (dataset_combo(state, "##b", &c.b)) c.dvr.range_auto = true;
            prop::row("");
            if (ImGui::Button(ICON_FA_RIGHT_LEFT " swap")) {
                const uint32_t t = c.a;
                c.a = c.b;
                c.b = t;
                c.dvr.range_auto = true;
            }
            ImGui::SetItemTooltip("B less A instead, on B's voxels");
            prop::row("relative to bulk", "Each divided by its own bulk density, where both have one: how many times bulk, A's less B's");
            if (ImGui::Checkbox("##relative_to_bulk", &c.relative_to_bulk)) c.dvr.range_auto = true;
            if (c.has_extent && !isnan(c.covered)) prop::hint("B reaches %.0f%% of A's voxels", 100.0 * c.covered);
            if (c.msg[0]) prop::hint("%s", c.msg);
            draw_look_rendering(state, c, look_values(c));
            {
                md_float4x4_t l = md_float4x4_ident(), b = md_float4x4_ident();
                const bool has = look_frame(c, &l, &b);
                draw_look_clipping(c, true, c.id, has, l, b);
            }
            prop::end();
            ImGui::TreePop();
        }
        ImGui::PopID();
        ImGui::PopID();
    }

    void draw_panel(ApplicationState* state) {
        ImGui::BeginDisabled(md_array_size(datasets) >= DENSITY_VOLUME_MAX_DATASETS);
        if (ImGui::Button(ICON_FA_PLUS " Dataset")) {
            if (add_dataset()) selected = (uint32_t)md_array_size(datasets) - 1;
        }
        ImGui::EndDisabled();
        ImGui::SetItemTooltip("Another volume shown with the others, with its own reference structures and placement (at most %d)",
                              (int)DENSITY_VOLUME_MAX_DATASETS);
        ImGui::SameLine();
        ImGui::BeginDisabled(md_array_size(datasets) < 2 || md_array_size(comparisons) >= DENSITY_VOLUME_MAX_DATASETS);
        if (ImGui::Button(ICON_FA_PLUS " Comparison")) add_comparison();
        ImGui::EndDisabled();
        ImGui::SetItemTooltip("The difference of two datasets, A less B, drawn as a volume of its own");
        ImGui::Separator();
        size_t remove = SIZE_MAX;
        for (size_t k = 0; k < md_array_size(datasets); ++k) draw_dataset(state, k, &remove);
        if (remove != SIZE_MAX) remove_dataset(remove);
        remove = SIZE_MAX;
        for (size_t k = 0; k < md_array_size(comparisons); ++k) draw_comparison(state, k, &remove);
        if (remove != SIZE_MAX) remove_comparison(remove);
        // More shown than are drawn at once: the first of them
        size_t shown = 0;
        for (size_t k = 0; k < md_array_size(datasets); ++k) {
            const DensityDataset& d = datasets[k];
            shown += d.visible && d.show_volume && (d.volume_gpu || (d.channel >= 0 && field.volume_gpu)) && (d.dvr.enabled || d.iso.enabled);
        }
        for (size_t k = 0; k < md_array_size(comparisons); ++k) {
            const DensityComparison& c = comparisons[k];
            shown += c.visible && (c.mixed ? field.volume_gpu : c.volume_gpu) && c.has_extent && (c.dvr.enabled || c.iso.enabled);
        }
        if (shown > DENSITY_VOLUME_MAX_DATASETS) {
            ImGui::TextDisabled(ICON_FA_TRIANGLE_EXCLAMATION " %zu volumes shown: the first %d are drawn", shown, (int)DENSITY_VOLUME_MAX_DATASETS);
        }
        ImGui::Spacing();
        prop::begin("density_volume");
        draw_section_quality();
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
        md_array(PanelEdge) edges = nullptr;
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
                    if (!ds.rep_shown(r) || !r.rep.type_is_valid || r.dirty || md_array_size(r.colors) != num_atoms) continue;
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
            const bool in_field = ds.channel >= 0 && field.volume_gpu;
            if (ds.show_volume && (ds.volume_gpu || in_field) && (ds.dvr.enabled || ds.iso.enabled) && vol_count < DENSITY_VOLUME_MAX_DATASETS) {
                PanelVolume& vol = vols[vol_count++];
                // Its cuts in the space of the texture it is drawn from: its own, or its channel of the field's
                vol.volume = in_field ? field.volume_gpu : ds.volume_gpu;
                if (in_field) vol.mix[ds.channel] = ds.relative_to_bulk && ds.volume_bulk > 0.0 ? (float)(1.0 / ds.volume_bulk) : 1.0f;
                vol.plane_count = ds.texture_planes(vol.planes, ds.base, in_field ? field.model : ds.world_model());
                vol.steps_per_voxel = volume_steps;
                if (ds.dvr.enabled) {
                    vol.transfer = ds.dvr.lut;
                    vol.transfer_range[0] = ds.dvr.tf.range_beg;
                    vol.transfer_range[1] = ds.dvr.tf.range_end;
                } else {
                    vol.iso_count = (uint32_t)ds.iso.count;
                    vol.iso_values = ds.iso.values;
                    vol.iso_colors = ds.iso.colors;
                }
            }
            if (show_bounding_box) ds.box_edges(&edges, {0, 0, 0}, {1, 1, 1}, bounding_box_color, temp);
            md_float4x4_t l2w, b2l;
            if (ds.show_volume && look_frame(ds, &l2w, &b2l)) look_cut_edges(&edges, ds, false, ds.id, l2w, b2l, temp);
        }

        for (size_t k = 0; k < md_array_size(comparisons); ++k) {
            const DensityComparison& c = comparisons[k];
            if (!c.visible || !c.has_extent || !(c.mixed ? field.volume_gpu : c.volume_gpu) || !(c.dvr.enabled || c.iso.enabled)) continue;
            if (vol_count < DENSITY_VOLUME_MAX_DATASETS) {
                PanelVolume& vol = vols[vol_count++];
                vol.volume = c.mixed ? field.volume_gpu : c.volume_gpu;
                if (c.mixed) {
                    for (int q = 0; q < 4; ++q) vol.mix[q] = c.mix[q];
                }
                md_float4x4_t l2w, b2l;
                if (look_frame(c, &l2w, &b2l)) vol.plane_count = c.texture_planes(vol.planes, l2w, c.mixed ? field.model : c.volume_model);
                vol.steps_per_voxel = volume_steps;
                if (c.dvr.enabled) {
                    vol.transfer = c.dvr.lut;
                    vol.transfer_range[0] = c.dvr.tf.range_beg;
                    vol.transfer_range[1] = c.dvr.tf.range_end;
                } else {
                    vol.iso_count = (uint32_t)c.iso.count;
                    vol.iso_values = c.iso.values;
                    vol.iso_colors = c.iso.colors;
                }
            }
            if (show_bounding_box) box_edges(&edges, c.volume_model, {0, 0, 0}, {1, 1, 1}, bounding_box_color, temp);
            md_float4x4_t l2w, b2l;
            if (look_frame(c, &l2w, &b2l)) look_cut_edges(&edges, c, true, c.id, l2w, b2l, temp);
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
        d.edges = edges;
        d.edge_count = (uint32_t)md_array_size(edges);
        d.edge_radius_px = half_px;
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

            // The view's place: where its surface goes next
            const ImVec2 canvas_p0 = ImGui::GetCursorScreenPos();
            const ImVec2 canvas_p1 = canvas_p0 + canvas_sz;
            const ImRect canvas_rect = ImRect(canvas_p0, canvas_p1);
            const bool window_hovered = ImGui::IsWindowHovered(ImGuiHoveredFlags_AllowWhenBlockedByActiveItem);
            const bool window_focused = ImGui::IsWindowFocused(ImGuiFocusedFlags_RootAndChildWindows);

            // The view, drawn before it goes into the draw list: it records the image's texture, which a size changed
            // later in the frame would replace
            draw_view(state, world_to_view, view_to_clip, (uint32_t)width, (uint32_t)height);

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

            // The cuts' gizmo over it, first: while the mouse is theirs, the view neither turns nor picks
            PlaneGizmoCamera gizmo_cam;
            gizmo_cam.view = world_to_view;
            gizmo_cam.proj = view_to_clip;
            gizmo_cam.orthographic = false;
            gizmo_cam.canvas_min = md_float2_set(canvas_p0.x, canvas_p0.y);
            gizmo_cam.canvas_size = md_float2_set(canvas_sz.x, canvas_sz.y);
            const bool cuts_capture = draw_cuts_gizmo(gizmo_cam, window_hovered, window_focused);

            const InteractionSurfaceFlags surface_flags = InteractionSurfaceFlags_NoRegionSelect;
            if (cuts_capture) ImGui::BeginDisabled();
            InteractionSurfaceState surface_state = interaction_surface(interaction_surface_density_vol, vec_cast(canvas_sz), surface_flags);
            if (cuts_capture) ImGui::EndDisabled();
            PickingHit hit = {};

            // A volume dragged here (from its mark in the script editor) is shown, by a dataset of its own where there is room
            if (ImGui::BeginDragDropTarget()) {
                if (const ImGuiPayload* payload = ImGui::AcceptDragDropPayload(VOLUME_SERIES_DND)) {
                    drop_volume(((const SeriesDragPayload*)payload->Data)->key);
                }
                ImGui::EndDragDropTarget();
            }

            if (surface_state.hovered) {
                md_render_bridge_panels_surface_hit(&hit, state, view, 0, surface_state, interaction_surface_density_vol, clip_to_world, width, height);

                InteractionSurfaceEvent event = {};
                interaction_surface_event_extract(&event, surface_state, hit);

                event.clip_to_world = clip_to_world;
                event.world_to_clip = world_to_clip;

                // A click on nothing (no outline or handle of a cut, which would have taken the mouse, and nothing of the
                // scene: the background, or a volume, which is not picked) lets go of the cut picked, as the main view
                // lets go of a representation's plane
                if (surface_state.deactivated && ImGui::IsMouseReleased(ImGuiMouseButton_Left) &&
                    ImGui::GetIO().MouseDragMaxDistanceSqr[ImGuiMouseButton_Left] < 9.0f &&
                    hit.raw_idx == INVALID_PICKING_IDX && hit.depth >= 1.0f) {
                    cut_sel.cut = -1;
                    cut_drag.part = PlaneGizmoPart_None;
                }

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

            const DensityLook* looks[2 * DENSITY_VOLUME_MAX_DATASETS];
            size_t num_looks = 0;
            for (size_t k = 0; k < md_array_size(datasets); ++k) {
                const DensityDataset& d = datasets[k];
                if (d.visible && d.show_volume && d.selected() && d.dvr.enabled && num_looks < MD_COUNTOF(looks)) looks[num_looks++] = &d;
            }
            for (size_t k = 0; k < md_array_size(comparisons); ++k) {
                const DensityComparison& c = comparisons[k];
                if (c.visible && c.has_extent && c.dvr.enabled && num_looks < MD_COUNTOF(looks)) looks[num_looks++] = &c;
            }
            int legend_row = 0;
            for (size_t k = 0; legend.enabled && k < num_looks; ++k) {
                const DensityLook& ds = *looks[k];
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
                        const ImU32 a = ds.dvr.lut[i], b = ds.dvr.lut[i + 1];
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
                } else if (md_str_eq(section, MD_STR_LIT("DensityVolumeGroup"))) {
                    deserialize_group(state);
                } else if (md_str_eq(section, MD_STR_LIT("DensityVolumeComparison"))) {
                    deserialize_comparison(state);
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
                remove_all_comparisons();
                md_array_free(comparisons, md_get_heap_allocator());
                for (size_t k = 0; k < md_array_size(datasets); ++k) datasets[k].free_all();
                field_free();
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
