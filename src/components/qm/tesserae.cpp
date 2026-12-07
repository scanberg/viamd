// The Tesserae window: the cavity of a solvation or pressure model, tessera by tessera.
//
// What it shows is the attributes, not a model: a cavity is a point set of the glyphs (glyphs.h) whose group is
// <...>/tessera (VeloxChem's GOSTSHYP cavity, vlx/scf/gostshyp/tessera, and C-PCM's, vlx/scf/cpcm/tessera; md_vlx.h).
// Its columns are the set's quantities as mdlib published them, labelled and in units by the attributes; only the
// summary above them knows the model (by the group's path), and a cavity of no model known gets the single values
// of its group.
//
// THE FILTER is an AND of ranges over quantities and, optionally, the tesserae of the selected atoms. It decides the
// table's rows, the totals of the extensive quantities over what passes, and what is marked in the view: the glyphs of
// the tesserae passed, in the marks of the selection, on the first glyph representation of the set shown. It only
// marks; what the representation draws is its own.
//
// THE DISTRIBUTION of a quantity over the tesserae, all and passed: a histogram whose weight follows what the quantity
// is (md_attributes.h's flags), as the default the user may change:
//   intensive (a density, a length per tessera): by area, where the set has one, so that tesserae of different sizes
//                                                count as the surface they are (the σ-profile of a continuum's charge)
//   extensive (a total per tessera) or sampling: by count
// Shift-drag over it sets the range of its quantity (plot_input.h's gestures), a shift-click the bin's, shift + right
// click clears it.
//
// UNITS: the values as published, shown in the display units where they follow them (glyphs_unit_print); the ranges
// are kept as published, so a change of display units does not move them.

#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_str.h>
#include <core/md_bitset.h>

#include <md_system.h>
#include <md_element.h>

#include <viamd_event.h>
#include <window_menu.h>
#include <viamd.h>
#include <event.h>
#include <attribute_access.h>
#include <representation.h>
#include <glyphs.h>

#include <imgui.h>
#include <imgui_internal.h>
#include <implot.h>
#include <plot_input.h>

#include <algorithm>
#include <vector>
#include <cmath>
#include <cfloat>
#include <cstdio>

#define HARTREE_TO_KJ_PER_MOL 2625.4996394799

namespace {

static const md_str_t GOSTSHYP_GROUP = MD_STR_LIT("vlx/scf/gostshyp/tessera");
static const md_str_t CPCM_GROUP     = MD_STR_LIT("vlx/scf/cpcm/tessera");

// The point sets that are cavities, in path order; returns how many, writes at most cap
static size_t cavities(md_attribute_id_t out[], size_t cap, const md_system_t& sys) {
    md_attribute_id_t sets[64];
    const size_t n = MD_MIN(glyphs_point_sets(sets, MD_COUNTOF(sets), sys), MD_COUNTOF(sets));
    size_t k = 0;
    for (size_t i = 0; i < n; ++i) {
        const md_str_t g = glyphs_group(sys, sets[i]);
        const size_t slash = md_str_rfind_char(g, '/');
        const md_str_t leaf = slash == MD_STR_NPOS ? g : md_str_substr(g, slash + 1, g.len - slash - 1);
        if (!md_str_eq(leaf, MD_STR_LIT("tessera"))) continue;
        if (k < cap) out[k] = sets[i];
        k++;
    }
    return k;
}

// A quantity of the set: its values as published, and how it is shown (refreshed every frame: the display units)
struct Column {
    md_attribute_id_t id = MD_ATTRIBUTE_INVALID;
    md_attribute_flags_t flags = MD_ATTRIBUTE_FLAG_NONE;
    char   name[64] = {};
    char   unit[32] = {};
    double factor = 1.0;            // published -> shown
    std::vector<double> v;          // published
    double lo = 0, hi = 0;          // of the finite values, published
};

// A range of a quantity the tesserae must lie in, as published
struct Range {
    md_attribute_id_t id = MD_ATTRIBUTE_INVALID;
    double lo = 0, hi = 0;
};

enum { Weight_Auto = -2, Weight_Count = -1 };   // else a column

struct Tesserae : viamd::EventHandler {
    Tesserae() { viamd::event_system_register_handler(*this); }

    ApplicationState* app = nullptr;
    bool show_window = false;
    bool follow = true;             // scroll the table to the tessera hovered in the view
    bool mark = true;               // mark the tesserae passed in the view
    bool only_selected = false;     // only the tesserae of the selected atoms

    md_attribute_id_t points = MD_ATTRIBUTE_INVALID;    // the cavity shown: its G/coordinate
    uint64_t key = 0;
    size_t   n = 0;
    std::vector<Column>   cols;
    std::vector<uint32_t> atom;     // per tessera its atom in the system, UINT32_MAX none
    int      area_col = -1;         // the column of the tesserae's areas, if any

    std::vector<Range>    ranges;
    std::vector<uint32_t> passed;   // the tesserae the filter passes, ascending
    uint64_t passed_key = 0;
    std::vector<uint32_t> order;    // the rows: passed, as sorted
    bool     sort_dirty = true;

    md_attribute_id_t hist_x = MD_ATTRIBUTE_INVALID;
    int      hist_weight = Weight_Auto;
    int      hist_bins = 48;
    struct { bool active = false; double x0 = 0, x1 = 0; } brush;

    uint32_t view_hover_last = UINT32_MAX;
    bool     row_hovered_last = false;  // a row was hovered the frame before: the patch fades in only where none was

    void reset() {
        points = MD_ATTRIBUTE_INVALID;
        key = 0;
        n = 0;
        cols.clear();
        atom.clear();
        area_col = -1;
        ranges.clear();
        passed.clear();
        passed_key = 0;
        order.clear();
        sort_dirty = true;
        hist_x = MD_ATTRIBUTE_INVALID;
        hist_weight = Weight_Auto;
        brush = {};
        view_hover_last = UINT32_MAX;
    }

    void process_events(const viamd::Event* events, size_t num_events) final {
        for (size_t i = 0; i < num_events; ++i) {
            const viamd::Event& e = events[i];
            switch (e.type) {
            case viamd::EventType_ViamdInitialize:
                app = (ApplicationState*)e.payload;
                break;
            case viamd::EventType_ViamdSystemInit:
            case viamd::EventType_ViamdSystemFree:
                reset();
                break;
            case viamd::EventType_ViamdFrameTick:
                draw_window(*(ApplicationState*)e.payload);
                break;
            case viamd::EventType_ViamdWindowMenuRequest: {
                md_attribute_id_t ids[1];
                const bool any = app && cavities(ids, 1, app->mold.sys) > 0;
                viamd::window_menu_add(e, "Analysis/Quantum Chemistry/Tesserae", &show_window,
                    {.order = 105, .enabled = any, .disabled_reason = "The calculation has no cavity (GOSTSHYP, C-PCM)"});
                break;
            }
            default:
                break;
            }
        }
    }

    Column* column(md_attribute_id_t id) {
        for (Column& c : cols) if (c.id == id) return &c;
        return nullptr;
    }
    int column_index(md_attribute_id_t id) const {
        for (size_t k = 0; k < cols.size(); ++k) if (cols[k].id == id) return (int)k;
        return -1;
    }

    // The set's quantities read again when any attribute of its group (or the QM atoms' map) changed
    void update(const md_system_t& sys) {
        const md_str_t group = glyphs_group(sys, points);
        uint64_t k = md_hash64(&points, sizeof(points), 0x5bd1e995);
        for (md_attribute_iter_t it = md_attributes_iter(&sys.attributes, group); md_attributes_next(&it);) {
            const uint64_t v[2] = {(uint64_t)it.attr->id, it.attr->version};
            k = md_hash64(v, sizeof(v), k);
        }
        if (const md_attribute_t* a = md_attributes_find(&sys.attributes, MD_STR_LIT("qm/atom/system_index"))) {
            const uint64_t v[2] = {(uint64_t)a->id, a->version};
            k = md_hash64(v, sizeof(v), k);
        }
        if (k == key) return;
        key = k;
        cols.clear();
        atom.clear();
        area_col = -1;
        passed_key = 0;
        sort_dirty = true;
        view_hover_last = UINT32_MAX;

        const md_attribute_t* c = md_attributes_get(&sys.attributes, points);
        n = c ? c->format.shape[0] : 0;
        md_attribute_id_t q[64];
        const size_t nq = MD_MIN(glyphs_quantities(q, MD_COUNTOF(q), sys, points), MD_COUNTOF(q));
        for (size_t i = 0; i < nq; ++i) {
            const md_attribute_t* a = md_attributes_get(&sys.attributes, q[i]);
            const md_str_t leaf = md_attribute_leaf(a);
            // What the atom column shows
            if (md_str_eq(leaf, MD_STR_LIT("atom_index")) || md_str_eq(leaf, MD_STR_LIT("system_index"))) continue;
            Column col;
            col.id = q[i];
            col.flags = a->flags;
            const md_str_t nm = a->label.len ? a->label : leaf;
            snprintf(col.name, sizeof(col.name), "%.*s", (int)nm.len, nm.ptr);
            col.v = attribute_values(sys, a, a->unit);
            if (col.v.size() != n) continue;
            col.lo = DBL_MAX;
            col.hi = -DBL_MAX;
            for (double x : col.v) {
                if (!std::isfinite(x)) continue;
                col.lo = MD_MIN(col.lo, x);
                col.hi = MD_MAX(col.hi, x);
            }
            if (col.lo > col.hi) col.lo = col.hi = 0.0;
            if (md_str_eq(leaf, MD_STR_LIT("area"))) area_col = (int)cols.size();
            cols.push_back(std::move(col));
        }
        atom.resize(n);
        for (size_t j = 0; j < n; ++j) atom[j] = glyphs_point_atom(sys, points, (uint32_t)j);

        // Ranges of quantities the set no longer has are dropped
        ranges.erase(std::remove_if(ranges.begin(), ranges.end(), [this](const Range& r) { return column_index(r.id) < 0; }), ranges.end());
        if (column_index(hist_x) < 0) {
            const md_attribute_t* p = md_attributes_principal(&sys.attributes, group);
            hist_x = p && column_index(p->id) >= 0 ? p->id : (cols.empty() ? MD_ATTRIBUTE_INVALID : cols[0].id);
            hist_weight = Weight_Auto;
        }
    }

    // The display units, as they are now
    void refresh_units() {
        for (Column& c : cols) {
            const md_attribute_t* a = md_attributes_get(&app->mold.sys.attributes, c.id);
            c.factor = 1.0;
            c.unit[0] = '\0';
            if (a) glyphs_unit_print(c.unit, sizeof(c.unit), &c.factor, a->unit);
        }
    }

    bool selection_filter_active() const {
        return only_selected && !md_bitmask_empty(&app->selection.selection_mask);
    }
    bool filter_active() const { return !ranges.empty() || selection_filter_active(); }

    void apply_filter() {
        const bool sel = selection_filter_active();
        std::vector<std::pair<const Column*, const Range*>> rc;
        for (const Range& r : ranges) if (const Column* c = column(r.id)) rc.push_back({c, &r});
        std::vector<uint32_t> p;
        p.reserve(n);
        for (uint32_t j = 0; j < (uint32_t)n; ++j) {
            bool ok = true;
            for (const auto& [c, r] : rc) {
                const double x = c->v[j];
                if (!(x >= r->lo && x <= r->hi)) { ok = false; break; }
            }
            if (ok && sel) ok = atom[j] != UINT32_MAX && md_bitmask_test_bit(&app->selection.selection_mask, atom[j]);
            if (ok) p.push_back(j);
        }
        const uint64_t k = md_hash64(p.data(), p.size() * sizeof(uint32_t), p.size() + 1) | 1;
        if (k != passed_key || p.size() != passed.size()) {
            passed.swap(p);
            passed_key = k;
            sort_dirty = true;
        }
    }

    Range* range_of(md_attribute_id_t id) {
        for (Range& r : ranges) if (r.id == id) return &r;
        return nullptr;
    }
    void set_range(md_attribute_id_t id, double lo, double hi) {
        if (lo > hi) std::swap(lo, hi);
        if (Range* r = range_of(id)) { r->lo = lo; r->hi = hi; }
        else ranges.push_back({id, lo, hi});
    }
    void clear_range(md_attribute_id_t id) {
        ranges.erase(std::remove_if(ranges.begin(), ranges.end(), [id](const Range& r) { return r.id == id; }), ranges.end());
    }

    // The glyph representation the window is linked to: the first one shown of the set
    const Representation* linked_rep(const ApplicationState& state) const {
        for (size_t i = 0; i < md_array_size(state.representation.reps); ++i) {
            const Representation& rep = state.representation.reps[i];
            if (rep.type != RepresentationType::Glyphs || !representation_shown(state, rep) || !rep.type_is_valid) continue;
            if (rep.glyphs.points == points) return &rep;
        }
        return nullptr;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // Summaries
    // ---------------------------------------------------------------------------------------------------------------

    std::vector<double> series(const md_system_t& sys, md_str_t group, const char* leaf, md_unit_t unit) const {
        char path[128];
        snprintf(path, sizeof(path), "%.*s/%s", (int)group.len, group.ptr, leaf);
        return attribute_values(sys, md_str_from_cstr(path), unit, 1, n);
    }

    void draw_gostshyp_summary(const md_system_t& sys) {
        const std::vector<double> lam = series(sys, GOSTSHYP_GROUP, "decay_length", md_unit_angstrom());
        const std::vector<double> bur = series(sys, GOSTSHYP_GROUP, "buried", md_unit_none());
        size_t num_inside = 0;
        for (double b : bur) num_inside += b > 0.5;
        double lambda_min = DBL_MAX, lambda_max = -DBL_MAX;
        for (double l : lam) { lambda_min = MD_MIN(lambda_min, l); lambda_max = MD_MAX(lambda_max, l); }
        const size_t num_spheres = attribute_count(sys, MD_STR_LIT("vlx/scf/gostshyp/sphere_radius"));

        const double P = attribute_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/pressure"), md_unit_none(), 0.0);
        const double n_leb = attribute_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/num_lebedev_points"), md_unit_none(), 0.0);
        const double scale = attribute_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/radius_scale"), md_unit_none(), 0.0);
        const double r_ext = attribute_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/r_ext"), md_unit_none(), 0.0);
        const double area = attribute_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/area"), md_unit_none(), 0.0);
        const double skin = attribute_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/effective_volume"), md_unit_none(), 0.0);
        const double energy_kj = attribute_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/wall_energy"), md_unit_none(), 0.0);
        const double buried = attribute_scalar(sys, MD_STR_LIT("vlx/scf/gostshyp/buried_area_fraction"), md_unit_none(), 0.0);
        const md_str_t disc = attribute_str(sys, MD_STR_LIT("vlx/scf/gostshyp/discretization"));

        ImGui::Text("Model:                  GOSTSHYP (pressure)");
        ImGui::Text("Pressure:               %.4g GPa", P);
        if (!md_str_empty(disc)) ImGui::Text("Discretization:         %.*s", (int)disc.len, disc.ptr);
        if (n_leb > 0)  ImGui::Text("Lebedev points:         %.0f per sphere", n_leb);
        if (scale > 0)  ImGui::Text("Sphere scaling factor:  %.3g x vdW radius", scale);
        if (r_ext > 0)  ImGui::Text("Extension radius (OCC): %.3g Å", r_ext);
        if (r_ext > 0 && ImGui::IsItemHovered()) {
            ImGui::SetTooltip("The outer cavity correction: the switching of the tesserae is that of the spheres grown by r_ext,\n"
                              "which screens the points in the crevices between them; the tesserae stay on the scaled spheres");
        }
        if (n_leb > 0 && num_spheres > 0) {
            ImGui::Text("Tesserae:               %zu of %.0f kept", n, n_leb * (double)num_spheres);
        } else {
            ImGui::Text("Tesserae:               %zu", n);
        }
        if (!bur.empty()) {
            ImGui::Text("Inside other spheres:   %zu (%.1f%% of the area)", num_inside, 100.0 * buried);
            if (ImGui::IsItemHovered()) {
                ImGui::SetTooltip("Tesserae inside the sphere of another atom than their own: the switching keeps points where\n"
                                  "the spheres overlap, so the cavity of the calculation is a smoothed union of the spheres");
            }
        }
        ImGui::Text("Cavity area:            %.2f Å²  (Σ a)", area);
        if (skin > 0) {
            ImGui::Text("Effective volume:       %.2f Å³  (V^eff = Σ a λ)", skin);
            if (ImGui::IsItemHovered()) {
                ImGui::SetTooltip("V^eff = Σ_j a_j g~_j / f~_j: each tessera's area times its decay length λ_j = g~_j / f~_j,\n"
                                  "the density under its Gaussian over how fast that falls as the Gaussian moves out.\n"
                                  "As the V of a pV term (E^GOST = p_inp V^eff); not the volume of the cavity");
            }
            if (area > 0 && !lam.empty()) ImGui::Text("Decay length:           %.4f Å mean by area (%.4f to %.4f)", skin / area, lambda_min, lambda_max);
            ImGui::Text("GOSTSHYP energy:        %.2f kJ/mol  (%.6f au)", energy_kj, energy_kj / HARTREE_TO_KJ_PER_MOL);
            if (ImGui::IsItemHovered()) {
                ImGui::SetTooltip("E^GOST = Σ_j p_j g~_j = p_inp V^eff: the amplitudes hold the input pressure, p_j = p_inp a_j / f~_j");
            }
            if (area > 0) ImGui::Text("Energy per area:        %.4f kJ/mol/Å² mean (p_inp λ)", energy_kj / area);
        }
    }

    void draw_cpcm_summary(const md_system_t& sys) {
        const bool has_eps = attribute_exists(sys, MD_STR_LIT("vlx/scf/cpcm/epsilon"));
        const double eps = attribute_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/epsilon"), md_unit_none(), 0.0);
        const double x = attribute_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/x"), md_unit_none(), 0.0);
        const double scale = attribute_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/radius_scale"), md_unit_none(), 0.0);
        const double n_leb = attribute_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/num_lebedev_points"), md_unit_none(), 0.0);
        const double n_leb_h = attribute_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/num_lebedev_points_h"), md_unit_none(), 0.0);
        const double area = attribute_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/area"), md_unit_pow(md_unit_angstrom(), 2), 0.0);
        const double Q = attribute_scalar(sys, MD_STR_LIT("vlx/scf/cpcm/total_charge"), md_unit_elementary_charge(), 0.0);
        const bool has_qmol = attribute_exists(sys, MD_STR_LIT("vlx/molecular_charge"));
        const double Qmol = attribute_scalar(sys, MD_STR_LIT("vlx/molecular_charge"), md_unit_none(), 0.0);
        const size_t num_spheres = attribute_count(sys, MD_STR_LIT("vlx/scf/cpcm/sphere_radius"));
        const double f = has_eps && eps + x != 0.0 ? (eps - 1.0) / (eps + x) : 0.0;

        ImGui::Text("Model:                  C-PCM (continuum solvent)");
        if (has_eps) {
            ImGui::Text("Dielectric constant:    ε = %.4g", eps);
            ImGui::Text("Scaling:                f = (ε - 1) / (ε + x) = %.5f  (x = %.3g)", f, x);
            if (ImGui::IsItemHovered()) {
                ImGui::SetTooltip("What the charges of a conductor (ε = ∞) are scaled by for the dielectric: 1 for a conductor,\n"
                                  "0 for vacuum. x = 0 is C-PCM's; COSMO takes x = 0.5");
            }
        }
        if (scale > 0) ImGui::Text("Sphere scaling factor:  %.3g x vdW radius", scale);
        if (n_leb > 0) {
            if (n_leb_h > 0 && n_leb_h != n_leb) ImGui::Text("Lebedev points:         %.0f per sphere, %.0f per hydrogen", n_leb, n_leb_h);
            else                                 ImGui::Text("Lebedev points:         %.0f per sphere", n_leb);
        }
        ImGui::Text("Tesserae:               %zu on %zu spheres", n, num_spheres);
        ImGui::Text("Cavity area:            %.2f Å²  (Σ a)", area);
        ImGui::Text("Total surface charge:   %+.5f e  (Σ q)", Q);
        if (has_eps && has_qmol) {
            // Gauss's law for the cavity: the conductor's charge is minus what it encloses, the dielectric's f of it.
            // What the molecule's density leaves outside the cavity is not enclosed: the difference, over f, is that
            // charge (with the discretization's error)
            const double expect = -f * Qmol;
            ImGui::Text("Gauss's law:            -f Q_mol = %+.5f e  (Q_mol = %+.4g e)", expect, Qmol);
            if (f > 0) {
                const double outside = (Q - expect) / f;
                ImGui::Text("Charge outside cavity:  %+.5f e  ((Q + f Q_mol) / f)", outside);
                if (ImGui::IsItemHovered()) {
                    ImGui::SetTooltip("By Gauss's law the surface charge is -f times the charge the cavity encloses. Where the\n"
                                      "molecule's density reaches past the cavity, less than Q_mol is enclosed: the difference,\n"
                                      "over f, estimates the charge outside (electrons: negative). Large compared with the\n"
                                      "charges involved, the cavity is too tight for the density (or the grid too coarse).\n"
                                      "Includes the error of the discretization of the surface.");
                }
            }
        }
    }

    // A cavity of no model known: the single values of its group's parent
    void draw_generic_summary(const md_system_t& sys, md_str_t group) {
        ImGui::Text("Tesserae:               %zu", n);
        const size_t slash = md_str_rfind_char(group, '/');
        if (slash == MD_STR_NPOS) return;
        const md_str_t parent = md_str_substr(group, 0, slash);
        for (md_attribute_iter_t it = md_attributes_iter(&sys.attributes, parent); md_attributes_next(&it);) {
            const md_attribute_t* a = it.attr;
            if (!md_str_eq(md_attribute_group(a), parent) || a->format.rank != 0 || a->format.components != 1 || !md_attribute_type_is_numeric(a->format.type)) continue;
            double v = 0.0;
            if (md_attribute_extract_f64(&v, 1, &sys.attributes, a, md_attribute_slice_all(), a->unit) != 1) continue;
            char unit[32];
            double f = 1.0;
            glyphs_unit_print(unit, sizeof(unit), &f, a->unit);
            const md_str_t nm = a->label.len ? a->label : md_attribute_leaf(a);
            ImGui::Text("%.*s: %.4g %s", (int)nm.len, nm.ptr, v * f, unit);
        }
    }

    // ---------------------------------------------------------------------------------------------------------------
    // The distribution
    // ---------------------------------------------------------------------------------------------------------------

    // The weight's column, or -1 for the count
    int weight_column(const Column& x) const {
        if (hist_weight == Weight_Count) return -1;
        if (hist_weight >= 0 && hist_weight < (int)cols.size()) return hist_weight;
        const bool intensive = !(x.flags & (MD_ATTRIBUTE_FLAG_EXTENSIVE | MD_ATTRIBUTE_FLAG_SAMPLING));
        return intensive ? area_col : -1;
    }

    void draw_distribution() {
        const int xi = column_index(hist_x);
        if (xi < 0) {
            ImGui::TextDisabled("No quantities");
            return;
        }
        Column& X = cols[xi];
        const int wi = weight_column(X);

        ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x * 0.4f);
        if (ImGui::BeginCombo("##hist_x", X.name)) {
            for (const Column& c : cols) {
                if (ImGui::Selectable(c.name, c.id == hist_x)) { hist_x = c.id; hist_weight = Weight_Auto; brush = {}; }
            }
            ImGui::EndCombo();
        }
        ImGui::SameLine();
        ImGui::TextUnformatted("weighted by");
        ImGui::SameLine();
        char wlabel[80];
        snprintf(wlabel, sizeof(wlabel), "%s%s", wi < 0 ? "Count" : cols[wi].name, hist_weight == Weight_Auto ? " (auto)" : "");
        ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x * 0.5f);
        if (ImGui::BeginCombo("##hist_w", wlabel)) {
            if (ImGui::Selectable("Auto", hist_weight == Weight_Auto)) hist_weight = Weight_Auto;
            if (ImGui::IsItemHovered()) {
                ImGui::SetTooltip("An intensive quantity (a density, a length) by area where the tesserae have one, so that\n"
                                  "each counts as the surface it is; a total per tessera, or a sampling one, by count");
            }
            if (ImGui::Selectable("Count", hist_weight == Weight_Count)) hist_weight = Weight_Count;
            for (size_t k = 0; k < cols.size(); ++k) {
                if (!(cols[k].flags & MD_ATTRIBUTE_FLAG_EXTENSIVE)) continue;
                if (ImGui::Selectable(cols[k].name, hist_weight == (int)k)) hist_weight = (int)k;
            }
            ImGui::EndCombo();
        }
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("What a tessera adds to its bin: one, or a total per tessera (its area, its charge, ...)");
        }
        ImGui::SameLine();
        ImGui::SetNextItemWidth(-FLT_MIN);
        ImGui::SliderInt("##bins", &hist_bins, 8, 200, "%d bins");

        // The bins over all the tesserae's values, shown
        const double lo = X.lo * X.factor, hi = X.hi * X.factor;
        const double a = MD_MIN(lo, hi), b = (MD_MAX(lo, hi) > MD_MIN(lo, hi)) ? MD_MAX(lo, hi) : MD_MIN(lo, hi) + 1.0;
        const int nb = MD_CLAMP(hist_bins, 1, 1000);
        const double w = (b - a) / nb;
        std::vector<double> xs(nb), all(nb, 0.0), sub(nb, 0.0);
        for (int i = 0; i < nb; ++i) xs[i] = a + (i + 0.5) * w;
        auto bin = [&](double v) { return MD_CLAMP((int)floor((v - a) / w), 0, nb - 1); };
        auto weight = [&](uint32_t j) { return wi < 0 ? 1.0 : cols[wi].v[j] * cols[wi].factor; };
        for (uint32_t j = 0; j < (uint32_t)n; ++j) {
            const double v = X.v[j] * X.factor;
            if (std::isfinite(v)) all[bin(v)] += weight(j);
        }
        for (uint32_t j : passed) {
            const double v = X.v[j] * X.factor;
            if (std::isfinite(v)) sub[bin(v)] += weight(j);
        }

        char xlabel[128], ylabel[128];
        snprintf(xlabel, sizeof(xlabel), X.unit[0] ? "%s (%s)" : "%s", X.name, X.unit);
        if (wi < 0) snprintf(ylabel, sizeof(ylabel), "Tesserae");
        else snprintf(ylabel, sizeof(ylabel), cols[wi].unit[0] ? "%s (%s)" : "%s", cols[wi].name, cols[wi].unit);

        const ImPlotFlags flags = ImPlotFlags_NoBoxSelect | ImPlotFlags_NoMouseText;
        if (ImPlot::BeginPlot("##distribution", ImVec2(-1, ImGui::GetTextLineHeight() * 11), flags)) {
            ImPlot::SetupAxes(xlabel, ylabel, ImPlotAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit);
            ImPlot::SetupLegend(ImPlotLocation_NorthEast, ImPlotLegendFlags_None);
            const bool filtering = filter_active();
            ImPlot::SetNextFillStyle(IMPLOT_AUTO_COL, filtering ? 0.35f : 1.0f);
            ImPlot::PlotBars("All", xs.data(), all.data(), nb, w);
            if (filtering) ImPlot::PlotBars("Passed", xs.data(), sub.data(), nb, w);

            // The range of this quantity: shaded, its edges dragged
            if (Range* r = range_of(hist_x)) {
                double l = r->lo * X.factor, h = r->hi * X.factor;
                const ImPlotRect lim = ImPlot::GetPlotLimits();
                ImPlot::PushPlotClipRect();
                const ImVec2 p0 = ImPlot::PlotToPixels(l, lim.Y.Max), p1 = ImPlot::PlotToPixels(h, lim.Y.Min);
                ImPlot::GetPlotDrawList()->AddRectFilled(p0, p1, IM_COL32(255, 200, 60, 40));
                ImPlot::PopPlotClipRect();
                const ImVec4 col(1.0f, 0.78f, 0.25f, 1.0f);
                bool moved = ImPlot::DragLineX(1, &l, col, 1.5f);
                moved |= ImPlot::DragLineX(2, &h, col, 1.5f);
                if (moved && X.factor != 0.0) set_range(hist_x, l / X.factor, h / X.factor);
            }

            // Brushing (plot_input.h): shift-drag a range, shift-click a bin; shift + right click clears
            const bool hovered = plot_input_hovered();
            const bool shift = ImGui::GetIO().KeyShift;
            const double mx = ImPlot::GetPlotMousePos().x;
            if (!brush.active && hovered && shift && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
                brush.active = true;
                brush.x0 = brush.x1 = mx;
            }
            if (hovered && shift && ImGui::IsMouseClicked(ImGuiMouseButton_Right)) {
                clear_range(hist_x);
            }
            if (brush.active) {
                brush.x1 = mx;
                const bool click = !ImGui::IsMouseDragPastThreshold(ImGuiMouseButton_Left) && fabs(ImPlot::PlotToPixels(brush.x0, 0).x - ImPlot::PlotToPixels(brush.x1, 0).x) < 3.0f;
                if (!click) {
                    const ImPlotRect lim = ImPlot::GetPlotLimits();
                    ImPlot::PushPlotClipRect();
                    const ImVec2 p0 = ImPlot::PlotToPixels(brush.x0, lim.Y.Max), p1 = ImPlot::PlotToPixels(brush.x1, lim.Y.Min);
                    ImPlot::GetPlotDrawList()->AddRectFilled(ImMin(p0, p1), ImMax(p0, p1), IM_COL32(255, 200, 60, 60));
                    ImPlot::PopPlotClipRect();
                }
                if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
                    if (X.factor != 0.0) {
                        if (click) {
                            const int i = bin(brush.x0);
                            set_range(hist_x, (a + i * w) / X.factor, (a + (i + 1) * w) / X.factor);
                        } else {
                            set_range(hist_x, brush.x0 / X.factor, brush.x1 / X.factor);
                        }
                    }
                    brush.active = false;
                }
            }
            if (hovered && !brush.active) {
                const int i = bin(mx);
                if (mx >= a && mx <= b) {
                    ImGui::SetTooltip("%.4g to %.4g %s\nall: %.4g\npassed: %.4g\n\nshift-drag: a range, shift-click: this bin,\nshift + right click: clear", a + i * w, a + (i + 1) * w, X.unit, all[i], sub[i]);
                }
            }
            ImPlot::EndPlot();
        }
    }

    // ---------------------------------------------------------------------------------------------------------------
    // The filter
    // ---------------------------------------------------------------------------------------------------------------

    void draw_filter() {
        const bool sel_empty = md_bitmask_empty(&app->selection.selection_mask);
        ImGui::Checkbox("Only of the selected atoms", &only_selected);
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("The tesserae on the spheres of the atoms selected in the view");
        if (only_selected && sel_empty) {
            ImGui::SameLine();
            ImGui::TextDisabled("(no atoms selected: not applied)");
        }

        int remove = -1;
        for (size_t i = 0; i < ranges.size(); ++i) {
            Range& r = ranges[i];
            Column* c = column(r.id);
            if (!c) continue;
            ImGui::PushID((int)i);
            ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x * 0.35f);
            if (ImGui::BeginCombo("##q", c->name)) {
                for (const Column& o : cols) {
                    if (ImGui::Selectable(o.name, o.id == r.id) && o.id != r.id && !range_of(o.id)) {
                        r.id = o.id;
                        r.lo = o.lo;
                        r.hi = o.hi;
                    }
                }
                ImGui::EndCombo();
            }
            c = column(r.id);
            double l = r.lo * c->factor, h = r.hi * c->factor;
            const float wv = (ImGui::GetContentRegionAvail().x - ImGui::GetFrameHeight() * 2.5f) * 0.5f - ImGui::GetStyle().ItemSpacing.x;
            ImGui::SameLine();
            ImGui::SetNextItemWidth(MD_MAX(wv * 0.5f, 40.0f));
            bool changed = ImGui::InputDouble("##lo", &l, 0, 0, "%.4g");
            ImGui::SameLine();
            ImGui::SetNextItemWidth(MD_MAX(wv * 0.5f, 40.0f));
            changed |= ImGui::InputDouble("##hi", &h, 0, 0, "%.4g");
            if (changed && c->factor != 0.0) { r.lo = MD_MIN(l, h) / c->factor; r.hi = MD_MAX(l, h) / c->factor; }
            ImGui::SameLine();
            ImGui::TextUnformatted(c->unit);
            ImGui::SameLine();
            if (ImGui::SmallButton("x")) remove = (int)i;
            ImGui::PopID();
        }
        if (remove >= 0) ranges.erase(ranges.begin() + remove);

        if (ImGui::SmallButton("+ Range")) {
            for (const Column& c : cols) {
                if (range_of(c.id)) continue;
                ranges.push_back({c.id, c.lo, c.hi});
                break;
            }
        }
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("A range of a quantity the tesserae must lie in (or shift-drag over the distribution)");
        ImGui::SameLine();
        ImGui::BeginDisabled(ranges.empty() && !only_selected);
        if (ImGui::SmallButton("Clear")) { ranges.clear(); only_selected = false; }
        ImGui::EndDisabled();
        ImGui::SameLine();
        ImGui::Checkbox("Mark in the view", &mark);
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("The tesserae passed marked as the selection is, on the first glyph representation of the\n"
                              "cavity shown. Only marked: what the representation draws is its own");
        }

        // What passes, and the totals of the extensive quantities over it
        double area_all = 0, area_sub = 0;
        if (area_col >= 0) {
            for (double v : cols[area_col].v) area_all += v;
            for (uint32_t j : passed) area_sub += cols[area_col].v[j];
        }
        if (area_col >= 0 && area_all > 0) {
            ImGui::Text("Passed: %zu of %zu tesserae, %.1f%% of the area", passed.size(), n, 100.0 * area_sub / area_all);
        } else {
            ImGui::Text("Passed: %zu of %zu tesserae", passed.size(), n);
        }
        if (filter_active() && ImGui::BeginTable("##totals", 3, ImGuiTableFlags_BordersInnerH | ImGuiTableFlags_SizingStretchProp)) {
            ImGui::TableSetupColumn("Total");
            ImGui::TableSetupColumn("Passed");
            ImGui::TableSetupColumn("All");
            ImGui::TableHeadersRow();
            for (const Column& c : cols) {
                if (!(c.flags & MD_ATTRIBUTE_FLAG_EXTENSIVE)) continue;
                double s_all = 0, s_sub = 0;
                for (double v : c.v) if (std::isfinite(v)) s_all += v;
                for (uint32_t j : passed) if (std::isfinite(c.v[j])) s_sub += c.v[j];
                ImGui::TableNextRow();
                ImGui::TableSetColumnIndex(0);
                ImGui::Text(c.unit[0] ? "Σ %s (%s)" : "Σ %s", c.name, c.unit);
                ImGui::TableSetColumnIndex(1);
                ImGui::Text("%.5g", s_sub * c.factor);
                ImGui::TableSetColumnIndex(2);
                ImGui::Text("%.5g", s_all * c.factor);
            }
            ImGui::EndTable();
        }
    }

    // ---------------------------------------------------------------------------------------------------------------
    // The table
    // ---------------------------------------------------------------------------------------------------------------

    enum { Col_Index = 0, Col_Atom = 1, Col_First = 2 };

    double sort_value(uint32_t j, int col) const {
        if (col == Col_Index) return (double)j;
        if (col == Col_Atom) return atom[j] == UINT32_MAX ? DBL_MAX : (double)atom[j];
        const double v = cols[col - Col_First].v[j];
        return std::isfinite(v) ? v : -DBL_MAX;
    }

    void draw_table(ApplicationState& state, const Representation* rep, uint32_t view_hover) {
        const md_system_t& sys = state.mold.sys;
        const int num_cols = Col_First + (int)cols.size();
        const ImGuiTableFlags flags = ImGuiTableFlags_ScrollY | ImGuiTableFlags_ScrollX | ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersOuter | ImGuiTableFlags_BordersV |
                                      ImGuiTableFlags_Resizable | ImGuiTableFlags_Sortable | ImGuiTableFlags_Hideable | ImGuiTableFlags_Reorderable |
                                      ImGuiTableFlags_SizingFixedFit;
        // One table's settings per cavity: their columns are not the same
        const md_str_t group = glyphs_group(sys, points);
        char id[160];
        snprintf(id, sizeof(id), "##tesserae_%.*s", (int)group.len, group.ptr);
        if (!ImGui::BeginTable(id, num_cols, flags)) return;
        ImGui::TableSetupScrollFreeze(1, 1);
        ImGui::TableSetupColumn("#", ImGuiTableColumnFlags_DefaultSort | ImGuiTableColumnFlags_NoHide, 0, Col_Index);
        ImGui::TableSetupColumn("Atom", 0, 0, Col_Atom);
        for (size_t k = 0; k < cols.size(); ++k) {
            const Column& c = cols[k];
            char label[112];
            snprintf(label, sizeof(label), c.unit[0] ? "%s %s" : "%s", c.name, c.unit);
            // The sampling quantities (weights, switching, exponents) are hidden to start with: how the cavity was
            // made, not what it is
            const bool hide = (c.flags & MD_ATTRIBUTE_FLAG_SAMPLING) && !(c.flags & MD_ATTRIBUTE_FLAG_EXTENSIVE);
            ImGui::TableSetupColumn(label, hide ? ImGuiTableColumnFlags_DefaultHide : 0, 0, (ImGuiID)(Col_First + k));
        }
        // The headers, each with its quantity's description
        ImGui::TableNextRow(ImGuiTableRowFlags_Headers);
        for (int ci = 0; ci < num_cols; ++ci) {
            if (!ImGui::TableSetColumnIndex(ci)) continue;
            ImGui::TableHeader(ImGui::TableGetColumnName(ci));
            if (ci >= Col_First && ImGui::IsItemHovered()) {
                const md_attribute_t* a = md_attributes_get(&sys.attributes, cols[ci - Col_First].id);
                if (a && a->description.len) ImGui::SetTooltip("%.*s", (int)a->description.len, a->description.ptr);
            }
        }

        if (ImGuiTableSortSpecs* specs = ImGui::TableGetSortSpecs()) {
            if (specs->SpecsDirty || sort_dirty) {
                order = passed;
                const ImGuiTableSortSpecs* sp = specs;
                std::stable_sort(order.begin(), order.end(), [this, sp](uint32_t a, uint32_t b) {
                    for (int i = 0; i < sp->SpecsCount; ++i) {
                        const ImGuiTableColumnSortSpecs& s = sp->Specs[i];
                        const double va = sort_value(a, (int)s.ColumnUserID);
                        const double vb = sort_value(b, (int)s.ColumnUserID);
                        if (va != vb) return s.SortDirection == ImGuiSortDirection_Ascending ? va < vb : va > vb;
                    }
                    return a < b;
                });
                specs->SpecsDirty = false;
                sort_dirty = false;
            }
        } else if (sort_dirty) {
            order = passed;
            sort_dirty = false;
        }

        // The row of the tessera hovered in the view, when it changed: drawn whatever the scroll, and scrolled to
        int scroll_to = -1;
        if (follow && view_hover != UINT32_MAX && view_hover != view_hover_last && view_hover < n) {
            for (size_t r = 0; r < order.size(); ++r) {
                if (order[r] == view_hover) { scroll_to = (int)r; break; }
            }
        }
        view_hover_last = view_hover;

        ImGuiListClipper clipper;
        clipper.Begin((int)order.size());
        if (scroll_to >= 0) clipper.IncludeItemByIndex(scroll_to);
        while (clipper.Step()) {
            for (int r = clipper.DisplayStart; r < clipper.DisplayEnd; ++r) {
                const uint32_t j = order[r];
                ImGui::TableNextRow();
                ImGui::TableSetColumnIndex(Col_Index);
                char label[32];
                snprintf(label, sizeof(label), "%u##t%u", j + 1, j);
                ImGui::Selectable(label, j == view_hover, ImGuiSelectableFlags_SpanAllColumns | ImGuiSelectableFlags_AllowOverlap);
                if (ImGui::IsItemHovered() && rep) {
                    if (!row_hovered_last && !state.glyph_hover.rep_id) state.selection.highlight_time = ImGui::GetTime();
                    state.glyph_hover_ui.rep_id = rep->node.id;
                    state.glyph_hover_ui.point  = j;
                }
                if (r == scroll_to) ImGui::SetScrollHereY(0.5f);

                if (ImGui::TableSetColumnIndex(Col_Atom) && atom[j] != UINT32_MAX) {
                    const md_str_t sym = md_atomic_number_symbol(md_atom_atomic_number(&sys.atom, atom[j]));
                    ImGui::Text("%.*s%u", (int)sym.len, sym.ptr, atom[j] + 1);
                }
                for (size_t k = 0; k < cols.size(); ++k) {
                    if (!ImGui::TableSetColumnIndex(Col_First + (int)k)) continue;
                    ImGui::Text("%.4g", cols[k].v[j] * cols[k].factor);
                }
            }
        }
        ImGui::EndTable();
    }

    // ---------------------------------------------------------------------------------------------------------------

    void draw_window(ApplicationState& state) {
        // What the window hovers and marks is shown in the view as long as it does: none while it is closed
        state.glyph_hover_ui = {};
        state.glyph_marked = {};
        if (!show_window) {
            row_hovered_last = false;
            return;
        }
        const md_system_t& sys = state.mold.sys;

        md_attribute_id_t sets[16];
        const size_t num_sets = MD_MIN(cavities(sets, MD_COUNTOF(sets), sys), MD_COUNTOF(sets));
        bool known = false;
        for (size_t i = 0; i < num_sets; ++i) known |= sets[i] == points;
        if (!known) {
            reset();
            if (num_sets) points = sets[0];
        }

        ImGui::SetNextWindowSize({ 760, 720 }, ImGuiCond_FirstUseEver);
        if (ImGui::Begin("Tesserae", &show_window, ImGuiWindowFlags_NoFocusOnAppearing)) {
            if (points == MD_ATTRIBUTE_INVALID) {
                ImGui::TextUnformatted("This dataset has no cavity (GOSTSHYP, C-PCM)");
                ImGui::End();
                return;
            }
            update(sys);
            refresh_units();
            apply_filter();

            const md_str_t group = glyphs_group(sys, points);
            if (num_sets > 1) {
                char preview[128];
                snprintf(preview, sizeof(preview), "%.*s", (int)group.len, group.ptr);
                ImGui::SetNextItemWidth(-FLT_MIN);
                if (ImGui::BeginCombo("##cavity", preview)) {
                    for (size_t i = 0; i < num_sets; ++i) {
                        const md_str_t g = glyphs_group(sys, sets[i]);
                        char lbl[128];
                        snprintf(lbl, sizeof(lbl), "%.*s##%zu", (int)g.len, g.ptr, i);
                        if (ImGui::Selectable(lbl, sets[i] == points) && sets[i] != points) {
                            reset();
                            points = sets[i];
                        }
                    }
                    ImGui::EndCombo();
                }
                if (key == 0) {     // switched: read before anything is drawn of it
                    update(sys);
                    refresh_units();
                    apply_filter();
                }
            }

            if (ImGui::CollapsingHeader("Summary", ImGuiTreeNodeFlags_DefaultOpen)) {
                if (md_str_eq(group, GOSTSHYP_GROUP))  draw_gostshyp_summary(sys);
                else if (md_str_eq(group, CPCM_GROUP)) draw_cpcm_summary(sys);
                else                                   draw_generic_summary(sys, group);
            }
            if (ImGui::CollapsingHeader("Distribution", ImGuiTreeNodeFlags_DefaultOpen)) {
                draw_distribution();
            }
            if (ImGui::CollapsingHeader("Filter", ImGuiTreeNodeFlags_DefaultOpen)) {
                draw_filter();
            }
            // The edits above take effect this frame
            apply_filter();

            const Representation* rep = linked_rep(state);
            // The tessera hovered in the view: its row is marked, and followed when asked
            const uint32_t view_hover = (rep && state.glyph_hover.rep_id == rep->node.id) ? state.glyph_hover.point : UINT32_MAX;
            ImGui::Separator();
            ImGui::Checkbox("Follow the view", &follow);
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("Scroll to the tessera under the cursor in the view");
            ImGui::SameLine();
            if (rep) {
                ImGui::TextDisabled("hover a row to mark its patch on '%s'", rep->name);
            } else {
                ImGui::TextDisabled("no glyphs of the tesserae shown to mark them on");
            }
            draw_table(state, rep, view_hover);

            if (rep && mark && filter_active() && !passed.empty()) {
                state.glyph_marked.rep_id = rep->node.id;
                state.glyph_marked.points = passed.data();
                state.glyph_marked.count  = (uint32_t)passed.size();
                state.glyph_marked.key    = passed_key;
            }
        }
        ImGui::End();
        row_hovered_last = state.glyph_hover_ui.rep_id != 0;
    }
};

static Tesserae instance = {};

}  // namespace
