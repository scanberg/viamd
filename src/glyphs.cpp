#include <glyphs.h>
#include <attribute_access.h>
#include <qm_placement.h>
#include <display_units.h>

#include <md_gl.h>
#include <md_system.h>
#include <md_system_state.h>
#include <core/md_common.h>
#include <core/md_hash.h>
#include <core/md_allocator.h>
#include <core/md_vec_math.h>

#include <math.h>
#include <float.h>
#include <vector>
#include <algorithm>

static const double REF_PERCENTILE = 0.99;  // the magnitude a quantity that is not a length or an area maps to its scale at

struct GlyphData {
    md_attribute_id_t points = MD_ATTRIBUTE_INVALID;
    uint64_t source_hash = 0;
    uint32_t num = 0;
    std::vector<double> pos, nrm;           // 3 per point as published: Angstrom, unit (empty: not oriented)

    // Where they are: per point a system atom (system_index), or the QM atoms' frame (atom_index), or as published
    enum Place { AsIs, PerAtom, QmFrame } place = AsIs;
    std::vector<uint32_t> atom_of;          // PerAtom: per point; QmFrame: per QM atom, its system atom
    std::vector<double> qm_xyz;             // QmFrame: 3 per QM atom, Angstrom
    uint64_t placement_hash = 0;

    uint64_t size_hash = 0;
    ColorScaleSpan span = {};
    std::vector<float> radius, height;      // per point: Angstrom, the height signed
    std::vector<float> color_value;         // per point, the colour's quantity (NAN-free: 0 where it has none)
    uint64_t color_hash = 0;

    // What is drawn: a sphere per point, at it, or a cylinder between the points 2i and 2i + 1
    bool cylinders = false;
    md_gl_points_t gl = {};
    uint32_t highlight = UINT32_MAX;        // the point whose glyph has the flag
    uint32_t version = 0;                   // of what was uploaded but the flags
};

// ---------------------------------------------------------------------------
// The point sets and their quantities
// ---------------------------------------------------------------------------

static const md_attribute_t* get(const md_system_t& sys, md_attribute_id_t id) {
    return id != MD_ATTRIBUTE_INVALID ? md_attributes_get(&sys.attributes, id) : nullptr;
}

// A series of `components` values each, of exactly count of them (0: any)
static bool is_series(const md_attribute_t* a, uint32_t components, uint32_t count) {
    return attribute_has_shape(a, 1, components) && (count == 0 || a->format.shape[0] == count);
}

static bool is_length(md_unit_t u) { return md_unit_base_equal(u, md_unit_angstrom()); }
static bool is_area(md_unit_t u)   { return md_unit_base_equal(u, md_unit_pow(md_unit_angstrom(), 2)); }

static const md_attribute_t* coordinate(const md_system_t& sys, md_attribute_id_t points) {
    const md_attribute_t* c = get(sys, points);
    if (!is_series(c, 3, 0) || !is_length(c->unit) || c->format.shape[0] == 0) return nullptr;
    if (!md_str_eq(md_attribute_leaf(c), MD_STR_LIT("coordinate"))) return nullptr;
    return c;
}

static const md_attribute_t* sibling(const md_system_t& sys, const md_attribute_t* c, const char* leaf) {
    return md_attributes_sibling(&sys.attributes, c, md_str_from_cstr(leaf));
}

bool glyphs_is_point_set(const md_system_t& sys, md_attribute_id_t points) {
    return coordinate(sys, points) != nullptr;
}

bool glyphs_is_oriented(const md_system_t& sys, md_attribute_id_t points) {
    const md_attribute_t* c = coordinate(sys, points);
    return c && is_series(sibling(sys, c, "normal"), 3, c->format.shape[0]);
}

md_str_t glyphs_group(const md_system_t& sys, md_attribute_id_t points) {
    const md_attribute_t* c = coordinate(sys, points);
    return c ? md_attribute_group(c) : md_str_t{};
}

size_t glyphs_point_sets(md_attribute_id_t out[], size_t cap, const md_system_t& sys) {
    size_t n = 0;
    for (md_attribute_iter_t it = md_attributes_iter(&sys.attributes, MD_STR_LIT("")); md_attributes_next(&it);) {
        if (md_attribute_is_alias(it.attr) || !coordinate(sys, it.attr->id)) continue;
        if (n < cap) out[n] = it.attr->id;
        n++;
    }
    return n;
}

size_t glyphs_quantities(md_attribute_id_t out[], size_t cap, const md_system_t& sys, md_attribute_id_t points) {
    const md_attribute_t* c = coordinate(sys, points);
    if (!c) return 0;
    const uint32_t count = c->format.shape[0];
    const md_str_t group = md_attribute_group(c);
    size_t n = 0;
    for (md_attribute_iter_t it = md_attributes_iter(&sys.attributes, group); md_attributes_next(&it);) {
        const md_attribute_t* a = it.attr;
        if (md_attribute_is_alias(a) || !md_str_eq(md_attribute_group(a), group) || !is_series(a, 1, count)) continue;
        if (n < cap) out[n] = a->id;
        n++;
    }
    return n;
}

bool glyphs_unit_print(char* buf, size_t cap, double* factor, md_unit_t unit) {
    md_unit_base_t b = unit.base;
    b.dim.length = b.dim.angle = b.dim.count = 0;
    const bool geometric = b.raw_bits == 0;
    double f = 1.0;
    if (geometric) {
        f = display_units::factor_print(buf, cap, unit);
    } else {
        display_units::print(buf, cap, unit);
    }
    if (factor) *factor = f;
    return geometric;
}

bool glyphs_scale_is_factor(const md_system_t& sys, md_attribute_id_t quantity) {
    const md_attribute_t* a = get(sys, quantity);
    return a && (is_length(a->unit) || is_area(a->unit));
}

float glyphs_default_scale(const md_system_t& sys, md_attribute_id_t quantity, bool radius) {
    if (!get(sys, quantity)) return radius ? 0.15f : 0.1f;
    return glyphs_scale_is_factor(sys, quantity) ? 1.0f : (radius ? 0.5f : 0.3f);
}

// The values of a quantity at every point, in its own unit (or, for a size, in Angstrom or Angstrom^2); empty when
// it is none
static std::vector<double> values(const md_system_t& sys, md_attribute_id_t quantity, uint32_t count, md_unit_t unit) {
    const md_attribute_t* a = get(sys, quantity);
    return is_series(a, 1, count) ? attribute_values(sys, a, unit) : std::vector<double>{};
}

static ColorScaleSpan span_of(const std::vector<double>& v) {
    ColorScaleSpan s = {};
    std::vector<double> w;
    w.reserve(v.size());
    for (double x : v) if (isfinite(x)) w.push_back(x);
    if (w.empty()) return s;
    std::sort(w.begin(), w.end());
    s.valid = true;
    s.min = (float)w.front();
    s.max = (float)w.back();
    s.lo  = (float)w[(size_t)(0.01 * (w.size() - 1))];
    s.hi  = (float)w[(size_t)(0.99 * (w.size() - 1))];
    return s;
}

ColorScaleSpan glyphs_quantity_span(const md_system_t& sys, md_attribute_id_t quantity) {
    const md_attribute_t* a = get(sys, quantity);
    return a && is_series(a, 1, 0) ? span_of(values(sys, quantity, a->format.shape[0], a->unit)) : ColorScaleSpan{};
}

void glyphs_scale_for(ColorScale* scale, const md_system_t& sys, md_attribute_id_t quantity) {
    if (!get(sys, quantity)) return;
    const ColorScaleSpan span = glyphs_quantity_span(sys, quantity);
    const bool signed_values = color_scale_span_signed(span);
    scale->symmetric  = signed_values;
    scale->auto_range = true;
    if (signed_values && scale->colormap == COLOR_SCALE_COLORMAP_VIRIDIS) scale->colormap = COLOR_SCALE_COLORMAP_RDBU;
    else if (!signed_values && scale->colormap == COLOR_SCALE_COLORMAP_RDBU) scale->colormap = COLOR_SCALE_COLORMAP_VIRIDIS;
    color_scale_update_range(scale, span);
}

void glyphs_select_color(GlyphRepresentation* g, const md_system_t& sys, md_attribute_id_t quantity) {
    g->color = get(sys, quantity) ? quantity : MD_ATTRIBUTE_INVALID;
    if (!coordinate(sys, g->points) || g->color == MD_ATTRIBUTE_INVALID) return;
    glyphs_scale_for(&g->scale, sys, g->color);
}

void glyphs_select(GlyphRepresentation* g, const md_system_t& sys, md_attribute_id_t points) {
    if (!coordinate(sys, points)) {
        // the first oriented one, else the first
        md_attribute_id_t sets[64];
        const size_t n = MD_MIN(glyphs_point_sets(sets, MD_COUNTOF(sets), sys), MD_COUNTOF(sets));
        points = MD_ATTRIBUTE_INVALID;
        for (size_t i = 0; i < n && points == MD_ATTRIBUTE_INVALID; ++i) if (glyphs_is_oriented(sys, sets[i])) points = sets[i];
        if (points == MD_ATTRIBUTE_INVALID && n > 0) points = sets[0];
    }
    g->points = points;
    g->shape = glyphs_is_oriented(sys, points) ? GlyphShape::Cylinder : GlyphShape::Sphere;
    g->radius = {MD_ATTRIBUTE_INVALID, 0.15f};
    g->height = {MD_ATTRIBUTE_INVALID, 0.1f};
    md_attribute_id_t q[256];
    const size_t nq = MD_MIN(glyphs_quantities(q, MD_COUNTOF(q), sys, points), MD_COUNTOF(q));
    for (size_t i = 0; i < nq; ++i) {
        if (is_area(get(sys, q[i])->unit)) { g->radius = {q[i], 1.0f}; break; }
    }
    // coloured by what the set is about, as its publisher says (MD_ATTRIBUTE_FLAG_PRINCIPAL), else uniform
    md_attribute_id_t color = MD_ATTRIBUTE_INVALID;
    if (const md_attribute_t* p = md_attributes_principal(&sys.attributes, glyphs_group(sys, points))) {
        for (size_t i = 0; i < nq; ++i) if (q[i] == p->id) color = p->id;
    }
    glyphs_select_color(g, sys, color);
}

uint32_t glyphs_point_atom(const md_system_t& sys, md_attribute_id_t points, uint32_t point) {
    const md_attribute_t* c = coordinate(sys, points);
    if (!c || point >= c->format.shape[0]) return UINT32_MAX;
    double v = NAN;
    if (const md_attribute_t* s = sibling(sys, c, "system_index")) {
        if (is_series(s, 1, c->format.shape[0])) md_attribute_extract_f64(&v, 1, &sys.attributes, s, md_attribute_slice_1(point), s->unit);
        return isfinite(v) && v >= 0 && v < (double)sys.atom.count ? (uint32_t)v : UINT32_MAX;
    }
    const md_attribute_t* a = sibling(sys, c, "atom_index");
    if (!is_series(a, 1, c->format.shape[0])) return UINT32_MAX;
    md_attribute_extract_f64(&v, 1, &sys.attributes, a, md_attribute_slice_1(point), a->unit);
    if (!isfinite(v) || v < 0) return UINT32_MAX;
    const uint32_t qm = (uint32_t)v;
    const md_attribute_t* map = md_attributes_find(&sys.attributes, MD_STR_LIT("qm/atom/system_index"));
    double s = qm;
    if (map && is_series(map, 1, 0) && qm < map->format.shape[0]) md_attribute_extract_f64(&s, 1, &sys.attributes, map, md_attribute_slice_1(qm), map->unit);
    return isfinite(s) && s >= 0 && s < (double)sys.atom.count ? (uint32_t)s : UINT32_MAX;
}

double glyphs_value(const md_system_t& sys, md_attribute_id_t quantity, uint32_t point) {
    const md_attribute_t* a = get(sys, quantity);
    if (!is_series(a, 1, 0) || point >= a->format.shape[0]) return NAN;
    double v = NAN;
    if (md_attribute_extract_f64(&v, 1, &sys.attributes, a, md_attribute_slice_1(point), a->unit) != 1) return NAN;
    return v;
}

// ---------------------------------------------------------------------------
// Reading and placing
// ---------------------------------------------------------------------------

// What the points are read from: the group's attributes and the QM atoms', by id and version
static uint64_t source_hash(const md_system_t& sys, md_attribute_id_t points) {
    uint64_t h = md_hash64(&points, sizeof(points), 0x9e3779b97f4a7c15ull);
    const md_attribute_t* c = coordinate(sys, points);
    if (!c) return h;
    const char* leaves[] = {"coordinate", "normal", "system_index", "atom_index"};
    for (const char* leaf : leaves) {
        const md_attribute_t* a = sibling(sys, c, leaf);
        const uint64_t v[2] = {a ? (uint64_t)a->id : 0, a ? md_attributes_version(&sys.attributes, a->id) : 0};
        h = md_hash64(v, sizeof(v), h);
    }
    const md_str_t qm[] = {MD_STR_LIT("qm/atom/coordinate"), MD_STR_LIT("qm/atom/system_index")};
    for (const md_str_t& p : qm) {
        const md_attribute_t* a = md_attributes_find(&sys.attributes, p);
        const uint64_t v[2] = {a ? (uint64_t)a->id : 0, a ? md_attributes_version(&sys.attributes, a->id) : 0};
        h = md_hash64(v, sizeof(v), h);
    }
    return h;
}

static bool read_points(GlyphData* d, const md_system_t& sys, md_attribute_id_t points) {
    const md_attribute_t* c = coordinate(sys, points);
    if (!c) return false;
    const uint32_t n = c->format.shape[0];
    d->points = points;
    d->num = n;
    d->pos = attribute_values(sys, c, md_unit_angstrom());
    if (d->pos.size() != 3 * (size_t)n) return false;
    if (const md_attribute_t* nr = sibling(sys, c, "normal"); is_series(nr, 3, n)) d->nrm = attribute_values(sys, nr, md_unit_none());
    d->place = GlyphData::AsIs;
    if (const md_attribute_t* s = sibling(sys, c, "system_index"); is_series(s, 1, n)) {
        std::vector<double> v = values(sys, s->id, n, s->unit);
        d->atom_of.resize(n);
        for (uint32_t j = 0; j < n; ++j) d->atom_of[j] = j < v.size() && v[j] >= 0 ? (uint32_t)v[j] : UINT32_MAX;
        d->place = GlyphData::PerAtom;
    } else if (const md_attribute_t* a = sibling(sys, c, "atom_index"); is_series(a, 1, n)) {
        const md_attribute_t* q = md_attributes_find(&sys.attributes, MD_STR_LIT("qm/atom/coordinate"));
        if (is_series(q, 3, 0)) {
            const uint32_t m = q->format.shape[0];
            d->qm_xyz = attribute_values(sys, q, md_unit_angstrom());
            if (d->qm_xyz.size() == 3 * (size_t)m) {
                const md_attribute_t* map = md_attributes_find(&sys.attributes, MD_STR_LIT("qm/atom/system_index"));
                std::vector<double> v = is_series(map, 1, m) ? values(sys, map->id, m, map->unit) : std::vector<double>{};
                d->atom_of.resize(m);
                for (uint32_t i = 0; i < m; ++i) d->atom_of[i] = v.empty() ? i : (v[i] >= 0 ? (uint32_t)v[i] : UINT32_MAX);
                d->place = GlyphData::QmFrame;
            }
        }
    }
    return true;
}

// A point and its normal where they are now (world, Angstrom), as read (p, q: as published, in and out), placed by pl
// (QmFrame: made by place_frame)
static void place_frame(QmPlacement* pl, const GlyphData* d, const md_system_state_t& state) {
    if (d->place == GlyphData::QmFrame) {
        qm_place(pl, d->qm_xyz.data(), (uint32_t)d->atom_of.size(), state.xyz, state.num_atoms, d->atom_of.data(), 1.0);
    }
}

static void place_point(const GlyphData* d, const QmPlacement& pl, const md_system_state_t& state, uint32_t j, double p[3], double q[3]) {
    if (d->place == GlyphData::QmFrame) {
        double pp[3], qq[3];
        qm_place_point(pl, p, pp);
        qm_place_dir(pl, q, qq);
        for (int k = 0; k < 3; ++k) { p[k] = pp[k]; q[k] = qq[k]; }
    } else if (d->place == GlyphData::PerAtom) {
        const uint32_t i = d->atom_of[j];
        if (state.xyz && i < state.num_atoms) { p[0] = state.xyz[i].x; p[1] = state.xyz[i].y; p[2] = state.xyz[i].z; }
    }
}

// The glyphs where they are now (world, Angstrom): a sphere's centre, or the ends of a cylinder, from its point along the normal
static void upload_placed(GlyphData* d, const md_system_state_t& state) {
    const uint32_t n = d->num;
    QmPlacement pl;
    place_frame(&pl, d, state);
    std::vector<md_float3_t> xyz;
    xyz.reserve((d->cylinders ? 2 : 1) * (size_t)n);
    for (uint32_t j = 0; j < n; ++j) {
        double p[3] = {d->pos[3 * j], d->pos[3 * j + 1], d->pos[3 * j + 2]};
        double q[3] = {0, 0, 0};
        if (!d->nrm.empty()) for (int k = 0; k < 3; ++k) q[k] = d->nrm[3 * j + k];
        place_point(d, pl, state, j, p, q);
        xyz.push_back({(float)p[0], (float)p[1], (float)p[2]});
        if (!d->cylinders) continue;
        // Of no height it still has a length, as a disc
        const double h = copysign(MD_MAX(fabs(d->height[j]), 1.0e-3), d->height[j]);
        const double l = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
        if (l > 0.0) for (int k = 0; k < 3; ++k) q[k] /= l; else q[2] = 1.0;
        xyz.push_back({(float)(p[0] + h * q[0]), (float)(p[1] + h * q[1]), (float)(p[2] + h * q[2])});
    }
    md_gl_points_set_xyz(&d->gl, xyz.data(), xyz.size(), NULL);
}

std::vector<float> glyphs_place_points(const md_system_t& sys, const md_system_state_t& state, md_attribute_id_t points) {
    GlyphData d;
    if (!read_points(&d, sys, points) || d.num == 0) return {};
    QmPlacement pl;
    place_frame(&pl, &d, state);
    std::vector<float> out(3 * (size_t)d.num);
    for (uint32_t j = 0; j < d.num; ++j) {
        double p[3] = {d.pos[3 * j], d.pos[3 * j + 1], d.pos[3 * j + 2]};
        double q[3] = {0, 0, 0};
        place_point(&d, pl, state, j, p, q);
        for (int k = 0; k < 3; ++k) out[3 * j + k] = (float)p[k];
    }
    return out;
}

uint64_t glyphs_placement_hash(const md_system_t& sys, const md_system_state_t& state, md_attribute_id_t points) {
    uint64_t h = source_hash(sys, points);
    const md_attribute_t* c = coordinate(sys, points);
    if (!c || !state.xyz) return h;
    // the atoms they are on or of: of the QM atoms (qm/atom/system_index), or the points' own
    const md_attribute_t* map = sibling(sys, c, "system_index");
    if (!map) map = md_attributes_find(&sys.attributes, MD_STR_LIT("qm/atom/system_index"));
    if (map && is_series(map, 1, 0)) {
        const std::vector<double> v = attribute_values(sys, map, map->unit);
        for (double x : v) {
            if (x >= 0 && x < (double)state.num_atoms) h = md_hash64(&state.xyz[(size_t)x], sizeof(md_float3_t), h);
        }
    }
    return h;
}

// The magnitude of the q-quantile of the values
static double quantile_magnitude(const std::vector<double>& v, double q) {
    std::vector<double> w;
    w.reserve(v.size());
    for (double x : v) if (isfinite(x)) w.push_back(fabs(x));
    if (w.empty()) return 0.0;
    const size_t k = MD_MIN(w.size() - 1, (size_t)(q * (double)w.size()));
    std::nth_element(w.begin(), w.begin() + k, w.end());
    return w[k];
}

// A size (Angstrom) of each point from a mapping, by the quantity's unit (glyphs.h); a height keeps its sign
static void sizes(std::vector<float>* out, const md_system_t& sys, uint32_t n, const GlyphMapping& m, bool radius) {
    out->assign(n, m.scale);
    const md_attribute_t* a = get(sys, m.quantity);
    if (!is_series(a, 1, n)) return;
    if (is_length(a->unit) || is_area(a->unit)) {
        const bool area = is_area(a->unit);
        const std::vector<double> v = values(sys, m.quantity, n, area ? md_unit_pow(md_unit_angstrom(), 2) : md_unit_angstrom());
        for (uint32_t j = 0; j < n && j < v.size(); ++j) {
            const double x = isfinite(v[j]) ? v[j] : 0.0;
            const double s = area ? copysign(sqrt(fabs(x) / MD_PI), x) : x;
            (*out)[j] = (float)(m.scale * (radius ? fabs(s) : s));
        }
        return;
    }
    const std::vector<double> v = values(sys, m.quantity, n, a->unit);
    const double ref = quantile_magnitude(v, REF_PERCENTILE);
    for (uint32_t j = 0; j < n && j < v.size(); ++j) {
        const double x = ref > 0 && isfinite(v[j]) ? v[j] / ref : 0.0;
        (*out)[j] = (float)(m.scale * (radius ? sqrt(fabs(x)) : x));
    }
}

// The sizes and the values of the colour, as they are mapped, and what does not depend on where the points are uploaded
static void upload_sizes(GlyphData* d, const md_system_t& sys, const GlyphRepresentation& g) {
    const uint32_t n = d->num;
    sizes(&d->radius, sys, n, g.radius, true);
    sizes(&d->height, sys, n, g.height, false);

    d->span = {};
    d->color_value.assign(n, 0.0f);
    if (const md_attribute_t* c = get(sys, g.color); is_series(c, 1, n)) {
        const std::vector<double> v = values(sys, g.color, n, c->unit);
        for (uint32_t j = 0; j < n && j < v.size(); ++j) d->color_value[j] = isfinite(v[j]) ? (float)v[j] : 0.0f;
        d->span = span_of(v);
    }

    // Either end of a cylinder has its radius, and picks as its point
    const uint32_t ends = d->cylinders ? 2 : 1;
    std::vector<float>    radius(ends * (size_t)n);
    std::vector<uint32_t> pick(ends * (size_t)n);
    for (uint32_t i = 0; i < ends * n; ++i) {
        radius[i] = d->radius[i / ends];
        pick[i]   = i / ends;
    }
    md_gl_points_set_radius(&d->gl, radius.data(), radius.size());
    md_gl_buffer_set(&d->gl.pick, MD_GL_U32, pick.size(), pick.data());

    // The flags are of as many points as there were
    md_gl_buffer_free(&d->gl.flags);
    md_gl_subset_free(&d->gl.marked);
    d->highlight = UINT32_MAX;
}

static void upload_colors(GlyphData* d, const GlyphRepresentation& g) {
    const uint32_t GREY  = 0x00BFBFBF;
    const uint32_t alpha = g.unlit ? 1 : 255;   // 1: the colour as it is (md_gl_gbuffer.h)
    const uint32_t ends  = d->cylinders ? 2 : 1;
    std::vector<uint32_t> color(ends * (size_t)d->num);
    for (uint32_t i = 0; i < ends * d->num; ++i) {
        const uint32_t c = g.color == MD_ATTRIBUTE_INVALID ? GREY : color_scale_color_u32(g.scale, d->color_value[i / ends]);
        color[i] = (c & 0x00FFFFFF) | (alpha << 24);
    }
    md_gl_buffer_set(&d->gl.color, MD_GL_RGBA8, color.size(), color.data());
}

// ---------------------------------------------------------------------------
// Update
// ---------------------------------------------------------------------------

static uint64_t size_hash(const md_system_t& sys, const GlyphRepresentation& g) {
    uint64_t h = md_hash64(&g.radius, sizeof(g.radius), 0);
    h = md_hash64(&g.height, sizeof(g.height), h);
    h = md_hash64(&g.color, sizeof(g.color), h);
    const md_attribute_id_t ids[3] = {g.radius.quantity, g.height.quantity, g.color};
    for (md_attribute_id_t id : ids) {
        const uint64_t v = id != MD_ATTRIBUTE_INVALID ? md_attributes_version(&sys.attributes, id) : 0;
        h = md_hash64(&v, sizeof(v), h);
    }
    return h;
}

static uint64_t color_hash(const GlyphRepresentation& g) {
    uint64_t h = md_hash64(&g.color, sizeof(g.color), 0);
    h = md_hash64(&g.scale.colormap, sizeof(g.scale.colormap), h);
    h = md_hash64(&g.scale.range_beg, sizeof(g.scale.range_beg), h);
    h = md_hash64(&g.scale.range_end, sizeof(g.scale.range_end), h);
    return md_hash64(&g.unlit, sizeof(g.unlit), h);
}

bool glyphs_update(GlyphRepresentation* g, const md_system_t& sys, const md_system_state_t& state) {
    if (!coordinate(sys, g->points)) return false;
    if (!g->data) g->data = new GlyphData();
    GlyphData* d = g->data;

    const uint64_t h = source_hash(sys, g->points);
    if (h != d->source_hash) {
        md_gl_points_free(&d->gl);
        *d = GlyphData{};
        d->source_hash = h;
        if (!read_points(d, sys, g->points)) return false;
    }
    if (d->num == 0) return false;

    // The sizes, and the values of the colours, when their mapping (or what it maps) or the shape changed: then all of it
    const uint64_t sh = size_hash(sys, *g);
    const bool cylinders = g->shape == GlyphShape::Cylinder && !d->nrm.empty();
    const bool all = sh != d->size_hash || cylinders != d->cylinders || !d->gl.xyz.id;
    if (all) {
        d->size_hash = sh;
        d->cylinders = cylinders;
        upload_sizes(d, sys, *g);
    }
    // Placed on the atoms as they are
    uint64_t ph = (uint64_t)d->place + 1;
    if (d->place != GlyphData::AsIs && state.xyz) {
        for (uint32_t i : d->atom_of) {
            if (i < state.num_atoms) ph = md_hash64(&state.xyz[i], sizeof(md_float3_t), ph);
        }
    }
    if (all || ph != d->placement_hash) {
        d->placement_hash = ph;
        upload_placed(d, state);
        d->version++;
    }
    // Coloured by the scale, whose range may follow the values
    color_scale_update_range(&g->scale, d->span);
    const uint64_t ch = color_hash(*g);
    if (all || ch != d->color_hash) {
        d->color_hash = ch;
        upload_colors(d, *g);
        d->version++;
    }
    return true;
}

void glyphs_invalidate(GlyphRepresentation* g) {
    if (g->data) g->data->source_hash = 0;
}

void glyphs_free(GlyphRepresentation* g) {
    if (!g->data) return;
    md_gl_points_free(&g->data->gl);
    delete g->data;
    g->data = nullptr;
}

ColorScaleSpan glyphs_span(const GlyphRepresentation& g) {
    return g.data ? g.data->span : ColorScaleSpan{};
}

uint64_t glyphs_hash(const GlyphRepresentation& g) {
    uint64_t h = md_hash64(&g.points, sizeof(g.points), 0);
    h = md_hash64(&g.radius, sizeof(g.radius), h);
    h = md_hash64(&g.height, sizeof(g.height), h);
    h = md_hash64(&g.color, sizeof(g.color), h);
    h = md_hash64(&g.shape, sizeof(g.shape), h);
    h = md_hash64(&g.scale, sizeof(g.scale), h);
    h = md_hash64(&g.unlit, sizeof(g.unlit), h);
    if (g.data) h = md_hash64(&g.data->version, sizeof(g.data->version), h);
    return h;
}

uint32_t glyphs_count(const GlyphRepresentation& g) { return g.data ? g.data->num : 0; }

// ---------------------------------------------------------------------------
// Drawing
// ---------------------------------------------------------------------------

bool glyphs_batch(md_gl_batch_t* out, const GlyphRepresentation& g, uint32_t pick) {
    // With flat ends, of the radius of its points
    static const md_gl_stick_style_t cylinder = { .shape = MD_GL_STICK_CONE, .radius = 1.0f };

    const GlyphData* d = g.data;
    if (!d || d->num == 0 || !d->gl.xyz.id) return false;
    *out = {};
    out->kind        = d->cylinders ? MD_GL_STICKS : MD_GL_SPHERES;
    out->count       = d->num;
    out->points      = d->gl;
    out->pick_points = pick;
    out->pick_prims  = UINT32_MAX;
    if (d->cylinders) {
        out->sticks.styles      = &cylinder;
        out->sticks.style_count = 1;
        out->sticks.radius      = 1.0f;
    } else {
        out->spheres.scale = 1.0f;
    }
    return true;
}

void glyphs_set_highlight(GlyphRepresentation* g, uint32_t point) {
    GlyphData* d = g->data;
    if (!d || d->gl.count == 0 || point == d->highlight) return;
    d->highlight = point;
    const uint32_t ends = d->cylinders ? 2 : 1;
    std::vector<uint8_t> flags(d->gl.count, 0);
    for (uint32_t e = 0; e < ends && point < d->num; ++e) flags[ends * point + e] = MD_GL_FLAG_HIGHLIGHTED;
    md_gl_points_set_flags(&d->gl, flags.data(), flags.size(), md_get_heap_allocator());
}
