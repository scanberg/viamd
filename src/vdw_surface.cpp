#include <vdw_surface.h>
#include <glyphs.h>
#include <attribute_access.h>

#include <gfx/gl.h>
#include <gfx/gl_utils.h>

#include <md_system.h>
#include <md_system_state.h>
#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_hash.h>
#include <core/md_point_field.h>
#include <core/md_sphere_union.h>
#include <core/md_vec_math.h>

#include <imgui.h>

#include <math.h>
#include <vector>

struct VdwSurfaceData {
    // The spheres of the atoms shown, by the index of the atom
    std::vector<uint32_t> atom_colors;      // per atom of the system, as the representation computed them
    uint64_t colors_version = 0;
    uint64_t sphere_hash = 0;
    md_sphere_union_t       spheres = {};
    md_gl_surface_spheres_t gl_spheres = {};
    std::vector<uint32_t>   traced_colors;

    // The points colouring it
    uint64_t point_hash = 0;
    md_point_field_t        field = {};
    md_gl_surface_points_t  gl_points = {};

    GLuint colormap_tex = 0;
    int    colormap = -1;
    uint32_t version = 0;
};

static const md_attribute_t* get(const md_system_t& sys, md_attribute_id_t id) {
    return id != MD_ATTRIBUTE_INVALID ? md_attributes_get(&sys.attributes, id) : nullptr;
}

// G/leaf of the group a is in
static const md_attribute_t* sibling(const md_system_t& sys, const md_attribute_t* a, const char* leaf) {
    if (!a) return nullptr;
    char path[256];
    const md_str_t g = md_attribute_group(a);
    snprintf(path, sizeof(path), "%.*s/%s", (int)g.len, g.ptr, leaf);
    return md_attributes_find(&sys.attributes, md_str_from_cstr(path));
}

// The point set of a quantity: G/coordinate of its group G
static md_attribute_id_t points_of(const md_system_t& sys, md_attribute_id_t quantity) {
    const md_attribute_t* c = sibling(sys, get(sys, quantity), "coordinate");
    return c && glyphs_is_point_set(sys, c->id) ? c->id : MD_ATTRIBUTE_INVALID;
}

static bool is_length_series(const md_attribute_t* a, size_t count) {
    return attribute_has_shape(a, 1, 1) && (count == 0 || a->format.shape[0] == count) && md_unit_base_equal(a->unit, md_unit_angstrom());
}

size_t vdw_surface_radii_sets(md_attribute_id_t out[], size_t cap, const md_system_t& sys) {
    const size_t num_qm = attribute_count(sys, MD_STR_LIT("qm/atom/coordinate"));
    size_t n = 0;
    if (num_qm == 0) return 0;
    for (md_attribute_iter_t it = md_attributes_iter(&sys.attributes, MD_STR_LIT("")); md_attributes_next(&it);) {
        const md_attribute_t* a = it.attr;
        if (md_attribute_is_alias(a) || !md_str_eq(md_attribute_leaf(a), MD_STR_LIT("sphere_radius")) || !is_length_series(a, num_qm)) continue;
        if (n < cap) out[n] = a->id;
        n++;
    }
    return n;
}

size_t vdw_surface_quantities(md_attribute_id_t out[], size_t cap, const md_system_t& sys) {
    md_attribute_id_t sets[64];
    const size_t ns = MD_MIN(glyphs_point_sets(sets, MD_COUNTOF(sets), sys), MD_COUNTOF(sets));
    size_t n = 0;
    for (size_t s = 0; s < ns; ++s) {
        md_attribute_id_t q[256];
        const size_t nq = MD_MIN(glyphs_quantities(q, MD_COUNTOF(q), sys, sets[s]), MD_COUNTOF(q));
        for (size_t i = 0; i < nq; ++i) {
            const md_attribute_t* a = get(sys, q[i]);
            const md_str_t leaf = md_attribute_leaf(a);
            if (md_str_eq(leaf, MD_STR_LIT("atom_index")) || md_str_eq(leaf, MD_STR_LIT("system_index"))) continue;
            if (a->flags & (MD_ATTRIBUTE_FLAG_EXTENSIVE | MD_ATTRIBUTE_FLAG_SAMPLING)) continue;
            if (n < cap) out[n] = q[i];
            n++;
        }
    }
    return n;
}

void vdw_surface_select_quantity(VdwSurfaceRepresentation* v, const md_system_t& sys, md_attribute_id_t quantity) {
    v->quantity = points_of(sys, quantity) != MD_ATTRIBUTE_INVALID ? quantity : MD_ATTRIBUTE_INVALID;
    if (v->quantity != MD_ATTRIBUTE_INVALID) glyphs_scale_for(&v->color_scale, sys, v->quantity);
}

bool vdw_surface_select_cavity(VdwSurfaceRepresentation* v, const md_system_t& sys, md_attribute_id_t radii) {
    const md_attribute_t* r = get(sys, radii);
    if (!r || !is_length_series(r, attribute_count(sys, MD_STR_LIT("qm/atom/coordinate")))) return false;
    v->radii = radii;
    // coloured by the principal quantity of a point set beside it (G/sphere_radius beside G/tessera/...)
    md_attribute_id_t q[256];
    const size_t nq = MD_MIN(vdw_surface_quantities(q, MD_COUNTOF(q), sys), MD_COUNTOF(q));
    const md_str_t group = md_attribute_group(r);
    md_attribute_id_t pick = MD_ATTRIBUTE_INVALID;
    for (size_t i = 0; i < nq && pick == MD_ATTRIBUTE_INVALID; ++i) {
        const md_attribute_t* a = get(sys, q[i]);
        if ((a->flags & MD_ATTRIBUTE_FLAG_PRINCIPAL) && md_str_begins_with(a->path, group)) pick = q[i];
    }
    vdw_surface_select_quantity(v, sys, pick);
    return true;
}

void vdw_surface_set_colors(VdwSurfaceRepresentation* v, const uint32_t* colors, size_t count) {
    if (!v->data) v->data = new VdwSurfaceData();
    v->data->atom_colors.assign(colors, colors + count);
    v->data->colors_version++;
}

static GLuint colormap_texture(VdwSurfaceData* d, int colormap) {
    if (d->colormap_tex && d->colormap == colormap) return d->colormap_tex;
    uint32_t pixels[256];
    md_colormap_write(pixels, 256, (md_colormap_t)colormap);
    if (!d->colormap_tex) {
        gl::init_texture_2D(&d->colormap_tex, 256, 1, GL_RGBA8);
        glBindTexture(GL_TEXTURE_2D, d->colormap_tex);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        glBindTexture(GL_TEXTURE_2D, 0);
    }
    gl::set_texture_2D_data(d->colormap_tex, 0, pixels, GL_RGBA8);
    d->colormap = colormap;
    return d->colormap_tex;
}

// ---------------------------------------------------------------------------
// The spheres
// ---------------------------------------------------------------------------

// Each atom's radius: of the QM atoms' series (by qm/atom/system_index), or the van der Waals radius times the scale;
// 0 for none
static std::vector<float> radii(const VdwSurfaceRepresentation& v, const md_system_t& sys) {
    const size_t n = sys.atom.count;
    std::vector<float> r(n, 0.0f);
    if (const md_attribute_t* a = get(sys, v.radii)) {
        const std::vector<double> qr = attribute_values(sys, a, md_unit_angstrom());
        const std::vector<double> map = attribute_values(sys, MD_STR_LIT("qm/atom/system_index"), md_unit_none(), 1, qr.size());
        for (size_t i = 0; i < qr.size(); ++i) {
            const double s = map.empty() ? (double)i : map[i];
            if (s >= 0 && s < (double)n && isfinite(qr[i])) r[(size_t)s] = (float)qr[i];
        }
        return r;
    }
    for (size_t i = 0; i < n; ++i) r[i] = md_atom_radius(&sys.atom, i) * v.scale;
    return r;
}

static void update_spheres(VdwSurfaceRepresentation* v, const md_system_t& sys, const md_system_state_t& state) {
    VdwSurfaceData* d = v->data;
    const size_t n = MD_MIN((size_t)sys.atom.count, d->atom_colors.size());
    uint64_t h = md_hash64(&d->colors_version, sizeof(d->colors_version), 0);
    h = md_hash64(&v->scale, sizeof(v->scale), h);
    h = md_hash64(&v->radii, sizeof(v->radii), h);
    const uint64_t rv = v->radii != MD_ATTRIBUTE_INVALID ? md_attributes_version(&sys.attributes, v->radii) : 0;
    h = md_hash64(&rv, sizeof(rv), h);
    if (state.xyz) {
        for (size_t i = 0; i < n && i < state.num_atoms; ++i) {
            if (d->atom_colors[i] >> 24) h = md_hash64(&state.xyz[i], sizeof(md_float3_t), h);
        }
    }
    if (h == d->sphere_hash) return;
    d->sphere_hash = h;

    const std::vector<float> r = radii(*v, sys);
    std::vector<md_float4_t> s(n, md_float4_t{});       // no radius: not shown
    std::vector<uint32_t> colors(n);
    for (size_t i = 0; i < n && state.xyz && i < state.num_atoms; ++i) {
        colors[i] = d->atom_colors[i] | 0xFF000000u;    // the surface has one opacity
        if (d->atom_colors[i] >> 24) s[i] = md_float4_from_float3(state.xyz[i], r[i]);
    }
    md_sphere_union_free(&d->spheres);
    md_sphere_union_init(&d->spheres, s.data(), n, md_get_heap_allocator());
    md_gl_surface_spheres_set(&d->gl_spheres, &d->spheres);
    md_gl_surface_spheres_set_colors(&d->gl_spheres, colors.data(), n);
    d->version++;
}

// The colour of a sphere as a whole, coloured by the points: the mean of theirs, each by how much its Gaussian has of the sphere's
// surface. fallback: of one that none reaches
static uint32_t mean_color(const VdwSurfaceRepresentation& v, md_float4_t sphere, uint32_t fallback) {
    const md_point_field_t& f = v.data->field;
    int lo[3], hi[3];
    for (int k = 0; k < 3; ++k) {
        const float reach = sphere.w + f.cell_size;
        lo[k] = MD_CLAMP((int)floorf((sphere.elem[k] - reach - f.origin.elem[k]) / f.cell_size), 0, f.dim[k] - 1);
        hi[k] = MD_CLAMP((int)floorf((sphere.elem[k] + reach - f.origin.elem[k]) / f.cell_size), 0, f.dim[k] - 1);
    }
    float sum[3] = {}, weight = 0.0f;
    for (int z = lo[2]; z <= hi[2]; ++z) for (int y = lo[1]; y <= hi[1]; ++y) {
        const size_t row = ((size_t)z * f.dim[1] + y) * f.dim[0];
        for (uint32_t i = f.cell_offset[row + lo[0]]; i < f.cell_offset[row + hi[0] + 1]; ++i) {
            const md_float4_t p = f.point[2 * (size_t)i], w = f.point[2 * (size_t)i + 1];
            const float off = md_float3_distance(md_float3_from_float4(p), md_float3_from_float4(sphere)) - sphere.w;
            const float g = w.x * expf(-w.y * off * off);
            if (!(g > 0.0f)) continue;
            const ImVec4 c = ImGui::ColorConvertU32ToFloat4(color_scale_color_u32(v.color_scale, p.w));
            sum[0] += g * c.x;  sum[1] += g * c.y;  sum[2] += g * c.z;
            weight += g;
        }
    }
    return weight > 0.0f ? ImGui::ColorConvertFloat4ToU32(ImVec4(sum[0] / weight, sum[1] / weight, sum[2] / weight, 1.0f)) : fallback;
}

static bool colored_by_points(const VdwSurfaceRepresentation& v) {
    return v.quantity != MD_ATTRIBUTE_INVALID && v.data->field.count > 0;
}

bool vdw_surface_spheres(md_gl_rt_spheres_t* out, const VdwSurfaceRepresentation& v) {
    VdwSurfaceData* d = v.data;
    if (!d || d->spheres.count == 0) return false;
    const bool by_points = colored_by_points(v);
    const uint32_t alpha = v.opacity >= 0.999f ? 255 : (uint32_t)(MD_CLAMP(v.opacity, 0.0f, 0.99f) * 255.0f + 0.5f);
    d->traced_colors.resize(d->spheres.count);
    for (size_t i = 0; i < d->traced_colors.size(); ++i) {
        const uint32_t own = d->atom_colors[d->spheres.index[i]];
        d->traced_colors[i] = ((by_points ? mean_color(v, d->spheres.sphere[i], own) : own) & 0xFFFFFFu) | alpha << 24;
    }
    *out = {.surface = &d->spheres, .color = d->traced_colors.data()};
    return true;
}

// ---------------------------------------------------------------------------
// The points
// ---------------------------------------------------------------------------

static std::vector<float> to_float(const std::vector<double>& v) {
    std::vector<float> f(v.size());
    for (size_t i = 0; i < v.size(); ++i) f[i] = (float)v[i];
    return f;
}

static void update_points(VdwSurfaceRepresentation* v, const md_system_t& sys, const md_system_state_t& state) {
    VdwSurfaceData* d = v->data;
    const md_attribute_t* q = get(sys, v->quantity);
    const md_attribute_id_t points = points_of(sys, v->quantity);
    uint64_t h = md_hash64(&v->quantity, sizeof(v->quantity), 0);
    if (q) {
        h = md_hash64(&v->smoothing, sizeof(v->smoothing), h);
        const uint64_t qv = md_attributes_version(&sys.attributes, v->quantity);
        h = md_hash64(&qv, sizeof(qv), h);
        const uint64_t ph = glyphs_placement_hash(sys, state, points);
        h = md_hash64(&ph, sizeof(ph), h);
    }
    if (h == d->point_hash) return;
    d->point_hash = h;

    const std::vector<float> xyz = q ? glyphs_place_points(sys, state, points) : std::vector<float>{};
    const size_t n = xyz.size() / 3;
    const md_attribute_t* c = get(sys, points);
    const std::vector<float> value    = n ? to_float(attribute_values(sys, q, q->unit)) : std::vector<float>{};
    const std::vector<float> area     = n ? to_float(attribute_values(sys, sibling(sys, c, "area"), md_unit_pow(md_unit_angstrom(), 2))) : std::vector<float>{};
    const std::vector<float> exponent = n ? to_float(attribute_values(sys, sibling(sys, c, "exponent"), md_unit_inv(md_unit_pow(md_unit_angstrom(), 2)))) : std::vector<float>{};
    const md_point_field_desc_t desc = {
        .xyz       = (const md_float3_t*)xyz.data(),
        .value     = value.data(),
        .area      = area.size() == n ? area.data() : nullptr,
        .exponent  = exponent.size() == n ? exponent.data() : nullptr,
        .count     = value.size() == n ? n : 0,
        .smoothing = v->smoothing,
    };
    md_point_field_free(&d->field);
    md_point_field_init(&d->field, &desc, md_get_heap_allocator());
    md_gl_surface_points_set(&d->gl_points, &d->field);
    d->version++;
}

bool vdw_surface_update(VdwSurfaceRepresentation* v, const md_system_t& sys, const md_system_state_t& state) {
    if (!v->data) v->data = new VdwSurfaceData();
    if (v->data->atom_colors.empty()) return false;
    update_spheres(v, sys, state);
    update_points(v, sys, state);
    if (v->quantity != MD_ATTRIBUTE_INVALID) color_scale_update_range(&v->color_scale, vdw_surface_span(*v));
    return v->data->spheres.count > 0;
}

void vdw_surface_invalidate(VdwSurfaceRepresentation* v) {
    if (!v->data) return;
    v->data->sphere_hash = 0;
    v->data->point_hash = 0;
}

void vdw_surface_free(VdwSurfaceRepresentation* v) {
    if (!v->data) return;
    md_gl_surface_spheres_free(&v->data->gl_spheres);
    md_gl_surface_points_free(&v->data->gl_points);
    if (v->data->colormap_tex) gl::free_texture(&v->data->colormap_tex);
    md_sphere_union_free(&v->data->spheres);
    md_point_field_free(&v->data->field);
    delete v->data;
    v->data = nullptr;
}

ColorScaleSpan vdw_surface_span(const VdwSurfaceRepresentation& v) {
    if (!v.data || !colored_by_points(v)) return {};
    // Of the values as they are shown: smoothed, of the points that take part
    const md_value_span_t& s = v.data->field.span;
    return {.valid = true, .min = s.min, .max = s.max, .lo = s.lo, .hi = s.hi};
}

uint64_t vdw_surface_hash(const VdwSurfaceRepresentation& v) {
    uint64_t h = md_hash64(&v.scale, sizeof(v.scale), 0);
    h = md_hash64(&v.radii, sizeof(v.radii), h);
    h = md_hash64(&v.quantity, sizeof(v.quantity), h);
    h = md_hash64(&v.color_scale, sizeof(v.color_scale), h);
    h = md_hash64(&v.smoothing, sizeof(v.smoothing), h);
    h = md_hash64(&v.opacity, sizeof(v.opacity), h);
    const ColorScaleIsolines& l = v.isolines;
    h = md_hash64(&l.show, sizeof(l.show), h);
    h = md_hash64(&l.count, sizeof(l.count), h);
    h = md_hash64(l.values, sizeof(l.values[0]) * (size_t)MD_CLAMP(l.count, 0, MD_GL_ISOLINES_MAX), h);
    h = md_hash64(&l.width, sizeof(l.width), h);
    h = md_hash64(&l.hover, sizeof(l.hover), h);
    if (l.hover) h = md_hash64(&l.hover_value, sizeof(l.hover_value), h);
    if (v.data) h = md_hash64(&v.data->version, sizeof(v.data->version), h);
    return h;
}

bool vdw_surface_describe(md_gl_surface_t* out, const VdwSurfaceRepresentation& v, uint32_t atom_base, const md_gl_isolines_t& isolines) {
    VdwSurfaceData* d = v.data;
    if (!d || d->spheres.count == 0) return false;
    const bool by_points = colored_by_points(v);
    *out = {
        .spheres         = &d->gl_spheres,
        .pick            = atom_base,
        .model           = md_float4x4_ident(),
        .color           = {1.0f, 1.0f, 1.0f, v.opacity},
        .coloring        = by_points ? MD_GL_SURFACE_POINT_FIELD : MD_GL_SURFACE_SPHERE_COLOR,
        .field_colormap  = by_points ? colormap_texture(d, v.color_scale.colormap) : 0,
        .points          = &d->gl_points,
        .field_range_beg = v.color_scale.range_beg,
        .field_range_end = v.color_scale.range_end,
        .isolines        = isolines,
    };
    return true;
}
