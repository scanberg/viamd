#include "color_utils.h"

#include <core/md_allocator.h>
#include <core/md_vec_math.h>
#include <md_system.h>

#include <math.h>
#include <vector>

void color_atoms_uniform(uint32_t* colors, size_t count, uint32_t color) {
    for (size_t i = 0; i < count; ++i) {
        colors[i] = color;
    }
}

void filter_colors(uint32_t* colors, size_t num_colors, md_bitset_t mask) {
    for (size_t i = 0; i < num_colors; ++i) {
        colors[i] &= 0x00FFFFFFU;
    }

    md_bitset_iter_t it = md_bitset_iter(mask);
    while (md_bitset_iter_next(&it)) {
        uint64_t idx = it.idx;
        colors[idx] = 0xFF000000U | (colors[idx] & 0x00FFFFFFU);
    }
}

void scale_saturation(uint32_t* colors, md_bitset_t mask, float scale) {
    md_bitset_iter_t it = md_bitset_iter(mask);
    while (md_bitset_iter_next(&it)) {
        const uint32_t i = it.idx;
        colors[i] = scale_saturation(colors[i], scale);
    }
}

void scale_saturation(uint32_t* colors, size_t count, float scale) {
    for (size_t i = 0; i < count; ++i) {
        colors[i] = scale_saturation(colors[i], scale);
    }
}

void tint_colors(uint32_t* colors, size_t count, uint32_t tint_color, float tint_strength, float saturation) {
    const float t = MD_CLAMP(tint_strength, 0.0f, 1.0f);
    const float s = MD_CLAMP(saturation, 0.0f, 1.0f);

    md_float4_t tint_rgba = convert_color(tint_color);
    md_float3_t tint_lab = linear_srgb_to_oklab(md_float3_from_float4(tint_rgba));

    const float L_coeff  = 0.1f * t;
    const float ab_coeff = 1.0f * t;

    for (size_t i = 0; i < count; ++i) {
        md_float4_t rgba = convert_color(colors[i]);
        md_float3_t lab = linear_srgb_to_oklab(md_float3_from_float4(rgba));

        // First apply tint.
        lab.x = lab.x * (1.0f - L_coeff)  + tint_lab.x * L_coeff;
        lab.y = lab.y * (1.0f - ab_coeff) + tint_lab.y * ab_coeff;
        lab.z = lab.z * (1.0f - ab_coeff) + tint_lab.z * ab_coeff;

        // Then apply saturation independently by scaling chroma in OKLab.
        lab.y *= s;
        lab.z *= s;

        md_float3_t out_rgb = oklab_to_linear_srgb(lab);
        colors[i] = convert_color(md_float4_from_float3(out_rgb, rgba.w));
    }
}

void tint_colors(md_float4_t* colors, size_t count, md_float4_t tint_color, float tint_strength, float saturation) {
    const float t = MD_CLAMP(tint_strength, 0.0f, 1.0f);
    const float s = MD_CLAMP(saturation, 0.0f, 1.0f);
    md_float3_t tint_lab = linear_srgb_to_oklab(md_float3_from_float4(tint_color));
    const float L_coeff = 0.1f * t;
    const float ab_coeff = 1.0f * t;
    for (size_t i = 0; i < count; ++i) {
        md_float4_t rgba = colors[i];
        md_float3_t lab = linear_srgb_to_oklab(md_float3_from_float4(rgba));
        // First apply tint.
        lab.x = lab.x * (1.0f - L_coeff) + tint_lab.x * L_coeff;
        lab.y = lab.y * (1.0f - ab_coeff) + tint_lab.y * ab_coeff;
        lab.z = lab.z * (1.0f - ab_coeff) + tint_lab.z * ab_coeff;
        // Then apply saturation independently by scaling chroma in OKLab.
        lab.y *= s;
        lab.z *= s;
        md_float3_t out_rgb = oklab_to_linear_srgb(lab);
        colors[i] = md_float4_from_float3(out_rgb, rgba.w);
    }
}
// ## Optimized categorical colors

md_float3_t oklch_to_srgb_mapped(float L, float C, float h) {
    L = MD_CLAMP(L, 0.0f, 1.0f);
    C = MD_MAX(C, 0.0f);
    const float ang = h * 2.0f * (float)MD_PI;
    const float ca = cosf(ang);
    const float sa = sinf(ang);
    const auto linear = [&](float c) { return oklab_to_linear_srgb(md_float3_t{L, c * ca, c * sa}); };
    const auto in_gamut = [](md_float3_t v) {
        const float eps = 1.0e-4f;
        return v.x >= -eps && v.y >= -eps && v.z >= -eps && v.x <= 1.0f + eps && v.y <= 1.0f + eps && v.z <= 1.0f + eps;
    };

    md_float3_t lin = linear(C);
    if (!in_gamut(lin)) {
        // The grey of the lightness is in gamut, the chroma in between is found by bisection
        float lo = 0.0f, hi = C;
        lin = linear(0.0f);
        for (int i = 0; i < 24; ++i) {
            const float mid = 0.5f * (lo + hi);
            const md_float3_t m = linear(mid);
            if (in_gamut(m)) { lo = mid; lin = m; } else { hi = mid; }
        }
    }
    return linear_srgb_to_srgb(lin);
}

namespace {

// Machado, Oliveira and Fernandes 2009: deuteranopia of severity 1, in linear sRGB
constexpr float deutan_matrix[3][3] = {
    { 0.367322f, 0.860646f, -0.227968f},
    { 0.280085f, 0.672501f,  0.047413f},
    {-0.011820f, 0.042940f,  0.968881f},
};

struct OptColor {
    float L = 0, C = 0, h = 0;  // The color shown, OKLCH (h in turns)
    md_float3_t srgb = {};           // The color shown
    md_float3_t lab = {};            // Its OKLab
    md_float3_t cvd = {};            // The OKLab of what a deuteranope sees
};

inline md_float3_t shown_from_stored(uint32_t stored, bool linear_input) {
    const md_float4_t c = convert_color(stored);
    const md_float3_t rgb = {c.x, c.y, c.z};
    // Taken as a linear reflectance, the value is shown as its encoding
    return linear_input ? linear_srgb_to_srgb(rgb) : rgb;
}

inline uint32_t stored_from_shown(md_float3_t srgb, bool linear_input) {
    const md_float3_t rgb = linear_input ? srgb_to_linear_srgb(srgb) : srgb;
    return convert_color(md_float4_t{rgb.x, rgb.y, rgb.z, 1.0f});
}

void set_shown(OptColor& c, md_float3_t srgb) {
    c.srgb = srgb;
    c.lab = srgb_to_oklab(srgb);
    const md_float3_t lin = srgb_to_linear_srgb(srgb);
    md_float3_t d;
    d.x = deutan_matrix[0][0] * lin.x + deutan_matrix[0][1] * lin.y + deutan_matrix[0][2] * lin.z;
    d.y = deutan_matrix[1][0] * lin.x + deutan_matrix[1][1] * lin.y + deutan_matrix[1][2] * lin.z;
    d.z = deutan_matrix[2][0] * lin.x + deutan_matrix[2][1] * lin.y + deutan_matrix[2][2] * lin.z;
    c.cvd = linear_srgb_to_oklab(md_float3_clamp_f(d, 0.0f, 1.0f));
}

void set_lch(OptColor& c, float L, float C, float h) {
    c.L = L; c.C = C; c.h = h - floorf(h);
    set_shown(c, oklch_to_srgb_mapped(c.L, c.C, c.h));
}

inline float distance(md_float3_t a, md_float3_t b) {
    const md_float3_t d = a - b;
    return sqrtf(d.x * d.x + d.y * d.y + d.z * d.z);
}

// A small deterministic generator, the same colors for the same input on every platform
struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed * 0x9E3779B97F4A7C15ull + 0x632BE59BD9B4E019ull) {}
    uint64_t next() { s ^= s >> 12; s ^= s << 25; s ^= s >> 27; return s * 0x2545F4914F6CDD1Dull; }
    float uniform() { return (float)(next() >> 40) * (1.0f / 16777216.0f); }
    float normal() {
        const float u1 = MD_MAX(uniform(), 1.0e-7f);
        const float u2 = uniform();
        return sqrtf(-2.0f * logf(u1)) * cosf(2.0f * (float)MD_PI * u2);
    }
};

}  // namespace

ColorOptimizeResult optimize_colors(ColorOptimizeItem* items, size_t count, const ColorOptimizeDesc& desc) {
    ColorOptimizeResult result = {};
    if (!items || count == 0) return result;

    const float Lmin  = MD_CLAMP(MD_MIN(desc.lightness_min, desc.lightness_max), 0.0f, 1.0f);
    const float Lmax  = MD_CLAMP(MD_MAX(desc.lightness_min, desc.lightness_max), 0.0f, 1.0f);
    const float Cmin  = MD_MAX(0.0f, MD_MIN(desc.chroma_min, desc.chroma_max));
    const float Cmax  = MD_MAX(desc.chroma_min, desc.chroma_max);
    const float drift_max = MD_MAX(desc.max_drift, 0.0f);
    const float snap  = 0.01f;  // A pulled color which moved less than this (not a visible change) keeps its color
    const float tau   = 0.01f;  // The softness of the smallest distance which is pushed up
    const float wc    = MD_MAX(desc.cvd_weight, 0.0f);
    const double floor_term = exp(-(double)MD_MAX(desc.enough_distance, 0.0f) / (double)tau);

    // The colors which move, each of one item or of the pulled items of one color, which are meant alike. Fixed items
    // of one color are one too: they are not kept apart from each other.
    struct Unit {
        size_t first = 0;
        float weight = 0.0f;
        float pull = 0.0f;
        bool fixed = false;
    };
    std::vector<Unit> units;
    std::vector<size_t> unit_of(count);
    for (size_t i = 0; i < count; ++i) {
        const ColorOptimizeItem& it = items[i];
        const bool shared = it.fixed || it.pull > 0.0f;
        size_t u = units.size();
        if (shared) {
            for (size_t v = 0; v < units.size(); ++v) {
                const Unit& un = units[v];
                const ColorOptimizeItem& f = items[un.first];
                if (un.fixed == it.fixed && (un.fixed || un.pull > 0.0f) && f.color == it.color) { u = v; break; }
            }
        }
        if (u == units.size()) {
            Unit un;
            un.first = i;
            un.fixed = it.fixed;
            units.push_back(un);
        }
        units[u].weight += MD_MAX(it.weight, 0.0f);
        units[u].pull = it.fixed ? 0.0f : MD_MAX(units[u].pull, it.pull);
        unit_of[i] = u;
    }
    const size_t n = units.size();

    std::vector<OptColor> c(n), c0(n);
    double wsum = 0.0;
    for (const Unit& u : units) wsum += u.weight;

    // The band of each free color: one of a large share of the weight is held lighter and calmer
    std::vector<float> lo_L(n, Lmin), hi_C(n, Cmax);
    if (desc.calm_dominant && wsum > 0.0) {
        for (size_t i = 0; i < n; ++i) {
            const float share = (float)(units[i].weight / wsum);
            const float dominance = MD_MIN(1.0f, 2.0f * share);   // From none to full as the share goes to a half
            lo_L[i] = Lmin + (Lmax - Lmin) * 0.8f * dominance;
            hi_C[i] = MD_MAX(Cmin, Cmax * (1.0f - 0.6f * dominance));
        }
    }

    std::vector<size_t> moving;
    for (size_t i = 0; i < n; ++i) {
        set_shown(c[i], shown_from_stored(items[units[i].first].color, desc.linear_input));
        const md_float3_t lab = c[i].lab;
        c[i].L = lab.x;
        c[i].C = sqrtf(lab.y * lab.y + lab.z * lab.z);
        c[i].h = atan2f(lab.z, lab.y) / (2.0f * (float)MD_PI);
        c[i].h -= floorf(c[i].h);
        c0[i] = c[i];
        if (units[i].fixed) continue;
        moving.push_back(i);
        if (units[i].pull > 0.0f) continue;     // Starts where it is

        const float L = MD_CLAMP(c[i].L, lo_L[i], Lmax);
        const float C = MD_CLAMP(c[i].C, Cmin, hi_C[i]);
        float h = c[i].h;
        // Free colors which start out alike (types of one hashed color, or which have none) are spread over the hues first
        for (size_t j = 0; j < i; ++j) {
            if (distance(lab, c0[j].lab) < 0.02f) {
                h = h + 0.618034f * (float)moving.size();
                break;
            }
        }
        set_lch(c[i], L, C, h);
    }

    // Each pair, unless both are fixed, has a term exp(-e / tau), e being its distance (normal vision and deuteranopia).
    // Every pair counts the same: a rare category (a heteroatom, a ligand) is told apart as much as a common one, and in
    // a small area that takes no less of a difference. A free color moves when the sum of its terms goes down: -tau log of the sum is a
    // soft minimum of the e, which it pushes up. A pulled color is drawn back to where it started: it moves when the
    // soft minimum of the e which are not enough, -tau log(floor + sum of max(term - floor, 0)), goes up by more than
    // what the move costs, its pull times how much further it is from where it started. Nothing is gained when no pair
    // is too close, and then it moves back only.
    const auto pair_term = [&](const OptColor& a, const OptColor& b, size_t i, size_t j) -> double {
        if (units[i].fixed && units[j].fixed) return 0.0;
        const float d = (distance(a.lab, b.lab) + wc * distance(a.cvd, b.cvd)) / (1.0f + wc);
        return exp(-(double)d / (double)tau);
    };
    const auto crowding = [&](double t) { return MD_MAX(t - floor_term, 0.0); };

    if (!moving.empty() && n > 1) {
        std::vector<double> term(n * n, 0.0);
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = i + 1; j < n; ++j) {
                term[i * n + j] = term[j * n + i] = pair_term(c[i], c[j], i, j);
            }
        }
        const auto total_crowding = [&]() {
            double sum = 0.0;
            for (size_t i = 0; i < n; ++i) {
                for (size_t j = i + 1; j < n; ++j) sum += crowding(term[i * n + j]);
            }
            return sum;
        };
        double S = total_crowding();

        Rng rng(desc.seed);
        std::vector<double> trial(n, 0.0);
        const uint64_t total = MD_MIN((uint64_t)desc.moves_per_item * moving.size(), (uint64_t)120000);
        for (uint64_t m = 0; m < total; ++m) {
            const size_t k = moving[rng.next() % moving.size()];
            const float a = 1.0f - 0.85f * (float)m / (float)total;    // Steps shrink as it settles
            const bool pulled = units[k].pull > 0.0f;

            // Drawn before they are used: MD_CLAMP evaluates its arguments more than once
            const float nL = rng.normal(), nC = rng.normal(), nh = rng.normal();
            OptColor cand = c[k];
            if (pulled) {
                // Near where it started, of any lightness and chroma
                const float L = MD_CLAMP(c[k].L + nL * 0.02f * a, 0.0f, 1.0f);
                const float C = MD_MAX(c[k].C + nC * 0.015f * a, 0.0f);
                set_lch(cand, L, C, c[k].h + nh * 0.03f * a);
                if (distance(cand.lab, c0[k].lab) > drift_max) continue;
            } else {
                const float L0 = c[k].L + nL * 0.04f * a;
                const float C0 = c[k].C + nC * 0.025f * a;
                const float L = MD_CLAMP(L0, lo_L[k], Lmax);
                const float C = MD_CLAMP(C0, Cmin, hi_C[k]);
                set_lch(cand, L, C, c[k].h + nh * 0.06f * a);
            }
            // The chroma asked for beyond the gamut is not kept: what is shown is all there is
            cand.C = MD_MIN(cand.C, sqrtf(cand.lab.y * cand.lab.y + cand.lab.z * cand.lab.z) + 1.0e-4f);

            double before = 0.0, after = 0.0, crowd_before = 0.0, crowd_after = 0.0;
            for (size_t j = 0; j < n; ++j) {
                if (j == k) continue;
                trial[j] = pair_term(cand, c[j], k, j);
                before += term[k * n + j];
                after  += trial[j];
                crowd_before += crowding(term[k * n + j]);
                crowd_after  += crowding(trial[j]);
            }
            bool accept = after <= before;
            if (pulled) {
                const double rest = MD_MAX(S - crowd_before, 0.0);
                const double cost = (double)units[k].pull * (distance(cand.lab, c0[k].lab) - distance(c[k].lab, c0[k].lab));
                accept = floor_term + rest + crowd_after <= (floor_term + rest + crowd_before) * exp(-cost / (double)tau);
            }
            if (accept) {
                c[k] = cand;
                for (size_t j = 0; j < n; ++j) {
                    if (j == k) continue;
                    term[k * n + j] = term[j * n + k] = trial[j];
                }
                S = S - crowd_before + crowd_after;
                if ((m & 1023) == 0) S = total_crowding();
            }
        }
    }

    for (size_t i = 0; i < count; ++i) {
        const size_t u = unit_of[i];
        if (units[u].fixed) continue;
        if (units[u].pull > 0.0f && distance(c[u].lab, c0[u].lab) < snap) continue;    // Keeps its color exactly
        const uint32_t color = stored_from_shown(c[u].srgb, desc.linear_input);
        if (color != items[i].color) {
            items[i].color = color;
            result.num_moved += 1;
        }
    }
    // What is reported is what is stored
    for (size_t u = 0; u < n; ++u) {
        set_shown(c[u], shown_from_stored(items[units[u].first].color, desc.linear_input));
    }

    float min_d = 1.0e9f;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            if (units[i].fixed && units[j].fixed) continue;
            min_d = MD_MIN(min_d, distance(c[i].lab, c[j].lab));
        }
    }
    result.min_distance = min_d < 1.0e9f ? min_d : 0.0f;
    return result;
}
