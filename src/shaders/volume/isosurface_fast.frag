#version 410 core

// Isosurface raycaster, fast mode. The exact mode, which intersects every cell the ray passes through, is
// isosurface.frag; what both share is in isosurface.glsl.
//
// Marches the density volume at one sample per voxel along the ray, finds where the ray crosses each
// isovalue and refines the crossing on the trilinear field, so the position of a crossing does not depend
// on where the samples happen to fall (no jitter, no temporal accumulation needed). What is not found is
// a surface the ray enters and leaves within one step: thinner than a voxel along the ray, which happens
// at grazing silhouettes. Every crossing is shaded with the model and light of the deferred compose pass,
// and the result is written as premultiplied linear radiance + coverage, to be blended over the HDR
// scene before tone mapping. Opaque surfaces go into the G-buffer instead (OPAQUE), which lights them.
//
// Membership: a point is INSIDE isosurface i when the density is on the far side of its value from
// zero, d >= v for v >= 0 and d <= v for v < 0. Crossing a surface toggles membership of exactly that
// surface, and the optical densities of the surfaces enclosing the ray attenuate it in between: what lies
// in them fades with the depth beneath the surface to the colour of the surface (medium_radiance).
//
// Empty space: when u_use_proxy is set, the nearest and farthest depths of the blocks that can hold a
// surface (block_proxy.vert) narrow the ray to the part that can see one, and pixels whose ray meets no
// such block are discarded before any sampling.

#define u_samples_per_voxel u_block_size    // which the exact mode has in its place

const int REFINE_STEPS = 2;   // regula falsi iterations per crossing

// Where along [pa, pb] (as a fraction) the field crosses v, given the values at the ends on opposite
// sides of it. Regula falsi on the trilinear field, then a final linear estimate within the bracket.
float refine_crossing(vec3 pa, vec3 pb, float da, float db, float v) {
    float a  = 0.0;
    float b  = 1.0;
    float fa = da - v;
    float fb = db - v;
    for (int i = 0; i < REFINE_STEPS; ++i) {
        float denom = fa - fb;
        if (denom == 0.0) break;
        float t  = a + (b - a) * fa / denom;
        float ft = sample_volume(mix(pa, pb, t)) - v;
        if (ft == 0.0) return t;        // on it; also keeps a bracket end from landing on the value
        if ((ft < 0.0) == (fa < 0.0)) {
            a  = t;
            fa = ft;
        } else {
            b  = t;
            fb = ft;
        }
    }
    float denom = fa - fb;
    return (denom != 0.0) ? a + (b - a) * fa / denom : 0.5 * (a + b);
}

void main() {
    vec2 ndc = (gl_FragCoord.xy * u_inv_res) * 2.0 - 1.0;
    vec3 p0, ray;
    if (!clip_ray(ndc, p0, ray)) discard;
    float len = length(ray);
    if (len < 1e-6) discard;

    vec3  dir   = ray / len;
    vec3  dim   = vec3(textureSize(u_tex_volume, 0));
    int   n     = max(1, int(ceil(len * length(dir * dim) * u_samples_per_voxel)));
    vec3  dp    = ray / float(n);
    float ext_step = length(mat3(u_model_to_view) * dp) * u_optical_scale;  // extinction per unit tau over one step
    vec3  V     = -normalize(mat3(u_model_to_view) * dir);

#if defined(USE_FIELD)
    isoline_init(ndc);
#endif

    float d0 = sample_volume(p0);
    uint inside = 0u;
    for (int i = 0; i < MAX_ISO; ++i) g_medium[i] = vec3(0.0);
    for (int i = 0; i < u_iso_count; ++i) {
        if (is_inside(d0, u_iso_values[i])) {
            // The ray starts in it (the eye or the edge of the volume is inside): the colour there, as if it faced the eye
            inside |= (1u << uint(i));
            if (u_iso_tau[i] > 0.0) g_medium[i] = medium_radiance(surface_color(p0, i).rgb, V, V);
        }
    }
    vec3  medium;
    float tau = tau_inside(inside, medium);

    vec3  L = vec3(0.0);
    float T = 1.0;
    vec3  pa = p0;

    for (int s = 1; s <= n; ++s) {
        vec3  pb = p0 + dp * float(s);
        float d1 = sample_volume(pb);

        uint crossed = 0u;
        for (int i = 0; i < u_iso_count; ++i) {
            if (is_inside(d0, u_iso_values[i]) != is_inside(d1, u_iso_values[i])) crossed |= (1u << uint(i));
        }

        if (crossed == 0u) {
            if (tau > 0.0) absorb(L, T, tau * ext_step, medium);
        } else {
            // Locate every crossing in this step and take them in order along the ray
            float frac[MAX_ISO];
            int   idx[MAX_ISO];
            int   m = 0;
            for (int i = 0; i < u_iso_count; ++i) {
                if ((crossed & (1u << uint(i))) == 0u) continue;
                float f = clamp(refine_crossing(pa, pb, d0, d1, u_iso_values[i]), 0.0, 1.0);
                int j = m;
                while (j > 0 && frac[j - 1] > f) {
                    frac[j] = frac[j - 1];
                    idx[j]  = idx[j - 1];
                    --j;
                }
                frac[j] = f;
                idx[j]  = i;
                ++m;
            }

            float last = 0.0;
            for (int h = 0; h < m; ++h) {
                if (tau > 0.0) absorb(L, T, tau * ext_step * (frac[h] - last), medium);
                last = frac[h];

                int  i  = idx[h];
                vec3 ph = mix(pa, pb, frac[h]);
#if defined(OPAQUE)
                ph = smooth_hit(ph, dp, u_iso_values[i]);
#endif
                vec3 N = surface_normal(ph, V);
                vec4 c = surface_color(ph, i);
                vec3 color = c.rgb;     // without the lines
#if defined(USE_FIELD)
                if (g_lines) c = surface_isolines(c, ph, N);
#endif
#if defined(OPAQUE)
                if (c.a >= CUTOUT) {
                    write_surface(ph, N, c.rgb);
                    return;
                }
#else
                add_surface(L, T, c.rgb, c.a, N, V);
#endif

                inside ^= (1u << uint(i));
                if ((inside & (1u << uint(i))) != 0u && u_iso_tau[i] > 0.0) g_medium[i] = medium_radiance(color, N, V);
                tau = tau_inside(inside, medium);
            }
            if (tau > 0.0) absorb(L, T, tau * ext_step * (1.0 - last), medium);
        }

        if (T < T_MIN) break;
        pa = pb;
        d0 = d1;
    }

#if defined(OPAQUE)
    discard;
#else
    out_color = vec4(L, 1.0 - T);
#endif
}
