#version 410 core

// Isosurface raycaster: of the volumes meshes are not made from. Its uniforms are in
// isosurface.glsl, the shading it shares with the meshes is mdlib's (md_gl_surface_glsl).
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

// -----------------------------------------------------------------------------
// The raycasters: the ray, the field and the surfaces along the ray
// -----------------------------------------------------------------------------

#if defined(OPAQUE)
// The surfaces are opaque, and drawn into the G-buffer (md_gl_gbuffer.h) with the opaque geometry: the first one the
// ray meets, with its depth. Where its colour volume has no colour to give (no atom near) it is cut out.
const float CUTOUT = 0.5;

void write_surface(vec3 p, vec3 N, vec3 color) {
    vec3 x = (u_model_to_view * vec4(p, 1.0)).xyz;
    vec4 c = u_view_to_clip * vec4(x, 1.0);
    gl_FragDepth = c.z / c.w;
    write_gbuffer(x, vec3(0.0), N, vec4(color, 1.0), 0xFFFFFFFFu);
}
#else
layout(location = 0) out vec4 out_color;
#endif

const float T_MIN = 0.005;      // early ray termination: below this transmittance the ray is opaque

vec3 unproject(vec2 ndc_xy, float depth) {
    vec4 p = u_clip_to_model * vec4(ndc_xy, depth * 2.0 - 1.0, 1.0);
    return p.xyz / p.w;
}

// The part of the pixel's ray that can meet a surface, p0 + t * ray with t in [0, 1] (model space): from the near plane to the
// opaque scene (or the far plane), clipped to the clip box and to the block proxy's span. False if there is none
bool clip_ray(vec2 ndc, out vec3 p0, out vec3 ray) {
    ivec2 px = ivec2(gl_FragCoord.xy);
    p0  = vec3(0.0);
    ray = vec3(0.0);

    float proxy_entry = 0.0;
    float proxy_exit  = 1.0;
    if (u_use_proxy > 0.5) {
        proxy_exit = texelFetch(u_tex_exit, px, 0).r;
        if (proxy_exit <= 0.0) return false;    // the ray meets no block that can hold a surface
        if (u_entry_from_near < 0.5) {
            proxy_entry = texelFetch(u_tex_entry, px, 0).r;
        }
    }

    // Reversed in the G-buffer, not in the proxy's
    float depth = (u_use_depth > 0.5) ? 1.0 - texelFetch(u_tex_depth, px, 0).r : 1.0;
    if (proxy_entry >= depth) return false;
    vec3 pn  = unproject(ndc, 0.0);
    vec3 pf  = unproject(ndc, depth);
    vec3 seg = pf - pn;

    vec3 inv_seg = 1.0 / mix(seg, vec3(1e-20), equal(seg, vec3(0.0)));
    vec3 t0   = (u_clip_min - pn) * inv_seg;
    vec3 t1   = (u_clip_max - pn) * inv_seg;
    vec3 tmin = min(t0, t1);
    vec3 tmax = max(t0, t1);
    float s0 = max(max(tmin.x, tmin.y), max(tmin.z, 0.0));
    float s1 = min(min(tmax.x, tmax.y), min(tmax.z, 1.0));

    if (u_use_proxy > 0.5) {
        // The proxy span as parameters on the same segment, widened by half a voxel so that depth
        // quantization cannot start a ray just past a surface that touches a block face
        vec3  dim    = vec3(textureSize(u_tex_volume, 0));
        float margin = 0.5 / max(length(seg * dim), 1e-6);
        float inv_ss = 1.0 / max(dot(seg, seg), 1e-30);
        if (proxy_entry > 0.0) {
            s0 = max(s0, dot(unproject(ndc, proxy_entry) - pn, seg) * inv_ss - margin);
        }
        if (proxy_exit < depth) {
            s1 = min(s1, dot(unproject(ndc, proxy_exit) - pn, seg) * inv_ss + margin);
        }
    }
    if (s0 >= s1) return false;

    p0  = pn + seg * s0;
    ray = seg * (s1 - s0);
    return true;
}

float sample_volume(vec3 p) {
    return texture(u_tex_volume, p).r;
}

#if defined(OPAQUE)
// The filtered field is linear between its voxels, and its surfaces are faceted at their scale: not seen in the shading,
// whose normals are smooth, but in the shadows and the occlusion, which are found from the depth. So the hit at p is
// moved along the ray (step, a voxel of it) onto the surface of value v of the field with its curvature between the
// voxels: linear interpolation is off by u (1 - u) / 2 of the second difference along each axis.
vec3 smooth_hit(vec3 p, vec3 step, float v) {
    vec3  dim = vec3(textureSize(u_tex_volume, 0));
    vec3  e   = 1.0 / dim;
    vec3  u   = fract(p * dim - 0.5);
    float f   = sample_volume(p);
    vec3  d2  = vec3(
        sample_volume(p + vec3(e.x, 0.0, 0.0)) + sample_volume(p - vec3(e.x, 0.0, 0.0)),
        sample_volume(p + vec3(0.0, e.y, 0.0)) + sample_volume(p - vec3(0.0, e.y, 0.0)),
        sample_volume(p + vec3(0.0, 0.0, e.z)) + sample_volume(p - vec3(0.0, 0.0, e.z))) - 2.0 * f;
    float r = v - (f - dot(0.5 * u * (1.0 - u), d2));
    float g = 0.5 * (sample_volume(p + step) - sample_volume(p - step));     // its change per step
    return (abs(r) < abs(g)) ? p + step * clamp(r / g, -0.5, 0.5) : p;       // grazing: left where it is
}
#endif

bool is_inside(float d, float v) {
    return (v >= 0.0) ? (d >= v) : (d <= v);
}

// The gradient along the view axes: its direction is the view space normal, no transform needed. Taken from the filtered field
// a voxel apart, which keeps the normals continuous across the cells
vec3 gradient_view(vec3 p) {
    vec3 dx = u_grad_offsets[0].xyz;
    vec3 dy = u_grad_offsets[1].xyz;
    vec3 dz = u_grad_offsets[2].xyz;
    return vec3(
        sample_volume(p + dx) - sample_volume(p - dx),
        sample_volume(p + dy) - sample_volume(p - dy),
        sample_volume(p + dz) - sample_volume(p - dz));
}

// The normal of the surface at p, turned toward the eye (V)
vec3 surface_normal(vec3 p, vec3 V) {
    vec3  N  = gradient_view(p);
    float nl = length(N);
    N = (nl > 1e-20) ? N / nl : V;
    return (dot(N, V) < 0.0) ? -N : N;
}

vec4 surface_color(vec3 p, int i) {
    vec4 base = u_iso_colors[i];
#if defined(USE_COLOR_VOLUME)
    return base * texture(u_tex_color_volume, p);
#elif defined(USE_FIELD)
    float f = texture(u_tex_field, p).r;
    float t = clamp((f - u_field_beg) * u_field_inv_ext, 0.0, 1.0);
    return base * vec4(texture(u_tex_field_colormap, vec2(t, 0.5)).rgb, 1.0);
#else
    return base;
#endif
}

#if defined(USE_FIELD)
uniform float u_field_grad_scale;   // 1 / (2 h), h the world length of the u_grad_offsets steps

bool g_lines = false;   // whether there are any lines to draw
vec3 g_rx_o;            // the rays through the next pixel along x and along y: origin and direction, view space
vec3 g_rx_d;
vec3 g_ry_o;
vec3 g_ry_d;

// The view space point at normalized device coordinates (ndc, z)
vec3 isoline_view_point(vec2 ndc, float z) {
    vec4 m = u_clip_to_model * vec4(ndc, z, 1.0);
    return (u_model_to_view * vec4(m.xyz / m.w, 1.0)).xyz;
}

void isoline_init(vec2 ndc) {
    g_lines = u_isoline_count > 0 || u_isoline_hover != 0;
    if (!g_lines) return;
    vec2 nx = ndc + vec2(2.0 * u_inv_res.x, 0.0);
    vec2 ny = ndc + vec2(0.0, 2.0 * u_inv_res.y);
    g_rx_o = isoline_view_point(nx, -1.0);
    g_rx_d = isoline_view_point(nx,  0.0) - g_rx_o;
    g_ry_o = isoline_view_point(ny, -1.0);
    g_ry_d = isoline_view_point(ny,  0.0) - g_ry_o;
}

// The lines on the surface hit at p (model space), N its view space normal, c its colour
vec4 surface_isolines(vec4 c, vec3 p, vec3 N) {
    vec3 ox = u_grad_offsets[0].xyz;
    vec3 oy = u_grad_offsets[1].xyz;
    vec3 oz = u_grad_offsets[2].xyz;
    vec3 G = vec3(
        texture(u_tex_field, p + ox).r - texture(u_tex_field, p - ox).r,
        texture(u_tex_field, p + oy).r - texture(u_tex_field, p - oy).r,
        texture(u_tex_field, p + oz).r - texture(u_tex_field, p - oz).r) * u_field_grad_scale;
    vec3  P    = (u_model_to_view * vec4(p, 1.0)).xyz;
    vec3  dPdx = isoline_plane_hit(g_rx_o, g_rx_d, P, N) - P;
    vec3  dPdy = isoline_plane_hit(g_ry_o, g_ry_d, P, N) - P;
    float g    = length(vec2(dot(G, dPdx), dot(G, dPdy)));
    return apply_isolines(c, texture(u_tex_field, p).r, g);
}
#endif

vec3 g_medium[MAX_ISO];     // the radiance the medium of each surface fades to, from where the ray entered it

// The optical density where the ray is inside the surfaces of the mask, the sum of theirs, and the radiance the medium
// there fades to: the mean of theirs (g_medium) by their optical densities
float tau_inside(uint mask, out vec3 medium) {
    float tau = 0.0;
    medium = vec3(0.0);
    for (int i = 0; i < u_iso_count; ++i) {
        if ((mask & (1u << uint(i))) != 0u) {
            float t = max(u_iso_tau[i], 0.0);
            tau    += t;
            medium += t * g_medium[i];
        }
    }
    if (tau > 0.0) medium /= tau;
    return tau;
}

// The optical depth od of a medium in front of what follows: extinction, and the same in-scattering all along it
void absorb(inout vec3 L, inout float T, float od, vec3 medium) {
    float Tn = T * exp(-od);
    L += (T - Tn) * medium;
    T  = Tn;
}

// Adds one surface to the premultiplied radiance L behind which the transmittance is T
void add_surface(inout vec3 L, inout float T, vec3 color, float alpha, vec3 N, vec3 V) {
    vec3  Ls;
    float opacity;
    shade_surface(color, alpha, N, V, Ls, opacity);
    L += T * Ls;
    T *= 1.0 - opacity;
}

const float SAMPLES_PER_VOXEL = 1.0;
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
    int   n     = max(1, int(ceil(len * length(dir * dim) * SAMPLES_PER_VOXEL)));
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
