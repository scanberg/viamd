#version 410 core

// THE NOISE OF THE RAY TRACED LIGHT, taken out of the light alone: before it meets the color of the surface, so that nothing of
// the image but the light is smoothed.
//
//   PASS_MEAN      The means of what was sampled, and how uncertain each is: the variance of the mean, from its own samples and,
//                  while they are few, from those of the pixels around it.
//   PASS_FIT       The light of a pixel from the ones around it of the same surface: not their mean, which on small round things,
//                  as atoms are, is flatter and brighter than the light is, but what a function linear in the normal, fitted to
//                  them, has at the pixel (a weighted regression of first order on the features of the surface, as in Bitterli et
//                  al., "Nonlinearly Weighted First-order Regression for Denoising Monte Carlo Renderings", 2016). Run twice:
//                  a small one of all that is around is the guide; it tells a wide one what differs by more than the noise
//                  explains (the distance of non-local means, less what the noise has in it), as over the edge of a shadow.
//   PASS_RESOLVE   How much of it takes the place of what screen space gave: the more, the less uncertain it is. Within the wide
//                  fit, or alone where nothing is filtered.
//
//   PASS_LAYERS_*  The same for the translucent, which have no one surface in a pixel: their light as traced and as it is with
//                  nothing in the way are filtered alike, and it is the one over the other their image is scaled by. That
//                  changes less from layer to layer than either. What tells pixels apart are the means of the layers' normals
//                  and distances, and what they hide (raytrace.frag, out_features).
//
// As the samples add up the uncertainty goes to zero, and with it both what is taken from other pixels and what is left of screen
// space: it converges to the traced light itself.

#define PASS_MEAN    0
#define PASS_FIT     1
#define PASS_RESOLVE 2
#define PASS_LAYERS_MEAN  3
#define PASS_LAYERS_FIT   4
#define PASS_LAYERS_APPLY 5

#if PASS < PASS_LAYERS_MEAN

// Of either: the light (RGB), the variance of its luminance, negative without a sample; the visibility of the surroundings, that
// of the key light, the variance of each. After PASS_RESOLVE md_gl_post_input_t::traced
layout(location = 0) out vec4 out_light;
layout(location = 1) out vec4 out_visibility;

uniform sampler2D u_light;          // The sums (raytrace.frag) for the mean, then the means
uniform sampler2D u_visibility;

float luminance(vec3 c) { return dot(c, vec3(0.2126, 0.7152, 0.0722)); }

// ### SURFACES ###

uniform sampler2D u_depth;
uniform sampler2D u_normal;
uniform vec4  u_linearize;      // The depth along the view axis from that of the device: (x * d + y) / (z * d + w)
uniform vec4  u_unproject;      // View space xy of a pixel at depth 1: xy * p + zw
uniform float u_perspective;

struct Surface {
    vec3 P, N;                  // View space
    bool there;
};

vec3 decode_normal(vec2 enc) {
    vec2  f = enc * 4.0 - 2.0;
    float d = dot(f, f);
    return vec3(f * sqrt(max(1.0 - d * 0.25, 0.0)), 1.0 - d * 0.5);
}

// z: along the view axis, 0 where there is none
Surface surface_of(ivec2 p, float z) {
    Surface s;
    s.there = z != 0.0;
    s.P = vec3(((vec2(p) + 0.5) * u_unproject.xy + u_unproject.zw) * mix(1.0, -z, u_perspective), z);
    s.N = decode_normal(texelFetch(u_normal, p, 0).xy);
    return s;
}

Surface surface_at(ivec2 p) {
    float d   = texelFetch(u_depth, p, 0).r;
    float ndc = d * 2.0 - 1.0;
    return surface_of(p, d < 1.0 ? (u_linearize.x * ndc + u_linearize.y) / (u_linearize.z * ndc + u_linearize.w) : 0.0);
}

float pixel_size(float z) {
    return abs(u_unproject.y) * mix(1.0, -z, u_perspective);
}

// How much b is of the surface of a: turned alike, and off its tangent plane by less than they are apart (reach)
float same_surface(Surface a, Surface b, float reach, float power) {
    return pow(max(dot(a.N, b.N), 0.0), power) * exp(-abs(dot(a.N, b.P - a.P)) / reach);
}

// ### ###

#if PASS != PASS_MEAN
uniform float u_expected;       // The variance screen space has: how far off it is, squared. 0: none of it is kept
uniform float u_strength;       // The power of the ambient occlusion
uniform float u_shadows;        // 0: the key light is left as it is
uniform int   u_output;         // What is written: 0, for a guide, the luminance of the light, the visibilities and the depth along
                                // the view axis, then the variances of the three; 1, how much of it to use

void write(vec4 light, vec4 seen, float z) {
    if (u_output == 0) {
        vec4 values = vec4(luminance(light.rgb), seen.xy, z);
        seen  = vec4(light.w, seen.zw, 0.0);
        light = values;
    } else {
        vec3  share = light.w < 0.0 ? vec3(0.0) : u_expected > 0.0 ? u_expected / (u_expected + vec3(light.w, seen.zw)) : vec3(1.0);
        float ao    = clamp(seen.x, 0.0, 1.0);
        light = vec4(light.rgb * (u_strength == 1.0 ? 1.0 : pow(max(ao, 1.0e-3), u_strength - 1.0)), share.x);
        seen  = vec4(pow(ao, u_strength), seen.y, share.y, share.z * u_shadows);
    }
    out_light = light;
    out_visibility = seen;
}
#endif

#if PASS == PASS_MEAN

uniform float u_even;           // How much faster than 1 / n the variance falls, as the first directions are evenly spread

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    out_light = vec4(0.0, 0.0, 0.0, -1.0);
    out_visibility = vec4(0.0, 0.0, 1.0, 1.0);

    vec4  light = texelFetch(u_light, pixel, 0);
    vec4  seen  = texelFetch(u_visibility, pixel, 0);
    float n     = light.w;
    if (n == 0.0) return;

    // The spread of single samples around here. None is of the same surface where the frame has none: at an outline, which the
    // jitter of the frames has some of them see and others not
    float count = n;
    vec4  sum   = vec4(luminance(light.rgb), seen.z, seen.xy);      // Of the luminance, of its square, of the visibilities
    Surface here = surface_at(pixel);
    if (here.there) {
        float reach = 2.0 * pixel_size(here.P.z);
        ivec2 last  = textureSize(u_depth, 0) - 1;
        for (int y = -2; y <= 2; ++y) for (int x = -2; x <= 2; ++x) {
            ivec2 q = pixel + ivec2(x, y);
            if ((x == 0 && y == 0) || any(lessThan(q, ivec2(0))) || any(greaterThan(q, last))) continue;
            vec4 l = texelFetch(u_light, q, 0);
            if (l.w == 0.0) continue;
            Surface s = surface_at(q);
            if (!s.there) continue;
            vec4  v = texelFetch(u_visibility, q, 0);
            float w = same_surface(here, s, reach, 16.0);
            count += w * l.w;
            sum   += w * vec4(luminance(l.rgb), v.z, v.xy);
        }
    }

    vec3  mean = light.rgb / n;
    float lum  = luminance(mean);
    float own  = max(seen.z / n - lum * lum, 0.0);
    float around = max(sum.y / count - (sum.x / count) * (sum.x / count), 0.0);

    // The visibilities are yes or no: the variance follows from the mean, which is never taken for certain
    const float PRIOR = 4.0;        // Samples what is around counts for
    vec2 p_around = (sum.zw + 0.5) / (count + 1.0);
    vec2 p = (seen.xy + PRIOR * p_around) / (n + PRIOR);

    float fall = 1.0 / (n * pow(n, u_even));
    out_light      = vec4(mean, (own * n + around * PRIOR) / (n + PRIOR) * fall);
    out_visibility = vec4(seen.xy / n, p * (1.0 - p) * fall);
}

#elif PASS == PASS_FIT

uniform sampler2D u_guide;
uniform sampler2D u_guide_variance;
uniform int   u_guided;
uniform int   u_radius;
uniform vec3  u_guard;          // Standard deviations two pixels may be apart: in the light, in either visibility

// Duff et al., "Building an Orthonormal Basis, Revisited", 2017
void basis(vec3 n, out vec3 t, out vec3 b) {
    float s = n.z >= 0.0 ? 1.0 : -1.0;
    float a = -1.0 / (s + n.z);
    float c = n.x * n.y * a;
    t = vec3(1.0 + s * n.x * n.x * a, s * c, -s * n.x);
    b = vec3(c, s + n.y * n.y * a, -n.y);
}

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    vec4 light = texelFetch(u_light, pixel, 0);
    vec4 seen  = texelFetch(u_visibility, pixel, 0);
    Surface here = surface_at(pixel);
    if (!here.there) {
        write(light, seen, 0.0);
        return;
    }

    vec3 T, B;
    basis(here.N, T, B);
    float size = pixel_size(here.P.z);
    // The noise of a difference is that of two: the other's is taken to be as this one's, for one texture less to read
    vec3 guide = vec3(0.0), noise = vec3(-1.0);
    if (u_guided != 0) {
        guide = texelFetch(u_guide, pixel, 0).xyz;
        noise = texelFetch(u_guide_variance, pixel, 0).xyz * 2.0;
    }
    bool guided = noise.x >= 0.0;
    vec3 guard  = 1.0 / (u_guard * u_guard * noise + 2.5e-5);

    // The normal equations of a + b x + c y, x and y those of the other normal in the tangent plane of this: one set for the
    // light, one for either visibility, as their weights differ
    vec3 s1 = vec3(0.0), sx = vec3(0.0), sy = vec3(0.0), sxx = vec3(0.0), sxy = vec3(0.0), syy = vec3(0.0);
    vec3 l1 = vec3(0.0), lx = vec3(0.0), ly = vec3(0.0);
    vec2 v1 = vec2(0.0), vx = vec2(0.0), vy = vec2(0.0);
    vec3 variance = vec3(0.0);

    ivec2 last = textureSize(u_depth, 0) - 1;
    float r = float(u_radius), spread = 1.0 / (0.72 * r * r);
    for (int y = -u_radius; y <= u_radius; ++y) for (int x = -u_radius; x <= u_radius; ++x) {
        float d2 = float(x * x + y * y);
        ivec2 q  = pixel + ivec2(x, y);
        if (d2 > r * (r + 0.9) || any(lessThan(q, ivec2(0))) || any(greaterThan(q, last))) continue;
        vec4 l = texelFetch(u_light, q, 0);
        if (l.w < 0.0) continue;
        vec4 g = u_guided != 0 ? texelFetch(u_guide, q, 0) : vec4(0.0);
        Surface s = u_guided != 0 ? surface_of(q, g.w) : surface_at(q);
        if (!s.there) continue;
        vec4 v = texelFetch(u_visibility, q, 0);

        vec3 w = vec3(exp(-d2 * spread) * same_surface(here, s, size * max(sqrt(d2), 0.5), 6.0));
        if (guided) {
            vec3 d = g.xyz - guide;
            w *= exp(-max(d * d - 2.0 * noise, 0.0) * guard);
        }
        vec2 f = vec2(dot(s.N, T), dot(s.N, B));
        vec3 wx = w * f.x, wy = w * f.y;
        s1 += w;  sx += wx;  sy += wy;
        sxx += wx * f.x;  sxy += wx * f.y;  syy += wy * f.y;
        l1 += w.x * l.rgb;  lx += wx.x * l.rgb;  ly += wy.x * l.rgb;
        v1 += w.yz * v.xy;  vx += wx.yz * v.xy;  vy += wy.yz * v.xy;
        variance += w * w * vec3(l.w, v.zw);
    }
    if (min(s1.x, min(s1.y, s1.z)) < 1.0e-6) {
        write(light, seen, here.P.z);
        return;
    }

    // Solved for a. Held toward no slope where there is none to tell
    sxx += 1.0e-3 * s1 + 1.0e-7;
    syy += 1.0e-3 * s1 + 1.0e-7;
    vec3 det = sxx * syy - sxy * sxy;
    vec3 qx  = (syy * sx - sxy * sy) / det;
    vec3 qy  = (sxx * sy - sxy * sx) / det;
    vec3 a   = max(s1 - qx * sx - qy * sy, 1.0e-3 * s1);
    variance /= s1 * a;             // Of the mean, and what the slopes add to it
    write(vec4(max((l1 - qx.x * lx - qy.x * ly) / a.x, 0.0), variance.x),
          vec4(clamp((v1 - qx.yz * vx - qy.yz * vy) / a.yz, 0.0, 1.0), variance.yz), here.P.z);
}

#elif PASS == PASS_RESOLVE

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    write(texelFetch(u_light, pixel, 0), texelFetch(u_visibility, pixel, 0), 0.0);
}

#endif

#else

uniform sampler2D u_light;
uniform sampler2D u_reference;
uniform sampler2D u_features;       // Summed over the frames as the light is: at an outline of what is on both sides

float luminance(vec3 c) { return dot(c, vec3(0.2126, 0.7152, 0.0722)); }

// How alike two pixels are in what is seen there
float same_layers(vec4 a, vec4 b, float sharpness) {
    vec2  n = a.xy - b.xy;
    float z = (a.z - b.z) / (0.02 * max(a.z, 1.0e-3)), c = a.w - b.w;
    return exp(-sharpness * (4.0 * dot(n, n) + z * z + 8.0 * c * c));
}

const float DARK = 1.0e-4;          // Of the radiance, against none

#if PASS == PASS_LAYERS_MEAN

// The mean as traced, and the variance of the luminance of the one over the other, negative without a sample; the mean with
// nothing in the way, and of how many samples both are
layout(location = 0) out vec4 out_light;
layout(location = 1) out vec4 out_reference;

uniform float u_even;

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    vec4  light = texelFetch(u_light, pixel, 0), reference = texelFetch(u_reference, pixel, 0);
    float n = light.w;
    out_light = vec4(0.0, 0.0, 0.0, -1.0);
    out_reference = vec4(0.0);
    if (n == 0.0) return;

    // That of what is added for what is in the way: of its own samples and those around
    vec4  here = texelFetch(u_features, pixel, 0) / n;
    vec4  around = vec4(0.0);       // Of the difference, of its square, of the reference, how many
    ivec2 last = textureSize(u_light, 0) - 1;
    for (int y = -2; y <= 2; ++y) for (int x = -2; x <= 2; ++x) {
        ivec2 q = clamp(pixel + ivec2(x, y), ivec2(0), last);
        vec4  l = texelFetch(u_light, q, 0);
        if (l.w == 0.0) continue;
        vec4  r = texelFetch(u_reference, q, 0);
        float w = same_layers(here, texelFetch(u_features, q, 0) / l.w, 4.0);
        float plain = luminance(r.rgb);
        around += w * vec4(luminance(l.rgb) - plain, r.w, plain, l.w);
    }
    const float PRIOR = 4.0;
    float difference = luminance(light.rgb - reference.rgb) / n;
    float own  = max(reference.w / n - difference * difference, 0.0);
    around    /= max(around.w, 1.0e-6);
    float near = max(around.y - around.x * around.x, 0.0);
    float mean = max(around.z, DARK);
    float variance = (own * n + near * PRIOR) / (n + PRIOR) / (n * pow(n, u_even)) / (mean * mean);
    out_light     = vec4(light.rgb / n, min(variance, 100.0));      // What a half float holds
    out_reference = vec4(reference.rgb / n, n);
}

#elif PASS == PASS_LAYERS_FIT

// u_output 0, for a guide: the luminance of the one over the other and its variance. 1: the one over the other less 1, by how
// much of it to use
layout(location = 0) out vec4 out_ratio;

uniform sampler2D u_guide;
uniform int   u_guided;
uniform int   u_radius;             // 0: the pixel alone
uniform int   u_output;
uniform float u_expected;           // How far off the image is without, squared. 0: none of it is kept

const float FEW = 2.0;              // Pixels alike, itself among them

void write(vec3 light, vec3 reference, float variance) {
    if (u_output == 0) {
        out_ratio = vec4(luminance(light) / max(luminance(reference), DARK), variance, 0.0, 0.0);
    } else {
        float share = u_expected > 0.0 ? u_expected / (u_expected + variance) : 1.0;
        // A channel with nothing in it has nothing to be scaled either
        vec3  ratio = max(light, 0.0) / max(reference, vec3(DARK));
        out_ratio = vec4((min(ratio, 8.0) - 1.0) * share * smoothstep(vec3(0.0), vec3(4.0 * DARK), reference), 0.0);
    }
}

// As PASS_FIT has it: a + b x + c y, x and y the change of the mean normal
struct Fit {
    float s1;
    vec2  s;
    vec3  ss;                       // xx, xy, yy
    vec3  l1, lx, ly, r1, rx, ry;   // Of the light, of the reference
    float variance;
};

void fit_add(inout Fit f, float w, vec2 n, vec4 l, vec3 p) {
    vec2 wn = w * n;
    f.s1 += w;
    f.s  += wn;
    f.ss += vec3(wn.x * n, wn.y * n.y);
    f.l1 += w * l.rgb;  f.lx += wn.x * l.rgb;  f.ly += wn.y * l.rgb;
    f.r1 += w * p;      f.rx += wn.x * p;      f.ry += wn.y * p;
    f.variance += w * w * l.w;
}

void fit_solve(Fit f, out vec3 light, out vec3 reference, out float variance) {
    f.ss.xz += 1.0e-3 * f.s1 + 1.0e-7;
    vec2  q = vec2(f.ss.z * f.s.x - f.ss.y * f.s.y, f.ss.x * f.s.y - f.ss.y * f.s.x) / (f.ss.x * f.ss.z - f.ss.y * f.ss.y);
    float a = max(f.s1 - dot(q, f.s), 1.0e-3 * f.s1);
    light     = (f.l1 - q.x * f.lx - q.y * f.ly) / a;
    reference = (f.r1 - q.x * f.rx - q.y * f.ry) / a;
    // The slopes may take either below what there is at all, where there is little to tell them by
    if (any(lessThan(reference, 0.25 * f.r1 / f.s1)) || any(lessThan(light, vec3(0.0)))) {
        light     = f.l1 / f.s1;
        reference = f.r1 / f.s1;
        a = f.s1;
    }
    variance = f.variance / (f.s1 * a);
}

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    vec4  light = texelFetch(u_light, pixel, 0), reference = texelFetch(u_reference, pixel, 0);
    ivec2 last = textureSize(u_light, 0) - 1;
    if (light.w < 0.0) {
        // Nothing was met, but something may be drawn: the edge of a surface, curved as it is drawn (isomesh.tese) and flat between
        // its vertices for the rays. As beside it then
        vec4 sum = vec4(0.0, 0.0, 0.0, -1.0);
        for (int y = -2; y <= 2 && u_output != 0; ++y) for (int x = -2; x <= 2; ++x) {
            ivec2 q = clamp(pixel + ivec2(x, y), ivec2(0), last);
            vec4  l = texelFetch(u_light, q, 0);
            if (l.w < 0.0) continue;
            float w = exp(-float(x * x + y * y));
            sum.rgb   += w * l.rgb;
            sum.w      = max(sum.w, l.w);
            reference += w * texelFetch(u_reference, q, 0);
        }
        if (sum.w >= 0.0) write(sum.rgb, reference.rgb, sum.w);
        else              out_ratio = u_output == 0 ? vec4(1.0, -1.0, 0.0, 0.0) : vec4(0.0);
        return;
    }
    if (u_radius == 0) {
        write(light.rgb, reference.rgb, light.w);
        return;
    }

    vec4  here  = texelFetch(u_features, pixel, 0) / reference.w;
    vec2  guide = u_guided != 0 ? texelFetch(u_guide, pixel, 0).xy : vec2(0.0, -1.0);
    bool  guided = guide.y >= 0.0;
    float noise = 2.0 * guide.y, guard = 1.0 / (9.0 * noise + 2.5e-5);

    // Where one surface ends before another a pixel has some of each, and is like none beside it. Its light is between theirs by as
    // much as its normal is: from all close by then
    Fit alike = Fit(0.0, vec2(0.0), vec3(0.0), vec3(0.0), vec3(0.0), vec3(0.0), vec3(0.0), vec3(0.0), vec3(0.0), 0.0), close = alike;
    float r = float(u_radius), spread = 1.0 / (0.72 * r * r);
    for (int y = -u_radius; y <= u_radius; ++y) for (int x = -u_radius; x <= u_radius; ++x) {
        float d2 = float(x * x + y * y);
        ivec2 q  = pixel + ivec2(x, y);
        if (d2 > r * (r + 0.9) || any(lessThan(q, ivec2(0))) || any(greaterThan(q, last))) continue;
        vec4 l = texelFetch(u_light, q, 0);
        if (l.w < 0.0) continue;
        vec4  p = texelFetch(u_reference, q, 0), f = texelFetch(u_features, q, 0) / p.w;
        float w = exp(-d2 * spread) * same_layers(here, f, 1.0);
        if (guided) {
            float d = texelFetch(u_guide, q, 0).x - guide.x;
            w *= exp(-max(d * d - 2.0 * noise, 0.0) * guard);
        }
        fit_add(alike, w, f.xy - here.xy, l, p.rgb);
        if (d2 <= 5.0) fit_add(close, exp(-0.4 * d2), f.xy - here.xy, l, p.rgb);
    }
    vec3  fit_light, fit_reference;
    float variance;
    fit_solve(alike, fit_light, fit_reference, variance);
    float few = 1.0 - smoothstep(FEW, 3.0 * FEW, alike.s1);
    if (few > 0.0) {
        vec3  close_light, close_reference;
        float close_variance;
        fit_solve(close, close_light, close_reference, close_variance);
        fit_light     = mix(fit_light, close_light, few);
        fit_reference = mix(fit_reference, close_reference, few);
        variance      = mix(variance, close_variance, few);
    }
    write(fit_light, fit_reference, variance);
}

#else

layout(location = 0) out vec4 out_ratio;

void main() {
    out_ratio = texelFetch(u_light, ivec2(gl_FragCoord.xy), 0);
}

#endif
#endif
