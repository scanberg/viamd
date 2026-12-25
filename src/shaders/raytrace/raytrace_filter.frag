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
//   PASS_CARRY     What was found from the last view, at the surfaces of this one: where they were on screen, if they were. As means
//                  and the samples they are worth: fewer the more the light has turned with the view, and what was seen at a
//                  glance has few pixels for what are many now.
//   PASS_BEGIN     The sums of this view begin with it. Of the many samples to come it is soon a small part.
//
//   PASS_SHRINK    The surfaces for a coarser grid, on which all this is done while the view moves: those of one pixel in so many.
//   PASS_ENLARGE   The result of it for all pixels, each from those about it that are of the same surface.
//   PASS_BESIDE    The same for a view beside one that stands still: what that one has, where it sees the surface.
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
#define PASS_CARRY   3
#define PASS_BEGIN   4
#define PASS_SHRINK  5
#define PASS_ENLARGE 6
#define PASS_LAYERS_MEAN  7
#define PASS_LAYERS_FIT   8
#define PASS_LAYERS_APPLY 9
#define PASS_LAYERS_CARRY 10
#define PASS_LAYERS_BEGIN 11
#define PASS_BESIDE  12
#define PASS_LAYERS_ENLARGE 13

#if PASS < PASS_LAYERS_MEAN || PASS == PASS_BESIDE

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

#if PASS == PASS_FIT || PASS == PASS_RESOLVE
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
    vec2  count = vec2(n, seen.w);          // The key light has others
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
            count += w * vec2(l.w, v.w);
            sum   += w * vec4(luminance(l.rgb), v.z, v.xy);
        }
    }

    vec3  mean = light.rgb / n;
    float lum  = luminance(mean);
    float own  = max(seen.z / n - lum * lum, 0.0);
    float around = max(sum.y / count.x - (sum.x / count.x) * (sum.x / count.x), 0.0);

    // The visibilities are yes or no: the variance follows from the mean, which is never taken for certain
    const float PRIOR = 4.0;        // Samples what is around counts for
    vec2 p_around = (sum.zw + 0.5) / (count + 1.0);
    vec2 m = vec2(n, max(seen.w, 1.0e-3));
    vec2 p = (seen.xy + PRIOR * p_around) / (m + PRIOR);

    vec2 fall = 1.0 / (m * pow(m, vec2(u_even)));
    out_light      = vec4(mean, (own * n + around * PRIOR) / (n + PRIOR) * fall.x);
    out_visibility = vec4(seen.xy / m, p * (1.0 - p) * fall);
}

#elif PASS == PASS_FIT

uniform sampler2D u_guide;
uniform sampler2D u_guide_variance;
uniform int   u_guided;
uniform int   u_radius;
uniform int   u_sparse;             // 1: beyond the pixels next to this one, only one in four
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
        if (u_sparse != 0 && d2 > 2.0 && ((x | y) & 1) != 0) continue;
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

#elif PASS == PASS_CARRY

uniform usampler2D u_last_surface;  // PASS_BEGIN
uniform mat4  u_to_last;            // View space to that of the last view
uniform mat4  u_last_proj;          // From there, without the jitter
uniform mat4  u_proj;               // Of this view, likewise
uniform vec4  u_last_unproject;     // As u_unproject
uniform float u_most;               // Samples it may be worth
uniform vec2  u_keep;               // How much of them is still true: of the light, of the visibility of the key light
uniform float u_worth;              // Samples of this grid to one of the last
uniform int   u_followed;           // 1: the surfaces moved by themselves too
uniform float u_moved;              // about so far (raytrace::Desc::moved)
uniform sampler2D u_velocity;       // of the G-buffer, of which is
uniform int   u_scale;              // one pixel in so many here

vec2 unpack_normal(uint e) { return vec2(e & 0xFFFFu, e >> 16u) / 65535.0; }

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    out_light = vec4(0.0);
    out_visibility = vec4(0.0);
    Surface here = surface_at(pixel);
    if (!here.there) return;

    vec3 P = (u_to_last * vec4(here.P, 1.0)).xyz, N = mat3(u_to_last) * here.N;
    vec4 to = u_last_proj * vec4(P, 1.0), from = u_proj * vec4(here.P, 1.0);
    if (to.w <= 0.0) return;
    // By how the surface moved: where it is in a frame has the jitter in it, and what is there is of the middle of the pixel. The
    // last view may have had another grid
    vec2  size = vec2(textureSize(u_light, 0)), ratio = size / vec2(textureSize(u_depth, 0));
    vec2  at = (to.xy / to.w * 0.5 + 0.5) * size - 0.5;
    at += (vec2(pixel) + 0.5) * ratio - (from.xy / from.w * 0.5 + 0.5) * size;
    float reach = 1.5 * abs(u_last_unproject.y) * mix(1.0, -P.z, u_perspective);
    if (u_followed != 0) {
        // The same, but as it was drawn: across the view it is known how it moved, and along it about how far it may have
        vec2 v = texelFetch(u_velocity, min(pixel * u_scale, textureSize(u_velocity, 0) - 1), 0).xy;
        vec2 by = (vec2(pixel) + 0.5) * ratio - v * size - 0.5;
        vec2 across = (by - at) * abs(u_last_unproject.xy) * mix(1.0, -P.z, u_perspective);
        at = by;
        P.xy += across;
        reach += max(length(across), 2.0 * u_moved);
    }
    ivec2 corner = ivec2(floor(at)), last = textureSize(u_light, 0) - 1;
    vec2  f = at - vec2(corner);

    vec4  light = vec4(0.0), seen = vec4(0.0);
    float found = 0.0;
    for (int i = 0; i < 4; ++i) {
        ivec2 o = ivec2(i & 1, i >> 1), q = corner + o;
        if (any(lessThan(q, ivec2(0))) || any(greaterThan(q, last))) continue;
        uvec2 surface = texelFetch(u_last_surface, q, 0).xy;
        float z = uintBitsToFloat(surface.x);
        if (z == 0.0) continue;
        vec3  Q = vec3(((vec2(q) + 0.5) * u_last_unproject.xy + u_last_unproject.zw) * mix(1.0, -z, u_perspective), z);
        if (abs(dot(N, Q - P)) > reach || dot(N, decode_normal(unpack_normal(surface.y))) < 0.8) continue;
        vec2  a = mix(1.0 - f, f, vec2(o));
        float w = a.x * a.y;
        light += w * texelFetch(u_light, q, 0);
        seen  += w * texelFetch(u_visibility, q, 0);
        found += w;
    }
    if (found < 0.01 || light.w <= 0.0) return;

    float before = abs(dot(N, u_perspective > 0.5 ? normalize(P) : vec3(0.0, 0.0, 1.0)));
    float now    = abs(dot(here.N, u_perspective > 0.5 ? normalize(here.P) : vec3(0.0, 0.0, 1.0)));
    float wider  = min(before / max(now, 1.0e-3), 1.0);
    vec2  n = min(vec2(light.w, seen.w) / found * wider * wider * u_worth, u_most) * u_keep;
    out_light      = vec4(light.rgb / light.w, n.x);
    out_visibility = vec4(seen.x / light.w, seen.y / max(seen.w, 1.0e-6), seen.z / light.w, n.y);
}

#elif PASS == PASS_BEGIN

layout(location = 2) out uvec2 out_surface;     // For the next view: z of view space, the normal

uniform float u_any;                // 0: there is nothing, all begins anew

// By hand: packUnorm2x16 and its inverse do not give back what they were given, in the OpenGL of macOS
uint pack_normal(vec2 enc) {
    uvec2 e = uvec2(clamp(enc, 0.0, 1.0) * 65535.0 + 0.5);
    return e.x | (e.y << 16u);
}

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    Surface here = surface_at(pixel);
    bool any  = u_any > 0.5;         // Else what they hold may be anything
    vec4 light = any ? texelFetch(u_light, pixel, 0) : vec4(0.0), seen = any ? texelFetch(u_visibility, pixel, 0) : vec4(0.0);
    out_light      = vec4(light.rgb * light.w, light.w);
    out_visibility = vec4(seen.xyz * vec3(light.w, seen.w, light.w), seen.w);
    out_surface    = uvec2(floatBitsToUint(here.there ? here.P.z : 0.0), pack_normal(texelFetch(u_normal, pixel, 0).xy));
}

#elif PASS == PASS_SHRINK

uniform int u_scale;                // Pixels to one of the grid, along either side

// The depth and the normal, as the G-buffer has them, of the first pixel of each: means would be of no surface
void main() {
    ivec2 pixel = min(ivec2(gl_FragCoord.xy) * u_scale, textureSize(u_depth, 0) - 1);
    out_light      = vec4(texelFetch(u_depth, pixel, 0).r);
    out_visibility = texelFetch(u_normal, pixel, 0);
}

#elif PASS == PASS_ENLARGE || PASS == PASS_BESIDE

uniform sampler2D u_coarse_depth;
uniform sampler2D u_coarse_normal;
uniform vec4 u_coarse_unproject;
uniform int  u_scale;

Surface coarse_surface_at(ivec2 q) {
    float d = texelFetch(u_coarse_depth, q, 0).r, ndc = d * 2.0 - 1.0;
    float z = (u_linearize.x * ndc + u_linearize.y) / (u_linearize.z * ndc + u_linearize.w);
    return Surface(vec3(((vec2(q) + 0.5) * u_coarse_unproject.xy + u_coarse_unproject.zw) * mix(1.0, -z, u_perspective), z),
                   decode_normal(texelFetch(u_coarse_normal, q, 0).xy), d < 1.0);
}

#if PASS == PASS_BESIDE

uniform sampler2D  u_still_light;       // Its result, of all pixels
uniform sampler2D  u_still_visibility;
uniform usampler2D u_last_surface;      // As PASS_CARRY
uniform mat4  u_to_last;
uniform mat4  u_last_proj;
uniform vec4  u_last_unproject;

void beside(ivec2 pixel, Surface here) {
    vec3  P = (u_to_last * vec4(here.P, 1.0)).xyz, N = mat3(u_to_last) * here.N;
    vec4  to = u_last_proj * vec4(P, 1.0);
    vec2  at = (to.xy / to.w * 0.5 + 0.5) * vec2(textureSize(u_still_light, 0)) - 0.5;
    ivec2 corner = ivec2(floor(at)), last = textureSize(u_still_light, 0) - 1;
    vec2  f = at - vec2(corner);
    float reach = 1.5 * abs(u_last_unproject.y) * mix(1.0, -P.z, u_perspective), found = 0.0;
    vec4  light = vec4(0.0), seen = vec4(0.0);
    for (int i = 0; i < 4; ++i) {
        ivec2 o = ivec2(i & 1, i >> 1), q = corner + o;
        if (any(lessThan(q, ivec2(0))) || any(greaterThan(q, last))) continue;
        uvec2 surface = texelFetch(u_last_surface, q, 0).xy;
        float z = uintBitsToFloat(surface.x);
        if (z == 0.0) continue;
        vec3  Q = vec3(((vec2(q) + 0.5) * u_last_unproject.xy + u_last_unproject.zw) * mix(1.0, -z, u_perspective), z);
        if (abs(dot(N, Q - P)) > reach || dot(N, decode_normal(vec2(surface.y & 0xFFFFu, surface.y >> 16u) / 65535.0)) < 0.8) continue;
        vec2  a = mix(1.0 - f, f, vec2(o));
        float w = a.x * a.y;
        light += w * texelFetch(u_still_light, q, 0);
        seen  += w * texelFetch(u_still_visibility, q, 0);
        found += w;
    }
    if (found <= 0.0) return;
    float share = smoothstep(0.0, 0.5, found);
    out_light      = mix(out_light, light / found, share);
    out_visibility = mix(out_visibility, seen / found, share);
}

#endif

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    out_light = vec4(0.0);          // None of it: what screen space has
    out_visibility = vec4(1.0, 1.0, 0.0, 0.0);
    Surface here = surface_at(pixel);
    if (!here.there) return;

    vec2  at = vec2(pixel) / float(u_scale);
    ivec2 corner = ivec2(at), last = textureSize(u_light, 0) - 1;
    vec2  f = at - vec2(corner);
    float reach = float(u_scale) * pixel_size(here.P.z), sum = 0.0;
    vec4  light = vec4(0.0), seen = vec4(0.0);
    // Between the four about it; where none of them is of this surface, any of the sixteen
    for (int ring = 0; ring < 2 && sum < 0.02; ++ring) {
        for (int y = -ring; y <= 1 + ring; ++y) for (int x = -ring; x <= 1 + ring; ++x) {
            ivec2 q = corner + ivec2(x, y);
            if (any(lessThan(q, ivec2(0))) || any(greaterThan(q, last))) continue;
            Surface s = coarse_surface_at(q);
            if (!s.there) continue;
            vec2  d = abs(vec2(x, y) - f);
            float w = ring == 0 ? (1.0 - d.x) * (1.0 - d.y) + 1.0e-3 : exp(-dot(d, d));
            w *= same_surface(here, s, reach, 8.0);
            light += w * texelFetch(u_light, q, 0);
            seen  += w * texelFetch(u_visibility, q, 0);
            sum   += w;
        }
    }
    if (sum >= 1.0e-4) {
        float sure = min(sum / 0.02, 1.0);
        out_light      = light / sum * vec4(1.0, 1.0, 1.0, sure);
        out_visibility = seen / sum * vec4(1.0, 1.0, sure, sure);
    }
#if PASS == PASS_BESIDE
    beside(pixel, here);
#endif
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
// much of it to use, and how opaque they are
layout(location = 0) out vec4 out_ratio;

uniform sampler2D u_guide;
uniform int   u_guided;
uniform int   u_radius;             // 0: the pixel alone
uniform int   u_sparse;             // As PASS_FIT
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
    float r = float(u_radius), spread = 1.0 / (0.72 * r * r), pixels = 0.0, beside = 0.0;
    for (int y = -u_radius; y <= u_radius; ++y) for (int x = -u_radius; x <= u_radius; ++x) {
        float d2 = float(x * x + y * y);
        ivec2 q  = pixel + ivec2(x, y);
        if (u_sparse != 0 && d2 > 2.0 && ((x | y) & 1) != 0) continue;
        if (d2 > r * (r + 0.9) || any(lessThan(q, ivec2(0))) || any(greaterThan(q, last))) continue;
        vec4 l = texelFetch(u_light, q, 0);
        if (l.w < 0.0) continue;
        vec4  p = texelFetch(u_reference, q, 0), f = texelFetch(u_features, q, 0) / p.w;
        float same = same_layers(here, f, 1.0), w = exp(-d2 * spread) * same;
        if (d2 <= 5.0 && f.z < here.z) beside = max(beside, 1.0 - same);
        if (guided) {
            float d = texelFetch(u_guide, q, 0).x - guide.x;
            w *= exp(-max(d * d - 2.0 * noise, 0.0) * guard);
        }
        pixels += w;
        fit_add(alike, w * p.w, f.xy - here.xy, l, p.rgb);
        if (d2 <= 5.0) fit_add(close, exp(-0.4 * d2) * p.w, f.xy - here.xy, l, p.rgb);
    }
    vec3  fit_light, fit_reference;
    float variance;
    fit_solve(alike, fit_light, fit_reference, variance);
    float few = 1.0 - smoothstep(FEW, 3.0 * FEW, pixels);
    if (few > 0.0) {
        vec3  close_light, close_reference;
        float close_variance;
        fit_solve(close, close_light, close_reference, close_variance);
        fit_light     = mix(fit_light, close_light, few);
        fit_reference = mix(fit_reference, close_reference, few);
        variance      = mix(variance, close_variance, few);
    }
    if (beside > 0.0) {
        // What is drawn may be the edge of a nearer surface, which the rays pass by as above. A channel that the one behind has little of
        // may be many times as bright in its light, and the other's color not be scaled by that: by no more than both are, as bright as here
        float own = luminance(fit_light) / max(luminance(fit_reference), DARK), both = luminance(close.l1) / max(luminance(close.r1), DARK * close.s1);
        vec3  most = close.l1 / max(close.r1, vec3(DARK * close.s1)) * (own / max(both, DARK)) * fit_reference;
        fit_light  = mix(fit_light, min(fit_light, most), beside);
    }
    write(fit_light, fit_reference, variance);
    if (u_output != 0) out_ratio.a = here.w;
}

#elif PASS == PASS_LAYERS_APPLY

layout(location = 0) out vec4 out_ratio;

void main() { out_ratio = texelFetch(u_light, ivec2(gl_FragCoord.xy), 0); }

#elif PASS == PASS_LAYERS_ENLARGE

// That of the grid for all pixels, from those with what is drawn here: alike in the image to be scaled, or one surface would have the
// light of another along its outline, and as opaque there as the rays found it. Along an outline these may pass by what is drawn, as a
// surface is curved as it is drawn (isomesh.tese) and flat between its vertices for them
layout(location = 0) out vec4 out_ratio;

uniform sampler2D u_radiance;       // What is to be scaled, of all pixels
uniform int u_scale;                // Pixels to one of the grid, along either side, which is the first of them

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy), corner = pixel / u_scale, last = textureSize(u_light, 0) - 1, last_pixel = textureSize(u_radiance, 0) - 1;
    vec4  here = texelFetch(u_radiance, pixel, 0);
    out_ratio = vec4(0.0);
    if (here.a <= 0.0) return;
    vec2  f = vec2(pixel - corner * u_scale) / float(u_scale);
    float sum = 0.0;
    // Between the four about it, as PASS_ENLARGE; where none of them is of this, any of the sixteen
    for (int ring = 0; ring < 2 && sum < 0.01; ++ring) {
        out_ratio = vec4(0.0);
        sum = 0.0;
        for (int y = -ring; y <= 1 + ring; ++y) for (int x = -ring; x <= 1 + ring; ++x) {
            ivec2 q = clamp(corner + ivec2(x, y), ivec2(0), last);
            vec4  there = texelFetch(u_radiance, min(q * u_scale, last_pixel), 0), ratio = texelFetch(u_light, q, 0);
            vec4  d = here - there, s = here + there;
            float unlike = dot(d, d) / dot(s, s), off = log((1.001 - there.a) / (1.001 - ratio.a));     // Of what they let through
            vec2  a = abs(vec2(x, y) - f);
            float w = ring == 0 ? (1.0 - a.x) * (1.0 - a.y) : exp(-dot(a, a));
            w *= exp(-400.0 * unlike - 50.0 * off * off) + 1.0e-4;
            out_ratio += w * ratio;
            sum += w;
        }
    }
    out_ratio /= sum;
}

#else

layout(location = 0) out vec4 out_light;        // As the sums (raytrace.frag): means and samples, then sums
layout(location = 1) out vec4 out_reference;
layout(location = 2) out vec4 out_features;

#if PASS == PASS_LAYERS_CARRY

// Of this view, and the last: view space xy of a pixel at depth 1 (xy * p + zw), and where the distances begin, the near plane
uniform vec4  u_unproject, u_last_unproject;
uniform float u_near, u_last_near;
uniform float u_perspective;
uniform mat4  u_to_last;            // View space to that of the last view
uniform mat4  u_last_proj;          // Without the jitter, as all here
uniform vec3  u_middle;             // Of all layers, in this view
uniform sampler2D u_here;           // What there is in each pixel now, as the features
uniform float u_most;
uniform float u_keep;
uniform float u_worth;

const float ALIKE = 0.5;            // Of the same layers (same_layers), at least

vec3 point_at(vec2 pixel, vec4 unproject, float near, float t) {
    vec3 d = vec3((pixel + 0.5) * unproject.xy + unproject.zw, -1.0);
    return u_perspective > 0.5 ? d * near + normalize(d) * t : vec3(d.xy, -near - t);
}

vec2 pixel_of(mat4 proj, vec2 size, vec3 P) {
    vec4 c = proj * vec4(P, 1.0);
    return (c.xy / c.w * 0.5 + 0.5) * size - 0.5;
}

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy), last = textureSize(u_light, 0) - 1;
    out_light = out_reference = out_features = vec4(0.0);

    // Where it was on screen, by the layer that makes most of the pixel. That of a volume alone is taken to be in the middle of all
    vec4  here = texelFetch(u_here, pixel, 0);
    float middle = -u_middle.z - u_near;
    vec3  P = (u_to_last * vec4(point_at(vec2(pixel), u_unproject, u_near, here.z > 0.0 ? here.z : middle), 1.0)).xyz;
    vec2  at = pixel_of(u_last_proj, vec2(textureSize(u_light, 0)), P);
    // As it would have been seen there. Where another layer has come in front, or gone, the light there was of something else
    vec3  N = mat3(u_to_last) * vec3(here.xy, sqrt(max(1.0 - dot(here.xy, here.xy), 0.0)));
    vec4  there = vec4(N.xy, here.z > 0.0 ? distance(P, point_at(at, u_last_unproject, u_last_near, 0.0)) : 0.0, here.w);

    ivec2 corner = ivec2(floor(at));
    vec2  f = at - vec2(corner);
    vec4  light = vec4(0.0), reference = vec4(0.0);
    float found = 0.0;
    for (int i = 0; i < 4; ++i) {
        ivec2 o = ivec2(i & 1, i >> 1), q = corner + o;
        if (any(lessThan(q, ivec2(0))) || any(greaterThan(q, last))) continue;
        vec4  l = texelFetch(u_light, q, 0);
        if (l.w == 0.0) continue;
        float same = same_layers(there, texelFetch(u_features, q, 0) / l.w, 1.0);
        if (same < ALIKE) continue;
        vec2  a = mix(1.0 - f, f, vec2(o));
        float w = a.x * a.y * same;
        light     += w * l;
        reference += w * texelFetch(u_reference, q, 0);
        found     += w;
    }
    if (found < 0.01 || light.w <= 0.0) return;
    out_light     = vec4(light.rgb / light.w, min(light.w / found * u_worth, u_most) * u_keep);
    out_reference = reference / light.w;
    out_features  = here;
}

#else

uniform float u_any;

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    out_light = out_reference = out_features = vec4(0.0);
    if (u_any < 0.5) return;        // What they hold may be anything
    vec4  light = texelFetch(u_light, pixel, 0);
    out_light     = vec4(light.rgb * light.w, light.w);
    out_reference = texelFetch(u_reference, pixel, 0) * light.w;
    out_features  = texelFetch(u_features, pixel, 0) * light.w;
}

#endif

#endif
#endif
