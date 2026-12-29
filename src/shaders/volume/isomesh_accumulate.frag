#version 410 core

// One frame of the isosurface meshes (isomesh.frag) added to the running mean of the frames: frame
// n (from 0) enters with weight 1 / (n + 1), so after N frames the result is the plain average of N estimates.
// With ISOMESH_COMPOSITE only the mean as it is, over the caller's targets.
//
// The caller's jitter moves the edges of the opaque scene, so a pixel across one has the nearer surface in some frames and
// what is behind it in the others, and an isosurface between the two is hidden in the first and not in the others. One mean of
// all of them would be over either: too thin over what is behind, which shines through along the edge. So the mean is of the
// frames in which the scene is about as far away as it was in the first. In the others what goes over it is the mean of the
// pixels beside this one that have theirs over that surface: those on the other side of the edge.
//
// The mean is kept in half floats, whose steps are about as large as what a late frame changes it by: rounded the same way
// every time it would drift, by up to 3/255 over 128 frames. It is rounded up or down at random instead, right on average.
//
// The first frames of a view, all there are of one that moves, are smoothed where they are estimated (u_tex_behind): the thresholds
// are blue noise, which a mean of the pixels around takes away. How much of the scene reaches the eye is exact and changes at the
// edge of every surface, however many lie before it: the mean is of the pixels where it is about the same.
//
// out_color:     the radiance of the surfaces and of what they enclose, and how much of the view the estimates of it hide
// out_t:         how much of the scene behind reaches the eye, which is exact, and how far away that scene is
// out_composite: the new mean over the caller's target, blended there (ONE, ONE_MINUS_SRC_ALPHA): in the same pass, so the
//                mean is not read again for it
// out_distance:  how far away what is seen of the surfaces is (md_gl_gbuffer_t::radiance_depth), likewise, of this frame alone: all
//                behind the nearest layer as if at the second

uniform sampler2D   u_tex_history_color;
uniform sampler2D   u_tex_history_t;
uniform sampler2D   u_tex_depth;        // of the opaque scene in this frame, reversed as in the G-buffer
uniform int         u_use_depth;
uniform vec4        u_proj_zw;          // of the projection, what makes z and w: [2][2], [3][2], [2][3], [3][3]
uniform float       u_pixel_size;       // the height of a pixel where w is 1
uniform int         u_use_distance;
uniform sampler2D   u_tex_peel_depth0;  // of the two nearest layers of the last frame drawn: their depths and opacities
uniform sampler2D   u_tex_peel_depth1;
uniform sampler2D   u_tex_peel_opacity;

#if defined(ISOMESH_COMPOSITE)
layout(location = 0) out vec4 out_composite;
layout(location = 1) out vec4 out_distance;
#else
uniform sampler2D   u_tex_color;        // of the frame: what is exact, and what is estimated
uniform sampler2D   u_tex_behind;
uniform int         u_smooth;           // the radius in pixels, 0: as it is
uniform sampler2D   u_tex_t;
uniform float       u_weight;           // 1 / (n + 1); 1 discards the history

layout(location = 0) out vec4 out_color;
layout(location = 1) out vec4 out_t;
layout(location = 2) out vec4 out_composite;
layout(location = 3) out vec4 out_distance;

uvec4 pcg4d(uvec4 v) {
    v = v * 1664525u + 1013904223u;
    v.x += v.y * v.w; v.y += v.z * v.x; v.z += v.x * v.y; v.w += v.y * v.z;
    v ^= v >> 16u;
    v.x += v.y * v.w; v.y += v.z * v.x; v.z += v.x * v.y; v.w += v.y * v.z;
    return v;
}

// v >= 0 to one of the two half floats around it, by the random numbers: in expectation v
vec4 round_half(vec4 v, uvec4 random) {
    vec4 ulp = uintBitsToFloat(floatBitsToUint(max(v, vec4(6.103515625e-5))) & 0x7F800000u) * 0.0009765625;
    return floor(v / ulp + vec4(random >> 8u) / 16777216.0) * ulp;
}
#endif

// Along the view axis
float distance_of(float depth) {
    float z = 2.0 * depth - 1.0;
    return (u_proj_zw.y - z * u_proj_zw.w) / (u_proj_zw.x - z * u_proj_zw.z);
}

// How far away the opaque scene is
float scene_distance(ivec2 px) {
    if (u_use_depth == 0) return 0.0;
    return min(distance_of(1.0 - texelFetch(u_tex_depth, px, 0).r), 65000.0);    // half floats
}

// Whether that is on another surface than what is at z0: farther from it than the jitter moves over on a surface at an
// angle of up to about 70 degrees to the view (and than z0 is rounded to)
bool other_surface(float z, float z0) {
    return abs(z - z0) > 4.0 * u_pixel_size * (u_proj_zw.w - z0 * u_proj_zw.z) + z0 / 1024.0;
}

// The mean over the surface at z of the pixels beside this one, if any has it
void mean_beside(ivec2 px, float z, inout vec4 color, inout float t) {
    vec4  sum_color = vec4(0.0);
    vec2  sum_t     = vec2(0.0);
    ivec2 last      = textureSize(u_tex_history_t, 0) - 1;
    for (int i = 0; i < 9; ++i) {
        ivec2 p = clamp(px + ivec2(i % 3, i / 3) - 1, ivec2(0), last);
        vec2  h = texelFetch(u_tex_history_t, p, 0).rg;
        if (other_surface(z, h.y)) continue;
        sum_color += texelFetch(u_tex_history_color, p, 0);
        sum_t     += vec2(h.x, 1.0);
    }
    if (sum_t.y > 0.0) {
        color = sum_color / sum_t.y;
        t     = sum_t.x / sum_t.y;
    }
}

#if !defined(ISOMESH_COMPOSITE)
// What is estimated in this frame, as a mean of the pixels around that see the same surfaces
vec4 behind(ivec2 px, float z, float t, float exact) {
    vec4 here = texelFetch(u_tex_behind, px, 0);
    // Nothing is where the two nearest layers hide all that is hidden: most of the view
    if (u_smooth == 0 || 1.0 - t - exact < 1.0 / 512.0) return here;
    float spread = 2.0 / float(u_smooth * u_smooth);
    ivec2 last   = textureSize(u_tex_t, 0) - 1;
    vec4  sum    = vec4(0.0);
    float weight = 0.0;
    for (int y = -u_smooth; y <= u_smooth; ++y) for (int x = -u_smooth; x <= u_smooth; ++x) {
        if (((x + y) & 1) != 0) continue;       // Every other one: as smooth, by the thresholds, in half the time
        ivec2 p = px + ivec2(x, y);
        if (any(lessThan(p, ivec2(0))) || any(greaterThan(p, last))) continue;
        float d = (exp(texelFetch(u_tex_t, p, 0).r) - t) / (0.02 + 0.1 * t);
        float w = exp(-float(x * x + y * y) * spread - d * d);
        if (w < 0.01 || other_surface(scene_distance(p), z)) continue;
        sum    += texelFetch(u_tex_behind, p, 0) * w;
        weight += w;
    }
    return (weight > 0.0) ? sum / weight : here;
}
#endif

void main() {
    ivec2 px = ivec2(gl_FragCoord.xy);
    float z  = scene_distance(px);
#if defined(ISOMESH_COMPOSITE)
    vec4  color = texelFetch(u_tex_history_color, px, 0);
    vec2  h     = texelFetch(u_tex_history_t, px, 0).rg;
    float t     = h.x;
    if (other_surface(z, h.y)) mean_beside(px, z, color, t);
#else
    vec4  color = texelFetch(u_tex_color, px, 0);
    float t     = min(exp(texelFetch(u_tex_t, px, 0).r), 1.0);
    color += behind(px, z, t, color.a);
    vec4  mean  = color;
    vec2  h     = vec2(t, z);
    if (u_weight < 1.0) {
        mean = texelFetch(u_tex_history_color, px, 0);
        h    = texelFetch(u_tex_history_t, px, 0).rg;
        if (other_surface(z, h.y)) {
            mean_beside(px, z, color, t);   // of the frames before; this one's estimate where there is none
        } else {
            color = mean = mix(mean, color, u_weight);
            t     = h.x  = mix(h.x, t, u_weight);
        }
    }
    uvec4 random = pcg4d(uvec4(px, floatBitsToUint(u_weight), 0u));
    out_color = round_half(mean, random);
    out_t     = vec4(round_half(h.xxxx, pcg4d(random)).x, h.y, 0.0, 0.0);
#endif

    // The radiance scaled to what is really hidden (Enderton's alpha correction)
    float alpha = 1.0 - t;
    out_composite = vec4((color.a > 1.0e-4) ? color.rgb * (alpha / color.a) : color.rgb, alpha);

    if (u_use_distance != 0) {
        vec2  a     = texelFetch(u_tex_peel_opacity, px, 0).rg;
        float first = a.r > 0.0 ? 1.0 / distance_of(texelFetch(u_tex_peel_depth0, px, 0).r) : 0.0;
        float rest  = a.g > 0.0 ? 1.0 / distance_of(texelFetch(u_tex_peel_depth1, px, 0).r) : first;
        out_distance = vec4(mix(rest, first, min(a.r / max(alpha, 1.0e-4), 1.0)), 1.0, 0.0, 1.0) * alpha;
        if (a.r == 0.0) out_distance.rg = vec2(0.0);    // This frame's jitter has none here: not known
    }
}
