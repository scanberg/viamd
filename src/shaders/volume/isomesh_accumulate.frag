#version 410 core

// One frame of the isosurface meshes (isomesh.frag) added to the running mean of the frames: frame
// n (from 0) enters with weight 1 / (n + 1), so after N frames the result is the plain average of N estimates.
// With ISOMESH_COMPOSITE only the mean as it is, over the caller's targets.
//
// The mean is kept in half floats, whose steps are about as large as what a late frame changes it by: rounded the same way
// every time it would drift, by up to 3/255 over 128 frames. It is rounded up or down at random instead, right on average.
//
// out_color:     the radiance of the surfaces and of what they enclose, and how much of the view the estimates of it hide
// out_t:         how much of the scene behind reaches the eye, which is exact
// out_composite: the new mean over the caller's target, blended there (ONE, ONE_MINUS_SRC_ALPHA): in the same pass, so the
//                mean is not read again for it

uniform sampler2D   u_tex_history_color;
uniform sampler2D   u_tex_history_t;

#if defined(ISOMESH_COMPOSITE)
layout(location = 0) out vec4 out_composite;
#else
uniform sampler2D   u_tex_color;
uniform sampler2D   u_tex_t;
uniform float       u_weight;           // 1 / (n + 1); 1 discards the history

layout(location = 0) out vec4 out_color;
layout(location = 1) out vec4 out_t;
layout(location = 2) out vec4 out_composite;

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

void main() {
    ivec2 px = ivec2(gl_FragCoord.xy);
#if defined(ISOMESH_COMPOSITE)
    vec4  color = texelFetch(u_tex_history_color, px, 0);
    float t     = texelFetch(u_tex_history_t, px, 0).r;
#else
    vec4  color = texelFetch(u_tex_color, px, 0);
    float t     = min(exp(texelFetch(u_tex_t, px, 0).r), 1.0);
    if (u_weight < 1.0) {
        color = mix(texelFetch(u_tex_history_color, px, 0), color, u_weight);
        t     = mix(texelFetch(u_tex_history_t, px, 0).r, t, u_weight);
    }
    uvec4 random = pcg4d(uvec4(px, floatBitsToUint(u_weight), 0u));
    out_color = round_half(color, random);
    out_t     = round_half(vec4(t), pcg4d(random));
#endif

    // The radiance scaled to what is really hidden (Enderton's alpha correction)
    float alpha = 1.0 - t;
    out_composite = vec4((color.a > 1.0e-4) ? color.rgb * (alpha / color.a) : color.rgb, alpha);
}
