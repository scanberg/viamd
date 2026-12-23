#version 410 core
uniform sampler2D u_depth, u_normal, u_map; uniform sampler3D u_vol, u_field;
uniform mat4 u_inv_vp, u_inv_view, u_light, u_world_to_tex;
uniform vec3 u_dir, u_vmin, u_vext; uniform vec2 u_res;
uniform float u_texel, u_bias, u_nbias, u_voxel, u_sigma, u_start, u_noff, u_iso, u_fstep, u_tmin, u_ramp, u_alpha;
uniform int u_mode, u_shadow, u_frame;
out vec4 o;
vec3 dec(vec2 e) { vec2 f = e * 4.0 - 2.0; float d = dot(f, f); return vec3(f * sqrt(max(1.0 - d / 4.0, 0.0)), 1.0 - d / 2.0); }
float ign(vec2 p) { return fract(52.9829189 * fract(dot(p, vec2(0.06711056, 0.00583715)))); }

float vis_map(vec3 P, vec3 N, float ndl) {
    vec3  Q = P + N * (u_nbias * u_texel);
    vec4  l = u_light * vec4(Q, 1.0);
    vec2  M = vec2(textureSize(u_map, 0));
    vec2  tx = (l.xy * 0.5 + 0.5) * M;
    ivec2 t = ivec2(floor(tx));
    if (any(lessThan(t, ivec2(0))) || any(greaterThanEqual(t, ivec2(M)))) return 1.0;
    // the receiver's tangent plane at the texel's centre
    vec3  X = normalize(vec3(u_light[0][0], u_light[1][0], u_light[2][0])), Y = normalize(vec3(u_light[0][1], u_light[1][1], u_light[2][1]));
    float f = 2.0 / length(vec3(u_light[0][2], u_light[1][2], u_light[2][2]));
    vec2  dt = (vec2(t) + 0.5 - tx) * u_texel;
    float s = -dot(X * dt.x + Y * dt.y, N) / max(ndl, 0.1);
    float d = texelFetch(u_map, t, 0).r;
    float h = -((d * 2.0 - 1.0) - l.z) * f * 0.5;       // how far the map's surface is above Q along the direction
    return h - s > u_bias * u_texel ? 0.0 : 1.0;
}
float vis_volume(vec3 P, vec3 N) {
    vec3  Q = P + N * (u_noff * u_voxel);
    float t = max(u_start * u_voxel, u_tmin) + u_voxel * fract(ign(gl_FragCoord.xy) + float(u_frame) * 0.618034);
    vec3  inv = 1.0 / (u_dir + vec3(equal(u_dir, vec3(0))) * 1e-6), a = (u_vmin - Q) * inv, b = (u_vmin + u_vext - Q) * inv, m = max(a, b);
    float t1 = min(m.x, min(m.y, m.z)), od = 0.0;
    for (int i = 0; i < 512 && t < t1; ++i, t += u_voxel) {
        od += clamp(textureLod(u_vol, (Q + u_dir * t - u_vmin) / u_vext, 0.0).r, 0.0, 1.0);
        if (od * u_sigma > 6.0) return 0.0;
    }
    return exp(-od * u_sigma);
}
float vis_field(vec3 P, vec3 N) {
    vec3 a = (u_world_to_tex * vec4(P + N * u_fstep * u_noff, 1.0)).xyz, d = mat3(u_world_to_tex) * u_dir * u_fstep;
    a += d * fract(ign(gl_FragCoord.xy) + float(u_frame) * 0.618034);
    float T = 1.0; bool in0 = textureLod(u_field, a, 0.0).r > u_iso;
    if (in0 && u_alpha >= 1.0) return 0.0;
    for (int i = 0; i < 2048; ++i, a += d) {
        if (any(lessThan(a, vec3(0))) || any(greaterThan(a, vec3(1)))) return T;
        bool in1 = textureLod(u_field, a, 0.0).r > u_iso;
        if (in1 != in0) { T *= 1.0 - u_alpha; in0 = in1; if (T <= 0.0) return 0.0; }
    }
    return T;
}
void main() {
    ivec2 p = ivec2(gl_FragCoord.xy);
    float d = texelFetch(u_depth, p, 0).r;
    if (d >= 1.0) discard;
    vec4  P4 = u_inv_vp * vec4((gl_FragCoord.xy / u_res) * 2.0 - 1.0, d * 2.0 - 1.0, 1.0);
    vec3  P = P4.xyz / P4.w, N = normalize(mat3(u_inv_view) * dec(texelFetch(u_normal, p, 0).xy));
    float ndl = dot(N, u_dir), v = 0.0;
    if (ndl <= 0.0) { if (u_shadow == 0) discard; }
    else v = u_mode == 1 ? vis_map(P, N, ndl) : u_mode == 2 ? vis_volume(P, N) : vis_field(P, N);
    o = u_shadow != 0 ? vec4(0, 0, v, 1) : vec4(v * ndl, ndl, 0, 0);
}
