#version 410 core
uniform sampler2D u_depth, u_normal; uniform samplerBuffer u_nodes, u_prims; uniform isamplerBuffer u_kids;
uniform mat4 u_inv_vp, u_inv_view, u_view; uniform vec2 u_res;
uniform vec3 u_light, u_eye, u_key, u_sky, u_ground; uniform float u_soft, u_eps; uniform int u_steps, u_stride, u_base; uniform int u_frame, u_spp, u_bounces, u_linear, u_furnace;
layout(location = 0) out vec4 o0;   // the light from all around over pi, samples
layout(location = 1) out vec4 o1;   // visibility of the surroundings, of the key light
const float FAR = 1e20;
vec3 dec(vec2 e) { vec2 f = e * 4.0 - 2.0; float d = dot(f, f); return vec3(f * sqrt(max(1.0 - d / 4.0, 0.0)), 1.0 - d / 2.0); }

uint seed;
float rnd() { seed = seed * 747796405u + 2891336453u; uint w = ((seed >> ((seed >> 28u) + 4u)) ^ seed) * 277803737u; w = (w >> 22u) ^ w; return float(w >> 8u) / 16777216.0; }
uint hash(uvec2 p) { uint h = p.x * 1664525u + p.y * 22695477u + 1013904223u; h ^= h >> 16u; h *= 2246822519u; h ^= h >> 13u; h *= 3266489917u; return h ^ (h >> 16u); }

// t of the first way in past t0, or FAR
float hit_prim(int i, vec3 o, vec3 d) {
    vec4 a = texelFetch(u_prims, i * 3);
    if (a.w > 0.0) {
        vec3 oc = o - a.xyz; float b = dot(oc, d); vec3 q = oc - b * d; float h = a.w * a.w - dot(q, q);
        if (h < 0.0) return FAR;
        float t = -b - sqrt(h); return t > 0.0 ? t : FAR;
    }
    vec3 p1 = texelFetch(u_prims, i * 3 + 1).xyz;
    if (a.w < 0.0) {
        float r = -a.w; vec3 ba = p1 - a.xyz, oa = o - a.xyz;
        float baba = dot(ba, ba), bard = dot(ba, d), baoa = dot(ba, oa), rdoa = dot(d, oa), oaoa = dot(oa, oa);
        float A = baba - bard * bard, B = baba * rdoa - baoa * bard, C = baba * oaoa - baoa * baoa - r * r * baba, h = B * B - A * C;
        if (h < 0.0) return FAR;
        float t = (-B - sqrt(h)) / A, y = baoa + t * bard;
        if (y > 0.0 && y < baba) return t > 0.0 ? t : FAR;
        vec3 oc = y <= 0.0 ? oa : o - p1; B = dot(d, oc); C = dot(oc, oc) - r * r; h = B * B - C;
        if (h > 0.0) { t = -B - sqrt(h); return t > 0.0 ? t : FAR; }
        return FAR;
    }
    vec3 e1 = p1 - a.xyz, e2 = texelFetch(u_prims, i * 3 + 2).xyz - a.xyz, p = cross(d, e2); float det = dot(e1, p);
    if (abs(det) < 1e-12) return FAR;
    vec3 s = o - a.xyz; float u = dot(s, p) / det; if (u < 0.0 || u > 1.0) return FAR;
    vec3 q = cross(s, e1); float v = dot(d, q) / det; if (v < 0.0 || u + v > 1.0) return FAR;
    float t = dot(e2, q) / det; return t > 0.0 ? t : FAR;
}
bool trace(vec3 o, vec3 d, bool any, out float t, out int prim) {
    vec3 inv = 1.0 / (d + vec3(equal(d, vec3(0.0))) * 1e-9), oi = o * inv; t = FAR; prim = -1;
    int stack[40]; int sp = 0, node = 0;
    for (int step = 0; step < u_steps; ++step) {      // never without an end: a loop that does not stop hangs the GPU of everyone
        if (node >= 0) {
            int b = node * 4; ivec2 k = texelFetch(u_kids, node).xy;
            vec3 a0 = texelFetch(u_nodes, b).xyz * inv - oi, a1 = texelFetch(u_nodes, b + 1).xyz * inv - oi, b0 = texelFetch(u_nodes, b + 2).xyz * inv - oi, b1 = texelFetch(u_nodes, b + 3).xyz * inv - oi;
            vec3 an = min(a0, a1), ax = max(a0, a1), bn = min(b0, b1), bx = max(b0, b1);
            float ta = max(max(an.x, an.y), max(an.z, 0.0)), tb = max(max(bn.x, bn.y), max(bn.z, 0.0));
            bool ha = ta <= min(min(ax.x, ax.y), min(ax.z, t)), hb = tb <= min(min(bx.x, bx.y), min(bx.z, t));
            if (ha && hb) { bool s = tb < ta; if (sp < 40) stack[sp++] = s ? k.x : k.y; node = s ? k.y : k.x; continue; }
            if (ha) { node = k.x; continue; }
            if (hb) { node = k.y; continue; }
        } else {
            int c = ~node, i = c >> 3, e = i + (c & 7);
            for (; i <= e; ++i) { float h = hit_prim(i, o, d); if (h < t) { t = h; prim = i; if (any) return true; } }
        }
        if (sp == 0) break;
        node = stack[--sp];
    }
    return prim >= 0;
}
vec3 unpack(float c) { uint u = uint(c); vec3 s = vec3(u & 255u, (u >> 8u) & 255u, u >> 16u) / 255.0; return u_linear != 0 ? s : mix(s / 12.92, pow((s + 0.055) / 1.055, vec3(2.4)), step(vec3(0.04045), s)); }
void surface(int i, vec3 p, vec3 d, out vec3 n, out vec3 albedo) {
    vec4 a = texelFetch(u_prims, i * 3), b = texelFetch(u_prims, i * 3 + 1), c = texelFetch(u_prims, i * 3 + 2);
    float col = b.w;
    if (a.w > 0.0) n = normalize(p - a.xyz);
    else if (a.w < 0.0) { vec3 ba = b.xyz - a.xyz; float s = clamp(dot(p - a.xyz, ba) / dot(ba, ba), 0.0, 1.0); n = normalize(p - a.xyz - ba * s); if (s > 0.5) col = c.w; }
    else { n = normalize(cross(b.xyz - a.xyz, c.xyz - a.xyz)); if (dot(n, d) > 0.0) n = -n; }
    albedo = u_furnace != 0 ? vec3(1.0) : unpack(col) * 0.96;
}
void basis(vec3 n, out vec3 t, out vec3 b) { float s = n.z >= 0.0 ? 1.0 : -1.0, a = -1.0 / (s + n.z), c = n.x * n.y * a; t = vec3(1.0 + s * n.x * n.x * a, s * c, -s * n.x); b = vec3(c, s + n.y * n.y * a, -n.y); }
vec3 cosine(vec3 n, vec2 u) { vec3 t, b; basis(n, t, b); float r = sqrt(u.x), a = 6.2831853 * u.y; return normalize(t * (r * cos(a)) + b * (r * sin(a)) + n * sqrt(max(1.0 - u.x, 0.0))); }
vec3 to_light(vec2 u) { vec3 t, b; basis(u_light, t, b); float r = sqrt(u.x) * u_soft, a = 6.2831853 * u.y; return normalize(u_light * cos(r) + (t * cos(a) + b * sin(a)) * sin(r)); }
vec3 env(vec3 d) { return (mat3(u_view) * d).y > 0.0 ? u_sky : u_ground; }

void main() {
    ivec2 px = ivec2(gl_FragCoord.xy); float z = texelFetch(u_depth, px, 0).r;
    if (z >= 1.0) discard;
    if (u_stride > 1 && (px.x + 2 * px.y + u_frame) % u_stride != 0) discard;
    vec4 P4 = u_inv_vp * vec4((gl_FragCoord.xy / u_res) * 2.0 - 1.0, z * 2.0 - 1.0, 1.0);
    vec3 P = P4.xyz / P4.w, N = normalize(mat3(u_inv_view) * dec(texelFetch(u_normal, px, 0).xy)), L = vec3(0.0); vec2 vis = vec2(0.0);
    float eps = u_eps + 5e-5 * distance(P, u_eye);
    uvec4 shift = uvec4(hash(uvec2(px)), hash(uvec2(px) + 7919u), hash(uvec2(px) + 104729u), hash(uvec2(px) + 1299709u));
    for (int s = 0; s < u_spp; ++s) {
        uint k = uint(u_base + s);
        vec4 u = vec4((shift + k * uvec4(3679390609u, 3152041523u, 2700274806u, 2313257605u)) >> 8u) / 16777216.0;     // R4: evenly over the first two directions
        seed = hash(uvec2(px) + uvec2(k * 7919u, k * 104729u));
        float t; int i;
        vec3 d = to_light(u.zw);
        if (dot(d, N) > 0.0 && !trace(P + N * eps, d, true, t, i)) vis.y += 1.0;
        vec3 p = P, n = N, thr = vec3(1.0); d = cosine(N, u.xy);
        for (int b = 0; b <= 64; ++b) {
            if (!trace(p + n * eps, d, u_bounces == 0, t, i)) { L += thr * env(d); if (b == 0) vis.x += 1.0; break; }
            if (b >= u_bounces) break;
            vec3 a; p = p + n * eps + d * t; surface(i, p, d, n, a); thr *= a;
            vec3 l = to_light(vec2(rnd(), rnd())); float nl = dot(n, l), tl; int il;
            if (nl > 0.0 && !trace(p + n * eps, l, true, tl, il)) L += thr * u_key * (nl / 3.14159265);
            d = cosine(n, vec2(rnd(), rnd()));
        }
    }
    o0 = vec4(L, float(u_spp)); o1 = vec4(vis, 0.0, 0.0);
}
