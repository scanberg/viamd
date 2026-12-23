#version 410 core

// RAY TRACING: the light at the surfaces of the G-buffer, by paths through the scene. A path begins at a pixel's surface and
// goes in a direction drawn with the density of its cosine, so that the mean over the paths is the irradiance over pi:
//   - of the environment, two hemispheres split at the horizon of the view, where a path leaves the scene;
//   - of the key light, as the surfaces met on the way pass it on: at each of them a ray to a point of the light.
// The key light at the pixel itself is not in it, but its visibility is found beside it, by a ray of its own: the compose pass
// has the highlight to apply it to as well. The surfaces are diffuse.
//
// The scene is a bounding volume hierarchy (raytrace.cpp) over spheres, capsules and triangles in world space, in texture
// buffers. The samples are added to what is there (blending): sums, and how many they are of.

uniform sampler2D      u_depth;
uniform sampler2D      u_normal;
uniform samplerBuffer  u_nodes;         // Four texels each: the box of the first child (min, max), that of the second
uniform isamplerBuffer u_children;      // Of both: a node, or ~(first solid << 3 | count - 1)
uniform samplerBuffer  u_solids;        // Three texels each: (p0, r), (p1, color), (p2, color): md_gl_solid_t

uniform mat4  u_clip_to_world;
uniform mat3  u_view_to_world;
uniform vec3  u_eye;                    // World space
uniform vec3  u_up;                     // The y axis of the view, in world space: the sky is there
uniform vec2  u_inv_size;
uniform vec3  u_light_dir;              // Toward the key light, world space
uniform float u_light_radius;           // Its angular radius
uniform vec3  u_light_irradiance;
uniform vec3  u_sky;
uniform vec3  u_ground;
uniform float u_linear_colors;

uniform int   u_bounces;                // Surfaces a path may meet
uniform int   u_samples;                // Per pixel, in this pass
uniform int   u_first_sample;           // Of all of them
uniform int   u_parts;                  // One tile of so many, others in the next pass
uniform int   u_part;

layout(location = 0) out vec4 out_light;        // The light over pi (RGB), samples
layout(location = 1) out vec4 out_visibility;   // Of the surroundings, of the key light, the luminance of the light squared

const float PI       = 3.14159265;
const float NOTHING  = 1.0e20;
// The most a ray takes: a loop that did not end would hang the GPU, and with it the machine
const int   MAX_STEPS  = 512;
const int   STACK_SIZE = 40;

// Off the surface, against meeting it again: what the geometry is from how it is drawn, and what the depth resolves
const float OFFSET       = 0.01;
const float OFFSET_DEPTH = 5.0e-5;

// https://aras-p.info/texts/CompactNormalStorage.html
vec3 decode_normal(vec2 enc) {
    vec2  f = enc * 4.0 - 2.0;
    float d = dot(f, f);
    return vec3(f * sqrt(max(1.0 - d * 0.25, 0.0)), 1.0 - d * 0.5);
}

// ### RANDOM NUMBERS ###

uint hash(uvec2 p) {
    uint h = p.x * 1664525u + p.y * 22695477u + 1013904223u;
    h ^= h >> 16u; h *= 2246822519u;
    h ^= h >> 13u; h *= 3266489917u;
    return h ^ (h >> 16u);
}

// PCG (O'Neill 2014)
uint rng;
float random() {
    rng = rng * 747796405u + 2891336453u;
    uint w = ((rng >> ((rng >> 28u) + 4u)) ^ rng) * 277803737u;
    w = (w >> 22u) ^ w;
    return float(w >> 8u) / 16777216.0;
}

// ### THE SCENE ###

// The distance to where the ray enters a solid, NOTHING if it does not or starts inside
float intersect_sphere(vec3 c, float r, vec3 o, vec3 d) {
    vec3  oc = o - c;
    float b  = dot(oc, d);
    vec3  q  = oc - b * d;
    float h  = r * r - dot(q, q);
    if (h < 0.0) return NOTHING;
    float t = -b - sqrt(h);
    return t > 0.0 ? t : NOTHING;
}

float intersect_capsule(vec3 a, vec3 b, float r, vec3 o, vec3 d) {
    vec3  ba = b - a, oa = o - a;
    float baba = dot(ba, ba), bard = dot(ba, d), baoa = dot(ba, oa), rdoa = dot(d, oa), oaoa = dot(oa, oa);
    float A = baba - bard * bard;
    float B = baba * rdoa - baoa * bard;
    float C = baba * oaoa - baoa * baoa - r * r * baba;
    float h = B * B - A * C;
    if (h < 0.0) return NOTHING;
    float t = (-B - sqrt(h)) / A;
    float y = baoa + t * bard;
    if (y > 0.0 && y < baba) return t > 0.0 ? t : NOTHING;
    return intersect_sphere(y <= 0.0 ? a : b, r, o, d);
}

// Moeller and Trumbore 1997, of either side
float intersect_triangle(vec3 a, vec3 b, vec3 c, vec3 o, vec3 d) {
    vec3  e1 = b - a, e2 = c - a, p = cross(d, e2);
    float det = dot(e1, p);
    if (abs(det) < 1.0e-12) return NOTHING;
    vec3  s = o - a;
    float u = dot(s, p) / det;
    if (u < 0.0 || u > 1.0) return NOTHING;
    vec3  q = cross(s, e1);
    float v = dot(d, q) / det;
    if (v < 0.0 || u + v > 1.0) return NOTHING;
    float t = dot(e2, q) / det;
    return t > 0.0 ? t : NOTHING;
}

float intersect_solid(int i, vec3 o, vec3 d) {
    vec4 a = texelFetch(u_solids, i * 3);
    if (a.w > 0.0) return intersect_sphere(a.xyz, a.w, o, d);
    vec3 b = texelFetch(u_solids, i * 3 + 1).xyz;
    if (a.w < 0.0) return intersect_capsule(a.xyz, b, -a.w, o, d);
    return intersect_triangle(a.xyz, b, texelFetch(u_solids, i * 3 + 2).xyz, o, d);
}

// The nearest solid along the ray and how far it is, or with any the first found. Returns whether there is one
bool trace(vec3 o, vec3 d, bool any, out float t, out int solid) {
    vec3 inv = 1.0 / (d + vec3(equal(d, vec3(0.0))) * 1.0e-9);
    vec3 oi  = o * inv;
    t = NOTHING;
    solid = -1;

    int stack[STACK_SIZE];
    int depth = 0;
    int node  = 0;
    for (int i = 0; i < MAX_STEPS; ++i) {
        if (node >= 0) {
            ivec2 child = texelFetch(u_children, node).xy;
            vec3 a0 = texelFetch(u_nodes, node * 4).xyz     * inv - oi;
            vec3 a1 = texelFetch(u_nodes, node * 4 + 1).xyz * inv - oi;
            vec3 b0 = texelFetch(u_nodes, node * 4 + 2).xyz * inv - oi;
            vec3 b1 = texelFetch(u_nodes, node * 4 + 3).xyz * inv - oi;
            vec3 a_in = min(a0, a1), a_out = max(a0, a1), b_in = min(b0, b1), b_out = max(b0, b1);
            float ta = max(max(a_in.x, a_in.y), max(a_in.z, 0.0));
            float tb = max(max(b_in.x, b_in.y), max(b_in.z, 0.0));
            bool  a  = ta <= min(min(a_out.x, a_out.y), min(a_out.z, t));
            bool  b  = tb <= min(min(b_out.x, b_out.y), min(b_out.z, t));
            if (a && b) {       // The nearer first
                bool swapped = tb < ta;
                if (depth < STACK_SIZE) stack[depth++] = swapped ? child.x : child.y;
                node = swapped ? child.y : child.x;
                continue;
            }
            if (a) { node = child.x; continue; }
            if (b) { node = child.y; continue; }
        } else {
            int first = ~node >> 3, last = first + (~node & 7);
            for (int s = first; s <= last; ++s) {
                float ts = intersect_solid(s, o, d);
                if (ts < t) {
                    t = ts;
                    solid = s;
                    if (any) return true;
                }
            }
        }
        if (depth == 0) break;
        node = stack[--depth];
    }
    return solid >= 0;
}

// 24 bits as a whole number, which a float holds exactly up to there: not to be rounded, as half more is not
vec3 unpack_color(float c) {
    uint u = uint(c);
    vec3 s = vec3(u & 255u, (u >> 8u) & 255u, u >> 16u) / 255.0;
    return u_linear_colors > 0.5 ? s : mix(s / 12.92, pow((s + 0.055) / 1.055, vec3(2.4)), step(vec3(0.04045), s));
}

// The normal of a solid at p, on the side the ray d comes from, and what it reflects
void surface(int i, vec3 p, vec3 d, out vec3 n, out vec3 albedo) {
    vec4  a = texelFetch(u_solids, i * 3), b = texelFetch(u_solids, i * 3 + 1), c = texelFetch(u_solids, i * 3 + 2);
    float color = b.w;
    if (a.w > 0.0) {
        n = normalize(p - a.xyz);
    } else if (a.w < 0.0) {
        vec3  ba = b.xyz - a.xyz;
        float s  = clamp(dot(p - a.xyz, ba) / dot(ba, ba), 0.0, 1.0);
        n = normalize(p - a.xyz - ba * s);
        if (s > 0.5) color = c.w;
    } else {
        n = normalize(cross(b.xyz - a.xyz, c.xyz - a.xyz));
        if (dot(n, d) > 0.0) n = -n;
    }
    // 1 - F0 of the material: the rest is its highlight, which is not followed
    albedo = unpack_color(color) * 0.96;
}

// ### DIRECTIONS ###

// Duff et al., "Building an Orthonormal Basis, Revisited", 2017
void basis(vec3 n, out vec3 t, out vec3 b) {
    float s = n.z >= 0.0 ? 1.0 : -1.0;
    float a = -1.0 / (s + n.z);
    float c = n.x * n.y * a;
    t = vec3(1.0 + s * n.x * n.x * a, s * c, -s * n.x);
    b = vec3(c, s + n.y * n.y * a, -n.y);
}

vec3 cosine_direction(vec3 n, vec2 u) {
    vec3 t, b;
    basis(n, t, b);
    float r = sqrt(u.x), a = 2.0 * PI * u.y;
    return normalize(t * (r * cos(a)) + b * (r * sin(a)) + n * sqrt(max(1.0 - u.x, 0.0)));
}

vec3 light_direction(vec2 u) {
    vec3 t, b;
    basis(u_light_dir, t, b);
    float r = sqrt(u.x) * u_light_radius, a = 2.0 * PI * u.y;
    return normalize(u_light_dir * cos(r) + (t * cos(a) + b * sin(a)) * sin(r));
}

vec3 environment(vec3 d) {
    return dot(d, u_up) > 0.0 ? u_sky : u_ground;
}

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    float depth = texelFetch(u_depth, pixel, 0).r;
    if (depth >= 1.0) discard;
    // Tiles and not pixels here and there: those traced together, as pixels next to each other are, take as long as if all were
    ivec2 tile = pixel / 32;
    if ((tile.x + 3 * tile.y) % u_parts != u_part) discard;

    vec4 P4 = u_clip_to_world * vec4(vec3(gl_FragCoord.xy * u_inv_size, depth) * 2.0 - 1.0, 1.0);
    vec3 P  = P4.xyz / P4.w;
    vec3 N  = normalize(u_view_to_world * decode_normal(texelFetch(u_normal, pixel, 0).xy));
    float offset = OFFSET + OFFSET_DEPTH * distance(P, u_eye);

    // The first directions follow a sequence even over all four numbers (R4, Roberts 2018), from another start in each pixel:
    // their error falls faster than that of random ones. What comes after the first surface is random
    uvec4 start = uvec4(hash(uvec2(pixel)), hash(uvec2(pixel) + 7919u), hash(uvec2(pixel) + 104729u), hash(uvec2(pixel) + 1299709u));

    vec3  light = vec3(0.0);
    vec2  visible = vec2(0.0);
    float square = 0.0;
    for (int s = 0; s < u_samples; ++s) {
        uint k = uint(u_first_sample + s);
        vec4 u = vec4((start + k * uvec4(3679390609u, 3152041523u, 2700274806u, 2313257605u)) >> 8u) / 16777216.0;
        rng = hash(uvec2(pixel) + uvec2(k * 7919u, k * 104729u));

        float t;
        int   solid;
        vec3  l = light_direction(u.zw);
        if (dot(l, N) > 0.0 && !trace(P + N * offset, l, true, t, solid)) visible.y += 1.0;

        vec3 o = P + N * offset, d = cosine_direction(N, u.xy), through = vec3(1.0), sum = vec3(0.0);
        for (int b = 0; ; ++b) {
            if (!trace(o, d, u_bounces == 0, t, solid)) {
                sum += through * environment(d);
                if (b == 0) visible.x += 1.0;
                break;
            }
            if (b >= min(u_bounces, 64)) break;

            vec3 n, albedo;
            o += d * t;
            surface(solid, o, d, n, albedo);
            o += n * offset;
            through *= albedo;

            l = light_direction(vec2(random(), random()));
            float N_dot_L = dot(n, l), tl;
            int   sl;
            if (N_dot_L > 0.0 && !trace(o, l, true, tl, sl)) sum += through * u_light_irradiance * (N_dot_L / PI);
            d = cosine_direction(n, vec2(random(), random()));
        }
        light += sum;
        float lum = dot(sum, vec3(0.2126, 0.7152, 0.0722));
        square += lum * lum;
    }
    out_light      = vec4(light, float(u_samples));
    out_visibility = vec4(visible, square, 0.0);
}
