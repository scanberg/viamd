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
//
// What light passes through (TRANSLUCENT, VOLUMES):
//   - the faces of a translucent surface stop a path with a probability of their opacity. What it encloses stops it too, by its
//     optical density: a path that came in from outside at the face where it did, as the surface is drawn (surface_shade.glsl,
//     medium_radiance), one that began inside where it is, from where it goes on in any direction;
//   - a volume seen through a transfer function stops it by its opacity, and lets it go on in any direction;
//   - a ray to the light is not stopped but dimmed, by all of it.
//
// LAYERS: the light of the translucent themselves, of those in front of the surface in the G-buffer. A ray of the camera finds all
// of them, and one is drawn by how much of the pixel it makes. What is kept is its radiance as traced, and beside it that of the
// same with nothing in the way of the light, which is how it is drawn (surface_shade.glsl, dvr.frag): the image of them is scaled by
// the one over the other. So it stays as it was where nothing is in the way, and all of its detail is its own.

// COPIES: solids that are drawn in many places are in the hierarchy once, where they were given, and what is above has a door for each
// of these places: a node that takes the ray to where they are.

#ifndef COPIES
#define COPIES 0
#endif
#ifndef TRANSLUCENT
#define TRANSLUCENT 0
#endif
#ifndef VOLUMES
#define VOLUMES 0       // How many
#endif
#ifndef LAYERS
#define LAYERS 0
#endif
#ifndef LOOK
#define LOOK 0          // 1: of the layers only what there is in each pixel (out_features), no light
#endif

uniform sampler2D      u_depth;
uniform sampler2D      u_normal;
uniform samplerBuffer  u_nodes;         // Six texels each: the least x of the boxes of its four children, the most, those of y, of z
uniform isamplerBuffer u_children;      // Each a node, or ~(first solid << 3 | count - 1), or ~(door << 3 | DOOR), or NO_CHILD. A door is a
                                        // node too: its first child is where to go on, its first three boxes the rows of the transform
uniform int            u_root;
uniform samplerBuffer  u_solids;        // Three texels each: (p0, r), (p1, color), (p2, color): md_gl_solid_t. The last of a
                                        // triangle is no color: 0, or of a translucent one: opacity * 255 | medium << 8
#if TRANSLUCENT
uniform usamplerBuffer u_normals;       // Of the corners of the translucent triangles
uniform float u_density[32];            // Of the media: what of the light is stopped per unit of length
#endif

uniform mat4  u_clip_to_world;
uniform mat3  u_view_to_world;
uniform vec3  u_eye;                    // World space
uniform vec3  u_tolerance;              // How far the solids may be from what is drawn: at least, by how much more per length from
uniform vec3  u_tolerance_eye;          // here (raytrace::Tolerance), at most
uniform vec3  u_up;                     // The y axis of the view, in world space: the sky is there
uniform vec2  u_inv_size;
uniform vec3  u_light_dir;              // Toward the key light, world space
uniform float u_light_radius;           // Its angular radius
uniform vec3  u_light_irradiance;
uniform vec3  u_sky;
uniform vec3  u_ground;
uniform float u_bounce_light;           // How much surfaces pass on of the light that their color reflects
uniform float u_linear_colors;

uniform int   u_bounces;                // Surfaces a path may meet
uniform int   u_samples;                // Per pixel, in this pass
uniform int   u_first_sample;           // Of all of them
uniform int   u_parts;                  // One tile of so many, others in the next pass
uniform int   u_part;

// While the view moves: what was carried over from the last one (raytrace_filter.frag, PASS_CARRY). A pixel with fewer samples than
// are needed has one whichever part it is in, and whether the key light reaches the surface is found in all of them, as it turns
// with the view. 0: the parts have both, the rest has neither
uniform sampler2D u_carried_light;
uniform float u_needed;
uniform int   u_key_samples;
uniform int   u_key_everywhere;         // 0: those too only where there are paths

#if LAYERS
uniform float u_roughness;
uniform float u_F0;
uniform float u_basic;                  // As surface_shade.glsl of mdlib
uniform float u_basic_ambient;
uniform float u_basic_specular;
uniform float u_basic_light;
uniform float u_shadows;                // 0: the key light reaches all of them
uniform vec3  u_layers_min;             // The box around them
uniform vec3  u_layers_max;

#if LOOK
layout(location = 0) out vec4 out_features;
#else
layout(location = 0) out vec4 out_light;        // The radiance as traced (RGB), samples
layout(location = 1) out vec4 out_reference;    // With nothing in the way, the luminance of the difference squared
layout(location = 2) out vec4 out_features;     // Summed as they are: the mean of the faces' normals (view space, xy), how far the one
                                                // is that makes the most of the pixel, and what they hide
#endif
#else
layout(location = 0) out vec4 out_light;        // The light over pi (RGB), samples
layout(location = 1) out vec4 out_visibility;   // Of the surroundings, of the key light, the luminance of the light squared,
                                                // samples of the key light
#endif

const float PI       = 3.14159265;
const float NOTHING  = 1.0e20;
// The most a ray takes: a loop that did not end would hang the GPU, and with it the machine
const int   MAX_STEPS  = 512;
#if COPIES
const int   STACK_SIZE = 64;
#else
const int   STACK_SIZE = 48;
#endif
const int   NO_CHILD   = 0x7FFFFFFF;
const int   DOOR       = 7;

// A ray from a surface begins at it, off it by no more than what the depth resolves (OFFSET_DEPTH, per length from the eye): from
// farther off it would begin inside of what the surface runs into, and there the light would leak in along where they meet, or be
// stopped by what is not in its way. But a surface may be made of triangles which are not quite where it is drawn: what is met of those
// less than OFFSET above it is the surface itself (Ground). Spheres and capsules are never met again from where they are left
const float OFFSET       = 0.01;
const float OFFSET_DEPTH = 5.0e-5;
const float OFFSET_LEAST = 1.0e-4;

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

#if LAYERS
// The faces of a surface are flat, and lie a little off where it is drawn: where it meets a sphere or a capsule its points may be inside
// of that by as much. A ray of one that leads farther in is stopped there. Not those of the opaque, which may be drawn within
// what is traced: the flat ends of dashes
bool  on_face = false;                  // It begins at a face
const float SKIN = 0.02;
bool in_skin(float inside, float r) { return on_face && inside < 0.0 && inside > -2.0 * SKIN * r; }     // inside: distance squared less r squared
#endif

// The distance to where the ray enters a solid, NOTHING if it does not or starts inside
float intersect_sphere(vec3 c, float r, vec3 o, vec3 d) {
    vec3  oc = o - c;
    float b  = dot(oc, d);
#if LAYERS
    if (b < 0.0 && in_skin(dot(oc, oc) - r * r, r)) return 0.0;
#endif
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
#if LAYERS
    if (B < 0.0 && baoa > 0.0 && baoa < baba && in_skin(C / baba, r)) return 0.0;
#endif
    if (y > 0.0 && y < baba) return t > 0.0 ? t : NOTHING;
    return intersect_sphere(y <= 0.0 ? a : b, r, o, d);
}

// Moeller and Trumbore 1997, of either side
float intersect_triangle(vec3 a, vec3 b, vec3 c, vec3 o, vec3 d, out float det, out vec2 uv) {
    vec3  e1 = b - a, e2 = c - a, p = cross(d, e2);
    uv  = vec2(0.0);
    det = dot(e1, p);       // Positive where it is met from outside
    if (abs(det) < 1.0e-12) return NOTHING;
    vec3  s = o - a;
    float u = dot(s, p) / det;
    if (u < 0.0 || u > 1.0) return NOTHING;
    vec3  q = cross(s, e1);
    float v = dot(d, q) / det;
    if (v < 0.0 || u + v > 1.0) return NOTHING;
    uv = vec2(u, v);
    float t = dot(e2, q) / det;
    return t > 0.0 ? t : NOTHING;
}

// face: whether it is a triangle. code: of a translucent one, else 0. leaving: 1 where the ray goes out through it, -1 where it comes in
float intersect_solid(int i, vec3 o, vec3 d, out int code, out float leaving, out bool face) {
    code = 0;
    leaving = 0.0;
    vec4 a = texelFetch(u_solids, i * 3);
    face = a.w == 0.0;
    if (a.w > 0.0) return intersect_sphere(a.xyz, a.w, o, d);
    vec3 b = texelFetch(u_solids, i * 3 + 1).xyz;
    if (a.w < 0.0) return intersect_capsule(a.xyz, b, -a.w, o, d);
    vec4  c = texelFetch(u_solids, i * 3 + 2);
    float det;
    vec2  uv;
    float t = intersect_triangle(a.xyz, b, c.xyz, o, d, det, uv);
#if TRANSLUCENT
    code = int(c.w);
    leaving = det > 0.0 ? -1.0 : 1.0;
#endif
    return t;
}

vec3 srgb_to_linear(vec3 s) {
    return mix(s / 12.92, pow((s + 0.055) / 1.055, vec3(2.4)), step(vec3(0.04045), s));
}

// 24 bits as a whole number, which a float holds exactly up to there: not to be rounded, as half more is not
vec3 unpack_color(float c) {
    uint u = uint(c);
    vec3 s = vec3(u & 255u, (u >> 8u) & 255u, u >> 16u) / 255.0;
    return u_linear_colors > 0.5 ? s : srgb_to_linear(s);
}

// What a ray is to find
const int NEAREST = 0;      // The first that stops it
const int LIGHT   = 1;      // Whether any does, and else what is left of the light (through)
const int FACES   = 2;      // The translucent faces up to t (crossing)
const int WITHIN  = 3;      // The media it begins in (within)

#if TRANSLUCENT
const float FAINT = 0.3;
float through;
vec4  within;               // The sum of the densities, that of the colors times the density: (RGB, density)

// The faces passed on the way, the nearest first: how far, and which, ~ of it where it is entered. The farthest are left out
// where there are more
#if LAYERS
const int CROSSINGS = 16;
#else
const int CROSSINGS = 8;
#endif
float crossing_t[CROSSINGS];
int   crossing[CROSSINGS];
int   crossings;

void crossing_add(float t, int face) {
    int i = crossings < CROSSINGS ? crossings++ : CROSSINGS;
    for (; i > 0 && crossing_t[i - 1] > t; --i) {
        if (i < CROSSINGS) {
            crossing_t[i] = crossing_t[i - 1];
            crossing[i]   = crossing[i - 1];
        }
    }
    if (i < CROSSINGS) {
        crossing_t[i] = t;
        crossing[i]   = face;
    }
}

// The medium behind a face
vec4 medium_of(int solid) {
    float density = u_density[int(texelFetch(u_solids, solid * 3 + 2).w) >> 8];
    return density > 0.0 ? vec4(unpack_color(texelFetch(u_solids, solid * 3 + 1).w), 1.0) * density : vec4(0.0);
}
#endif

#if COPIES
int copy;                   // The door to the one that the solid found is in, -1: none

// Rows of a transform, as a door has them
struct Rows { vec4 x, y, z; };
Rows rows_of(int door) {
    return Rows(texelFetch(u_nodes, door * 6), texelFetch(u_nodes, door * 6 + 1), texelFetch(u_nodes, door * 6 + 2));
}
vec3 transform(Rows m, vec4 v) { return vec3(dot(m.x, v), dot(m.y, v), dot(m.z, v)); }
#endif

// The surface a ray begins at: its normal, and how far above it opaque triangles are of others, and translucent ones
struct Ground { vec3 N; float opaque, translucent; };
const Ground NO_GROUND = Ground(vec3(0.0), -1.0, -1.0);
Ground ground = NO_GROUND;

// How far (from no farther than t, and no farther) and which it is. Returns whether there is one
bool trace(vec3 o, vec3 d, int what, inout float t, out int solid) {
    vec3 inv = 1.0 / (d + vec3(equal(d, vec3(0.0))) * 1.0e-9);
    vec3 oi  = o * inv;
    float rise = dot(d, ground.N);
    if (rise <= 0.0) rise = NOTHING;        // Into the surface: whatever is there
    solid = -1;
#if TRANSLUCENT
    float depth_within = 0.0;
    through   = 1.0;
    within    = vec4(0.0);
    crossings = 0;
#endif

#if COPIES
    vec3 o_all = o, d_all = d;
    int  door = -1;         // That it is behind
    copy = -1;
#endif

    int stack[STACK_SIZE];
    int depth = 0;
    int node  = u_root;
    for (int i = 0; i < MAX_STEPS; ++i) {
        if (node >= 0) {
            ivec4 child = texelFetch(u_children, node);
            vec4 x0 = texelFetch(u_nodes, node * 6) * inv.x - oi.x,     x1 = texelFetch(u_nodes, node * 6 + 1) * inv.x - oi.x;
            vec4 y0 = texelFetch(u_nodes, node * 6 + 2) * inv.y - oi.y, y1 = texelFetch(u_nodes, node * 6 + 3) * inv.y - oi.y;
            vec4 z0 = texelFetch(u_nodes, node * 6 + 4) * inv.z - oi.z, z1 = texelFetch(u_nodes, node * 6 + 5) * inv.z - oi.z;
            vec4 enter = max(max(min(x0, x1), min(y0, y1)), max(min(z0, z1), vec4(0.0)));
            vec4 leave = min(min(max(x0, x1), max(y0, y1)), min(max(z0, z1), vec4(t)));
            // The nearest first, the others are put aside
            float nearest = NOTHING;
            int   next = NO_CHILD;
            for (int c = 0; c < 4; ++c) {
                if (enter[c] > leave[c] || child[c] == NO_CHILD) continue;
                int aside = child[c];
                if (enter[c] < nearest) {
                    aside   = next;
                    next    = child[c];
                    nearest = enter[c];
                }
                if (aside != NO_CHILD && depth < STACK_SIZE) stack[depth++] = aside;
            }
            if (next != NO_CHILD) { node = next; continue; }
#if COPIES
        } else if ((~node & 7) == DOOR) {
            // Nothing in a copy is translucent
            if (depth < STACK_SIZE && what != FACES && what != WITHIN) {
                stack[depth++] = NO_CHILD;      // From there on it is back
                door = ~node >> 3;
                Rows m = rows_of(door);
                o    = transform(m, vec4(o_all, 1.0));
                d    = transform(m, vec4(d_all, 0.0));
                inv  = 1.0 / (d + vec3(equal(d, vec3(0.0))) * 1.0e-9);
                oi   = o * inv;
                node = texelFetch(u_children, door).x;
                continue;
            }
#endif
        } else {
            int first = ~node >> 3, last = first + (~node & 7);
            for (int s = first; s <= last; ++s) {
                int   code;
                float leaving;
                bool  face;
                float ts = intersect_solid(s, o, d, code, leaving, face);
                if (ts >= t || (face && ts * rise < (code != 0 ? ground.translucent : ground.opaque))) continue;
#if TRANSLUCENT
                if (code != 0) {
                    float opacity = float(code & 255) / 255.0;
                    if (what == LIGHT) {
                        // The way inside of it: to where it is left, less that to where it is entered, in any order
                        through      *= 1.0 - opacity;
                        depth_within += leaving * u_density[code >> 8] * ts;
                        // Not followed to the end where little is left: stopped, or else worth more by as much as it is seldom
                        if (through < FAINT) {
                            if (random() * FAINT >= through) return true;
                            through = FAINT;
                        }
                        continue;
                    }
                    if (what == WITHIN) {
                        within += leaving * medium_of(s);
                        continue;
                    }
                    if (what == FACES) {
                        crossing_add(ts, leaving > 0.0 ? s : ~s);
                        continue;
                    }
                    if (random() >= opacity) {
                        if (u_density[code >> 8] > 0.0) crossing_add(ts, leaving > 0.0 ? s : ~s);
                        continue;
                    }
                } else if (what == WITHIN || what == FACES) {
                    continue;
                }
#endif
                t = ts;
                solid = s;
#if COPIES
                copy = door;
#endif
                if (what == LIGHT) return true;
            }
        }
        if (depth == 0) break;
        node = stack[--depth];
#if COPIES
        if (node == NO_CHILD) {
            if (depth == 0) break;
            node = stack[--depth];
            door = -1;
            o    = o_all;
            d    = d_all;
            inv  = 1.0 / (d + vec3(equal(d, vec3(0.0))) * 1.0e-9);
            oi   = o * inv;
        }
#endif
    }
#if TRANSLUCENT
    through *= exp(-max(depth_within, 0.0));
#endif
    return solid >= 0;
}

// ### VOLUMES ###

#if VOLUMES > 0
// A medium as dense as its transfer function has it, in which light is stopped, and from where it goes on in any direction
uniform sampler3D u_volume[VOLUMES];
uniform sampler2D u_transfer[VOLUMES];              // The transfer function: a color and an opacity, as dvr.frag takes it
uniform sampler3D u_bounds[VOLUMES];                // The most there is in each block of BLOCK voxels, per length of the volume
uniform mat4  u_world_to_volume[VOLUMES];
uniform vec2  u_transfer_range[VOLUMES];            // The value it begins at, one over how far it goes
uniform vec4  u_volume_planes[VOLUMES * 8];         // What is behind any is cut off
uniform int   u_volume_plane_count[VOLUMES];

const float BLOCK = 8.0;
const float SLABS = 150.0;                          // The opacities are of a slab of this part of the volume
const int   MAX_TRACK = 384;

// Along the ray up to t, from one point to the next where it could be stopped were all of a block as dense as the densest in it
// (Woodcock tracking): it is by as much as there is of that. So nothing is missed however thin, what is empty is passed over,
// and it takes as many looks as there is to stop it.
// light: what is left of it (ratio tracking) is multiplied to left. Else where it is stopped: true, with t and the color of there
bool track(sampler3D volume, sampler2D transfer, sampler3D bounds, int v, vec3 o, vec3 d, bool light, inout float left, inout float t, inout vec3 color) {
    vec3  p = (u_world_to_volume[v] * vec4(o, 1.0)).xyz;
    vec3  r = mat3(u_world_to_volume[v]) * d;
    r += vec3(equal(r, vec3(0.0))) * 1.0e-9;
    vec3  inv = 1.0 / r;
    vec3  a = -p * inv, b = (1.0 - p) * inv, lo = min(a, b), hi = max(a, b);
    float at = max(max(lo.x, lo.y), max(lo.z, 0.0)), end = min(min(hi.x, hi.y), min(hi.z, t));
    for (int i = 0; i < u_volume_plane_count[v]; ++i) {
        vec4  plane = u_volume_planes[v * 8 + i];
        float h = dot(plane.xyz, p) + plane.w, along = dot(plane.xyz, r);
        if (abs(along) < 1.0e-12) {
            if (h < 0.0) return false;
        } else if (along > 0.0) {
            at = max(at, -h / along);
        } else {
            end = min(end, -h / along);
        }
    }
    if (at >= end) return false;

    // From block to block (Amanatides and Woo 1987)
    ivec3 last = textureSize(bounds, 0) - 1;
    vec3  size = BLOCK / vec3(textureSize(volume, 0));
    ivec3 block = clamp(ivec3(floor((p + r * at) / size)), ivec3(0), last), way = ivec3(sign(r));
    vec3  next = ((vec3(block) + max(sign(r), 0.0)) * size - p) * inv, wide = size * abs(inv);
    float per_length = length(r), most = texelFetch(bounds, block, 0).r * per_length;
    float go = -log(1.0 - random());
    for (int i = 0; i < MAX_TRACK; ++i) {
        float out_at = min(min(next.x, next.y), min(next.z, end));
        float depth  = most * (out_at - at);
        if (go >= depth) {
            go -= depth;
            at  = out_at;
            if (at >= end) return false;
            if (next.x <= at)      { block.x += way.x; next.x += wide.x; }
            else if (next.y <= at) { block.y += way.y; next.y += wide.y; }
            else                   { block.z += way.z; next.z += wide.z; }
            if (any(lessThan(block, ivec3(0))) || any(greaterThan(block, last))) return false;
            most = texelFetch(bounds, block, 0).r * per_length;
            continue;
        }
        at += go / most;
        go  = -log(1.0 - random());
        float x  = clamp((textureLod(volume, p + r * at, 0.0).r - u_transfer_range[v].x) * u_transfer_range[v].y, 0.0, 1.0);
        vec4  tf = textureLod(transfer, vec2(x, 0.5), 0.0);
        float stops = -log(max(1.0 - tf.a, 1.0e-6)) * SLABS * per_length / most;
        if (light) {
            left *= max(1.0 - stops, 0.0);
            if (left < 0.1) {
                if (random() * 0.1 >= left) { left = 0.0; return true; }
                left = 0.1;
            }
        } else if (random() < stops) {
            t = at;
            color = srgb_to_linear(clamp(tf.rgb, 0.0, 1.0));
            return true;
        }
    }
    return false;
}

#define TRACK(v, light, left) track(u_volume[v], u_transfer[v], u_bounds[v], v, o, d, light, left, t, color)

// All of them, one after the other: each stops the ray by itself, the nearest of where they do counts
bool volumes_stop(vec3 o, vec3 d, inout float t, inout vec3 color) {
    float left = 1.0;
    bool  stopped = TRACK(0, false, left);
#if VOLUMES > 1
    if (TRACK(1, false, left)) stopped = true;
#endif
#if VOLUMES > 2
    if (TRACK(2, false, left)) stopped = true;
#endif
    return stopped;
}

float volumes_through(vec3 o, vec3 d) {
    float left = 1.0, t = NOTHING;
    vec3  color;
    TRACK(0, true, left);
#if VOLUMES > 1
    if (left > 0.0) TRACK(1, true, left);
#endif
#if VOLUMES > 2
    if (left > 0.0) TRACK(2, true, left);
#endif
    return left;
}
#endif

// ### WHAT A PATH MEETS ###

// The normal of the solid found (trace) at p, on the side the ray d comes from, and what it reflects
void surface(int i, vec3 p, vec3 d, out vec3 n, out vec3 albedo) {
#if COPIES
    Rows m;
    if (copy >= 0) {
        m = rows_of(copy);
        p = transform(m, vec4(p, 1.0));
        d = transform(m, vec4(d, 0.0));
    }
#endif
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
#if COPIES
    if (copy >= 0) n = normalize(m.x.xyz * n.x + m.y.xyz * n.y + m.z.xyz * n.z);
#endif
    // 1 - F0 of the material: the rest is its highlight, which is not followed
    albedo = unpack_color(color) * (0.96 * u_bounce_light);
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

vec3 sphere_direction(vec2 u) {
    float z = 1.0 - 2.0 * u.x, r = sqrt(max(1.0 - z * z, 0.0)), a = 2.0 * PI * u.y;
    return vec3(r * cos(a), r * sin(a), z);
}

// ### PATHS ###

// What of the light from the direction d comes to o
float light_through(vec3 o, vec3 d) {
    float t = NOTHING;
    int   solid;
    if (trace(o, d, LIGHT, t, solid)) return 0.0;
    float left = 1.0;
#if TRANSLUCENT
    left *= through;
#endif
#if VOLUMES > 0
    if (left > 0.0) left *= volumes_through(o, d);
#endif
    return left;
}

// The media at p
vec4 media_at(vec3 p, vec3 toward_eye) {
#if TRANSLUCENT
    float t = NOTHING;
    int   solid;
    Ground of = ground;
    ground = NO_GROUND;
    trace(p, toward_eye, WITHIN, t, solid);
    ground = of;
    return within.w > 1.0e-4 ? max(within, 0.0) : vec4(0.0);
#else
    return vec4(0.0);
#endif
}

const int OPEN    = 0;
const int SURFACE = 1;
const int INSIDE  = 2;      // Of a medium or a volume

// What stops a path from o along d, and where. media: those it is in, there and then here
int meet(vec3 o, vec3 d, inout vec4 media, out vec3 p, out vec3 n, out vec3 albedo) {
    float t = NOTHING;
    int   solid;
    int   met = trace(o, d, NEAREST, t, solid) ? SURFACE : OPEN;
    n = vec3(0.0);
    albedo = vec3(0.0);
#if VOLUMES > 0
    if (volumes_stop(o, d, t, albedo)) met = INSIDE;
#endif
#if TRANSLUCENT
    float left = -log(1.0 - random()), at = 0.0;
    int   outer = -1, inner = -1;       // The faces it came in by, the first and the last of those it is still behind
    float outer_t = 0.0, inner_t = 0.0;
    vec4  outside = media;              // The media before the last
    for (int i = 0; i <= crossings; ++i) {
        bool  last = i == crossings || crossing_t[i] >= t;
        float to   = last ? t : crossing_t[i];
        if (media.w > 1.0e-4 && !(last && met == OPEN)) {
            float depth = media.w * (to - at);
            if (left < depth) {
                if (inner >= 0) {       // At the face it came in by
                    t     = inner_t;
                    solid = inner;
#if COPIES
                    copy  = -1;
#endif
                    media = outside;
                    met   = SURFACE;
                } else {
                    t      = at + left / media.w;
                    albedo = media.rgb / media.w;
                    met    = INSIDE;
                }
                break;
            }
            left -= depth;
        }
        if (last) break;
        at = to;
        if (crossing[i] < 0) {
            inner   = ~crossing[i];
            inner_t = at;
            outside = media;
            if (outer < 0) {
                outer   = inner;
                outer_t = inner_t;
            }
            media += medium_of(inner);
        } else {
            media = max(media - medium_of(crossing[i]), 0.0);
            if (inner == outer) outer = -1;
            inner   = outer;
            inner_t = outer_t;
            outside = vec4(0.0);
        }
    }
#endif
    p = o + d * t;
    if (met == SURFACE) surface(solid, p, d, n, albedo);
    return met;
}

// The light that comes to o from the direction d. open: how much of it is of the surroundings, with nothing met on the way
vec3 path(vec3 o, vec3 d, vec4 media, float offset, out float open) {
    vec3 through_all = vec3(1.0), sum = vec3(0.0);
    open = 0.0;
    if (u_bounces == 0) {
        open = light_through(o, d);
        return environment(d) * open;
    }
    for (int b = 0; ; ++b) {
        vec3 p, n, albedo;
        int  met = meet(o, d, media, p, n, albedo);
        if (met == OPEN) {
            sum += through_all * environment(d);
            if (b == 0) open = 1.0;
            break;
        }
        if (b >= min(u_bounces, 64)) break;

        through_all *= albedo;
        vec3 l = light_direction(vec2(random(), random()));
        if (met == SURFACE) {
            o = p + n * (OFFSET_DEPTH * distance(p, u_eye) + OFFSET_LEAST);
            ground = Ground(n, offset, offset);
#if LAYERS
            on_face = false;
#endif
            float N_dot_L = dot(n, l);
            if (N_dot_L > 0.0) sum += through_all * u_light_irradiance * (N_dot_L / PI * light_through(o, l));
            d = cosine_direction(n, vec2(random(), random()));
        } else {
            o = p;
            ground = NO_GROUND;
#if LAYERS
            on_face = false;
#endif
            sum += through_all * u_light_irradiance * (light_through(o, l) / (4.0 * PI));
            d = sphere_direction(vec2(random(), random()));
        }
    }
    return sum;
}

// The first directions follow a sequence even over all of their numbers (R4, Roberts 2018), from another start in each pixel: their
// error falls faster than that of random ones. What comes after the first surface is random
uvec4 first_start(ivec2 pixel) {
    return uvec4(hash(uvec2(pixel)), hash(uvec2(pixel) + 7919u), hash(uvec2(pixel) + 104729u), hash(uvec2(pixel) + 1299709u));
}

#if !LAYERS
vec4 first_numbers(ivec2 pixel, uint k) {
    return vec4((first_start(pixel) + k * uvec4(3679390609u, 3152041523u, 2700274806u, 2313257605u)) >> 8u) / 16777216.0;
}
#else
// Two more for a layer (R6): which of them it is, and by which of the two ways it is lit
vec4 first_numbers(ivec2 pixel, uint k, out vec2 choices) {
    uvec2 start = uvec2(hash(uvec2(pixel) + 15485863u), hash(uvec2(pixel) + 32452843u));
    choices = vec2((start + k * uvec2(3859688306u, 3468523226u)) >> 8u) / 16777216.0;
    return vec4((first_start(pixel) + k * uvec4(3117001274u, 2801104767u, 2517223199u, 2262111973u)) >> 8u) / 16777216.0;
}
#endif

// By the depth of the G-buffer: 1 at the near plane, 0 at the far plane and where nothing is
vec3 to_world(vec2 pixel, float depth) {
    vec4 p = u_clip_to_world * vec4(pixel * u_inv_size * 2.0 - 1.0, 1.0 - 2.0 * depth, 1.0);
    return p.xyz / p.w;
}

float luminance(vec3 c) { return dot(c, vec3(0.2126, 0.7152, 0.0722)); }

// Tiles and not pixels here and there: those traced together, as pixels next to each other are, take as long as if all were
bool other_part(ivec2 pixel) {
    ivec2 tile = pixel / 32;
    return (tile.x + 3 * tile.y) % u_parts != u_part;
}

bool has_path(ivec2 pixel) {
    return !other_part(pixel) || (u_needed > 0.0 && texelFetch(u_carried_light, pixel, 0).w < u_needed);
}

#if !LAYERS

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
    float depth = texelFetch(u_depth, pixel, 0).r;
    if (depth <= 0.0) discard;
    bool  paths = has_path(pixel);
    if (!paths && u_key_everywhere == 0) discard;

    vec3  P = to_world(gl_FragCoord.xy, depth);
    vec3  N = normalize(u_view_to_world * decode_normal(texelFetch(u_normal, pixel, 0).xy));
    float near = OFFSET_DEPTH * distance(P, u_eye) + OFFSET_LEAST;
    float offset = OFFSET + near + min(u_tolerance.x + u_tolerance.y * distance(P, u_tolerance_eye), u_tolerance.z);
    vec3  o = P + N * near;
    Ground here = Ground(N, offset, 0.0);       // Nothing translucent is in the G-buffer
    rng = hash(uvec2(pixel));
#if TRANSLUCENT
    vec4  media = paths ? media_at(o, normalize(to_world(gl_FragCoord.xy, 1.0) - P)) : vec4(0.0);
#else
    vec4  media = vec4(0.0);
#endif

    vec3  light = vec3(0.0);
    vec2  visible = vec2(0.0);
    float square = 0.0;
    for (int s = 0; s < u_key_samples; ++s) {
        uint k = uint(u_first_sample + s);
        vec4 u = first_numbers(pixel, k);
        rng = hash(uvec2(pixel) + uvec2(k * 7919u, k * 104729u));

        vec3  l = light_direction(u.zw);
        ground = here;
        float key = dot(l, N) > 0.0 ? light_through(o, l) : 0.0, open;
        visible.y += key;
        if (!paths || s >= u_samples) continue;

        vec3 sum = path(o, cosine_direction(N, u.xy), media, offset, open);
        visible.x += open;
        light += sum;
        float lum = luminance(sum);
        square += lum * lum;
    }
    out_light      = vec4(light, paths ? float(u_samples) : 0.0);
    out_visibility = vec4(visible, square, float(u_key_samples));
}

#else

// ### THE LAYERS ###

vec3 environment_irradiance(vec3 N) { return mix(u_ground, u_sky, 0.5 + 0.5 * dot(N, u_up)); }

// Of a lobe about R, as surface_shade.glsl
vec3 environment_radiance(vec3 R, float roughness) {
    float w = 0.1 + roughness;
    return mix(u_ground, u_sky, smoothstep(-w, w, dot(R, u_up)));
}

// Karis, "Physically Based Shading on Mobile" (2014)
vec2 EnvBRDFApprox(float NdotV, float roughness) {
    vec4  r = roughness * vec4(-1.0, -0.0275, -0.572, 0.022) + vec4(1.0, 0.0425, 1.04, -0.04);
    float a004 = min(r.x * r.x, exp2(-9.28 * NdotV)) * r.x + r.y;
    return vec2(-1.04, 1.04) * a004 + r.zw;
}

float specular_albedo(float NdotV) {
    vec2 ab = EnvBRDFApprox(NdotV, u_roughness);
    return u_F0 * ab.x + ab.y;
}

// The highlight of the key light and what of it the surface does not reflect so (Fresnel), as surface_shade.glsl
void key_light(vec3 N, vec3 V, vec3 L, out float specular, out float rest) {
    vec3  H = normalize(L + V);
    float NdotH = clamp(dot(N, H), 0.0, 1.0), NdotV = clamp(dot(N, V), 0.0, 1.0), NdotL = clamp(dot(N, L), 0.0, 1.0);
    float a2 = pow(u_roughness, 4.0), e = NdotH * NdotH * (a2 - 1.0) + 1.0, k = (u_roughness + 1.0) * (u_roughness + 1.0) / 8.0;
    float F  = u_F0 + (1.0 - u_F0) * pow(1.0 - clamp(dot(H, V), 0.0, 1.0), 5.0);
    float G  = NdotV / (NdotV * (1.0 - k) + k) * NdotL / (NdotL * (1.0 - k) + k);
    specular = a2 / (PI * e * e) * G * F / (4.0 * NdotV * NdotL + 0.0001);
    rest = 1.0 - F;
}

// The basic model, of a color as it is stored
vec3 shade_basic(vec3 color, vec3 N, vec3 V, float highlight, float light) {
    light *= u_basic_light;
    float w = 0.5 + 0.5 * dot(N, u_light_dir);
    vec3  c = color * (u_basic_ambient + light * (1.0 - u_basic_ambient) * w * w);
    c /= max(1.0, max(c.r, max(c.g, c.b)));
    float s = light * highlight * pow(max(dot(N, normalize(u_light_dir + V)), 0.0), 48.0);
    c = mix(c, vec3(1.0), clamp(s, 0.0, 1.0));
    return u_linear_colors > 0.5 ? c : srgb_to_linear(c);
}

// A direction of the lobe of the highlight about that of the mirror, by the distribution of its normals (GGX)
vec3 mirror_direction(vec3 N, vec3 V, vec2 u) {
    float a = u_roughness * u_roughness;
    float z = sqrt((1.0 - u.x) / (1.0 + (a * a - 1.0) * u.x)), r = sqrt(max(1.0 - z * z, 0.0)), phi = 2.0 * PI * u.y;
    vec3  t, b;
    basis(N, t, b);
    vec3  d = reflect(-V, t * (r * cos(phi)) + b * (r * sin(phi)) + N * z);
    return dot(d, N) > 0.0 ? d : reflect(-V, N);
}

#if TRANSLUCENT
vec3 decode_octahedral(uint e) {
    vec2 f = vec2(e & 0xFFFFu, e >> 16u) / 32767.5 - 1.0;
    vec3 n = vec3(f, 1.0 - abs(f.x) - abs(f.y));
    float t = max(-n.z, 0.0);
    n.xy += mix(vec2(t), vec2(-t), greaterThanEqual(n.xy, vec2(0.0)));
    return normalize(n);
}

// The normal of the curved surface where the ray meets a face, on its side, and how far off the flat face that is: from there the
// light is found, as a face would be in the way of it where the surface is not (Hanika, "Hacking the Shadow Terminator", 2021)
vec3 smooth_normal(int solid, vec3 o, vec3 d, out vec3 lift) {
    float det;
    vec2  uv;
    vec3  a = texelFetch(u_solids, solid * 3).xyz, b = texelFetch(u_solids, solid * 3 + 1).xyz, c = texelFetch(u_solids, solid * 3 + 2).xyz;
    intersect_triangle(a, b, c, o, d, det, uv);
    vec3  w = vec3(1.0 - uv.x - uv.y, uv);
    uvec4 n = texelFetch(u_normals, solid);
    vec3  na = decode_octahedral(n.x), nb = decode_octahedral(n.y), nc = decode_octahedral(n.z);
    vec3  N = normalize(na * w.x + nb * w.y + nc * w.z), P = a * w.x + b * w.y + c * w.z;
    // The side the face is met from, as at an outline the normal may be turned away already. By the normal where the two do not
    // agree, as of a sliver
    float side = dot(cross(b - a, c - a), N) > 0.0 ? sign(det) : -sign(dot(N, d));
    lift = w.x * min(dot(P - a, na) * side, 0.0) * na + w.y * min(dot(P - b, nb) * side, 0.0) * nb + w.z * min(dot(P - c, nc) * side, 0.0) * nc;
    lift *= -side;
    N *= side;
    float away = dot(N, d);
    return away > 0.0 ? normalize(N - away * d) : N;
}
#endif

void main() {
    ivec2 pixel = ivec2(gl_FragCoord.xy);
#if LOOK
    // Not discarded: in a pass without blending others are lost with those pixels, in the OpenGL of macOS
    out_features = vec4(0.0);
#define NOTHING_THERE return
#else
#define NOTHING_THERE discard
    if (!has_path(pixel)) discard;
#endif

    // The ray of the camera to the surface in the G-buffer, or as far as there is
    vec3  o = to_world(gl_FragCoord.xy, 1.0), end = to_world(gl_FragCoord.xy, texelFetch(u_depth, pixel, 0).r);
    float reach = distance(o, end);
    vec3  d = (end - o) / reach, V = -d;
    vec3  inv = 1.0 / (d + vec3(equal(d, vec3(0.0))) * 1.0e-9);
    vec3  a = (u_layers_min - o) * inv, b = (u_layers_max - o) * inv, lo = min(a, b), hi = max(a, b);
    if (max(max(lo.x, lo.y), max(lo.z, 0.0)) > min(min(hi.x, hi.y), min(hi.z, reach + OFFSET))) NOTHING_THERE;

    // What of the pixel each face makes, and what it encloses from there on; and what passes all up to behind it
    vec3  features = vec3(0.0);
    float weights = 0.0, passes = 1.0;
#if TRANSLUCENT
    float of_face[CROSSINGS], of_medium[CROSSINGS], after[CROSSINGS];
    {
        // Where a face meets that surface it may be drawn before it, and traced behind it: taken if there is no other
        float t = reach + OFFSET, at = 0.0, density = 0.0;
        int   solid, outer = -1, inner = -1;
        trace(o, d, FACES, t, solid);
        while (crossings > 1 && crossing_t[crossings - 1] > reach) --crossings;
        if (crossings == 1) reach = max(reach, crossing_t[0]);
        for (int i = 0; i < crossings; ++i) {
            int   face = crossing[i] < 0 ? ~crossing[i] : crossing[i];
            int   code = int(texelFetch(u_solids, face * 3 + 2).w);
            float stopped = passes * (1.0 - exp(-density * (crossing_t[i] - at)));
            if (inner >= 0) of_medium[inner] += stopped;
            passes -= stopped;

            vec3  lift, N = smooth_normal(face, o, d, lift);
            float alpha = float(code & 255) / 255.0;
            float opacity = alpha == 0.0 ? 0.0 : u_basic > 0.5 ? alpha : 1.0 - (1.0 - alpha) * (1.0 - specular_albedo(dot(N, V)));
            of_face[i]   = passes * opacity;
            of_medium[i] = 0.0;
            passes -= of_face[i];
            after[i] = passes;

            at = crossing_t[i];
            float change = u_density[code >> 8];
            if (crossing[i] < 0) {
                density += change;
                if (outer < 0) outer = i;
                inner = i;
            } else {
                density = max(density - change, 0.0);
                if (inner == outer) outer = -1;
                inner = outer;
            }
            if (density < 1.0e-4) density = 0.0;
        }
        // Up to the surface behind them; not to infinity
        float stopped = passes * (1.0 - exp(-density * (reach - at)));
        if (inner >= 0) of_medium[inner] += stopped;
        passes -= stopped;

        mat3 world_to_view = transpose(u_view_to_world);
        float most = 0.0;
        for (int i = 0; i < crossings; ++i) {
            vec3  lift, N = world_to_view * smooth_normal(crossing[i] < 0 ? ~crossing[i] : crossing[i], o, d, lift);
            float w = of_face[i] + of_medium[i];
            features.xy += w * N.xy;
            weights     += w;
            if (w > most) {
                most = w;
                features.z = crossing_t[i];
            }
        }
    }
    int layers = crossings;     // The paths have others
    float layer_t[CROSSINGS];
    int   layer[CROSSINGS];
    for (int i = 0; i < layers; ++i) {
        layer_t[i] = crossing_t[i];
        layer[i]   = crossing[i];
    }
#endif
#if VOLUMES == 0
    if (weights <= 0.0) NOTHING_THERE;
#endif
    out_features = vec4(weights > 0.0 ? vec3(features.xy / weights, features.z) : vec3(0.0), 1.0 - passes);
#if !LOOK
    out_features *= float(u_samples);

    // The light of a point all around, where nothing is in the way
    vec3 around = u_light_irradiance / (4.0 * PI) + 0.5 * (u_sky + u_ground);

    vec3  light = vec3(0.0), reference = vec3(0.0);
    float square = 0.0;
    for (int s = 0; s < u_samples; ++s) {
        uint k = uint(u_first_sample + s);
        vec2 choices;
        vec4 u = first_numbers(pixel + 4099, k, choices);
        rng = hash(uvec2(pixel) + uvec2(k * 6151u, k * 98317u));

        float t_volume = reach, in_volume = 0.0, total = 0.0;
        vec3  color = vec3(0.0);
#if VOLUMES > 0
        if (volumes_stop(o, d, t_volume, color)) in_volume = 1.0;
#endif
#if TRANSLUCENT
        for (int i = 0; i < layers && layer_t[i] < t_volume; ++i) {
            total += of_face[i] + of_medium[i];
            in_volume = min(in_volume, after[i]);
        }
#endif
        total += in_volume;
        if (total <= 0.0) continue;

        // One of them, by what it makes of the pixel: a face, what one encloses, or else the volume
        float r = choices.x * total;
        int   chosen = -1;
        bool  medium = false;
#if TRANSLUCENT
        for (int i = 0; i < layers && layer_t[i] < t_volume; ++i) {
            if (r < of_face[i])   { chosen = i; break; }
            r -= of_face[i];
            if (r < of_medium[i]) { chosen = i; medium = true; break; }
            r -= of_medium[i];
        }
        if (chosen < 0 && in_volume <= 0.0) continue;
#endif
        vec3  l = light_direction(u.zw);
        vec3  plain, change;        // Its radiance with nothing in the way, and what is to be added for what is
        float open;
        if (chosen < 0) {
            ground = NO_GROUND;
            on_face = false;
            // As bright as its color where nothing is in the way
            vec3  P = o + d * t_volume;
            float key = u_shadows > 0.5 ? light_through(P, l) : 1.0;
            vec3  w = sphere_direction(u.xy);
            vec3  from = path(P, w, media_at(P, V), OFFSET, open);
            plain  = color;
            change = u_basic > 0.5 ? color * (mix(u_basic_ambient, 1.0, key) * open - 1.0)
                                   : color * (u_light_irradiance / (4.0 * PI) * (key - 1.0) + from - environment(w)) / max(around, 1.0e-3);
        }
#if TRANSLUCENT
        else {
            int   face = layer[chosen] < 0 ? ~layer[chosen] : layer[chosen];
            vec3  P = o + d * layer_t[chosen], lift, N = smooth_normal(face, o, d, lift);
            float code = texelFetch(u_solids, face * 3 + 1).w, NdotL = max(dot(N, u_light_dir), 0.0), NdotV = clamp(dot(N, V), 0.0, 1.0);
            float alpha = medium ? 1.0 : float(int(texelFetch(u_solids, face * 3 + 2).w) & 255) / 255.0;
            float near = OFFSET_DEPTH * distance(P, u_eye) + OFFSET_LEAST, offset = OFFSET + near;
            P += lift + N * near;
            ground = Ground(N, 0.0, offset);    // It is not opaque
            on_face = true;
            // The media in front of it: those entered on the way there and not left
            vec4  media = vec4(0.0);
            for (int i = 0; i < chosen; ++i) media = max(media + (layer[i] < 0 ? medium_of(~layer[i]) : -medium_of(layer[i])), 0.0);
            float key = NdotL > 0.0 && u_shadows > 0.5 ? light_through(P, l) : 1.0;
            if (u_basic > 0.5) {
                uint c = uint(code);
                vec3 stored = vec3(c & 255u, (c >> 8u) & 255u, c >> 16u) / 255.0;
                path(P, cosine_direction(N, u.xy), media, offset, open);
                plain  = shade_basic(stored, N, V, medium ? 0.0 : u_basic_specular, 1.0);
                change = shade_basic(stored, N, V, medium ? 0.0 : u_basic_specular, key) * open - plain;
            } else {
                vec3  albedo = unpack_color(code), diffuse = alpha * albedo;
                float specular = 0.0, rest = 1.0, mirror = 0.0;
                if (!medium) {
                    key_light(N, V, u_light_dir, specular, rest);
                    mirror = specular_albedo(NdotV);
                }
                float opacity = medium ? 1.0 : 1.0 - (1.0 - alpha) * (1.0 - mirror);
                vec3  direct  = (diffuse * (rest / PI) + specular) * u_light_irradiance * NdotL;
                diffuse *= 1.0 - mirror;
                plain  = direct + diffuse * environment_irradiance(N) + mirror * environment_radiance(reflect(d, N), u_roughness);
                change = direct * (key - 1.0);
                // Of what comes from around, by one of the two ways it is reflected
                float p_mirror = mirror / (mirror + max(luminance(diffuse), 1.0e-4));
                bool  mirrored = choices.y < p_mirror;
                vec3  w = mirrored ? mirror_direction(N, V, u.xy) : cosine_direction(N, u.xy);
                change += (path(P, w, media, offset, open) - environment(w)) * (mirrored ? vec3(mirror / p_mirror) : diffuse / (1.0 - p_mirror));
                plain  /= opacity;
                change /= opacity;
            }
        }
#endif
        plain  *= total;
        change *= total;
        light     += plain + change;
        reference += plain;
        float lum = luminance(change);
        square += lum * lum;
    }
    out_light     = vec4(light, float(u_samples));
    out_reference = vec4(reference, square);
#endif
}

#endif
