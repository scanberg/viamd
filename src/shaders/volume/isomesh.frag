#version 410 core

// Isosurface meshes with stochastic transparency (Enderton et al., "Stochastic Transparency", 2010) behind two
// exactly peeled layers, a sample per pixel; the passes of a frame are programs of their own (ISOMESH_PASS)
// (isomesh_utils.cpp):
//
//   PASS_PEEL0          the nearest fragment of every pixel (depth test), and its opacity
//   PASS_PEEL1          the nearest one behind that, and its opacity
//   PASS_DEPTH          the stochastic depth of the fragments behind those two: each covers the pixel with
//                       probability = its opacity, and the depth test keeps the nearest covering one
//   PASS_TRANSMITTANCE  every fragment, no depth test: sum log(1 - opacity) (the exact coverage of all of them
//                       together) and the optical depth of what they enclose, in all and in front of each of those
//                       depths, additively. Where any enclose something, in targets of their own that keep the
//                       maximum, the last fragment in front of a random distance behind the second layer, of all and
//                       of one surface, and the first of that surface: what that distance is inside of (below)
//   PASS_ACCUMULATE     the fragments at the first three depths add their radiance times their visibility: 1 for the
//                       nearest, 1 - o0 for the second, (1 - o0)(1 - o1) / opacity for the one at the stochastic
//                       depth, which is there with a probability of its opacity times the transmittance of those
//                       between; each times the transmittance of what is enclosed in front of it. And the fragments
//                       where the ray enters a surface add the radiance of what it encloses
//
// The two nearest layers and what lies between them are exact; what is seen behind them is estimated. Without the
// peeling, and where surfaces lie behind nearer ones (the back of a lobe, a lobe behind another), all of it would be:
// the speckle that takes long to converge.
//
// A sample per pixel, in plain textures: the depth the passes compare with the peeled ones is the rasterizer's,
// which with one sample is the pixel's, so nothing writes gl_FragDepth and the depth tests run before the shading.
// Each pass is a program of its own (ISOMESH_PASS), without the others' discards and registers. On an M4 Pro the
// four passes cost a tenth of what they did per sample into a multisampled target of two, in one program writing
// the depth it compared (under sample shading Apple's OpenGL gives gl_FragCoord.z at the pixel's centre, not at
// the sample the depth buffer holds). The edges are antialiased by the mean of the frames (isomesh_utils.h).
//
// Opaque surfaces take none of this: they are drawn into the G-buffer with the opaque geometry, which lights them
// (PASS_OPAQUE).
//
// Every fragment is shaded like a hit of the isosurface raycasters (isosurface.glsl, the model of the deferred
// compose pass): a surface reflects L = a * diffuse + specular and lets 1 - opacity through, opacity =
// 1 - (1 - a)(1 - Fe) (the basic model: L = a * colour, opacity = a). The sum of L times visibility is in
// expectation the front-to-back composite, whatever the number of surfaces and the order of the draws;
// isomesh_accumulate.frag scales the sum to the exact coverage (Enderton's alpha correction) and averages the frames,
// which converges to the composite.
//
// The coverage thresholds (PASS_DEPTH): from a blue noise threshold map (a void and cluster ordering,
// isomesh_utils.cpp) tiled over the screen, read at an offset per frame (the R2 sequence, so a pixel goes through
// the values of the map evenly) and per layer. A layer is a
// triangle - the finest there is, so two sheets that overlap in a pixel never share their thresholds (the
// draws told apart by u_surface_id, as gl_PrimitiveID starts from 0 in each) - and its offset is drawn again
// every few frames, so no two layers stay at one relative offset for long. Thresholds correlated between the
// layers of a pixel would not average to the composite; offsets of the map leave them close to independent,
// and the noise of every frame blue. An offset of the threshold VALUES per layer instead (a constant over the
// triangle) makes the error of a frame a constant over each triangle: triangles that flicker as it converges.
//
// The optical density of what the surfaces enclose (the raycaster's absorption between them): an entry (a
// front face: triangles are counter-clockwise seen from outside) adds -tau * min(d, s), an exit +tau * min(d, s), d its
// distance along the ray, so whatever the order the sum is the integral of tau from the near plane to the distance s, inside
// the surfaces: a face behind s counts at s, where the ray ends. A ray that starts inside (the camera in a lobe) has an exit
// without an entry and counts from the near plane. One sum gives it for one s, so the pass takes several: the two peeled
// layers, the stochastic depth, the random distance, and the opaque scene. That is why only the covering fragment behind the
// peeled layers adds to a frame, and not also those before it, whose visibility the stochastic depth would give as well: what
// absorbs in front of those is not known.
//
// What absorbs fades to a colour, that of the surface where the ray entered it (medium_radiance, as the raycaster's): along the
// ray inside of a surface, tau * M * (the transmittance to there) is added. From the near plane to the first layer and from there
// to the second no surface begins or ends, so it is integrated (medium_integral). Behind them it is taken at one random distance
// per frame, up to the stochastic depth. A front face that is the last one before it is where the ray entered the innermost
// surface there. Of the surfaces around that (shells of several values), one is looked for a frame, in turn, and counts for their
// number: the distance is inside if its last fragment before it is a front face.
//
// Isolines (gfx/isolines.h): on a surface coloured by the values of its vertices (u_coloring 3), the lines where
// the field takes given values are painted into its colour before it is shaded, so every pass sees the same
// opacity. Their width in pixels comes from ray differentials, as in the raycasters (isosurface.glsl), with the
// gradient along the surface, which the vertices carry (v_grad). No screen space derivatives: the passes depend on discard,
// and on Metal (Apple's OpenGL) a shader that takes derivatives does not stop at a discard, the invocation carries on
// for the derivatives' sake.

in vec3 v_world;
in vec3 v_view_pos;
in vec3 v_view_nrm;
in float v_value;
in vec3  v_grad;                    // the gradient of the field along the surface, view space, per world unit

uniform vec4  u_color;              // the surface's colour, alpha = coverage
uniform int   u_coloring;           // 0: u_color, 1: times the colour volume, 2: the field through its colour map,
                                    // 3: the value of the vertices (v_value) through the colour map
uniform mat4  u_world_to_volume;    // world -> the [0,1]^3 texture space of the colour / field volume
uniform sampler3D u_tex_color_volume;
uniform sampler3D u_tex_field;
uniform sampler2D u_tex_field_colormap;
uniform float u_field_beg;
uniform float u_field_inv_ext;

uniform sampler2D u_tex_depth;      // the opaque scene, single sampled
uniform int   u_use_depth;

uniform uint  u_frame;              // index of the frame being accumulated
uniform uint  u_surface_id;         // tells the draws apart (gl_PrimitiveID starts from 0 in each)

// A program per pass: ISOMESH_PASS is which
#define PASS_PEEL0         0
#define PASS_PEEL1         1
#define PASS_DEPTH         2
#define PASS_TRANSMITTANCE 3
#define PASS_ACCUMULATE    4
#define PASS_OPAQUE        5
#ifndef ISOMESH_PASS
#error "isomesh.frag is built for a pass: ISOMESH_PASS"
#endif

uniform sampler2D   u_tex_od;       // PASS_ACCUMULATE: the optical depths of this frame (out_od)
uniform sampler2D   u_tex_stochastic_depth; // that of PASS_DEPTH
uniform sampler2D   u_tex_medium_last;  // PASS_ACCUMULATE: those of PASS_TRANSMITTANCE (out_last, out_first)
uniform sampler2D   u_tex_medium_first;
uniform sampler2D   u_tex_peel_depth0;  // the depth of the nearest layer (PASS_PEEL0)
uniform sampler2D   u_tex_peel_depth1;  // and of the second (PASS_PEEL1)
uniform sampler2D   u_tex_peel_opacity; // their opacities (r, g)
uniform float u_tau;                // optical density of the surface times the extinction per world unit
uniform int   u_medium_id;          // the surface's number among those with an optical density
uniform int   u_medium_count;       // and how many those are
uniform vec3  u_bounds_min;         // of all the surfaces, world space
uniform vec3  u_bounds_max;
uniform mat4  u_inv_view;
uniform int   u_eye_outside;        // the near plane is in front of all the surfaces: distances can be from the nearest layer
uniform mat4  u_inv_proj;
uniform sampler2D u_tex_blue_noise; // BLUE_NOISE_SIZE^2 thresholds
uniform vec2  u_inv_res;
uniform int   u_ortho;

#if ISOMESH_PASS == PASS_OPAQUE
// the G-buffer's (md_gl_gbuffer.h)
#elif ISOMESH_PASS == PASS_TRANSMITTANCE
layout(location = 0) out vec4 out_t;        // log of the transmittance of all, the surfaces and what they enclose
layout(location = 1) out vec4 out_od;       // the optical depth in front of the two peeled layers, of the stochastic depth, of the
                                            // random distance
// Where the ray entered what they enclose: the maximum of all fragments, where any encloses something
layout(location = 2) out vec4 out_last;     // the depths of the last fragment of all in front of the random distance, and of the last
                                            // one of the surface whose turn it is
layout(location = 3) out vec4 out_first;    // the depth of the first fragment of that surface, negative (the maximum is kept)
#else
layout(location = 0) out vec4 out_color;    // PASS_ACCUMULATE: radiance, and what it is the radiance of: the part of the view that
                                            // the surfaces and what they enclose hide. PASS_PEEL*: the opacity. PASS_DEPTH: the depth.
#if ISOMESH_PASS == PASS_ACCUMULATE
layout(location = 1) out vec4 out_behind;   // the same of what is estimated: the layer at the stochastic depth, and the media. The two
                                            // nearest layers, which are exact, are in out_color
#endif
#endif

// A fragment at most this far behind a peeled depth is that layer: the same rasterized depth, within rounding
const float PEEL_EPS = 2.0e-7;

const int  BLUE_NOISE_SIZE = 64;      // a power of two, as isomesh_utils.cpp makes it
const uint LAYER_FRAMES    = 8u;      // frames a layer keeps its offset of the map

// Fully opaque surfaces would make the log infinite: a little light gets through all of them
const float MAX_OPACITY = 0.999;

// The colour of the surface, at a point in world space. The volumes have no mips, and level 0 takes no derivatives
vec4 surface_color(vec3 world) {
    if (u_coloring == 1) {
        vec3 p = (u_world_to_volume * vec4(world, 1.0)).xyz;
        return u_color * textureLod(u_tex_color_volume, p, 0.0);
    }
    if (u_coloring == 3) {
        float t = clamp((v_value - u_field_beg) * u_field_inv_ext, 0.0, 1.0);
        return u_color * vec4(textureLod(u_tex_field_colormap, vec2(t, 0.5), 0.0).rgb, 1.0);
    }
    if (u_coloring == 2) {
        vec3 p = (u_world_to_volume * vec4(world, 1.0)).xyz;
        float f = textureLod(u_tex_field, p, 0.0).r;
        float t = clamp((f - u_field_beg) * u_field_inv_ext, 0.0, 1.0);
        return u_color * vec4(textureLod(u_tex_field_colormap, vec2(t, 0.5), 0.0).rgb, 1.0);
    }
    return u_color;
}

// The view space ray through normalized device coordinates ndc: its origin on the near plane, its direction
void isoline_view_ray(vec2 ndc, out vec3 o, out vec3 d) {
    vec4 a = u_inv_proj * vec4(ndc, -1.0, 1.0);
    vec4 b = u_inv_proj * vec4(ndc,  0.0, 1.0);
    o = a.xyz / a.w;
    d = b.xyz / b.w - o;
}

// The change of the field per pixel along the surface at P (view space) with normal N, G the field's gradient:
// how far the point of the surface moves from this pixel's ray to the next pixel's, along x and along y, times G
float isoline_change_per_pixel(vec3 P, vec3 N, vec3 G) {
    vec2  ndc  = gl_FragCoord.xy * u_inv_res * 2.0 - 1.0;
    vec2  step = 2.0 * u_inv_res;
    vec3  o, d;
    isoline_view_ray(ndc, o, d);
    vec3  H  = isoline_plane_hit(o, d, P, N);
    isoline_view_ray(ndc + vec2(step.x, 0.0), o, d);
    vec3  Hx = isoline_plane_hit(o, d, P, N);
    isoline_view_ray(ndc + vec2(0.0, step.y), o, d);
    vec3  Hy = isoline_plane_hit(o, d, P, N);
    return length(vec2(dot(G, Hx - H), dot(G, Hy - H)));
}

// The colour of the fragment, and that with the isolines on it
struct Paint {
    vec3 color;
    vec4 lines;
};

Paint surface_paint(vec3 N) {
    vec4  c = surface_color(v_world);
    Paint p = Paint(c.rgb, c);
    if (u_coloring == 3 && (u_isoline_count > 0 || u_isoline_hover != 0)) {
        p.lines = apply_isolines(c, v_value, isoline_change_per_pixel(v_view_pos, N, v_grad));
    }
    return p;
}

// The opacity alone, for the passes before the last: the alpha of surface_paint, and the Fresnel term of shade_surface

// The cover apply_isolines gives the lines (their rims), without their colours
float isoline_cover(float f, float g) {
    const float RIM = 2.0;              // as apply_isolines'
    float inv_g = 1.0 / max(g, 1.0e-30);
    float w = u_isoline_width + RIM;
    float cover = 0.0;
    for (int i = 0; i < u_isoline_count; ++i) {
        cover = max(cover, isoline_coverage(abs(f - u_isoline_values[i]) * inv_g, w));
    }
    if (u_isoline_hover != 0) {
        cover = max(cover, isoline_coverage(abs(f - u_isoline_hover_value) * inv_g, w));
    }
    return cover;
}

float surface_alpha(vec3 N) {
    float a = u_color.a;
    if (u_coloring == 1) {
        vec3 p = (u_world_to_volume * vec4(v_world, 1.0)).xyz;
        a *= textureLod(u_tex_color_volume, p, 0.0).a;
    }
    if (u_coloring == 3 && (u_isoline_count > 0 || u_isoline_hover != 0)) {
        a = mix(a, 1.0, isoline_cover(v_value, isoline_change_per_pixel(v_view_pos, N, v_grad)));
    }
    return a;
}

float surface_opacity(float alpha, vec3 N, vec3 V) {
    float a = clamp(alpha, 0.0, 1.0);
    if (u_basic > 0.5) return min(a, MAX_OPACITY);
    float roughness = clamp(u_roughness, 0.04, 1.0);
    float F0 = clamp(u_F0, 0.0, 1.0);
    vec2  ab = EnvBRDFApprox(clamp(dot(N, V), 0.0, 1.0), roughness);
    float Fe = F0 * ab.x + ab.y;
    return min(1.0 - (1.0 - a) * (1.0 - Fe), MAX_OPACITY);
}

uint pcg(uint v) {
    uint s = v * 747796405u + 2891336453u;
    uint w = ((s >> ((s >> 28u) + 4u)) ^ s) * 277803737u;
    return (w >> 22u) ^ w;
}

// Toward the eye from view position p, in the direction of the ray
vec3 view_dir(vec3 p) {
    return (u_ortho != 0) ? vec3(0.0, 0.0, 1.0) : normalize(-p);
}

// Distance along the ray to view position p
float ray_distance(vec3 p) {
    return (u_ortho != 0) ? -p.z : length(p);
}

// What is at depth z in this pixel, in view space
vec3 view_pos_at(float z) {
    vec4 v = u_inv_proj * vec4(gl_FragCoord.xy * u_inv_res * 2.0 - 1.0, z * 2.0 - 1.0, 1.0);
    return v.xyz / v.w;
}

float ray_distance_at(float z) {
    return ray_distance(view_pos_at(z));
}

// Where the ray starts, in world space
vec3 ray_start() {
    return (u_inv_view * vec4(view_pos_at(0.0), 1.0)).xyz;
}

// The distances the media of a pixel are seen from, at the opaque scene (z_opaque) or in front of it: those of the two peeled
// layers and of the stochastic depth, and a random one between the last two, out of a range which ends with the bounds of the
// surfaces. That goes through the range evenly over the frames, a turn of the surfaces each.
struct Media {
    float d0, d1, d2, d, range;
};

Media media(ivec2 px, float z_opaque) {
    Media m;
    m.d0 = ray_distance_at(min(texelFetch(u_tex_peel_depth0, px, 0).r, z_opaque));
    m.d1 = ray_distance_at(min(texelFetch(u_tex_peel_depth1, px, 0).r, z_opaque));
    m.d2 = ray_distance_at(min(texelFetch(u_tex_stochastic_depth, px, 0).r, z_opaque));

    vec3  p   = view_pos_at(0.0);
    vec3  o   = (u_inv_view * vec4(p, 1.0)).xyz;
    vec3  inv = -1.0 / (mat3(u_inv_view) * view_dir(p) + vec3(1.0e-12));
    vec3  t   = max((u_bounds_min - o) * inv, (u_bounds_max - o) * inv);
    float end = min(m.d2, ray_distance(p) + min(t.x, min(t.y, t.z)));

    float r = texelFetch(u_tex_blue_noise, px & (BLUE_NOISE_SIZE - 1), 0).r;
    m.range = max(end - m.d1, 0.0);
    m.d     = m.d1 + m.range * fract(r + 0.6180339887 * float(u_frame / uint(max(u_medium_count, 1))));
    return m;
}

// Whether this surface is the one whose medium is looked for in this pixel and frame, at the random distance
bool media_turn(ivec2 px) {
    uint turn = u_frame + (pcg(uint(px.x) ^ pcg(uint(px.y))) >> 8u);
    return int(turn % uint(max(u_medium_count, 1))) == u_medium_id;
}

// The integral of the transmittance over a length of the ray with an even optical density, from optical depth od0 to od1. All of the
// length is inside of this surface, so its density times the length is no more than that. At an outline the back of a surface may be
// at the depth of its front, not a layer of its own: the length is then to whatever is behind, and nothing is enclosed
float medium_integral(float len, float od0, float od1) {
    float x = max(od1 - od0, 0.0);
    len = min(len, (x + 0.002) / max(u_tau, 1.0e-6));     // half floats
    return exp(-max(od0, 0.0)) * max(len, 0.0) * ((x < 1.0e-3) ? 1.0 - 0.5 * x : (1.0 - exp(-x)) / x);
}

#if ISOMESH_PASS == PASS_ACCUMULATE
// How much is seen of the medium a surface encloses, per optical density, if the ray enters the surface by this fragment: the first
// layer, or the last fragment in front of the random distance (PASS_TRANSMITTANCE). A surface the ray starts in has no such fragment: by
// its first one then, a back face. od: out_od, vis1 and vis2: the transmittance of the first layer and of the two
float medium_seen(ivec2 px, float z, float z_opaque, bool is0, vec4 od, float vis1, float vis2) {
    vec2 last  = texelFetch(u_tex_medium_last, px, 0).rg;
    bool turn  = media_turn(px);
    bool inner = abs(z - last.x) <= PEEL_EPS;
    bool outer = !inner && turn && abs(z - last.y) <= PEEL_EPS;
    bool first = turn && abs(z + texelFetch(u_tex_medium_first, px, 0).r) <= PEEL_EPS;
    if (gl_FrontFacing ? !(is0 || inner || outer) : !(u_eye_outside == 0 && (is0 || first))) return 0.0;

    Media m   = media(px, z_opaque);
    float to0 = medium_integral(m.d0 - ray_distance_at(0.0), 0.0, od.x);    // from the near plane to the first layer
    float to1 = vis1 * medium_integral(m.d1 - m.d0, od.x, od.y);            // from there to the second
    float at  = vis2 * m.range * exp(-max(od.w, 0.0));                      // behind that, at the random distance
    float n   = float(u_medium_count);
    if (gl_FrontFacing) return (is0 ? to1 : 0.0) + (inner ? at : outer ? n * at : 0.0);
    return is0 ? to0 : n * (to0 + to1 + ((ray_distance(v_view_pos) >= m.d) ? at : 0.0));
}
#endif

// Whether the fragment, of this opacity, covers its pixel in this frame: with a probability of its opacity. The threshold is
// from the blue noise at an offset per layer and frame
bool covers(ivec2 px, float opacity) {
    uint  layer = pcg(pcg(uint(gl_PrimitiveID)) ^ (u_surface_id * 0x9E3779B9u));
    uint  shift = pcg(layer ^ ((u_frame / LAYER_FRAMES + 1u) * 0x68E31DA4u));
    vec2  r2    = fract(vec2(0.7548776662, 0.5698402910) * float(u_frame) + 0.5);
    ivec2 q     = (px + ivec2(int(shift & 0xFFFFu), int(shift >> 16u)) + ivec2(r2 * float(BLUE_NOISE_SIZE))) & (BLUE_NOISE_SIZE - 1);
    return texelFetch(u_tex_blue_noise, q, 0).r < opacity;
}

void main() {
    vec3 V = view_dir(v_view_pos);
    vec3 N = normalize(v_view_nrm);
    if (dot(N, V) < 0.0) N = -N;

#if ISOMESH_PASS == PASS_OPAQUE
    vec4 c = surface_paint(N).lines;
    if (c.a < 0.5) discard;     // the colour volume has no colour to give there (no atom near): cut out
    write_gbuffer(v_view_pos, vec3(0.0), N, vec4(c.rgb, 1.0), 0xFFFFFFFFu);
#else
    ivec2 px = ivec2(gl_FragCoord.xy);
    float z  = gl_FragCoord.z;
    float z_opaque = (u_use_depth != 0) ? 1.0 - texelFetch(u_tex_depth, px, 0).r : 1.0;      // Reversed in the G-buffer, not in the targets here
    bool  occluded = z >= z_opaque;     // behind the opaque scene
#endif

#if ISOMESH_PASS == PASS_PEEL0 || ISOMESH_PASS == PASS_PEEL1 || ISOMESH_PASS == PASS_DEPTH
    if (occluded) discard;
#if ISOMESH_PASS == PASS_PEEL1
    if (z <= texelFetch(u_tex_peel_depth0, px, 0).r + PEEL_EPS) discard;
#elif ISOMESH_PASS == PASS_DEPTH
    if (z <= texelFetch(u_tex_peel_depth1, px, 0).r + PEEL_EPS) discard;
#endif
    float opacity = surface_opacity(surface_alpha(N), N, V);
#if ISOMESH_PASS == PASS_DEPTH
    if (!covers(px, opacity)) discard;
    out_color = vec4(z);
#else
    out_color = vec4(opacity);
#endif

#elif ISOMESH_PASS == PASS_TRANSMITTANCE
    // From the nearest layer on, so that the sums stay small (half floats): as many entries as exits lie behind it, so where the
    // distances are from does not matter. It does where the near plane cuts the surfaces: from there then, where the ray starts.
    Media m    = media(px, z_opaque);
    float from = (u_eye_outside != 0) ? m.d0 : ray_distance_at(0.0);
    float d    = ray_distance(v_view_pos);
    float tau  = gl_FrontFacing ? -u_tau : u_tau;
    out_od = tau * (min(vec4(d), vec4(m.d0, m.d1, m.d2, m.d)) - from);

    // Behind the opaque scene: hides nothing, and the ray through what is enclosed ends at the scene
    float opacity = surface_opacity(surface_alpha(N), N, V);
    out_t = vec4((occluded ? 0.0 : log(1.0 - opacity)) - tau * (min(d, ray_distance_at(z_opaque)) - from), 0.0, 0.0, 0.0);

    float last = (d < m.d) ? z : 0.0;
    bool  turn = u_medium_count > 0 && media_turn(px);
    out_last  = vec4(last, turn ? last : 0.0, 0.0, 0.0);
    out_first = vec4(turn ? -z : -2.0);

#elif ISOMESH_PASS == PASS_ACCUMULATE
    // Which of the layers that are seen this is, if any
    float z0 = texelFetch(u_tex_peel_depth0, px, 0).r;
    float z1 = texelFetch(u_tex_peel_depth1, px, 0).r;
    bool is0 = !occluded && z <= z0 + PEEL_EPS;
    bool is1 = !occluded && !is0 && z <= z1 + PEEL_EPS;
    bool is2 = !occluded && !is0 && !is1 && abs(z - texelFetch(u_tex_stochastic_depth, px, 0).r) <= PEEL_EPS;

    // The transmittance in front of it, of the surfaces and of what they enclose. The third is there with a probability of its
    // opacity times the transmittance of the surfaces between
    vec2  o01  = texelFetch(u_tex_peel_opacity, px, 0).rg;
    vec4  od   = texelFetch(u_tex_od, px, 0);
    float vis1 = 1.0 - o01.r;
    float vis2 = vis1 * (1.0 - o01.g);
    float seen = is0 ? exp(-max(od.x, 0.0)) : is1 ? vis1 * exp(-max(od.y, 0.0)) : is2 ? vis2 * exp(-max(od.z, 0.0)) : 0.0;

    // How much is seen of what the surface encloses, if this is where the ray enters it
    float medium = (u_tau > 0.0) ? u_tau * medium_seen(px, z, z_opaque, is0, od, vis1, vis2) : 0.0;
    if (seen <= 0.0 && medium <= 0.0) discard;

    Paint paint = surface_paint(N);
    vec3  L;
    float opacity;
    shade_surface(paint.lines.rgb, paint.lines.a, N, V, L, opacity);
    opacity = min(opacity, MAX_OPACITY);
    out_color  = is2 ? vec4(0.0) : vec4(L, opacity) * seen;
    out_behind = is2 ? vec4(L, opacity) * (seen / max(opacity, 1.0e-4)) : vec4(0.0);

    // A surface the ray starts in has the colour there (that of the fragment, where the vertices have it), as if it faced the eye
    if (medium > 0.0) {
        vec3 M = gl_FrontFacing ? medium_radiance(paint.color, N, V) : medium_radiance(surface_color(ray_start()).rgb, V, V);
        out_behind += vec4(M, 1.0) * medium;
    }
#endif
}
