#pragma once

// ISOSURFACE MESHES
// The alternative to raycasting the isosurfaces of a volume (volume::render_isosurfaces): triangle meshes
// extracted from the field itself (md_gto_iso), drawn with stochastic transparency a sample per pixel at a time
// and averaged over frames until the image has converged, when it is kept as it is until something changes.
//
// The result is what the raycaster gives: premultiplied linear radiance with coverage in alpha, blended over
// the colour target with (ONE, ONE_MINUS_SRC_ALPHA), under the same lights and shading model, so the two are
// interchangeable for the caller. Every surface is in the one composite, whatever the order of the draws and
// however many there are; no sorting and no extra passes for the caller.
//
// The frames are independent estimates of the composite; a Target keeps their mean. It restarts when anything
// it was given changes (the meshes, their colours, the view, the projection without its jitter, the shading,
// the size, desc.scene_hash), and after MAX_FRAMES frames it stops drawing the meshes and only composites what
// it has (unless desc.keep_drawing). A caller drawing into a view that is redrawn only on change (a panel) redraws
// until 'converged'.
//
// A frame is five passes over the meshes (isomesh.frag: two layers peeled exactly, the stochastic depth behind them, the
// transmittance in front of each of those and where the ray entered what it is in there, the radiance times visibility), each a
// program of its own, into a target of a sample per pixel, and one pass into the mean that also puts it over the caller's target
// (once the mean is kept, or while it changes from frame to frame, that alone), all over the pixels the surfaces' bounds cover. The mean
// antialiases the edges: it is of the caller's jittered projections, or when there are none (proj as proj_no_jitter) of a
// jitter of its own over the pixel. A Target holds 50 bytes per pixel for the frame and 24 for the history.
//
// The triangles are drawn as curved patches, divided until they are smooth at the size they are seen (isomesh.tesc, isomesh.tese):
// the vertices, their normals and values are all that takes.
//
// The caller's jitter moves the edges of the opaque scene as well, and what goes over it has to be of the frames with the same
// surface behind: the mean is of those alone, and has that surface's distance beside it (isomesh_accumulate.frag).

#include <md_gl.h>
#include <core/md_vec.h>
#include <md_gl_post.h>
#include <gfx/isolines.h>

#include <stdint.h>
#include <stddef.h>

#include <functional>

struct ViewParam;
struct md_gl_gbuffer_t;
namespace raytrace { struct Mesh; }

namespace isomesh {

// Frames averaged before the image is kept as it is. With a sample per pixel a frame is about twice as noisy as one of
// two samples was, and (on an M4 Pro) a fifth of its time: 128 rather than 64
static constexpr uint32_t MAX_FRAMES = 128;

void initialize();
void shutdown();

// Triangles (counter-clockwise seen from outside, which is where the normals point) in one vertex and index
// buffer on the GL side. Surfaces are ranges of the index buffer.
struct Mesh {
    uint32_t vao = 0;
    uint32_t vbo = 0;   // position xyz, normal xyz: 6 floats per vertex
    uint32_t ibo = 0;
    uint32_t vbo_value = 0;     // a scalar per vertex and its gradient (mesh_upload_values), 0 until there are any
    uint32_t vertex_count = 0;
    uint32_t index_count  = 0;
    md_float3_t   bounds_min = {0, 0, 0};    // of the curved surface, in the mesh's own coordinates
    md_float3_t   bounds_max = {0, 0, 0};
    float    bend_most = 0.0f;      // how far the curved edges are off straight ones, at most and all but one in a thousand
    float    bend      = 0.0f;
    bool     passing   = false;     // the next one takes its place within a few frames: it is drawn faster
    uint64_t version = 0;   // bumped on every upload
};

// position and normal 'stride' floats apart per vertex (3 or 4), xyz used
bool mesh_upload(Mesh* mesh, const float* position, const float* normal, size_t stride, uint32_t vertex_count, const uint32_t* index, uint32_t index_count);

// A scalar per vertex (a field evaluated at the vertices), for Coloring_VertexField: vertex_count values,
// interpolated across the triangles, and its gradient along the surface (packed float3 per vertex, per unit of the
// mesh's coordinates; mesh_field_gradient), which shapes them between the vertices (isomesh.tese) and which the isolines
// take their width from. NULL values drop them. A new upload of the mesh drops them too.
bool mesh_upload_values(Mesh* mesh, const float* values, const float* gradients, uint32_t count);

// The gradient along the surface of a scalar given at the vertices of triangles (xyz packed float3, index three per
// triangle), per vertex: the gradient of its linear interpolation over each triangle, averaged over the triangles
// around the vertex by their area. 'out' is packed float3, vertex_count of them.
void mesh_field_gradient(float* out, const float* xyz, const float* values, uint32_t vertex_count, const uint32_t* index, uint32_t index_count);
void mesh_free(Mesh* mesh);

// What one view keeps between frames: the frame, the running mean, and the state it belongs to
struct Target {
    uint32_t width = 0, height = 0;
    uint32_t tex_frame_color = 0;      // radiance, and how much of the view it hides (RGBA16F)
    uint32_t tex_frame_behind = 0;     // the same of what is estimated: behind the two nearest layers (RGBA16F)
    uint32_t tex_frame_t     = 0;      // log transmittance of all (R16F)
    uint32_t tex_frame_od    = 0;      // optical depth of what the surfaces enclose, in front of four distances (RGBA16F)
    uint32_t tex_frame_depth = 0;      // the stochastic depth, to test against
    uint32_t tex_frame_z     = 0;      // and to read (R32F)
    uint32_t tex_frame_medium[2] = {}; // the last fragments in front of a random distance and the first (isomesh.frag, PASS_TRANSMITTANCE),
                                       // RG32F and R32F: blended, which not every GPU does with RGBA32F
    uint32_t tex_peel_depth[2] = {};   // the depths of the two nearest layers (32F)
    uint32_t tex_peel_opacity  = 0;    // and their opacities (RG16F)
    uint32_t fbo_color = 0;         // tex_frame_color, tex_frame_behind + tex_frame_depth
    uint32_t fbo_depth = 0;         // tex_frame_z + tex_frame_depth
    uint32_t fbo_t     = 0;         // tex_frame_t, tex_frame_od
    uint32_t fbo_medium = 0;        // and tex_frame_medium[0], [1]
    uint32_t fbo_peel[2] = {};      // tex_peel_opacity + tex_peel_depth[i]
    uint32_t fbo       = 0;         // the history being written
    uint32_t tex_history_color[2] = {};
    uint32_t tex_history_t[2]     = {};     // and the distance of the opaque scene it is over (RG16F)
    uint32_t cur = 0;           // which history holds the mean
    uint32_t frame = 0;         // frames in the mean
    uint32_t first = 0;         // the first of them in the sequence of thresholds: goes on from one view to the next
    uint64_t hash = 0;          // of what the mean is of
    bool     changed = false;   // that was another one in the last frame than before
    uint64_t triangles = 0;     // of all the surfaces, before they are divided
};

void target_free(Target* target);

enum Coloring {
    Coloring_Uniform,
    Coloring_ColorVolume,   // the colour times the colour volume
    Coloring_Field,         // the field volume through its colour map
    Coloring_VertexField,   // the values of the mesh's vertices (mesh_upload_values) through the colour map
};

struct Surface {
    const Mesh* mesh = nullptr;
    uint32_t index_offset = 0;
    uint32_t index_count  = 0;
    md_float4x4_t   model = MD_MAT4_IDENT_INIT;      // mesh -> world
    md_float4_t   color = {1, 1, 1, 1};      // alpha: the surface's opacity
    float    optical_density = 0.0f;    // of what it encloses, which fades to its colour, as the raycaster's
                                        // (IsoRenderDesc::iso.optical_densities)

    Coloring coloring = Coloring_Uniform;
    uint32_t color_volume   = 0;        // 3D, RGBA
    uint32_t field_volume   = 0;        // 3D, R
    uint32_t field_colormap = 0;        // 2D, N x 1
    md_float4x4_t   world_to_volume = MD_MAT4_IDENT_INIT;    // world -> [0,1]^3 of the colour or field volume
    float    field_range_beg = 0.0f;
    float    field_range_end = 1.0f;

    // Coloring_VertexField: lines where the field takes given values (gfx/isolines.h), their width in pixels from
    // the gradient the values were uploaded with and ray differentials (isomesh.frag)
    IsolineDesc isolines = {};
};

struct RenderDesc {
    struct {
        uint32_t depth = 0;     // the opaque scene (single sampled), optional
        uint32_t color = 0;     // RGBA16F, required
        uint32_t width = 0;
        uint32_t height = 0;
        bool clear_color = false;
    } render_target;

    struct {
        md_float4x4_t view = {};
        md_float4x4_t proj = {};               // as the opaque scene was drawn, jitter and all
        md_float4x4_t proj_no_jitter = {};     // what the accumulation is keyed on
    } matrix;

    const Surface* surfaces = nullptr;
    size_t num_surfaces = 0;

    // As volume::IsoRenderDesc::shading
    struct {
        float roughness = 0.4f;
        float ior = 1.5f;
        md_gl_shading_t look = {};
    } shading;

    // Whatever else the image depends on that the desc does not show: the opaque scene behind the surfaces,
    // the contents of the colour and field volumes
    uint64_t scene_hash = 0;

    // For profiling a still view: the meshes drawn every frame, past MAX_FRAMES too, the mean then of about the last
    // MAX_FRAMES frames (each new one weighs 1 / MAX_FRAMES). It never converges.
    bool keep_drawing = false;
};

// Returns true when the colour target holds this pass's result (cleared and/or drawn into). 'converged' (optional)
// says whether the image is final: nothing changes it until the desc does.
bool render(Target* target, const RenderDesc& desc, bool* converged = nullptr);

// Opaque surfaces, into the G-buffer: lit and shadowed with the opaque geometry, whatever their alpha, and in front of
// it or behind it as their depth has it. Before render, whose surfaces are over what the G-buffer holds.
void draw_opaque(const Surface* surfaces, size_t num_surfaces, const ViewParam& view, const md_gl_gbuffer_t& gbuffer);

// How much larger the cells of the mesh could be for one that is passing to be drawn without curving it: less than 1 where they are
// too large for that already
double coarser_moving(const Mesh& mesh, const md_float4x4_t& model, const md_float4x4_t& view, const md_float4x4_t& proj, uint32_t height);

// The triangles of the surfaces in world space, the opaque and the translucent, each with the color at its middle and what it
// encloses, for ray tracing (raytrace::scene_add_mesh). Read back from the GPU
void capture(const Surface* surfaces, size_t num_surfaces, void (*fn)(const raytrace::Mesh& mesh));
// Only read back: what is returned gives them, on any thread
std::function<void()> capture_begin(const Surface* surfaces, size_t num_surfaces, void (*fn)(const raytrace::Mesh& mesh));

}  // namespace isomesh
