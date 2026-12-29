#include "isomesh_utils.h"

#include <gfx/in_parts.h>
#include <gfx/gl.h>
#include <gfx/gl_utils.h>
#include <gfx/view_param.h>
#include <color_utils.h>

#include <md_gl_gbuffer.h>

#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_vec_math.h>

#include <initializer_list>
#include <math.h>
#include <float.h>
#include <string.h>

#include <algorithm>
#include <memory>
#include <vector>

#include <shaders.inl>

#include <gfx/profiler.h>
#include <gfx/raytrace.h>

namespace isomesh {

static constexpr md_str_t v_shader_src_fs_triangle = MD_STR_LIT(R"(
#version 410 core
void main() {
    uint idx = uint(gl_VertexID) % 3U;
    gl_Position = vec4(float(idx & 1U) * 4.0 - 1.0, float((idx >> 1U) & 1U) * 4.0 - 1.0, 0.0, 1.0);
}
)");

// Extinction per world unit (Ångström) of unit optical density, as the raycaster's (ISO_OPTICAL_SCALE)
static constexpr float OPTICAL_SCALE = 150.0f;
static constexpr uint32_t SMOOTH_FRAMES = 4;    // the first ones of a view are smoothed (isomesh_accumulate.frag): few of the
static constexpr int   SMOOTH_RADIUS = 2;       // MAX_FRAMES, so the mean of all is as sharp as without
static constexpr int   BLUE_NOISE_SIZE = 64;    // BLUE_NOISE_SIZE in isomesh.frag

enum Pass {     // isomesh.frag, in the order they are drawn
    Pass_Peel0         = 0,
    Pass_Peel1         = 1,
    Pass_Depth         = 2,
    Pass_Transmittance = 3,
    Pass_Accumulate    = 4,
    Pass_Count,             // and PASS_OPAQUE
};

// isomesh.frag, built for each pass (ISOMESH_PASS). A uniform a pass's program has not got is
// at -1, which glUniform ignores, so all of them are set up alike.
struct MeshProgram {
    GLuint program = 0;
    GLint model, view, proj;
    GLint color, coloring, world_to_volume, tex_color_volume, tex_field, tex_field_colormap, field_beg, field_inv_ext;
    GLint tex_depth, use_depth, frame, surface_id;
    GLint tex_od, tau, eye_outside, inv_proj, inv_res, ortho, tex_blue_noise;
    GLint medium_id, medium_count, bounds_min, bounds_max, inv_view, tex_medium_last, tex_medium_first;
    GLint tex_stochastic_depth, tex_peel_depth0, tex_peel_depth1, tex_peel_opacity;
    GLint light_dir, dir_radiance, sky_radiance, ground_radiance, roughness, F0;
    GLint basic, basic_ambient, basic_specular, linear_colors, basic_light;
    GLint isoline_count, isoline_values, isoline_hover, isoline_hover_value, isoline_width;
};

// isomesh_accumulate.frag, the frame into the mean and that over the caller's target, or the mean as it is over them
// (ISOMESH_COMPOSITE)
struct MeanProgram {
    GLuint program = 0;
    GLint tex_color, tex_behind, smooth, tex_t, tex_history_color, tex_history_t, weight;
    GLint tex_depth, use_depth, proj_zw, pixel_size;
    GLint use_distance, tex_peel_depth0, tex_peel_depth1, tex_peel_opacity;
};

static struct {
    MeshProgram pass[Pass_Count];
    MeshProgram opaque;     // PASS_OPAQUE, into the G-buffer
    MeshProgram flat[Pass_Count + 1];   // The same without tessellation (ISOMESH_FLAT), PASS_OPAQUE the last
    MeanProgram accumulate;
    MeanProgram composite;
    GLuint tex_blue_noise = 0;
    GLuint vao = 0;     // empty, for the fullscreen triangle
    GLuint fbo = 0;     // onto the caller's target
    bool   ok  = false;
    bool   rehearsed[Pass_Count][2] = {};   // drawn both flat and not, without media and with them (they have other targets)
} gl;

// A blue noise threshold map, n x n (a power of two), toroidal: the rank of each pixel in a void and cluster
// ordering (Ulichney 1993), as (rank + 0.5) / n^2. Each threshold level is a pattern of evenly spread pixels, so any
// threshold keeps its pixels apart, and so does the map shifted by any offset.
static void blue_noise_generate(float* out, int n) {
    const int N = n * n;
    const float sigma = 1.9f;
    // The toroidal Gaussian, by offset
    float* kernel = (float*)md_alloc(md_get_heap_allocator(), sizeof(float) * N);
    for (int y = 0; y < n; ++y) {
        for (int x = 0; x < n; ++x) {
            const int dx = MD_MIN(x, n - x), dy = MD_MIN(y, n - y);
            kernel[y * n + x] = expf(-(float)(dx * dx + dy * dy) / (2.0f * sigma * sigma));
        }
    }
    uint8_t* on     = (uint8_t*)md_alloc(md_get_heap_allocator(), N);
    float*   energy = (float*)md_alloc(md_get_heap_allocator(), sizeof(float) * N);
    int*     rank   = (int*)md_alloc(md_get_heap_allocator(), sizeof(int) * N);
    md_memset(on, 0, N);
    md_memset(energy, 0, sizeof(float) * N);

    auto splat = [&](int i, float sign) {
        const int ix = i % n, iy = i / n;
        for (int y = 0; y < n; ++y) {
            const int ky = ((y - iy) & (n - 1)) * n;
            for (int x = 0; x < n; ++x) {
                energy[y * n + x] += sign * kernel[ky + ((x - ix) & (n - 1))];
            }
        }
    };
    auto tightest_cluster = [&]() {
        int best = -1;
        for (int i = 0; i < N; ++i) if (on[i] && (best < 0 || energy[i] > energy[best])) best = i;
        return best;
    };
    auto largest_void = [&]() {
        int best = -1;
        for (int i = 0; i < N; ++i) if (!on[i] && (best < 0 || energy[i] < energy[best])) best = i;
        return best;
    };

    // The initial pattern: a tenth of the pixels at random, relaxed until moving the tightest cluster to the
    // largest void changes nothing
    uint32_t rng = 0x9E3779B9u;
    const int num_initial = N / 10;
    for (int k = 0; k < num_initial;) {
        rng = rng * 1664525u + 1013904223u;
        const int i = (int)((rng >> 8) % (uint32_t)N);
        if (on[i]) continue;
        on[i] = 1;
        splat(i, 1.0f);
        ++k;
    }
    for (int iter = 0; iter < 4 * N; ++iter) {
        const int c = tightest_cluster();
        on[c] = 0;
        splat(c, -1.0f);
        const int v = largest_void();
        on[v] = 1;
        splat(v, 1.0f);
        if (v == c) break;
    }
    // Ranks below the initial: take the tightest clusters away, on a copy of the state
    uint8_t* on0     = (uint8_t*)md_alloc(md_get_heap_allocator(), N);
    float*   energy0 = (float*)md_alloc(md_get_heap_allocator(), sizeof(float) * N);
    md_memcpy(on0, on, N);
    md_memcpy(energy0, energy, sizeof(float) * N);
    for (int r = num_initial - 1; r >= 0; --r) {
        const int c = tightest_cluster();
        on[c] = 0;
        splat(c, -1.0f);
        rank[c] = r;
    }
    md_memcpy(on, on0, N);
    md_memcpy(energy, energy0, sizeof(float) * N);
    // and above: fill the largest voids
    for (int r = num_initial; r < N; ++r) {
        const int v = largest_void();
        on[v] = 1;
        splat(v, 1.0f);
        rank[v] = r;
    }
    for (int i = 0; i < N; ++i) out[i] = ((float)rank[i] + 0.5f) / (float)N;

    md_free(md_get_heap_allocator(), kernel, sizeof(float) * N);
    md_free(md_get_heap_allocator(), on, N);
    md_free(md_get_heap_allocator(), energy, sizeof(float) * N);
    md_free(md_get_heap_allocator(), rank, sizeof(int) * N);
    md_free(md_get_heap_allocator(), on0, N);
    md_free(md_get_heap_allocator(), energy0, sizeof(float) * N);
}

struct Stage {
    GLenum   type;
    md_str_t src;
    md_str_t defines = {};
};

static GLuint link(std::initializer_list<Stage> stages, const char* name) {
    GLuint shaders[4] = {};
    int  n  = 0;
    bool ok = true;
    for (const Stage& s : stages) {
        shaders[n] = gl::compile_shader_from_source(s.src, s.type, s.defines);
        ok = ok && shaders[n++];
    }
    GLuint p = 0;
    if (ok) {
        p = glCreateProgram();
        if (!gl::attach_link_detach(p, shaders, n)) {
            glDeleteProgram(p);
            p = 0;
        }
    }
    for (GLuint s : shaders) glDeleteShader(s);     // 0 is ignored
    if (!p) MD_LOG_ERROR("Isosurface meshes: the %s program failed to build", name);
    return p;
}

#define LOC(prog, name) glGetUniformLocation(prog, name)
static void mesh_locations(MeshProgram* mp) {
    auto& m = *mp;
    const GLuint p = m.program;
    m.model = LOC(p, "u_model"); m.view = LOC(p, "u_view"); m.proj = LOC(p, "u_proj");
    m.color = LOC(p, "u_color"); m.coloring = LOC(p, "u_coloring"); m.world_to_volume = LOC(p, "u_world_to_volume");
    m.tex_color_volume = LOC(p, "u_tex_color_volume"); m.tex_field = LOC(p, "u_tex_field"); m.tex_field_colormap = LOC(p, "u_tex_field_colormap");
    m.field_beg = LOC(p, "u_field_beg"); m.field_inv_ext = LOC(p, "u_field_inv_ext");
    m.tex_depth = LOC(p, "u_tex_depth"); m.use_depth = LOC(p, "u_use_depth"); m.frame = LOC(p, "u_frame");
    m.surface_id = LOC(p, "u_surface_id");
    m.tex_od = LOC(p, "u_tex_od"); m.tau = LOC(p, "u_tau"); m.eye_outside = LOC(p, "u_eye_outside");
    m.inv_proj = LOC(p, "u_inv_proj"); m.inv_res = LOC(p, "u_inv_res"); m.ortho = LOC(p, "u_ortho");
    m.tex_blue_noise = LOC(p, "u_tex_blue_noise");
    m.medium_id = LOC(p, "u_medium_id"); m.medium_count = LOC(p, "u_medium_count");
    m.tex_medium_last = LOC(p, "u_tex_medium_last"); m.tex_medium_first = LOC(p, "u_tex_medium_first");
    m.bounds_min = LOC(p, "u_bounds_min"); m.bounds_max = LOC(p, "u_bounds_max"); m.inv_view = LOC(p, "u_inv_view");
    m.tex_stochastic_depth = LOC(p, "u_tex_stochastic_depth");
    m.tex_peel_depth0 = LOC(p, "u_tex_peel_depth0"); m.tex_peel_depth1 = LOC(p, "u_tex_peel_depth1");
    m.tex_peel_opacity = LOC(p, "u_tex_peel_opacity");
    m.light_dir = LOC(p, "u_light_dir"); m.dir_radiance = LOC(p, "u_dir_radiance"); m.sky_radiance = LOC(p, "u_sky_radiance");
    m.ground_radiance = LOC(p, "u_ground_radiance"); m.roughness = LOC(p, "u_roughness"); m.F0 = LOC(p, "u_F0");
    m.basic = LOC(p, "u_basic"); m.basic_ambient = LOC(p, "u_basic_ambient"); m.basic_specular = LOC(p, "u_basic_specular");
    m.linear_colors = LOC(p, "u_linear_colors"); m.basic_light = LOC(p, "u_basic_light");
    m.isoline_count = LOC(p, "u_isoline_count"); m.isoline_values = LOC(p, "u_isoline_values");
    m.isoline_hover = LOC(p, "u_isoline_hover"); m.isoline_hover_value = LOC(p, "u_isoline_hover_value");
    m.isoline_width = LOC(p, "u_isoline_width");
}

static void mean_locations(MeanProgram* ap) {
    auto& a = *ap;
    const GLuint p = a.program;
    a.tex_color = LOC(p, "u_tex_color"); a.tex_behind = LOC(p, "u_tex_behind"); a.smooth = LOC(p, "u_smooth"); a.tex_t = LOC(p, "u_tex_t");
    a.tex_history_color = LOC(p, "u_tex_history_color"); a.tex_history_t = LOC(p, "u_tex_history_t"); a.weight = LOC(p, "u_weight");
    a.tex_depth = LOC(p, "u_tex_depth"); a.use_depth = LOC(p, "u_use_depth");
    a.proj_zw = LOC(p, "u_proj_zw"); a.pixel_size = LOC(p, "u_pixel_size");
    a.use_distance = LOC(p, "u_use_distance"); a.tex_peel_opacity = LOC(p, "u_tex_peel_opacity");
    a.tex_peel_depth0 = LOC(p, "u_tex_peel_depth0"); a.tex_peel_depth1 = LOC(p, "u_tex_peel_depth1");
}
#undef LOC

void initialize() {
    const md_str_t vert = {(const char*)isomesh_vert, isomesh_vert_size};
    const md_str_t tesc = {(const char*)isomesh_tesc, isomesh_tesc_size};
    const md_str_t tese = {(const char*)isomesh_tese, isomesh_tese_size};
    const md_str_t frag = {(const char*)isomesh_frag, isomesh_frag_size};
    const md_str_t acc  = {(const char*)isomesh_accumulate_frag, isomesh_accumulate_frag_size};

    shutdown();

    // The passes and, after them, PASS_OPAQUE, which writes the G-buffer
    static const char* const pass_names[Pass_Count + 1] = {"first peel", "second peel", "stochastic depth", "transmittance", "radiance", "opaque"};
    const md_str_t shared = {(const char*)isosurface_glsl, isosurface_glsl_size - 1};       // without its terminating zero
    for (int p = 0; p <= Pass_Count; ++p) {
        md_temp_scope_t temp = md_temp_begin();
        const md_str_t output  = p == Pass_Count ? md_gl_gbuffer_glsl() : md_str_t{};
        const md_str_t defines = md_alloc_printf(md_temp_allocator(temp), "#define ISOMESH_PASS %d\n" MD_STR_FMT "\n" MD_STR_FMT, p, MD_STR_ARG(output), MD_STR_ARG(shared));
        (p == Pass_Count ? gl.opaque : gl.pass[p]).program = link({{GL_VERTEX_SHADER, vert}, {GL_TESS_CONTROL_SHADER, tesc}, {GL_TESS_EVALUATION_SHADER, tese}, {GL_FRAGMENT_SHADER, frag, defines}}, pass_names[p]);
        gl.flat[p].program = link({{GL_VERTEX_SHADER, vert, MD_STR_LIT("#define ISOMESH_FLAT")}, {GL_FRAGMENT_SHADER, frag, defines}}, pass_names[p]);
        md_temp_end(temp);
    }
    gl.accumulate.program = link({{GL_VERTEX_SHADER, v_shader_src_fs_triangle}, {GL_FRAGMENT_SHADER, acc}}, "accumulate");
    gl.composite.program  = link({{GL_VERTEX_SHADER, v_shader_src_fs_triangle}, {GL_FRAGMENT_SHADER, acc, MD_STR_LIT("#define ISOMESH_COMPOSITE")}}, "composite");
    gl.ok = gl.opaque.program && gl.accumulate.program && gl.composite.program;
    for (const MeshProgram& m : gl.pass) gl.ok = gl.ok && m.program;
    for (const MeshProgram& m : gl.flat) gl.ok = gl.ok && m.program;
    if (!gl.ok) return;

    for (MeshProgram& m : gl.pass) mesh_locations(&m);
    for (MeshProgram& m : gl.flat) mesh_locations(&m);
    mesh_locations(&gl.opaque);
    mean_locations(&gl.accumulate);
    mean_locations(&gl.composite);

    glGenVertexArrays(1, &gl.vao);
    glGenFramebuffers(1, &gl.fbo);

    {
        const int n = BLUE_NOISE_SIZE;
        float* bn = (float*)md_alloc(md_get_heap_allocator(), sizeof(float) * n * n);
        blue_noise_generate(bn, n);
        gl::init_texture_2D(&gl.tex_blue_noise, n, n, GL_R32F);
        gl::set_texture_2D_data(gl.tex_blue_noise, 0, bn, GL_R32F);
        glBindTexture(GL_TEXTURE_2D, gl.tex_blue_noise);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        glBindTexture(GL_TEXTURE_2D, 0);
        md_free(md_get_heap_allocator(), bn, sizeof(float) * n * n);
    }
}

void shutdown() {
    for (MeshProgram& m : gl.pass) {
        if (m.program) glDeleteProgram(m.program);
        m.program = 0;
    }
    for (MeshProgram& m : gl.flat) {
        if (m.program) glDeleteProgram(m.program);
        m.program = 0;
    }
    GLuint* programs[] = {&gl.opaque.program, &gl.accumulate.program, &gl.composite.program};
    for (GLuint* p : programs) {
        if (*p) glDeleteProgram(*p);
        *p = 0;
    }
    if (gl.vao) glDeleteVertexArrays(1, &gl.vao);
    if (gl.fbo) glDeleteFramebuffers(1, &gl.fbo);
    if (gl.tex_blue_noise) glDeleteTextures(1, &gl.tex_blue_noise);
    gl.vao = 0;
    gl.fbo = 0;
    gl.tex_blue_noise = 0;
    gl.ok = false;
    memset(gl.rehearsed, 0, sizeof(gl.rehearsed));
}

bool mesh_upload(Mesh* mesh, const float* position, const float* normal, size_t stride, uint32_t vertex_count, const uint32_t* index, uint32_t index_count) {
    MD_ASSERT(mesh);
    if (vertex_count > 0 && (!position || !normal || stride < 3)) return false;
    if (index_count > 0 && !index) return false;

    if (!mesh->vao) glGenVertexArrays(1, &mesh->vao);
    if (!mesh->vbo) glGenBuffers(1, &mesh->vbo);
    if (!mesh->ibo) glGenBuffers(1, &mesh->ibo);

    float* interleaved = (float*)md_alloc(md_get_heap_allocator(), sizeof(float) * 6 * MD_MAX(vertex_count, 1u));
    md_float3_t lo = {FLT_MAX, FLT_MAX, FLT_MAX}, hi = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    for (uint32_t i = 0; i < vertex_count; ++i) {
        for (int k = 0; k < 3; ++k) {
            const float x = position[stride * i + k];
            interleaved[6 * i + k]     = x;
            interleaved[6 * i + 3 + k] = normal[stride * i + k];
            lo.elem[k] = MD_MIN(lo.elem[k], x);
            hi.elem[k] = MD_MAX(hi.elem[k], x);
        }
    }
    // The patches reach beyond their corners, by at most half of the most an end of an edge is off the plane of the other (the
    // control points of isomesh.tese)
    float reach = 0.0f;
    std::vector<float> bends;       // As isomesh.tesc has them
    bends.reserve(index_count);
    for (uint32_t t = 0; t + 2 < index_count; t += 3) {
        for (int k = 0; k < 3; ++k) {
            const float* a = interleaved + 6 * (size_t)index[t + k];
            const float* b = interleaved + 6 * (size_t)index[t + (k + 1) % 3];
            const md_float3_t e  = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
            const md_float3_t na = {a[3], a[4], a[5]}, nb = {b[3], b[4], b[5]};
            if (md_float3_dot(na, nb) < -0.5f) continue;    // straight
            reach = MD_MAX(reach, MD_MAX(fabsf(md_float3_dot(e, na)), fabsf(md_float3_dot(e, nb))));
            bends.push_back(fabsf(md_float3_dot(e, nb - na)) / 8.0f);
        }
    }
    mesh->bend_most = mesh->bend = 0.0f;
    if (!bends.empty()) {
        const auto at = bends.begin() + (ptrdiff_t)(bends.size() - 1 - bends.size() / 1000);
        std::nth_element(bends.begin(), at, bends.end());
        mesh->bend      = *at;
        mesh->bend_most = *std::max_element(at, bends.end());
    }
    const md_float3_t r = {0.5f * reach, 0.5f * reach, 0.5f * reach};
    mesh->bounds_min = vertex_count ? lo - r : md_float3_t{0, 0, 0};
    mesh->bounds_max = vertex_count ? hi + r : md_float3_t{0, 0, 0};

    glBindVertexArray(mesh->vao);
    glBindBuffer(GL_ARRAY_BUFFER, mesh->vbo);
    glBufferData(GL_ARRAY_BUFFER, sizeof(float) * 6 * vertex_count, interleaved, GL_STATIC_DRAW);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(float) * 6, (const void*)0);
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(float) * 6, (const void*)(sizeof(float) * 3));
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, mesh->ibo);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, sizeof(uint32_t) * index_count, index, GL_STATIC_DRAW);
    // The values were of the vertices before
    glDisableVertexAttribArray(2);
    glDisableVertexAttribArray(3);
    glBindVertexArray(0);
    glBindBuffer(GL_ARRAY_BUFFER, 0);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, 0);

    md_free(md_get_heap_allocator(), interleaved, sizeof(float) * 6 * MD_MAX(vertex_count, 1u));

    mesh->vertex_count = vertex_count;
    mesh->index_count  = index_count;
    mesh->version += 1;
    return true;
}

bool mesh_upload_values(Mesh* mesh, const float* values, const float* gradients, uint32_t count) {
    MD_ASSERT(mesh);
    if (!mesh->vao) return false;
    if (values && (!gradients || count != mesh->vertex_count)) return false;
    glBindVertexArray(mesh->vao);
    if (!values) {
        glDisableVertexAttribArray(2);
        glDisableVertexAttribArray(3);
        glVertexAttrib1f(2, 0.0f);
        glVertexAttrib3f(3, 0.0f, 0.0f, 0.0f);
    } else {
        // The value and its gradient, 4 floats per vertex
        float* data = (float*)md_alloc(md_get_heap_allocator(), sizeof(float) * 4 * MD_MAX(count, 1u));
        for (uint32_t i = 0; i < count; ++i) {
            data[4 * i + 0] = values[i];
            data[4 * i + 1] = gradients[3 * i + 0];
            data[4 * i + 2] = gradients[3 * i + 1];
            data[4 * i + 3] = gradients[3 * i + 2];
        }
        if (!mesh->vbo_value) glGenBuffers(1, &mesh->vbo_value);
        glBindBuffer(GL_ARRAY_BUFFER, mesh->vbo_value);
        glBufferData(GL_ARRAY_BUFFER, sizeof(float) * 4 * count, data, GL_STATIC_DRAW);
        glEnableVertexAttribArray(2);
        glVertexAttribPointer(2, 1, GL_FLOAT, GL_FALSE, sizeof(float) * 4, (const void*)0);
        glEnableVertexAttribArray(3);
        glVertexAttribPointer(3, 3, GL_FLOAT, GL_FALSE, sizeof(float) * 4, (const void*)(sizeof(float)));
        glBindBuffer(GL_ARRAY_BUFFER, 0);
        md_free(md_get_heap_allocator(), data, sizeof(float) * 4 * MD_MAX(count, 1u));
    }
    glBindVertexArray(0);
    mesh->version += 1;
    return true;
}

void mesh_field_gradient(float* out, const float* xyz, const float* values, uint32_t vertex_count, const uint32_t* index, uint32_t index_count) {
    MD_ASSERT(out);
    md_memset(out, 0, sizeof(float) * 3 * vertex_count);
    if (!xyz || !values || !index || vertex_count == 0) return;
    float* weight = (float*)md_alloc(md_get_heap_allocator(), sizeof(float) * vertex_count);
    md_memset(weight, 0, sizeof(float) * vertex_count);

    for (uint32_t t = 0; t + 2 < index_count; t += 3) {
        const uint32_t i0 = index[t], i1 = index[t + 1], i2 = index[t + 2];
        if (i0 >= vertex_count || i1 >= vertex_count || i2 >= vertex_count) continue;
        const md_float3_t p0 = {xyz[3 * i0], xyz[3 * i0 + 1], xyz[3 * i0 + 2]};
        const md_float3_t e1 = md_float3_t{xyz[3 * i1], xyz[3 * i1 + 1], xyz[3 * i1 + 2]} - p0;
        const md_float3_t e2 = md_float3_t{xyz[3 * i2], xyz[3 * i2 + 1], xyz[3 * i2 + 2]} - p0;
        const md_float3_t n  = md_float3_cross(e1, e2);
        const float  a2 = md_float3_dot(n, n);     // (twice the area)^2
        if (!(a2 > 0.0f)) continue;
        // The gradient g of the linear interpolation in the triangle's plane: g . e1 = f1 - f0, g . e2 = f2 - f0
        const float  df1 = values[i1] - values[i0];
        const float  df2 = values[i2] - values[i0];
        const md_float3_t g   = (md_float3_cross(e2, n) * df1 + md_float3_cross(n, e1) * df2) * (1.0f / a2);
        const float  w   = sqrtf(a2);
        const uint32_t tri[3] = {i0, i1, i2};
        for (uint32_t v : tri) {
            out[3 * v + 0] += g.x * w;
            out[3 * v + 1] += g.y * w;
            out[3 * v + 2] += g.z * w;
            weight[v] += w;
        }
    }
    for (uint32_t v = 0; v < vertex_count; ++v) {
        if (weight[v] > 0.0f) {
            const float inv = 1.0f / weight[v];
            out[3 * v + 0] *= inv;
            out[3 * v + 1] *= inv;
            out[3 * v + 2] *= inv;
        }
    }
    md_free(md_get_heap_allocator(), weight, sizeof(float) * vertex_count);
}

void mesh_free(Mesh* mesh) {
    MD_ASSERT(mesh);
    if (mesh->vao) glDeleteVertexArrays(1, &mesh->vao);
    if (mesh->vbo) glDeleteBuffers(1, &mesh->vbo);
    if (mesh->ibo) glDeleteBuffers(1, &mesh->ibo);
    if (mesh->vbo_value) glDeleteBuffers(1, &mesh->vbo_value);
    const uint64_t version = mesh->version;
    *mesh = {};
    mesh->version = version + 1;
}

void target_free(Target* t) {
    MD_ASSERT(t);
    GLuint* fbos[] = {&t->fbo_color, &t->fbo_depth, &t->fbo_medium, &t->fbo_t, &t->fbo, &t->fbo_peel[0], &t->fbo_peel[1]};
    for (GLuint* f : fbos) {
        if (*f) glDeleteFramebuffers(1, f);
    }
    GLuint* textures[] = {&t->tex_frame_color, &t->tex_frame_behind, &t->tex_frame_t, &t->tex_frame_od, &t->tex_frame_depth, &t->tex_frame_z, &t->tex_frame_medium[0], &t->tex_frame_medium[1],
                          &t->tex_peel_depth[0], &t->tex_peel_depth[1],
                          &t->tex_peel_opacity, &t->tex_history_color[0], &t->tex_history_color[1],
                          &t->tex_history_t[0], &t->tex_history_t[1]};
    for (GLuint* tex : textures) {
        if (*tex) glDeleteTextures(1, tex);
    }
    *t = {};
}

static bool fbo_complete(GLuint fbo, const char* name) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, fbo);
    const GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
    if (status != GL_FRAMEBUFFER_COMPLETE) {
        MD_LOG_ERROR("Isosurface meshes: the %s framebuffer is incomplete (0x%04X)", name, (unsigned int)status);
        return false;
    }
    return true;
}

// The radical inverse of i in base b: Halton's sequence, in [0, 1)
static float halton(uint32_t i, uint32_t b) {
    float f = 1.0f, r = 0.0f;
    while (i > 0) {
        f /= (float)b;
        r += f * (float)(i % b);
        i /= b;
    }
    return r;
}

// A texture of the frame's, a value per pixel (a multisampled texture of one sample is not that everywhere: an
// implementation may give it more)
static GLuint texture_frame(GLenum format, uint32_t width, uint32_t height) {
    const bool depth  = format == GL_DEPTH_COMPONENT24 || format == GL_DEPTH_COMPONENT32F;
    const bool r      = format == GL_R16F || format == GL_R32F;
    const GLenum base = depth ? GL_DEPTH_COMPONENT : r ? GL_RED : (format == GL_RG16F || format == GL_RG32F) ? GL_RG : GL_RGBA;
    GLuint tex = 0;
    glGenTextures(1, &tex);
    glBindTexture(GL_TEXTURE_2D, tex);
    glTexImage2D(GL_TEXTURE_2D, 0, (GLint)format, (GLsizei)width, (GLsizei)height, 0, base, GL_FLOAT, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAX_LEVEL, 0);
    glBindTexture(GL_TEXTURE_2D, 0);
    return tex;
}

static bool target_init(Target* t, uint32_t width, uint32_t height) {
    if (t->fbo && t->width == width && t->height == height) return true;
    target_free(t);

    const GLenum target = GL_TEXTURE_2D;
    t->tex_frame_color = texture_frame(GL_RGBA16F, width, height);
    t->tex_frame_behind = texture_frame(GL_RGBA16F, width, height);
    t->tex_frame_t     = texture_frame(GL_R16F, width, height);
    t->tex_frame_od    = texture_frame(GL_RGBA16F, width, height);
    t->tex_frame_depth = texture_frame(GL_DEPTH_COMPONENT24, width, height);
    t->tex_frame_z      = texture_frame(GL_R32F, width, height);
    t->tex_frame_medium[0] = texture_frame(GL_RG32F, width, height);
    t->tex_frame_medium[1] = texture_frame(GL_R32F, width, height);
    t->tex_peel_depth[0] = texture_frame(GL_DEPTH_COMPONENT32F, width, height);
    t->tex_peel_depth[1] = texture_frame(GL_DEPTH_COMPONENT32F, width, height);
    t->tex_peel_opacity  = texture_frame(GL_RG16F, width, height);

    glGenFramebuffers(1, &t->fbo_color);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, t->fbo_color);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, target, t->tex_frame_color, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, target, t->tex_frame_behind, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT,  target, t->tex_frame_depth, 0);
    glGenFramebuffers(1, &t->fbo_depth);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, t->fbo_depth);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, target, t->tex_frame_z, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT,  target, t->tex_frame_depth, 0);
    const GLuint behind[4] = {t->tex_frame_t, t->tex_frame_od, t->tex_frame_medium[0], t->tex_frame_medium[1]};
    for (GLuint* fbo : {&t->fbo_t, &t->fbo_medium}) {
        glGenFramebuffers(1, fbo);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, *fbo);
        for (int i = 0; i < (fbo == &t->fbo_t ? 2 : 4); ++i) glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0 + i, target, behind[i], 0);
    }
    for (int i = 0; i < 2; ++i) {
        glGenFramebuffers(1, &t->fbo_peel[i]);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, t->fbo_peel[i]);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, target, t->tex_peel_opacity, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT,  target, t->tex_peel_depth[i], 0);
    }

    for (int i = 0; i < 2; ++i) {
        gl::init_texture_2D(&t->tex_history_color[i], (int)width, (int)height, GL_RGBA16F);
        gl::init_texture_2D(&t->tex_history_t[i],     (int)width, (int)height, GL_RG16F);
    }
    glGenFramebuffers(1, &t->fbo);

    t->width   = width;
    t->height  = height;
    t->frame   = 0;
    t->hash    = 0;
    t->cur     = 0;

    if (!fbo_complete(t->fbo_color, "colour") || !fbo_complete(t->fbo_t, "transmittance") ||
        !fbo_complete(t->fbo_depth, "stochastic depth") || !fbo_complete(t->fbo_medium, "medium") ||
        !fbo_complete(t->fbo_peel[0], "first peel") || !fbo_complete(t->fbo_peel[1], "second peel")) {
        target_free(t);
        return false;
    }
    return true;
}

// The draw target and the state the passes change, put back afterwards
struct SavedState {
    GLint fbo = 0;
    GLint read_fbo = 0;
    GLint viewport[4] = {};
    GLint draw_buffer[8] = {};
    GLint draw_buffer_count = 0;
    GLboolean depth_test, blend, cull_face, scissor_test, depth_mask;
    GLboolean color_mask[4];
    GLint depth_func, blend_src_rgb, blend_dst_rgb, blend_src_alpha, blend_dst_alpha, blend_eq_rgb, blend_eq_alpha, front_face;
    GLint program, vao, active_texture;
    GLfloat clear_color[4];
    GLdouble clear_depth;
};

static SavedState save_state() {
    SavedState s = {};
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &s.fbo);
    glGetIntegerv(GL_READ_FRAMEBUFFER_BINDING, &s.read_fbo);
    glGetIntegerv(GL_VIEWPORT, s.viewport);
    for (int i = 0; i < 8; ++i) {
        glGetIntegerv(GL_DRAW_BUFFER0 + i, &s.draw_buffer[i]);
        if (s.draw_buffer[i] != GL_NONE) s.draw_buffer_count = i + 1;
    }
    s.depth_test   = glIsEnabled(GL_DEPTH_TEST);
    s.blend        = glIsEnabled(GL_BLEND);
    s.cull_face    = glIsEnabled(GL_CULL_FACE);
    s.scissor_test = glIsEnabled(GL_SCISSOR_TEST);
    glGetBooleanv(GL_DEPTH_WRITEMASK, &s.depth_mask);
    glGetBooleanv(GL_COLOR_WRITEMASK, s.color_mask);
    glGetIntegerv(GL_DEPTH_FUNC, &s.depth_func);
    glGetIntegerv(GL_BLEND_SRC_RGB, &s.blend_src_rgb);
    glGetIntegerv(GL_BLEND_DST_RGB, &s.blend_dst_rgb);
    glGetIntegerv(GL_BLEND_SRC_ALPHA, &s.blend_src_alpha);
    glGetIntegerv(GL_BLEND_DST_ALPHA, &s.blend_dst_alpha);
    glGetIntegerv(GL_BLEND_EQUATION_RGB, &s.blend_eq_rgb);
    glGetIntegerv(GL_BLEND_EQUATION_ALPHA, &s.blend_eq_alpha);
    glGetIntegerv(GL_FRONT_FACE, &s.front_face);
    glGetIntegerv(GL_CURRENT_PROGRAM, &s.program);
    glGetIntegerv(GL_VERTEX_ARRAY_BINDING, &s.vao);
    glGetIntegerv(GL_ACTIVE_TEXTURE, &s.active_texture);
    glGetFloatv(GL_COLOR_CLEAR_VALUE, s.clear_color);
    glGetDoublev(GL_DEPTH_CLEAR_VALUE, &s.clear_depth);
    return s;
}

static void restore_state(const SavedState& s) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, s.fbo);
    glBindFramebuffer(GL_READ_FRAMEBUFFER, s.read_fbo);
    glViewport(s.viewport[0], s.viewport[1], s.viewport[2], s.viewport[3]);
    // glDrawBuffers rejects the FRONT/BACK tokens of the default framebuffer (see volumerender_utils.cpp)
    if (s.fbo == 0) {
        glDrawBuffer(s.draw_buffer_count > 0 ? (GLenum)s.draw_buffer[0] : GL_NONE);
    } else if (s.draw_buffer_count > 0) {
        glDrawBuffers(s.draw_buffer_count, (const GLenum*)s.draw_buffer);
    } else {
        glDrawBuffer(GL_NONE);
    }
    if (s.depth_test)   glEnable(GL_DEPTH_TEST);   else glDisable(GL_DEPTH_TEST);
    if (s.blend)        glEnable(GL_BLEND);        else glDisable(GL_BLEND);
    if (s.cull_face)    glEnable(GL_CULL_FACE);    else glDisable(GL_CULL_FACE);
    if (s.scissor_test) glEnable(GL_SCISSOR_TEST); else glDisable(GL_SCISSOR_TEST);
    glDepthMask(s.depth_mask);
    glColorMask(s.color_mask[0], s.color_mask[1], s.color_mask[2], s.color_mask[3]);
    glDepthFunc(s.depth_func);
    glBlendFuncSeparate(s.blend_src_rgb, s.blend_dst_rgb, s.blend_src_alpha, s.blend_dst_alpha);
    glBlendEquationSeparate(s.blend_eq_rgb, s.blend_eq_alpha);
    glFrontFace(s.front_face);
    glUseProgram(s.program);
    glBindVertexArray(s.vao);
    glActiveTexture(s.active_texture);
    glClearColor(s.clear_color[0], s.clear_color[1], s.clear_color[2], s.clear_color[3]);
    glClearDepth(s.clear_depth);
}

static void bind_texture(int unit, GLenum target, GLuint tex) {
    glActiveTexture(GL_TEXTURE0 + unit);
    glBindTexture(target, tex);
}

// Draws to the first 'count' colour attachments
static void draw_buffers(int count) {
    const GLenum bufs[4] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2, GL_COLOR_ATTACHMENT3};
    glDrawBuffers(count, bufs);
}

static void clear_color(int buffer, float r = 0) {
    const GLfloat value[4] = {r, 0, 0, 0};
    glClearBufferfv(GL_COLOR, buffer, value);
}

// The caller's, the one of the distances after that of the colors. 0: none
static void attach_targets(GLenum first, uint32_t color, uint32_t distance) {
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, first,     GL_TEXTURE_2D, color, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, first + 1, GL_TEXTURE_2D, distance, 0);
}

static uint64_t desc_hash(const RenderDesc& desc) {
    uint64_t h = md_hash64(&desc.render_target.width, sizeof(desc.render_target.width), desc.scene_hash);
    h = md_hash64(&desc.render_target.height, sizeof(desc.render_target.height), h);
    h = md_hash64(&desc.render_target.depth, sizeof(desc.render_target.depth), h);
    h = md_hash64(&desc.matrix.view, sizeof(desc.matrix.view), h);
    h = md_hash64(&desc.matrix.proj_no_jitter, sizeof(desc.matrix.proj_no_jitter), h);
    const md_gl_shading_t& look = desc.shading.look;
    const float shading[7] = {desc.shading.roughness, desc.shading.ior, (float)look.mode, (float)look.colors, look.basic.light, look.basic.ambient, look.basic.specular};
    h = md_hash64(shading, sizeof(shading), h);
    const md_lighting_t& lighting = look.lighting;     // By what the lights are, not by where they are stored
    h = md_hash64(&lighting.environment, sizeof(lighting.environment), h);
    h = md_hash64(lighting.directional_lights, lighting.num_directional_lights * sizeof(md_directional_light_t), h);
    for (size_t i = 0; i < desc.num_surfaces; ++i) {
        const Surface& s = desc.surfaces[i];
        const uint64_t mesh_id[3] = {(uint64_t)(uintptr_t)s.mesh, s.mesh ? s.mesh->version : 0, s.mesh ? s.mesh->vao : 0};
        h = md_hash64(mesh_id, sizeof(mesh_id), h);
        h = md_hash64(&s.index_offset, sizeof(s.index_offset), h);
        h = md_hash64(&s.index_count, sizeof(s.index_count), h);
        h = md_hash64(&s.model, sizeof(s.model), h);
        h = md_hash64(&s.color, sizeof(s.color), h);
        h = md_hash64(&s.optical_density, sizeof(s.optical_density), h);
        h = md_hash64(&s.coloring, sizeof(s.coloring), h);
        if (s.coloring != Coloring_Uniform) {
            h = md_hash64(&s.color_volume, sizeof(s.color_volume), h);
            h = md_hash64(&s.field_volume, sizeof(s.field_volume), h);
            h = md_hash64(&s.field_colormap, sizeof(s.field_colormap), h);
            h = md_hash64(&s.world_to_volume, sizeof(s.world_to_volume), h);
            h = md_hash64(&s.field_range_beg, sizeof(s.field_range_beg), h);
            h = md_hash64(&s.field_range_end, sizeof(s.field_range_end), h);
            // The lines change the image like the colours do, the transient one too: without it in the hash the
            // mean would keep the image from before it, and stop drawing once converged
            if (isolines_active(s.isolines)) {
                h = md_hash64(&s.isolines.count, sizeof(s.isolines.count), h);
                h = md_hash64(s.isolines.values, sizeof(float) * MD_MIN(s.isolines.count, (uint32_t)ISOLINES_MAX), h);
                h = md_hash64(&s.isolines.hover, sizeof(s.isolines.hover), h);
                if (s.isolines.hover) h = md_hash64(&s.isolines.hover_value, sizeof(s.isolines.hover_value), h);
                h = md_hash64(&s.isolines.width, sizeof(s.isolines.width), h);
            }
        }
    }
    return h ? h : 1;
}

static bool drawable(const Surface& s) {
    return s.mesh && s.mesh->vao && s.index_count > 0 && s.index_offset + s.index_count <= s.mesh->index_count;
}

// A texture of colors or of values, read back
struct Texels {
    std::vector<float> data;
    int dim[3] = {1, 1, 1};
    int channels = 0;

    Texels(GLenum target, GLuint tex, int channel_count) : channels(channel_count) { data = gl::read_texture(dim, target, tex, channels); }

    // Linear between the texels, that of the edge past it
    md_float4_t sample(float x, float y, float z) const {
        const float p[3] = {x, y, z};
        int   lo[3], hi[3];
        float f[3];
        for (int k = 0; k < 3; ++k) {
            const float t = MD_CLAMP(p[k] * (float)dim[k] - 0.5f, 0.0f, (float)(dim[k] - 1));
            lo[k] = (int)t;
            hi[k] = MD_MIN(lo[k] + 1, dim[k] - 1);
            f[k]  = t - (float)lo[k];
        }
        md_float4_t sum = {};
        for (int i = 0; i < 8; ++i) {
            const size_t at = (size_t)((i & 1) ? hi[0] : lo[0]) + (size_t)dim[0] * ((size_t)((i & 2) ? hi[1] : lo[1]) + (size_t)dim[1] * (size_t)((i & 4) ? hi[2] : lo[2]));
            const float w = ((i & 1) ? f[0] : 1.0f - f[0]) * ((i & 2) ? f[1] : 1.0f - f[1]) * ((i & 4) ? f[2] : 1.0f - f[2]);
            for (int c = 0; c < channels; ++c) sum.elem[c] += w * data[at * (size_t)channels + (size_t)c];
        }
        return sum;
    }
};

// A surface, read back
struct Captured {
    Surface surface;
    std::vector<float>    vertices;             // Position, normal
    std::vector<float>    values;               // and gradient, where it is colored by them
    std::vector<uint32_t> indices;
    // The surfaces of a representation share what they are colored by
    std::shared_ptr<Texels> volume, colormap;

    void give(const raytrace::MeshFn& fn);
};

void Captured::give(const raytrace::MeshFn& fn) {
    const Surface& s = surface;
    const size_t vertex_count = vertices.size() / 6, triangle_count = indices.size() / 3;
    std::vector<float> positions(vertex_count * 3), normals(vertex_count * 3);
    const md_float4x4_t normal_to_world = md_float4x4_transpose(md_float4x4_inverse(s.model));
    in_parts(vertex_count, 8192, [&](size_t first, size_t last) {
        for (size_t v = first; v < last; ++v) {
            const float* in = &vertices[v * 6];
            const md_float4_t p = md_float4x4_mul_float4(s.model, md_float4_set(in[0], in[1], in[2], 1.0f));
            const md_float3_t n = md_float3_normalize(md_float3_from_float4(md_float4x4_mul_float4(normal_to_world, md_float4_set(in[3], in[4], in[5], 0.0f))));
            memcpy(&positions[v * 3], p.elem, sizeof(float) * 3);
            memcpy(&normals[v * 3],   n.elem, sizeof(float) * 3);
        }
    });

    const bool  opaque = s.color.w >= 0.999f;
    const float extent = s.field_range_end - s.field_range_beg;
    std::vector<uint32_t> colors(triangle_count, convert_color(s.color));
    if (volume || colormap) {
        size_t kept = 0;
        for (size_t t = 0; t < triangle_count; ++t) {
            const uint32_t* v = &indices[t * 3];
            md_float4_t c;
            if (volume) {
                const float* p[3] = {&positions[v[0] * 3], &positions[v[1] * 3], &positions[v[2] * 3]};
                const md_float4_t q = md_float4x4_mul_float4(s.world_to_volume, md_float4_set((p[0][0] + p[1][0] + p[2][0]) / 3.0f, (p[0][1] + p[1][1] + p[2][1]) / 3.0f,
                                                                                             (p[0][2] + p[1][2] + p[2][2]) / 3.0f, 1.0f));
                c = volume->sample(q.x, q.y, q.z);
                if (opaque) {
                    if (c.w < 0.5f) continue;       // Cut out (isomesh.frag)
                    c.w = 1.0f;
                }
            } else {
                const float f = (values[v[0] * 4] + values[v[1] * 4] + values[v[2] * 4]) / 3.0f;
                c = colormap->sample(extent != 0.0f ? MD_CLAMP((f - s.field_range_beg) / extent, 0.0f, 1.0f) : 0.0f, 0.5f, 0.5f);
                c.w = 1.0f;
            }
            colors[kept] = convert_color(md_float4_set(c.x * s.color.x, c.y * s.color.y, c.z * s.color.z, c.w * s.color.w));
            memmove(&indices[kept * 3], v, sizeof(uint32_t) * 3);
            kept += 1;
        }
        colors.resize(kept);
    }
    fn({
        .positions = positions.data(),
        .normals   = normals.data(),
        .indices   = indices.data(),
        .colors    = colors.data(),
        .vertex_count   = vertex_count,
        .triangle_count = colors.size(),
        .density = opaque ? 0.0f : MD_MAX(s.optical_density, 0.0f) * OPTICAL_SCALE,
    });
}

template <typename T>
static void buffer_read(std::vector<T>& to, GLuint buffer, size_t first, size_t count) {
    to.resize(count);
    glBindBuffer(GL_COPY_READ_BUFFER, buffer);
    glGetBufferSubData(GL_COPY_READ_BUFFER, (GLintptr)(first * sizeof(T)), (GLsizeiptr)(count * sizeof(T)), to.data());
    glBindBuffer(GL_COPY_READ_BUFFER, 0);
}

std::function<void(raytrace::MeshFn)> capture(const Surface* surfaces, size_t num_surfaces) {
    auto all = std::make_shared<std::vector<Captured>>();
    std::shared_ptr<Texels> volume, colormap;
    GLuint volume_of = 0, colormap_of = 0;
    for (size_t i = 0; i < num_surfaces; ++i) {
        const Surface& s = surfaces[i];
        if (!drawable(s)) continue;
        all->emplace_back();
        Captured& c = all->back();
        c.surface = s;
        buffer_read(c.vertices, s.mesh->vbo, 0, (size_t)s.mesh->vertex_count * 6);
        buffer_read(c.indices,  s.mesh->ibo, s.index_offset, s.index_count / 3 * 3);
        if (s.coloring == Coloring_ColorVolume && s.color_volume) {
            if (volume_of != s.color_volume) {
                volume = std::make_shared<Texels>(GL_TEXTURE_3D, s.color_volume, 4);
                volume_of = s.color_volume;
            }
            c.volume = volume;
        }
        if (s.coloring == Coloring_VertexField && s.mesh->vbo_value && s.field_colormap) {
            buffer_read(c.values, s.mesh->vbo_value, 0, (size_t)s.mesh->vertex_count * 4);
            if (colormap_of != s.field_colormap) {
                colormap = std::make_shared<Texels>(GL_TEXTURE_2D, s.field_colormap, 4);
                colormap_of = s.field_colormap;
            }
            c.colormap = colormap;
        }
    }
    return [all](raytrace::MeshFn fn) { for (Captured& c : *all) c.give(fn); };
}

// The surfaces, by the program in use: what differs between them, their textures at units 2 to 4
static void draw_surfaces(const MeshProgram& m, const Surface* surfaces, size_t num_surfaces, bool flat) {
    glPatchParameteri(GL_PATCH_VERTICES, 3);
    GLint medium = 0;
    for (size_t i = 0; i < num_surfaces; ++i) {
        const Surface& s = surfaces[i];
        if (!drawable(s)) continue;
        int coloring = 0;
        if (s.coloring == Coloring_ColorVolume && s.color_volume) {
            coloring = 1;
            bind_texture(2, GL_TEXTURE_3D, s.color_volume);
        } else if (s.coloring == Coloring_VertexField && s.mesh->vbo_value && s.field_colormap) {
            coloring = 3;
            bind_texture(4, GL_TEXTURE_2D, s.field_colormap);
        } else if (s.coloring == Coloring_Field && s.field_volume && s.field_colormap) {
            coloring = 2;
            bind_texture(3, GL_TEXTURE_3D, s.field_volume);
            bind_texture(4, GL_TEXTURE_2D, s.field_colormap);
        }
        const float ext = s.field_range_end - s.field_range_beg;
        glUniformMatrix4fv(m.model, 1, GL_FALSE, s.model.elem[0]);
        glUniform4fv(m.color, 1, s.color.elem);
        glUniform1i(m.coloring, coloring);
        glUniformMatrix4fv(m.world_to_volume, 1, GL_FALSE, s.world_to_volume.elem[0]);
        glUniform1f(m.field_beg, s.field_range_beg);
        glUniform1f(m.field_inv_ext, ext != 0.0f ? 1.0f / ext : 0.0f);
        glUniform1f(m.tau, MD_MAX(s.optical_density, 0.0f) * OPTICAL_SCALE);
        glUniform1i(m.medium_id, s.optical_density > 0.0f ? medium++ : -1);
        glUniform1ui(m.surface_id, (GLuint)i);
        // Lines only on the values of the vertices: they carry the gradient the width is taken from
        const bool lines = coloring == 3 && isolines_active(s.isolines);
        const GLint line_count = lines ? (GLint)MD_MIN(s.isolines.count, (uint32_t)ISOLINES_MAX) : 0;
        glUniform1i(m.isoline_count, line_count);
        if (line_count > 0) glUniform1fv(m.isoline_values, line_count, s.isolines.values);
        glUniform1i(m.isoline_hover, lines && s.isolines.hover ? 1 : 0);
        glUniform1f(m.isoline_hover_value, s.isolines.hover_value);
        glUniform1f(m.isoline_width, MD_MAX(s.isolines.width, 0.0f));
        glBindVertexArray(s.mesh->vao);
        glDrawElements(flat ? GL_TRIANGLES : GL_PATCHES, (GLsizei)s.index_count, GL_UNSIGNED_INT, (const void*)(sizeof(uint32_t) * s.index_offset));
    }
}

constexpr float FLAT_TOLERANCE = 0.25f;             // pixels, as in isomesh.tesc
constexpr float FLAT_TOLERANCE_MOVING = 1.0f;
constexpr float FLAT_TOLERANCE_PASSING = 2.0f;

// How far its edges are off the curve on the screen, pixels: the most of any. Moving: of next to all, that is where their middle is
static float bend_on_screen(const Mesh& mesh, const md_float4x4_t& model, const md_float4x4_t& view, const md_float4x4_t& proj, uint32_t height, bool moving) {
    const md_float4x4_t M = proj * view * model;
    const md_float3_t lo = mesh.bounds_min, hi = mesh.bounds_max;
    float nearest = FLT_MAX, middle = 0.0f;     // w: the depth, 1 in an orthographic view
    for (int c = 0; c < 8; ++c) {
        const float w = (M * md_float4_t{(c & 1) ? hi.x : lo.x, (c & 2) ? hi.y : lo.y, (c & 4) ? hi.z : lo.z, 1.0f}).w;
        nearest = MD_MIN(nearest, w);
        middle += w / 8.0f;
    }
    const float w     = MD_MAX(moving ? MD_MAX(nearest, 0.5f * middle) : nearest, 1.0e-3f);
    const float scale = md_float3_length({model.elem[0][0], model.elem[0][1], model.elem[0][2]});
    return (moving ? mesh.bend : mesh.bend_most) * scale * 0.5f * proj.elem[1][1] * (float)height / w;
}

double coarser_moving(const Mesh& mesh, const md_float4x4_t& model, const md_float4x4_t& view, const md_float4x4_t& proj, uint32_t height) {
    // It goes with the square of how far they are apart. With some room, as those of the next one are not quite the same
    const float bend = bend_on_screen(mesh, model, view, proj, height, true);
    return bend > 0.0f ? sqrt(0.8 * FLAT_TOLERANCE_PASSING / bend) : 1.0;
}

// Whether the surfaces can be drawn without curving them. The tessellation takes most of the time of a pass, even where it divides
// nothing. In a view that stands still: where no edge would be divided. In one that moves: where next to none is off by more than a
// pixel, and near the eye by no more than two. Twice that for a mesh that is gone in the next frames.
static bool draw_flat(const Surface* surfaces, size_t num_surfaces, const md_float4x4_t& view, const md_float4x4_t& proj, uint32_t height, bool moving) {
    for (size_t i = 0; i < num_surfaces; ++i) {
        const Surface& s = surfaces[i];
        if (!drawable(s)) continue;
        // Curved by the field too, along its lines
        if (!moving && s.coloring == Coloring_VertexField && isolines_active(s.isolines)) return false;
        const float tolerance = !moving ? FLAT_TOLERANCE : s.mesh->passing ? FLAT_TOLERANCE_PASSING : FLAT_TOLERANCE_MOVING;
        if (bend_on_screen(*s.mesh, s.model, view, proj, height, moving) > tolerance) return false;
    }
    return true;
}

// The mean, and the depth of the scene it goes over, for the program in use: textures at units 0 to 2
static void bind_mean(const MeanProgram& a, const Target& t, const RenderDesc& desc) {
    bind_texture(0, GL_TEXTURE_2D, t.tex_history_color[t.cur]);
    bind_texture(1, GL_TEXTURE_2D, t.tex_history_t[t.cur]);
    bind_texture(2, GL_TEXTURE_2D, desc.render_target.depth);
    glUniform1i(a.tex_history_color, 0);
    glUniform1i(a.tex_history_t, 1);
    glUniform1i(a.tex_depth, 2);
    glUniform1i(a.use_depth, desc.render_target.depth != 0 ? 1 : 0);

    bind_texture(6, GL_TEXTURE_2D, t.tex_peel_depth[0]);
    bind_texture(7, GL_TEXTURE_2D, t.tex_peel_depth[1]);
    bind_texture(8, GL_TEXTURE_2D, t.tex_peel_opacity);
    glUniform1i(a.tex_peel_depth0, 6);
    glUniform1i(a.tex_peel_depth1, 7);
    glUniform1i(a.tex_peel_opacity, 8);
    glUniform1i(a.use_distance, desc.render_target.distance != 0 ? 1 : 0);

    const md_float4x4_t& P = desc.matrix.proj;
    glUniform4f(a.proj_zw, P.elem[2][2], P.elem[3][2], P.elem[2][3], P.elem[3][3]);
    glUniform1f(a.pixel_size, 2.0f / (P.elem[1][1] * (float)desc.render_target.height));
}

bool render(Target* t, const RenderDesc& desc, bool* converged) {
    MD_ASSERT(t);
    if (converged) *converged = true;
    const uint32_t w = desc.render_target.width;
    const uint32_t h = desc.render_target.height;
    if (!gl.ok || !desc.render_target.color || w == 0 || h == 0) return false;

    const SavedState saved = save_state();
    if (!target_init(t, w, h)) {
        restore_state(saved);
        return false;
    }

    const uint64_t hash = desc_hash(desc);
    // The first frame of a view is not kept for the mean: while the view moves the next one would not use it
    const bool passing = hash != t->hash;
    if (passing) {
        t->hash  = hash;
        t->first += t->frame;   // other thresholds than the last view had: the same ones would stand still on a scene that moves
        t->frame = 0;
    }

    bool any = false;
    uint64_t tris = 0;
    int num_media = 0;      // the surfaces with an optical density
    md_float3_t lo = {FLT_MAX, FLT_MAX, FLT_MAX}, hi = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    for (size_t i = 0; i < desc.num_surfaces; ++i) {
        const Surface& s = desc.surfaces[i];
        if (!drawable(s)) continue;
        any = true;
        tris += s.index_count / 3;
        if (s.optical_density > 0.0f) ++num_media;
        // world space bounds
        for (int c = 0; c < 8; ++c) {
            const md_float3_t p = {(c & 1) ? s.mesh->bounds_max.x : s.mesh->bounds_min.x,
                              (c & 2) ? s.mesh->bounds_max.y : s.mesh->bounds_min.y,
                              (c & 4) ? s.mesh->bounds_max.z : s.mesh->bounds_min.z};
            const md_float3_t q = md_float3_from_float4(s.model * md_float4_from_float3(p, 1.0f));
            lo = md_float3_min(lo, q);
            hi = md_float3_max(hi, q);
        }
    }

    t->triangles = tris;

    // The pixels the surfaces can cover: their bounds projected (as the mean is keyed on, unjittered), with a margin for
    // the jitter, or all of the target when the bounds reach through the near plane. The mean and the composite are of these
    // alone: what lies outside is not read, and a new view or new bounds is a new mean.
    int rect[4] = {0, 0, (int)w, (int)h};  // x, y, width, height
    bool eye_outside = true;               // the near plane, where the rays start, is in front of all the surfaces
    if (any) {
        const md_float4x4_t PV = desc.matrix.proj_no_jitter * desc.matrix.view;
        float x0 = FLT_MAX, y0 = FLT_MAX, x1 = -FLT_MAX, y1 = -FLT_MAX;
        for (int k = 0; k < 8 && eye_outside; ++k) {
            const md_float4_t q = PV * md_float4_t{(k & 1) ? hi.x : lo.x, (k & 2) ? hi.y : lo.y, (k & 4) ? hi.z : lo.z, 1.0f};
            if (q.z <= -q.w) {
                eye_outside = false;
                break;
            }
            const float x = MD_CLAMP((q.x / q.w * 0.5f + 0.5f) * (float)w, -4.0f, (float)w + 4.0f);
            const float y = MD_CLAMP((q.y / q.w * 0.5f + 0.5f) * (float)h, -4.0f, (float)h + 4.0f);
            x0 = MD_MIN(x0, x);
            x1 = MD_MAX(x1, x);
            y0 = MD_MIN(y0, y);
            y1 = MD_MAX(y1, y);
        }
        if (eye_outside) {
            const int ix0 = MD_CLAMP((int)floorf(x0) - 2, 0, (int)w);
            const int iy0 = MD_CLAMP((int)floorf(y0) - 2, 0, (int)h);
            const int ix1 = MD_CLAMP((int)ceilf(x1) + 2, 0, (int)w);
            const int iy1 = MD_CLAMP((int)ceilf(y1) + 2, 0, (int)h);
            rect[0] = ix0;
            rect[1] = iy0;
            rect[2] = ix1 - ix0;
            rect[3] = iy1 - iy0;
        }
    }
    bool composited = false;    // the Mean put the new mean over the caller's target

    PUSH_GPU_SECTION("ISOSURFACE MESHES")
    glDisable(GL_SCISSOR_TEST);
    glDisable(GL_CULL_FACE);
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
    glFrontFace(GL_CCW);
    glBlendEquation(GL_FUNC_ADD);

    if (any && (t->frame < MAX_FRAMES || desc.keep_drawing)) {
        const md_float4x4_t& V = desc.matrix.view;
        // The caller's projection, or when it is not jittered (proj as proj_no_jitter) one of its own jittered over the
        // pixel by the frame (Halton 2, 3): the mean is then of the pixel's area, the edges antialiased
        md_float4x4_t P = desc.matrix.proj;
        if (memcmp(&desc.matrix.proj, &desc.matrix.proj_no_jitter, sizeof(md_float4x4_t)) == 0) {
            const uint32_t n = t->frame + 1;
            md_float4x4_t J = md_float4x4_ident();
            J.elem[3][0] = 2.0f * (halton(n, 2) - 0.5f) / (float)w;
            J.elem[3][1] = 2.0f * (halton(n, 3) - 0.5f) / (float)h;
            P = J * P;
        }
        const bool use_depth = desc.render_target.depth != 0;
        glViewport(0, 0, (GLsizei)w, (GLsizei)h);

        const bool ortho = P.elem[3][3] == 1.0f;

        const md_gl_shading_t& look = desc.shading.look;
        const md_directional_light_t& light = look.lighting.directional_lights[0];
        const md_float3_t light_dir = md_float3_normalize(md_float4x4_mul_float3(V, light.direction, 0.0f));
        const md_float3_t sky    = look.lighting.environment.sky_radiance;
        const md_float3_t ground = look.lighting.environment.ground_radiance;
        const float n2 = desc.shading.ior;
        const float F0 = powf((1.0f - n2) / (1.0f + n2), 2.0f);
        const md_float4x4_t inv_proj = md_float4x4_inverse(P);
        const md_float4x4_t inv_view = md_float4x4_inverse(V);
        const float inv_res[2] = {1.0f / (float)w, 1.0f / (float)h};

        bind_texture(0, GL_TEXTURE_2D, desc.render_target.depth);
        bind_texture(5, GL_TEXTURE_2D, gl.tex_blue_noise);

        // What the draws of the frame share, in each pass's program
        auto set_frame_uniforms = [&](const MeshProgram& m) {
            glUseProgram(m.program);
            glUniform1i(m.tex_depth, 0);
            glUniform1i(m.tex_od, 1);
            glUniform1i(m.tex_color_volume, 2);
            glUniform1i(m.tex_field, 3);
            glUniform1i(m.tex_field_colormap, 4);
            glUniform1i(m.tex_blue_noise, 5);
            glUniform1i(m.tex_peel_depth0, 6);
            glUniform1i(m.tex_peel_depth1, 7);
            glUniform1i(m.tex_peel_opacity, 8);
            glUniform1i(m.tex_stochastic_depth, 9);
            glUniform1i(m.tex_medium_last, 10);
            glUniform1i(m.tex_medium_first, 11);
            glUniform1i(m.medium_count, num_media);
            glUniform3fv(m.bounds_min, 1, lo.elem);
            glUniform3fv(m.bounds_max, 1, hi.elem);
            glUniformMatrix4fv(m.inv_view, 1, GL_FALSE, inv_view.elem[0]);
            glUniform1i(m.use_depth, use_depth ? 1 : 0);
            glUniform1ui(m.frame, t->first + t->frame);
            glUniformMatrix4fv(m.view, 1, GL_FALSE, V.elem[0]);
            glUniformMatrix4fv(m.proj, 1, GL_FALSE, P.elem[0]);
            glUniformMatrix4fv(m.inv_proj, 1, GL_FALSE, inv_proj.elem[0]);
            glUniform2fv(m.inv_res, 1, inv_res);
            glUniform1i(m.ortho, ortho ? 1 : 0);
            glUniform1i(m.eye_outside, eye_outside ? 1 : 0);
            glUniform3fv(m.light_dir, 1, light_dir.elem);
            glUniform3fv(m.dir_radiance, 1, light.irradiance.elem);
            glUniform3fv(m.sky_radiance, 1, sky.elem);
            glUniform3fv(m.ground_radiance, 1, ground.elem);
            glUniform1f(m.roughness, desc.shading.roughness);
            glUniform1f(m.F0, F0);
            glUniform1f(m.basic, look.mode == MD_GL_SHADING_BASIC ? 1.0f : 0.0f);
            glUniform1f(m.basic_ambient, MD_CLAMP(look.basic.ambient, 0.0f, 1.0f));
            glUniform1f(m.basic_specular, MD_MAX(look.basic.specular, 0.0f));
            glUniform1f(m.linear_colors, look.colors == MD_GL_COLORS_LINEAR ? 1.0f : 0.0f);
            glUniform1f(m.basic_light, MD_MAX(look.basic.light, 0.0f));
        };

        // A pass: its program, then the surfaces. The same in all of them, which compare depths
        const bool flat = draw_flat(desc.surfaces, desc.num_surfaces, V, P, h, t->frame < SMOOTH_FRAMES);
        auto draw_pass_as = [&](Pass pass, bool as_flat) {
            const MeshProgram& m = as_flat ? gl.flat[pass] : gl.pass[pass];
            set_frame_uniforms(m);
            draw_surfaces(m, desc.surfaces, desc.num_surfaces, as_flat);
        };
        // The driver compiles a program when it is first drawn with, for the targets it draws into: what a view needs that begins to
        // move is drawn beside them before, or its first frames would take as long as that
        auto draw_pass = [&](Pass pass) {
            bool& rehearsed = gl.rehearsed[pass][num_media > 0];
            if (!rehearsed) {
                glViewport(-2, -2, 1, 1);
                draw_pass_as(pass, !flat);
                glViewport(0, 0, (GLsizei)w, (GLsizei)h);
                rehearsed = true;
            }
            draw_pass_as(pass, flat);
        };

        // The two nearest layers, exactly: their depths and opacities in each sample
        PUSH_GPU_SECTION("Peel")
        glDisable(GL_BLEND);
        glEnable(GL_DEPTH_TEST);
        glDepthFunc(GL_LESS);
        glDepthMask(GL_TRUE);
        glClearDepth(1.0);
        for (int k = 0; k < 2; ++k) {
            PUSH_GPU_SECTION(k == 0 ? "Peel 0" : "Peel 1")
            glBindFramebuffer(GL_DRAW_FRAMEBUFFER, t->fbo_peel[k]);
            glDrawBuffer(GL_COLOR_ATTACHMENT0);
            if (k == 0) clear_color(0);     // opacity 0: no layer
            glClear(GL_DEPTH_BUFFER_BIT);
            glColorMask(k == 0, k == 1, GL_FALSE, GL_FALSE);
            if (k == 1) bind_texture(6, GL_TEXTURE_2D, t->tex_peel_depth[0]);
            draw_pass(k == 0 ? Pass_Peel0 : Pass_Peel1);
            POP_GPU_SECTION()
        }
        glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
        POP_GPU_SECTION()

        // The stochastic depth of the layers behind them
        PUSH_GPU_SECTION("Stochastic depth")
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, t->fbo_depth);
        draw_buffers(1);
        clear_color(0, 1.0f);
        glClear(GL_DEPTH_BUFFER_BIT);
        bind_texture(7, GL_TEXTURE_2D, t->tex_peel_depth[1]);
        draw_pass(Pass_Depth);
        bind_texture(9, GL_TEXTURE_2D, t->tex_frame_z);
        POP_GPU_SECTION()

        glDisable(GL_DEPTH_TEST);
        glDepthMask(GL_FALSE);
        glEnable(GL_BLEND);
        glBlendFunc(GL_ONE, GL_ONE);

        // The coverage of all the surfaces together, and the optical depth of what they enclose in front of each of those layers. In
        // the same pass, if they enclose any, where the ray entered those it is in at a random distance behind the second layer: the
        // maximum of every fragment
        PUSH_GPU_SECTION("Transmittance")
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, num_media > 0 ? t->fbo_medium : t->fbo_t);
        draw_buffers(num_media > 0 ? 4 : 2);
        clear_color(0);
        clear_color(1);
        if (num_media > 0) {
            clear_color(2);
            clear_color(3, -2.0f);
            glBlendEquationi(2, GL_MAX);
            glBlendEquationi(3, GL_MAX);
        }
        draw_pass(Pass_Transmittance);
        glBlendEquation(GL_FUNC_ADD);
        POP_GPU_SECTION()

        // Those layers times their visibility, and what they enclose. Where the ray starts inside of a surface, by its back wherever
        // that is
        PUSH_GPU_SECTION("Accumulate")
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, t->fbo_color);
        draw_buffers(2);
        clear_color(0);
        clear_color(1);
        if (eye_outside) glEnable(GL_DEPTH_TEST);
        glDepthFunc(GL_LEQUAL);
        bind_texture(1, GL_TEXTURE_2D, t->tex_frame_od);
        bind_texture(8, GL_TEXTURE_2D, t->tex_peel_opacity);
        bind_texture(10, GL_TEXTURE_2D, t->tex_frame_medium[0]);
        bind_texture(11, GL_TEXTURE_2D, t->tex_frame_medium[1]);
        draw_pass(Pass_Accumulate);
        for (int unit = 6; unit < 12; ++unit) bind_texture(unit, GL_TEXTURE_2D, 0);
        glDisable(GL_DEPTH_TEST);
        glDepthFunc(GL_LESS);
        glDisable(GL_BLEND);
        POP_GPU_SECTION()

        // Resolved into the running mean
        PUSH_GPU_SECTION("Mean")
        const uint32_t next = 1 - t->cur;
        // Over the caller's target alone. The two of the mean are not even attached, or the GPU would load and store them
        if (passing) {
            glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gl.fbo);
            attach_targets(GL_COLOR_ATTACHMENT0, desc.render_target.color, desc.render_target.distance);
            const GLenum last_of_all[4] = {GL_NONE, GL_NONE, GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};
            glDrawBuffers(desc.render_target.distance ? 4 : 3, last_of_all);
            composited = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
        }
        const bool kept = !composited;
        if (kept) {
            glBindFramebuffer(GL_DRAW_FRAMEBUFFER, t->fbo);
            glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, t->tex_history_color[next], 0);
            glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, t->tex_history_t[next], 0);
            // and the new mean over the caller's target in the same pass (out_composite), blended there alone
            attach_targets(GL_COLOR_ATTACHMENT2, desc.render_target.color, desc.render_target.distance);
            draw_buffers(desc.render_target.distance ? 4 : 3);
            composited = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
            if (!composited) {
                attach_targets(GL_COLOR_ATTACHMENT2, 0, 0);
                draw_buffers(2);
            }
        }
        if (composited && desc.render_target.clear_color) {
            clear_color(2);
            if (desc.render_target.distance) clear_color(3);
        }
        glEnable(GL_SCISSOR_TEST);
        glScissor(rect[0], rect[1], rect[2], rect[3]);
        if (composited) {
            for (int i = 2; i < 4; ++i) {
                glEnablei(GL_BLEND, i);
                glBlendFunci(i, GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
            }
        }
        const MeanProgram& a = gl.accumulate;
        glUseProgram(a.program);
        bind_mean(a, *t, desc);
        bind_texture(3, GL_TEXTURE_2D, t->tex_frame_color);
        bind_texture(4, GL_TEXTURE_2D, t->tex_frame_t);
        glUniform1i(a.tex_color, 3);
        glUniform1i(a.tex_t, 4);
        bind_texture(5, GL_TEXTURE_2D, t->tex_frame_behind);
        glUniform1i(a.tex_behind, 5);
        glUniform1i(a.smooth, t->frame < SMOOTH_FRAMES ? SMOOTH_RADIUS : 0);
        glUniform1f(a.weight, 1.0f / (float)(MD_MIN(t->frame, MAX_FRAMES - 1) + 1));   // past MAX_FRAMES: keep_drawing
        glBindVertexArray(gl.vao);
        glDrawArrays(GL_TRIANGLES, 0, 3);
        if (composited) attach_targets(kept ? GL_COLOR_ATTACHMENT2 : GL_COLOR_ATTACHMENT0, 0, 0);
        for (int unit = 0; unit < 9; ++unit) bind_texture(unit, GL_TEXTURE_2D, 0);
        glDisable(GL_SCISSOR_TEST);
        if (composited) glDisable(GL_BLEND);
        POP_GPU_SECTION()

        if (kept) {
            t->cur = next;
            t->frame += 1;
        } else {
            t->first += 1;
        }
    }
    if (!any) {
        t->frame = 0;
    }

    // Over the caller's target, unless the Mean put the new mean there already
    bool done = composited;
    if (!composited) {
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gl.fbo);
        attach_targets(GL_COLOR_ATTACHMENT0, desc.render_target.color, desc.render_target.distance);
        draw_buffers(desc.render_target.distance ? 2 : 1);
        const GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
        if (status == GL_FRAMEBUFFER_COMPLETE) {
            glViewport(0, 0, (GLsizei)w, (GLsizei)h);
            if (desc.render_target.clear_color) {
                clear_color(0);
                if (desc.render_target.distance) clear_color(1);
            }
            if (any && t->frame > 0) {
                glEnable(GL_SCISSOR_TEST);
                glScissor(rect[0], rect[1], rect[2], rect[3]);
                glEnable(GL_BLEND);
                glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
                glUseProgram(gl.composite.program);
                bind_mean(gl.composite, *t, desc);
                glBindVertexArray(gl.vao);
                glDrawArrays(GL_TRIANGLES, 0, 3);
                glDisable(GL_SCISSOR_TEST);
            }
            done = true;
        } else {
            MD_LOG_ERROR("Isosurface meshes: the colour target framebuffer is incomplete (0x%04X)", (unsigned int)status);
        }
        attach_targets(GL_COLOR_ATTACHMENT0, 0, 0);
    }

    for (int unit = 0; unit < 9; ++unit) {
        bind_texture(unit, GL_TEXTURE_2D, 0);
        bind_texture(unit, GL_TEXTURE_3D, 0);
    }
    POP_GPU_SECTION()
    restore_state(saved);

    if (converged) *converged = !any || (t->frame >= MAX_FRAMES && !desc.keep_drawing);
    return done;
}

void draw_opaque(const Surface* surfaces, size_t num_surfaces, const ViewParam& view, const md_gl_gbuffer_t& gbuffer) {
    if (!gl.ok || num_surfaces == 0) return;
    const SavedState saved = save_state();

    PUSH_GPU_SECTION("ISOSURFACE MESHES")
    md_gl_gbuffer_bind(&gbuffer);
    glDisable(GL_CULL_FACE);    // the inside of a surface too, seen where it is open or the near plane cuts it

    const md_float4x4_t& P = view.matrix.curr.proj;
    const bool flat = draw_flat(surfaces, num_surfaces, view.matrix.curr.view, P, gbuffer.height, false);
    const MeshProgram& m = flat ? gl.flat[Pass_Count] : gl.opaque;
    const md_float4x4_t inv_proj = md_float4x4_inverse(P);
    glUseProgram(m.program);
    const md_gl_camera_t camera = gl_camera(view);
    md_gl_gbuffer_set_uniforms(m.program, &camera);
    glUniform1i(m.tex_color_volume, 2);
    glUniform1i(m.tex_field, 3);
    glUniform1i(m.tex_field_colormap, 4);
    glUniformMatrix4fv(m.view, 1, GL_FALSE, view.matrix.curr.view.elem[0]);
    // Drawn with the depth of the G-buffer, which is reversed: z / w from 1 at the near plane to -1 at the far one
    md_float4x4_t reversed = P;
    for (int i = 0; i < 4; ++i) reversed.elem[i][2] = -P.elem[i][2];
    glUniformMatrix4fv(m.proj, 1, GL_FALSE, reversed.elem[0]);
    glUniformMatrix4fv(m.inv_proj, 1, GL_FALSE, inv_proj.elem[0]);
    glUniform2f(m.inv_res, 1.0f / (float)gbuffer.width, 1.0f / (float)gbuffer.height);
    glUniform1i(m.ortho, P.elem[3][3] == 1.0f ? 1 : 0);
    draw_surfaces(m, surfaces, num_surfaces, flat);
    POP_GPU_SECTION()

    restore_state(saved);
}

}  // namespace isomesh
