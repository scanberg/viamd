#include "raytrace.h"

#include <gfx/gl.h>
#include <gfx/gl_utils.h>
#include <gfx/profiler.h>
#include <gfx/view_param.h>

#include <core/md_common.h>
#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_os.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include <algorithm>
#include <future>
#include <vector>

#include <shaders.inl>

namespace raytrace {

static constexpr md_str_t v_shader_src_fs_triangle = MD_STR_LIT(R"(
#version 410 core
void main() {
    gl_Position = vec4(vec2(gl_VertexID & 1, gl_VertexID >> 1) * 4.0 - 1.0, 0.0, 1.0);
}
)");

// A texture over a buffer
struct Buffer {
    GLuint buf = 0;
    GLuint tex = 0;
};

// Render targets of the size of the G-buffer
struct Pair {
    GLuint light = 0;
    GLuint visibility = 0;
    GLuint fbo = 0;
};

static struct {
    bool   failed = false;
    GLuint vao = 0;
    GLuint trace = 0;
    GLuint mean = 0;
    GLuint fit = 0;
    GLuint resolve = 0;

    Buffer nodes, children, solids;

    int    width = 0, height = 0;
    Pair   sum;                 // Of the samples (RGBA32F)
    Pair   means;               // (RGBA16F, as the rest)
    Pair   guide;               // The first RGBA32F, as it has a depth
    Pair   result;

    uint64_t key = 0;           // Of what the samples are of
    int    samples = 0;         // Of each pixel
    int    part = 0;            // Those of parts [0, part) have more, which are not counted until all have
    int    parts = 1;
    int    part_samples = 1;
    uint64_t resolved = 0;      // What the result is of, and of how many samples
    int    resolved_samples = 0;
} gl;

// ### HIERARCHY ###

struct Box {
    float min[3] = {FLT_MAX, FLT_MAX, FLT_MAX};
    float max[3] = {-FLT_MAX, -FLT_MAX, -FLT_MAX};

    void add(const Box& b) {
        for (int k = 0; k < 3; ++k) {
            min[k] = MD_MIN(min[k], b.min[k]);
            max[k] = MD_MAX(max[k], b.max[k]);
        }
    }
    float half_area() const {
        const float x = max[0] - min[0], y = max[1] - min[1], z = max[2] - min[2];
        return x < 0.0f ? 0.0f : x * y + y * z + z * x;
    }
};

struct Item {
    Box      box;
    float    center[3];
    uint32_t solid;
};

struct Node {
    Box box[2];
    int child[2];       // A node, or a leaf: ~(first solid << 3 | count - 1)
};

static constexpr uint32_t LEAF_SIZE = 2;
static constexpr uint32_t LEAF_SIZE_MAX = 8;            // What the code of a leaf holds
static constexpr uint32_t THREAD_ITEMS = 20000;         // Half of a node with more is built on another thread
static constexpr int      THREAD_DEPTH = 4;

static int leaf_code(uint32_t first, uint32_t count) {
    return ~(int)(first << 3 | (count - 1));
}

// Of the items [first, first + count), whose box is given: appends its nodes and returns its code. By the surface area heuristic
// over bins (Wald 2007). A node comes before what is below it
static int build(std::vector<Node>& nodes, Item* items, uint32_t first, uint32_t count, const Box& box, int depth) {
    if (count <= LEAF_SIZE) return leaf_code(first, count);

    Box centers;
    for (uint32_t i = first; i < first + count; ++i) {
        for (int k = 0; k < 3; ++k) {
            centers.min[k] = MD_MIN(centers.min[k], items[i].center[k]);
            centers.max[k] = MD_MAX(centers.max[k], items[i].center[k]);
        }
    }

    constexpr int BINS = 16;
    auto bin_of = [&](const Item& item, int axis) {
        const float extent = centers.max[axis] - centers.min[axis];
        return MD_CLAMP((int)((item.center[axis] - centers.min[axis]) * ((float)BINS * 0.9999f / extent)), 0, BINS - 1);
    };

    float best = FLT_MAX;
    int   axis = -1, split = 0;
    for (int k = 0; k < 3; ++k) {
        if (centers.max[k] - centers.min[k] < 1.0e-6f) continue;
        Box      bin[BINS];
        uint32_t bin_count[BINS] = {};
        for (uint32_t i = first; i < first + count; ++i) {
            const int b = bin_of(items[i], k);
            bin[b].add(items[i].box);
            bin_count[b] += 1;
        }
        float    cost_above[BINS] = {};
        Box      above, below;
        uint32_t n = 0;
        for (int b = BINS - 1; b > 0; --b) {
            above.add(bin[b]);
            n += bin_count[b];
            cost_above[b] = above.half_area() * (float)n;
        }
        n = 0;
        for (int b = 0; b < BINS - 1; ++b) {
            below.add(bin[b]);
            n += bin_count[b];
            if (n == 0 || n == count) continue;
            const float cost = below.half_area() * (float)n + cost_above[b + 1];
            if (cost < best) {
                best = cost;
                axis = k;
                split = b;
            }
        }
    }

    uint32_t mid = first + count / 2;       // All centers in one place: any half
    if (axis >= 0) {
        if (count <= LEAF_SIZE_MAX && best + box.half_area() >= box.half_area() * (float)count) return leaf_code(first, count);
        mid = (uint32_t)(std::partition(items + first, items + first + count, [&](const Item& item) { return bin_of(item, axis) <= split; }) - items);
    }

    Node node;
    for (uint32_t i = first; i < first + count; ++i) node.box[i >= mid].add(items[i].box);
    const size_t self = nodes.size();
    nodes.push_back(node);

    const uint32_t count_0 = mid - first, count_1 = count - count_0;
    if (depth < THREAD_DEPTH && count > THREAD_ITEMS) {
        std::vector<Node> other;
        auto second = std::async(std::launch::async, [&] { return build(other, items, mid, count_1, node.box[1], depth + 1); });
        node.child[0] = build(nodes, items, first, count_0, node.box[0], depth + 1);
        node.child[1] = second.get();
        const int base = (int)nodes.size();
        for (Node& n : other) {
            for (int& c : n.child) c += c >= 0 ? base : 0;
        }
        node.child[1] += node.child[1] >= 0 ? base : 0;
        nodes.insert(nodes.end(), other.begin(), other.end());
    } else {
        node.child[0] = build(nodes, items, first, count_0, node.box[0], depth + 1);
        node.child[1] = build(nodes, items, mid, count_1, node.box[1], depth + 1);
    }
    nodes[self] = node;
    return (int)self;
}

// Whether every way through it ends: each node below its parent, each leaf within the solids. A shader in a loop hangs the GPU
static bool valid(const std::vector<Node>& nodes, size_t solid_count) {
    for (size_t i = 0; i < nodes.size(); ++i) {
        for (int c : nodes[i].child) {
            if (c >= 0) {
                if ((size_t)c <= i || (size_t)c >= nodes.size()) return false;
            } else {
                if ((size_t)(~c >> 3) + (size_t)(~c & 7) >= solid_count) return false;
            }
        }
    }
    return true;
}

// ### THE SCENE ###

static std::vector<md_gl_solid_t> scene_solids;
static SceneInfo scene;
static md_tick_t scene_time;
static bool scene_ready = false;

const SceneInfo& scene_info() {
    return scene;
}

void scene_begin() {
    scene_time = md_tick_now();
    scene_solids.clear();
    scene = {};
    scene_ready = false;
}

void scene_add(void*, const md_gl_solid_t* solids, size_t count) {
    scene_solids.insert(scene_solids.end(), solids, solids + count);
}

static size_t upload(Buffer* buffer, GLenum format, const void* data, size_t size) {
    if (!buffer->buf) {
        glGenBuffers(1, &buffer->buf);
        glGenTextures(1, &buffer->tex);
    }
    glBindBuffer(GL_TEXTURE_BUFFER, buffer->buf);
    glBufferData(GL_TEXTURE_BUFFER, (GLsizeiptr)size, data, GL_STATIC_DRAW);
    glBindTexture(GL_TEXTURE_BUFFER, buffer->tex);
    glTexBuffer(GL_TEXTURE_BUFFER, format, buffer->buf);
    glBindTexture(GL_TEXTURE_BUFFER, 0);
    glBindBuffer(GL_TEXTURE_BUFFER, 0);
    return size;
}

void scene_end() {
    // One far away stands for none, so that the shader has a node to begin at
    if (scene_solids.empty()) {
        scene_solids.push_back({.p0 = {1.0e8f, 1.0e8f, 1.0e8f}, .radius = 1.0f, .p1 = {1.0e8f, 1.0e8f, 1.0e8f}, .p2 = {1.0e8f, 1.0e8f, 1.0e8f}});
    }
    const size_t count = scene_solids.size();
    GLint texels_max = 0;
    glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &texels_max);
    if (count * 4 > (size_t)texels_max || count >= (1u << 28)) {
        MD_LOG_ERROR("Ray tracing: the scene has more than fits (%zu solids)", count);
        return;
    }

    std::vector<Item> items(count);
    Box all;
    for (size_t i = 0; i < count; ++i) {
        const md_gl_solid_t& s = scene_solids[i];
        Item& item = items[i];
        const float reach = fabsf(s.radius) + 1.0e-4f;
        for (int k = 0; k < 3; ++k) {
            // A sphere has its center for all three, a capsule its second point for the last
            const float lo = MD_MIN(s.p0[k], MD_MIN(s.p1[k], s.p2[k])), hi = MD_MAX(s.p0[k], MD_MAX(s.p1[k], s.p2[k]));
            item.box.min[k] = lo - reach;
            item.box.max[k] = hi + reach;
            item.center[k]  = 0.5f * (lo + hi);
        }
        item.solid = (uint32_t)i;
        all.add(item.box);
        (s.radius > 0.0f ? scene.spheres : s.radius < 0.0f ? scene.capsules : scene.triangles) += 1;
    }

    std::vector<Node> nodes;
    nodes.reserve(count);
    const int root = build(nodes, items.data(), 0, (uint32_t)count, all, 0);
    if (root < 0) {
        Node node;
        node.box[0]   = all;        // The second stays empty: no ray enters it
        node.child[0] = node.child[1] = root;
        nodes.push_back(node);
    }
    if (!valid(nodes, count)) {
        MD_LOG_ERROR("Ray tracing: the hierarchy is broken");
        MD_ASSERT(false);
        return;
    }

    std::vector<float> texels(nodes.size() * 16);
    std::vector<int>   children(nodes.size() * 2);
    for (size_t i = 0; i < nodes.size(); ++i) {
        for (int c = 0; c < 2; ++c) {
            memcpy(&texels[i * 16 + c * 8 + 0], nodes[i].box[c].min, sizeof(float) * 3);
            memcpy(&texels[i * 16 + c * 8 + 4], nodes[i].box[c].max, sizeof(float) * 3);
            children[i * 2 + c] = nodes[i].child[c];
        }
    }
    scene.bytes  = upload(&gl.nodes, GL_RGBA32F, texels.data(), texels.size() * sizeof(float));
    scene.bytes += upload(&gl.children, GL_RG32I, children.data(), children.size() * sizeof(int));

    // In the order of the leaves. The colors as numbers: their bits as a float may be none, which need not come through
    texels.resize(count * 12);
    for (size_t i = 0; i < count; ++i) {
        const md_gl_solid_t& s = scene_solids[items[i].solid];
        const float t[12] = {s.p0[0], s.p0[1], s.p0[2], s.radius,
                             s.p1[0], s.p1[1], s.p1[2], (float)(s.color0 & 0xFFFFFF),
                             s.p2[0], s.p2[1], s.p2[2], (float)(s.color1 & 0xFFFFFF)};
        memcpy(&texels[i * 12], t, sizeof(t));
    }
    scene.bytes += upload(&gl.solids, GL_RGBA32F, texels.data(), texels.size() * sizeof(float));

    scene.build_ms = (float)md_tick_to_milliseconds(md_tick_now() - scene_time);
    scene_solids.clear();
    scene_solids.shrink_to_fit();
    scene_ready = true;
    MD_LOG_DEBUG("Ray tracing: %zu spheres, %zu capsules, %zu triangles in %zu nodes (%.1f MB), %.1f ms", scene.spheres, scene.capsules, scene.triangles,
                 nodes.size(), (double)scene.bytes / (1024.0 * 1024.0), scene.build_ms);
}

// ### PROGRAMS AND TARGETS ###

static GLuint program_create(md_str_t frag, const char* defines, const char* name) {
    const GLuint shaders[2] = {
        gl::compile_shader_from_source(v_shader_src_fs_triangle, GL_VERTEX_SHADER),
        gl::compile_shader_from_source(frag, GL_FRAGMENT_SHADER, md_str_from_cstr(defines)),
    };
    GLuint program = 0;
    if (shaders[0] && shaders[1]) {
        program = glCreateProgram();
        if (!gl::attach_link_detach(program, shaders, 2)) {
            glDeleteProgram(program);
            program = 0;
        }
    }
    for (GLuint s : shaders) glDeleteShader(s);
    if (!program) MD_LOG_ERROR("Ray tracing: the %s program failed to build", name);
    return program;
}

static bool ensure_programs() {
    if (gl.failed) return false;
    if (gl.trace) return true;
    glGenVertexArrays(1, &gl.vao);
    const md_str_t trace  = {(const char*)raytrace_frag, raytrace_frag_size};
    const md_str_t filter = {(const char*)raytrace_filter_frag, raytrace_filter_frag_size};
    gl.trace   = program_create(trace, "", "trace");
    gl.mean    = program_create(filter, "#define PASS 0\n", "mean");
    gl.fit     = program_create(filter, "#define PASS 1\n", "fit");
    gl.resolve = program_create(filter, "#define PASS 2\n", "resolve");
    gl.failed  = !(gl.trace && gl.mean && gl.fit && gl.resolve);
    return !gl.failed;
}

static void texture_create(GLuint* tex, GLenum format, int width, int height) {
    glDeleteTextures(1, tex);
    glGenTextures(1, tex);
    glBindTexture(GL_TEXTURE_2D, *tex);
    glTexImage2D(GL_TEXTURE_2D, 0, (GLint)format, width, height, 0, GL_RGBA, GL_FLOAT, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glBindTexture(GL_TEXTURE_2D, 0);
}

static void pair_create(Pair* p, GLenum format, int width, int height, GLenum format_light = 0) {
    texture_create(&p->light, format_light ? format_light : format, width, height);
    texture_create(&p->visibility, format, width, height);
    if (!p->fbo) glGenFramebuffers(1, &p->fbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, p->fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, p->light, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, p->visibility, 0);
    static const GLenum buffers[2] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};
    glDrawBuffers(2, buffers);
}

static void ensure_targets(int width, int height) {
    if (gl.width == width && gl.height == height) return;
    gl.width  = width;
    gl.height = height;
    gl.key    = 0;
    gl.resolved = 0;
    pair_create(&gl.sum, GL_RGBA32F, width, height);
    pair_create(&gl.means, GL_RGBA16F, width, height);
    pair_create(&gl.guide, GL_RGBA16F, width, height, GL_RGBA32F);
    pair_create(&gl.result, GL_RGBA16F, width, height);
}

static void pair_free(Pair* p) {
    glDeleteTextures(1, &p->light);
    glDeleteTextures(1, &p->visibility);
    glDeleteFramebuffers(1, &p->fbo);
    *p = {};
}

void shutdown() {
    if (!gl.vao && !gl.nodes.buf) return;
    for (GLuint p : {gl.trace, gl.mean, gl.fit, gl.resolve}) glDeleteProgram(p);
    for (Buffer* b : {&gl.nodes, &gl.children, &gl.solids}) {
        glDeleteTextures(1, &b->tex);
        glDeleteBuffers(1, &b->buf);
    }
    for (Pair* p : {&gl.sum, &gl.means, &gl.guide, &gl.result}) pair_free(p);
    glDeleteVertexArrays(1, &gl.vao);
    gl = {};
    scene_ready = false;
}

// ### PASSES ###

// The program in use
struct Program {
    GLuint id;
    int    units = 0;

    explicit Program(GLuint p) : id(p) { glUseProgram(p); }
    GLint at(const char* name) const { return glGetUniformLocation(id, name); }
    void set(const char* name, int v)           const { glUniform1i(at(name), v); }
    void set(const char* name, float v)         const { glUniform1f(at(name), v); }
    void set(const char* name, float x, float y) const { glUniform2f(at(name), x, y); }
    void set(const char* name, md_float3_t v)   const { glUniform3f(at(name), v.x, v.y, v.z); }
    void set(const char* name, md_float4_t v)   const { glUniform4f(at(name), v.x, v.y, v.z, v.w); }
    void set(const char* name, const md_float4x4_t& m) const { glUniformMatrix4fv(at(name), 1, GL_FALSE, &m.elem[0][0]); }
    void set(const char* name, const md_float3x3_t& m) const { glUniformMatrix3fv(at(name), 1, GL_FALSE, &m.elem[0][0]); }
    void texture(const char* name, GLenum target, GLuint tex) {
        glUniform1i(at(name), units);
        glActiveTexture(GL_TEXTURE0 + units++);
        glBindTexture(target, tex);
    }
};

static void draw_into(const Pair& target) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, target.fbo);
    glDrawArrays(GL_TRIANGLES, 0, 3);
}

static md_float3_t direction_to_world(const md_float4x4_t& view_to_world, md_float3_t d) {
    return md_float3_normalize(md_float3_from_float4(md_float4x4_mul_float4(view_to_world, md_float4_from_float3(d, 0.0f))));
}

static void add_samples(const Desc& desc, const md_gl_lighting_t& light, float environment) {
    const auto& m = desc.view->matrix.curr;
    const md_float4x4_t view_to_world = md_float4x4_inverse(m.view);

    Program p(gl.trace);
    p.texture("u_depth",    GL_TEXTURE_2D, desc.gbuffer->depth);
    p.texture("u_normal",   GL_TEXTURE_2D, desc.gbuffer->normal);
    p.texture("u_nodes",    GL_TEXTURE_BUFFER, gl.nodes.tex);
    p.texture("u_children", GL_TEXTURE_BUFFER, gl.children.tex);
    p.texture("u_solids",   GL_TEXTURE_BUFFER, gl.solids.tex);
    p.set("u_clip_to_world", md_float4x4_mul(view_to_world, md_float4x4_inverse(m.proj)));
    p.set("u_view_to_world", md_float3x3_from_float4x4(view_to_world));
    p.set("u_eye", md_float3_from_float4(view_to_world.col[3]));
    p.set("u_up",  direction_to_world(view_to_world, md_float3_set(0.0f, 1.0f, 0.0f)));
    p.set("u_inv_size", 1.0f / (float)gl.width, 1.0f / (float)gl.height);
    p.set("u_light_dir", direction_to_world(view_to_world, light.light_dir));
    p.set("u_light_radius", desc.light_radius);
    p.set("u_light_irradiance", light.light_irradiance * MD_MAX(desc.shading.light, 0.0f));
    p.set("u_sky",    light.sky_radiance * environment);
    p.set("u_ground", light.ground_radiance * environment);
    p.set("u_linear_colors", desc.shading.colors == MD_GL_COLORS_LINEAR ? 1.0f : 0.0f);
    p.set("u_bounces", desc.bounces);
    p.set("u_samples", gl.part_samples);
    p.set("u_first_sample", gl.samples);
    p.set("u_parts", gl.parts);
    p.set("u_part", gl.part);

    glEnable(GL_BLEND);
    glBlendEquation(GL_FUNC_ADD);
    glBlendFunc(GL_ONE, GL_ONE);
    draw_into(gl.sum);
    glDisable(GL_BLEND);
}

// What the samples come to: their means, the noise taken out, and how much of them to use
static void resolve(const Desc& desc) {
    const md_float4x4_t& P = desc.view->matrix.curr.proj;
    const bool perspective = P.elem[2][3] != 0.0f;
    // View space from the pixel and the depth: x = ((2 px / w - 1) + P20) / P00 * -z, of an orthographic view (.. - P30) / P00
    const float ox = perspective ? P.elem[2][0] : -P.elem[3][0], oy = perspective ? P.elem[2][1] : -P.elem[3][1];
    const md_float4_t unproject = md_float4_set(2.0f / ((float)gl.width * P.elem[0][0]), 2.0f / ((float)gl.height * P.elem[1][1]), (ox - 1.0f) / P.elem[0][0], (oy - 1.0f) / P.elem[1][1]);
    // z of view space from that of the device: (P32 - d P33) / (d P23 - P22)
    const md_float4_t linearize = md_float4_set(-P.elem[3][3], P.elem[3][2], P.elem[2][3], -P.elem[2][2]);

    auto set_input = [&](Program& p, const Pair& from) {
        p.texture("u_light",      GL_TEXTURE_2D, from.light);
        p.texture("u_visibility", GL_TEXTURE_2D, from.visibility);
        p.texture("u_depth",      GL_TEXTURE_2D, desc.gbuffer->depth);
        p.texture("u_normal",     GL_TEXTURE_2D, desc.gbuffer->normal);
        p.set("u_linearize", linearize);
        p.set("u_unproject", unproject);
        p.set("u_perspective", perspective ? 1.0f : 0.0f);
    };
    // Screen space is off by about a tenth, more where things are thin
    constexpr float SCREEN_SPACE_ERROR = 0.12f;
    auto set_resolve = [&](const Program& p, bool on) {
        p.set("u_output", on ? 1 : 0);
        p.set("u_expected", desc.prior ? SCREEN_SPACE_ERROR * SCREEN_SPACE_ERROR : 0.0f);
        p.set("u_strength", desc.occlusion_power);
        p.set("u_shadows", desc.shadows ? 1.0f : 0.0f);
    };

    {
        Program p(gl.mean);
        set_input(p, gl.sum);
        p.set("u_even", 0.2f);
        draw_into(gl.means);
    }
    if (!desc.denoise) {
        Program p(gl.resolve);
        set_input(p, gl.means);
        set_resolve(p, true);
        draw_into(gl.result);
        return;
    }

    PUSH_GPU_SECTION("Denoise")
    {
        Program p(gl.fit);
        set_input(p, gl.means);
        set_resolve(p, false);
        p.set("u_guided", 0);
        p.set("u_radius", 2);
        draw_into(gl.guide);
    }
    {
        Program p(gl.fit);
        set_input(p, gl.means);
        set_resolve(p, true);
        p.texture("u_guide",          GL_TEXTURE_2D, gl.guide.light);
        p.texture("u_guide_variance", GL_TEXTURE_2D, gl.guide.visibility);
        p.set("u_guided", 1);
        p.set("u_radius", 6);
        p.set("u_guard", md_float3_set(3.0f, 3.0f, 2.0f));
        draw_into(gl.result);
    }
    POP_GPU_SECTION()
}

void restart() {
    gl.key = 0;
    gl.resolved = 0;
}

Light trace(const Desc& desc) {
    MD_ASSERT(desc.gbuffer && desc.view);
    const int width = desc.gbuffer->width, height = desc.gbuffer->height;
    if (!scene_ready || width <= 0 || height <= 0 || !ensure_programs()) return {.done = true};

    GLint fbo = 0, viewport[4] = {};
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &fbo);
    glGetIntegerv(GL_VIEWPORT, viewport);
    PUSH_GPU_SECTION("Ray tracing")
    ensure_targets(width, height);

    const md_gl_lighting_t light = md_gl_lighting(desc.shading.mode);
    const float environment = MD_MAX(desc.shading.environment, 0.0f);

    // What the samples are of
    const auto& m = desc.view->matrix.curr;
    uint64_t key = md_hash64(&m.view, sizeof(m.view), desc.scene_key);
    key = md_hash64(&m.proj_no_jitter, sizeof(m.proj_no_jitter), key);
    key = md_hash64(&light, sizeof(light), key);
    const float lit[4] = {environment, desc.shading.light, desc.light_radius, (float)desc.bounces};
    key = md_hash64(lit, sizeof(lit), key);
    key = key ? key : 1;

    glBindVertexArray(gl.vao);
    glViewport(0, 0, width, height);
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_CULL_FACE);
    glDisable(GL_BLEND);
    glColorMask(1, 1, 1, 1);

    if (key != gl.key) {
        gl.key = key;
        gl.samples = gl.part = gl.resolved_samples = 0;
        const float zero[4] = {};
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gl.sum.fbo);
        glClearBufferfv(GL_COLOR, 0, zero);
        glClearBufferfv(GL_COLOR, 1, zero);
    }

    if (gl.samples < desc.samples_max) {
        if (gl.part == 0) {
            gl.parts = MD_MAX(desc.parts, 1);
            gl.part_samples = MD_MAX(desc.samples, 1);
        }
        PUSH_GPU_SECTION("Trace")
        add_samples(desc, light, environment);
        POP_GPU_SECTION()
        if (++gl.part == gl.parts) {
            gl.part = 0;
            gl.samples += gl.part_samples;
        }
    }

    // Only between the parts are the sums of as many samples everywhere. The result stays until there are a fifth more samples than it is of, or all of them: filtering takes as long as a few
    // samples, and what so few add to many is not seen
    const float how[4] = {desc.denoise ? 1.0f : 0.0f, desc.prior ? 1.0f : 0.0f, desc.shadows ? 1.0f : 0.0f, desc.occlusion_power};
    const uint64_t of = md_hash64(how, sizeof(how), key);
    const bool done = gl.samples >= desc.samples_max;
    if (gl.part == 0 && (of != gl.resolved || (gl.samples > gl.resolved_samples && (done || gl.samples * 5 >= gl.resolved_samples * 6)))) {
        resolve(desc);
        gl.resolved = of;
        gl.resolved_samples = gl.samples;
    }

    for (int i = 5; i >= 0; --i) {
        glActiveTexture(GL_TEXTURE0 + i);
        glBindTexture(GL_TEXTURE_2D, 0);
        glBindTexture(GL_TEXTURE_BUFFER, 0);
    }
    glUseProgram(0);
    glBindVertexArray(0);
    glEnable(GL_DEPTH_TEST);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)fbo);
    glViewport(viewport[0], viewport[1], viewport[2], viewport[3]);
    POP_GPU_SECTION()

    return {
        .light      = gl.resolved_samples > 0 ? gl.result.light : 0,
        .visibility = gl.resolved_samples > 0 ? gl.result.visibility : 0,
        .samples    = gl.samples,
        .done       = done,
    };
}

}  // namespace raytrace
