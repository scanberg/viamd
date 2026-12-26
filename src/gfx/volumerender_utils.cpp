#include "volumerender_utils.h"

#include <gfx/gl.h>
#include <gfx/gl_utils.h>
#include <gfx/view_param.h>
#include <color_utils.h>

#include <md_gl_gbuffer.h>

#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_log.h>
#include <core/md_vec_math.h>

#include <implot.h>

#include <float.h>

#include <shaders.inl>

#include <gfx/profiler.h>

static constexpr md_str_t v_shader_src_fs_quad = MD_STR_LIT(
    R"(
#version 410 core

out vec2 tc;

uniform vec2 u_tc_scl = vec2(1,1);

void main() {
	uint idx = uint(gl_VertexID) % 3U;
	gl_Position = vec4(
		(float( idx     &1U)) * 4.0 - 1.0,
		(float((idx>>1U)&1U)) * 4.0 - 1.0,
		0, 1.0);
	tc = (gl_Position.xy * 0.5 + 0.5) * u_tc_scl;
}
)");

namespace volume {

static struct {
    GLuint vao = 0;     // empty: the full screen triangle comes from gl_VertexID
    GLuint ubo = 0;
    GLuint fbo = 0;
    GLuint ssbo = 0;

    struct {
        GLuint dvr = 0;
        GLuint tf_shown = 0;
        GLuint enlarge = 0;
        GLuint splat_color = 0;
    } program;

    struct {
        GLint tex_volume = -1;
        GLint tex_depth = -1;
        GLint tex_tf = -1;
        GLint tex_slices = -1;
        GLint tex_minmax = -1;
        GLint tex_tf_shown = -1;
        GLint block_size = -1;
        GLint scale = -1;
        GLint block_index = -1;
    } dvr_loc;

    GLuint tf_shown = 0;        // R32F, as wide as the transfer function: how many of its entries up to each have an opacity
    int    tf_shown_size = 0;
    GLuint half = 0;            // RGBA16F, what is drawn at half the resolution
    GLuint half_distance = 0;   // RG16F, how far away that is
    int    half_width = 0, half_height = 0;

    struct {
        int major = 0;
        int minor = 0;
    } version;
} gl;

// std140, mirrors DvrUniforms in dvr.frag
struct DvrUniformData {
    md_float4x4_t clip_to_model;
    md_float3_t clip_min;
    float  tf_min;
    md_float3_t clip_max;
    float  tf_inv_ext;
    md_float2_t inv_res;
    float  time;
    float  use_depth;
    md_float4_t planes[8];
    int    num_planes;
    float  linear_out;
    float  slice;
    float  edge_px;
    md_float4_t slice_opacity[2];
    md_float4_t slice_image[2];              // 1 where slice i is read from its image
    md_float4x4_t slice_rect_from_model[8];
    md_float4_t slice_edge[8];
    md_float4_t view_distance;
};
static_assert(sizeof(DvrUniformData) == 64 + 3 * 16 + 8 * 16 + 16 + 2 * 16 + 2 * 16 + 8 * 64 + 8 * 16 + 16, "DvrUniformData must match the std140 layout of DvrUniforms");

// -----------------------------------------------------------------------------
// Isosurfaces
// -----------------------------------------------------------------------------

static constexpr int   ISO_MAX_COUNT = 8;
// Optical densities are given per 1/150 world unit: the extinction per world unit inside a surface is
// tau * ISO_OPTICAL_SCALE. Kept from the previous raycaster so existing settings look the same.
static constexpr float ISO_OPTICAL_SCALE = 150.0f;

enum IsoVariant {
    IsoVariant_Uniform,
    IsoVariant_ColorVolume,
    IsoVariant_Field,
    IsoVariant_Count
};

static const char* iso_variant_defines[IsoVariant_Count] = {
    "",
    "#define USE_COLOR_VOLUME",
    "#define USE_FIELD",
};

// Each variant with and without normals of their own (texture.normal_volume, USE_NORMALS), over the scene and into the
// G-buffer (OPAQUE)
static constexpr int ISO_PROGRAM_COUNT = 4 * IsoVariant_Count;

static int iso_program_index(IsoVariant variant, bool normals, bool opaque) {
    return variant + (normals ? IsoVariant_Count : 0) + (opaque ? 2 * IsoVariant_Count : 0);
}

// How the rays find the surfaces: isosurface_fast.frag samples once per voxel, isosurface.frag intersects
// every cell exactly. Both read the same IsoUniforms.
enum IsoMode {
    IsoMode_Fast,
    IsoMode_Exact,
    IsoMode_Count
};

struct IsoProgram {
    GLuint program = 0;
    GLint  loc_iso_values = -1;
    GLint  loc_iso_colors = -1;
    GLint  loc_iso_tau = -1;
    GLint  loc_iso_count = -1;
    GLint  loc_tex_volume = -1;
    GLint  loc_tex_depth = -1;
    GLint  loc_tex_color_volume = -1;
    GLint  loc_tex_field = -1;
    GLint  loc_tex_field_colormap = -1;
    GLint  loc_tex_entry = -1;
    GLint  loc_tex_exit = -1;
    GLint  loc_tex_minmax = -1;
    GLint  loc_isoline_count = -1;
    GLint  loc_isoline_values = -1;
    GLint  loc_isoline_hover = -1;
    GLint  loc_isoline_hover_value = -1;
    GLint  loc_isoline_width = -1;
    GLint  loc_field_grad_scale = -1;
    GLint  loc_tex_normals = -1;
    GLint  loc_normal_to_view = -1;
    GLint  block_index = -1;
};

// std140, mirrors IsoUniforms in isosurface.glsl
struct IsoUniformData {
    md_float4x4_t clip_to_model;
    md_float4x4_t model_to_view;
    md_float4x4_t grad_offsets;

    md_float3_t clip_min;
    float  block_size;      // exact: voxels per block side of the block grid; fast: samples per voxel
    md_float3_t clip_max;
    float  use_depth;

    md_float3_t sky_radiance;
    float  roughness;
    md_float3_t dir_radiance;
    float  F0;
    md_float3_t light_dir;
    float  field_beg;

    md_float2_t inv_res;
    float  field_inv_ext;
    float  optical_scale;

    float  use_proxy;
    float  entry_from_near;
    float  use_blocks;
    float  pad;             // std140 starts a vec3 at a multiple of 16 bytes

    md_float3_t ground_radiance;
    float  basic;           // 1: the basic model (MD_GL_SHADING_BASIC)

    float  basic_ambient;
    float  basic_specular;
    float  linear_colors;   // 1: MD_GL_COLORS_LINEAR
    float  light_strength;
};
static_assert(sizeof(IsoUniformData) == 3 * 64 + 9 * 16, "IsoUniformData must match the std140 layout of IsoUniforms");

// Block min/max grids: what the isosurface rays skip empty space with. One per density volume, kept
// here keyed by the volume's texture and rebuilt when notify_data_changed() says its texels changed.
static constexpr int BLOCK_MIN_SIZE     = 8;    // voxels per block side, at least
static constexpr int BLOCK_MAX_PER_AXIS = 32;   // larger volumes get larger blocks: the proxy draws one box per block
static constexpr int BLOCK_CACHE_SIZE   = 64;

struct BlockGrid {
    GLuint   volume = 0;
    GLuint   minmax = 0;            // RG32F, one texel per block
    uint64_t version = 0;           // of the volume's texels
    uint64_t built_version = 0;     // the version minmax was built from
    int      dim[3] = {};           // of the volume when built
    int      block_dim[3] = {};
    int      block_size = 0;
    uint64_t last_used = 0;
    float    range_min = 0.0f;      // value_range: what minmax was read back as, for range_version
    float    range_max = 0.0f;
    uint64_t range_version = 0;
};

static struct {
    IsoProgram prog[IsoMode_Count][ISO_PROGRAM_COUNT];          // compiled on first use
    bool       prog_failed[IsoMode_Count][ISO_PROGRAM_COUNT];
    GLuint ubo = 0;
    GLuint fbo = 0;
    GLuint vao = 0;     // empty: full screen triangle and proxy boxes both come from gl_VertexID

    BlockGrid grid[BLOCK_CACHE_SIZE];
    uint64_t  use_counter = 0;
    uint64_t  version_counter = 0;  // versions are unique across volumes and evictions, so a (texture, version) pair never repeats

    struct {
        GLuint program = 0;
        GLint  loc_volume = -1;
        GLint  loc_layer = -1;
        GLint  loc_block_size = -1;
        GLuint fbo = 0;
    } minmax;

    struct {
        GLuint program = 0;
        GLint  loc_minmax = -1;
        GLint  loc_model_to_clip = -1;
        GLint  loc_block_dim = -1;
        GLint  loc_block_ext = -1;
        GLint  loc_clip_min = -1;
        GLint  loc_clip_max = -1;
        GLint  loc_iso_values = -1;
        GLint  loc_iso_tau = -1;
        GLint  loc_iso_count = -1;
        GLuint fbo = 0;
        GLuint tex_entry = 0;       // DEPTH_COMPONENT32F, nearest proxy depth
        GLuint tex_exit = 0;        // DEPTH_COMPONENT32F, farthest proxy depth
        int    width = 0;
        int    height = 0;
    } proxy;
} iso;

static bool iso_program_setup(IsoProgram* p, GLuint v_shader, md_str_t source, md_str_t defines) {
    GLuint f_shader = gl::compile_shader_from_source(source, GL_FRAGMENT_SHADER, defines);
    if (!f_shader) return false;
    if (!p->program) p->program = glCreateProgram();
    const GLuint shaders[] = {v_shader, f_shader};
    gl::attach_link_detach(p->program, shaders, (int)MD_COUNTOF(shaders));
    glDeleteShader(f_shader);

    const GLuint prog = p->program;
    p->loc_iso_values         = glGetUniformLocation(prog, "u_iso_values");
    p->loc_iso_colors         = glGetUniformLocation(prog, "u_iso_colors");
    p->loc_iso_tau            = glGetUniformLocation(prog, "u_iso_tau");
    p->loc_iso_count          = glGetUniformLocation(prog, "u_iso_count");
    p->loc_tex_volume         = glGetUniformLocation(prog, "u_tex_volume");
    p->loc_tex_depth          = glGetUniformLocation(prog, "u_tex_depth");
    p->loc_tex_color_volume   = glGetUniformLocation(prog, "u_tex_color_volume");
    p->loc_tex_field          = glGetUniformLocation(prog, "u_tex_field");
    p->loc_tex_field_colormap = glGetUniformLocation(prog, "u_tex_field_colormap");
    p->loc_tex_entry          = glGetUniformLocation(prog, "u_tex_entry");
    p->loc_tex_exit           = glGetUniformLocation(prog, "u_tex_exit");
    p->loc_tex_minmax         = glGetUniformLocation(prog, "u_tex_minmax");
    p->loc_isoline_count       = glGetUniformLocation(prog, "u_isoline_count");
    p->loc_isoline_values      = glGetUniformLocation(prog, "u_isoline_values");
    p->loc_isoline_hover       = glGetUniformLocation(prog, "u_isoline_hover");
    p->loc_isoline_hover_value = glGetUniformLocation(prog, "u_isoline_hover_value");
    p->loc_isoline_width       = glGetUniformLocation(prog, "u_isoline_width");
    p->loc_field_grad_scale    = glGetUniformLocation(prog, "u_field_grad_scale");
    p->loc_tex_normals         = glGetUniformLocation(prog, "u_tex_normals");
    p->loc_normal_to_view      = glGetUniformLocation(prog, "u_normal_to_view");
    p->block_index            = glGetUniformBlockIndex(prog, "IsoUniforms");
    return true;
}

static void iso_program_compile(int mode, int index, GLuint v_shader) {
    const md_str_t source = (mode == IsoMode_Exact) ? md_str_t{(const char*)isosurface_frag,      isosurface_frag_size}
                                                 : md_str_t{(const char*)isosurface_fast_frag, isosurface_fast_frag_size};
    const bool normals = (index / IsoVariant_Count) & 1;
    const bool opaque  = (index / IsoVariant_Count) & 2;
    md_temp_scope_t temp = md_temp_begin();
    md_allocator_i* alloc = md_temp_allocator(temp);
    const char*    variant = iso_variant_defines[index % IsoVariant_Count];
    const md_str_t output  = opaque ? md_gl_gbuffer_glsl() : md_str_t{};
    const md_str_t shared  = {(const char*)isosurface_glsl, isosurface_glsl_size - 1};      // without its terminating zero
    const md_str_t defines = md_alloc_printf(alloc, "%s\n%s\n%s\n" MD_STR_FMT "\n" MD_STR_FMT, variant, normals ? "#define USE_NORMALS" : "",
                                             opaque ? "#define OPAQUE" : "", MD_STR_ARG(output), MD_STR_ARG(shared));
    if (!iso_program_setup(&iso.prog[mode][index], v_shader, source, defines)) {
        MD_LOG_ERROR("Isosurface shader compilation failed (%s mode, \"%s\"%s%s), keeping the previous program", mode == IsoMode_Exact ? "exact" : "fast",
                     variant, normals ? ", normals" : "", opaque ? ", opaque" : "");
    }
    iso.prog_failed[mode][index] = iso.prog[mode][index].program == 0;
    md_temp_end(temp);
}

// The program of a mode and an iso_program_index, compiled the first time it is asked for; NULL if it does not compile
static const IsoProgram* iso_program_get(int mode, int index) {
    IsoProgram& p = iso.prog[mode][index];
    if (!p.program && !iso.prog_failed[mode][index]) {
        GLuint v_shader = gl::compile_shader_from_source(v_shader_src_fs_quad, GL_VERTEX_SHADER);
        if (v_shader) {
            iso_program_compile(mode, index, v_shader);
            glDeleteShader(v_shader);
        } else {
            iso.prog_failed[mode][index] = true;
        }
    }
    return p.program ? &p : NULL;
}

static void iso_initialize() {
    GLuint v_shader = gl::compile_shader_from_source(v_shader_src_fs_quad, GL_VERTEX_SHADER);
    if (!v_shader) {
        MD_LOG_ERROR("Isosurface vertex shader compilation failed");
        return;
    }
    // Programs already made are rebuilt (a reinitialize picks up shader changes); the others wait until used
    for (int m = 0; m < IsoMode_Count; ++m) {
        for (int v = 0; v < ISO_PROGRAM_COUNT; ++v) {
            iso.prog_failed[m][v] = false;
            if (iso.prog[m][v].program) {
                iso_program_compile(m, v, v_shader);
            }
        }
    }

    {
        GLuint f_shader = gl::compile_shader_from_source({(const char*)block_minmax_frag, block_minmax_frag_size}, GL_FRAGMENT_SHADER);
        if (f_shader) {
            if (!iso.minmax.program) iso.minmax.program = glCreateProgram();
            const GLuint shaders[] = {v_shader, f_shader};
            gl::attach_link_detach(iso.minmax.program, shaders, (int)MD_COUNTOF(shaders));
            glDeleteShader(f_shader);
            iso.minmax.loc_volume     = glGetUniformLocation(iso.minmax.program, "u_tex_volume");
            iso.minmax.loc_layer      = glGetUniformLocation(iso.minmax.program, "u_layer");
            iso.minmax.loc_block_size = glGetUniformLocation(iso.minmax.program, "u_block_size");
        } else {
            MD_LOG_ERROR("Block min/max shader compilation failed, isosurfaces will not skip empty space");
        }
    }
    glDeleteShader(v_shader);

    {
        GLuint v_proxy = gl::compile_shader_from_source({(const char*)block_proxy_vert, block_proxy_vert_size}, GL_VERTEX_SHADER);
        GLuint f_proxy = gl::compile_shader_from_source({(const char*)block_proxy_frag, block_proxy_frag_size}, GL_FRAGMENT_SHADER);
        if (v_proxy && f_proxy) {
            if (!iso.proxy.program) iso.proxy.program = glCreateProgram();
            const GLuint shaders[] = {v_proxy, f_proxy};
            gl::attach_link_detach(iso.proxy.program, shaders, (int)MD_COUNTOF(shaders));
            const GLuint prog = iso.proxy.program;
            iso.proxy.loc_minmax        = glGetUniformLocation(prog, "u_tex_minmax");
            iso.proxy.loc_model_to_clip = glGetUniformLocation(prog, "u_model_to_clip");
            iso.proxy.loc_block_dim     = glGetUniformLocation(prog, "u_block_dim");
            iso.proxy.loc_block_ext     = glGetUniformLocation(prog, "u_block_ext");
            iso.proxy.loc_clip_min      = glGetUniformLocation(prog, "u_clip_min");
            iso.proxy.loc_clip_max      = glGetUniformLocation(prog, "u_clip_max");
            iso.proxy.loc_iso_values    = glGetUniformLocation(prog, "u_iso_values");
            iso.proxy.loc_iso_tau       = glGetUniformLocation(prog, "u_iso_tau");
            iso.proxy.loc_iso_count     = glGetUniformLocation(prog, "u_iso_count");
        } else {
            MD_LOG_ERROR("Block proxy shader compilation failed, isosurfaces will not skip empty space");
        }
        if (v_proxy) glDeleteShader(v_proxy);
        if (f_proxy) glDeleteShader(f_proxy);
    }

    if (!iso.ubo) {
        glGenBuffers(1, &iso.ubo);
        glBindBuffer(GL_UNIFORM_BUFFER, iso.ubo);
        glBufferData(GL_UNIFORM_BUFFER, sizeof(IsoUniformData), 0, GL_DYNAMIC_DRAW);
        glBindBuffer(GL_UNIFORM_BUFFER, 0);
    }
    if (!iso.fbo) {
        glGenFramebuffers(1, &iso.fbo);
    }
    if (!iso.vao) {
        glGenVertexArrays(1, &iso.vao);
    }
    if (!iso.minmax.fbo) {
        glGenFramebuffers(1, &iso.minmax.fbo);
    }
    if (!iso.proxy.fbo) {
        glGenFramebuffers(1, &iso.proxy.fbo);
    }
}

static BlockGrid* block_grid_find(GLuint volume) {
    for (int i = 0; i < BLOCK_CACHE_SIZE; ++i) {
        if (iso.grid[i].volume == volume) return &iso.grid[i];
    }
    return NULL;
}

static BlockGrid* block_grid_acquire(GLuint volume) {
    if (BlockGrid* g = block_grid_find(volume)) {
        return g;
    }
    // A free slot, else the one used longest ago
    BlockGrid* slot = NULL;
    for (int i = 0; i < BLOCK_CACHE_SIZE; ++i) {
        if (!iso.grid[i].volume) {
            slot = &iso.grid[i];
            break;
        }
        if (!slot || iso.grid[i].last_used < slot->last_used) {
            slot = &iso.grid[i];
        }
    }
    const GLuint minmax = slot->minmax;     // the texture object is reused, its storage respecified on build
    *slot = BlockGrid{};
    slot->minmax    = minmax;
    slot->volume    = volume;
    slot->version   = ++iso.version_counter;
    slot->last_used = ++iso.use_counter;
    return slot;
}

// Of every announcement, which the version counter is not: it also counts the grids made as volumes are drawn
static uint64_t data_changes = 0;

void notify_data_changed(uint32_t volume_texture) {
    if (!volume_texture) return;
    block_grid_acquire(volume_texture)->version = ++iso.version_counter;
    ++data_changes;
}

uint64_t data_version(uint32_t volume_texture) {
    const BlockGrid* g = block_grid_find(volume_texture);
    return g ? g->version : 0;
}

uint64_t data_version_any() {
    return data_changes;
}

// The block grid of the volume, (re)built if its texels changed since. NULL when it cannot be made.
static const BlockGrid* block_grid_update(GLuint volume, const int dim[3]) {
    if (!iso.minmax.program || !iso.minmax.fbo) return NULL;

    BlockGrid* g = block_grid_acquire(volume);
    g->last_used = ++iso.use_counter;

    const bool same_dim = g->dim[0] == dim[0] && g->dim[1] == dim[1] && g->dim[2] == dim[2];
    if (g->minmax && same_dim && g->built_version == g->version) {
        return g;
    }

    int bs = BLOCK_MIN_SIZE;
    while (MD_DIV_UP(MD_MAX(dim[0], MD_MAX(dim[1], dim[2])), bs) > BLOCK_MAX_PER_AXIS) {
        bs *= 2;
    }
    const int bd[3] = { MD_DIV_UP(dim[0], bs), MD_DIV_UP(dim[1], bs), MD_DIV_UP(dim[2], bs) };

    if (!g->minmax) {
        glGenTextures(1, &g->minmax);
    }
    if (!same_dim || g->block_size != bs || g->built_version == 0) {
        glBindTexture(GL_TEXTURE_3D, g->minmax);
        glTexImage3D(GL_TEXTURE_3D, 0, GL_RG32F, bd[0], bd[1], bd[2], 0, GL_RG, GL_FLOAT, NULL);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_WRAP_R, GL_CLAMP_TO_EDGE);
        glBindTexture(GL_TEXTURE_3D, 0);
    }

    PUSH_GPU_SECTION("ISO BLOCK MIN/MAX")
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, iso.minmax.fbo);
    glViewport(0, 0, bd[0], bd[1]);
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_BLEND);
    glDisable(GL_CULL_FACE);
    glDisable(GL_SCISSOR_TEST);

    glUseProgram(iso.minmax.program);
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_3D, volume);
    glUniform1i(iso.minmax.loc_volume, 0);
    glUniform1i(iso.minmax.loc_block_size, bs);
    glBindVertexArray(iso.vao);

    bool complete = true;
    PUSH_GPU_SECTION("Block min/max");
    for (int z = 0; z < bd[2]; ++z) {
        glFramebufferTextureLayer(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, g->minmax, 0, z);
        if (z == 0) {
            glDrawBuffer(GL_COLOR_ATTACHMENT0);
            const GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
            if (status != GL_FRAMEBUFFER_COMPLETE) {
                MD_LOG_ERROR("Block min/max framebuffer is incomplete (0x%04X)", (unsigned int)status);
                complete = false;
                break;
            }
        }
        glUniform1i(iso.minmax.loc_layer, z);
        glDrawArrays(GL_TRIANGLES, 0, 3);
    }
    POP_GPU_SECTION();

    glFramebufferTextureLayer(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, 0, 0, 0);
    glBindVertexArray(0);
    glUseProgram(0);
    POP_GPU_SECTION()

    if (!complete) {
        return NULL;
    }

    md_memcpy(g->dim, dim, sizeof(g->dim));
    md_memcpy(g->block_dim, bd, sizeof(g->block_dim));
    g->block_size = bs;
    g->built_version = g->version;
    return g;
}

// Whether any corner of the clip box lies at or behind the near plane. Then rays start at the near plane
// rather than at the proxy's nearest depth, which cannot see the faces of a box around the camera.
static bool near_plane_cuts(const md_float4x4_t& model_to_clip, md_float3_t lo, md_float3_t hi) {
    for (int i = 0; i < 8; ++i) {
        const md_float4_t p = { (i & 1) ? hi.x : lo.x, (i & 2) ? hi.y : lo.y, (i & 4) ? hi.z : lo.z, 1.0f };
        const md_float4_t c = md_float4x4_mul_float4(model_to_clip, p);
        if (c.z <= -c.w) return true;
    }
    return false;
}

// Rasterizes the boxes of the blocks that can hold a surface into the entry (nearest) and exit (farthest)
// depth textures
static bool proxy_render(const BlockGrid& g, const md_float4x4_t& model_to_clip, md_float3_t clip_min, md_float3_t clip_max,
                         const float* values, const float* tau, int count, int width, int height) {
    if (!iso.proxy.program || !iso.proxy.fbo) return false;

    if (iso.proxy.width < width || iso.proxy.height < height) {
        iso.proxy.width  = MD_MAX(iso.proxy.width, width);
        iso.proxy.height = MD_MAX(iso.proxy.height, height);
        GLuint* texs[2] = { &iso.proxy.tex_entry, &iso.proxy.tex_exit };
        for (GLuint* t : texs) {
            if (!*t) glGenTextures(1, t);
            glBindTexture(GL_TEXTURE_2D, *t);
            glTexImage2D(GL_TEXTURE_2D, 0, GL_DEPTH_COMPONENT32F, iso.proxy.width, iso.proxy.height, 0, GL_DEPTH_COMPONENT, GL_FLOAT, NULL);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_COMPARE_MODE, GL_NONE);
        }
        glBindTexture(GL_TEXTURE_2D, 0);
    }

    const md_float3_t block_ext = {
        (float)g.block_size / (float)g.dim[0],
        (float)g.block_size / (float)g.dim[1],
        (float)g.block_size / (float)g.dim[2],
    };
    const int instances = g.block_dim[0] * g.block_dim[1] * g.block_dim[2];

    PUSH_GPU_SECTION("ISO PROXY ENTRY / EXIT")
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, iso.proxy.fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, iso.proxy.tex_entry, 0);
    glDrawBuffer(GL_NONE);
    const GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
    if (status != GL_FRAMEBUFFER_COMPLETE) {
        MD_LOG_ERROR("Isosurface proxy framebuffer is incomplete (0x%04X)", (unsigned int)status);
        POP_GPU_SECTION()
        return false;
    }

    glViewport(0, 0, width, height);
    glDisable(GL_SCISSOR_TEST);
    glDisable(GL_BLEND);
    glDisable(GL_CULL_FACE);    // both faces: the nearest and the farthest of every box count
    glEnable(GL_DEPTH_TEST);
    glDepthMask(GL_TRUE);
    // Boxes that reach past the far plane (or between the eye and the near plane) are not clipped there
    // but clamped to it, so the farthest depth is the far plane rather than a front face inside the box
    const GLboolean depth_clamp = glIsEnabled(GL_DEPTH_CLAMP);
    glEnable(GL_DEPTH_CLAMP);

    glUseProgram(iso.proxy.program);
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_3D, g.minmax);
    glUniform1i(iso.proxy.loc_minmax, 0);
    glUniformMatrix4fv(iso.proxy.loc_model_to_clip, 1, GL_FALSE, &model_to_clip.elem[0][0]);
    glUniform3i(iso.proxy.loc_block_dim, g.block_dim[0], g.block_dim[1], g.block_dim[2]);
    glUniform3fv(iso.proxy.loc_block_ext, 1, block_ext.elem);
    glUniform3fv(iso.proxy.loc_clip_min, 1, clip_min.elem);
    glUniform3fv(iso.proxy.loc_clip_max, 1, clip_max.elem);
    glUniform1fv(iso.proxy.loc_iso_values, count, values);
    glUniform1fv(iso.proxy.loc_iso_tau, count, tau);
    glUniform1i(iso.proxy.loc_iso_count, count);
    glBindVertexArray(iso.vao);

    PUSH_GPU_SECTION("Entry / exit");
    glClearDepth(1.0);
    glClear(GL_DEPTH_BUFFER_BIT);
    glDepthFunc(GL_LESS);
    glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 14, instances);

    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, iso.proxy.tex_exit, 0);
    glClearDepth(0.0);
    glClear(GL_DEPTH_BUFFER_BIT);
    glDepthFunc(GL_GREATER);
    glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 14, instances);
    POP_GPU_SECTION();

    glClearDepth(1.0);
    if (!depth_clamp) glDisable(GL_DEPTH_CLAMP);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, 0, 0);
    glBindVertexArray(0);
    glUseProgram(0);
    POP_GPU_SECTION()
    return true;
}

// The draw target and the state a pass changes, captured so the caller's are put back afterwards
struct SavedState {
    GLint fbo = 0;
    GLint viewport[4] = {};
    GLint draw_buffer[8] = {};
    GLint draw_buffer_count = 0;
    GLboolean depth_test = GL_FALSE;
    GLboolean blend = GL_FALSE;
    GLboolean cull_face = GL_FALSE;
    GLboolean scissor_test = GL_FALSE;
    GLboolean depth_mask = GL_TRUE;
    GLint depth_func = GL_LESS;
    GLint blend_src_rgb = GL_ONE;
    GLint blend_dst_rgb = GL_ZERO;
    GLint blend_src_alpha = GL_ONE;
    GLint blend_dst_alpha = GL_ZERO;
};

static SavedState save_state() {
    SavedState s = {};
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &s.fbo);
    glGetIntegerv(GL_VIEWPORT, s.viewport);
    for (int i = 0; i < 8; ++i) {
        glGetIntegerv(GL_DRAW_BUFFER0 + i, &s.draw_buffer[i]);
        if (s.draw_buffer[i] != GL_NONE) {
            s.draw_buffer_count = i + 1;
        }
    }
    s.depth_test = glIsEnabled(GL_DEPTH_TEST);
    s.blend      = glIsEnabled(GL_BLEND);
    s.cull_face  = glIsEnabled(GL_CULL_FACE);
    s.scissor_test = glIsEnabled(GL_SCISSOR_TEST);
    glGetBooleanv(GL_DEPTH_WRITEMASK, &s.depth_mask);
    glGetIntegerv(GL_DEPTH_FUNC, &s.depth_func);
    glGetIntegerv(GL_BLEND_SRC_RGB,   &s.blend_src_rgb);
    glGetIntegerv(GL_BLEND_DST_RGB,   &s.blend_dst_rgb);
    glGetIntegerv(GL_BLEND_SRC_ALPHA, &s.blend_src_alpha);
    glGetIntegerv(GL_BLEND_DST_ALPHA, &s.blend_dst_alpha);
    return s;
}

static void restore_state(const SavedState& s) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, s.fbo);
    glViewport(s.viewport[0], s.viewport[1], s.viewport[2], s.viewport[3]);
    // For the default framebuffer glDrawBuffers rejects the FRONT/BACK/LEFT/RIGHT tokens that
    // glDrawBuffer accepts and that GL_DRAW_BUFFER0 reports back, so it goes through glDrawBuffer there.
    if (s.fbo == 0) {
        glDrawBuffer(s.draw_buffer_count > 0 ? (GLenum)s.draw_buffer[0] : GL_NONE);
    } else if (s.draw_buffer_count > 0) {
        glDrawBuffers(s.draw_buffer_count, (const GLenum*)s.draw_buffer);
    } else {
        glDrawBuffer(GL_NONE);
    }
    if (s.depth_test) glEnable(GL_DEPTH_TEST); else glDisable(GL_DEPTH_TEST);
    if (s.blend)      glEnable(GL_BLEND);      else glDisable(GL_BLEND);
    if (s.cull_face)  glEnable(GL_CULL_FACE);  else glDisable(GL_CULL_FACE);
    if (s.scissor_test) glEnable(GL_SCISSOR_TEST); else glDisable(GL_SCISSOR_TEST);
    glDepthMask(s.depth_mask);
    glDepthFunc(s.depth_func);
    glBlendFuncSeparate(s.blend_src_rgb, s.blend_dst_rgb, s.blend_src_alpha, s.blend_dst_alpha);
}

// Binds desc's colour target, or keeps the caller's framebuffer when there is none
static bool bind_color_target(GLuint fbo, uint32_t color, uint32_t width, uint32_t height, bool clear, uint32_t distance = 0) {
    if (!color) return true;
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, color, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, distance, 0);
    static const GLenum buffers[] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};
    glDrawBuffers(distance ? 2 : 1, buffers);
    GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
    if (status != GL_FRAMEBUFFER_COMPLETE) {
        MD_LOG_ERROR("Volume render target framebuffer is incomplete (0x%04X)", (unsigned int)status);
        return false;
    }
    glViewport(0, 0, width, height);
    if (clear) {
        glClearColor(0, 0, 0, 0);
        glClear(GL_COLOR_BUFFER_BIT);
    }
    return true;
}

// Over desc's render target; into the G-buffer when there is one given (with its view)
static bool isosurfaces(const IsoRenderDesc& desc, const ViewParam* view, const md_gl_gbuffer_t* gbuffer) {
    const bool opaque = gbuffer != NULL;
    const int count = MD_CLAMP((int)desc.iso.count, 0, ISO_MAX_COUNT);
    if (!desc.texture.density_volume || (count > 0 && (!desc.iso.values || !desc.iso.colors)) || desc.render_target.width == 0 || desc.render_target.height == 0) {
        return false;
    }

    // A field takes the place of the colour volume: the two are alternatives, never both
    const bool use_field        = desc.iso.use_field && desc.texture.field_volume && desc.texture.field_colormap;
    const bool use_color_volume = !use_field && desc.iso.use_color_volume && desc.texture.color_volume;
    const bool use_normals      = desc.texture.normal_volume != 0;
    const int index = iso_program_index(use_field ? IsoVariant_Field : use_color_volume ? IsoVariant_ColorVolume : IsoVariant_Uniform, use_normals, opaque);
    int mode = desc.iso.exact ? IsoMode_Exact : IsoMode_Fast;
    const IsoProgram* pp = iso_program_get(mode, index);
    if (!pp) {
        // The other mode rather than nothing
        mode = (mode == IsoMode_Exact) ? IsoMode_Fast : IsoMode_Exact;
        pp = iso_program_get(mode, index);
    }

    int dim[3] = {};
    if (!pp || !gl::get_texture_dim(dim, desc.texture.density_volume) || dim[0] <= 0 || dim[1] <= 0 || dim[2] <= 0) {
        return false;
    }
    const IsoProgram& p = *pp;

    float  values[ISO_MAX_COUNT] = {};
    md_float4_t colors[ISO_MAX_COUNT] = {};
    float  tau[ISO_MAX_COUNT] = {};
    md_memcpy(values, desc.iso.values, count * sizeof(float));
    md_memcpy(colors, desc.iso.colors, count * sizeof(md_float4_t));
    if (desc.iso.optical_densities && !opaque) {
        md_memcpy(tau, desc.iso.optical_densities, count * sizeof(float));
    }

    const md_float4x4_t model_to_view = desc.matrix.view * desc.matrix.model;
    const md_float4x4_t view_to_model = md_float4x4_inverse(model_to_view);
    const md_float4x4_t model_to_clip = desc.matrix.proj * model_to_view;
    const md_float4x4_t clip_to_model = md_float4x4_inverse(model_to_clip);

    // One voxel, the smallest of the three axes, along each view axis: the gradient taken over those
    // offsets is the view space normal directly
    const md_float3_t voxel_ext = {
        md_float3_length(md_float3_from_float4(desc.matrix.model.col[0])) / (float)dim[0],
        md_float3_length(md_float3_from_float4(desc.matrix.model.col[1])) / (float)dim[1],
        md_float3_length(md_float3_from_float4(desc.matrix.model.col[2])) / (float)dim[2],
    };
    const float h = MD_MAX(1.0e-6f, MD_MIN(voxel_ext.x, MD_MIN(voxel_ext.y, voxel_ext.z)));

    const float n1 = 1.0f;
    const float n2 = desc.shading.ior;
    const float field_ext = desc.field.range_end - desc.field.range_beg;

    IsoUniformData data = {};
    data.clip_to_model     = clip_to_model;
    data.model_to_view     = model_to_view;
    data.grad_offsets      = view_to_model * md_float4x4_scale(h, h, h);
    data.clip_min          = desc.clip_volume.min;
    data.block_size        = 1.0f;
    data.clip_max          = desc.clip_volume.max;
    data.use_depth         = desc.render_target.depth && !opaque ? 1.0f : 0.0f;     // the G-buffer's by the depth test
    const md_gl_shading_t& look = desc.shading.look;
    const md_gl_lighting_t light = md_gl_lighting(look.mode);    // as the surfaces of the G-buffer
    data.sky_radiance      = light.sky_radiance * MD_MAX(look.environment, 0.0f);
    data.roughness         = desc.shading.roughness;
    data.dir_radiance      = light.light_irradiance;
    data.F0                = powf((n1 - n2) / (n1 + n2), 2.0f);
    data.light_dir         = light.light_dir;
    data.ground_radiance   = light.ground_radiance * MD_MAX(look.environment, 0.0f);
    data.field_beg         = desc.field.range_beg;
    data.inv_res           = {1.0f / (float)desc.render_target.width, 1.0f / (float)desc.render_target.height};
    data.field_inv_ext     = field_ext != 0.0f ? 1.0f / field_ext : 0.0f;
    data.optical_scale     = ISO_OPTICAL_SCALE;
    data.entry_from_near   = near_plane_cuts(model_to_clip, desc.clip_volume.min, desc.clip_volume.max) ? 1.0f : 0.0f;
    data.basic             = look.mode == MD_GL_SHADING_BASIC ? 1.0f : 0.0f;
    data.basic_ambient     = MD_CLAMP(look.ambient, 0.0f, 1.0f);
    data.basic_specular    = MD_MAX(look.specular, 0.0f);
    data.linear_colors     = look.colors == MD_GL_COLORS_LINEAR ? 1.0f : 0.0f;
    data.light_strength    = MD_MAX(look.light, 0.0f);

    const SavedState saved = save_state();

    PUSH_GPU_SECTION("ISOSURFACES")
    // Empty space: the blocks that can hold one of these surfaces, drawn as boxes for the span of every ray,
    // and walked by the raycaster to cross the others in one step
    bool use_proxy = false;
    const BlockGrid* grid = count > 0 ? block_grid_update(desc.texture.density_volume, dim) : NULL;
    if (grid) {
        use_proxy = proxy_render(*grid, model_to_clip, desc.clip_volume.min, desc.clip_volume.max, values, tau, count,
                                 (int)desc.render_target.width, (int)desc.render_target.height);
        data.block_size = (float)grid->block_size;
    }
    data.use_proxy  = use_proxy ? 1.0f : 0.0f;
    data.use_blocks = grid ? 1.0f : 0.0f;
    if (mode == IsoMode_Fast) {
        data.block_size = 1.0f;     // samples per voxel
    }

    bool bound = true;
    if (opaque) {
        md_gl_gbuffer_bind(gbuffer);
    } else if (!desc.render_target.color) {
        // The caller's framebuffer is the target when there is no colour texture
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, saved.fbo);
        glViewport(saved.viewport[0], saved.viewport[1], saved.viewport[2], saved.viewport[3]);
        if (saved.fbo == 0) {
            glDrawBuffer(saved.draw_buffer_count > 0 ? (GLenum)saved.draw_buffer[0] : GL_NONE);
        } else if (saved.draw_buffer_count > 0) {
            glDrawBuffers(saved.draw_buffer_count, (const GLenum*)saved.draw_buffer);
        }
    }

    if (!opaque) {
        bound = bind_color_target(iso.fbo, desc.render_target.color, desc.render_target.width, desc.render_target.height, desc.render_target.clear_color);
    }
    if (bound && count > 0) {
        glBindBuffer(GL_UNIFORM_BUFFER, iso.ubo);
        glBufferSubData(GL_UNIFORM_BUFFER, 0, sizeof(IsoUniformData), &data);
        glBindBuffer(GL_UNIFORM_BUFFER, 0);
        glBindBufferBase(GL_UNIFORM_BUFFER, 0, iso.ubo);

        glActiveTexture(GL_TEXTURE0);
        glBindTexture(GL_TEXTURE_3D, desc.texture.density_volume);
        glActiveTexture(GL_TEXTURE1);
        glBindTexture(GL_TEXTURE_2D, opaque ? 0 : desc.render_target.depth);
        if (use_color_volume) {
            glActiveTexture(GL_TEXTURE2);
            glBindTexture(GL_TEXTURE_3D, desc.texture.color_volume);
        }
        if (use_field) {
            glActiveTexture(GL_TEXTURE3);
            glBindTexture(GL_TEXTURE_3D, desc.texture.field_volume);
            glActiveTexture(GL_TEXTURE4);
            glBindTexture(GL_TEXTURE_2D, desc.texture.field_colormap);
        }
        glActiveTexture(GL_TEXTURE5);
        glBindTexture(GL_TEXTURE_2D, use_proxy ? iso.proxy.tex_entry : 0);
        glActiveTexture(GL_TEXTURE6);
        glBindTexture(GL_TEXTURE_2D, use_proxy ? iso.proxy.tex_exit : 0);
        glActiveTexture(GL_TEXTURE7);
        glBindTexture(GL_TEXTURE_3D, grid ? grid->minmax : 0);
        if (use_normals) {
            glActiveTexture(GL_TEXTURE8);
            glBindTexture(GL_TEXTURE_3D, desc.texture.normal_volume);
        }
        glActiveTexture(GL_TEXTURE0);

        glUseProgram(p.program);
        glUniformBlockBinding(p.program, p.block_index, 0);
        glUniform1i(p.loc_tex_volume, 0);
        glUniform1i(p.loc_tex_depth, 1);
        if (p.loc_tex_color_volume != -1)   glUniform1i(p.loc_tex_color_volume, 2);
        if (p.loc_tex_field != -1)          glUniform1i(p.loc_tex_field, 3);
        if (p.loc_tex_field_colormap != -1) glUniform1i(p.loc_tex_field_colormap, 4);
        glUniform1i(p.loc_tex_entry, 5);
        glUniform1i(p.loc_tex_exit,  6);
        glUniform1i(p.loc_tex_minmax, 7);
        if (p.loc_tex_normals != -1) {
            // the normals are directions in the space model maps to: to view space by the inverse transpose of view
            const md_float4x4_t n = md_float4x4_transpose(md_float4x4_inverse(desc.matrix.view));
            const float m3[9] = { n.elem[0][0], n.elem[0][1], n.elem[0][2], n.elem[1][0], n.elem[1][1], n.elem[1][2], n.elem[2][0], n.elem[2][1], n.elem[2][2] };
            glUniform1i(p.loc_tex_normals, 8);
            glUniformMatrix3fv(p.loc_normal_to_view, 1, GL_FALSE, m3);
        }
        glUniform1fv(p.loc_iso_values, count, values);
        glUniform4fv(p.loc_iso_colors, count, (const float*)colors);
        glUniform1fv(p.loc_iso_tau,    count, tau);
        glUniform1i (p.loc_iso_count,  count);
        if (p.loc_isoline_count != -1) {
            // Only the field variant has them; the field's gradient is taken over the normals' offsets, h apart
            const bool lines = use_field && isolines_active(desc.isolines);
            const GLint line_count = lines ? (GLint)MD_MIN(desc.isolines.count, (uint32_t)ISOLINES_MAX) : 0;
            glUniform1i(p.loc_isoline_count, line_count);
            if (line_count > 0) glUniform1fv(p.loc_isoline_values, line_count, desc.isolines.values);
            glUniform1i(p.loc_isoline_hover, lines && desc.isolines.hover ? 1 : 0);
            glUniform1f(p.loc_isoline_hover_value, desc.isolines.hover_value);
            glUniform1f(p.loc_isoline_width, MD_MAX(desc.isolines.width, 0.0f));
            glUniform1f(p.loc_field_grad_scale, 0.5f / h);
        }

        glDisable(GL_CULL_FACE);
        glDisable(GL_SCISSOR_TEST);
        if (opaque) {
            const md_gl_camera_t camera = gl_camera(*view);
            md_gl_gbuffer_set_uniforms(p.program, &camera);
        } else {
            // Premultiplied radiance over whatever is in the target
            glDisable(GL_DEPTH_TEST);
            glDepthMask(GL_FALSE);
            glEnable(GL_BLEND);
            glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
        }

        glBindVertexArray(iso.vao);
        PUSH_GPU_SECTION("Raycast");
        glDrawArrays(GL_TRIANGLES, 0, 3);
        POP_GPU_SECTION();
        glBindVertexArray(0);
        glUseProgram(0);

        // The proxy depths are rendered into again by the next call: not left bound for sampling
        glActiveTexture(GL_TEXTURE5);
        glBindTexture(GL_TEXTURE_2D, 0);
        glActiveTexture(GL_TEXTURE6);
        glBindTexture(GL_TEXTURE_2D, 0);
        glActiveTexture(GL_TEXTURE7);
        glBindTexture(GL_TEXTURE_3D, 0);
        if (use_normals) {
            glActiveTexture(GL_TEXTURE8);
            glBindTexture(GL_TEXTURE_3D, 0);
        }
        glActiveTexture(GL_TEXTURE0);
    }
    POP_GPU_SECTION()

    restore_state(saved);
    return bound;
}

bool render_isosurfaces(const IsoRenderDesc& desc) {
    return isosurfaces(desc, NULL, NULL);
}

bool draw_isosurfaces_opaque(const IsoRenderDesc& desc, const ViewParam& view, const md_gl_gbuffer_t& gbuffer) {
    return isosurfaces(desc, &view, &gbuffer);
}

static const char* tf_shown_frag = R"(#version 410 core
uniform sampler2D u_tex_tf;
layout(location = 0) out float out_count;
void main() {
    float count = 0.0;
    for (int i = 0; i <= int(gl_FragCoord.x); ++i) count += texelFetch(u_tex_tf, ivec2(i, 0), 0).a > 0.0 ? 1.0 : 0.0;
    out_count = count;
}
)";

// Of the four about a pixel, those that are of about its depth (dvr.frag: which pixel each is of)
static const char* enlarge_frag = R"(#version 410 core
uniform sampler2D u_tex_half;
uniform sampler2D u_tex_half_distance;
uniform sampler2D u_tex_depth;
uniform vec4 u_proj_zw;     // (P22, P32, P23, P33)
layout(location = 0) out vec4 out_color;
layout(location = 1) out vec4 out_distance;

float distance_of(float depth) {
    float z = depth * 2.0 - 1.0;
    return abs((u_proj_zw.w * z - u_proj_zw.y) / (u_proj_zw.x - u_proj_zw.z * z));
}

void main() {
    ivec2 px = ivec2(gl_FragCoord.xy), last = textureSize(u_tex_half, 0) - 1, last_px = textureSize(u_tex_depth, 0) - 1;
    float z  = distance_of(texelFetch(u_tex_depth, px, 0).r);
    vec2  at = gl_FragCoord.xy * 0.5 - 0.5, f = fract(at);
    ivec2 base = ivec2(floor(at));
    vec4  sum = vec4(0.0);
    vec2  sum_distance = vec2(0.0);
    float weights = 0.0;
    for (int i = 0; i < 4; ++i) {
        ivec2 o = ivec2(i & 1, i >> 1), p = clamp(base + o, ivec2(0), last), q = min(p * 2 + ((p.x + p.y) & 1), last_px);
        float w = (o.x == 1 ? f.x : 1.0 - f.x) * (o.y == 1 ? f.y : 1.0 - f.y);
        w /= 1.0e-3 + abs(distance_of(texelFetch(u_tex_depth, q, 0).r) - z) / z;
        sum     += w * texelFetch(u_tex_half, p, 0);
        sum_distance += w * texelFetch(u_tex_half_distance, p, 0).rg;
        weights += w;
    }
    out_color    = sum / weights;
    out_distance = vec4(sum_distance / weights, 0.0, out_color.a);
}
)";

void initialize() {
    iso_initialize();

    glGetIntegerv(GL_MAJOR_VERSION, (GLint*)&gl.version.major);
    glGetIntegerv(GL_MINOR_VERSION, (GLint*)&gl.version.minor);

    {
        GLuint v_shader = gl::compile_shader_from_source(v_shader_src_fs_quad, GL_VERTEX_SHADER);
        GLuint f_shader = gl::compile_shader_from_source({(const char*)dvr_frag, dvr_frag_size}, GL_FRAGMENT_SHADER);
        if (v_shader && f_shader) {
            if (!gl.program.dvr) gl.program.dvr = glCreateProgram();
            const GLuint shaders[] = {v_shader, f_shader};
            gl::attach_link_detach(gl.program.dvr, shaders, (int)MD_COUNTOF(shaders));
            gl.dvr_loc.tex_volume  = glGetUniformLocation(gl.program.dvr, "u_tex_volume");
            gl.dvr_loc.tex_depth   = glGetUniformLocation(gl.program.dvr, "u_tex_depth");
            gl.dvr_loc.tex_tf      = glGetUniformLocation(gl.program.dvr, "u_tex_tf");
            gl.dvr_loc.tex_slices  = glGetUniformLocation(gl.program.dvr, "u_tex_slices[0]");
            gl.dvr_loc.tex_minmax   = glGetUniformLocation(gl.program.dvr, "u_tex_minmax");
            gl.dvr_loc.tex_tf_shown = glGetUniformLocation(gl.program.dvr, "u_tex_tf_shown");
            gl.dvr_loc.block_size   = glGetUniformLocation(gl.program.dvr, "u_block_size");
            gl.dvr_loc.scale        = glGetUniformLocation(gl.program.dvr, "u_scale");
            gl.dvr_loc.block_index = glGetUniformBlockIndex(gl.program.dvr, "DvrUniforms");
        } else {
            MD_LOG_ERROR("DVR shader compilation failed, the DVR program will not be updated");
        }
        struct { GLuint* program; const char* source; } others[] = {{&gl.program.tf_shown, tf_shown_frag}, {&gl.program.enlarge, enlarge_frag}};
        for (auto [program, source] : others) {
            const GLuint shader = gl::compile_shader_from_source({source, strlen(source)}, GL_FRAGMENT_SHADER);
            if (v_shader && shader) {
                if (!*program) *program = glCreateProgram();
                const GLuint shaders[] = {v_shader, shader};
                gl::attach_link_detach(*program, shaders, (int)MD_COUNTOF(shaders));
            }
            if (shader) glDeleteShader(shader);
        }
        if (v_shader) glDeleteShader(v_shader);
        if (f_shader) glDeleteShader(f_shader);
    }

    if (gl.version.major > 4 || (gl.version.major == 4 && gl.version.minor >= 3)) {
        GLuint c_shader_splat_color = gl::compile_shader_from_source({ (const char*)splat_color_comp, splat_color_comp_size }, GL_COMPUTE_SHADER);
        if (c_shader_splat_color) {
            if (!gl.program.splat_color) gl.program.splat_color = glCreateProgram();
            gl::attach_link_detach(gl.program.splat_color, &c_shader_splat_color, 1);
            glDeleteShader(c_shader_splat_color);
        } else {
            MD_LOG_ERROR("shader compilation failed, shader program for splat color computation will not be updated");
        }
    }

    if (!gl.vao) {
        glGenVertexArrays(1, &gl.vao);
    }

    if (!gl.ubo) {
        glGenBuffers(1, &gl.ubo);
        glBindBuffer(GL_UNIFORM_BUFFER, gl.ubo);
        glBufferData(GL_UNIFORM_BUFFER, sizeof(DvrUniformData), 0, GL_DYNAMIC_DRAW);
        glBindBuffer(GL_UNIFORM_BUFFER, 0);
    }

    if (!gl.fbo) {
        glGenFramebuffers(1, &gl.fbo);
    }

    if (!gl.ssbo) {
        glGenBuffers(1, &gl.ssbo);
    }
}

void shutdown() {}

md_float4x4_t compute_model_to_world_matrix(md_float3_t min_world_aabb, md_float3_t max_world_aabb) {
    md_float3_t ext = max_world_aabb - min_world_aabb;
    md_float3_t off = min_world_aabb;
    return {
            ext.x, 0, 0, 0,
            0, ext.y, 0, 0,
            0, 0, ext.z, 0,
            off.x, off.y, off.z, 1,
        };
}

md_float4x4_t compute_world_to_model_matrix(md_float3_t min_world_aabb, md_float3_t max_world_aabb) {
    md_float3_t ext = max_world_aabb - min_world_aabb;
    md_float3_t off = min_world_aabb;
    return {
            1.0f / ext.x, 0, 0, 0,
            0, 1.0f / ext.y, 0, 0,
            0, 0, 1.0f / ext.z, 0,
            -off.x, -off.y, -off.z, 1,
        };
}

md_float4x4_t compute_model_to_texture_matrix(int dim_x, int dim_y, int dim_z) {
    (void)dim_x;
    (void)dim_y;
    (void)dim_z;
    return md_float4x4_ident();
}

md_float4x4_t compute_texture_to_model_matrix(int dim_x, int dim_y, int dim_z) {
    (void)dim_x;
    (void)dim_y;
    (void)dim_z;
    return md_float4x4_ident();
}

void compute_transfer_function_texture_simple(uint32_t* tex, int colormap, float alpha_scale, int res) {
    MD_ASSERT(tex);
    if (res <= 0) {
        MD_LOG_ERROR("Bad input resolution");
        return;
    }

    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    size_t bytes = sizeof(uint32_t) * res;
    uint32_t* pixel_data = (uint32_t*)md_temp_alloc(temp, bytes);

    // Update colormap texture
    for (int i = 0; i < res; ++i) {
        float t = MD_CLAMP((float)i / (float)(res - 1), 0.0f, 1.0f);
        ImVec4 col = ImPlot::SampleColormap(t, colormap);

        col.w = MD_MIN(160 * t*t, 0.341176f) * alpha_scale;
        col.w = MD_CLAMP(col.w, 0.0f, 1.0f);

        pixel_data[i] = ImGui::ColorConvertFloat4ToU32(col);
    }

    gl::init_texture_2D(tex, res, 1, GL_RGBA8);
    gl::set_texture_2D_data(*tex, 0, pixel_data, GL_RGBA8);

}

void compute_transfer_function_texture(uint32_t* tex, int colormap, ramp_type_t type, float ramp_scale, float ramp_period, int res) {
    MD_ASSERT(tex);
    if (res <= 0) {
        MD_LOG_ERROR("Bad input resolution");
        return;
    }

    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    size_t bytes = sizeof(uint32_t) * res;
    uint32_t* pixel_data = (uint32_t*)md_temp_alloc(temp, bytes);

    const float s = ramp_scale;
    const float p = ramp_period;

    // Update colormap texture
    for (int i = 0; i < res; ++i) {
        float t = (float)i / (float)(res - 1);
        ImVec4 col = ImPlot::SampleColormap(t, colormap);

        // Remap linear t which has a profile of '/' to '\/' to put the alpha ramp in the center (0.5)
        // y(x) = abs((1.0 - c) * (c - x)) Paste this into a grapher and you will see!alpha_origin;
        switch (type) {
        case RAMP_TYPE_SAWTOOTH:
            t = s * fmodf(t, p);
            break;
        case RAMP_TYPE_TRIANGLE:
            t = s * (2.0f/p) * fabsf(fmodf(t-p*0.5f,p)-p*0.5f);
            break;
        default:
            break;
        }

        t = MD_CLAMP(t, 0.0f, 1.0f);
        col.w = t;

        pixel_data[i] = ImGui::ColorConvertFloat4ToU32(col);
    }

    gl::init_texture_2D(tex, res, 1, GL_RGBA8);
    gl::set_texture_2D_data(*tex, 0, pixel_data, GL_RGBA8);

}

static void splat_point_color_volume_GPU(uint32_t vol_texture, const int volume_dim[3], const float index_to_world[4][4], const md_float4_t* point_xyzw, const uint32_t* point_color, size_t point_count, float power) {
    PUSH_GPU_SECTION("SPLAT COLOR VOLUME")
    glUseProgram(gl.program.splat_color);

    glUniformMatrix4fv(glGetUniformLocation(gl.program.splat_color, "u_voxel_to_world"), 1, GL_FALSE, (const float*)index_to_world);
    glUniform3iv(glGetUniformLocation(gl.program.splat_color, "u_volume_dim"), 1, volume_dim);
    glUniform1i (glGetUniformLocation(gl.program.splat_color, "u_num_points"), (int)point_count);
    glUniform1f (glGetUniformLocation(gl.program.splat_color, "u_power"), power);

    size_t point_xyzw_offset    = 0;
    size_t point_xyzw_size      = MD_ALIGN_TO(sizeof(md_float4_t) * point_count, 256);
    size_t point_color_offset   = point_xyzw_offset + point_xyzw_size;
    size_t point_color_size     = MD_ALIGN_TO(sizeof(uint32_t) * point_count, 256);
    size_t total_buffer_size    = MD_ALIGN_TO(point_xyzw_size + point_color_size, 256);

    glBindBuffer(GL_SHADER_STORAGE_BUFFER, gl.ssbo);
    glBufferData(GL_SHADER_STORAGE_BUFFER, total_buffer_size , NULL, GL_DYNAMIC_DRAW);

    glBufferSubData(GL_SHADER_STORAGE_BUFFER, point_xyzw_offset,  sizeof(md_float4_t)   * point_count, point_xyzw);
    glBufferSubData(GL_SHADER_STORAGE_BUFFER, point_color_offset, sizeof(uint32_t) * point_count, point_color);

    // Bind two contiguous vec4 arrays as separate shader storage buffer bindings for position/radius and color
    glBindBufferRange(GL_SHADER_STORAGE_BUFFER, 0, gl.ssbo, point_xyzw_offset,  point_xyzw_size);  // point_xyzw
    glBindBufferRange(GL_SHADER_STORAGE_BUFFER, 1, gl.ssbo, point_color_offset, point_color_size); // point_color
    glBindImageTexture(0, vol_texture, 0, GL_TRUE, 0, GL_WRITE_ONLY, GL_RGBA8);

    const int num_wg[3] = {
        MD_DIV_UP((int)volume_dim[0], 8),
        MD_DIV_UP((int)volume_dim[1], 8),
        MD_DIV_UP((int)volume_dim[2], 8),
    };

    glDispatchCompute(num_wg[0], num_wg[1], num_wg[2]);
    glMemoryBarrier(GL_TEXTURE_FETCH_BARRIER_BIT | GL_SHADER_IMAGE_ACCESS_BARRIER_BIT);
    glBindBuffer(GL_SHADER_STORAGE_BUFFER, 0);
    POP_GPU_SECTION()
}

// The CPU twin of splat_color.comp (used where there are no compute shaders, GL < 4.3): normalised
// Gaussian weights evaluated relative to the largest one, over the points that can matter in each 8^3
// block of voxels.
static void splat_point_color_volume_CPU(uint32_t vol_texture, const int volume_dim[3], const float index_to_world[4][4], const md_float4_t* point_xyzw, const uint32_t* point_color, size_t point_count, float power) {
    const int dim_x = volume_dim[0];
    const int dim_y = volume_dim[1];
    const int dim_z = volume_dim[2];
    if (dim_x <= 0 || dim_y <= 0 || dim_z <= 0 || point_count == 0) return;

    static constexpr int   BLOCK  = 8;
    static constexpr float CUTOFF = 20.0f;  // a point weighing less than exp(-CUTOFF) of the best one is left out

    md_temp_scope_t temp_scope = md_temp_begin();
    MD_DEFER { md_temp_end(temp_scope); };

    uint32_t* result = (uint32_t*)md_temp_alloc(temp_scope, sizeof(uint32_t) * (size_t)dim_x * dim_y * dim_z);
    md_float4_t*   points = (md_float4_t*)  md_temp_alloc(temp_scope, sizeof(md_float4_t) * point_count);    // xyz, power / (2 sigma^2)
    md_float4_t*   colors = (md_float4_t*)  md_temp_alloc(temp_scope, sizeof(md_float4_t) * point_count);
    uint32_t* cand   = (uint32_t*)md_temp_alloc(temp_scope, sizeof(uint32_t) * point_count);
    if (!result || !points || !colors || !cand) return;

    for (size_t i = 0; i < point_count; ++i) {
        const float sigma = MD_MAX(point_xyzw[i].w, 0.1f);
        points[i] = md_float4_set(point_xyzw[i].x, point_xyzw[i].y, point_xyzw[i].z, power / (2.0f * sigma * sigma));
        colors[i] = convert_color(point_color[i]);
    }

    const md_float4x4_t M = md_float4x4_load((const float*)index_to_world);

    for (int bz = 0; bz < dim_z; bz += BLOCK) {
        for (int by = 0; by < dim_y; by += BLOCK) {
            for (int bx = 0; bx < dim_x; bx += BLOCK) {
                const int lo[3] = { bx, by, bz };
                const int hi[3] = { MD_MIN(bx + BLOCK, dim_x) - 1, MD_MIN(by + BLOCK, dim_y) - 1, MD_MIN(bz + BLOCK, dim_z) - 1 };

                // World space bounds of the voxel centres of the block (the volume may be rotated)
                md_float3_t bmin = md_float3_set( FLT_MAX,  FLT_MAX,  FLT_MAX);
                md_float3_t bmax = md_float3_set(-FLT_MAX, -FLT_MAX, -FLT_MAX);
                for (int c = 0; c < 8; ++c) {
                    const md_float4_t idx = { (float)((c & 1) ? hi[0] : lo[0]), (float)((c & 2) ? hi[1] : lo[1]), (float)((c & 4) ? hi[2] : lo[2]), 1.0f };
                    const md_float3_t p = md_float3_from_float4(md_float4x4_mul_float4(M, idx));
                    bmin = md_float3_min(bmin, p);
                    bmax = md_float3_max(bmax, p);
                }

                // The best exponent some point is guaranteed everywhere in the block, then the points that can matter
                float e_best = -FLT_MAX;
                for (size_t i = 0; i < point_count; ++i) {
                    const md_float3_t p   = md_float3_from_float4(points[i]);
                    const md_float3_t far = md_float3_max(md_float3_abs(md_float3_sub(p, bmin)), md_float3_abs(md_float3_sub(p, bmax)));
                    e_best = MD_MAX(e_best, -md_float3_dot(far, far) * points[i].w);
                }
                uint32_t num_cand = 0;
                for (size_t i = 0; i < point_count; ++i) {
                    const md_float3_t p    = md_float3_from_float4(points[i]);
                    const md_float3_t near = md_float3_sub(p, md_float3_clamp(p, bmin, bmax));
                    if (-md_float3_dot(near, near) * points[i].w >= e_best - CUTOFF) {
                        cand[num_cand++] = (uint32_t)i;
                    }
                }

                for (int z = lo[2]; z <= hi[2]; ++z) {
                    for (int y = lo[1]; y <= hi[1]; ++y) {
                        for (int x = lo[0]; x <= hi[0]; ++x) {
                            const md_float3_t xw = md_float3_from_float4(md_float4x4_mul_float4(M, md_float4_set((float)x, (float)y, (float)z, 1.0f)));
                            // Streamed log-sum-exp: weights relative to the largest exponent so far
                            float  m   = -FLT_MAX;
                            float  sum = 0.0f;
                            md_float4_t acc = {0, 0, 0, 0};
                            for (uint32_t j = 0; j < num_cand; ++j) {
                                const uint32_t i = cand[j];
                                const md_float3_t d = md_float3_sub(xw, md_float3_from_float4(points[i]));
                                const float  e = -md_float3_dot(d, d) * points[i].w;
                                if (e > m) {
                                    const float scale = expf(m - e);
                                    sum = sum * scale + 1.0f;
                                    acc = md_float4_add(md_float4_mul1(acc, scale), colors[i]);
                                    m = e;
                                } else {
                                    const float w = expf(e - m);
                                    sum += w;
                                    acc = md_float4_add(acc, md_float4_mul1(colors[i], w));
                                }
                            }
                            const md_float4_t color = (sum > 0.0f) ? md_float4_mul1(acc, 1.0f / sum) : md_float4_set(1.0f, 1.0f, 1.0f, 0.0f);
                            result[(size_t)x + (size_t)y * dim_x + (size_t)z * dim_x * dim_y] = convert_color(color);
                        }
                    }
                }
            }
        }
    }

    glBindTexture(GL_TEXTURE_3D, vol_texture);
    glTexSubImage3D(GL_TEXTURE_3D, 0, 0, 0, 0, dim_x, dim_y, dim_z, GL_RGBA, GL_UNSIGNED_BYTE, result);
    glBindTexture(GL_TEXTURE_3D, 0);
}

// vol_origin is the origin of the volume in world space
// voxel_spacing is the spacing of voxels in world space
void compute_point_color_volume(uint32_t vol_texture, const int volume_dim[3], const float voxel_spacing[3], const float world_to_model[4][4], const float index_to_world[4][4], const md_float4_t* point_xyzw, const uint32_t* point_color, size_t point_count, double power) {
    if (!glIsTexture(vol_texture)) {
        MD_LOG_ERROR("Invalid volume texture");
        return;
    }

    int gl_major, gl_minor;
    glGetIntegerv(GL_MAJOR_VERSION, &gl_major);
    glGetIntegerv(GL_MINOR_VERSION, &gl_minor);

    (void)voxel_spacing;
    (void)world_to_model;
    if ((gl_major > 4 || (gl_major == 4 && gl_minor >= 3)) && gl.program.splat_color) {
        splat_point_color_volume_GPU(vol_texture, volume_dim, index_to_world, point_xyzw, point_color, point_count, (float)power);
    } else {
        splat_point_color_volume_CPU(vol_texture, volume_dim, index_to_world, point_xyzw, point_color, point_count, (float)power);
    }
}

// -----------------------------------------------------------------------------
// Direct volume rendering
// -----------------------------------------------------------------------------

bool value_range(uint32_t volume_texture, float* out_min, float* out_max) {
    if (!volume_texture || !out_min || !out_max) return false;
    const SavedState saved = save_state();
    int dim[3] = {0, 0, 0};
    glBindTexture(GL_TEXTURE_3D, volume_texture);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_WIDTH,  &dim[0]);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_HEIGHT, &dim[1]);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_DEPTH,  &dim[2]);
    glBindTexture(GL_TEXTURE_3D, 0);
    bool ok = false;
    BlockGrid* g = (dim[0] > 0 && dim[1] > 0 && dim[2] > 0) ? (BlockGrid*)block_grid_update(volume_texture, dim) : NULL;
    if (g && g->minmax) {
        if (g->range_version != g->built_version) {
            const int bs = g->block_size;
            const size_t n = (size_t)MD_DIV_UP(dim[0], bs) * (size_t)MD_DIV_UP(dim[1], bs) * (size_t)MD_DIV_UP(dim[2], bs);
            md_temp_scope_t temp = md_temp_begin();
            float* mm = (float*)md_temp_alloc(temp, sizeof(float) * 2 * n);
            glBindTexture(GL_TEXTURE_3D, g->minmax);
            glGetTexImage(GL_TEXTURE_3D, 0, GL_RG, GL_FLOAT, mm);
            glBindTexture(GL_TEXTURE_3D, 0);
            float lo = FLT_MAX, hi = -FLT_MAX;
            for (size_t i = 0; i < n; ++i) {
                lo = MD_MIN(lo, mm[2 * i]);
                hi = MD_MAX(hi, mm[2 * i + 1]);
            }
            md_temp_end(temp);
            g->range_min = lo;
            g->range_max = hi;
            g->range_version = g->built_version;
        }
        *out_min = g->range_min;
        *out_max = g->range_max;
        ok = *out_min <= *out_max;
    }
    restore_state(saved);
    return ok;
}

// The histogram's program: every texel a point, at the column of its bin, added (GL_ONE, GL_ONE) into a bins x 1 R32F
// target. A texel outside the interval (or not a number) is put outside the target, and so not counted.
static const char* histogram_vert = R"(#version 330 core
uniform sampler3D u_tex_volume;
uniform ivec3 u_dim;
uniform float u_lo;
uniform float u_inv_ext;
uniform int   u_bins;
void main() {
    int i = gl_VertexID;
    ivec3 c = ivec3(i % u_dim.x, (i / u_dim.x) % u_dim.y, i / (u_dim.x * u_dim.y));
    float t = (texelFetch(u_tex_volume, c, 0).r - u_lo) * u_inv_ext;
    if (!(t >= 0.0 && t <= 1.0)) {
        gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
        return;
    }
    float b = min(floor(t * float(u_bins)), float(u_bins - 1));
    gl_Position = vec4((b + 0.5) / float(u_bins) * 2.0 - 1.0, 0.0, 0.0, 1.0);
    gl_PointSize = 1.0;
}
)";

static const char* histogram_frag = R"(#version 330 core
layout(location = 0) out vec4 out_count;
void main() {
    out_count = vec4(1.0);
}
)";

static struct {
    GLuint program = 0;
    GLint  loc_volume = -1, loc_dim = -1, loc_lo = -1, loc_inv_ext = -1, loc_bins = -1;
    GLuint fbo = 0;
    GLuint target = 0;
    int    target_bins = 0;
    bool   failed = false;
    // what was made last: one volume's, the one being edited
    GLuint   volume = 0;
    uint64_t version = 0;
    float    lo = 0.0f, hi = 0.0f;
    int      bins = 0;
    float*   counts = nullptr;
} hist;

const float* histogram(uint32_t volume_texture, float lo, float hi, int bins) {
    if (!volume_texture || bins <= 0 || bins > 4096 || !(hi > lo) || hist.failed) return nullptr;
    const uint64_t version = data_version(volume_texture);
    if (hist.counts && hist.volume == volume_texture && hist.version == version && hist.lo == lo && hist.hi == hi && hist.bins == bins) {
        return hist.counts;
    }
    if (!hist.program) {
        const GLuint vs = gl::compile_shader_from_source({histogram_vert, strlen(histogram_vert)}, GL_VERTEX_SHADER);
        const GLuint fs = gl::compile_shader_from_source({histogram_frag, strlen(histogram_frag)}, GL_FRAGMENT_SHADER);
        if (vs && fs) {
            hist.program = glCreateProgram();
            const GLuint shaders[] = {vs, fs};
            gl::attach_link_detach(hist.program, shaders, 2);
            hist.loc_volume  = glGetUniformLocation(hist.program, "u_tex_volume");
            hist.loc_dim     = glGetUniformLocation(hist.program, "u_dim");
            hist.loc_lo      = glGetUniformLocation(hist.program, "u_lo");
            hist.loc_inv_ext = glGetUniformLocation(hist.program, "u_inv_ext");
            hist.loc_bins    = glGetUniformLocation(hist.program, "u_bins");
            glGenFramebuffers(1, &hist.fbo);
        }
        if (vs) glDeleteShader(vs);
        if (fs) glDeleteShader(fs);
        if (!hist.program) {
            MD_LOG_ERROR("Volume histogram shader compilation failed");
            hist.failed = true;
            return nullptr;
        }
    }

    const SavedState saved = save_state();
    GLint read_fbo = 0;     // (the saved state is the draw framebuffer's)
    glGetIntegerv(GL_READ_FRAMEBUFFER_BINDING, &read_fbo);
    int dim[3] = {0, 0, 0};
    glBindTexture(GL_TEXTURE_3D, volume_texture);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_WIDTH,  &dim[0]);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_HEIGHT, &dim[1]);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_DEPTH,  &dim[2]);
    glBindTexture(GL_TEXTURE_3D, 0);
    const int64_t count = (int64_t)dim[0] * dim[1] * dim[2];
    bool ok = count > 0 && count < INT32_MAX;

    if (ok && hist.target_bins != bins) {
        if (!hist.target) glGenTextures(1, &hist.target);
        glBindTexture(GL_TEXTURE_2D, hist.target);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, bins, 1, 0, GL_RED, GL_FLOAT, NULL);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        glBindTexture(GL_TEXTURE_2D, 0);
        hist.target_bins = bins;
        glBindFramebuffer(GL_FRAMEBUFFER, hist.fbo);
        glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, hist.target, 0);
        ok = glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
        if (!ok) {
            MD_LOG_ERROR("Volume histogram: the R32F target cannot be drawn to");
            hist.failed = true;
        }
    }
    if (ok) {
        PUSH_GPU_SECTION("Volume histogram");
        glBindFramebuffer(GL_FRAMEBUFFER, hist.fbo);
        glDrawBuffer(GL_COLOR_ATTACHMENT0);
        glViewport(0, 0, bins, 1);
        glDisable(GL_DEPTH_TEST);
        glDisable(GL_CULL_FACE);
        glDisable(GL_SCISSOR_TEST);
        glDisable(GL_PROGRAM_POINT_SIZE);
        glClearColor(0, 0, 0, 0);
        glClear(GL_COLOR_BUFFER_BIT);
        glEnable(GL_BLEND);
        glBlendEquation(GL_FUNC_ADD);
        glBlendFunc(GL_ONE, GL_ONE);
        glUseProgram(hist.program);
        glActiveTexture(GL_TEXTURE0);
        glBindTexture(GL_TEXTURE_3D, volume_texture);
        glUniform1i(hist.loc_volume, 0);
        glUniform3i(hist.loc_dim, dim[0], dim[1], dim[2]);
        glUniform1f(hist.loc_lo, lo);
        glUniform1f(hist.loc_inv_ext, 1.0f / (hi - lo));
        glUniform1i(hist.loc_bins, bins);
        glBindVertexArray(gl.vao);
        glDrawArrays(GL_POINTS, 0, (GLsizei)count);
        glBindVertexArray(0);
        glUseProgram(0);
        if (hist.bins != bins || !hist.counts) {
            free(hist.counts);
            hist.counts = (float*)malloc(sizeof(float) * bins);
        }
        glReadBuffer(GL_COLOR_ATTACHMENT0);
        glReadPixels(0, 0, bins, 1, GL_RED, GL_FLOAT, hist.counts);
        POP_GPU_SECTION();
        hist.volume = volume_texture;
        hist.version = version;
        hist.lo = lo;
        hist.hi = hi;
        hist.bins = bins;
    }
    glBindFramebuffer(GL_READ_FRAMEBUFFER, (GLuint)read_fbo);
    restore_state(saved);
    return ok ? hist.counts : nullptr;
}

// What the volume is passed over by: the blocks it has, and which values the transfer function shows. NULL: it can not be
static const BlockGrid* dvr_blocks(uint32_t volume, uint32_t transfer) {
    if (!gl.program.tf_shown) return NULL;
    int dim[3] = {0, 0, 0}, size = 0;
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_3D, volume);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_WIDTH,  &dim[0]);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_HEIGHT, &dim[1]);
    glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_DEPTH,  &dim[2]);
    glBindTexture(GL_TEXTURE_3D, 0);
    glBindTexture(GL_TEXTURE_2D, transfer);
    glGetTexLevelParameteriv(GL_TEXTURE_2D, 0, GL_TEXTURE_WIDTH, &size);
    glBindTexture(GL_TEXTURE_2D, 0);
    if (dim[0] <= 0 || dim[1] <= 0 || dim[2] <= 0 || size <= 0) return NULL;

    const BlockGrid* grid = block_grid_update(volume, dim);
    if (!grid || !grid->minmax) return NULL;

    if (gl.tf_shown_size != size) {
        if (!gl.tf_shown) glGenTextures(1, &gl.tf_shown);
        glBindTexture(GL_TEXTURE_2D, gl.tf_shown);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_R32F, size, 1, 0, GL_RED, GL_FLOAT, NULL);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        glBindTexture(GL_TEXTURE_2D, 0);
        gl.tf_shown_size = size;
    }
    if (!bind_color_target(gl.fbo, gl.tf_shown, (uint32_t)size, 1, false)) return NULL;
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_CULL_FACE);
    glDisable(GL_SCISSOR_TEST);
    glDisable(GL_BLEND);
    glBindTexture(GL_TEXTURE_2D, transfer);
    glUseProgram(gl.program.tf_shown);
    glUniform1i(glGetUniformLocation(gl.program.tf_shown, "u_tex_tf"), 0);
    glBindVertexArray(gl.vao);
    glDrawArrays(GL_TRIANGLES, 0, 3);
    glBindVertexArray(0);
    glUseProgram(0);
    glBindTexture(GL_TEXTURE_2D, 0);
    return grid;
}

void render_dvr(const DvrRenderDesc& desc) {
    const bool slices = desc.slice && desc.slice_rect_from_model;
    const bool images = slices && desc.slice_images;
    // the volume is read by every slice drawn without an image (those of opacity 0 read nothing)
    bool needs_volume = !desc.slice;
    for (int i = 0; slices && i < MD_MIN(desc.planes.count, 8); ++i) {
        const float a = desc.slice_opacity ? desc.slice_opacity[i] : 1.0f;
        needs_volume |= a > 0.0f && !(images && desc.slice_images[i]);
    }
    if ((desc.slice && !slices) || (needs_volume && !desc.texture.density_volume) || !desc.texture.transfer_function || !gl.program.dvr ||
        desc.render_target.width == 0 || desc.render_target.height == 0) {
        return;
    }

    // Moves the jitter pattern every frame when something (TAA) integrates it, keeps it still otherwise
    static float time = 0.0f;
    time = desc.temporal.enabled ? fmodf(time + 0.01f, 100.0f) : 0.0f;

    const float tf_ext = desc.tf.max_value - desc.tf.min_value;
    const md_float4x4_t model_to_view = desc.matrix.view * desc.matrix.model;
    const md_float4x4_t model_to_clip = desc.matrix.proj * model_to_view;

    DvrUniformData data = {};
    data.clip_to_model = md_float4x4_inverse(model_to_clip);
    data.clip_min   = desc.clip_volume.min;
    data.tf_min     = desc.tf.min_value;
    data.clip_max   = desc.clip_volume.max;
    data.tf_inv_ext = tf_ext != 0.0f ? 1.0f / tf_ext : 1.0f;
    data.inv_res    = {1.0f / (float)desc.render_target.width, 1.0f / (float)desc.render_target.height};
    data.time       = time;
    data.use_depth  = desc.render_target.depth ? 1.0f : 0.0f;
    data.num_planes = desc.planes.equations ? MD_CLAMP(desc.planes.count, 0, 8) : 0;
    for (int i = 0; i < data.num_planes; ++i) data.planes[i] = desc.planes.equations[i];
    data.linear_out = desc.linear_output ? 1.0f : 0.0f;
    data.slice      = desc.slice ? 1.0f : 0.0f;
    data.edge_px    = desc.slice_edge_px;
    for (int i = 0; i < data.num_planes; ++i) data.slice_opacity[i / 4].elem[i % 4] = desc.slice_opacity ? desc.slice_opacity[i] : 1.0f;
    for (int i = 0; slices && i < data.num_planes; ++i) {
        data.slice_image[i / 4].elem[i % 4] = images && desc.slice_images[i] ? 1.0f : 0.0f;
        data.slice_rect_from_model[i] = desc.slice_rect_from_model[i];
        data.slice_edge[i] = desc.slice_edge ? desc.slice_edge[i] : md_float4_set(0, 0, 0, 0);
    }
    for (int i = 0; i < 4; ++i) data.view_distance.elem[i] = -model_to_view.elem[i][2];

    const SavedState saved = save_state();

    // Drawn beside the target, then over it
    const uint32_t width = desc.render_target.width, height = desc.render_target.height;
    const bool half = desc.quickly && !desc.slice && desc.render_target.depth && desc.render_target.color && gl.program.enlarge;
    const int  half_width = (int)(width + 1) / 2, half_height = (int)(height + 1) / 2;
    if (half && (gl.half_width != half_width || gl.half_height != half_height)) {
        for (GLuint* tex : {&gl.half, &gl.half_distance}) {
            if (!*tex) glGenTextures(1, tex);
            glBindTexture(GL_TEXTURE_2D, *tex);
            glTexImage2D(GL_TEXTURE_2D, 0, tex == &gl.half ? GL_RGBA16F : GL_RG16F, half_width, half_height, 0, GL_RGBA, GL_FLOAT, NULL);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        }
        glBindTexture(GL_TEXTURE_2D, 0);
        gl.half_width  = half_width;
        gl.half_height = half_height;
    }

    PUSH_GPU_SECTION("DVR")
    const BlockGrid* blocks = desc.slice ? NULL : dvr_blocks(desc.texture.density_volume, desc.texture.transfer_function);
    const uint32_t distance = desc.render_target.distance;
    if (half ? bind_color_target(gl.fbo, gl.half, (uint32_t)half_width, (uint32_t)half_height, true, distance ? gl.half_distance : 0)
             : bind_color_target(gl.fbo, desc.render_target.color, width, height, desc.render_target.clear_color, distance)) {
        glBindBuffer(GL_UNIFORM_BUFFER, gl.ubo);
        glBufferSubData(GL_UNIFORM_BUFFER, 0, sizeof(DvrUniformData), &data);
        glBindBuffer(GL_UNIFORM_BUFFER, 0);
        glBindBufferBase(GL_UNIFORM_BUFFER, 0, gl.ubo);

        glActiveTexture(GL_TEXTURE0);
        glBindTexture(GL_TEXTURE_3D, desc.texture.density_volume);
        glActiveTexture(GL_TEXTURE1);
        glBindTexture(GL_TEXTURE_2D, desc.render_target.depth);
        glActiveTexture(GL_TEXTURE2);
        glBindTexture(GL_TEXTURE_2D, desc.texture.transfer_function);
        // the slices' images at 3.. (every one bound: the slots past the last take the first)
        // (every unit bound to a 3D texture, which the shader may sample: those without an image take the volume)
        for (int i = 0; i < 8; ++i) {
            const uint32_t img = images && i < data.num_planes ? desc.slice_images[i] : 0;
            glActiveTexture(GL_TEXTURE3 + i);
            glBindTexture(GL_TEXTURE_3D, img ? img : desc.texture.density_volume);
        }
        glActiveTexture(GL_TEXTURE11);
        glBindTexture(GL_TEXTURE_3D, blocks ? blocks->minmax : desc.texture.density_volume);
        glActiveTexture(GL_TEXTURE12);
        glBindTexture(GL_TEXTURE_2D, blocks ? gl.tf_shown : desc.texture.transfer_function);
        glActiveTexture(GL_TEXTURE0);

        glUseProgram(gl.program.dvr);
        glUniform1i(gl.dvr_loc.tex_minmax, 11);
        glUniform1i(gl.dvr_loc.tex_tf_shown, 12);
        glUniform1i(gl.dvr_loc.scale, half ? 2 : 1);
        glUniform1f(gl.dvr_loc.block_size, blocks ? (float)blocks->block_size : 0.0f);
        glUniformBlockBinding(gl.program.dvr, gl.dvr_loc.block_index, 0);
        glUniform1i(gl.dvr_loc.tex_volume, 0);
        glUniform1i(gl.dvr_loc.tex_depth, 1);
        glUniform1i(gl.dvr_loc.tex_tf, 2);
        static const GLint image_units[8] = {3, 4, 5, 6, 7, 8, 9, 10};
        if (gl.dvr_loc.tex_slices >= 0) glUniform1iv(gl.dvr_loc.tex_slices, 8, image_units);

        // Premultiplied colour over whatever is in the target
        glDisable(GL_DEPTH_TEST);
        glDisable(GL_CULL_FACE);
        glDisable(GL_SCISSOR_TEST);
        glDepthMask(GL_FALSE);
        glEnable(GL_BLEND);
        glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);

        glBindVertexArray(gl.vao);
        PUSH_GPU_SECTION("Raycast");
        glDrawArrays(GL_TRIANGLES, 0, 3);
        POP_GPU_SECTION();
        if (half && bind_color_target(gl.fbo, desc.render_target.color, width, height, desc.render_target.clear_color, distance)) {
            const md_float4x4_t& P = desc.matrix.proj;
            glActiveTexture(GL_TEXTURE0);
            glBindTexture(GL_TEXTURE_2D, gl.half);
            glActiveTexture(GL_TEXTURE2);
            glBindTexture(GL_TEXTURE_2D, gl.half_distance);
            glUseProgram(gl.program.enlarge);
            glUniform1i(glGetUniformLocation(gl.program.enlarge, "u_tex_half_distance"), 2);
            glUniform1i(glGetUniformLocation(gl.program.enlarge, "u_tex_half"), 0);
            glUniform1i(glGetUniformLocation(gl.program.enlarge, "u_tex_depth"), 1);
            glUniform4f(glGetUniformLocation(gl.program.enlarge, "u_proj_zw"), P.elem[2][2], P.elem[3][2], P.elem[2][3], P.elem[3][3]);
            glDrawArrays(GL_TRIANGLES, 0, 3);
            glBindTexture(GL_TEXTURE_2D, 0);
        }
        glBindVertexArray(0);
        glUseProgram(0);
        for (int i = 0; i < 8; ++i) {
            glActiveTexture(GL_TEXTURE3 + i);
            glBindTexture(GL_TEXTURE_3D, 0);
        }
        glActiveTexture(GL_TEXTURE11);
        glBindTexture(GL_TEXTURE_3D, 0);
        glActiveTexture(GL_TEXTURE12);
        glBindTexture(GL_TEXTURE_2D, 0);
        glActiveTexture(GL_TEXTURE0);
    }
    POP_GPU_SECTION()

    restore_state(saved);
}

}  // namespace volume
