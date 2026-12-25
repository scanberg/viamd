#include "lens_mean.h"

#include <gfx/gl.h>
#include <gfx/gl_utils.h>

#include <core/md_log.h>
#include <core/md_str.h>

#include <shaders.inl>

namespace lens_mean {

static struct {
    GLuint add = 0, draw = 0, copy = 0;     // Programs
    GLuint vao = 0, fbo = 0;
    GLuint sum[2] = {};             // From the one into the other
    GLuint image = 0;               // The one it began with
    int    curr = 0;
    int    width = 0, height = 0;
    int    count = 0;               // in the sum
    md_float3_t background = {};
    struct {
        GLuint pick = 0, depth = 0;     // as in a G-buffer
        GLuint fbo = 0;                 // Of these, or those of the G-buffer: its own has other targets
        int    width = 0, height = 0;
    } middle;
} gl;

static GLuint program_create(const char* defines) {
    constexpr md_str_t vert = MD_STR_LIT(R"(
#version 410 core
void main() {
    gl_Position = vec4(vec2((gl_VertexID << 1) & 2, gl_VertexID & 2) * 2.0 - 1.0, 0.0, 1.0);
}
)");
    const GLuint shaders[2] = {
        gl::compile_shader_from_source(vert, GL_VERTEX_SHADER),
        gl::compile_shader_from_source({(const char*)lens_mean_frag, lens_mean_frag_size}, GL_FRAGMENT_SHADER, md_str_from_cstr(defines)),
    };
    GLuint program = glCreateProgram();
    if (!shaders[0] || !shaders[1] || !gl::attach_link_detach(program, shaders, 2)) {
        MD_LOG_ERROR("The program of the mean of the lens failed to build");
        glDeleteProgram(program);
        program = 0;
    }
    for (GLuint s : shaders) glDeleteShader(s);
    if (program) {
        glUseProgram(program);
        glUniform1i(glGetUniformLocation(program, "u_sum"), 0);
        glUniform1i(glGetUniformLocation(program, "u_image"), 1);
        glUniform1i(glGetUniformLocation(program, "u_pick"), 0);
        glUniform1i(glGetUniformLocation(program, "u_depth"), 1);
        glUseProgram(0);
    }
    return program;
}

static void texture_create(GLuint* tex, GLenum format, int width, int height) {
    glDeleteTextures(1, tex);
    glGenTextures(1, tex);
    glBindTexture(GL_TEXTURE_2D, *tex);
    glTexImage2D(GL_TEXTURE_2D, 0, (GLint)format, width, height, 0, GL_RGBA, GL_FLOAT, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glBindTexture(GL_TEXTURE_2D, 0);
}

static void draw(GLuint program, GLuint sum, GLuint image, float share) {
    const bool depth = glIsEnabled(GL_DEPTH_TEST), blend = glIsEnabled(GL_BLEND);
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_BLEND);
    glBindVertexArray(gl.vao);
    glUseProgram(program);
    glUniform1f(glGetUniformLocation(program, "u_share"), share);
    glUniform1f(glGetUniformLocation(program, "u_count"), (float)gl.count);
    glUniform3fv(glGetUniformLocation(program, "u_background"), 1, gl.background.elem);
    glActiveTexture(GL_TEXTURE1);
    glBindTexture(GL_TEXTURE_2D, image);
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, sum);
    glDrawArrays(GL_TRIANGLES, 0, 3);
    glBindTexture(GL_TEXTURE_2D, 0);
    glActiveTexture(GL_TEXTURE1);
    glBindTexture(GL_TEXTURE_2D, 0);
    glActiveTexture(GL_TEXTURE0);
    glUseProgram(0);
    glBindVertexArray(0);
    if (depth) glEnable(GL_DEPTH_TEST);
    if (blend) glEnable(GL_BLEND);
}

// Into a texture of the size of the images
static void target_set(GLuint tex) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gl.fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, tex, 0);
    glDrawBuffer(GL_COLOR_ATTACHMENT0);
    glViewport(0, 0, gl.width, gl.height);
}

bool begin(uint32_t image, int width, int height, const md_float3_t& background) {
    if (!gl.vao) {
        gl.add  = program_create("#define PASS 0\n");
        gl.draw = program_create("#define PASS 1\n");
        gl.copy = program_create("#define PASS 2\n");
        glGenVertexArrays(1, &gl.vao);
        glGenFramebuffers(1, &gl.fbo);
    }
    if (!gl.add || !gl.draw || !gl.copy) return false;
    if (width != gl.width || height != gl.height) {
        for (GLuint& tex : gl.sum) texture_create(&tex, GL_RGBA32F, width, height);
        texture_create(&gl.image, GL_RGBA16F, width, height);
        gl.width  = width;
        gl.height = height;
    }
    gl.count = 0;
    gl.background = background;
    GLint fbo = 0, viewport[4] = {};
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &fbo);
    glGetIntegerv(GL_VIEWPORT, viewport);
    target_set(gl.image);
    draw(gl.draw, gl.sum[gl.curr], image, 0.0f);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)fbo);
    glViewport(viewport[0], viewport[1], viewport[2], viewport[3]);
    return true;
}

void add(uint32_t image) {
    GLint fbo = 0, viewport[4] = {};
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &fbo);
    glGetIntegerv(GL_VIEWPORT, viewport);
    target_set(gl.sum[gl.curr ^ 1]);
    draw(gl.add, gl.sum[gl.curr], image, 0.0f);
    gl.curr ^= 1;
    gl.count += 1;
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)fbo);
    glViewport(viewport[0], viewport[1], viewport[2], viewport[3]);
}

void draw(float share) {
    draw(gl.draw, gl.sum[gl.curr], gl.image, share);
}

// By drawing: the OpenGL of macOS does not blit integers
static void middle_copy(const md_gl_gbuffer_t& g, bool back) {
    auto& m = gl.middle;
    if (m.width != g.width || m.height != g.height) {
        const auto create = [&](GLuint* tex, GLenum format, GLenum of) {
            glDeleteTextures(1, tex);
            glGenTextures(1, tex);
            glBindTexture(GL_TEXTURE_2D, *tex);
            glTexImage2D(GL_TEXTURE_2D, 0, (GLint)format, g.width, g.height, 0, of, GL_UNSIGNED_INT, nullptr);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
            glBindTexture(GL_TEXTURE_2D, 0);
        };
        create(&m.pick,  GL_R32UI, GL_RED_INTEGER);
        create(&m.depth, GL_DEPTH_COMPONENT24, GL_DEPTH_COMPONENT);
        m.width  = g.width;
        m.height = g.height;
    }
    if (!m.fbo) glGenFramebuffers(1, &m.fbo);
    GLint fbo = 0, viewport[4] = {}, depth_func = 0;
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &fbo);
    glGetIntegerv(GL_VIEWPORT, viewport);
    glGetIntegerv(GL_DEPTH_FUNC, &depth_func);
    const bool depth = glIsEnabled(GL_DEPTH_TEST), blend = glIsEnabled(GL_BLEND);

    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, m.fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, back ? g.pick  : m.pick,  0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_ATTACHMENT,  GL_TEXTURE_2D, back ? g.depth : m.depth, 0);
    glDrawBuffer(GL_COLOR_ATTACHMENT0);
    glViewport(0, 0, g.width, g.height);
    glEnable(GL_DEPTH_TEST);
    glDepthFunc(GL_ALWAYS);
    glDepthMask(GL_TRUE);
    glDisable(GL_BLEND);
    glBindVertexArray(gl.vao);
    glUseProgram(gl.copy);
    glActiveTexture(GL_TEXTURE1);
    glBindTexture(GL_TEXTURE_2D, back ? m.depth : g.depth);
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, back ? m.pick : g.pick);
    glDrawArrays(GL_TRIANGLES, 0, 3);
    glBindTexture(GL_TEXTURE_2D, 0);
    glActiveTexture(GL_TEXTURE1);
    glBindTexture(GL_TEXTURE_2D, 0);
    glActiveTexture(GL_TEXTURE0);
    glUseProgram(0);
    glBindVertexArray(0);
    glDepthFunc((GLenum)depth_func);
    if (!depth) glDisable(GL_DEPTH_TEST);
    if (blend) glEnable(GL_BLEND);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)fbo);
    glViewport(viewport[0], viewport[1], viewport[2], viewport[3]);
}

void middle_take(const md_gl_gbuffer_t& gbuffer) { middle_copy(gbuffer, false); }
void middle_put(const md_gl_gbuffer_t& gbuffer)  { middle_copy(gbuffer, true); }

void shutdown() {
    if (!gl.vao) return;
    glDeleteProgram(gl.add);
    glDeleteProgram(gl.draw);
    glDeleteProgram(gl.copy);
    glDeleteVertexArrays(1, &gl.vao);
    glDeleteFramebuffers(1, &gl.fbo);
    glDeleteTextures(2, gl.sum);
    glDeleteTextures(1, &gl.image);
    glDeleteFramebuffers(1, &gl.middle.fbo);
    glDeleteTextures(1, &gl.middle.pick);
    glDeleteTextures(1, &gl.middle.depth);
    gl = {};
}

}  // namespace lens_mean
