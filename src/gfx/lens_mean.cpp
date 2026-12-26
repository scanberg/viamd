#include "lens_mean.h"

#include <gfx/gl.h>
#include <gfx/gl_utils.h>

#include <core/md_log.h>
#include <core/md_str.h>

#include <shaders.inl>

namespace lens_mean {

static struct {
    GLuint program[2] = {};         // To add and to draw
    GLuint vao = 0, fbo = 0;
    GLuint sum = 0;                 // RGBA32F
    GLuint image = 0;               // The one it began with
    int    width = 0, height = 0;
    float  weight = 0.0f;           // of those in the sum
    md_float3_t background = {};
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

// By one of the programs, into a texture of the size of the images, or 0: the framebuffer bound
static void pass(GLuint program, GLuint to, GLuint image, float share, bool blend) {
    GLint fbo = 0, viewport[4] = {};
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &fbo);
    glGetIntegerv(GL_VIEWPORT, viewport);
    if (to) {
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gl.fbo);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, to, 0);
        glDrawBuffer(GL_COLOR_ATTACHMENT0);
        glViewport(0, 0, gl.width, gl.height);
    }
    glDisable(GL_DEPTH_TEST);
    glBlendEquation(GL_FUNC_ADD);
    glBlendFunc(GL_ONE, GL_ONE);
    if (blend) glEnable(GL_BLEND); else glDisable(GL_BLEND);
    glBindVertexArray(gl.vao);
    glUseProgram(program);
    glUniform1i(glGetUniformLocation(program, "u_image"), 0);
    glUniform1i(glGetUniformLocation(program, "u_sum"), 1);
    glUniform1f(glGetUniformLocation(program, "u_share"), share);
    glUniform1f(glGetUniformLocation(program, "u_weight"), gl.weight);
    glUniform3fv(glGetUniformLocation(program, "u_background"), 1, gl.background.elem);
    const GLuint textures[2] = {image, to == gl.sum ? 0 : gl.sum};
    for (int i = 1; i >= 0; --i) {
        glActiveTexture(GL_TEXTURE0 + i);
        glBindTexture(GL_TEXTURE_2D, textures[i]);
    }
    glDrawArrays(GL_TRIANGLES, 0, 3);
    for (int i = 1; i >= 0; --i) {
        glActiveTexture(GL_TEXTURE0 + i);
        glBindTexture(GL_TEXTURE_2D, 0);
    }
    glUseProgram(0);
    glBindVertexArray(0);
    glDisable(GL_BLEND);
    glEnable(GL_DEPTH_TEST);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)fbo);
    glViewport(viewport[0], viewport[1], viewport[2], viewport[3]);
}

bool begin(uint32_t image, int width, int height, const md_float3_t& background) {
    if (!gl.vao) {
        gl.program[0] = program_create("#define ADD\n");
        gl.program[1] = program_create("");
        glGenVertexArrays(1, &gl.vao);
        glGenFramebuffers(1, &gl.fbo);
    }
    if (!gl.program[0] || !gl.program[1]) return false;
    if (width != gl.width || height != gl.height) {
        texture_create(&gl.sum,   GL_RGBA32F, width, height);
        texture_create(&gl.image, GL_RGBA16F, width, height);
        gl.width  = width;
        gl.height = height;
    }
    gl.weight = 0.0f;
    gl.background = background;
    pass(gl.program[1], gl.image, image, 0.0f, false);
    return true;
}

void add(uint32_t image, float weight) {
    pass(gl.program[0], gl.sum, image, weight, gl.weight > 0.0f);
    gl.weight += weight;
}

void draw(float share) {
    pass(gl.program[1], 0, gl.image, share, false);
}

void shutdown() {
    if (!gl.vao) return;
    for (GLuint p : gl.program) glDeleteProgram(p);
    glDeleteVertexArrays(1, &gl.vao);
    glDeleteFramebuffers(1, &gl.fbo);
    glDeleteTextures(1, &gl.sum);
    glDeleteTextures(1, &gl.image);
    gl = {};
}

}  // namespace lens_mean
