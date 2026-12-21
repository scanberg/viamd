#include <gfx/gbuffer.h>

#include <gfx/gl_utils.h>

#include <md_gl.h>

#include <core/md_log.h>
#include <core/md_vec_math.h>

void gbuffer_init(GBuffer* gbuf, int width, int height, int out_width, int out_height) {
    MD_ASSERT(gbuf);

    // A 0x0 framebuffer -- an iconified window, or a window manager that reports no
    // size yet at startup -- gives zero-sized attachments and an incomplete FBO, which
    // then turns every subsequent draw into GL_INVALID_FRAMEBUFFER_OPERATION. render()
    // already refuses to resize to 0x0, but the initial call at startup does not, so
    // clamp here and let the first frame that reports real dimensions resize us.
    width  = MD_MAX(width,  1);
    height = MD_MAX(height, 1);
    out_width  = out_width  > 0 ? out_width  : width;
    out_height = out_height > 0 ? out_height : height;

    bool attach_textures_deferred = false;
    if (!gbuf->fbo) {
        glGenFramebuffers(1, &gbuf->fbo);
        attach_textures_deferred = true;
    }

    if (!gbuf->tex.depth) glGenTextures(1, &gbuf->tex.depth);
    if (!gbuf->tex.color) glGenTextures(1, &gbuf->tex.color);
    if (!gbuf->tex.normal) glGenTextures(1, &gbuf->tex.normal);
    if (!gbuf->tex.velocity) glGenTextures(1, &gbuf->tex.velocity);
    if (!gbuf->tex.transparency) glGenTextures(1, &gbuf->tex.transparency);
    if (!gbuf->tex.transparency_hdr) glGenTextures(1, &gbuf->tex.transparency_hdr);
    if (!gbuf->tex.picking) glGenTextures(1, &gbuf->tex.picking);
    if (!gbuf->tex.history) glGenTextures(1, &gbuf->tex.history);
    if (!gbuf->tex.history_prev) glGenTextures(1, &gbuf->tex.history_prev);
    if (!gbuf->tex.marks) glGenTextures(1, &gbuf->tex.marks);
    if (!gbuf->tex.marks_group) glGenTextures(1, &gbuf->tex.marks_group);
    if (!gbuf->tex.image) glGenTextures(1, &gbuf->tex.image);
    if (!gbuf->tex.index) glGenTextures(1, &gbuf->tex.index);

    glBindTexture(GL_TEXTURE_2D, gbuf->tex.depth);
    // A DEPTH_STENCIL internal format requires format GL_DEPTH_STENCIL and type
    // GL_UNSIGNED_INT_24_8. Passing GL_DEPTH_COMPONENT/GL_FLOAT here is a mismatched
    // combination; NVIDIA, AMD and Mesa accept it, but stricter drivers reject it with
    // GL_INVALID_OPERATION, which leaves the depth texture unallocated and the whole
    // G-buffer incomplete.
    glTexImage2D(GL_TEXTURE_2D, 0, GL_DEPTH24_STENCIL8, width, height, 0, GL_DEPTH_STENCIL, GL_UNSIGNED_INT_24_8, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    glBindTexture(GL_TEXTURE_2D, gbuf->tex.color);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, width, height, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    glBindTexture(GL_TEXTURE_2D, gbuf->tex.normal);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RG16, width, height, 0, GL_RG, GL_UNSIGNED_SHORT, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    glBindTexture(GL_TEXTURE_2D, gbuf->tex.velocity);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RG16F, width, height, 0, GL_RG, GL_FLOAT, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    glBindTexture(GL_TEXTURE_2D, gbuf->tex.picking);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, width, height, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    glBindTexture(GL_TEXTURE_2D, gbuf->tex.transparency);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, width, height, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    glBindTexture(GL_TEXTURE_2D, gbuf->tex.index);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_R32UI, width, height, 0, GL_RED_INTEGER, GL_UNSIGNED_INT, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    glBindTexture(GL_TEXTURE_2D, gbuf->tex.transparency_hdr);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA16F, width, height, 0, GL_RGBA, GL_HALF_FLOAT, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    // Temporal history is not attached to the G-buffer FBO; it has its lifetime, and the size of the image shown
    const uint32_t history_textures[2] = {gbuf->tex.history, gbuf->tex.history_prev};
    // RGB10_A2: the history holds display referred (tone mapped) colour. R11F_G11F_B10F has a 5-6 bit mantissa, too
    // coarse for the exponential blend to converge (feedback ~0.95 moves less than one step per frame).
    for (uint32_t tex : history_textures) {
        glBindTexture(GL_TEXTURE_2D, tex);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB10_A2, out_width, out_height, 0, GL_RGBA, GL_UNSIGNED_INT_2_10_10_10_REV, nullptr);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    }

    // The marks are drawn over the image made, at its size, unjittered (render()); filtered when they are put over it
    glBindTexture(GL_TEXTURE_2D, gbuf->tex.marks);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, out_width, out_height, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    glBindTexture(GL_TEXTURE_2D, gbuf->tex.marks_group);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_R8, out_width, out_height, 0, GL_RED, GL_UNSIGNED_BYTE, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    // The image made, display referred as the TAA's history is: shown again while nothing in it changes (render())
    glBindTexture(GL_TEXTURE_2D, gbuf->tex.image);
    glTexImage2D(GL_TEXTURE_2D, 0, GL_RGB10_A2, out_width, out_height, 0, GL_RGBA, GL_UNSIGNED_INT_2_10_10_10_REV, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    glBindTexture(GL_TEXTURE_2D, 0);

    gbuf->width = width;
    gbuf->height = height;
    gbuf->out_width = out_width;
    gbuf->out_height = out_height;

    const GLenum draw_buffers[] = {
        GL_COLOR_ATTACHMENT_COLOR,
        GL_COLOR_ATTACHMENT_NORMAL,
        GL_COLOR_ATTACHMENT_VELOCITY,
        GL_COLOR_ATTACHMENT_TRANSPARENCY,
        GL_COLOR_ATTACHMENT_PICKING,
    };

    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gbuf->fbo);
    if (attach_textures_deferred) {
        // Attach the packed depth-stencil texture through GL_DEPTH_STENCIL_ATTACHMENT
        // rather than binding it separately to GL_DEPTH_ATTACHMENT and
        // GL_STENCIL_ATTACHMENT. Both are legal since GL 3.0, but the separate form has
        // a long history of yielding incomplete framebuffers on older drivers.
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_STENCIL_ATTACHMENT, GL_TEXTURE_2D, gbuf->tex.depth, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT_COLOR, GL_TEXTURE_2D, gbuf->tex.color, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT_NORMAL, GL_TEXTURE_2D, gbuf->tex.normal, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT_VELOCITY, GL_TEXTURE_2D, gbuf->tex.velocity, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT_PICKING, GL_TEXTURE_2D, gbuf->tex.picking, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT_TRANSPARENCY, GL_TEXTURE_2D, gbuf->tex.transparency, 0);
    }

    // Not wrapped in MD_ASSERT: that macro expands to nothing in release builds, so the
    // check would not run at all and an incomplete G-buffer would silently turn every
    // later draw into GL_INVALID_FRAMEBUFFER_OPERATION.
    GLenum status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
    if (status != GL_FRAMEBUFFER_COMPLETE) {
        MD_LOG_ERROR("G-buffer framebuffer is incomplete (0x%04X) at %ix%i", (unsigned int)status, width, height);
    }
    glDrawBuffers((int)MD_COUNTOF(draw_buffers), draw_buffers);
    glClearColor(0, 0, 0, 0);
    glClear(GL_DEPTH_BUFFER_BIT | GL_COLOR_BUFFER_BIT);

    // Clear history deterministically so first TAA frame has defined previous data.
    GLuint clear_fbo = 0;
    glGenFramebuffers(1, &clear_fbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, clear_fbo);
    for (uint32_t tex : history_textures) {
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, tex, 0);
        GLenum clear_status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
        if (clear_status != GL_FRAMEBUFFER_COMPLETE) {
            MD_LOG_ERROR("History clear framebuffer is incomplete (0x%04X)", (unsigned int)clear_status);
        }
        glDrawBuffer(GL_COLOR_ATTACHMENT0);
        glClearColor(0, 0, 0, 0);
        glClear(GL_COLOR_BUFFER_BIT);
    }
    glDeleteFramebuffers(1, &clear_fbo);

    if (!gbuf->fbo_image) {
        glGenFramebuffers(1, &gbuf->fbo_image);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gbuf->fbo_image);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, gbuf->tex.image, 0);
        glDrawBuffer(GL_COLOR_ATTACHMENT0);
        const GLenum image_status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
        if (image_status != GL_FRAMEBUFFER_COMPLETE) {
            MD_LOG_ERROR("Image framebuffer is incomplete (0x%04X)", (unsigned int)image_status);
        }
    }

    if (!gbuf->fbo_index) {
        glGenFramebuffers(1, &gbuf->fbo_index);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gbuf->fbo_index);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_DEPTH_STENCIL_ATTACHMENT, GL_TEXTURE_2D, gbuf->tex.depth, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT_COLOR, GL_TEXTURE_2D, gbuf->tex.color, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT_NORMAL, GL_TEXTURE_2D, gbuf->tex.normal, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT_VELOCITY, GL_TEXTURE_2D, gbuf->tex.velocity, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT_PICKING, GL_TEXTURE_2D, gbuf->tex.picking, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT_INDEX, GL_TEXTURE_2D, gbuf->tex.index, 0);
        const GLenum index_status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
        if (index_status != GL_FRAMEBUFFER_COMPLETE) {
            MD_LOG_ERROR("Index framebuffer is incomplete (0x%04X)", (unsigned int)index_status);
        }
    }

    if (!gbuf->fbo_color) {
        glGenFramebuffers(1, &gbuf->fbo_color);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gbuf->fbo_color);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, gbuf->tex.color, 0);
        glDrawBuffer(GL_COLOR_ATTACHMENT0);
        const GLenum color_status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
        if (color_status != GL_FRAMEBUFFER_COMPLETE) {
            MD_LOG_ERROR("Colour framebuffer is incomplete (0x%04X)", (unsigned int)color_status);
        }
    }

    if (!gbuf->fbo_marks) {
        glGenFramebuffers(1, &gbuf->fbo_marks);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gbuf->fbo_marks);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, gbuf->tex.marks, 0);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, gbuf->tex.marks_group, 0);
        const GLenum marks_buffers[2] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};
        glDrawBuffers(2, marks_buffers);
        const GLenum marks_status = glCheckFramebufferStatus(GL_DRAW_FRAMEBUFFER);
        if (marks_status != GL_FRAMEBUFFER_COMPLETE) {
            MD_LOG_ERROR("Marks framebuffer is incomplete (0x%04X)", (unsigned int)marks_status);
        }
    }

    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, 0);
}

void gbuffer_clear(GBuffer* gbuffer) {
    MD_ASSERT(gbuffer);

    const GLenum draw_buffers[] = {
        GL_COLOR_ATTACHMENT_COLOR,
        GL_COLOR_ATTACHMENT_NORMAL,
        GL_COLOR_ATTACHMENT_VELOCITY,
        GL_COLOR_ATTACHMENT_PICKING,
        GL_COLOR_ATTACHMENT_TRANSPARENCY,
    };

    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gbuffer->fbo);
    glViewport(0, 0, gbuffer->width, gbuffer->height);

    glDepthMask(1);
    glColorMask(1, 1, 1, 1);
    glStencilMask(0xFF);
    const md_float4_t zero = {0, 0, 0, 0};
    const md_float4_t picking = {1, 1, 1, 1};

    glDrawBuffers((int)MD_COUNTOF(draw_buffers), draw_buffers);
    glClearBufferfv(GL_COLOR, 0, zero.elem);
    glClearBufferfv(GL_COLOR, 1, zero.elem);
    glClearBufferfv(GL_COLOR, 2, zero.elem);
    glClearBufferfv(GL_COLOR, 3, picking.elem);
    glClearBufferfv(GL_COLOR, 4, zero.elem);
    glClearBufferfi(GL_DEPTH_STENCIL, 0, 1.0f, 0x01);
}

void gbuffer_free(GBuffer* gbuf) {
    MD_ASSERT(gbuf);
    if (gbuf->fbo) glDeleteFramebuffers(1, &gbuf->fbo);
    if (gbuf->tex.depth) glDeleteTextures(1, &gbuf->tex.depth);
    if (gbuf->tex.color) glDeleteTextures(1, &gbuf->tex.color);
    if (gbuf->tex.normal) glDeleteTextures(1, &gbuf->tex.normal);
    if (gbuf->tex.velocity) glDeleteTextures(1, &gbuf->tex.velocity);
    if (gbuf->tex.transparency) glDeleteTextures(1, &gbuf->tex.transparency);
    if (gbuf->tex.transparency_hdr) glDeleteTextures(1, &gbuf->tex.transparency_hdr);
    if (gbuf->tex.picking) glDeleteTextures(1, &gbuf->tex.picking);
    if (gbuf->tex.history) glDeleteTextures(1, &gbuf->tex.history);
    if (gbuf->tex.history_prev) glDeleteTextures(1, &gbuf->tex.history_prev);
    if (gbuf->tex.marks) glDeleteTextures(1, &gbuf->tex.marks);
    if (gbuf->tex.marks_group) glDeleteTextures(1, &gbuf->tex.marks_group);
    if (gbuf->tex.image) glDeleteTextures(1, &gbuf->tex.image);
    if (gbuf->tex.index) glDeleteTextures(1, &gbuf->tex.index);
    if (gbuf->fbo_index) glDeleteFramebuffers(1, &gbuf->fbo_index);
    if (gbuf->fbo_color) glDeleteFramebuffers(1, &gbuf->fbo_color);
    if (gbuf->fbo_image) glDeleteFramebuffers(1, &gbuf->fbo_image);
    if (gbuf->fbo_marks) glDeleteFramebuffers(1, &gbuf->fbo_marks);
}

void gbuffer_marks_begin(GBuffer* gbuf) {
    MD_ASSERT(gbuf);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gbuf->fbo_marks);
    const GLenum marks_buffers[2] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};
    glDrawBuffers(2, marks_buffers);
    glViewport(0, 0, gbuf->out_width, gbuf->out_height);
    glDisable(GL_SCISSOR_TEST);
    glColorMask(1, 1, 1, 1);
    const float zero[4] = {0, 0, 0, 0};
    glClearBufferfv(GL_COLOR, 0, zero);
    glClearBufferfv(GL_COLOR, 1, zero);

    glDisable(GL_DEPTH_TEST);
    glDepthMask(0);
    glEnable(GL_BLEND);
    glBlendEquation(GL_MAX);
    // As the opaque pass culls, which the marks' geometry has to match
    glEnable(GL_CULL_FACE);
    glCullFace(GL_BACK);

    glActiveTexture(GL_TEXTURE0 + MD_GL_USER_TEXTURE_UNIT);
    glBindTexture(GL_TEXTURE_2D, gbuf->tex.depth);
    glActiveTexture(GL_TEXTURE0);
}

void gbuffer_marks_end(GBuffer* gbuf) {
    MD_ASSERT(gbuf);
    glActiveTexture(GL_TEXTURE0 + MD_GL_USER_TEXTURE_UNIT);
    glBindTexture(GL_TEXTURE_2D, 0);
    glActiveTexture(GL_TEXTURE0);

    glBlendEquation(GL_FUNC_ADD);
    glDisable(GL_BLEND);
    glEnable(GL_DEPTH_TEST);
}
