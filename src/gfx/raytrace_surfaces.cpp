#include <gfx/raytrace_surfaces.h>

#include <gfx/gl.h>
#include <gfx/gl_utils.h>
#include <gfx/in_parts.h>
#include <color_utils.h>

#include <core/md_common.h>
#include <core/md_vec_math.h>

#include <string.h>

#include <memory>
#include <vector>

namespace raytrace {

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
    md_gl_surface_t surface;
    std::vector<float>    vertices;             // Position, normal
    std::vector<float>    values;               // and gradient, where it is colored by them
    std::vector<uint32_t> indices;
    // The surfaces of a representation share what they are colored by
    std::shared_ptr<Texels> volume, colormap;

    void give(const MeshFn& fn);
};

void Captured::give(const MeshFn& fn) {
    const md_gl_surface_t& s = surface;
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
                    if (c.w < 0.5f) continue;       // Cut out (surface_pass.frag)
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
        .density = opaque ? 0.0f : MD_MAX(s.optical_density, 0.0f) * MD_GL_SURFACE_EXTINCTION,
    });
}

template <typename T>
static void buffer_read(std::vector<T>& to, GLuint buffer, size_t first, size_t count) {
    to.resize(count);
    glBindBuffer(GL_COPY_READ_BUFFER, buffer);
    glGetBufferSubData(GL_COPY_READ_BUFFER, (GLintptr)(first * sizeof(T)), (GLsizeiptr)(count * sizeof(T)), to.data());
    glBindBuffer(GL_COPY_READ_BUFFER, 0);
}

std::function<void(MeshFn)> surfaces_read(const md_gl_surface_t* surfaces, size_t count) {
    auto all = std::make_shared<std::vector<Captured>>();
    std::shared_ptr<Texels> volume, colormap;
    GLuint volume_of = 0, colormap_of = 0;
    for (size_t i = 0; i < count; ++i) {
        const md_gl_surface_t& s = surfaces[i];
        if (!s.mesh || s.index_count == 0 || s.index_offset + s.index_count > s.mesh->index_count) continue;
        all->emplace_back();
        Captured& c = all->back();
        c.surface = s;
        buffer_read(c.vertices, s.mesh->vbo, 0, (size_t)s.mesh->vertex_count * 6);
        buffer_read(c.indices,  s.mesh->ibo, s.index_offset, s.index_count / 3 * 3);
        if (s.coloring == MD_GL_SURFACE_COLOR_VOLUME && s.color_volume) {
            if (volume_of != s.color_volume) {
                volume = std::make_shared<Texels>(GL_TEXTURE_3D, s.color_volume, 4);
                volume_of = s.color_volume;
            }
            c.volume = volume;
        }
        if (s.coloring == MD_GL_SURFACE_VERTEX_FIELD && s.mesh->vbo_value && s.field_colormap) {
            buffer_read(c.values, s.mesh->vbo_value, 0, (size_t)s.mesh->vertex_count * 4);
            if (colormap_of != s.field_colormap) {
                colormap = std::make_shared<Texels>(GL_TEXTURE_2D, s.field_colormap, 4);
                colormap_of = s.field_colormap;
            }
            c.colormap = colormap;
        }
    }
    return [all](MeshFn fn) { for (Captured& c : *all) c.give(fn); };
}

}  // namespace raytrace
