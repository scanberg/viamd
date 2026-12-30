#include "volumerender_utils.h"

#include <gfx/gl.h>
#include <gfx/gl_utils.h>

#include <core/md_colormap.h>
#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_log.h>
#include <core/md_vec_math.h>

#include <imgui.h>

namespace volume {

static md_gl_volumes_t* volumes = nullptr;

void initialize() {
    md_gl_volumes_destroy(volumes);
    volumes = md_gl_volumes_create();
}

void shutdown() {
    md_gl_volumes_destroy(volumes);
    volumes = nullptr;
}

md_gl_volumes_t* context() { return volumes; }

void notify_data_changed(uint32_t volume_texture) { md_gl_volumes_touch(volumes, volume_texture); }

uint64_t data_version(uint32_t volume_texture) { return md_gl_volumes_version(volumes, volume_texture); }

uint64_t data_version_any() { return md_gl_volumes_version_any(volumes); }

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
        ImVec4 col = ImGui::ColorConvertU32ToFloat4(md_colormap_sample((md_colormap_t)colormap, t));

        col.w = MD_MIN(160 * t*t, 0.341176f) * alpha_scale;
        col.w = MD_CLAMP(col.w, 0.0f, 1.0f);

        pixel_data[i] = ImGui::ColorConvertFloat4ToU32(col);
    }

    gl::init_texture_2D(tex, res, 1, GL_RGBA8);
    gl::set_texture_2D_data(*tex, 0, pixel_data, GL_RGBA8);
}

}  // namespace volume
