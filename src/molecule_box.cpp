#include <molecule_box.h>

#include <core/md_common.h>

#include <float.h>

md_float3x3_t mat3_PCA(const md_float4_t* xyzw, size_t count) {
    md_float3_t acc = md_float3_zero();
    for (size_t i = 0; i < count; ++i) {
        acc = md_float3_add(acc, md_float3_from_float4(xyzw[i]));
    }
    md_float3_t mean = acc / (float)count;

    md_float3x3_t cov = md_float3x3_covariance_matrix_float4(xyzw, nullptr, count, mean);
    return md_float3x3_eigen(cov).vectors;
}

void calculate_bounds(float out_min[3], float out_max[3], const md_float4_t* xyzw, size_t count, const md_float3x3_t& orientation) {
    md_float4_t min_v = md_float4_set1(FLT_MAX);
    md_float4_t max_v = md_float4_set1(-FLT_MAX);

    md_float4x4_t rot = md_float4x4_from_float3x3(md_float3x3_transpose(orientation));

    for (size_t i = 0; i < count; ++i) {
        md_float4_t v = md_float4x4_mul_float4(rot, xyzw[i]);
        min_v = md_float4_min(min_v, v);
        max_v = md_float4_max(max_v, v);
    }

    // Padding
    const float pad = 6.0f;
    min_v -= pad;
    max_v += pad;

    md_memcpy(out_min, &min_v, sizeof(float) * 3);
    md_memcpy(out_max, &max_v, sizeof(float) * 3);
}

void compute_dim(int out_dim[3], const md_float3_t& in_ext, double samples_per_unit_length) {
    out_dim[0] = MD_CLAMP(MD_ALIGN_TO((int)(in_ext.x * samples_per_unit_length), 8), 8, 512);
    out_dim[1] = MD_CLAMP(MD_ALIGN_TO((int)(in_ext.y * samples_per_unit_length), 8), 8, 512);
    out_dim[2] = MD_CLAMP(MD_ALIGN_TO((int)(in_ext.z * samples_per_unit_length), 8), 8, 512);
}

void init_grid(md_grid_t* grid, const md_float3x3_t& orientation, const md_float3_t& min_ext, const md_float3_t& max_ext, double samples_per_unit_length) {
    MD_ASSERT(grid);
    md_float3_t extent = max_ext - min_ext;
    compute_dim(grid->dim, extent, samples_per_unit_length);
    md_float3_t voxel_size = md_float3_div(extent, md_float3_set((float)grid->dim[0], (float)grid->dim[1], (float)grid->dim[2]));
    grid->orientation = orientation;
    grid->origin = orientation * min_ext;
    grid->spacing = voxel_size;
}
