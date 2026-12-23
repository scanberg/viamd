#version 410 core
layout(points) in; layout(triangle_strip, max_vertices = 4) out;
in VS { vec4 s; flat int slice; } I[]; uniform ivec3 u_dim; flat out vec4 g;
void main() {
    int z = I[0].slice; float R = I[0].s.w + 0.5, dz = float(z) + 0.5 - I[0].s.z;
    if (z < 0 || z >= u_dim.z || abs(dz) > R) return;
    float r = sqrt(R * R - dz * dz) + 0.5;
    for (int i = 0; i < 4; ++i) { gl_Layer = z; g = vec4(I[0].s.xy, dz, I[0].s.w); gl_Position = vec4((I[0].s.xy + (vec2(i & 1, i >> 1) * 2.0 - 1.0) * r) / vec2(u_dim.xy) * 2.0 - 1.0, 0, 1); EmitVertex(); }
}
