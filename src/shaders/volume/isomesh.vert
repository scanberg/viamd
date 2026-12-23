#version 410 core

// Isosurface meshes (isomesh_utils.cpp): positions in the mesh's own units (bohr), placed by u_model. The triangles between
// them are curved (isomesh.tesc, isomesh.tese).

layout(location = 0) in vec3 a_pos;
layout(location = 1) in vec3 a_nrm;
layout(location = 2) in float a_value;  // a field at the vertex (isomesh::mesh_upload_values), 0 without
layout(location = 3) in vec3  a_grad;   // its gradient along the surface, per mesh unit, 0 without

uniform mat4 u_model;       // mesh -> world (a uniform scale and a translation)

out vec4 c_pos;     // world space, and a_value
out vec3 c_nrm;     // world space, unit length
out vec3 c_grad;    // a_grad in world space, per world unit

void main() {
    c_pos  = vec4((u_model * vec4(a_pos, 1.0)).xyz, a_value);
    vec3 n = mat3(u_model) * a_nrm;
    c_nrm  = n / max(length(n), 1.0e-30);
    // A gradient goes with the inverse transpose of u_model, which for its uniform scale s is u_model / s^2
    float s2 = dot(u_model[0].xyz, u_model[0].xyz);
    c_grad = mat3(u_model) * a_grad / max(s2, 1.0e-30);
}
