#version 410 core

// Isosurface meshes (isomesh_utils.cpp): positions in the mesh's own units (bohr), placed by u_model. The triangles between
// them are curved (isomesh.tesc, isomesh.tese), or with ISOMESH_FLAT drawn as they are: the same where none would be divided, and
// several times as fast, as the tessellation costs by the triangle whether it divides it or not.

layout(location = 0) in vec3 a_pos;
layout(location = 1) in vec3 a_nrm;
layout(location = 2) in float a_value;  // a field at the vertex (isomesh::mesh_upload_values), 0 without
layout(location = 3) in vec3  a_grad;   // its gradient along the surface, per mesh unit, 0 without

uniform mat4 u_model;       // mesh -> world (a uniform scale and a translation)

#if defined(ISOMESH_FLAT)
uniform mat4 u_view;
uniform mat4 u_proj;

out vec3 v_world;       // as isomesh.tese
out vec3 v_view_pos;
out vec3 v_view_nrm;
out float v_value;
out vec3  v_grad;

invariant gl_Position;

vec4 c_pos;
vec3 c_nrm;
vec3 c_grad;
#else
out vec4 c_pos;     // world space, and a_value
out vec3 c_nrm;     // world space, unit length
out vec3 c_grad;    // a_grad in world space, per world unit
#endif

void main() {
    c_pos  = vec4((u_model * vec4(a_pos, 1.0)).xyz, a_value);
    vec3 n = mat3(u_model) * a_nrm;
    c_nrm  = n / max(length(n), 1.0e-30);
    // A gradient goes with the inverse transpose of u_model, which for its uniform scale s is u_model / s^2
    float s2 = dot(u_model[0].xyz, u_model[0].xyz);
    c_grad = mat3(u_model) * a_grad / max(s2, 1.0e-30);
#if defined(ISOMESH_FLAT)
    vec4 vp    = u_view * vec4(c_pos.xyz, 1.0);
    v_world    = c_pos.xyz;
    v_view_pos = vp.xyz;
    v_view_nrm = mat3(u_view) * c_nrm;
    v_value    = c_pos.w;
    v_grad     = mat3(u_view) * c_grad;
    gl_Position = u_proj * vp;
#endif
}
