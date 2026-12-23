#version 410 core

// Isosurface meshes: a triangle as a curved patch through its corners, at right angles to their normals (Vlachos et al.,
// "Curved PN Triangles", 2001): a cubic in position, a quadratic in the normal. The field of the vertices is a cubic too, from its
// values and gradients there, so that its colours and isolines go on smoothly from one triangle to the next.
//
// An edge is the same curve from both of its triangles, to the last bit, or there would be holes between them: what makes it is
// 'precise' and does not depend on which end is the first. And a vertex is where it is in every pass, which compare depths.

layout(triangles, equal_spacing, ccw) in;

in vec4 e_pos[];
in vec3 e_nrm[];
in vec3 e_grad[];

uniform mat4 u_view;
uniform mat4 u_proj;

out vec3 v_world;
out vec3 v_view_pos;
out vec3 v_view_nrm;
out float v_value;
out vec3  v_grad;       // in view space, per world unit

invariant gl_Position;

// An edge whose ends face away from each other joins two sheets of the surface across a thin gap: it stays straight
bool is_straight(int i, int j) {
    return dot(e_nrm[i], e_nrm[j]) < -0.5;
}

// The control point next to i on the edge to j, and that of the field: along the surface at i, a third of the way
vec4 edge_control(int i, int j) {
    precise vec3  e = e_pos[j].xyz - e_pos[i].xyz;
    precise float d = is_straight(i, j) ? 0.0 : dot(e, e_nrm[i]);
    precise vec3  t = (e - d * e_nrm[i]) / 3.0;
    precise vec4  c = e_pos[i] + vec4(t, dot(t, e_grad[i]));
    return c;
}

// That of the normal at the middle of an edge
vec3 edge_normal(int i, int j) {
    vec3 s = e_nrm[i] + e_nrm[j];
    if (is_straight(i, j)) return 0.5 * s;
    vec3 e = e_pos[j].xyz - e_pos[i].xyz;
    return normalize(s - 2.0 * dot(e, s) / max(dot(e, e), 1.0e-30) * e);
}

void main() {
    vec3 b = gl_TessCoord;

    vec4 c01 = edge_control(0, 1), c10 = edge_control(1, 0);
    vec4 c12 = edge_control(1, 2), c21 = edge_control(2, 1);
    vec4 c20 = edge_control(2, 0), c02 = edge_control(0, 2);
    vec4 c   = (c01 + c10 + c12 + c21 + c20 + c02) / 4.0 - (e_pos[0] + e_pos[1] + e_pos[2]) / 6.0;

    precise vec4 corners = (b.x * b.x * b.x * e_pos[0] + b.y * b.y * b.y * e_pos[1]) + b.z * b.z * b.z * e_pos[2];
    precise vec4 e01 = 3.0 * (b.x * b.y) * (b.x * c01 + b.y * c10);
    precise vec4 e12 = 3.0 * (b.y * b.z) * (b.y * c12 + b.z * c21);
    precise vec4 e20 = 3.0 * (b.z * b.x) * (b.z * c20 + b.x * c02);
    precise vec4 p   = corners + ((e01 + e12) + e20) + 6.0 * b.x * b.y * b.z * c;

    vec3 n = b.x * b.x * e_nrm[0] + b.y * b.y * e_nrm[1] + b.z * b.z * e_nrm[2]
           + 2.0 * (b.x * b.y * edge_normal(0, 1) + b.y * b.z * edge_normal(1, 2) + b.z * b.x * edge_normal(2, 0));

    vec4 vp    = u_view * vec4(p.xyz, 1.0);
    v_world    = p.xyz;
    v_view_pos = vp.xyz;
    v_view_nrm = mat3(u_view) * n;
    v_value    = p.w;
    v_grad     = mat3(u_view) * (b.x * e_grad[0] + b.y * e_grad[1] + b.z * e_grad[2]);
    gl_Position = u_proj * vp;
}
