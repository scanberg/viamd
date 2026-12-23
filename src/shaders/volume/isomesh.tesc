#version 410 core

// Isosurface meshes: into how many triangles each is divided, to be curved (isomesh.tese). An edge gets as many pieces as it
// takes for the straight ones to stay within TOLERANCE of the curve on the screen, one where they do already. That is
// decided from its two ends alone and the same from either, so the triangles on both sides of it agree.
//
// Near an isoline (gfx/isolines.h) the same goes for the line: the field is curved along the edge as well, and where it is taken as
// even over a piece the line is off to the side.

layout(vertices = 3) out;

in vec4 c_pos[];
in vec3 c_nrm[];
in vec3 c_grad[];

out vec4 e_pos[];
out vec3 e_nrm[];
out vec3 e_grad[];

uniform mat4 u_view;
uniform mat4 u_proj;
uniform vec2 u_inv_res;

#define ISOLINES_MAX 8
uniform int   u_isoline_count;
uniform float u_isoline_values[ISOLINES_MAX];
uniform int   u_isoline_hover;
uniform float u_isoline_hover_value;

const float TOLERANCE = 0.25;   // pixels

// Whether the field takes the value of a line between lo and hi
bool isoline_between(float lo, float hi) {
    bool hit = u_isoline_hover != 0 && u_isoline_hover_value >= lo && u_isoline_hover_value <= hi;
    for (int i = 0; i < u_isoline_count; ++i) hit = hit || (u_isoline_values[i] >= lo && u_isoline_values[i] <= hi);
    return hit;
}

// The pieces of the edge between a and b, w: the depth of the corners (1 in an orthographic view)
float pieces(int a, int b, vec3 w) {
    vec3 na = c_nrm[a], nb = c_nrm[b];
    if (dot(na, nb) < -0.5) return 1.0;     // straight (isomesh.tese)

    // The most the edge is off a straight one: at its middle, and with n pieces 1 / n^2 of that
    precise vec3  e   = c_pos[b].xyz - c_pos[a].xyz;
    precise float off = abs(dot(e, nb - na)) / 8.0;

    // The same of the field, and how far that moves a line: by no more than the edge is long
    precise float df = abs(dot(e, c_grad[b] - c_grad[a])) / 8.0;
    float fa = c_pos[a].w, fb = c_pos[b].w;
    if (isoline_between(min(fa, fb) - df, max(fa, fb) + df)) {
        off = max(off, min(df / max(min(length(c_grad[a]), length(c_grad[b])), 1.0e-30), length(e)));
    }
    precise float pixels = off * 0.5 * u_proj[1][1] / (u_inv_res.y * max(min(w[a], w[b]), 1.0e-3));
    return clamp(ceil(sqrt(pixels / TOLERANCE)), 1.0, float(gl_MaxTessGenLevel));
}

// Whether all of the patch is outside of one side of the view, by more than it can reach beyond its corners
bool outside(vec4 p[3]) {
    float reach = 0.0;
    for (int i = 0; i < 3; ++i) {
        vec3 e = c_pos[(i + 1) % 3].xyz - c_pos[i].xyz;
        reach = max(reach, max(abs(dot(e, c_nrm[i])), abs(dot(e, c_nrm[(i + 1) % 3]))));
    }
    reach *= 0.5 * (1.0 + max(u_proj[0][0], u_proj[1][1]));
    vec3 x = vec3(p[0].x, p[1].x, p[2].x), y = vec3(p[0].y, p[1].y, p[2].y), w = vec3(p[0].w, p[1].w, p[2].w) + reach;
    return all(greaterThan(x, w)) || all(lessThan(x, -w)) || all(greaterThan(y, w)) || all(lessThan(y, -w));
}

void main() {
    e_pos[gl_InvocationID]  = c_pos[gl_InvocationID];
    e_nrm[gl_InvocationID]  = c_nrm[gl_InvocationID];
    e_grad[gl_InvocationID] = c_grad[gl_InvocationID];

    if (gl_InvocationID == 0) {
        vec4 p[3];
        for (int i = 0; i < 3; ++i) p[i] = u_proj * (u_view * vec4(c_pos[i].xyz, 1.0));
        vec3 w = vec3(p[0].w, p[1].w, p[2].w);
        vec3 n = outside(p) ? vec3(0.0) : vec3(pieces(1, 2, w), pieces(2, 0, w), pieces(0, 1, w));     // 0: not drawn
        for (int i = 0; i < 3; ++i) gl_TessLevelOuter[i] = n[i];
        gl_TessLevelInner[0] = max(n.x, max(n.y, n.z));
    }
}
