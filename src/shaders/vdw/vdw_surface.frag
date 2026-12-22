#version 410 core

// A sphere of a VdW Surface (vdw_surface.h), ray cast into the G-buffer as the opaque geometry writes it: the colour,
// the normal, the velocity of the camera's motion and the picking index of its atom (md_gl_gbuffer.h). Coloured by its atom;
// or, when coloured by the points on the surface, it marks its pixels with its index + 1 (out_index)
// for vdw_shade.frag to colour in a pass over them, once per pixel seen. Kept cheap: it runs for every
// sphere along a pixel's ray, as it writes its depth (gl_FragDepth) and so is depth tested only after it ran.

in vec3 v_view;
flat in int  v_sphere;
flat in vec3 v_c;
flat in float v_r;

uniform samplerBuffer  u_sphere_color;  // the atom's colour (RGBA8)
uniform usamplerBuffer u_sphere_atom;   // the atom's index in the system
uniform int   u_ortho;
uniform uint  u_pick_base;

layout(location = 4) out uint out_index;    // to a draw buffer only when coloured by the points

void main() {
    if (v_sphere < 0) discard;
    vec3 ro = (u_ortho != 0) ? vec3(v_view.xy, 0.0) : vec3(0.0);
    vec3 rd = (u_ortho != 0) ? vec3(0.0, 0.0, -1.0) : normalize(v_view);
    vec3  oc = ro - v_c;
    float b  = dot(oc, rd);
    float h  = b * b - (dot(oc, oc) - v_r * v_r);
    if (h < 0.0) discard;
    float t  = -b - sqrt(h);
    vec3 x = ro + rd * t;
    vec3 n = (x - v_c) / v_r;

    vec4 clip = u_view_to_clip * vec4(x, 1.0);
    gl_FragDepth = (clip.z / clip.w) * 0.5 + 0.5;

    vec3 color = texelFetch(u_sphere_color, v_sphere).rgb;

    write_gbuffer(x, vec3(0.0), n, vec4(color, 1.0), u_pick_base + texelFetch(u_sphere_atom, v_sphere).r);
    out_index = uint(v_sphere + 1);
}
