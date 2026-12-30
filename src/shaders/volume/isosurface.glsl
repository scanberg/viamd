// What the isosurface raycaster is given, put between the #version and the text of isosurface.frag (and after its defines). The
// shading and the isolines come after this, from mdlib (md_gl_surface_glsl): they are those of the meshes, so a surface looks
// alike, whichever of them draws it. The lights and the model of it are in the block here.

#ifndef MAX_ISO
#define MAX_ISO 8
#endif

layout(std140) uniform IsoUniforms {
    mat4  u_clip_to_model;      // inverse(proj * view * model)
    mat4  u_model_to_view;
    mat4  u_grad_offsets;       // columns 0-2: model space offsets for one voxel along view x, y, z

    vec3  u_clip_min;
    float u_pad0;
    vec3  u_clip_max;
    float u_use_depth;

    vec3  u_sky_radiance;       // the environment above the horizon of the view (y > 0)
    float u_roughness;
    vec3  u_dir_radiance;       // the key light: irradiance at normal incidence
    float u_F0;
    vec3  u_light_dir;          // toward the key light, view space, normalized
    float u_field_beg;

    vec2  u_inv_res;
    float u_field_inv_ext;
    float u_optical_scale;      // optical density -> extinction per world unit

    float u_use_proxy;          // u_tex_entry / u_tex_exit hold the block proxy depths
    float u_entry_from_near;    // the near plane cuts the volume: rays start there, not at the proxy entry
    float u_pad1;

    vec3  u_ground_radiance;    // the environment below the horizon of the view
    float u_basic;              // 1: shade_basic, the basic model of the compose pass; the radiances are unused

    float u_basic_ambient;
    float u_basic_specular;
    float u_linear_colors;      // 1: the colours are linear reflectances, 0: sRGB (as in the compose pass)
    float u_basic_light;        // of the basic model, which only has the direction of the key light
};

#define SURFACE_UNIFORMS

uniform float u_iso_values[MAX_ISO];
uniform vec4  u_iso_colors[MAX_ISO];
uniform float u_iso_tau[MAX_ISO];
uniform int   u_iso_count;

uniform sampler3D u_tex_volume;
uniform sampler2D u_tex_depth;
uniform sampler2D u_tex_entry;  // nearest depth of the block proxy, 1 where there is none
uniform sampler2D u_tex_exit;   // farthest depth of the block proxy, 0 where there is none

#if defined(USE_COLOR_VOLUME)
uniform sampler3D u_tex_color_volume;
#elif defined(USE_FIELD)
// A scalar field over the density volume's box (at its own resolution, sampled by the same
// normalised coordinates) and the colour map it is shown through
uniform sampler3D u_tex_field;
uniform sampler2D u_tex_field_colormap;
#endif
