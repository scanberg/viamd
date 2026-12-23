#version 410 core
uniform sampler3D u_field; uniform mat4 u_world_to_tex; uniform vec3 u_min; uniform float u_voxel, u_iso, u_scale, u_alpha, u_sigma; uniform int u_z; out vec4 o;
float f(vec3 w) { vec3 t = (u_world_to_tex * vec4(w, 1)).xyz; return any(lessThan(t, vec3(0))) || any(greaterThan(t, vec3(1))) ? 0.0 : textureLod(u_field, t, 0.0).r; }
void main() { vec3 w = u_min + (vec3(gl_FragCoord.xy, float(u_z) + 0.5)) * u_voxel; float h = 0.5 * u_voxel;
  vec3 g = vec3(f(w + vec3(h,0,0)) - f(w - vec3(h,0,0)), f(w + vec3(0,h,0)) - f(w - vec3(0,h,0)), f(w + vec3(0,0,h)) - f(w - vec3(0,0,h)));
  float ds = (f(w) - u_iso) / max(length(g), 1e-6);
  if (u_alpha < 1.0) { o = vec4(max(0.0, 1.0 - abs(ds)) * -log(1.0 - u_alpha) / u_sigma); return; }
  o = vec4(clamp(0.5 + (f(w) - u_iso) / max(length(g), 1e-6), 0.0, 1.0) * u_scale); }
