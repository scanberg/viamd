#version 410 core
layout(location = 0) in vec4 a; uniform vec3 u_min; uniform float u_voxel; uniform ivec3 u_dim;
out VS { vec4 s; flat int slice; } O;
void main() { O.s = vec4((a.xyz - u_min) / u_voxel, a.w / u_voxel); O.slice = int(floor(O.s.z - O.s.w - 0.5)) + gl_InstanceID; }
