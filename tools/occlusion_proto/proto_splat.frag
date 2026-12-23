#version 410 core
flat in vec4 g; out vec4 o;
void main() { float d = length(vec3(gl_FragCoord.xy - g.xy, g.z)); o = vec4(clamp(0.5 + g.w - d, 0.0, 1.0)); }
