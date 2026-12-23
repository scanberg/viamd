#version 410 core

// The mean of images of display colors, as light (gfx/lens_mean.h)

#define PASS_ADD  0
#define PASS_DRAW 1
#define PASS_COPY 2             // What is picked, and the depth

#if PASS == PASS_COPY

uniform usampler2D u_pick;
uniform sampler2D  u_depth;

out uint out_pick;

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy);
    out_pick     = texelFetch(u_pick, p, 0).r;
    gl_FragDepth = texelFetch(u_depth, p, 0).r;
}

#else

uniform sampler2D u_sum;        // Light, and how many images it is of
uniform sampler2D u_image;
uniform float u_share;          // PASS_ADD: 0: the sum begins with the image. PASS_DRAW: how much of the mean over the image

out vec4 out_frag;

const float GAMMA = 2.2;

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy);
    vec4 sum   = texelFetch(u_sum, p, 0);
    vec3 image = texelFetch(u_image, p, 0).rgb;
#if PASS == PASS_ADD
    out_frag = vec4(pow(image, vec3(GAMMA)), 1.0);
    if (u_share > 0.0) out_frag += sum;
#else
    out_frag = vec4(u_share > 0.0 ? mix(image, pow(sum.rgb / max(sum.a, 1.0), vec3(1.0 / GAMMA)), u_share) : image, 1.0);
#endif
}

#endif
