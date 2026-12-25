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

uniform sampler2D u_sum;        // Light, and how much of the background is hidden, the light by that
uniform sampler2D u_image;      // Display colors, and how much of the background they hide (display.frag of mdlib)
uniform float u_count;          // How many images the sum is of
uniform float u_share;          // PASS_DRAW: how much of the mean over the image
uniform vec3  u_background;     // of the images

out vec4 out_frag;

const float GAMMA = 2.2;

void main() {
    ivec2 p = ivec2(gl_FragCoord.xy);
    vec4 sum   = texelFetch(u_sum, p, 0);
    vec4 image = texelFetch(u_image, p, 0);
    // The mean is of what is in the images without the background, which is put behind it again
#if PASS == PASS_ADD
    vec3 color = max(image.rgb - u_background * (1.0 - image.a), vec3(0.0)) / max(image.a, 1.0e-4);
    out_frag   = vec4(pow(color, vec3(GAMMA)) * image.a, image.a);
    if (u_count > 0.0) out_frag += sum;
#else
    float a    = sum.a / max(u_count, 1.0);
    vec3 color = pow(sum.rgb / max(sum.a, 1.0e-4), vec3(1.0 / GAMMA));
    out_frag   = u_share > 0.0 ? mix(image, vec4(mix(u_background, color, a), a), u_share) : image;
#endif
}

#endif
