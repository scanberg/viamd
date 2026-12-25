// MEASURING THE RAY TRACING (main.cpp). Off unless VIAMD_RT_MEASURE is set, then the application makes images and quits:
//
//   VIAMD_RT_MEASURE="outdir;name:key=value,key=value;name2:..."
//
// For each name an image (name.png), and what the light was at its pixels (name.light, name.visibility: rgba32f, as
// md_gl_post_input_t::traced has them; name.layers: what the image of the translucent is scaled by, less 1) with the
// size and the matrices in name.view, once it has its samples. Keys:
//   rt        1: ray traced (default), 0: not
//   n         Samples per pixel in all, spp: of a frame, parts: of the image, one in each frame, bounces, blight (of the light those
//             pass on, 0 to 1), denoise,
//             prior (0: none of the screen space light)
//   shadows, ao   0: without the one or the other
//   dist, yaw, cx, cy, cz   The camera: this far from the middle of the atoms, or with `frame` of the box, turned, the middle moved
//   ortho     1: without perspective
//   turn      Degrees the camera turns in each of `steps` frames, to yaw, before n samples are taken there: after `before` samples of
//             where it began. zoom, pan: likewise closer by so much of the distance, and to the side by so many Å. carry: 0, nothing goes along; mpace: which of RAY_TRACING_PACES_MOVING, mscale:
//             pixels to one of the grid.
//             n 0, with quick: the last frame that turns
//   play      The trajectory plays in each of the `steps` frames, so many of its frames in a second of 60 of them, from `frame` on. In use
//             (live) as it does there, and with press by the key for it
//   shake     The atoms swing so many Å about where they are, in the frames of `steps`, without a trajectory: as a vibration does. hold 1:
//             they stay where they are in the last of them, for the n samples there
//   dof       1: depth of field, of `aperture` (default 1), with post 1 that of a view that moves. lx, ly: seen from that point of the
//             lens, in the unit disk, without any
//   surface   1: the G-buffer's normals and depth too (name.normal: rgba32f, as encoded there, name.depth: r32f)
//   jitter    1: the frames are jittered, as in use (default 0)
//   touch     1: the mouse moves before the view turns, as it does in use: a view that is left alone has longer frames
//   late      the view is touched so many ms after it has its samples, whatever is under way by then, as input comes. How long it takes
//             from there until the first turned image is made
//   blur      0: no motion blur. vsync 1: the frames wait for the display, as in use
//   seed      Other random numbers: what differs between two of them is noise
//   quick     1: no anti-aliasing or other means over frames, isosurface meshes neither, so that it is done with the last sample
//   time      1: the time of the tracing and filtering of a frame, waited for, is printed
//   live      1: no image, but how it is in use: as many samples a frame as there is time for, and how long until the scene is
//             left as it is (lazy rendering), and how many times it is drawn in the second after, which should be none. With steps:
//             the time of the frames in which the view turns too, and how long from there on
//   whole     1: with live and steps, the frames of the turn without what is waited for the display: all of the work, to its end on the GPU
//   profile   1: the times of the sections (gfx/profiler.h) in the last frames of the turn too, in name.csv. Of 100 steps or more
//   clear     1: the image without the background, which is transparent
//   gui       1: the image with the windows; mx, my: after a click there, to open a menu, and mx2, my2
// Unlisted ones are as they are without a workspace.

#include <map>
#include <numeric>
#include <string>
#include <vector>

struct Measurement {
    std::string name;
    std::map<std::string, double> keys;
    double get(const char* key, double value) const {
        auto it = keys.find(key);
        return it != keys.end() ? it->second : value;
    }
};

static struct {
    bool initialized = false, active = false;
    std::string out;
    std::vector<Measurement> list;
    size_t next = 0;
    double since = 0.0;
    std::vector<double> ms;
    double began = 0.0, settled = 0.0;      // live
    md_tick_t frame_began = 0;
    int    drawn = 0, drawn_settled = 0;    // times the scene was
    int    frames = 0;                      // of the application since it began
    int    turned = 0;                      // frames of the turn, -1: not yet begun
    md_tick_t touched = 0;                  // when the view had its samples (late)
    double answered = 0.0;
    std::vector<md_float3_t> rest;          // of the atoms (shake)
} measuring;

static const Measurement* measurement() {
    return measuring.active ? &measuring.list[measuring.next] : nullptr;
}

// Whether the view is to turn by now (late)
static bool measure_touched() {
    const Measurement* one = measurement();
    return one && measuring.turned < 0 && measuring.touched && md_tick_to_milliseconds(md_tick_now() - measuring.touched) >= one->get("late", 0);
}

static void measure_frame_end() {
    const Measurement* one = measurement();
    if (!one || one->get("whole", 0) == 0.0) return;
    glFinish();
    if (measuring.frame_began) measuring.ms.push_back(md_tick_to_milliseconds(md_tick_now() - measuring.frame_began));
    measuring.frame_began = 0;
}

static std::vector<std::string> measure_split(const std::string& s, char at) {
    std::vector<std::string> parts;
    size_t i = 0;
    while (i <= s.size()) {
        const size_t e = MD_MIN(s.find(at, i), s.size());
        if (e > i) parts.push_back(s.substr(i, e - i));
        i = e + 1;
    }
    return parts;
}

// The camera of one, so many frames before it is where it is to be
static void measure_view(ApplicationState* state, const Measurement& one, int before) {
    if (!(one.get("dist", 0) > 0.0) || state->mold.state.num_atoms == 0) return;
    md_float3_t c = md_float3_set((float)(one.get("cx", 0) - one.get("pan", 0) * before), (float)one.get("cy", 0), (float)one.get("cz", 0));
    const size_t n = state->mold.state.num_atoms;
    if (one.keys.count("frame")) {
        // The same view whatever the frame: of the middle of the box
        md_float3_t box = {0};
        md_unitcell_diag_extract_float(box.elem, &state->mold.state.unitcell);
        c = c + box * 0.5f;
    } else {
        for (size_t i = 0; i < n; ++i) c = c + state->mold.state.xyz[i] * (1.0f / (float)n);
    }
    c = md_float4x4_mul_float3(state->mold.unitcell_transform, c, 1.0f);
    const float dist = (float)(one.get("dist", 0) * pow(1.0 + one.get("zoom", 0), before)), yaw = (float)MD_DEG_TO_RAD(one.get("yaw", 0) - one.get("turn", 0) * before);
    auto& view = state->view.target;
    view.orientation = md_quat_t{0.0f, sinf(yaw * 0.5f), 0.0f, cosf(yaw * 0.5f)};
    view.distance = dist;
    view.position = c + view.orientation * md_float3_set(0.0f, 0.0f, dist);
    state->view.camera = view;
}

// Between frames: begins the next one when the last is saved
static void measure_update(ApplicationState* state) {
    auto& m = measuring;
    if (!m.initialized) {
        m.initialized = true;
        const char* env = getenv("VIAMD_RT_MEASURE");
        const std::vector<std::string> parts = env ? measure_split(env, ';') : std::vector<std::string>{};
        for (size_t i = 0; i < parts.size(); ++i) {
            if (i == 0) { m.out = parts[0]; continue; }
            Measurement one;
            const size_t colon = MD_MIN(parts[i].find(':'), parts[i].size());
            one.name = parts[i].substr(0, colon);
            if (colon < parts[i].size()) {
                for (const std::string& kv : measure_split(parts[i].substr(colon + 1), ',')) {
                    const size_t eq = kv.find('=');
                    if (eq != std::string::npos) one.keys[kv.substr(0, eq)] = atof(kv.c_str() + eq + 1);
                }
            }
            m.list.push_back(one);
        }
        m.since = ImGui::GetTime();
    }
    if (m.list.empty()) return;

    if (m.active) {
        const Measurement& current = m.list[m.next];
        m.frames += 1;
        const char* const click[2][2] = {{"mx", "my"}, {"mx2", "my2"}};
        for (int i = 0; i < 2; ++i) {
            if (!(current.get(click[i][0], 0) > 0.0)) continue;
            const int frame = m.frames - 12 * i;
            if (frame == 4)  ImGui::GetIO().AddMousePosEvent((float)current.get(click[i][0], 0), (float)current.get(click[i][1], 0));
            if (frame == 8)  ImGui::GetIO().AddMouseButtonEvent(0, true);
            if (frame == 10) ImGui::GetIO().AddMouseButtonEvent(0, false);
        }
        const int steps = (int)current.get("steps", 0);
        if (current.get("profile", 0) != 0.0) profiler::look();
        if (current.get("touch", 0) != 0.0 && m.turned < 0) ImGui::GetIO().AddMousePosEvent(200.0f + (float)(m.frames & 1), 200.0f);
        if (m.turned < 0 && m.touched == 0 && ray_tracing.traced.samples >= (int)current.get("before", 64)) {
            m.touched = md_tick_now();
        }
        if (m.turned == 1 && current.get("late", 0) > 0.0 && m.answered == 0.0) {
            glFinish();
            m.answered = md_tick_to_milliseconds(md_tick_now() - m.touched) - current.get("late", 0);
        }
        if (m.turned < steps && (m.turned >= 0 || measure_touched())) {
            m.turned += 1;
            if (m.turned == 0) m.turned = 1;
            if (const double shake = current.get("shake", 0); shake > 0.0) {
                const bool hold = current.get("hold", 0) != 0.0;
                md_system_state_t& atoms = state->mold.state;
                if (m.turned == 1) m.rest.assign(atoms.xyz, atoms.xyz + atoms.num_atoms);
                for (size_t i = 0; i < m.rest.size(); ++i) {
                    const float s = m.turned < steps || hold ? (float)(shake * sin(MD_MIN(m.turned, steps - 1) * 0.13)) : 0.0f, a = 2.4f * (float)i, z = 1.0f - 2.0f * fmodf(0.618f * (float)i, 1.0f), r = sqrtf(1.0f - z * z);
                    atoms.xyz[i].x = m.rest[i].x + s * r * cosf(a);
                    atoms.xyz[i].y = m.rest[i].y + s * r * sinf(a);
                    atoms.xyz[i].z = m.rest[i].z + s * z;
                }
                state->mold.dirty_gpu_buffers |= MolBit_DirtyPosition | (m.turned < steps ? 0 : MolBit_ClearVelocity);
            }
            measure_view(state, current, steps - m.turned);
            if (const double play = current.get("play", 0); play > 0.0) {
                if (current.get("live", 0) != 0.0) {
                    state->animation.fps  = (float)play;
                    if (current.get("press", 0) != 0.0) {
                        // Down in one frame, up in the next
                        if (m.turned == 1 || m.turned == steps - 2) ImGui::GetIO().AddKeyEvent(KEY_PLAY_PAUSE, true);
                        if (m.turned == 2 || m.turned == steps - 1) ImGui::GetIO().AddKeyEvent(KEY_PLAY_PAUSE, false);
                    } else {
                        state->animation.mode = m.turned < steps ? PlaybackMode::Playing : PlaybackMode::Stopped;
                    }
                } else {
                    state->animation.frame = current.get("frame", 0) + m.turned * play / 60.0;
                }
            }
            if (current.get("live", 0) != 0.0) {
                if (m.turned > 1 && current.get("whole", 0) == 0.0) m.ms.push_back(state->app.timing.delta_s * 1000.0);
                m.frame_began = md_tick_now();
                m.began = ImGui::GetTime();
                m.drawn = 0;
            }
            if (m.turned == steps && current.get("profile", 0) != 0.0) profiler_export_csv(state, md_str_from_cstr((m.out + "/" + current.name + ".csv").c_str()));
            if (m.turned == steps) state->visuals.ray_tracing.samples = (int)current.get("n", 256);
            state->render.image_valid = false;
        }
        if (!md_str_empty(state->screenshot.path_to_file)) return;
        if (m.list[m.next].get("live", 0) != 0.0) {
            const auto& lazy = state->render;
            const double now = ImGui::GetTime();
            if (m.settled == 0.0) {
                if (now - m.began > 60.0) { m.settled = now; printf("MEASURE %s: not settled in a minute\n", m.list[m.next].name.c_str()); }
                else if (m.drawn > 4 && lazy.traced && lazy.image_valid && lazy.settle_frames == 0 && lens_settled(state)) m.settled = now;
                m.drawn_settled = m.drawn;
                return;
            }
            if (now - m.settled < 1.0) return;
            printf("MEASURE %s: settled after %.2f s, %d samples, drawn %d times, then %d (%.1f ms a frame, slices of %d samples, in 1 of %d parts)\n", m.list[m.next].name.c_str(), m.settled - m.began,
                   ray_tracing.traced.samples, m.drawn_settled, m.drawn - m.drawn_settled, 1000.0 * (m.settled - m.began) / m.drawn_settled, RAY_TRACING_PACES[ray_tracing.still_view.pace].samples, RAY_TRACING_PACES[ray_tracing.still_view.pace].parts);
            if (steps > 0) printf("MEASURE %s: while it turned, at pace %d of %d\n", m.list[m.next].name.c_str(), ray_tracing.pace_moving.pace, (int)MD_COUNTOF(RAY_TRACING_PACES_MOVING) - 1);
            fflush(stdout);
        }
        if (!m.ms.empty()) {
            if (m.answered > 0.0) printf("MEASURE %s: turned %.1f ms after it was touched\n", m.list[m.next].name.c_str(), m.answered);
            if (m.ms.size() > 4) printf("MEASURE %s: the first %.1f %.1f %.1f %.1f ms\n", m.list[m.next].name.c_str(), m.ms[0], m.ms[1], m.ms[2], m.ms[3]);
            const size_t longest = (size_t)(std::max_element(m.ms.begin(), m.ms.end()) - m.ms.begin());
            const double mean = std::accumulate(m.ms.begin(), m.ms.end(), 0.0) / (double)m.ms.size();
            std::sort(m.ms.begin(), m.ms.end());
            printf("MEASURE %s: %.2f ms (median of %zu, mean %.2f, 95%% %.2f, longest %.2f, number %zu)\n", m.list[m.next].name.c_str(), m.ms[m.ms.size() / 2], m.ms.size(), mean, m.ms[m.ms.size() * 95 / 100], m.ms.back(), longest + 1);
            fflush(stdout);
        }
        m.active = false;
        m.next += 1;
    }
    // What is loaded has to be there first
    if (!file_queue_empty(&state->file_queue)) m.since = ImGui::GetTime();
    if (m.next == 0 && ImGui::GetTime() - m.since < 2.0) return;
    if (m.next == m.list.size()) {
        state->app.window.should_close = true;
        return;
    }

    const Measurement& one = m.list[m.next];
    m.active = true;
    state->app.window.vsync = one.get("vsync", 0) != 0.0;
    m.ms.clear();
    m.touched  = 0;
    m.answered = 0.0;
    raytrace::restart((int)one.get("seed", 0) * 10007);
    ray_tracing.traced = {};        // Else the view has only moved, and goes on with what the last one had
    auto& v = state->visuals;
    v.ray_tracing.enabled = one.get("rt", 1) != 0.0;
    state->view.mode = one.get("ortho", 0) != 0.0 ? CameraMode::Orthographic : CameraMode::Perspective;
    const int steps = (int)one.get("steps", 0);
    m.turned = steps > 0 ? -1 : 0;
    v.ray_tracing.samples = steps > 0 ? 100000 : (int)one.get("n", 256);
    v.ray_tracing.carry = one.get("carry", 1) != 0.0;
    v.ray_tracing.bounces = (int)one.get("bounces", 3);
    v.ray_tracing.bounce_light = (float)one.get("blight", raytrace::Settings{}.bounce_light);
    v.dof.enabled  = one.get("dof", 0) != 0.0;
    v.dof.aperture = (float)one.get("aperture", 1.0);
    state->view.lens = {(float)one.get("lx", 0), (float)one.get("ly", 0)};
    lens.off = one.get("post", 0) != 0.0;
    v.ray_tracing.denoise = one.get("denoise", 1) != 0.0;
    v.shadows.enabled = one.get("shadows", 1) != 0.0;
    v.ssao.enabled = one.get("ao", 1) != 0.0;
    const bool quick = one.get("quick", 0) != 0.0;
    v.anti_aliasing.enabled = !quick;
    v.occlusion_temporal    = !quick;
    v.temporal_aa.jitter  = one.get("jitter", 0) != 0.0;
    v.temporal_aa.motion_blur.enabled = one.get("blur", 1) != 0.0;
    const bool live = one.get("live", 0) != 0.0;
    ray_tracing.fixed_samples = live ? 0 : MD_MAX((int)one.get("spp", 1), 1);
    ray_tracing.fixed_parts   = MD_MAX((int)one.get("parts", 1), 1);
    ray_tracing.fixed_pace_moving = MD_CLAMP((int)one.get("mpace", 4), 0, (int)MD_COUNTOF(RAY_TRACING_PACES_MOVING) - 1);
    ray_tracing.fixed_scale_moving = (int)one.get("mscale", 0);
    ray_tracing.no_prior  = one.get("prior", 0) == 0.0;
    if (one.keys.count("frame")) state->animation.frame = one.get("frame", 0);
    measure_view(state, one, steps);
    state->view.camera = state->view.target;
    state->render.image_valid = false;
    m.began = ImGui::GetTime();
    m.settled = 0.0;
    m.drawn = 0;
    m.frames = 0;
    if (live) return;
    state->screenshot.hide_gui = one.get("gui", 0) == 0.0;
    state->screenshot.transparent = one.get("clear", 0) != 0.0;
    state->screenshot.res_x = 2720;
    state->screenshot.res_y = 1332;
    const std::string path = m.out + "/" + one.name + ".png";
    state->screenshot.path_to_file = md_alloc_str(state->allocator.persistent, md_str_from_cstr(path.c_str()));
}

static void measure_save(const ApplicationState* state, const char* extension, uint32_t texture, GLenum format = GL_RGBA) {
    std::vector<float> data((size_t)state->gbuffer.width * (size_t)state->gbuffer.height * (format == GL_RGBA ? 4 : 1));
    glBindTexture(GL_TEXTURE_2D, texture);
    glGetTexImage(GL_TEXTURE_2D, 0, format, GL_FLOAT, data.data());
    glBindTexture(GL_TEXTURE_2D, 0);
    if (FILE* f = fopen((measuring.out + "/" + measurement()->name + extension).c_str(), "wb")) {
        fwrite(data.data(), sizeof(float), data.size(), f);
        fclose(f);
    }
}

// The image is of the frame that is done, and does not wait for the mean of the isosurface meshes: that would be of later ones
static bool measure_quick() {
    const Measurement* one = measurement();
    return one && one->get("quick", 0) != 0.0;
}

static raytrace::Light measure_trace(ApplicationState* state, const IsoMeshSurfaces& meshes) {
    const Measurement* one = measurement();
    measuring.drawn += 1;
    if (!one || one->get("live", 0) != 0.0 || lens.on) return trace_light(state, meshes);

    const bool timed = one->get("time", 0) != 0.0;
    if (timed) glFinish();
    const md_tick_t t0 = md_tick_now();
    raytrace::Light light = trace_light(state, meshes);
    if (timed) glFinish();
    if (measuring.turned < (int)one->get("steps", 0)) {
        light.done = false;
        // Those of a frame that turns, all but the first of them
        if (timed && measuring.turned > 1) measuring.ms.push_back(md_tick_to_milliseconds(md_tick_now() - t0));
        return light;
    }
    // The image of a view that moves: this one, as it is
    if (one->get("steps", 0) > 0.0 && one->get("n", 256) == 0.0) light.done = true;
    // Of the frames that trace, but the first, which gives the scene
    if (timed && light.samples > ray_tracing.fixed_samples && !light.done && !one->get("steps", 0)) measuring.ms.push_back(md_tick_to_milliseconds(md_tick_now() - t0));

    if (light.done && light.light && state->render.settle_frames <= 1) {
        measure_save(state, ".light", light.light);
        measure_save(state, ".visibility", light.visibility);
        if (light.layers) measure_save(state, ".layers", light.layers);
        if (one->get("surface", 0) != 0.0) {
            measure_save(state, ".normal", state->gbuffer.normal);
            measure_save(state, ".depth", state->gbuffer.depth, GL_DEPTH_COMPONENT);
        }
        if (FILE* f = fopen((measuring.out + "/" + one->name + ".view").c_str(), "wb")) {
            const auto& m = state->view.param.matrix.curr;
            const int size[2] = {state->gbuffer.width, state->gbuffer.height};
            fwrite(size, sizeof(size), 1, f);
            fwrite(&m.view, sizeof(m.view), 1, f);
            fwrite(&m.proj, sizeof(m.proj), 1, f);
            fclose(f);
        }
    }
    return light;
}
