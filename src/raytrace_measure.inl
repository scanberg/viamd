// MEASURING THE RAY TRACING (main.cpp, tools/raytrace). Off unless VIAMD_RT_MEASURE is set, then the application makes images and quits:
//
//   VIAMD_RT_MEASURE="outdir;name:key=value,key=value;name2:..."
//
// For each name an image (outdir/name.png) once it has its samples, or the time it takes. Keys:
//   rt        1: ray traced (default), 0: not
//   n         Samples per pixel in all (256), one in each frame
//   bounces   (3)
//   dist, yaw The camera: this far from the middle of the atoms, or with `frame` of the box, and turned
//   steps     In so many frames something moves, after `before` samples (64) of how it was, and before the n:
//     turn      the camera, by so many degrees in each, to yaw
//     play      the trajectory, by so many of its frames in 60 of them, from `frame` on
//     shake     the atoms, by up to so many Å from where they are, as in a vibration
//     mpace     which of RAY_TRACING_PACES_MOVING (4), unless live
//             With n 0 and quick the image is of the last of them
//   dof       1: depth of field, of `aperture` (1)
//   jitter    1: the frames are jittered, as in use (0)
//   seed      Other random numbers: what differs between two of them is noise
//   quick     1: no anti-aliasing or other means over frames, isosurface meshes neither, so that it is done with the last sample
//   clear     1: the image without the background, which is transparent
//   live      1: no image, but how it is in use, with as many samples in a frame as there is time for: how long the frames take in which
//             something moves, to the end of their work on the GPU, and how long it is until the scene is left as it is (lazy
//             rendering). How many times it is drawn in the second after should be none
// Unlisted ones are as they are without a workspace.

#include <map>
#include <numeric>
#include <string>
#include <vector>

struct Measurement {
    std::string name;
    std::map<std::string, double> keys;
    double get(const char* key, double value = 0.0) const {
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
    int    step = 0;                        // of those in which something moves, -1: not yet begun
    std::vector<md_float3_t> rest;          // of the atoms (shake)
    // live
    std::vector<double> ms;
    md_tick_t frame_began = 0;
    double began = 0.0, settled = 0.0;
    int    drawn = 0, drawn_settled = 0;    // times the scene was
} measuring;

static const Measurement* measurement() {
    return measuring.active ? &measuring.list[measuring.next] : nullptr;
}

// The image is of the frame that is done, and does not wait for the mean of the isosurface meshes: that would be of later ones
static bool measure_quick() {
    const Measurement* one = measurement();
    return one && one->get("quick") != 0.0;
}

static void measure_frame_end() {
    const Measurement* one = measurement();
    if (!one || one->get("live") == 0.0) return;
    glFinish();         // Those before the first too, or their work would be in its time
    if (measuring.frame_began) measuring.ms.push_back(md_tick_to_milliseconds(md_tick_now() - measuring.frame_began));
    measuring.frame_began = 0;
}

static raytrace::Light measure_trace(ApplicationState* state, const IsoMeshSurfaces& meshes) {
    raytrace::Light light = trace_light(state, meshes);
    measuring.drawn += 1;
    const Measurement* one = measurement();
    if (one && one->get("live") == 0.0 && !lens.on) {
        if (measuring.step < (int)one->get("steps")) light.done = false;
        else if (one->get("steps") > 0.0 && one->get("n", 256) == 0.0) light.done = true;
    }
    return light;
}

static std::vector<std::string> measure_split(const std::string& s, char at) {
    std::vector<std::string> parts;
    for (size_t i = 0; i <= s.size();) {
        const size_t e = MD_MIN(s.find(at, i), s.size());
        if (e > i) parts.push_back(s.substr(i, e - i));
        i = e + 1;
    }
    return parts;
}

// The camera of one, so many frames before it is where it is to be
static void measure_view(ApplicationState* state, const Measurement& one, int before) {
    const size_t n = state->mold.state.num_atoms;
    const float  dist = (float)one.get("dist"), yaw = (float)MD_DEG_TO_RAD(one.get("yaw") - one.get("turn") * before);
    if (!(dist > 0.0f) || n == 0) return;
    md_float3_t c = {};
    if (one.keys.count("frame")) {
        // The same view whatever the frame: of the middle of the box
        md_unitcell_diag_extract_float(c.elem, &state->mold.state.unitcell);
        c = c * 0.5f;
    } else {
        for (size_t i = 0; i < n; ++i) c = c + state->mold.state.xyz[i] * (1.0f / (float)n);
    }
    c = md_float4x4_mul_float3(state->mold.unitcell_transform, c, 1.0f);
    auto& view = state->view.target;
    view.orientation = md_quat_t{0.0f, sinf(yaw * 0.5f), 0.0f, cosf(yaw * 0.5f)};
    view.distance = dist;
    view.position = c + view.orientation * md_float3_set(0.0f, 0.0f, dist);
    state->view.camera = view;
}

// One of the frames in which something moves
static void measure_step(ApplicationState* state, const Measurement& one, int steps) {
    auto& m = measuring;
    const bool live = one.get("live") != 0.0;
    m.step = MD_MAX(m.step + 1, 1);
    measure_view(state, one, steps - m.step);
    if (const double shake = one.get("shake"); shake > 0.0) {
        md_system_state_t& atoms = state->mold.state;
        if (m.step == 1) m.rest.assign(atoms.xyz, atoms.xyz + atoms.num_atoms);
        const float s = m.step < steps ? (float)(shake * sin(m.step * 0.13)) : 0.0f;
        for (size_t i = 0; i < m.rest.size(); ++i) {
            const float a = 2.4f * (float)i, z = 1.0f - 2.0f * fmodf(0.618f * (float)i, 1.0f), r = sqrtf(1.0f - z * z);
            atoms.xyz[i].x = m.rest[i].x + s * r * cosf(a);
            atoms.xyz[i].y = m.rest[i].y + s * r * sinf(a);
            atoms.xyz[i].z = m.rest[i].z + s * z;
        }
        state->mold.dirty_gpu_buffers |= MolBit_DirtyPosition | (m.step < steps ? 0 : MolBit_ClearVelocity);
    }
    if (const double play = one.get("play"); play > 0.0) {
        if (live) {
            state->animation.fps  = (float)play;
            state->animation.mode = m.step < steps ? PlaybackMode::Playing : PlaybackMode::Stopped;
        } else {
            state->animation.frame = one.get("frame") + m.step * play / 60.0;
        }
    }
    if (live) {
        m.frame_began = md_tick_now();
        m.began = ImGui::GetTime();
        m.drawn = 0;
    }
    if (m.step == steps) state->visuals.ray_tracing.samples = (int)one.get("n", 256);
    state->render.image_valid = false;
}

// Whether the one there is is done, of which the times are printed
static bool measure_done(const ApplicationState* state, const Measurement& one) {
    auto& m = measuring;
    if (one.get("live") == 0.0) return !screenshot_pending(state);
    const double now = ImGui::GetTime();
    if (m.settled == 0.0) {
        const auto& lazy = state->render;
        const bool settled = m.drawn > 4 && lazy.traced && lazy.image_valid && lazy.settle_frames == 0 && lens_settled(state);
        if (settled || now - m.began > 60.0) m.settled = now;
        m.drawn_settled = m.drawn;
        return false;
    }
    if (now - m.settled < 1.0) return false;
    printf("MEASURE %s: settled after %.2f s, %d samples, drawn %d times, then %d\n", one.name.c_str(), m.settled - m.began, ray_tracing.traced.samples, m.drawn_settled, m.drawn - m.drawn_settled);
    if (!m.ms.empty()) {
        const double mean = std::accumulate(m.ms.begin(), m.ms.end(), 0.0) / (double)m.ms.size();
        const size_t longest = (size_t)(std::max_element(m.ms.begin(), m.ms.end()) - m.ms.begin()) + 1;
        std::sort(m.ms.begin(), m.ms.end());
        printf("MEASURE %s: %.2f ms (median of %zu, mean %.2f, 95%% %.2f, longest %.2f, number %zu) at pace %d of %d\n", one.name.c_str(), m.ms[m.ms.size() / 2], m.ms.size(), mean, m.ms[m.ms.size() * 95 / 100],
               m.ms.back(), longest, ray_tracing.pace_moving.pace, (int)MD_COUNTOF(RAY_TRACING_PACES_MOVING) - 1);
    }
    fflush(stdout);
    return true;
}

static void measure_begin(ApplicationState* state, const Measurement& one) {
    auto& m = measuring;
    const bool live = one.get("live") != 0.0, quick = one.get("quick") != 0.0;
    const int  steps = (int)one.get("steps");
    raytrace::restart((int)one.get("seed") * 10007);
    ray_tracing.traced = {};        // Else the view has only moved, and goes on with what the last one had
    ray_tracing.fixed_pace_moving = live ? -1 : MD_CLAMP((int)one.get("mpace", 4), 0, (int)MD_COUNTOF(RAY_TRACING_PACES_MOVING) - 1);
    auto& v = state->visuals;
    v.ray_tracing.enabled = one.get("rt", 1) != 0.0;
    v.ray_tracing.samples = steps > 0 ? 100000 : (int)one.get("n", 256);
    v.ray_tracing.bounces = (int)one.get("bounces", 3);
    v.dof.enabled  = one.get("dof") != 0.0;
    v.dof.aperture = (float)one.get("aperture", 1.0);
    v.shadows.enabled = v.ssao.enabled = true;
    v.anti_aliasing.enabled = !quick;
    v.occlusion_temporal    = !quick;
    v.temporal_aa.jitter    = one.get("jitter") != 0.0;
    state->app.window.vsync = false;
    state->view.mode = CameraMode::Perspective;
    if (one.keys.count("frame")) state->animation.frame = one.get("frame");
    measure_view(state, one, steps);
    state->render.image_valid = false;
    m.step = steps > 0 ? -1 : 0;
    m.ms.clear();
    m.began = ImGui::GetTime();
    m.settled = 0.0;
    m.drawn = 0;
    if (live) return;
    state->screenshot.hide_gui = true;
    state->screenshot.transparent = one.get("clear") != 0.0;
    state->screenshot.res_x = 2720;
    state->screenshot.res_y = 1332;
    const std::string path = m.out + "/" + one.name + ".png";
    state->screenshot.path_to_file = md_alloc_str(state->allocator.persistent, md_str_from_cstr(path.c_str()));
}

// Between frames
static void measure_update(ApplicationState* state) {
    auto& m = measuring;
    if (!m.initialized) {
        m.initialized = true;
        const char* env = getenv("VIAMD_RT_MEASURE");
        const std::vector<std::string> parts = env ? measure_split(env, ';') : std::vector<std::string>{};
        for (size_t i = 1; i < parts.size(); ++i) {
            const size_t colon = MD_MIN(parts[i].find(':'), parts[i].size());
            Measurement one = {.name = parts[i].substr(0, colon)};
            for (const std::string& kv : measure_split(parts[i].substr(MD_MIN(colon + 1, parts[i].size())), ',')) {
                const size_t eq = kv.find('=');
                if (eq != std::string::npos) one.keys[kv.substr(0, eq)] = atof(kv.c_str() + eq + 1);
            }
            m.list.push_back(one);
        }
        if (!parts.empty()) m.out = parts[0];
        m.since = ImGui::GetTime();
    }
    if (m.list.empty()) return;

    if (const Measurement* one = measurement()) {
        // Until the view turns the mouse moves, as it does in use: a view that is left alone has longer frames
        if (m.step < 0) ImGui::GetIO().AddMousePosEvent(200.0f + (float)(m.drawn & 1), 200.0f);
        const int steps = (int)one->get("steps");
        if (m.step < steps && (m.step >= 0 || ray_tracing.traced.samples >= (int)one->get("before", 64))) measure_step(state, *one, steps);
        if (!measure_done(state, *one)) return;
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
    m.active = true;
    measure_begin(state, m.list[m.next]);
}
