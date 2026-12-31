#include <core/md_compiler.h>

#if MD_COMPILER_MSVC
#   ifndef _CRT_SECURE_NO_WARNINGS
#       define _CRT_SECURE_NO_WARNINGS
#   endif
#   pragma warning( disable : 26812 4244 )
#endif

#define IMGUI_DEFINE_MATH_OPERATORS

#include <md_infer.h>
#include <md_element.h>
#include <core/md_spatial_acc.h>
#include <core/md_geom.h>
#include <md_gl.h>
#include <md_system.h>
#include <md_run.h>
#include <md_xvg.h>
#include <md_csv.h>
#include <md_lammps.h>
#include <md_pdb.h>
#include <md_gto_int.h>

#include <core/md_log.h>
#include <core/md_str.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_tracking_allocator.h>
#include <core/md_simd.h>
#include <core/md_os.h>
#include <core/md_file.h>
#include <core/md_path.h>
#include <core/md_unit.h>
#include <core/md_writer.h>
#include <core/md_parse.h>
#include <core/md_hash.h>
#include <core/md_vec_math.h>

#include <gfx/gl.h>
#include <gfx/gl_utils.h>
#include <gfx/camera.h>
#include <gfx/camera_utils.h>
#include <gfx/volumerender_utils.h>
#include <gfx/raytrace_surfaces.h>
#include <gfx/lens_mean.h>
#include <iso_meshes.h>
#include <density_cache.h>
#include <es_planes.h>
#include <surface_field.h>
#include <md_gto_iso.h>

#include <resource_path.h>
#include <app_settings.h>
#include <display_units.h>
#include <imgui_widgets.h>
#include <property_grid.h>
#include <implot_widgets.h>
#include <plot_input.h>
#include <task_system.h>
#include <color_utils.h>
#include <image.h>

#include <imgui.h>
#include <imgui_internal.h>

#include <implot.h>
#include <implot_internal.h>

#include <stdio.h>
#include <cmath>
#include <string>

#include <viamd.h>
#include <representation.h>
#include <timeline_periods_ui.h>
#include <frame_axis.h>
#include <plot_periodic.h>
#include <script_reference.h>
#include <script_suggestions.h>
#include <viamd_event.h>
#include <window_menu.h>
#include <event.h>

#define COMPILATION_TIME_DELAY_IN_SECONDS 1.0
#define NOTIFICATION_DISPLAY_TIME_IN_SECONDS 5.0
#define MEASURE_EVALUATION_TIME 1
#define VIAMD_RECOMPUTE_ORBITAL_PER_FRAME 0
// What a frame spends advancing the step jobs, all of them (task_system::poll): issuing the next pieces of the work on
// the GPU, whose pieces are the GPU's time, this is the frame's
#define STEP_JOBS_BUDGET_MS 6.0

// Global data for application
// Grows mask by the atoms within radius (Angstrom) of those it holds, within viable_mask when given
static void mask_grow_by_radius(md_bitmask_t* mask, const md_system_state_t* state, double radius, const md_bitset_t* viable_mask) {
    MD_ASSERT(mask);
    MD_ASSERT(state);
    if (radius <= 0.0) return;
    md_temp_scope_t temp = md_temp_begin_avoid(mask->alloc);
    md_allocator_i* temp_arena = md_temp_allocator(temp);

    size_t num_indices = md_bitmask_count(mask);
    if (num_indices > 0) {
        int32_t* indices = (int32_t*)md_temp_alloc(temp, num_indices * sizeof(int32_t));
        num_indices = md_bitset_iter_extract_indices(indices, num_indices, md_bitmask_iter(mask));

        int32_t* viable_indices = 0;
        size_t viable_count = state->num_atoms;
        if (viable_mask) {
            md_bitset_t temp_mask = md_bitset_andnot(*viable_mask, md_bitmask_view(mask), temp_arena);
            const size_t count = md_bitset_count(temp_mask);
            viable_indices = (int32_t*)md_temp_alloc(temp, count * sizeof(int32_t));
            viable_count = md_bitset_iter_extract_indices(viable_indices, count, md_bitset_iter(temp_mask));
        }
        if (viable_count > 0) {
            md_spatial_acc_t acc = {};
            acc.alloc = temp_arena;
            md_spatial_acc_desc_t desc = {};
            desc.xyz      = (const float*)state->xyz;
            desc.stride   = sizeof(md_float3_t);
            desc.idx      = viable_indices;
            desc.count    = viable_count;
            desc.cutoff   = radius;
            desc.unitcell = &state->unitcell;
            // The points by atom index: through the index where there is one; without one they are all the atoms,
            // whose positions are their atom indices already (and the flag without an index is an error)
            desc.flags = viable_indices ? MD_SPATIAL_ACC_FLAG_USE_SOURCE_IDX : MD_SPATIAL_ACC_FLAG_NONE;
            md_spatial_acc_init(&acc, &desc);

            auto set_bits = [](const uint32_t*, const uint32_t* j_idx, const float*, size_t num_pairs, void* user) {
                md_bitmask_set_indices((md_bitmask_t*)user, j_idx, num_pairs);
            };
            md_spatial_acc_for_each_external_vs_internal_pair_within_cutoff(&acc, (const float*)state->xyz, sizeof(md_float3_t), indices, num_indices, radius, set_bits, mask, MD_SPATIAL_ACC_FLAG_NONE);
        }
    }
    md_temp_end(temp);
}

static md_allocator_i* frame_alloc = 0; // Linear allocator for scratch data which only is valid for the frame and then is reset
static md_allocator_i* persistent_alloc = 0;


// The main view's isosurface meshes: the running mean of their frames, and whether it has
// converged (the view is made until it has)
static md_gl_surfaces_history_t iso_mesh_history;
static bool iso_mesh_converged = true;

// Made, or made again
static void init_shaders(ApplicationState* state) {
    md_gl_post_destroy(state->gl.post);
    md_gl_post_history_destroy(state->gl.history);
    md_gl_surfaces_destroy(state->gl.surfaces);
    state->gl.post     = md_gl_post_create();
    state->gl.surfaces = md_gl_surfaces_create();
    state->gl.history  = md_gl_post_history_create();
}

// The image the scene is made into and kept in, of the size of the view
static void image_free(ApplicationState* state) {
    if (state->image.fbo) glDeleteFramebuffers(1, &state->image.fbo);
    if (state->image.tex) glDeleteTextures(1, &state->image.tex);
    state->image = {};
    state->render.image_valid = false;
}

static void image_resize(ApplicationState* state, int width, int height, bool matte = false) {
    if (state->image.width == width && state->image.height == height && state->image.matte == matte) return;
    image_free(state);
    glGenTextures(1, &state->image.tex);
    glBindTexture(GL_TEXTURE_2D, state->image.tex);
    glTexImage2D(GL_TEXTURE_2D, 0, matte ? GL_RGBA16F : GL_RGB10_A2, width, height, 0, GL_RGBA, GL_FLOAT, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glBindTexture(GL_TEXTURE_2D, 0);
    glGenFramebuffers(1, &state->image.fbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, state->image.fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, state->image.tex, 0);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, 0);
    state->image.width  = width;
    state->image.height = height;
    state->image.matte  = matte;
}

// What Evaluate would do with the script as it is in the editor (script::plan): how each of its properties
// stands against what is evaluated, and so how what is shown stands against what the script now says
struct ScriptPlan {
    bool valid = false;         // the editor's script compiles, and there are frames to evaluate
    bool running = false;       // an evaluation is running
    bool same = false;          // the editor's script is the one evaluated
    bool changes = false;       // Evaluate would change which properties there are, or what they are called
    const script::Plan* props = nullptr;            // one per property of the editor's script
    const md_str_t* names = nullptr;
    size_t   num_props = 0;
    uint32_t num_frames = 0;
    uint32_t num_pending = 0;   // the frames Evaluate would evaluate
};

static ScriptPlan script_plan(const ApplicationState& state, md_allocator_i* alloc) {
    ScriptPlan plan;
    const script::Program* ir = state.script.ir;
    plan.num_frames = (uint32_t)run_num_frames(&state);
    plan.valid = script::valid(ir) && plan.num_frames > 0;
    plan.running = state.tasks.evaluate.running();
    if (!plan.valid) return plan;

    plan.same = state.script.eval && ir == state.script.eval_ir;
    plan.num_props = script::num_outputs(ir);
    plan.names = script::output_names(ir);
    script::Plan* props = (script::Plan*)md_alloc(alloc, MD_MAX(plan.num_props, 1) * sizeof(script::Plan));
    md_bitset_t pending = md_bitset_empty_set();
    if (!script::plan(props, plan.num_props, &pending, state.script.eval, ir, plan.num_frames, alloc)) {
        plan.valid = false;
        return plan;
    }
    plan.props = props;
    plan.num_pending = (uint32_t)md_bitset_count(pending);

    // A property gone, or renamed, changes what is shown without anything to evaluate
    const size_t num_evaluated = state.script.eval ? script::eval_num_outputs(state.script.eval) : 0;
    plan.changes = num_evaluated != plan.num_props;
    for (size_t i = 0; i < plan.num_props; ++i) {
        plan.changes |= props[i].status != script::Status::Held || !md_str_eq(props[i].from, plan.names[i]);
    }
    return plan;
}

// How property i of the plan stands, as a line of text
static void script_plan_describe(char* buf, size_t cap, const ScriptPlan& plan, size_t i) {
    const script::Plan& p = plan.props[i];
    const md_str_t name = plan.names[i];
    switch (p.status) {
    case script::Status::New:
        snprintf(buf, cap, MD_STR_FMT ": not evaluated yet, %u frames to evaluate", MD_STR_ARG(name), p.num_pending);
        break;
    case script::Status::Changed:
        snprintf(buf, cap, MD_STR_FMT ": changed since it was evaluated, %u frames to evaluate", MD_STR_ARG(name), p.num_pending);
        break;
    case script::Status::Held: {
        char from[96] = "";
        if (!md_str_eq(p.from, name)) snprintf(from, sizeof(from), ", computed as " MD_STR_FMT " was", MD_STR_ARG(p.from));
        if (p.num_pending == 0) {
            snprintf(buf, cap, MD_STR_FMT ": up to date%s", MD_STR_ARG(name), from);
        } else if (p.num_frames < plan.num_frames) {
            snprintf(buf, cap, MD_STR_FMT ": %u of %u frames evaluated%s", MD_STR_ARG(name), p.num_frames, plan.num_frames, from);
        } else {
            snprintf(buf, cap, MD_STR_FMT ": %u frames to add or take out over periods%s", MD_STR_ARG(name), p.num_pending, from);
        }
        break;
    }
    }
}

// A mark beside the line a property is named on: how it stands. It is also a handle on the property, which is dragged
// from it into the window which shows its kind.
struct ScriptGutterMark {
    int line;
    script::Status status;
    float done;                 // the fraction of what it needs which it holds
    char text[160];
    char ident[64];
    uint32_t kinds;             // script::OUTPUT_*
};

static void draw_script_gutter_mark(ApplicationState* app, const TextEditor::Decorator& d, const ScriptGutterMark& m) {
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const ImVec2 p0 = ImGui::GetCursorScreenPos();
    const ImVec2 c  = p0 + ImVec2(d.width * 0.5f, d.height * 0.5f);
    const float  r  = d.glyphSize.y * 0.26f;
    const ImU32 green = IM_COL32(90, 200, 110, 255);
    const ImU32 amber = IM_COL32(240, 170, 60, 255);
    const ImU32 gray  = IM_COL32(150, 150, 150, 255);
    switch (m.status) {
    case script::Status::New:
        dl->AddCircle(c, r, gray, 0, 1.5f);
        break;
    case script::Status::Changed:
        dl->AddCircleFilled(c, r, amber);
        break;
    case script::Status::Held:
        if (m.done >= 1.0f) {
            dl->AddCircleFilled(c, r, green);
        } else {
            // How much of it there is, as a slice
            dl->AddCircle(c, r, green, 0, 1.5f);
            if (m.done > 0.0f) {
                dl->PathLineTo(c);
                dl->PathArcTo(c, r, -IM_PI * 0.5f, -IM_PI * 0.5f + 2.0f * IM_PI * m.done);
                dl->PathFillConvex(green);
            }
        }
        break;
    }

    // A matrix goes to the heatmaps, a temporal property to a timeline (which a distribution takes as well), a
    // distribution to a distribution, a volume to the density volume
    const char* dnd_type = nullptr;
    const char* hint = "";
    if (m.kinds & script::OUTPUT_MATRIX) {
        dnd_type = HEATMAP_SERIES_DND;
        hint = "Drag into the Heatmaps window";
    } else if (m.kinds & script::OUTPUT_TEMPORAL) {
        dnd_type = TIMELINE_SERIES_DND;
        hint = "Drag into a Timelines or Distributions subplot";
    } else if (m.kinds & script::OUTPUT_DISTRIBUTION) {
        dnd_type = DISTRIBUTION_SERIES_DND;
        hint = "Drag into a Distributions subplot";
    } else if (m.kinds & script::OUTPUT_VOLUME) {
        dnd_type = VOLUME_SERIES_DND;
        hint = "Drag into the Density Volume";
    }
    ImGui::InvisibleButton("##mark", ImVec2(d.width, d.height));
    if (dnd_type && ImGui::BeginDragDropSource()) {
        char path[SERIES_PATH_CAP];
        snprintf(path, sizeof(path), "script/%s", m.ident);
        const SeriesKey key = series_key(SeriesSource_Script, md_str_from_cstr(path));
        char label[96];
        series_label(label, sizeof(label), app, key);
        series_set_drag_payload(dnd_type, key, -1, label, series_default_color(app, key));
        ImGui::EndDragDropSource();
    } else if (ImGui::IsItemHovered()) {
        ImGui::SetTooltip("%s%s%s", m.text, hint[0] ? "\n" : "", hint);
    }
}

static void update_view_param(ApplicationState* state);
// The transforms of the copies of the scene the periodic images show (view.periodic_transforms)
static void compute_periodic_transforms(md_array(md_float4x4_t)* transforms, const ApplicationState& state, md_allocator_i* alloc);

// The lowest render scale offered: below half, too little of the detail is left to rebuild
static constexpr float RENDER_SCALE_MIN = 0.5f;

// The range of the shadows' softness, the light's angular radius (degrees): from about the sun's to a large softbox's
static constexpr float SHADOW_SOFTNESS_MIN = 0.5f;
static constexpr float SHADOW_SOFTNESS_MAX = 20.0f;

// The G-buffer's size for an image shown of out_w x out_h: the render scale of each side, at least a pixel
static void render_size(const ApplicationState* state, uint32_t out_w, uint32_t out_h, uint32_t* w, uint32_t* h) {
    const float s = MD_CLAMP(state->settings.render_scale, RENDER_SCALE_MIN, 1.0f);
    *w = MD_MAX((uint32_t)(out_w * s + 0.5f), 1U);
    *h = MD_MAX((uint32_t)(out_h * s + 0.5f), 1U);
}

// The lengths of the jitter offered (Visuals > Anti-Aliasing): powers of two, so that each divides the isosurface
// meshes' mean of MD_GL_SURFACES_MAX_FRAMES frames (every position weighs the same in it) and the sequence's x (Halton, base
// 2) is stratified. The TAA's history of a still view (feedback_max 0.95) weighs about the last 30 frames: of the
// positions of a cycle it averages about 8 at 8, 15 at 16, 26 at 32, 36 at 64, and 39 at most. The meshes' mean gains
// up to 128.
static const int jitter_samples_options[] = {8, 16, 32, 64, 128};
static const char* jitter_samples_names[] = {"8 samples", "16 samples", "32 samples", "64 samples", "128 samples"};
static_assert(MD_GL_SURFACES_MAX_FRAMES % JITTER_SEQUENCE_MAX == 0, "Each length divides the meshes' mean");

// The option nearest to n (a file can hold anything), by its index
static int jitter_samples_index(int n) {
    int best = 0;
    for (int i = 1; i < (int)MD_COUNTOF(jitter_samples_options); ++i) {
        if (abs(jitter_samples_options[i] - n) < abs(jitter_samples_options[best] - n)) best = i;
    }
    return best;
}

// The jitter's positions: temporal_aa.jitter_samples at the full resolution, and as many per pixel shown when a pixel
// of the G-buffer covers several (1 / scale^2 of them), rounded up to a power of two as the options are, up to
// JITTER_SEQUENCE_MAX
static uint32_t jitter_count(const ApplicationState* state) {
    const uint32_t base = (uint32_t)jitter_samples_options[jitter_samples_index(state->visuals.temporal_aa.jitter_samples)];
    const float sx = (float)state->gbuffer.width  / (float)MD_MAX(state->image.width, 1);
    const float sy = (float)state->gbuffer.height / (float)MD_MAX(state->image.height, 1);
    const float n  = (float)base / MD_MAX(sx * sy, 1.0e-3f);
    uint32_t count = base;
    while ((float)count < n && count < JITTER_SEQUENCE_MAX) count *= 2;
    return MD_MIN(count, (uint32_t)JITTER_SEQUENCE_MAX);
}

// A screenshot is the image as lazy rendering leaves it once it has settled (render()): with the GUI, the window as it
// is shown; without, the image alone at the screenshot's size (the window's or another), the view not moved over for
// the windows. Either way it is made as the view is, frame by frame, until it has settled.
static inline bool screenshot_pending(const ApplicationState* state) {
    return !md_str_empty(state->screenshot.path_to_file);
}
static inline bool screenshot_offscreen(const ApplicationState* state) {
    return screenshot_pending(state) && state->screenshot.hide_gui;
}
// Without the background, which only a PNG can be
static inline bool screenshot_transparent(const ApplicationState* state) {
    return screenshot_offscreen(state) && state->screenshot.transparent && image_format_from_ext(md_path_ext(state->screenshot.path_to_file)) == ImageFormat_PNG;
}

// Which anti-aliasing passes run: the switch and the mode. Temporal carries more than the smoothing (the jitter,
// motion blur), all of it off with it. An image without its background is not by FXAA, which has no alpha.
static inline bool fxaa_active(const ApplicationState* state) {
    const auto& aa = state->visuals.anti_aliasing;
    return aa.enabled && aa.mode == AntiAliasingMode::FXAA && !screenshot_transparent(state);
}
static inline bool taa_active(const ApplicationState* state) {
    const auto& aa = state->visuals.anti_aliasing;
    return aa.enabled && (aa.mode == AntiAliasingMode::TAA || screenshot_transparent(state));
}

// The frames the shadows and the ambient occlusion take to settle when they are filtered over time: their histories,
// twice through their sample patterns (visibility_temporal.frag of mdlib)
static constexpr uint32_t OCCLUSION_SETTLE_FRAMES = 32;

// The ranges of the ray tracing's settings (raytrace::Settings)
static constexpr int   RAY_TRACING_BOUNCES_MAX  = 8;
static constexpr int   RAY_TRACING_SAMPLES_MIN  = 64;
static constexpr int   RAY_TRACING_SAMPLES_MAX  = 16384;
static constexpr float RAY_TRACING_FRAME_MS_MIN = 6.0f;
static constexpr float RAY_TRACING_FRAME_MS_MAX = 100.0f;

// Whether the main view has a history (md_gl_post_history_t), in which the TAA and the shadows and the occlusion accumulate
static inline bool accumulates(const ApplicationState* state) {
    return taa_active(state) || state->visuals.occlusion_temporal;
}

static inline bool occlusion_temporal_active(const ApplicationState* state) {
    const bool shadows = state->visuals.shadows.enabled && state->visuals.shading.light > 0.0f;
    return (shadows || state->visuals.ssao.enabled) && accumulates(state);
}

// The colour and alpha of a slice's edge as the slices are drawn (behind what of them is in front): none for the one
// picked (the gizmo's outline is drawn over the view instead) and in an image without the GUI (as nothing of the
// gizmo is); faint for a hidden one
static md_float4_t es_slice_edge_color(const ApplicationState* state, uint32_t rep_id, int i, bool enabled) {
    if (screenshot_offscreen(state)) return md_float4_set(0, 0, 0, 0);
    if (state->representation.gizmo.rep_id == rep_id && state->representation.gizmo.plane == i) return md_float4_set(0, 0, 0, 0);
    return enabled ? md_float4_set(1.0f, 1.0f, 1.0f, 0.85f) : md_float4_set(0.78f, 0.78f, 0.78f, 0.4f);
}

// The main view in the framebuffer (view.screen_pos, view.screen_size at its pixels per point): its pixels, and where it
// is for GL, from the framebuffer's bottom left. All of the framebuffer before the view has a size.
struct ViewPixels {
    int x = 0, y = 0;
    uint32_t width = 0, height = 0;
};

static ViewPixels view_pixels(const ApplicationState* state) {
    const int fb_w = (int)state->app.framebuffer.width, fb_h = (int)state->app.framebuffer.height;
    const md_float2_t pos = state->view.screen_pos, size = state->view.screen_size;
    if (!(size.x > 0.0f && size.y > 0.0f)) return {0, 0, (uint32_t)MD_MAX(fb_w, 0), (uint32_t)MD_MAX(fb_h, 0)};
    const ImVec2 scl = ImGui::GetIO().DisplayFramebufferScale;
    const ImVec2 org = ImGui::GetMainViewport()->Pos;
    const int x0 = MD_CLAMP((int)roundf((pos.x - org.x) * scl.x), 0, fb_w);
    const int y0 = MD_CLAMP((int)roundf((pos.y - org.y) * scl.y), 0, fb_h);
    const int x1 = MD_CLAMP((int)roundf((pos.x + size.x - org.x) * scl.x), x0, fb_w);
    const int y1 = MD_CLAMP((int)roundf((pos.y + size.y - org.y) * scl.y), y0, fb_h);
    return {x0, fb_h - y1, (uint32_t)(x1 - x0), (uint32_t)(y1 - y0)};
}

//static void update_density_volume_texture(ApplicationState* state);

static void render(ApplicationState* state);

static void draw_representations_opaque(ApplicationState* state);
static float isoline_px_per_point(const ApplicationState* state);
// The marks of the selected and highlighted atoms into the marks target (md_gl_marks_begin), unjittered
static void draw_representations_marks(ApplicationState* state);
static uint64_t opaque_scene_hash(const ApplicationState* state);
// The isosurfaces drawn as meshes, of every representation whose field they are made of, and the VdW surfaces, for the frame
struct IsoMeshSurfaces {
    md_array(md_gl_surface_t) opaque = 0;
    md_array(md_gl_surface_t) translucent = 0;
    uint64_t colors_hash = 0;   // of what they are coloured by, which they do not show themselves
};
static void iso_mesh_surfaces_update(IsoMeshSurfaces* out, ApplicationState* state);

// How many samples of a frame while the view moves (RAY_TRACING_PACES_MOVING), adapted to the time it takes (ray_tracing_pace)
struct RayTracingPace {
    int   pace = 0;
    int   pace_max = 0;                 // one more made the frames late, not to be tried again for a while (hold frames)
    int   hold = 0;
    static constexpr int FRAMES = 5;
    float frame_ms[FRAMES] = {};        // the last frames
    int   frames = 0;
};

// The view from many points of the lens, once it stands still (render_lens)
static struct {
    bool on = false;                    // this frame is of one of them
    bool off = false;                   // never: it can not
    int  count = 0;                     // those in the mean, 0: it has not begun
    int  samples = 0;                   // of the traced light, that the last one had
    bool again = false;                 // once it has them all: input may have changed something
    bool renews = false;                // there was one before
    int  still = 0;                     // frames the image has been the same before
    ViewParam param;                    // of the last one
    md_gl_gbuffer_t gbuffer = {};       // theirs: what is picked and marked is where it is seen from the middle
} lens;
static void lens_free();

// How far a view that stands still has come (render), for draw_convergence_bar
static struct {
    float  fraction = 1.0f;             // 1: it is done
    double since = 0.0;                 // when what is seen last changed
    float  alpha = 0.0f;                // of the bar
} convergence;
static void draw_convergence_bar(const ApplicationState* state);

// How coarse the splines may be which are traced (capture_scene): by the view it was found for
struct SceneDetail {
    raytrace::Tolerance asked, used;    // coarser than asked for where there are too many triangles
    uint64_t key = 0;                   // of the levels of detail it comes to, 0: there are no splines
    size_t   solids = 0;
    size_t   solids_max = 0;            // no more than so many, if that can be
};

static constexpr int RAY_TRACING_STILL_FRAMES = 2;     // that the view has to be the same before it is traced as one that stands still

// The main view's (trace_light)
static struct {
    raytrace::Light traced;             // of the frame
    uint64_t scene = 0;                 // what is traced
    SceneDetail detail;                 // and how coarse its splines are
    bool  follows = false;              // it goes with the atoms, which move (ray_tracing_follow)
    float moved_atoms = 0.0f;           // about how far they did since the last frame, Å
    std::vector<md_float3_t> atoms;     // where some of those shown were
    bool  follows_late = false;         // but takes too long for it: not again until they stand still
    float follows_ms = 0.0f;
    GLsync captured = 0;                // the GPU is done with what of it is read then (ray_tracing_followed)
    uint64_t volumes = 0;               // the volumes in it (volumes_hash)
    uint64_t meshes = 0;                // and the isosurfaces (iso_meshes_hash)
    uint64_t given = 0;                 // what is being made of it (raytrace::scene_end), 0: nothing
    SceneDetail given_detail;
    uint64_t last_scene = 0, last_seen = 0;
    int   scene_still = 0, still = 0;   // frames the scene, and the view of it, have been the same
    struct { md_float2_t at = {}; uint32_t next = 0, count = 0; } points;   // of the pixels, which the translucent are seen from: that of the frame, and how many there are so far (update_layers_proj)
    struct {
        int   pace = 0;                 // of RAY_TRACING_PACES, a slice: a few ms, of which a frame has as many as there is time for
        int   slices = 0;               // at that pace, and what they took
        float slices_ms = 0.0f;
        md_tick_t asked = 0;            // when the GPU was done with the last slice
        float budget_ms = 0.0f;         // for all of the frame, from
        md_tick_t began = 0;
        bool  patient = false;          // nobody has touched anything for a while
    } still_view;
    double touched = 0.0;               // when anything was last
    RayTracingPace pace_moving = {.pace = 1};   // of the frames in which the view moves, all of which are filtered. From few on up
    bool  moved = false;                // the last frame was one of those
    int   fixed_pace_moving = -1;       // measuring (raytrace_measure.inl): that instead, and a sample for each pixel in a frame of a view that stands still
} ray_tracing;
static bool ray_tracing_on(const ApplicationState* state);
static void draw_isosurfaces_opaque(ApplicationState* state, const IsoMeshSurfaces& meshes);
static void measure_frame_end();
// Makes the images asked for, if any (raytrace_measure.inl)
static void measure_update(ApplicationState* state);
static bool measure_quick();
// All that is drawn, for ray tracing, and what of it is not in opaque_scene_hash
static SceneDetail capture_detail(ApplicationState* state, const raytrace::Tolerance& asked, size_t solids_max);
static void capture_scene(ApplicationState* state, const IsoMeshSurfaces& meshes, const SceneDetail& detail, bool later = false);
static uint64_t translucent_scene_hash(const ApplicationState* state, const IsoMeshSurfaces& meshes);
static uint64_t iso_meshes_hash(const IsoMeshSurfaces& meshes);
static uint64_t volumes_hash(const ApplicationState* state);
// Returns true if anything was drawn into the radiance of the G-buffer this frame
static bool draw_representations_transparent(ApplicationState* state, const IsoMeshSurfaces& meshes, uint32_t distance);
static bool isosurfaces_are_raycast(const ApplicationState* state, const Representation& rep);

static void draw_load_dataset_window(ApplicationState* state);
static void draw_main_menu(ApplicationState* state);
static void draw_context_popup(ApplicationState* state, const PickingHit& hit);
static void draw_selection_query_window(ApplicationState* state);
static void draw_selection_grow_window(ApplicationState* state);
static void draw_animation_window(ApplicationState* state);
static void draw_timeline_window(ApplicationState* state);
static void draw_distribution_window(ApplicationState* state);
static void draw_async_task_window(ApplicationState* state);
static void draw_script_editor_window(ApplicationState* state);
static void draw_script_reference_window(ApplicationState* state);
static void open_script_reference(ApplicationState* state, md_str_t topic, bool take_focus = true);
static void draw_coordinate_system_widget_window(ViewTransform* target, const ViewTransform& current, md_float2_t view_pos, md_float2_t view_size);

static void draw_debug_window(ApplicationState* state);
static void draw_profiler_window(ApplicationState* state);
static void draw_property_export_window(ApplicationState* state);
static void draw_structure_export_window(ApplicationState* state);
static void draw_notifications_window();

static void update_md_buffers(ApplicationState* state);
static md_str_t create_unique_identifier(const script::Program* ir, md_str_t base, md_allocator_i* alloc);

static void create_screenshot(md_str_t path);

// The sizes offered in the Settings menu. The stored setting is the size itself, not an
// index into this table, so the table can change without invalidating anyone's .ini.
static const float font_sizes[] = { 10.0f, 12.0f, 14.0f, 16.0f, 18.0f, 20.0f, 24.0f, 30.0f, 36.0f, 48.0f, 64.0f, 72.0f };
static const char* font_size_names[] = { "10", "12", "14", "16", "18", "20", "24", "30", "36", "48", "64", "72" };

static int nearest_font_size_index(float size) {
    int   best_idx  = 0;
    float best_dist = FLT_MAX;
    for (int i = 0; i < (int)MD_COUNTOF(font_sizes); ++i) {
        const float dist = fabsf(font_sizes[i] - size);
        if (dist < best_dist) {
            best_dist = dist;
            best_idx  = i;
        }
    }
    return best_idx;
}

// Also the app_settings apply hook, so a size read from the .ini takes effect on the first frame.
static void apply_font_size(void* user_data) {
    ApplicationState* state = (ApplicationState*)user_data;
    ImGuiStyle& style = ImGui::GetStyle();
    style.FontSizeBase = state->settings.font_size;
    style._NextFrameFontSizeBase = style.FontSizeBase;  // From the demo, seems like a temporary fix
}

// The script language a session starts in, as the .ini keeps it: one it does not know is v1
static void apply_script_language(void* user_data) {
    ApplicationState* state = (ApplicationState*)user_data;
    script::Language& lang = state->settings.script_language;
    if (lang != script::Language::V1 && lang != script::Language::V2) lang = script::Language::V1;
    state->script.language = lang;
}

// The default dataset's script, in either language: the same measurements, so the two can be read side by side
static const char* default_script(script::Language lang) {
    if (lang == script::Language::V2) {
        return "s1 = residue('ALA')[1:8]\n"
               "d1 = distance(particle[[9, 29]])\n"
               "a1 = angle(residue('ALA').particle[[1, 0, 2]])\n"
               "r = rdf(particle(element='C'), particle(element='H'), 10.0)\n"
               "v = sdf(s1, particle(element='H'), 10.0)\n"
               "lin, plan, iso = shape_weights(particle)\n";
    }
    return "s1 = resname(\"ALA\")[2:8];\n"
           "d1 = distance(10,30);\n"
           "a1 = angle(2,1,3) in resname(\"ALA\");\n"
           "r = rdf(element('C'), element('H'), 10.0);\n"
           "v = sdf(s1, element('H'), 10.0);\n"
           "{lin,plan,iso} = shape_weights(all);";
}

// The look of the Visuals menu a session starts with (settings.look) and the session's own (visuals): a workspace
// sets the latter, Save as Default copies it to the former, which the .ini keeps
static void visual_look_save(ApplicationState* state) {
    state->settings.look.background  = state->visuals.background;
    state->settings.look.shading     = state->visuals.shading;
    state->settings.look.tonemapping = state->visuals.tonemapping;
    state->settings.look.dof         = state->visuals.dof;
    app_settings::mark_dirty();
}

static void visual_look_restore(ApplicationState* state) {
    state->visuals.background  = state->settings.look.background;
    state->visuals.shading     = state->settings.look.shading;
    state->visuals.tonemapping = state->settings.look.tonemapping;
    state->visuals.dof         = state->settings.look.dof;
}

// Once the .ini is read: its enums within their ranges (a file can hold anything), and the session in the look saved
static void apply_visual_settings(void* user_data) {
    ApplicationState* state = (ApplicationState*)user_data;
    const decltype(state->visuals) factory = {};
    auto& v    = state->visuals;
    auto& look = state->settings.look;
    if (!(0 <= (int)v.ssao.mode && (int)v.ssao.mode < (int)AmbientOcclusionMode::Count)) v.ssao.mode = factory.ssao.mode;
    if (!(0 <= (int)v.anti_aliasing.mode && (int)v.anti_aliasing.mode < (int)AntiAliasingMode::Count)) v.anti_aliasing.mode = factory.anti_aliasing.mode;
    v.temporal_aa.jitter_samples = jitter_samples_options[jitter_samples_index(v.temporal_aa.jitter_samples)];
    state->settings.render_scale = MD_CLAMP(state->settings.render_scale, RENDER_SCALE_MIN, 1.0f);
    v.shadows.softness = MD_CLAMP(v.shadows.softness, SHADOW_SOFTNESS_MIN, SHADOW_SOFTNESS_MAX);
    v.ray_tracing.bounces  = MD_CLAMP(v.ray_tracing.bounces, 0, RAY_TRACING_BOUNCES_MAX);
    v.ray_tracing.bounce_light = MD_CLAMP(v.ray_tracing.bounce_light, 0.0f, 1.0f);
    v.ray_tracing.samples  = MD_CLAMP(v.ray_tracing.samples, RAY_TRACING_SAMPLES_MIN, RAY_TRACING_SAMPLES_MAX);
    v.ray_tracing.frame_ms = MD_CLAMP(v.ray_tracing.frame_ms, RAY_TRACING_FRAME_MS_MIN, RAY_TRACING_FRAME_MS_MAX);
    if (!(0 <= (int)look.shading.mode && (int)look.shading.mode < (int)ShadingMode::Count)) look.shading.mode = factory.shading.mode;
    if (!(0 <= (int)look.shading.colors && (int)look.shading.colors < MD_GL_COLORS_COUNT)) look.shading.colors = factory.shading.colors;
    if (!(0 <= (int)look.tonemapping.tonemapper && (int)look.tonemapping.tonemapper < MD_GL_CURVE_COUNT)) look.tonemapping.tonemapper = factory.tonemapping.tonemapper;
    visual_look_restore(state);
}

static void modify_selection(ApplicationState* state, md_bitset_t atom_mask, SelectionOperator op = SelectionOperator::Set) {
    MD_ASSERT(state);
    modify_field(&state->selection.selection_mask, atom_mask, op);
}

int main(int argc, char** argv) {
#if MD_DEBUG
    persistent_alloc = md_tracking_allocator_create(md_get_heap_allocator());
#elif MD_RELEASE
    persistent_alloc = md_get_heap_allocator();
#else
#error "Must define DEBUG or RELEASE"
#endif
    frame_alloc = md_vm_arena_create(MD_GIGABYTES(4));

    struct NotificationState {
        md_mutex_t lock;
        uint64_t hash;
        md_tick_t time;
    };

    NotificationState notification_state = {
        .lock = md_mutex_create(),
        .hash = 0,
        .time = 0
    };

    md_logger_i notification_logger = {
        (md_logger_o*)&notification_state,
        [](struct md_logger_o* inst, enum md_log_type_t log_type, const char* msg) {
            NotificationState& state = *(NotificationState*)inst;            

            // Prevent spamming the logger with the same message by comparing its hash
            const md_tick_t time = md_tick_now();
            const uint64_t hash = md_hash64(msg, strlen(msg), 0);

            if (md_tick_to_seconds(time - state.time) < 1.0 && hash == state.hash) {
                return;
            }
            state.hash = hash;
            state.time = time;
            
            ImGuiToastType toast_type = ImGuiToastType_None;
            switch (log_type) {
            case MD_LOG_TYPE_INFO:
                toast_type = ImGuiToastType_Info;
                break;
            case MD_LOG_TYPE_ERROR:
                toast_type = ImGuiToastType_Error;
                break;
            case MD_LOG_TYPE_DEBUG:
            default:
                break;
            }
            if (toast_type != ImGuiToastType_None) {
                // @NOTE: This needs to be protected with a mutex as it pushes to an internal vector
                md_mutex_lock(&state.lock);
                ImGui::InsertNotification(ImGuiToast(toast_type, (uint64_t)(NOTIFICATION_DISPLAY_TIME_IN_SECONDS * 1000), msg));
                md_mutex_unlock(&state.lock);
            }
        }
    };

    md_log_register(&notification_logger);

    ApplicationState state;
    ViamdEventHandler event_handler(&state);

    state.allocator.persistent = persistent_alloc;
    state.allocator.frame = frame_alloc;
    state.file_queue.arena = md_arena_allocator_create(persistent_alloc, MD_ARENA_ALLOCATOR_DEFAULT_PAGE_SIZE);
    // One arena per dataset, held by the system and the state that share it. Both are rewound
    // rather than destroyed between loads, so this handle is set once and never reassigned.
    // What is inferred of the system (its bonds, molecules, rings, chemistry, ...) is in an arena of its own, replaced
    // whole whenever it is inferred again (an edit of its bonds, Recompute Bonds), whose pages come from where this one
    // takes its own (md_system_t, ALLOCATORS). Destroyed with the system in free_system_data.
    // The pages are mappings of their own from the OS (md_get_page_allocator), unmapped when freed: malloc keeps freed
    // large blocks dirty in the footprint until memory runs short (H1N1 after inference: 2.24 -> 1.45 GB). Tracked in
    // a debug build, as the persistent allocator is.
#if MD_DEBUG
    md_allocator_i* dataset_pages = md_tracking_allocator_create(md_get_page_allocator());
#else
    md_allocator_i* dataset_pages = md_get_page_allocator();
#endif
    state.mold.sys.alloc   = md_arena_allocator_create(dataset_pages, MD_MEGABYTES(1));
    state.mold.state.alloc = state.mold.sys.alloc;

    md_temp_arena_system_init();

    // The masks are edited in place. Over any atom index: they hold only the words they write, and a mask over a
    // system's atoms needs no resizing when another is loaded.
    md_bitmask_init(&state.selection.selection_mask,       0, MD_BITSET_MAX_INDEX, persistent_alloc);
    md_bitmask_init(&state.selection.highlight_mask,       0, MD_BITSET_MAX_INDEX, persistent_alloc);
    md_bitmask_init(&state.selection.frame_mask,           0, MD_BITSET_MAX_INDEX, persistent_alloc);
    md_bitmask_init(&state.selection.frame_highlight_mask, 0, MD_BITSET_MAX_INDEX, persistent_alloc);
    md_bitmask_init(&state.selection.query.mask,           0, MD_BITSET_MAX_INDEX, persistent_alloc);
    md_bitmask_init(&state.selection.grow.mask,            0, MD_BITSET_MAX_INDEX, persistent_alloc);
    md_bitmask_init(&state.representation.visibility_mask, 0, MD_BITSET_MAX_INDEX, persistent_alloc);
    // Sets, replaced whole
    state.operations.selection_mask = md_bitset_empty_set();
    state.operations.recenter_query.mask = md_bitset_empty_set();

    // Init platform
    VIAMD_LOG_DEBUG("Initializing GL...");
    if (!application::initialize(&state.app, 0, 0, MD_STR_LIT("VIAMD"))) {
        VIAMD_LOG_ERROR("Could not initialize application...\n");
        return -1;
    }

    // Application settings live in the ImGui .ini. Bind first, then initialize: that call
    // reads the file, so the bound values are current by the time the loop starts.
    app_settings::bind(MD_STR_LIT("keep_representations"), &state.settings.keep_representations);
    app_settings::bind(MD_STR_LIT("font_size"), &state.settings.font_size);
    app_settings::on_apply(apply_font_size, &state);
    // What the computer can handle, not what a figure looks like: kept per user as it is, never in a workspace
    state.app.window.vsync = true;
    app_settings::bind(MD_STR_LIT("vsync"), &state.app.window.vsync);
    app_settings::bind(MD_STR_LIT("render_scale"), &state.settings.render_scale);
    app_settings::bind(MD_STR_LIT("lazy_rendering"), &state.settings.lazy_rendering);
    app_settings::bind(MD_STR_LIT("shadows"), &state.visuals.shadows.enabled);
    app_settings::bind(MD_STR_LIT("shadows_softness"), &state.visuals.shadows.softness);
    app_settings::bind(MD_STR_LIT("ssao"), &state.visuals.ssao.enabled);
    app_settings::bind_enum(MD_STR_LIT("ssao_mode"), &state.visuals.ssao.mode);
    app_settings::bind(MD_STR_LIT("ssao_intensity"), &state.visuals.ssao.intensity);
    app_settings::bind(MD_STR_LIT("occlusion_temporal"), &state.visuals.occlusion_temporal);
    app_settings::bind(MD_STR_LIT("ray_tracing"), &state.visuals.ray_tracing.enabled);
    app_settings::bind(MD_STR_LIT("ray_tracing_bounces"), &state.visuals.ray_tracing.bounces);
    app_settings::bind(MD_STR_LIT("ray_tracing_bounce_light"), &state.visuals.ray_tracing.bounce_light);
    app_settings::bind(MD_STR_LIT("ray_tracing_samples"), &state.visuals.ray_tracing.samples);
    app_settings::bind(MD_STR_LIT("ray_tracing_frame_ms"), &state.visuals.ray_tracing.frame_ms);
    app_settings::bind(MD_STR_LIT("anti_aliasing"), &state.visuals.anti_aliasing.enabled);
    app_settings::bind_enum(MD_STR_LIT("anti_aliasing_mode"), &state.visuals.anti_aliasing.mode);
    app_settings::bind(MD_STR_LIT("taa_jitter_samples"), &state.visuals.temporal_aa.jitter_samples);
    app_settings::bind(MD_STR_LIT("taa_history_min"), &state.visuals.temporal_aa.feedback_min);
    app_settings::bind(MD_STR_LIT("taa_history_max"), &state.visuals.temporal_aa.feedback_max);
    app_settings::bind(MD_STR_LIT("motion_blur"), &state.visuals.temporal_aa.motion_blur.enabled);
    app_settings::bind(MD_STR_LIT("motion_blur_strength"), &state.visuals.temporal_aa.motion_blur.motion_scale);
    // The look a session starts with (Visuals > Save as Default)
    {
        auto& look = state.settings.look;
        app_settings::bind(MD_STR_LIT("look_background"), look.background.color.elem, 3);
        app_settings::bind_enum(MD_STR_LIT("look_shading"), &look.shading.mode);
        app_settings::bind_enum(MD_STR_LIT("look_colors"), &look.shading.colors);
        app_settings::bind(MD_STR_LIT("look_light"), &look.shading.light);
        app_settings::bind(MD_STR_LIT("look_environment"), &look.shading.environment);
        app_settings::bind(MD_STR_LIT("look_ambient"), &look.shading.ambient);
        app_settings::bind(MD_STR_LIT("look_specular"), &look.shading.specular);
        app_settings::bind(MD_STR_LIT("look_tonemapping"), &look.tonemapping.enabled);
        app_settings::bind_enum(MD_STR_LIT("look_tonemapper"), &look.tonemapping.tonemapper);
        app_settings::bind(MD_STR_LIT("look_exposure"), &look.tonemapping.exposure);
        app_settings::bind(MD_STR_LIT("look_gamma"), &look.tonemapping.gamma);
        app_settings::bind(MD_STR_LIT("look_dof"), &look.dof.enabled);
        app_settings::bind(MD_STR_LIT("look_dof_strength"), &look.dof.aperture);
    }
    app_settings::on_apply(apply_visual_settings, &state);
    app_settings::bind_enum(MD_STR_LIT("script_language"), &state.settings.script_language);
    app_settings::on_apply(apply_script_language, &state);
    display_units::register_settings();
    app_settings::initialize();

#if MD_ENABLE_GPU
    VIAMD_LOG_DEBUG("Initializing GPU device...");
    state.gpu_device = md_gpu_device_create(nullptr);
    if (!state.gpu_device) {
        const char* reason = md_gpu_last_error();
        VIAMD_LOG_ERROR("Failed to create GPU device: %s", reason ? reason : "unknown");
    } else {
        // The scratch belongs to the device, not to whichever component happens to evaluate
        // first. Components borrow it; see the note on ApplicationState.
        state.gpu_stream = md_gpu_stream_default(state.gpu_device, MD_GPU_STREAM_COMPUTE);

        md_gpu_texture_desc_t vol_desc = {
            .type            = MD_GPU_TEX_3D,
            .format          = MD_GPU_FORMAT_R32_FLOAT,
            .usage           = MD_GPU_TEX_STORAGE,
            .width           = GPU_VOLUME_DIM,
            .height          = GPU_VOLUME_DIM,
            .depth_or_layers = GPU_VOLUME_DIM,
            .label           = "Evaluation volume",
        };
        state.gpu_volume = md_gpu_texture_create(state.gpu_stream, &vol_desc);
        if (!state.gpu_volume) {
            VIAMD_LOG_ERROR("Failed to create the GPU evaluation volume: %s", md_gpu_last_error());
        }
        md_gpu_texture_desc_t plane_desc = vol_desc;
        plane_desc.width = GPU_PLANE_DIM;
        plane_desc.height = GPU_PLANE_DIM;
        plane_desc.depth_or_layers = 1;
        plane_desc.label = "Evaluation plane";
        state.gpu_plane = md_gpu_texture_create(state.gpu_stream, &plane_desc);
        if (!state.gpu_plane) {
            VIAMD_LOG_ERROR("Failed to create the GPU evaluation plane: %s", md_gpu_last_error());
        }

        // Potentials (surface fields). Kernels are made on first use, so this costs nothing until a
        // surface is coloured by one.
        md_gto_int_gpu_initialize(state.gpu_device);
        // Isosurface meshes: the kernels are made with the first fields on the device
        md_gto_iso_gpu_initialize(state.gpu_device);
    }
#endif

    state.app.file_drop.user_data = &state;
    state.app.file_drop.callback = [](size_t num_files, const md_str_t file_paths[], void* user_data) {
        ApplicationState* state = (ApplicationState*)user_data;
        MD_ASSERT(state);

        for (size_t i = 0; i < num_files; ++i) {
            file_queue_push(&state->file_queue, file_paths[i], FileFlags_None);
        }
    };

    VIAMD_LOG_DEBUG("Initializing framebuffer...");
    md_gl_gbuffer_resize(&state.gbuffer, MD_MAX(state.app.framebuffer.width, 1), MD_MAX(state.app.framebuffer.height, 1));
    md_gl_marks_resize(&state.marks, state.gbuffer.width, state.gbuffer.height);
    image_resize(&state, state.gbuffer.width, state.gbuffer.height);
    picking_surface_init(&state.picking_surface, interaction_surface_main);

    for (int i = 0; i < (int)MD_COUNTOF(state.view.jitter.sequence); ++i) {
        state.view.jitter.sequence[i].x = md_halton(i + 1, 2);
        state.view.jitter.sequence[i].y = md_halton(i + 1, 3);
    }



    // Init subsystems
    VIAMD_LOG_DEBUG("Initializing rendering...");
    md_gl_initialize();
    md_gl_set_profiler(profiler::push, profiler::pop);
    init_shaders(&state);
    state.gfx.world.alloc   = persistent_alloc;
    state.gfx.overlay.alloc = persistent_alloc;

    VIAMD_LOG_DEBUG("Initializing volume...");
    volume::initialize();
    VIAMD_LOG_DEBUG("Initializing task system...");
    md_os_sys_info_t sys_info = {0};
	md_os_sys_info_query(&sys_info);

    int num_threads = VIAMD_NUM_WORKER_THREADS == 0 ? sys_info.num_physical_cores : VIAMD_NUM_WORKER_THREADS;
	num_threads = MD_CLAMP(num_threads, 2, sys_info.num_physical_cores);
    task_system::initialize((uint32_t)num_threads);

    // Which of these are open is part of a workspace; the components register their own on initialize
    workspace_register_window("Timelines",       &state.timeline.show_window);
    workspace_register_window("Distributions",   &state.distributions.show_window);
    workspace_register_window("Representations", &state.representation.show_window);
    workspace_register_window("ScriptEditor",    &state.show_script_window);
    workspace_register_window("Animation",       &state.animation.show_window);

    viamd::event_system_broadcast_event(viamd::EventType_ViamdInitialize, viamd::EventPayloadType_ApplicationState, &state);


    ImGui::init_theme();

    state.editor.SetLanguage(script_editor::language(state.script.language));
    state.editor.SetPalette(TextEditor::GetDarkPalette());
    state.editor.SetInsertSpacesOnTabs(true);
    // The marks of how each property stands, left of the line numbers (see draw_script_gutter_mark)
    state.editor.SetDecorationsBeforeLineNumbers(true);
    script_editor::enable_autocomplete(state.editor, state.script.language, &state.mold.sys);

    {
        // Assume argv[1..] are files to load
        // Currently we do not support any command line flags
        // So anything here which is a file path is assumed to be a file to load
        size_t num_files = 0;
        for (int i = 1; i < argc; ++i) {
            md_str_t path = md_str_from_cstr(argv[i]);
            if (md_path_is_valid(path)) {
                file_queue_push(&state.file_queue, path);
                num_files += 1;
            }
        }
#ifdef VIAMD_DEFAULT_DATASET
        // The default dataset is for a start with nothing to open. Loaded beside the files it would build a system the
        // first of them replaces at once, or - a workspace goes first - replace the workspace's system itself.
        if (num_files == 0) {
            md_str_writer_t sb = md_str_writer_create(frame_alloc);
            md_str_t path = viamd::resource_path(&sb, MD_STR_LIT(VIAMD_DEFAULT_DATASET));
            if (md_path_is_valid(path)) {
                // @NOTE: We want explicitly to disable writing of cache files for the default dataset
                // The motivation is that the dataset may reside in a shared folder on the system that has no write access.
                file_queue_push(&state.file_queue, path, FileFlags_DisableCacheWrite);
                const script::Language lang = state.script.language;
                const script::Language other = lang == script::Language::V2 ? script::Language::V1 : script::Language::V2;
                state.editor.SetText(default_script(lang));
                state.script.other_text = default_script(other);
            }
        }
#endif
    }

#if EXPERIMENTAL_SDF == 1
    draw::scan::test_scan();
#endif
    bool time_changed = true;
    bool time_stopped = true;

    //bool demo_window = true;

    // Main loop
    while (!state.app.window.should_close) {
        // The frame for the profiler, in sections: the start (events, ImGui's new frame, files, components' frame
        // ticks), the windows, the main viewport's input, the update of the state, its upload, the rendering
        profiler::frame_begin();
        PUSH_GPU_SECTION("Start");
        application::update(&state.app);
        
        // First, so that windows dock into it. What they leave free is the main view (view.screen_pos)
        {
            const ImRect view_rect = ImGui::CreateDockspace();
            state.view.screen_pos  = vec_cast(view_rect.Min);
            state.view.screen_size = vec_cast(view_rect.GetSize());
        }

        const size_t num_frames  = run_num_frames(&state);
        const size_t last_frame  = num_frames > 0 ? num_frames - 1 : 0;
        const double   max_frame = (double)last_frame;

        file_queue_process(&state);
        system_inference_update(&state);
        system_preload_update(&state);

        script_vis_begin_frame(&state);

        picking_handler_new_frame(&state.picking_handler);
        viamd::event_system_broadcast_event(viamd::EventType_ViamdPickingRangeReserve, viamd::EventPayloadType_PickingSpace, picking_handler_current_space(&state.picking_handler));

#if MD_ENABLE_GPU
        // Retires stream-ordered frees and fires completion callbacks for work
        // that finished since the last frame. Callbacks run on the calling
        // thread, so this must stay on the GL thread: they issue GL calls.
        // Not optional -- without it, freed device memory is never reclaimed.
        if (state.gpu_device) {
            md_gpu_device_poll(state.gpu_device);
        }
#endif
        // The work over frames (task_system step jobs, the GPU's): every job advanced, a few ms in all
        task_system::poll(STEP_JOBS_BUDGET_MS);
        // The volumes evaluated on the GPU whose results the step jobs above have brought back: into their GL textures
        gpu_volume_jobs_poll(&state);
        // What the isosurface meshes' pool tasks left behind that nobody wants any more
        iso_meshes_collect();

        viamd::event_system_broadcast_event(viamd::EventType_ViamdFrameTick, viamd::EventPayloadType_ApplicationState, &state);

        POP_GPU_SECTION();

        // GUI
        PUSH_GPU_SECTION("Windows");
        if (state.show_script_window) draw_script_editor_window(&state);
        if (state.show_script_reference_window) draw_script_reference_window(&state);
        if (state.load_dataset.show_window) draw_load_dataset_window(&state);
        if (state.representation.show_window) draw_representations_window(&state);
        if (state.distributions.show_window) draw_distribution_window(&state);
        if (state.timeline.show_window) draw_timeline_window(&state);
        series_cache_gc(&state);
        if (state.selection.query.show_window) draw_selection_query_window(&state);
        if (state.selection.grow.show_window) draw_selection_grow_window(&state);
        if (state.show_property_export_window) draw_property_export_window(&state);
        if (state.structure_export.show_window) draw_structure_export_window(&state);
        if (state.show_debug_window) draw_debug_window(&state);
        if (state.show_profiler_window) draw_profiler_window(&state);
        if (state.animation.show_window) draw_animation_window(&state);

        draw_async_task_window(&state);
        draw_convergence_bar(&state);
        draw_main_menu(&state);
        draw_notifications_window();

        //ImGui::ShowDemoWindow();

        draw_coordinate_system_widget_window(&state.view.target, state.view.camera, state.view.screen_pos, state.view.screen_size);
        draw_representation_legends(state);
        POP_GPU_SECTION();

        PUSH_GPU_SECTION("Viewport");
        // Over the main view, where the docked windows leave it (view.screen_pos)
        ImGui::BeginCanvas("Main interaction window", ImRect(vec_cast(state.view.screen_pos), vec_cast(state.view.screen_pos + state.view.screen_size)), true);
        ImVec2 view_size = ImGui::GetContentRegionAvail();
        // The planes of the representations first (es_planes.h): while the mouse is theirs, the view neither turns nor picks
        const bool planes_capture = es_planes_gizmo(&state, state.view.screen_pos, state.view.screen_size);
        if (planes_capture) ImGui::BeginDisabled();
        InteractionSurfaceState surface_state = interaction_surface(interaction_surface_main, vec_cast(view_size));
        if (planes_capture) ImGui::EndDisabled();
        ImGui::EndCanvas();

        const md_float4x4_t clip_to_world = camera_view_to_world_matrix(state.view.camera) * state.view.param.matrix.inv.proj;
        const md_float4x4_t world_to_clip = state.view.param.matrix.curr.proj * state.view.param.matrix.curr.view;

        PickingHit hit = {};

        if (surface_state.hovered) {
            InteractionSurfaceHitArgs args = {
                .picking_surface = &state.picking_surface,
                .picking_handler = state.picking_handler,
                .fbo = state.gbuffer.fbo,
                .width = (uint32_t)state.gbuffer.width,
                .height = (uint32_t)state.gbuffer.height,
                .clip_to_world = clip_to_world,
                .pixel_scale = (float)state.gbuffer.width / (float)MD_MAX(view_pixels(&state).width, 1u),
            };

            interaction_surface_hit_extract(&hit, surface_state, args);

            InteractionSurfaceEvent event = {};
            interaction_surface_event_extract(&event, surface_state, hit);

            event.clip_to_world = clip_to_world;
            event.world_to_clip = world_to_clip;

            // A click on nothing (no outline or handle of a plane, which would have taken the mouse, and nothing of the
            // scene: the background) lets go of the plane picked for the gizmo, as a click on its outline picks it
            if (surface_state.deactivated && ImGui::IsMouseReleased(ImGuiMouseButton_Left) &&
                ImGui::GetIO().MouseDragMaxDistanceSqr[ImGuiMouseButton_Left] < 9.0f &&
                hit.raw_idx == INVALID_PICKING_IDX && hit.depth >= 1.0f) {
                state.representation.gizmo.plane = -1;
            }

            if (event.kind == InteractionSurfaceEventKind::RegionSelect) {
                md_bitset_t candidate_mask = md_bitmask_view(&state.representation.visibility_mask);
                if (event.selection_mode == InteractionSelectionMode::Remove) {
                    // When removing, only consider currently selected atoms as candidates for region selection
                    candidate_mask = md_bitmask_view(&state.selection.selection_mask);
                }
                point_set_region_mask_compute(&state.selection.highlight_mask,
                    state.mold.state.xyz, state.mold.state.num_atoms,
                    &candidate_mask, world_to_clip, event.region_min, event.region_max, event.surface_size);

                grow_mask_by_selection_granularity(&state.selection.highlight_mask, state.selection.granularity, state.mold.sys);
                if (event.region_phase == InteractionSurfaceEventPhase::Commit) {
                    // Merge highlight into selection
                    if (event.selection_mode == InteractionSelectionMode::Append) {
                        md_bitmask_or(&state.selection.selection_mask, md_bitmask_view(&state.selection.highlight_mask));
                    }
                    else if (event.selection_mode == InteractionSelectionMode::Remove) {
                        md_bitmask_andnot(&state.selection.selection_mask, md_bitmask_view(&state.selection.highlight_mask));
                    }
                    md_bitmask_clear(&state.selection.highlight_mask);
                    // A region select is not a sequence of individual picks, so whatever order was
                    // recorded before no longer describes the selection.
                    single_selection_sequence_clear(&state.selection.single_selection_sequence);
                }
            } else if (event.kind == InteractionSurfaceEventKind::ContextMenu) {
                state.context_menu_hit = event.hit;
                ImGui::OpenPopup("Context Popup");
            }
            
            // Since this is the main interaction view, we still broadcast all kinds of events, even if we have handled some explicitly here.
            if (event.kind != InteractionSurfaceEventKind::None) {
                viamd::event_system_broadcast_event(viamd::EventType_ViamdInteractionSurface, viamd::EventPayloadType_InteractionSurfaceEvent, &event);
            }
        }

        // Off the view, no glyph is under the cursor
        if (!surface_state.hovered) state.glyph_hover = {};

        InteractionSurfaceViewTransformArgs view_args = {
            .camera = state.view.camera,
            .trackball_param = state.view.trackball_param,
        };

        InteractionSurfaceViewTransformResult view_result = interaction_surface_view_transform_apply(&state.view.target, surface_state, view_args);
        if (view_result.reset_requested) {
            ViewTransform reset_transform = {};
            if (hit.depth < 1.0f) {
                reset_transform.distance = state.view.target.distance;
                reset_transform.orientation = state.view.camera.orientation;
                reset_transform.position = hit.world_pos + state.view.camera.orientation * md_float3_set(0, 0, state.view.target.distance);
            } else {
                reset_view(&reset_transform, state.mold.state, &state.representation.visibility_mask, state.view.camera.fov_y, view_aspect_ratio(state),
                           &state.mold.sys, state.view.assembly);
            }
            state.view.target = reset_transform;
        }

        draw_context_popup(&state, state.context_menu_hit);

        camera_animate(&state.view.camera, state.view.target, state.app.timing.delta_s);
        state.visuals.dof.focus_depth = state.view.camera.distance;

        ImGuiWindow* win = ImGui::GetCurrentContext()->HoveredWindow;
        if (win && strcmp(win->Name, "Main interaction window") == 0) {
            script_set_hovered_property(&state,  MD_STR_LIT(""));
        }
        POP_GPU_SECTION();

        PUSH_GPU_SECTION("Update");

        // Play and pause, from wherever the focus is: the viewport, a plot, any window. Unless the key is taken: by text
        // being typed, by a window or an item that routes it to itself (ImGui's shortcut routing, of which this is the
        // global, last, route), or by keyboard navigation (with its cursor shown, space presses the item it is on).
        if (!ImGui::GetIO().WantTextInput && !ImGui::GetIO().NavVisible && ImGui::Shortcut(KEY_PLAY_PAUSE, ImGuiInputFlags_RouteGlobal)) {
            switch (state.animation.mode) {
                case PlaybackMode::Playing:
                    state.animation.mode = PlaybackMode::Stopped;
                    state.mold.dirty_gpu_buffers |= MolBit_ClearVelocity;
                    break;
                case PlaybackMode::Stopped:
                    state.animation.mode = PlaybackMode::Playing;
                    if (state.animation.frame == max_frame && state.animation.fps > 0) {
                        state.animation.frame = 0;
                    } else if (state.animation.frame == 0 && state.animation.fps < 0) {
                        state.animation.frame = max_frame;
                    }
                    break;
                default:
                    MD_ASSERT(false);
            }
        }

        // Capture non-window specific keyboard events
        if (!ImGui::GetIO().WantCaptureKeyboard) {
            if (ImGui::IsKeyPressed(KEY_SHOW_DEBUG_WINDOW)) {
                state.show_debug_window = true;
            }

            if (ImGui::IsKeyPressed(KEY_RECOMPILE_SHADERS)) {
                VIAMD_LOG_INFO("Recompiling shaders and re-initializing volume");
                init_shaders(&state);
                volume::initialize();
                render_invalidate(&state);
            }

            if (ImGui::IsKeyPressed(KEY_SKIP_TO_PREV_FRAME) || ImGui::IsKeyPressed(KEY_SKIP_TO_NEXT_FRAME)) {
                double step = ImGui::IsKeyDown(ImGuiMod_Ctrl) ? 10.0 : 1.0;
                if (ImGui::IsKeyPressed(KEY_SKIP_TO_PREV_FRAME)) step = -step;
                state.animation.frame = MD_CLAMP(state.animation.frame + step, 0.0, max_frame);
            }
        }

        // Not while a screenshot is pending: it is of the frame shown, made until it has settled
        if (state.animation.mode == PlaybackMode::Playing && !screenshot_pending(&state)) {
            state.animation.frame += state.app.timing.delta_s * state.animation.fps;
            state.animation.frame = MD_CLAMP(state.animation.frame, 0.0, max_frame);
            if (state.animation.frame >= max_frame) {
                state.animation.mode = PlaybackMode::Stopped;
                state.animation.frame = max_frame;
            } else if (state.animation.frame <= 0) {
                state.animation.mode = PlaybackMode::Stopped;
                state.animation.frame = 0;
            }
        }

        {
            static auto prev_frame = state.animation.frame;
            if (state.animation.frame != prev_frame) {
                time_changed = true;
                prev_frame = state.animation.frame;
            }
            else {
                time_changed = false;
            }
        }

        if (time_changed) {
            state.mold.interpolate_system_state = true;
            time_stopped = false;
            viamd::event_system_broadcast_event(viamd::EventType_ViamdAnimationFrameChanged, viamd::EventPayloadType_ApplicationState, &state);

            PUSH_CPU_SECTION("Flag dynamic representations for update")
            flag_dynamic_representations_as_dirty(&state);
            POP_CPU_SECTION()
        } else {
            if (!time_stopped) {
                time_stopped = true;
                state.mold.dirty_gpu_buffers |= MolBit_DirtyPosition;
            }
        }

        // The stride only applies while playing: starting or stopping playback, like changing the stride, changes
        // the frames the displayed state is made from without changing the time. Stopped, it is the trajectory's own.
        if (playback_stride(&state) != state.mold.last_interpolated_stride) {
            state.mold.interpolate_system_state = true;
            state.mold.dirty_gpu_buffers |= MolBit_ClearVelocity;
        }

        if (state.mold.interpolate_system_state) {
			state.mold.interpolate_system_state = false;
            if (run_num_frames(&state) > 0) {
                PUSH_CPU_SECTION("Interpolate System State")
                interpolate_system_state(&state);
                POP_CPU_SECTION()
                viamd::event_system_enqueue_event(viamd::EventType_ViamdSystemStateChanged, viamd::EventPayloadType_ApplicationState, &state);
            }
        }

        // The groups changed (a file of groups loaded, the user's edited): told once, here, whatever changed them. The script
        // selects groups by name, VIAL as group('name') and v1 the user's as identifiers: compiled again in this frame.
        if (state.mold.sys.group.version != state.mold.group_version) {
            state.mold.group_version = state.mold.sys.group.version;
            state.script.compile_ir = true;
            state.script.time_since_last_change = 1.0e9;
            viamd::event_system_broadcast_event(viamd::EventType_ViamdGroupsChanged, viamd::EventPayloadType_ApplicationState, &state);
        }

        {
            // The script is compiled again whatever changed its text. Typing is reported by the editor (its Render,
            // above in the frame, which asks for a compilation once typing pauses), but an edit through the editor's
            // API is not: Render takes its change as its own state before the keyboard's, and reports only that.
            // Such an edit is a line added from the context menu, an example inserted from the script reference, a
            // file loaded, an undo from the Edit menu; or any edit while the Script Editor window is closed, and its
            // Render not called at all. Those are whole edits, not typing under way: compiled in this frame.
            std::string text = state.editor.GetText();
            const uint64_t text_hash = md_hash64(text.c_str(), text.length(), 0);
            if (text_hash != state.script.text_hash && !state.script.compile_ir) {
                state.script.compile_ir = true;
                state.script.time_since_last_change = 1.0e9;
            }
            state.script.text_hash = text_hash;
        }

        // The display units changed: the marks' texts are written again, from the IR their markers came from
        if (state.script.ir && !state.script.compile_ir && state.script.marks_units_version &&
            state.script.marks_units_version != display_units::version()) {
            state.script.marks_units_version = display_units::version();
            const size_t num_tokens = script::num_marks(state.script.ir);
            const script::Mark* vis_tokens = script::marks(state.script.ir);
            for (size_t i = 0; i < num_tokens; ++i) {
                char text_buf[256];
                const md_str_t text = script::mark_text(text_buf, sizeof(text_buf), vis_tokens[i]);
                script_editor::markers_set_text(&state.editor_markers, state.script.first_mark_marker + i, text);
            }
        }

        if (state.script.compile_ir) {
            state.script.time_since_last_change += state.app.timing.delta_s;

            script_editor::markers_clear(&state.editor_markers);

            if (state.script.time_since_last_change > COMPILATION_TIME_DELAY_IN_SECONDS) {
                // The evaluations are of what is about to be replaced, so they are stopped. Their IR is not
                // affected: the compilation goes into a new one, and the old is freed once nothing holds it.
                if (state.script.eval) script::eval_interrupt(state.script.eval);

                // Try aquire all semaphores
                {
                    MD_DEFER {
                        flag_all_representations_as_dirty(&state);
                    };

                    // Now we hold all semaphores for the script
                    state.script.compile_ir = false;
                    state.script.time_since_last_change = 0;

                    std::string src = state.editor.GetText();
                    md_str_t src_str {src.data(), src.length()};

                    char buf[1024];
                    size_t len = md_path_write_cwd(buf, sizeof(buf));
                    md_str_t old_cwd = {buf, len};
                    MD_DEFER {
                        md_path_set_cwd(old_cwd);
                    };
                    
                    md_str_t cwd = {};
                    if (state.files.workspace[0] != '\0') {
                        cwd = md_path_folder(md_str_from_cstr(state.files.workspace));
                    } else if (const FileEntry* run_file = file_list_run_file(&state.files.list)) {
                        // The trajectory's folder, else the structure's
                        cwd = md_path_folder(md_str_from_cstr(run_file->path));
                    }
                    if (!md_str_empty(cwd)) {
                        md_path_set_cwd(cwd);
                    }

                    // The user's groups, which v1 names as identifiers, as it named the stored selections they were. VIAL
                    // selects them as every group, group('name'), and is given none.
                    const md_group_data_t& groups = state.mold.sys.group;
                    script::NamedSet* sets = (script::NamedSet*)md_alloc(frame_alloc, MD_MAX(groups.count, 1) * sizeof(script::NamedSet));
                    size_t num_sets = 0;
                    if (state.script.language == script::Language::V1) {
                        for (size_t i = 0; i < groups.count; ++i) {
                            if (groups.origin[i] != MD_GROUP_ORIGIN_USER || !script::name_valid(script::Language::V1, groups.name[i])) continue;
                            sets[num_sets++] = script::NamedSet{groups.name[i], groups.atoms[i]};
                        }
                    }

                    // The previous IR is freed once nothing uses it (script_ir_collect). Empty text is not compiled:
                    // the IR holds the named sets only.
                    state.script.ir = script_ir_create(&state, src_str, script::CompileDesc{&state.mold.sys, sets, num_sets, md_str_from_cstr(state.mold.run)});
                    
                    if (src_str) {
                        // The markers copy what they need from the IR (it is freed below if it did not compile)
                        script_editor::Markers* markers = &state.editor_markers;
                        script_editor::markers_set_source(markers, src_str);

                        const size_t num_errors = script::num_errors(state.script.ir);
                        const script::Diagnostic* errors = script::errors(state.script.ir);
                        for (size_t i = 0; i < num_errors; ++i) {
                            // Errors win over everything they overlap
                            script_editor::markers_add(markers, script_editor::MarkerType_Error, INT32_MAX, errors[i].range, errors[i].text, errors[i].context);
                        }

                        const size_t num_warnings = script::num_warnings(state.script.ir);
                        const script::Diagnostic* warnings = script::warnings(state.script.ir);
                        for (size_t i = 0; i < num_warnings; ++i) {
                            script_editor::markers_add(markers, script_editor::MarkerType_Warning, INT32_MAX - 1, warnings[i].range, warnings[i].text, warnings[i].context);
                        }

                        // A mark's unit, and its value, are shown in the display units: written again when those change
                        const size_t num_tokens = script::num_marks(state.script.ir);
                        const script::Mark* vis_tokens = script::marks(state.script.ir);
                        state.script.first_mark_marker = script_editor::markers_count(markers);
                        state.script.marks_units_version = display_units::version();
                        for (size_t i = 0; i < num_tokens; ++i) {
                            const script::Mark& tok = vis_tokens[i];
                            char text_buf[256];
                            const md_str_t text = script::mark_text(text_buf, sizeof(text_buf), tok);
                            script_editor::markers_add(markers, script_editor::MarkerType_Visualization, tok.depth, tok.range, text, nullptr, tok.ref);
                        }
                        // What evaluating finds to fail is added after these (below), and replaced as it changes
                        state.script.num_compile_markers = script_editor::markers_count(markers);
                        state.script.eval_errors_version = 0;

                        if (script::valid(state.script.ir)) {
                            uint64_t ir_figerprint = script::fingerprint(state.script.ir);
                            if (state.script.ir_fingerprint != ir_figerprint) {
                                state.script.ir_fingerprint = ir_figerprint;
                            }
                        } else {
                            state.script.ir = nullptr;
                        }
                    }
                    viamd::event_system_broadcast_event(viamd::EventType_ViamdScriptCompiled, viamd::EventPayloadType_ApplicationState, &state);
                }
            }
        }

        // A script whose every property the evaluation holds as it is, moved to other lines or edited around them,
        // takes the evaluation over at once: nothing is computed, and its hover and marks follow the new text
        if (state.script.eval && state.script.ir && state.script.eval_ir != state.script.ir && !state.script.eval_init &&
            state.script.language == script::Language::V2 && !state.tasks.evaluate.running()) {
            const ScriptPlan p = script_plan(state, frame_alloc);
            if (p.valid && !p.changes && p.num_pending == 0) state.script.eval_init = true;
        }

        // IRs replaced, once no task may be on them. Before the evaluation is started again below, which could
        // otherwise keep a task running every frame
        script_ir_collect(&state);

        if (num_frames > 0) {
            if (state.script.eval_init) {
                if (state.tasks.evaluate.running()) {
                    script::eval_interrupt(state.script.eval);
                } else {
                    state.script.eval_init = false;

                    // The new evaluation takes over from the previous one: every property computed from the
                    // same thing keeps its values and is not evaluated again (script::eval_create).
                    // Not remade if the last compilation failed (in the same frame as the request).
                    script::Eval* prev = state.script.eval;
                    if (prev) viamd::event_system_broadcast_event(viamd::EventType_ViamdScriptEvalFree, viamd::EventPayloadType_ApplicationState, &state);
                    state.script.eval = nullptr;

                    if (script::valid(state.script.ir)) {
                        state.script.eval_ir = state.script.ir;
                        // The slots over periods come along, and what they hold where their property is taken over
                        const script::EvalDesc desc = { .num_frames = num_frames, .sys = &state.mold.sys, .run = md_str_from_cstr(state.mold.run),
                                                        .executor = task_system::executor() };
                        state.script.eval = script::eval_create(prev, state.script.eval_ir, desc, state.allocator.persistent);
                        if (state.script.eval) viamd::event_system_broadcast_event(viamd::EventType_ViamdScriptEvalInit, viamd::EventPayloadType_ApplicationState, &state);
                    }

                    if (prev) {
                        // The versions of the new evaluation carry on from the previous one's, so nothing derived
                        // from those can be taken for these: the caches stay
                        script::eval_free(prev);
                    } else {
                        // Its versions start over, in tables possibly allocated where earlier ones were
                        series_cache_free(&state);
                    }

                    state.script.evaluate = true;
                }
            }

            if (state.script.eval && script::valid(state.script.eval_ir) &&
                script::eval_fingerprint(state.script.eval) == script::fingerprint(state.script.eval_ir))
            {
                // The slots over periods follow their periods at once, also while evaluating (series_resolve_histogram).
                // Nothing is evaluated for them until Evaluate is pressed: what needs evaluation only starts when
                // asked to. A distribution needs none, it is kept per frame.
                if (state.script.evaluate) {
                    if (state.tasks.evaluate.running()) {
                        // Started again once it has stopped, over the frames which remain then. Nothing it has
                        // done is lost.
                        script::eval_interrupt(state.script.eval);
                    } else {
                        state.script.evaluate = false;
                        script::eval_reset_interrupt(state.script.eval);

                        // What is left to do, for the properties and the slots
                        const md_bitset_t pending = script::eval_pending_frames(state.script.eval, frame_alloc);
                        const size_t count = md_bitset_count(pending);
                        if (count > 0) {
                            md_array_resize(state.script.eval_frames, count, state.allocator.persistent);
                            size_t n = 0;
                            md_bitset_iter_t it = md_bitset_iter(pending);
                            while (md_bitset_iter_next(&it) && n < count) {
                                state.script.eval_frames[n++] = (uint32_t)it.idx;
                            }

                            // The IR is taken now and held until the task has finished: eval_ir may be replaced while
                            // it runs. Nor are the frames touched.
                            const script::Program* ir = state.script.eval_ir;
                            script::program_retain(ir);
                            script::Eval* eval = state.script.eval;
                            const uint32_t* frames = state.script.eval_frames;
                            // Once it has ended, run or cancelled: the IR it held goes
#if MEASURE_EVALUATION_TIME
                            const uint64_t t0 = (uint64_t)md_tick_now();
                            auto on_main = [&state, ir, t0, n](task_system::Status) {
                                VIAMD_LOG_INFO("Evaluation of %zu frames completed in: %.3fs", n, md_tick_to_seconds(md_tick_now() - t0));
                                script::program_release(ir);
                                viamd::event_system_broadcast_event(viamd::EventType_ViamdScriptEvalEnd, viamd::EventPayloadType_ApplicationState, &state);
                            };
#else
                            auto on_main = [&state, ir](task_system::Status) {
                                script::program_release(ir);
                                viamd::event_system_broadcast_event(viamd::EventType_ViamdScriptEvalEnd, viamd::EventPayloadType_ApplicationState, &state);
                            };
#endif
                            viamd::event_system_broadcast_event(viamd::EventType_ViamdScriptEvalBegin, viamd::EventPayloadType_ApplicationState, &state);
                            if (script::eval_whole(eval)) {
                                // v2: one call evaluates every pending frame, spreading them over the pool itself
                                state.tasks.evaluate.start(MD_STR_LIT("Evaluate script"), [&state, ir, eval]() {
                                    script::eval_frames(eval, ir, &state.mold.sys, md_str_from_cstr(state.mold.run), nullptr, 0);
                                }, on_main);
                            } else {
                                state.tasks.evaluate.start_for(MD_STR_LIT("Evaluate script"), (uint32_t)n, 1, [&state, ir, eval, frames](uint32_t beg, uint32_t end) {
                                    script::eval_frames(eval, ir, &state.mold.sys, md_str_from_cstr(state.mold.run), frames + beg, end - beg);
                                }, on_main);
                            }
                        }
                    }
                }
            }
        }

        // What the evaluation found to fail, marked in the source it was compiled from: the editor's while the
        // evaluation is of the program last compiled
        if (!state.script.compile_ir && state.script.eval && state.script.ir && state.script.eval_ir == state.script.ir) {
            const script::EvalErrors er = script::eval_errors(state.script.eval);
            if (er.version && er.version != state.script.eval_errors_version) {
                state.script.eval_errors_version = er.version;
                script_editor::markers_truncate(&state.editor_markers, state.script.num_compile_markers);
                for (size_t i = 0; i < er.count; ++i) {
                    script_editor::markers_add(&state.editor_markers, script_editor::MarkerType_Error, INT32_MAX, er.items[i].range, er.items[i].text, er.items[i].context);
                }
                for (size_t i = 0; i < er.num_warnings; ++i) {
                    script_editor::markers_add(&state.editor_markers, script_editor::MarkerType_Warning, INT32_MAX - 1, er.warnings[i].range, er.warnings[i].text, er.warnings[i].context);
                }
            }
        }

        recenter_update(&state);

        // The bonds formed and broken in the frame shown, before they are uploaded
        bond_tracking_update(&state);

		// Perform once per-frame updates of representations (if required)
		update_all_representations(&state);

        if (state.representation.atom_visibility_mask_dirty) {
            recompute_atom_visibility_mask(&state);
            state.representation.atom_visibility_mask_dirty = false;
        }

        // Everything which sets what the script visualizes has run
        script_vis_update(&state);

        if (state.script.vis_shown && state.script.vis_shown->text) {
            PUSH_CPU_SECTION("Draw vis text");
            ImGuiWindow* window = ImGui::FindWindowByName("Main interaction window");
            if (window) {
                ImDrawList* dl = window->DrawList;
                MD_ASSERT(dl);

                // Over the main view (view.screen_pos)
                const md_float2_t org = state.view.screen_pos;
                const md_float2_t res = state.view.screen_size;
                const md_float4x4_t mvp = state.view.param.matrix.curr.proj_no_jitter * state.view.param.matrix.curr.view;

                // Script text
                const ImU32 text_color = convert_color(state.script.text_color);
                const ImU32 rect_color = convert_color(state.script.text_bg_color);
                const float rect_rounding = 5.f;
                const ImVec2 rect_padding = ImVec2(4.f, 2.f);

                const script::Text* texts = state.script.vis_shown->text;
                size_t num_text = md_array_size(texts);
                for (size_t i = 0; i < num_text; ++i) {
                    const script::Text& vis_text = texts[i];

                    const md_float4_t p = md_float4x4_mul_float4(mvp, md_float4_from_float3(vis_text.pos, 1.0f));
                    const md_float4_t c = p / p.w;

                    // A label carrying a unit is a quantity, so it is shown in the same unit as the
                    // plots and re-formatted here rather than taken as mdlib spelled it. Anything
                    // else is drawn as it came.
                    char buf[64];
                    md_str_t str = vis_text.str;
                    if (!md_unit_is_none(vis_text.unit)) {
                        char unit_buf[32];
                        const double scl = display_units::factor_print(unit_buf, sizeof(unit_buf), vis_text.unit);
                        // The degree sign hugs the number the way the convention has it, everything else takes a space.
                        const char* sep = strcmp(unit_buf, "\xC2\xB0") == 0 ? "" : " ";
                        const int len = snprintf(buf, sizeof(buf), "%.2f%s%s", vis_text.value * scl, sep, unit_buf);
                        str = {buf, (size_t)MD_CLAMP(len, 0, (int)sizeof(buf) - 1)};
                    }

                    const ImVec2 text_size = ImGui::CalcTextSize(str.beg(), str.end());

                    if (-1 < c.x && c.x < 1 && -1 < c.y && c.y < 1 && -1 < c.z && c.z < 1) {
                        ImVec2 tc = {org.x + (c.x * 0.5f + 0.5f) * res.x, org.y + (-c.y * 0.5f + 0.5f) * res.y};
                        ImVec2 p0 = tc - text_size * 0.5f;
                        ImVec2 p1 = tc + text_size * 0.5f;
                        dl->AddRectFilled(p0 - rect_padding, p1 + rect_padding, rect_color, rect_rounding);
                        dl->AddText(p0, text_color, str.beg(), str.end());
                    }
                }
            }
            POP_CPU_SECTION();
        }

        // Also while the script editor has the keyboard: it was held back from there when this was F1, which the editor
        // takes to look up the word under the cursor; F2 means nothing to the editor
        if (ImGui::IsKeyPressed(KEY_RECENTER_ON_HIGHLIGHT)) {
			ViewFitRequest fit_request = {
				.app = state,
				.surface_id = interaction_surface_main,
                .xyzw = nullptr,
                .alloc = state.allocator.frame,
				.round = ViewFitRound_Highlight,
            };
			viamd::event_system_broadcast_event(viamd::EventType_ViamdViewFit, viamd::EventPayloadType_ViewFitRequest, &fit_request);

			if (fit_request.xyzw == nullptr) {
                // If no highlight, fallback to selection
                fit_request.round = ViewFitRound_Selection;
                viamd::event_system_broadcast_event(viamd::EventType_ViamdViewFit, viamd::EventPayloadType_ViewFitRequest, &fit_request);
			}
			if (fit_request.xyzw == nullptr) {
                // If no selection, fallback to all
                fit_request.round = ViewFitRound_Visible;
                viamd::event_system_broadcast_event(viamd::EventType_ViamdViewFit, viamd::EventPayloadType_ViewFitRequest, &fit_request);
            }

            size_t count = md_array_size(fit_request.xyzw);
            if (count > 0) {
                // Extract OBB from returned pointcloud
                md_float3_t com = md_geom_com((const float*)fit_request.xyzw, sizeof(md_float4_t), (const float*)fit_request.xyzw + 3, sizeof(md_float4_t), 0, count, 0);
                md_float3x3_t cov = md_float3x3_covariance_matrix_float4(fit_request.xyzw, 0, count, com);
                md_float3x3_eigen_t eigen = md_float3x3_eigen(cov);
                md_float3x3_t PCA = md_float3x3_orthonormalize(md_float3x3_extract_rotation(eigen.vectors));

                // Compute min and maximum extent along the PCA axes
                md_float3x3_t basis = md_float3x3_transpose(PCA);
                md_float3_t min_obb = md_float3_set1(FLT_MAX);
                md_float3_t max_obb = md_float3_set1(-FLT_MAX);

                // Transform the gto (x,y,z,cutoff) into the PCA frame to find the min and max extend within it
                for (size_t i = 0; i < count; ++i) {
                    md_float3_t xyz = md_float3_from_float4(fit_request.xyzw[i]);
                    xyz = md_float3x3_mul_float3(PCA, xyz);
                    min_obb = md_float3_min(min_obb, xyz);
                    max_obb = md_float3_max(max_obb, xyz);
                }

				md_float3_t ext = max_obb - min_obb;
				float max_ext = MD_MAX(ext.x, MD_MAX(ext.y, ext.z));

                if (max_ext > 3.0f) {
                    md_float3_t half_ext = (max_obb - min_obb) * 0.5f;
                    state.view.target = compute_optimal_view(com, half_ext, basis);
                } else {
                    state.view.target.position = com + state.view.target.orientation * md_float3_set(0, 0, state.view.target.distance);
                }
                state.view.target.position = md_float4x4_mul_float3(state.mold.unitcell_transform, state.view.target.position, 1.0f);
            }
            else {
                reset_view(&state.view.target, state.mold.state, (const md_bitset_t*)nullptr, state.view.camera.fov_y, view_aspect_ratio(state), &state.mold.sys, state.view.assembly);
            }
        }

        // The motivation for doing this is to reduce the frequency at which we invalidate and upload the atom flag field to the GPU
        // For large systems, this can be a costly operation: Consider a system of 100'000'000 atoms
        // The size of each bitfield to represent the mask would be 12.5 MB
        // Given a throughput of 10GB/s results in a time of 1.25 ms per bitfield.

        uint64_t h_hash = md_bitset_hash64(md_bitmask_view(&state.selection.highlight_mask), 0);
        uint64_t s_hash = md_bitset_hash64(md_bitmask_view(&state.selection.selection_mask), 0);
        uint64_t f_hash = md_hash64_combine(h_hash, s_hash);
        f_hash = md_hash64_combine(f_hash, state.selection.highlight_groups.key);
        state.render.selection_hash = s_hash;
        state.render.highlight_hash = h_hash;
        
        // What each representation is: not the bytes of the struct, which hold handles, pointers and flags that
        // change without the representation changing (its atom mask, for one, is replaced whenever it is evaluated)
        uint64_t r_hash = md_array_size(state.representation.reps);
        for (size_t i = 0; i < md_array_size(state.representation.reps); ++i) {
            const Representation& rep = state.representation.reps[i];
            const uint32_t kind[3] = { (uint32_t)rep.type, (uint32_t)rep.color_mapping, (uint32_t)representation_shown(state, rep) };
            r_hash = md_hash64(kind, sizeof(kind), r_hash);
            const md_str_t filt = md_str_from_cstrn(rep.filter.text, sizeof(rep.filter.text));
            r_hash = md_hash64(filt.ptr, filt.len, r_hash);
            r_hash = md_bitset_hash64(rep.atom_mask, r_hash);
        }

        // These represent the 'current' state so we can compare against it to see if they were modified
        static uint64_t highlight_hash = 0;
        static bool     highlight_empty = true;
        static uint64_t selection_hash = 0;
        static uint64_t representation_hash = 0;
        static uint64_t flag_hash = 0;

        if (h_hash != highlight_hash) {
            highlight_hash = h_hash;
            // The highlight fades in where there was none: from one atom to the next it stays
            const bool empty = md_bitmask_empty(&state.selection.highlight_mask);
            if (highlight_empty && !empty) {
                state.selection.highlight_time = ImGui::GetTime();
            }
            highlight_empty = empty;
            // enqueue the event here and do not broadcast (stall)
            viamd::event_system_enqueue_event(viamd::EventType_ViamdHighlightMaskChanged, viamd::EventPayloadType_ApplicationState, &state);
        }

        if (s_hash != selection_hash) {
            selection_hash = s_hash;
            // enqueue the event here and do not broadcast (stall)
            viamd::event_system_enqueue_event(viamd::EventType_ViamdSelectionMaskChanged, viamd::EventPayloadType_ApplicationState, &state);
        }

        if (f_hash != flag_hash) {
            flag_hash = f_hash;
            state.mold.dirty_gpu_buffers |= MolBit_DirtyFlags;
        }

        if (r_hash != representation_hash) {
            representation_hash = r_hash;
            // enqueue the event here and do not broadcast (stall)
            viamd::event_system_enqueue_event(viamd::EventType_ViamdRepresentationChanged, viamd::EventPayloadType_ApplicationState, &state);
        }

        // Process the queued events BEFORE uploading to the GPU and rendering.
        // The ViamdSystemStateChanged handler applies the toggled operations (recenter, apply
        // pbc, unwrap) directly to mold.state coordinates. update_md_buffers uploads those
        // coordinates and then clears dirty_gpu_buffers, so anything processed after it is not
        // merely rendered a frame late - it is discarded outright, because the next frame
        // re-interpolates mold.state from the trajectory before it is ever uploaded.
        viamd::event_system_process_event_queue();

        POP_GPU_SECTION();

        PUSH_GPU_SECTION("Upload");
        update_md_buffers(&state);
        POP_GPU_SECTION();

        measure_update(&state);

        PUSH_GPU_SECTION("Render");
        render(&state);
        POP_GPU_SECTION();

        PUSH_GPU_SECTION("Main thread tasks");
        task_system::run_main_queue();
        POP_GPU_SECTION();
        measure_frame_end();
        profiler::frame_end();

        // Reset frame allocator
        md_vm_arena_reset(frame_alloc);

        // Swap buffers
        application::swap_buffers(&state.app);
    }

    interrupt_async_tasks(&state);
    script_vis_reset(&state);
    series_cache_free(&state);

    viamd::event_system_broadcast_event(viamd::EventType_ViamdShutdown);

    // shutdown subsystems
    es_planes_shutdown();

    VIAMD_LOG_DEBUG("Shutting down rendering...");
    md_gl_list_free(&state.gfx.world);
    md_gl_list_free(&state.gfx.overlay);
    md_gl_post_destroy(state.gl.post);
    md_gl_surfaces_destroy(state.gl.surfaces);
    md_gl_post_history_destroy(state.gl.history);
    md_gl_shutdown();
    state.gl = {};
    md_gl_set_profiler(nullptr, nullptr);
    profiler::shutdown();
    VIAMD_LOG_DEBUG("Shutting down volume...");
    volume::shutdown();
    md_gl_surfaces_history_free(&iso_mesh_history);
    for (size_t i = 0; i < md_array_size(state.representation.reps); ++i) {
        electronic_structure_mesh_free(&state, &state.representation.reps[i].electronic_structure);
        // what its field has under way holds the GPU stream and pool tasks: both still here
        surface_field_free(&state.representation.reps[i].electronic_structure.field_vol);
        surface_field_free(&state.representation.reps[i].electronic_structure.source_vol);
    }
    iso_meshes_shutdown(&state);    // what the isosurface meshes' pool tasks made, on the GPU stream
    raytrace::shutdown();
    // Its preload is a pool job: before the pool goes. Whatever else reads it was waited for above (the fields' builds)
    density_cache_destroy(state.mold.density_cache);
    state.mold.density_cache = nullptr;
    VIAMD_LOG_DEBUG("Shutting down task system...");
    task_system::shutdown();        // the step jobs left end first: their pieces in flight complete, their memory goes after

    md_gl_gbuffer_free(&state.gbuffer);
    md_gl_marks_free(&state.marks);
    image_free(&state);
    lens_free();
#if MD_ENABLE_GPU
    if (state.gpu_device) {
        // A queued readback writes into a GL texture and frees its staging memory, so nothing
        // below may go until the queue has run out.
        gpu_volume_jobs_drain(&state);
        system_gpu_data_free(&state);
        md_gto_int_gpu_shutdown();
        md_gto_iso_gpu_shutdown();

        md_gpu_texture_destroy(state.gpu_volume);
        if (state.gpu_plane) md_gpu_texture_destroy(state.gpu_plane);
        state.gpu_plane = nullptr;
        state.gpu_volume = nullptr;
        state.gpu_stream = nullptr;

        md_gpu_device_destroy(state.gpu_device);
        state.gpu_device = nullptr;
    }
#endif
    application::shutdown(&state.app);

    return 0;
}

// #misc

// The isosurface meshes are drawn, and the translucent traced, from the same points of a pixel: the image of them is scaled by their light
// (raytrace::shade_layers), and along an outline, where it is of two surfaces, that would else be the light of only one. The jitter goes on
// with every frame, but where a frame has time for some parts of the image alone it takes several for all to be traced from one point.
// So the point stays until they are, and the next is of their own: that of the last frame that moved is the first of a view that stands
// still, as the mean of the meshes begins with it. Volumes alone are drawn with the jitter, and have no mean over the points. Of a view
// through the lens there is one frame
static void update_layers_proj(ApplicationState* data) {
    ViewParam& param = data->view.param;
    const auto& curr = param.matrix.curr;
    const auto& prev = param.matrix.prev;
    param.matrix.layers_proj = curr.proj;
    if (lens.on) return;

    const auto& rt = ray_tracing;
    auto& points = ray_tracing.points;
    if (!ray_tracing_on(data) || rt.scene != rt.last_scene || iso_mesh_history.frame == 0) {
        points = {};
        return;
    }
    const auto& sequence = data->view.jitter.sequence;
    const bool jittered = memcmp(&curr.proj, &curr.proj_no_jitter, sizeof(curr.proj)) != 0;
    const bool still = !data->render.atoms_moved && memcmp(&curr.view, &prev.view, sizeof(curr.view)) == 0 &&
                       memcmp(&curr.proj_no_jitter, &prev.proj_no_jitter, sizeof(curr.proj_no_jitter)) == 0;
    if (!still) {
        points = {.at = jittered ? param.jitter.curr : sequence[0] - 0.5f};
    } else {
        if (iso_mesh_history.frame == 1) points.count = 0;       // The mean of the meshes began anew, with this one
        // The one of them, or the other, may be done first: then the points are those that both have
        const bool traced = data->render.traced && rt.traced.samples > 0;
        const bool all    = traced || iso_mesh_history.frame >= MD_GL_SURFACES_MAX_FRAMES;
        const bool wait   = !traced && (rt.still < RAY_TRACING_STILL_FRAMES || raytrace::between_parts());
        if (!wait && (!all || points.count > 0)) {
            points.next = all ? (points.next + 1) % points.count : points.count++;
            points.at   = sequence[(points.next + 1) % JITTER_SEQUENCE_MAX] - 0.5f;
        }
    }
    // As the jitter: the pixels move over the image, which moves the other way
    md_float4x4_t offset = md_float4x4_ident();
    offset.elem[3][0] = -2.0f * points.at.x / (float)data->gbuffer.width;
    offset.elem[3][1] = -2.0f * points.at.y / (float)data->gbuffer.height;
    param.matrix.layers_proj = offset * curr.proj_no_jitter;
}

static void update_view_param(ApplicationState* data) {
    ViewParam& param = data->view.param;
    param.matrix.prev = param.matrix.curr;
    param.jitter.prev = param.jitter.curr;

    // The copies of the scene, as of this frame and the last: as many as before, or they did not move
    {
        md_array(md_float4x4_t)& curr = data->view.periodic_transforms;
        md_array(md_float4x4_t)& prev = data->view.periodic_transforms_prev;
        md_array_shrink(prev, 0);
        md_array_push_array(prev, curr, md_array_size(curr), persistent_alloc);
        compute_periodic_transforms(&curr, *data, persistent_alloc);
        if (md_array_size(prev) != md_array_size(curr)) {
            md_array_shrink(prev, 0);
            md_array_push_array(prev, curr, md_array_size(curr), persistent_alloc);
        }
    }
    // The copies of the assembly shown, which stand still
    if (data->view.assembly >= 0 && (size_t)data->view.assembly >= data->mold.sys.assembly.count) {
        data->view.assembly = -1;
    }
    assembly_transforms(&data->view.assembly_transforms, &data->view.assembly_copy_offset, data->mold.sys, data->view.assembly, persistent_alloc);
    // And the subsets of its parts, which its copies draw: made when another is shown
    assembly_subsets_update(data);

    param.clip_planes.near = data->view.camera.near_plane;
    param.clip_planes.far = data->view.camera.far_plane;
    param.fov_y = data->view.camera.fov_y;
    param.resolution = {(float)data->gbuffer.width, (float)data->gbuffer.height};

    param.matrix.curr.view = camera_world_to_view_matrix(data->view.camera) * data->mold.unitcell_transform;
    param.matrix.inv.view  = md_float4x4_inverse(data->mold.unitcell_transform) * camera_view_to_world_matrix(data->view.camera);

    const float n = data->view.camera.near_plane;
    const float f = data->view.camera.far_plane;
    const float aspect_ratio = (float)data->gbuffer.width / (float)data->gbuffer.height;

    if (taa_active(data) && data->visuals.temporal_aa.jitter) {
        // Those through the lens by their number: the frames of the light come between them, and would take some of the positions
        static uint32_t frame = 0;
        const uint32_t i = (lens.on ? (uint32_t)lens.count : ++frame) % jitter_count(data);
        param.jitter.curr = data->view.jitter.sequence[i] - 0.5f;
        if (data->view.mode == CameraMode::Perspective) {
            const md_float2_t j = param.jitter.curr;
            param.matrix.curr.proj = camera_view_to_clip_matrix_persp(data->view.camera, data->gbuffer.width, data->gbuffer.height, j.x, j.y);
            param.matrix.inv.proj  = camera_clip_to_view_matrix_persp(data->view.camera, data->gbuffer.width, data->gbuffer.height, j.x, j.y);
            param.matrix.curr.proj_no_jitter = camera_view_to_clip_matrix_persp(data->view.camera, aspect_ratio);
        } else {
            const float h = data->view.camera.distance * tanf(data->view.camera.fov_y * 0.5f);
            const float w = aspect_ratio * h;
            const md_float2_t scl = {w / data->gbuffer.width * 2.0f, h / data->gbuffer.height * 2.0f};
            const md_float2_t j = param.jitter.curr * scl;
            param.matrix.curr.proj = camera_view_to_clip_matrix_ortho(-w + j.x, w + j.x, -h + j.y, h + j.y, n, f);
            param.matrix.inv.proj  = camera_clip_to_view_matrix_ortho(-w + j.x, w + j.x, -h + j.y, h + j.y, n, f);
            param.matrix.curr.proj_no_jitter = camera_view_to_clip_matrix_ortho(-w, w, -h, h, n, f);

        }
    } else {
        param.jitter.curr = {0,0};
        if (data->view.mode == CameraMode::Perspective) {
            param.matrix.curr.proj = camera_view_to_clip_matrix_persp(data->view.camera, aspect_ratio);
            param.matrix.inv.proj = camera_clip_to_view_matrix_persp(data->view.camera, (float)data->gbuffer.width / (float)data->gbuffer.height);
        } else {
            const float h = data->view.camera.distance * tanf(data->view.camera.fov_y * 0.5f);
            const float w = aspect_ratio * h;
            param.matrix.curr.proj = camera_view_to_clip_matrix_ortho(-w, w, -h, h, n, f);
            param.matrix.inv.proj = camera_clip_to_view_matrix_ortho(-w, w, -h, h, n, f);
        }
        param.matrix.curr.proj_no_jitter = param.matrix.curr.proj;
    }

    if (data->view.mode == CameraMode::Perspective && (data->view.lens.x != 0.0f || data->view.lens.y != 0.0f)) {
        // The radius of the lens is that by which what is at infinity moves by the aperture, a part of the height of the view
        const float focus = MD_MAX(data->visuals.dof.focus_depth, 1.0e-3f);
        const float radius = 2.0f * focus * data->visuals.dof.aperture * 0.01f / param.matrix.curr.proj_no_jitter.elem[1][1];
        const float x = data->view.lens.x * radius, y = data->view.lens.y * radius;
        md_float4x4_t skew = md_float4x4_ident(), skew_inv = skew;
        skew.elem[2][0] = -x / focus;
        skew.elem[2][1] = -y / focus;
        skew_inv.elem[2][0] = x / focus;
        skew_inv.elem[2][1] = y / focus;
        param.matrix.curr.view = md_float4x4_translate(-x, -y, 0.0f) * param.matrix.curr.view;
        param.matrix.inv.view  = param.matrix.inv.view * md_float4x4_translate(x, y, 0.0f);
        param.matrix.curr.proj = param.matrix.curr.proj * skew;
        param.matrix.inv.proj  = skew_inv * param.matrix.inv.proj;
        param.matrix.curr.proj_no_jitter = param.matrix.curr.proj_no_jitter * skew;
    }

    param.matrix.curr.norm = md_float4x4_transpose(param.matrix.inv.view);
    update_layers_proj(data);
}

// ### DRAW WINDOWS ###
static void draw_main_menu(ApplicationState* data) {
    MD_ASSERT(data);
    bool new_clicked = false;
    char path_buf[2048] = "";

    if (ImGui::BeginMainMenuBar()) {
        if (ImGui::BeginMenu("File")) {
            if (ImGui::MenuItem("Open File...", "CTRL+L")) {
                if (application::file_dialog(path_buf, sizeof(path_buf), application::FileDialogFlag_Open)) {
                    file_queue_push(&data->file_queue, md_str_from_cstr(path_buf), FileFlags_ShowDialogue);
                }
            }
            if (ImGui::MenuItem("Open Workspace...", "CTRL+O")) {
                if (application::file_dialog(path_buf, sizeof(path_buf), application::FileDialogFlag_Open, WORKSPACE_FILE_EXTENSION)) {
                    load_workspace(data, md_str_from_cstr(path_buf));
                }
            }
            if (ImGui::MenuItem("Save Workspace", "CTRL+S")) {
                if (strnlen(data->files.workspace, sizeof(data->files.workspace)) == 0) {
                    if (application::file_dialog(path_buf, sizeof(path_buf), application::FileDialogFlag_Save, WORKSPACE_FILE_EXTENSION)) {
                        save_workspace(data, {path_buf, strnlen(path_buf, sizeof(path_buf))});
                    }
                } else {
                    save_workspace(data, md_str_from_cstr(data->files.workspace));
                }
            }
            if (ImGui::MenuItem("Save Workspace As...")) {
                if (application::file_dialog(path_buf, sizeof(path_buf), application::FileDialogFlag_Save, WORKSPACE_FILE_EXTENSION)) {
                    save_workspace(data, {path_buf, strnlen(path_buf, sizeof(path_buf))});
                }
            }
            ImGui::Separator();
            if (ImGui::MenuItem("Quit", "ALT+F4")) {
                data->app.window.should_close = true;
            }
            ImGui::EndMenu();
        }
        /*
        if (ImGui::BeginMenu("Edit")) {
        if (ImGui::MenuItem("Undo", "CTRL+Z")) {
        }
        if (ImGui::MenuItem("Redo", "CTRL+Y", false, false)) {
        }  // Disabled item
        ImGui::Separator();
        if (ImGui::MenuItem("Cut", "CTRL+X")) {
        }
        if (ImGui::MenuItem("Copy", "CTRL+C")) {
        }
        if (ImGui::MenuItem("Paste", "CTRL+V")) {
        }
        ImGui::EndMenu();
        }
        */
        if (ImGui::BeginMenu("Visuals")) {
            const bool basic_shading = data->visuals.shading.mode == ShadingMode::Basic;
            const float gap = ImGui::GetStyle().ItemInnerSpacing.x;

            // A menu sizes itself to what is in it, and the rows fill what there is: the width is set here
            ImGui::Dummy(ImVec2(ImGui::GetFontSize() * 26.0f, 0.0f));

            // The display first, then sections in the order the image is made: what is seen, how it is lit, what the camera
            // does with the light, how the result is smoothed; then how isosurfaces are drawn. The effects that
            // can be turned off have the switch on their header, and their settings only while they are on.
            prop::begin("visuals");

            // The computer's settings (VSync, the ambient occlusion and the anti-aliasing here; Isosurfaces marks its own)
            // are kept as they are set: the .ini
            bool machine_dirty = false;

            if (prop::section("Display")) {
                prop::row("vsync", "Limit the frame rate to the display's refresh rate");
                machine_dirty |= ImGui::Checkbox("##vsync", &data->app.window.vsync);

                // A fraction of each side, in steps of 5 %, and the size it renders at beside it
                prop::row("resolution", "Render the scene at this fraction of the display's resolution and upscale it.\n"
                                        "TAA rebuilds the detail over frames: a still view comes close to the full resolution, a moving one is softer.\n"
                                        "FXAA, or no anti-aliasing, upscales each frame on its own: softer.\n"
                                        "Screenshots are rendered at the full resolution.");
                uint32_t rw = 0, rh = 0;
                const ViewPixels vpx = view_pixels(data);
                render_size(data, vpx.width, vpx.height, &rw, &rh);
                char size_text[32];
                snprintf(size_text, sizeof(size_text), "%u x %u", rw, rh);
                ImGui::SetNextItemWidth(prop::control_width_before(size_text));
                float percent = data->settings.render_scale * 100.0f;
                if (ImGui::SliderFloat("##resolution", &percent, RENDER_SCALE_MIN * 100.0f, 100.0f, "%.0f %%")) {
                    data->settings.render_scale = MD_CLAMP(roundf(percent / 5.0f) * 0.05f, RENDER_SCALE_MIN, 1.0f);
                    machine_dirty = true;
                }
                ImGui::SameLine(0.0f, 2.0f * gap);
                ImGui::TextDisabled("%s", size_text);

                prop::row("lazy rendering", "Render the scene only when something in it changes, and show the last image otherwise: "
                                            "it saves power, on a laptop the battery.\n"
                                            "Hovering and selecting only draw their marks again.");
                machine_dirty |= ImGui::Checkbox("##lazy_rendering", &data->settings.lazy_rendering);
                prop::section_end();
            }

            if (prop::section("View")) {
                prop::row("camera");
                const char* reset_label = "reset";
                const float reset_w = ImGui::CalcTextSize(reset_label).x + 2.0f * ImGui::GetStyle().FramePadding.x;
                ImGui::SetNextItemWidth(MD_MAX(prop::control_width() - reset_w - gap, 1.0f));
                ImGui::Combo("##camera", (int*)(&data->view.mode), "Perspective\0Orthographic\0");
                ImGui::SameLine(0.0f, gap);
                if (ImGui::Button(reset_label)) {
                    reset_view(&data->view.target, data->mold.state, &data->representation.visibility_mask, data->view.camera.fov_y, view_aspect_ratio(*data),
                               &data->mold.sys, data->view.assembly);
                }
                ImGui::SetItemTooltip("Frame what is shown again, from the default direction");
                if (data->view.mode == CameraMode::Perspective) {
                    float fov = MD_RAD_TO_DEG(data->view.camera.fov_y);
                    prop::row("field of view");
                    if (ImGui::SliderFloat("##fov", &fov, 12.5f, 80.0f, (const char*)u8"%.1f°")) {
                        data->view.camera.fov_y = MD_DEG_TO_RAD(fov);
                    }
                }
                const md_assembly_data_t& assemblies = data->mold.sys.assembly;
                if (assemblies.count > 0) {
                    prop::row("assembly", "The biological assembly the file describes (a dimer, the shell of a virus) in place of the\n"
                                          "coordinates as they are: the copies of its chains its operators make, drawn by instancing.\n"
                                          "The atoms of a copy are those of the file, and pick and select as them. The operators place\n"
                                          "the coordinates as the file gives them: centering, wrapping and making whole (Operations)\n"
                                          "are not applied while one is shown, and coordinates they moved before stay moved.");
                    // A chain of an assembly: a copy of a polymer strand, a part of the instances it copies
                    auto num_chains = [&](size_t asm_idx) {
                        const md_system_t& sys = data->mold.sys;
                        size_t n = 0;
                        for (size_t g = assemblies.group_offset[asm_idx]; g < assemblies.group_offset[asm_idx + 1]; ++g) {
                            const AssemblyGroup group = assembly_group(assemblies, g);
                            // The strands, each once whatever its segments
                            size_t polymers = 0;
                            int32_t last_strand = -1;
                            for (const md_instance_idx_t* k = group.inst; k < group.inst_end; ++k) {
                                const md_urange_t res = md_system_instance_residue_range(&sys, (size_t)*k);
                                for (uint32_t r = res.beg; r < res.end;) {
                                    const md_part_idx_t part = md_system_part_find_by_residue_idx(&sys, r);
                                    if (part < 0) break;
                                    const int32_t strand = md_system_part_strand(&sys, (size_t)part);
                                    if (strand >= 0 && strand != last_strand) polymers += 1;
                                    if (strand >= 0) last_strand = strand;
                                    r = md_system_part_residue_range(&sys, (size_t)part).end;
                                }
                            }
                            n += polymers * (size_t)(group.oper_end - group.oper);
                        }
                        return n;
                    };
                    char preview[64] = "As deposited";
                    if (data->view.assembly >= 0 && (size_t)data->view.assembly < assemblies.count) {
                        const md_str_t id = md_assembly_id(&assemblies, (size_t)data->view.assembly);
                        snprintf(preview, sizeof(preview), "Assembly " MD_STR_FMT " (%zu chains)", MD_STR_ARG(id), num_chains((size_t)data->view.assembly));
                    }
                    int chosen = data->view.assembly;
                    ImGui::SetNextItemWidth(prop::control_width());
                    if (ImGui::BeginCombo("##assembly", preview)) {
                        if (ImGui::Selectable("As deposited", data->view.assembly < 0)) chosen = -1;
                        for (size_t k = 0; k < assemblies.count; ++k) {
                            char label[64];
                            const md_str_t id = md_assembly_id(&assemblies, k);
                            snprintf(label, sizeof(label), "Assembly " MD_STR_FMT " (%zu chains)##%zu", MD_STR_ARG(id), num_chains(k), k);
                            if (ImGui::Selectable(label, data->view.assembly == (int)k)) chosen = (int)k;
                        }
                        ImGui::EndCombo();
                    }
                    if (chosen != data->view.assembly) {
                        // Its copies at once (they are set every frame, update_view_param), and what is shown changes
                        // its extent: the view frames it
                        data->view.assembly = chosen;
                        assembly_transforms(&data->view.assembly_transforms, &data->view.assembly_copy_offset, data->mold.sys, chosen, persistent_alloc);
                        reset_view(&data->view.target, data->mold.state, &data->representation.visibility_mask, data->view.camera.fov_y, view_aspect_ratio(*data), &data->mold.sys, chosen);
                        // Room to zoom out to all of it
                        data->view.trackball_param.max_distance = MD_MAX(data->view.trackball_param.max_distance, data->view.target.distance * 10.0f);
                    }
                }
                if (md_unitcell_flags(&data->mold.state.unitcell) != 0) {
                    prop::row("periodic images", "The scene again in the neighboring cells, this many each way along a, b and c:\n"
                                                 "1 1 1 shows the 26 cells around it. A representation can leave itself out\n"
                                                 "(its periodic images, under Representations). Not with an assembly shown.");
                    ImGui::BeginDisabled(data->view.assembly >= 0);
                    ImGui::SliderInt3("##periodic_images", data->view.periodic_images, 0, PERIODIC_IMAGES_MAX, "%d", ImGuiSliderFlags_AlwaysClamp);
                    ImGui::EndDisabled();
                }
                prop::section_end();
            }

            // How the scene is lit, how its colors are read, and what it is shown over
            if (prop::section("Shading")) {
                const char* modes[(int)ShadingMode::Count] = {"Physically Based", "Basic"};
                int mode = (int)data->visuals.shading.mode;
                prop::row("mode", "Physically Based: lit as a plastic-like material by a light and its surroundings, then tone mapped.\n"
                                  "Basic: the colors as they are picked where a surface faces the light, darker away from it. No tone mapping.");
                if (ImGui::Combo("##mode", &mode, modes, IM_ARRAYSIZE(modes))) {
                    data->visuals.shading.mode = (ShadingMode)mode;
                }
                prop::row("light", "Strength of the directional light, relative to the default (1).\n"
                                   "More makes the shapes stand out more, its shadows deeper, and the scene brighter. 0 leaves the surroundings only.");
                ImGui::SliderFloat("##light", &data->visuals.shading.light, 0.0f, 4.0f, (const char*)u8"%.2f×");
                if (!basic_shading) {
                    prop::row("environment", "Strength of the light from all around (a sky a little brighter than the ground), relative to the default (1).\n"
                                             "More softens the shading and brightens the side away from the light; the ambient occlusion darkens it in creases.\n"
                                             "At 1 for both, a color facing the viewer shows close to as picked (with sRGB colors and the Neutral curve);\n"
                                             "Exposure (Tone Mapping) scales all of the light.");
                    ImGui::SliderFloat("##environment", &data->visuals.shading.environment, 0.0f, 4.0f, (const char*)u8"%.2f×");
                } else {
                    prop::row("ambient", "How much of the color is left on the side facing away from the light");
                    ImGui::SliderFloat("##ambient", &data->visuals.shading.ambient, 0.0f, 1.0f, "%.2f");
                    prop::row("specular", "Strength of the white highlight, 0 for none");
                    ImGui::SliderFloat("##specular", &data->visuals.shading.specular, 0.0f, 1.0f, "%.2f");
                }
                const char* color_spaces[MD_GL_COLORS_COUNT] = {"sRGB", "Linear"};
                int colors = (int)data->visuals.shading.colors;
                prop::row("colors", "How the colors of atoms, cartoons and surfaces are read.\n"
                                    "sRGB: as picked and seen; a color in full light shows as its swatch.\n"
                                    "Linear: as the fraction of the light reflected per channel; lighter and paler than the swatch.\n"
                                    "The background always shows as picked.");
                if (ImGui::Combo("##colors", &colors, color_spaces, IM_ARRAYSIZE(color_spaces))) {
                    data->visuals.shading.colors = (md_gl_colors_t)colors;
                }
                prop::row("background", "Shown as picked, whatever the shading and tone mapping. It does not light the scene.");
                prop::color("##background", data->visuals.background.color.elem);
                prop::section_end();
            }

            // The visibilities of the two lights, found in what is on screen: the shadows (of the directional light) and
            // the ambient occlusion (of the surroundings). Each has its switch and its own settings beside it, the header's
            // switch is for both; they share the temporal filter and the time.
            bool* occlusion_switches[2] = {&data->visuals.shadows.enabled, &data->visuals.ssao.enabled};
            bool occlusion_toggled = false;
            if (prop::section_toggle_all("Shadows & Occlusion", occlusion_switches, 2, &occlusion_toggled, false,
                                         "Darken what less light reaches: the shadows of the directional light and the occlusion of the surroundings.\n"
                                         "Turns both off, or on; each has its own switch in the section.")) {
                const bool shadows_on = data->visuals.shadows.enabled;
                const bool ao_on = data->visuals.ssao.enabled;

                prop::row("shadows", "Shadows of the directional light: darken cavities and what lies behind other parts, where the light is blocked.\n"
                                     "How dark they are is how strong the light is against the surroundings (Shading: Light, Environment).\n"
                                     "Found in what is on screen: what is off screen, or hidden behind a surface, casts none.");
                machine_dirty |= ImGui::Checkbox("##shadows", &data->visuals.shadows.enabled);
                if (shadows_on) {
                    ImGui::SameLine(0.0f, gap);
                    ImGui::SetNextItemWidth(-FLT_MIN);
                    machine_dirty |= ImGui::SliderFloat("##softness", &data->visuals.shadows.softness, SHADOW_SOFTNESS_MIN, SHADOW_SOFTNESS_MAX,
                                                        (const char*)u8"softness %.1f°", ImGuiSliderFlags_AlwaysClamp);
                    ImGui::SetItemTooltip("The size of the light, as its angular radius. A larger light casts softer shadows,\n"
                                          "whose edges blur more the further they fall from what casts them.");
                }

                prop::row("ambient occlusion", "Darken creases and cavities, where less of the surroundings' light reaches (SSAO).\n"
                                               "Performance: point samples.\n"
                                               "Quality: screen-space slices with a visibility bitmask, finds creases and cavities more reliably and avoids halos behind small atoms.");
                machine_dirty |= ImGui::Checkbox("##ssao", &data->visuals.ssao.enabled);
                if (ao_on) {
                    const char* modes[(int)AmbientOcclusionMode::Count] = {"Performance", "Quality"};
                    int mode = (int)data->visuals.ssao.mode;
                    ImGui::SameLine(0.0f, gap);
                    ImGui::SetNextItemWidth(-FLT_MIN);
                    if (ImGui::Combo("##ssao_mode", &mode, modes, IM_ARRAYSIZE(modes))) {
                        data->visuals.ssao.mode = (AmbientOcclusionMode)mode;
                        machine_dirty = true;
                    }
                    const bool traced = data->visuals.ray_tracing.enabled;
                    prop::row("occlusion strength", traced ? "Not used by Ray Tracing, which finds how much light is occluded and how much is passed on together"
                                                           : "How much the ambient occlusion darkens. The shadows have no such setting: they are as dark as the light is strong.");
                    ImGui::BeginDisabled(traced);
                    machine_dirty |= ImGui::SliderFloat("##ssao_intensity", &data->visuals.ssao.intensity, 0.0f, 8.f, "%.2f");
                    ImGui::EndDisabled();
                }

                if (shadows_on || ao_on) {
                    // The history of the view is that of the TAA too: where there is one, both use it
                    const bool taa = taa_active(data);
                    prop::row("temporal filter", taa ? "Always on with TAA, which accumulates the frames as well"
                                                     : "Accumulate the shadows and the occlusion over frames: removes the flicker in crevasses and smooths the soft shadows.\n"
                                                       "Off gives a fixed sample pattern instead.");
                    ImGui::BeginDisabled(taa);
                    bool temporal = taa || data->visuals.occlusion_temporal;
                    if (ImGui::Checkbox("##occlusion_temporal", &temporal)) {
                        data->visuals.occlusion_temporal = temporal;
                        machine_dirty = true;
                    }
                    ImGui::EndDisabled();

                    // Their GPU time in the main view (the component windows' have their own). The filtering is of both at once
                    const float total_ms = profiler::gpu_ms("Occlusion", "Render");
                    if (total_ms > 0.0f) {
                        const float shadow_ms = shadows_on ? profiler::gpu_ms("Shadow", "Occlusion") : 0.0f;
                        const float ao_ms = ao_on ? profiler::gpu_ms("AO", "Occlusion") : 0.0f;
                        prop::row("GPU time");
                        ImGui::TextDisabled("%.2f ms", total_ms);
                        ImGui::SetItemTooltip("GPU time per frame\n"
                                              "Shadows: %.3f ms\n"
                                              "Ambient occlusion: %.3f ms\n"
                                              "Filtering, of both at once: %.3f ms",
                                              shadow_ms, ao_ms, MD_MAX(total_ms - shadow_ms - ao_ms, 0.0f));
                    }
                }
                prop::section_end();
            }
            machine_dirty |= occlusion_toggled;

            // All of the light, in the place of the above where it has been found
            auto& rt = data->visuals.ray_tracing;
            bool rt_toggled = false;
            if (prop::section_toggle("Ray Tracing", &rt.enabled, &rt_toggled, false,
                                     "Trace the light through the whole scene: the shadows, the ambient occlusion and the light the surfaces pass on to each other.\n"
                                     "It starts from what is found on screen, goes along when the view or the atoms move, and converges over many frames\n"
                                     "once they stand still. Whether the light casts shadows, and how soft they are, is set under Shadows & Occlusion.\n"
                                     "Transparent surfaces and volumes dim the light that passes through them, and are lit by it.\n"
                                     "Not traced: isosurfaces drawn without a mesh, and volumes beyond the third.")) {
                prop::row("bounces", "How many surfaces the light may meet on its way. 0: shadows and ambient occlusion alone.");
                machine_dirty |= ImGui::SliderInt("##bounces", &rt.bounces, 0, RAY_TRACING_BOUNCES_MAX, "%d", ImGuiSliderFlags_AlwaysClamp);
                if (rt.bounces > 0) {
                    prop::row("bounced light", "How much surfaces pass on to each other of the light that their colors reflect.\n"
                                               "The more, the brighter and the more colored what lies between them: with all of it, bright colors glow there.");
                    float percent = 100.0f * rt.bounce_light;
                    if (ImGui::SliderFloat("##bounce_light", &percent, 0.0f, 100.0f, "%.0f%%", ImGuiSliderFlags_AlwaysClamp)) {
                        rt.bounce_light = 0.01f * percent;
                        machine_dirty = true;
                    }
                }
                prop::row("samples", "Per pixel, after which the light is done and the image is kept.");
                machine_dirty |= ImGui::SliderInt("##samples", &rt.samples, RAY_TRACING_SAMPLES_MIN, RAY_TRACING_SAMPLES_MAX, "%d", ImGuiSliderFlags_AlwaysClamp | ImGuiSliderFlags_Logarithmic);
                prop::row("frame time", "What a frame may take while the light converges: longer frames converge sooner.\nHalf of it while the view moves.");
                machine_dirty |= ImGui::SliderFloat("##frame_ms", &rt.frame_ms, RAY_TRACING_FRAME_MS_MIN, RAY_TRACING_FRAME_MS_MAX, "%.0f ms", ImGuiSliderFlags_AlwaysClamp);
                prop::row("progress");
                if (ray_tracing.traced.samples > 0) ImGui::TextDisabled("%d / %d", ray_tracing.traced.samples, data->visuals.ray_tracing.samples);
                else ImGui::TextDisabled(ray_tracing.traced.light ? "goes along with the view" : ray_tracing.traced.done ? "too much in the scene" : "waits for the view to stand still");
                const raytrace::SceneInfo& info = raytrace::scene_info();
                ImGui::SetItemTooltip("%zu spheres, %zu capsules, %zu triangles, %zu copies\n%.1f MB, made in %.0f ms", info.spheres, info.capsules, info.triangles,
                                      info.copies, (double)info.bytes / (1024.0 * 1024.0), info.build_ms);
                prop::section_end();
            }
            machine_dirty |= rt_toggled;
#if EXPERIMENTAL_CONE_TRACED_AO == 1
            if (prop::section_toggle("Cone Traced AO", &data->visuals.cone_traced_ao.enabled)) {
                prop::row("intensity");
                ImGui::SliderFloat("##intensity", &data->visuals.cone_traced_ao.intensity, 0.01f, 5.f);
                prop::row("step scale");
                ImGui::SliderFloat("##step_scale", &data->visuals.cone_traced_ao.step_scale, 0.25f, 8.f);
                prop::section_end();
            }
#endif

            // What the camera and the display do with the light. Basic shading has none of it: shown, but not to be set.
            ImGui::BeginDisabled(basic_shading);
            if (prop::section_toggle("Tone Mapping", &data->visuals.tonemapping.enabled, nullptr, false,
                                     basic_shading ? "Not used by Basic shading, which shows the colors as they are picked"
                                                   : "Map the lighting into the colors a display can show.\nOff: no curve, what is brighter than white is clipped.")) {
                // ACES first: it is the default, the look the shading had before. None is that without a curve (exposure and
                // gamma apply to all of them), also where MD_GL_CURVE_NONE is stored, as it was before (visuals_post_settings).
                static const md_gl_curve_t tonemappers[] = {
                    MD_GL_CURVE_ACES,
                    MD_GL_CURVE_NEUTRAL,
                    MD_GL_CURVE_FILMIC,
                    MD_GL_CURVE_EXPOSURE_GAMMA,
                };
                static const char* tonemapper_names[] = {"ACES", "Neutral", "Filmic", "None"};
                int idx = (int)MD_COUNTOF(tonemappers) - 1;
                for (int i = 0; i < (int)MD_COUNTOF(tonemappers); ++i) {
                    if (tonemappers[i] == data->visuals.tonemapping.tonemapper) idx = i;
                }
                prop::row("curve", "ACES: a filmic curve with more contrast, which shifts and desaturates the colors.\n"
                                   "Neutral: the colors as they are, only the highlights are compressed (Khronos PBR Neutral).\n"
                                   "Filmic: John Hable's Uncharted 2 curve.\n"
                                   "None: no curve, what is brighter than white is clipped.");
                if (ImGui::Combo("##curve", &idx, tonemapper_names, IM_ARRAYSIZE(tonemapper_names))) {
                    data->visuals.tonemapping.tonemapper = tonemappers[idx];
                }
                prop::row("exposure", "Scales the light reaching the camera. At 1 a color on a surface facing the viewer shows close to as picked (Neutral)");
                ImGui::SliderFloat("##exposure", &data->visuals.tonemapping.exposure, 0.01f, 10.f, "%.2f");
                prop::row("gamma", "An adjustment of the sRGB curve: 2.2 is the sRGB curve itself");
                ImGui::SliderFloat("##gamma", &data->visuals.tonemapping.gamma, 1.0f, 3.0f, "%.2f");
                prop::section_end();
            }
            ImGui::EndDisabled();

            if (prop::section_toggle("Depth of Field", &data->visuals.dof.enabled, nullptr, false, "Blur what lies away from the focus")) {
                prop::row("blur", "Blur of distant objects, in percent of the view height. Independent of zoom level");
                ImGui::SliderFloat("##blur", &data->visuals.dof.aperture, 0.0f, 4.0f, "%.2f %%");
                prop::section_end();
            }

            // The switch on the header, as the other effects', and the mode within; folded, as the switch is what is
            // mostly wanted, the mode and the temporal resolve's settings seldom
            bool aa_toggled = false;
            if (prop::section_toggle("Anti-Aliasing", &data->visuals.anti_aliasing.enabled, &aa_toggled, false,
                                     "Smooth jagged edges.\nOff: screenshots are a single sample.")) {
                const char* modes[(int)AntiAliasingMode::Count] = {"TAA", "FXAA"};
                int mode = (int)data->visuals.anti_aliasing.mode;
                prop::row("mode", "TAA: each frame blended with the ones before, rendered from slightly shifted views. The smoothest still image.\n"
                                  "FXAA: one pass over each frame on its own. Nothing is carried over from frame to frame, but edges crawl in motion and detail finer than a pixel flickers.");
                if (ImGui::Combo("##mode", &mode, modes, IM_ARRAYSIZE(modes))) {
                    data->visuals.anti_aliasing.mode = (AntiAliasingMode)mode;
                    machine_dirty = true;
                }
                if (taa_active(data)) {
                    // The temporal resolve's settings
                    prop::row("jitter", "The positions the view is shifted through, a frame each, that the edges of a still view are smoothed over.\n"
                                        "The image keeps a history of about its last 30 frames, so it gains little past 32; the isosurface meshes and\n"
                                        "transparent representations average 128 frames and gain up to 128. A still view takes longer to settle past 32.");
                    int jitter = jitter_samples_index(data->visuals.temporal_aa.jitter_samples);
                    if (ImGui::Combo("##jitter_samples", &jitter, jitter_samples_names, IM_ARRAYSIZE(jitter_samples_names))) {
                        data->visuals.temporal_aa.jitter_samples = jitter_samples_options[jitter];
                        machine_dirty = true;
                    }
                    prop::row("history min", "How much of the previous frames is kept where the image changes: lower is sharper in motion, higher is smoother");
                    machine_dirty |= ImGui::SliderFloat("##history_min", &data->visuals.temporal_aa.feedback_min, 0.5f, 1.0f, "%.2f");
                    prop::row("history max", "How much of the previous frames is kept where the image is still");
                    machine_dirty |= ImGui::SliderFloat("##history_max", &data->visuals.temporal_aa.feedback_max, 0.5f, 1.0f, "%.2f");
                    // On, and how much, on one row each: the amount means nothing while off
                    prop::row("motion blur", "Of the atoms while they move. A view that turns about a scene that stands still stays sharp");
                    machine_dirty |= ImGui::Checkbox("##motion_blur", &data->visuals.temporal_aa.motion_blur.enabled);
                    if (data->visuals.temporal_aa.motion_blur.enabled) {
                        ImGui::SameLine(0.0f, gap);
                        ImGui::SetNextItemWidth(-FLT_MIN);
                        machine_dirty |= ImGui::SliderFloat("##motion_blur_strength", &data->visuals.temporal_aa.motion_blur.motion_scale, 0.f, 2.0f, "strength %.2f");
                    }
                }
                prop::section_end();
            }
            machine_dirty |= aa_toggled;

            prop::end();
            if (machine_dirty) {
                app_settings::mark_dirty();
            }

            // The look (View to Depth of Field but the camera, and the ambient occlusion) is the workspace's: a new
            // session starts with the one saved here
            ImGui::Separator();
            ImGui::PushID("Defaults");
            const float half_w = 0.5f * (ImGui::GetContentRegionAvail().x - ImGui::GetStyle().ItemSpacing.x);
            if (ImGui::Button("save as default", ImVec2(half_w, 0))) {
                visual_look_save(data);
            }
            ImGui::SetItemTooltip("Start new sessions with this look: the shading, the background, the tone mapping and\n"
                                  "the depth of field. A workspace keeps its own and loads it. The rest of this menu is\n"
                                  "this computer's, kept as it is set.");
            ImGui::SameLine();
            if (ImGui::Button("reset to default", ImVec2(-FLT_MIN, 0))) {
                visual_look_restore(data);
            }
            ImGui::SetItemTooltip("Back to the look saved as default");
            ImGui::PopID();
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("Windows")) {
            // Where a window is listed is its path, and the order given with it (window_menu.h): the windows of the
            // application are added here, those of the components in answer to the request
            viamd::WindowMenuRequest windows;
            viamd::window_menu_add(&windows, "View/Representations",       &data->representation.show_window,   {.order = 10});
            viamd::window_menu_add(&windows, "View/Animation",             &data->animation.show_window,        {.order = 20});
            viamd::window_menu_add(&windows, "Analysis/Timelines",         &data->timeline.show_window,         {.order = 10});
            viamd::window_menu_add(&windows, "Analysis/Distributions",     &data->distributions.show_window,    {.order = 20});
            viamd::window_menu_add(&windows, "Scripting/Script Editor",    &data->show_script_window,           {.order = 10});
            viamd::window_menu_add(&windows, "Scripting/Script Reference", &data->show_script_reference_window, {.order = 20});
            viamd::window_menu_add(&windows, "Output/Structure Export",    &data->structure_export.show_window, {.order = 10});
            viamd::window_menu_add(&windows, "Developer/Profiler",         &data->show_profiler_window);
            viamd::event_system_broadcast_event(viamd::EventType_ViamdWindowMenuRequest, viamd::EventPayloadType_WindowMenuRequest, &windows);

            viamd::window_menu_draw(&windows);
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("Selection")) {
            // Highlighted while the menu is open: what an item hovered shows, else nothing
            md_bitmask_clear(&data->selection.highlight_mask);
            if (ImGui::BeginCombo("Select by", selection_granularity_str[(int)data->selection.granularity])) {
                for (SelectionGranularity g : selection_granularity_order) {
                    const bool current = g == data->selection.granularity;
                    if (ImGui::Selectable(selection_granularity_str[(int)g], current)) data->selection.granularity = g;
                    if (current) ImGui::SetItemDefaultFocus();
                }
                ImGui::EndCombo();
            }
            ImGui::SetItemTooltip("What a click or a dragged region in the viewport selects: single atoms,\nwhole fragments (a ring system, a functional group, a backbone, an alkyl chain), whole residues,\nwhole parts (a covalent piece of a molecule: a strand of a polymer with its caps, a glycan, a ligand),\nor whole molecules (atoms joined by bonds, with their residues and polymer chains)");
            size_t num_selected_atoms = md_bitmask_count(&data->selection.selection_mask);
            if (ImGui::MenuItem("Invert")) {
                md_bitmask_invert_range(&data->selection.selection_mask, 0, (uint32_t)data->mold.sys.atom.count);
            }
            if (ImGui::IsItemHovered()) {
                md_bitmask_assign(&data->selection.highlight_mask, md_bitmask_view(&data->selection.selection_mask));
                md_bitmask_invert_range(&data->selection.highlight_mask, 0, (uint32_t)data->mold.sys.atom.count);
            }
            if (ImGui::MenuItem("Query")) data->selection.query.show_window = true;
            if (num_selected_atoms == 0) ImGui::PushDisabled();
            if (ImGui::MenuItem("Grow"))  data->selection.grow.show_window = true;
            if (num_selected_atoms == 0) ImGui::PopDisabled();
            if (ImGui::MenuItem("Clear")) {
                md_bitmask_clear(&data->selection.selection_mask);
                single_selection_sequence_clear(&data->selection.single_selection_sequence);
            }
            ImGui::Spacing();
            ImGui::Separator();

            // The selection kept, as a group of the user's: System > Groups lists, renames and removes them
            if (num_selected_atoms == 0) ImGui::PushDisabled();
            if (ImGui::MenuItem("Store as Group")) store_selection_as_group(data);
            if (num_selected_atoms == 0) ImGui::PopDisabled();
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled)) {
                if (num_selected_atoms) md_bitmask_assign(&data->selection.highlight_mask, md_bitmask_view(&data->selection.selection_mask));
                ImGui::SetTooltip("Keep the selection as a group of the system, named sel1, sel2, ...: System > Groups lists,\n"
                                  "renames and removes them, and VIAL selects one as group('sel1')");
            }
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("Screenshot")) {
            ImGui::Checkbox("Hide GUI", &data->screenshot.hide_gui);
            ImGui::BeginDisabled(!data->screenshot.hide_gui);
            ImGui::Checkbox("Transparent background", &data->screenshot.transparent);
            ImGui::EndDisabled();
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled)) {
                ImGui::SetTooltip("Leave out the background, to put the image over something else: a PNG, without the GUI.\n"
                                  "Soft edges, what is out of focus and transparent surfaces let through what is behind them.\n"
                                  "Over the background color set here it looks as in the view.");
            }
            const bool transparent = data->screenshot.hide_gui && data->screenshot.transparent;
            if (data->screenshot.hide_gui) {
                data->screenshot.resolution = (ScreenshotResolution)MD_MIN((int)data->screenshot.resolution, (int)ScreenshotResolution::Count - 1);
                if (ImGui::BeginCombo("Resolution", screenshot_resolution_str[(int)data->screenshot.resolution])) {
                    for (int i = 0; i < (int)ScreenshotResolution::Count; ++i) {
                        if (ImGui::Selectable(screenshot_resolution_str[i], (i == (int)data->screenshot.resolution))) {
                            data->screenshot.resolution = (ScreenshotResolution)i;
                        }
                    }
                    ImGui::EndCombo();
                }

                switch (data->screenshot.resolution) {
                case ScreenshotResolution::View: {
                    // The main view's, as it is shown
                    const ViewPixels vpx = view_pixels(data);
                    data->screenshot.res_x = (int)vpx.width;
                    data->screenshot.res_y = (int)vpx.height;
                    break;
                }
                case ScreenshotResolution::FHD:
                    data->screenshot.res_x = 1920;
                    data->screenshot.res_y = 1080;
                    break;
                case ScreenshotResolution::QHD:
                    data->screenshot.res_x = 2560;
                    data->screenshot.res_y = 1440;
                    break;
                case ScreenshotResolution::UHD_4K:
                    data->screenshot.res_x = 3840;
                    data->screenshot.res_y = 2160;
                    break;
                case ScreenshotResolution::UHD_8K:
                    data->screenshot.res_x = 7680;
                    data->screenshot.res_y = 4320;
                    break;
                case ScreenshotResolution::Custom:
                    ImGui::InputInt("Res X", &data->screenshot.res_x);
                    ImGui::InputInt("Res Y", &data->screenshot.res_y);

                    data->screenshot.res_x = MD_CLAMP(data->screenshot.res_x, 640, 16384);
                    data->screenshot.res_y = MD_CLAMP(data->screenshot.res_y, 480, 16384);
                    break;
                default:
                    MD_ASSERT(false);
                }
            } else {
                data->screenshot.res_x = data->app.framebuffer.width;
                data->screenshot.res_y = data->app.framebuffer.height;
            }
            if (ImGui::MenuItem("Take Screenshot")) {
                if (application::file_dialog(path_buf, sizeof(path_buf), application::FileDialogFlag_Save, transparent ? MD_STR_LIT("png") : MD_STR_LIT("jpg,jpeg,png,bmp"))) {
                    size_t path_len = strnlen(path_buf, sizeof(path_buf));
                    md_str_t ext = md_path_ext({path_buf, path_len});
                    if (md_str_empty(ext)) {
                        ext = transparent ? MD_STR_LIT("png") : MD_STR_LIT("jpg");
                        path_len += snprintf(path_buf + path_len, sizeof(path_buf) - path_len, "." MD_STR_FMT, MD_STR_ARG(ext));
                    }
                    if (image_format_from_ext(ext) != ImageFormat_Unknown) {
                        data->screenshot.path_to_file = md_alloc_str(persistent_alloc, {path_buf, path_len});
                    }
                    else {
                        VIAMD_LOG_ERROR("Supplied image extension is not supported");
                    }
                }
                ImGui::GetCurrentWindow()->Hidden = true;
            }
            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("Operations")) {
            bool do_recenter = false;
            bool do_pbc = false;
            bool do_unwrap = false;
            bool do_bonds = false;
            bool redo_every_frame = false;
            auto& tracking = data->operations.bond_tracking;

            // Each operation can be applied to the frame shown now, or to every frame as it is shown.
            // The labels say what happens to the atoms, not what the operation is called internally.
            // Those which move the atoms are not, while an assembly is shown: its operators place the coordinates as
            // the file gives them (view.assembly)
            const bool assembly_shown = data->view.assembly >= 0;
            if (assembly_shown) {
                ImGui::TextDisabled("Centering, wrapping and making whole are not applied\nwhile an assembly is shown (View)");
            }
            ImGuiTableFlags flags = ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg;
            if (ImGui::BeginTable("##table", 3, flags)) {
                if (ImGui::IsWindowHovered()) {
                    md_bitmask_clear(&data->selection.highlight_mask);
                }
                ImGui::TableSetupColumn("Now");
                ImGui::TableSetupColumn("Every frame");
                ImGui::TableSetupColumn("Options");
                ImGui::TableHeadersRow();
                ImGui::BeginDisabled(assembly_shown);

                const float button_width = (ImGui::GetFontSize() / 20.f) * 175.f;
                const md_bitset_t& target_mask = recenter_get_active_target_mask(data);
                const bool recenter_available = !md_bitset_empty(target_mask);
                const char* no_target_tip =
                    "There is nothing to center on yet. Select atoms and choose 'Set as Centering Target' in the\n"
                    "right-click menu of the viewport, or tick " ICON_FA_COMMENT_DOTS " and pick the target with a query.";

                // ## Centering
                ImGui::TableNextRow();

                ImGui::TableSetColumnIndex(0);
                if (!recenter_available) {
                    ImGui::PushDisabled();
                }
                if (ImGui::Button("Center Target", ImVec2(button_width,0))) {
                    do_recenter = true;
                }
                if (!recenter_available) {
                    ImGui::PopDisabled();
                }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled)) {
                    if (!recenter_available) {
                        ImGui::SetTooltip("%s", no_target_tip);
                    } else {
                        ImGui::SetTooltip("Move everything so the target (highlighted) is in the middle of the box,\nor at the origin when there is no box");
                        // Highlight the target atoms that the system will be recentered around
                        md_bitmask_assign(&data->selection.highlight_mask, target_mask);
                    }
                }

                ImGui::TableSetColumnIndex(1);
                if (!recenter_available) {
                    ImGui::PushDisabled();
                }
                if (ImGui::Checkbox("##recenter", &data->operations.recenter) && data->operations.recenter) {
                    do_recenter = true;
                }
                if (!recenter_available) {
                    ImGui::PopDisabled();
                }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled)) {
                    ImGui::SetTooltip("%s", recenter_available ? "Keep the target in the middle of the box in every frame" : no_target_tip);
                }

                ImGui::TableSetColumnIndex(2);
                if (ImGui::Checkbox(ICON_FA_ANCHOR_LOCK "##keep-orientation", &data->operations.fixate_orientation) && data->operations.recenter) {
                    // Turning it on or off while centering every frame takes effect on the frame shown, not the next one
                    redo_every_frame = true;
                }
                ImGui::SetItemTooltip("Keep orientation: when centering, also turn everything so the target\nkeeps the orientation it has in the first frame.\nEverything is wrapped into the box around the target before it is turned,\nand the box turns with it.");

                ImGui::SameLine();
                ImGui::Checkbox(ICON_FA_COMMENT_DOTS "##target-query", &data->operations.recenter_query.enabled);
                ImGui::SetItemTooltip("Target by query: center on the atoms a query picks (evaluated every frame\nwhen it depends on it) instead of the target set from a selection");

                if (data->operations.recenter_query.enabled) {
                    auto& recenter_query = data->operations.recenter_query;
                    ImGui::SameLine();
                    if (filter_input("##recenter-query", &recenter_query.filter, data->script.language, filter_context(data))) {
                        recenter_mark_query_dirty(data);
                    }
                }

                // ## Periodic box
                ImGui::TableNextRow();

                ImGui::TableSetColumnIndex(0);
                if (ImGui::Button("Wrap into Box", ImVec2(button_width,0))) {
                    do_pbc = true;
                }
                ImGui::SetItemTooltip("Move every atom that is outside the periodic box back in through the opposite side\n(apply periodic boundary conditions). Molecules across the boundary are split.");

                ImGui::TableSetColumnIndex(1);
                if (ImGui::Checkbox("##pbc", &data->operations.apply_pbc) && data->operations.apply_pbc) {
                    do_pbc = true;
                }
                ImGui::SetItemTooltip("Wrap every atom into the periodic box in every frame");

                ImGui::TableNextRow();
                ImGui::TableSetColumnIndex(0);
                if (ImGui::Button("Make Whole", ImVec2(button_width, 0))) {
                    do_unwrap = true;
                }
                ImGui::SetItemTooltip("Join molecules that are split across the periodic box boundary,\nso each one is drawn in one piece (unwrap)");

                ImGui::TableSetColumnIndex(1);
                if (ImGui::Checkbox("##unwrap", &data->operations.unwrap_structures) && data->operations.unwrap_structures) {
                    do_unwrap = true;
                }
                ImGui::SetItemTooltip("Keep every molecule whole in every frame");

                ImGui::EndDisabled();

                // ## Bonds
                ImGui::TableNextRow();
                ImGui::TableSetColumnIndex(0);
                if (ImGui::Button("Recompute Bonds", ImVec2(button_width, 0))) {
                    do_bonds = true;
                }
                ImGui::SetItemTooltip("Guess the covalent bonds again from the distances between atoms in this frame, for when\n"
                                      "the file's bonds are wrong or a reaction should be the topology from here on.\n"
                                      "Changes the bonds of the system: the bonds a file, a topology or you gave stay.");

                ImGui::TableSetColumnIndex(1);
                if (ImGui::Checkbox("##track-bonds", &tracking.enabled)) {
                    tracking.scope_dirty = true;
                }
                ImGui::SetItemTooltip("Track bond changes: in every frame, show the bonds that form and break against the bonds\n"
                                      "of the system. The bonds of the system stay as they are.");

                ImGui::TableSetColumnIndex(2);
                if (tracking.enabled) {
                    ImGui::SetNextItemWidth(ImGui::GetFontSize() * 12.0f);
                    if (filter_input("##track-bonds-scope", &tracking.scope, data->script.language, filter_context(data), 0, nullptr, "all atoms")) {
                        tracking.scope_dirty = true;
                    }
                    if (ImGui::IsItemHovered() && !filter_completions_open() && tracking.scope.result.success) {
                        ImGui::SetTooltip("Where bonds are tracked: the bonds with an atom among those it picks.\nEmpty for every atom; a smaller scope is faster.");
                    }
                }
                ImGui::EndTable();
            }

            if (tracking.enabled) {
                const md_bond_delta_t* delta = bond_tracking_delta(data);
                if (delta) {
                    const size_t num_broken = md_bitset_count(delta->broken);
                    ImGui::Text("%zu formed, %zu broken in this frame (%.1f ms)", delta->num_formed, num_broken, tracking.time_ms);
                    if (ImGui::IsItemHovered()) {
                        // The atoms of the bonds that changed
                        md_bitmask_clear(&data->selection.highlight_mask);
                        for (size_t i = 0; i < delta->num_formed; ++i) {
                            md_bitmask_set_bit(&data->selection.highlight_mask, (uint32_t)delta->formed_pair[i].idx[0]);
                            md_bitmask_set_bit(&data->selection.highlight_mask, (uint32_t)delta->formed_pair[i].idx[1]);
                        }
                        md_bitset_iter_t it = md_bitset_iter(delta->broken);
                        while (md_bitset_iter_next(&it)) {
                            if (it.idx >= data->mold.sys.bond.count) break;
                            const md_atom_pair_t p = md_bond_pair(&data->mold.sys.bond, (md_bond_idx_t)it.idx);
                            md_bitmask_set_bit(&data->selection.highlight_mask, (uint32_t)p.idx[0]);
                            md_bitmask_set_bit(&data->selection.highlight_mask, (uint32_t)p.idx[1]);
                        }
                        ImGui::SetTooltip("The bonds formed are drawn as sticks and the broken ones are not drawn.\n"
                                          "Their atoms are highlighted.");
                    }
                } else if (!tracking.scope.result.success) {
                    ImGui::TextDisabled("The scope does not pick atoms: nothing is tracked");
                } else {
                    ImGui::TextDisabled("Nothing to track in this system");
                }

                ImGui::SameLine();
                const bool v2 = data->script.language == script::Language::V2;
                if (ImGui::SmallButton("Copy to Script")) {
                    // The same as a script value, to count or plot. v1: formed(d), broken(d), bond(d) of a bond_delta();
                    // VIAL: formed() and broken() of the scope, with the tracking's tolerance and breakable origins
                    char args[512] = "";
                    int len = 0;
                    const md_str_t scope = md_str_trim(md_str_from_cstr(tracking.scope.text));
                    if (!md_str_empty(scope)) len += snprintf(args + len, sizeof(args) - len, MD_STR_FMT, MD_STR_ARG(scope));
                    if (tracking.tolerance != MD_BOND_DELTA_TOLERANCE && len < (int)sizeof(args)) {
                        len += snprintf(args + len, sizeof(args) - len, "%stolerance=%.3g", len ? ", " : "", tracking.tolerance);
                    }
                    if (tracking.breakable != MD_BOND_DELTA_BREAKABLE && len < (int)sizeof(args)) {
                        len += snprintf(args + len, sizeof(args) - len, "%sbreakable=%s", len ? ", " : "", v2 ? "[" : "{");
                        bool first = true;
                        for (int o = MD_BOND_ORIGIN_FILE; o <= MD_BOND_ORIGIN_INFERRED && len < (int)sizeof(args); ++o) {
                            if (!(tracking.breakable & (1u << o))) continue;
                            len += snprintf(args + len, sizeof(args) - len, "%s'%s'", first ? "" : ", ", md_bond_origin_name((md_bond_origin_t)o));
                            first = false;
                        }
                        if (len < (int)sizeof(args)) len += snprintf(args + len, sizeof(args) - len, "%s", v2 ? "]" : "}");
                    }
                    char line[640];
                    if (v2) {
                        const md_str_t formed = create_unique_identifier(data->script.ir, MD_STR_LIT("formed"), data->allocator.frame);
                        const md_str_t broken = create_unique_identifier(data->script.ir, MD_STR_LIT("broken"), data->allocator.frame);
                        snprintf(line, sizeof(line), MD_STR_FMT " = formed(%s)", MD_STR_ARG(formed), args);
                        script_editor::append_line(data->editor, md_str_from_cstr(line));
                        snprintf(line, sizeof(line), MD_STR_FMT " = broken(%s)", MD_STR_ARG(broken), args);
                        script_editor::append_line(data->editor, md_str_from_cstr(line));
                    } else {
                        const md_str_t ident = create_unique_identifier(data->script.ir, MD_STR_LIT("bonds_delta"), data->allocator.frame);
                        snprintf(line, sizeof(line), MD_STR_FMT " = bond_delta(%s);", MD_STR_ARG(ident), args);
                        script_editor::append_line(data->editor, md_str_from_cstr(line));
                    }
                }
                if (v2) {
                    ImGui::SetItemTooltip("Add the same bond changes to the script, per frame: formed() and broken() with this\n"
                                          "scope, tolerance and breakable origins, to count them (len(...)) or select them");
                } else {
                    ImGui::SetItemTooltip("Add the same bond changes to the script, to count them over the frames\n"
                                          "(count(formed(d))) or select them (bond(d) is the bonds of each frame)");
                }

                if (ImGui::TreeNode("Advanced##track-bonds")) {
                    float tolerance = tracking.tolerance;
                    if (ImGui::SliderFloat("tolerance", &tolerance, 0.0f, 0.45f, "%.2f", ImGuiSliderFlags_AlwaysClamp)) {
                        tracking.tolerance = tolerance;
                    }
                    ImGui::SetItemTooltip("A bond breaks beyond (1 + tolerance) times its cutoff and forms within (1 - tolerance) times it,\n"
                                          "so that it does not flicker as it vibrates around the cutoff");
                    ImGui::TextUnformatted("breakable:");
                    for (int o = MD_BOND_ORIGIN_FILE; o <= MD_BOND_ORIGIN_INFERRED; ++o) {
                        ImGui::SameLine();
                        bool on = (tracking.breakable & (1u << o)) != 0;
                        if (ImGui::Checkbox(md_bond_origin_name((md_bond_origin_t)o), &on)) {
                            tracking.breakable = on ? (tracking.breakable | (1u << o)) : (tracking.breakable & ~(1u << o));
                        }
                    }
                    ImGui::SetItemTooltip("The bonds of which origins may break. A force field topology holds throughout a\n"
                                          "classical simulation, and bonds you added stay unless you say otherwise.");
                    if (ImGui::SmallButton("Defaults")) {
                        tracking.tolerance = MD_BOND_DELTA_TOLERANCE;
                        tracking.breakable = MD_BOND_DELTA_BREAKABLE;
                    }
                    ImGui::TreePop();
                }
            }

            if (redo_every_frame) {
                do_recenter = true;
                do_pbc     |= data->operations.apply_pbc;
                do_unwrap  |= data->operations.unwrap_structures;
            }

            // One pass, in the order that keeps them valid together, and in the lattice frame of the cell
            // even when the coordinates are turned (see apply_state_operations)
            if (!assembly_shown && apply_state_operations(data, do_recenter, do_pbc, do_unwrap)) {
                data->mold.dirty_gpu_buffers |= MolBit_DirtyPosition | MolBit_ClearVelocity;
            }

            if (do_bonds) {
                // The whole frame nearest the animation time, or the coordinates shown when there is no run
                recompute_bonds(data, (int64_t)(data->animation.frame + 0.5));
            }

            ImGui::EndMenu();
        }
        if (ImGui::BeginMenu("Settings")) {
            if (ImGui::Checkbox("Keep Representations", &data->settings.keep_representations)) {
                app_settings::mark_dirty();
            }
            ImGui::SetItemTooltip("Keep representations when loading new topology (does not apply for workspaces)\n");

            // Font
            int font_size_idx = nearest_font_size_index(data->settings.font_size);
            if (ImGui::Combo("Font Size", &font_size_idx, font_size_names, (int)MD_COUNTOF(font_size_names))) {
                data->settings.font_size = font_sizes[font_size_idx];
                apply_font_size(data);
                app_settings::mark_dirty();
            }

            // The script and every filter are in one language. Each language keeps a script of its own, which the
            // editor shows when it is chosen; what was evaluated is of the language left
            {
                static const char* names[] = {"mdscript (v1)", "VIAL (v2)"};
                int idx = data->script.language == script::Language::V2 ? 1 : 0;
                if (ImGui::Combo("Script Language", &idx, names, (int)MD_COUNTOF(names))) {
                    const script::Language lang = idx == 1 ? script::Language::V2 : script::Language::V1;
                    data->settings.script_language = lang;
                    script_switch_language(data, lang);
                    app_settings::mark_dirty();
                }
                ImGui::SetItemTooltip("The language of the script and of every filter. Chosen here, it is also the one\n"
                                      "a session starts in; a workspace opens in its own.\n"
                                      "Each keeps a script of its own: switching shows the other's in the editor,\n"
                                      "and what was evaluated has to be evaluated again.");
            }

			if (ImGui::TreeNode("Units")) {
                display_units::draw_settings_menu_items();
				ImGui::TreePop();
			}

            ImGui::EndMenu();
        }
        {
            // Fps counter
            static int num_frames = 0;
            static double acc_ms  = 0;
            static double avg_ms  = 0;

            double ms = (data->app.timing.delta_s * 1000);
            acc_ms += ms;
            num_frames += 1;

            if (acc_ms > 500) {
                avg_ms = acc_ms / num_frames;
                acc_ms = 0;
                num_frames = 0;
            }

            char fps_buf[64];
            snprintf(fps_buf, MD_COUNTOF(fps_buf), "%.2f ms (%.1f fps)", avg_ms, 1000.f / avg_ms);
            const float w = ImGui::CalcTextSize(fps_buf).x;
            ImGui::SetCursorPosX(ImGui::GetWindowContentRegionMax().x - w);
            ImGui::Text("%s", fps_buf);
            if (ImGui::IsItemHovered()) {
                // Where the frame goes, on the GPU and the CPU (all of it: Windows > Profiler)
                ImGui::BeginTooltip();
                profiler::draw_summary();
                ImGui::EndTooltip();
            }
        }
        ImGui::EndMainMenuBar();
    }

    if (new_clicked) ImGui::OpenPopup("Warning New");
}

void draw_notifications_window() {
    // Render toasts on top of everything, at the end of your code!
    // You should push style vars here
    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 5.f);
    ImGui::PushStyleColor(ImGuiCol_WindowBg, ImVec4(43.f / 255.f, 43.f / 255.f, 43.f / 255.f, 100.f / 255.f));
    ImGui::RenderNotifications();
    ImGui::PopStyleVar(1); // Don't forget to Pop()
    ImGui::PopStyleColor(1);
}

void draw_load_dataset_window(ApplicationState* data) {
    LoadDatasetWindowState& state = data->load_dataset;
    
    ImGui::SetNextWindowSize(ImVec2(300, 215), ImGuiCond_FirstUseEver);
    if (state.show_window) {
        ImGui::OpenPopup("Load Dataset");
    }

    if (ImGui::BeginPopupModal("Load Dataset", &state.show_window)) {
        const bool path_invalid = !state.path_is_valid && state.path_buf[0] != '\0';
        const int  loader_count = LoaderType_COUNT;

        if (path_invalid) ImGui::PushInvalid();
        if (ImGui::InputText("##path", state.path_buf, sizeof(state.path_buf))) {
            state.path_changed = true;
        }
        if (path_invalid) ImGui::PopInvalid();


        // @WORKAROUND(Robin): This show_file_dialog is only here to circumvent the issue that if you open a file dialog
        // Within the same frame as the button is clicked, the dialogue will open again after the closing the dialog.
        ImGui::SameLine();
        if (ImGui::Button("Browse") && !state.show_file_dialog) {
            state.show_file_dialog = true;
        }

        if (state.show_file_dialog) {
            state.show_file_dialog = false;
            if (application::file_dialog(state.path_buf, sizeof(state.path_buf), application::FileDialogFlag_Open)) {
                state.path_changed = true;
            }
        }

        md_str_t path = md_str_from_cstr(state.path_buf);

        if (state.path_changed) {
            state.path_changed = false;
            state.path_is_valid = md_path_is_valid(path) && !md_path_is_directory(path);

            // The loader a dropped file would get: from the extension, and from the contents where the extension
            // does not tell (Amber's mdout, prmtop and inpcrd have none, a .top may be Amber's)
            loader::LoaderState detected = {};
            if (state.path_is_valid) {
                loader::init(&detected, path, &data->mold.sys);
            }
            state.loader_idx = (int)detected.type;
        }

        if (ImGui::BeginCombo("Loader", loader::type_name(state.loader_idx).ptr)) {
            for (int i = 1; i < loader_count; ++i) {
                if (!loader::type_available(i)) continue;
                const char* str = loader::type_name(i).ptr;
                if (!str) continue;
                if (ImGui::Selectable(str, state.loader_idx == i)) {
                    state.loader_idx = i;
                }
            }
            ImGui::EndCombo();
        }

        // True if the button should be enabled
        bool load_button_enabled = (state.path_is_valid && state.loader_idx > -1);

        LoaderType   type = (LoaderType)(state.loader_idx);
        LoaderFlags flags = loader::type_flags(type);

        // Draw Options
        bool show_lammps_atom_format = state.path_is_valid && (type == LoaderType_LAMMPSDATA);
        if (show_lammps_atom_format) {
            const char** atom_format_names = md_lammps_atom_format_names();
            const char** atom_format_strings = md_lammps_atom_format_strings();

            if (state.atom_format_idx == -1) {
                // Try to determine format from file
                md_lammps_atom_format_t format = md_lammps_atom_format_from_file(path);
                state.atom_format_idx = format;
				const char* format_str = atom_format_strings[format];
                snprintf(state.atom_format_buf, sizeof(state.atom_format_buf), "%s", format_str);
            }
            state.atom_format_idx = MD_CLAMP(state.atom_format_idx, 0, MD_LAMMPS_ATOM_FORMAT_COUNT - 1);

            if (ImGui::BeginCombo("Atom Format", state.atom_format_idx > 0 ? atom_format_names[state.atom_format_idx] : "user defined")) {
                for (int i = 0; i < MD_LAMMPS_ATOM_FORMAT_COUNT; ++i) {
                    if (ImGui::Selectable(i > 0 ? atom_format_names[i] : "user defined", state.atom_format_idx == i)) {
                        state.atom_format_idx = i;
                        int source_idx = i > 0 ? i : MD_LAMMPS_ATOM_FORMAT_FULL;
                        const char* format_str = atom_format_strings[source_idx];
                        snprintf(state.atom_format_buf, sizeof(state.atom_format_buf), "%s", format_str);
                    }
                }
                ImGui::EndCombo();
            }

            if (state.atom_format_idx == MD_LAMMPS_ATOM_FORMAT_UNKNOWN) {
                bool valid = state.atom_format_valid;
                if (!valid) ImGui::PushInvalid();
                if (ImGui::InputText("##atom_format", state.atom_format_buf, sizeof(state.atom_format_buf))) {
                    state.atom_format_valid = md_lammps_validate_atom_format(state.err_buf, sizeof(state.err_buf), state.atom_format_buf);
                }
                if (!valid) ImGui::PopInvalid();
                if (ImGui::IsItemHovered() && !valid) {
                    ImGui::SetTooltip("%s", state.err_buf);
                }
            }
            else {
                ImGui::PushDisabled();
                ImGui::InputText("##atom_format", state.atom_format_buf, sizeof(state.atom_format_buf), ImGuiInputTextFlags_ReadOnly);
                ImGui::PopDisabled();
            }

            if (state.atom_format_idx < 0 || (state.atom_format_idx == MD_LAMMPS_ATOM_FORMAT_UNKNOWN && !state.atom_format_valid)) {
                load_button_enabled = false;
            }
        }

        enum Action {
            Action_None,
            Action_Cancel,
            Action_Load,
        };
        Action action = Action_None;

        if (!load_button_enabled) ImGui::PushDisabled();
        if (ImGui::Button("Load")) {
            action = Action_Load;
        }
        if (!load_button_enabled) ImGui::PopDisabled();

        ImGui::SameLine();
        if (ImGui::Button("Cancel")) {
            action = Action_Cancel;
        }

        switch (action) {
        case Action_Load: {
            loader::LoaderState load_state = {};
            load_state.type = type;
            load_state.flags = flags;
            if (type == LoaderType_LAMMPSDATA) {
                load_state.arg = state.atom_format_buf;
            }
            // A loader other than the file would get on its own has to be stored with it in a workspace
            loader::LoaderState detected = {};
            loader::init(&detected, path, &data->mold.sys);
            if (type != detected.type) {
                load_state.flags |= LoaderFlag_ExplicitType;
            }

            const LoadResult result = load_data_from_file(data, path, load_state);
            if (result == LoadResult_System || result == LoadResult_Trajectory) {
                if (result == LoadResult_System && !data->settings.keep_representations) {
                    remove_all_representations(data);
                    create_default_representations(data);
                }
                data->animation = {};
                reset_view(&data->view.target, data->mold.state, &data->representation.visibility_mask, data->view.camera.fov_y, view_aspect_ratio(*data));
            }
            [[fallthrough]];
        }
        case Action_Cancel:
            // Reset state
            // @NOTE(Robin): Don't change this to {}, it won't work on GCC 9
            state = LoadDatasetWindowState();
            [[fallthrough]];
        case Action_None:
        default:
            break;
        }

        ImGui::EndPopup();
    }
}

/*
// TODO: Move these functions to dataset component
void clear_atom_elem_mappings(ApplicationState* data) {
    md_array_shrink(data->dataset.atom_element_remappings, 0);
}

AtomElementMapping* add_atom_elem_mapping(ApplicationState* data, md_str_t lbl, md_atomic_number_t elem) {
    // Check if we already have a mapping for the label -> overwrite
    size_t i = 0;
    for (; i < md_array_size(data->dataset.atom_element_remappings); ++i) {
        if (md_str_eq_cstr(lbl, data->dataset.atom_element_remappings[i].lbl)) break;
    }
    if (i == md_array_size(data->dataset.atom_element_remappings)) {
        AtomElementMapping mapping = {
            .elem = elem,
        };
        md_str_copy_to_char_buf(mapping.lbl, sizeof(mapping.lbl), lbl);
        md_array_push(data->dataset.atom_element_remappings, mapping, persistent_alloc);
        return md_array_last(data->dataset.atom_element_remappings);
    } else {
        data->dataset.atom_element_remappings[i].elem = elem;
        return &data->dataset.atom_element_remappings[i];
    }
}

void apply_atom_elem_mappings(ApplicationState* data) {
    if (data->mold.sys.atom.count == 0 || !data->mold.sys.atom.element) {
        return;
    }

    for (size_t j = 0; j < md_array_size(data->dataset.atom_element_remappings); ++j) {
        md_str_t lbl = md_str_from_cstr(data->dataset.atom_element_remappings[j].lbl);
        md_atomic_number_t elem = data->dataset.atom_element_remappings[j].elem;
        float radius = md_atomic_number_vdw_radius(elem);
        float mass = md_atomic_number_mass(elem);

        for (size_t i = 0; i < data->mold.sys.atom.count; ++i) {
            if (md_str_eq(lbl, data->mold.sys.atom.type[i])) {
                data->mold.sys.atom.element[i] = elem;
                data->mold.sys.atom.radius[i] = radius;
                data->mold.sys.atom.mass[i] = mass;
                data->mold.dirty_buffers |= MolBit_DirtyRadius;
            }
        }
    }
    md_system_t* mol = &data->mold.sys;
    
    
    md_array_free(mol->bond.pairs, data->mold.sys.alloc);
    md_array_free(mol->bond.order, data->mold.sys.alloc);

    md_array_free(mol->bond.conn.atom_idx, data->mold.sys.alloc);
    md_array_free(mol->bond.conn.bond_idx, data->mold.sys.alloc);

    md_index_data_free(&mol->molecule);
    md_ring_data_free(&mol->ring, data->mold.sys.alloc);
    
    md_system_state_t mol_state = {0};
    md_system_infer(mol, &mol_state, data->mold.sys.alloc, MD_SYSTEM_INFER_BOND_BIT | MD_SYSTEM_INFER_MOLECULE_BIT, NULL);
    data->mold.dirty_buffers |= MolBit_DirtyBonds;

    flag_all_representations_as_dirty(data);
}
*/

static int64_t find_identifier(const script::Program* ir, md_str_t ident) {
    const int64_t num_ident = script::num_identifiers(ir);
    const md_str_t* idents = script::identifiers(ir);
    for (int64_t i = 0; i < num_ident; ++i) {
        if (md_str_eq(ident, idents[i])) return i;
    }
    return -1;
}

static md_str_t create_unique_identifier(const script::Program* ir, md_str_t base, md_allocator_i* alloc) {
    char buf[128];
    for (int64_t i = 1; i < 1000; ++i) {
        int res = snprintf(buf, sizeof(buf), "%.*s%i", (int)base.len, base.ptr, (int)i);
        if (res > 0) {
            md_str_t ident = {buf, (size_t)res};
            if (find_identifier(ir, ident) == -1) {
                return md_alloc_str(alloc, ident);
            }
        }
    }
    return md_str_t();
}

// The lines the Script menu offers (script_suggestions.h): the measurement of the atoms picked one by one, and the
// selection. Every one of them is evaluated against the system before it is offered, which is not something to do
// every frame the menu is open, so they are kept for as long as what they are of stays the same.
// What the context menu of the viewport is about besides the selection, found as it opens (context_targets_update)
static struct {
    // What the New Representation entries are of: what was under the cursor (as a whole, and all of its name), and the
    // selection
    RepresentationTarget hovered;
    RepresentationTarget all;
    RepresentationTarget selection;

    // What the Script menu is about while nothing is selected: what was under the cursor as it was highlighted (grown
    // by the granularity), more than one atom, and the atoms of a bond under it
    md_bitset_t hit_atoms = {};
    int32_t hit_bond[2] = {-1, -1};
} context_targets;

static void context_targets_update(ApplicationState* state, const PickingHit& hit) {
    representation_targets_from_hit(&context_targets.hovered, &context_targets.all, *state, hit);
    representation_target_from_selection(&context_targets.selection, *state);
    if (!md_bitset_empty(context_targets.hovered.atoms) && md_bitset_equal(context_targets.hovered.atoms, context_targets.selection.atoms)) {
        representation_target_free(&context_targets.hovered);
    }

    md_allocator_i* alloc = md_get_heap_allocator();
    md_bitset_free(&context_targets.hit_atoms, alloc);
    context_targets.hit_bond[0] = context_targets.hit_bond[1] = -1;
    const md_system_t& sys = state->mold.sys;
    md_bitmask_t mask = md_bitmask_create(0, (uint32_t)sys.atom.count, alloc);
    picking_hit_mask_set(&mask, *state, hit, state->selection.granularity);
    // A single atom is no subject of its own
    if (md_bitmask_count(&mask) > 1) {
        context_targets.hit_atoms = md_bitmask_extract(&mask, alloc);
    }
    md_bitmask_free(&mask);
    if (hit.domain == PickingDomain_Bond) {
        md_atom_pair_t pair;
        md_bond_flags_t flags;
        PickedBondSource source;
        if (picked_bond(*state, hit, &pair, &flags, &source)) {
            context_targets.hit_bond[0] = pair.idx[0];
            context_targets.hit_bond[1] = pair.idx[1];
        }
    }
}

struct ScriptSuggestions {
    uint64_t key = 0;
    md_allocator_i* arena = nullptr;
    md_array(ScriptSuggestion) measure = 0;
    md_array(ScriptSuggestion) select = 0;
    md_str_t smiles = {};      // The canonical SMILES of the selection's heavy atoms
};

static const ScriptSuggestions& script_suggestions_get(ApplicationState* state, bool reset) {
    static ScriptSuggestions cache;

    const md_system_t& sys = state->mold.sys;
    const SingleSelectionSequence& seq = state->selection.single_selection_sequence;

    // The selection, or while there is none what was right-clicked, as it was highlighted
    md_bitset_t sel = md_bitmask_view(&state->selection.selection_mask);
    const bool from_hit = md_bitset_empty(sel);
    if (from_hit) sel = context_targets.hit_atoms;

    // The atoms of a measurement, in the order they were picked: the picks have to be what is selected, as the order
    // is unknown for atoms selected otherwise. Two atoms need no order. Of what was right-clicked, the length of a bond.
    int32_t atoms[4];
    size_t num_atoms = 0;
    const size_t num_selected = md_bitset_count(sel);
    const size_t num_picked = single_selection_sequence_count(&seq);
    if (from_hit) {
        if (context_targets.hit_bond[0] >= 0) {
            atoms[0] = context_targets.hit_bond[0];
            atoms[1] = context_targets.hit_bond[1];
            num_atoms = 2;
        }
    } else if (2 <= num_selected && num_selected <= 4) {
        bool picks = num_picked == num_selected;
        for (size_t i = 0; i < num_picked && picks; ++i) picks = md_bitset_test(sel, (uint32_t)seq.idx[i]);
        if (picks) {
            md_memcpy(atoms, seq.idx, num_picked * sizeof(int32_t));
            num_atoms = num_picked;
        } else if (num_selected == 2) {
            md_bitset_iter_extract_indices(atoms, 2, md_bitset_iter(sel));
            num_atoms = 2;
        }
    }

    uint64_t key = md_bitset_hash64(sel, 0);
    key = md_hash64(atoms, num_atoms * sizeof(int32_t), key);
    const uint64_t counts[3] = {sys.atom.count, sys.residue.count, sys.part.count};
    key = md_hash64(counts, sizeof(counts), key);
    const uint32_t lang = (uint32_t)state->script.language;     // the lines are written in it
    key = md_hash64(&lang, sizeof(lang), key);
    // The names the lines assign to are the first ones the script does not have
    key = md_hash64_combine(key, script::fingerprint(state->script.ir));

    if (reset || key != cache.key || !cache.arena) {
        if (!cache.arena) cache.arena = md_arena_allocator_create(md_get_heap_allocator(), MD_KILOBYTES(64));
        md_arena_allocator_reset(cache.arena);
        cache.measure = 0;
        cache.select = 0;
        cache.smiles = {};
        cache.key = key;

        if (num_atoms) {
            static const md_str_t base[5] = {{}, {}, MD_STR_INIT("dist"), MD_STR_INIT("ang"), MD_STR_INIT("dih")};
            const md_str_t ident = create_unique_identifier(state->script.ir, base[num_atoms], cache.arena);
            cache.measure = script_suggest_measurement(state->script.language, ident, atoms, num_atoms, sys, cache.arena);
        }
        if (num_selected) {
            const md_str_t ident = create_unique_identifier(state->script.ir, MD_STR_LIT("sel"), cache.arena);
            cache.select = script_suggest_selection(state->script.language, ident, sel, sys, cache.arena);
            if (sys.bond.count) cache.smiles = script_selection_smiles(sel, sys, cache.arena);
        }
    }
    return cache;
}

static void draw_script_suggestion(ApplicationState* state, const ScriptSuggestion& s) {
    // A long line is cut short in the menu, and shown whole when hovered
    constexpr int max_label_len = 100;
    char label[max_label_len + 8];
    const bool cut = s.text.len > (size_t)max_label_len;
    if (cut) snprintf(label, sizeof(label), "%.*s...", max_label_len - 3, s.text.ptr);
    else snprintf(label, sizeof(label), MD_STR_FMT, MD_STR_ARG(s.text));

    if (ImGui::MenuItem(label)) {
        script_editor::append_line(state->editor, s.text);
        ImGui::CloseCurrentPopup();
    }
    if (ImGui::IsItemHovered()) {
        // What the line picks or measures is shown in the viewport
        script_visualize_str(state, s.text, script::DRAW_HOVER);
        if (cut || !md_str_empty(s.hint)) {
            ImGui::BeginTooltip();
            ImGui::PushTextWrapPos(ImGui::GetFontSize() * 40.0f);
            if (cut) {
                constexpr size_t max_tooltip_len = 1024;
                const size_t len = MD_MIN(s.text.len, max_tooltip_len);
                ImGui::TextUnformatted(s.text.ptr, s.text.ptr + len);
                if (len < s.text.len) ImGui::TextDisabled("... (%zu characters)", s.text.len);
            }
            if (!md_str_empty(s.hint)) ImGui::TextDisabled(MD_STR_FMT, MD_STR_ARG(s.hint));
            ImGui::PopTextWrapPos();
            ImGui::EndTooltip();
        }
    }
}

// A target, and the types it can be shown as in a menu: the suggested one first. Its atoms are highlighted while it is
// hovered or open.
static void draw_new_representation_menu(ApplicationState* state, const RepresentationTarget& target) {
    if (md_bitset_empty(target.atoms)) return;
    ImGui::PushID(&target);
    const bool open = ImGui::BeginMenu(target.selection ? "Selected atoms" : target.label);
    if (open || ImGui::IsItemHovered()) {
        md_bitmask_assign(&state->selection.highlight_mask, target.atoms);
    }
    if (open) {
        ImGui::TextDisabled("%llu atoms", (unsigned long long)md_bitset_count(target.atoms));
        ImGui::Separator();
        auto item = [&](RepresentationType type, bool suggested) {
            if (ImGui::MenuItem(representation_type_str[(int)type], suggested ? "suggested" : nullptr)) {
                create_representation_of_target(state, target, type);
                ImGui::CloseCurrentPopup();
            }
        };
        item(target.suggested_type, true);
        ImGui::Separator();
        const RepresentationType types[] = {
            RepresentationType::SpaceFill, RepresentationType::Licorice, RepresentationType::BallAndStick,
            RepresentationType::Ribbons, RepresentationType::Cartoon,
        };
        for (RepresentationType type : types) {
            if (type != target.suggested_type && representation_target_can_show(*state, target, type)) item(type, false);
        }
        ImGui::EndMenu();
    }
    ImGui::PopID();
}

// # context_menu
void draw_context_popup(ApplicationState* state, const PickingHit& hit) {
    MD_ASSERT(state);

    if (!state->mold.sys.atom.count) return;

    const size_t num_atoms_selected = md_bitmask_count(&state->selection.selection_mask);

    if (ImGui::BeginPopup("Context Popup")) {
        // What was under the cursor, found once, as the menu opens
        if (ImGui::IsWindowAppearing()) {
            context_targets_update(state, hit);
        }
        if (num_atoms_selected == 2) {
            // A bond between the two, of a kind, or the removal of the one a user made
            int idx[2];
            md_bitset_iter_extract_indices(idx, 2, md_bitmask_iter(&state->selection.selection_mask));

            md_system_t& sys = state->mold.sys;
            md_bond_idx_t bond_idx = md_system_bond_find(&sys, idx[0], idx[1]);
            if (bond_idx == -1) bond_idx = md_bond_find_interaction(&sys.bond, idx[0], idx[1]);
            if (bond_idx == -1) {
                char buf[256];
                snprintf(buf, sizeof(buf), "Create Bond (%i, %i)", idx[0] + 1, idx[1] + 1);
                if (ImGui::BeginMenu(buf)) {
                    // Of the bond graph, or an interaction: those are not followed by the structures, the rings or the
                    // bonds tracked. Each kind but covalent is drawn dashed, in a style of its own. A kind chosen is kept
                    // as given.
                    struct BondKind {
                        const char* label;
                        md_bond_flags_t flags;
                        const char* tip;
                    };
                    static const BondKind kinds[] = {
                        {"Bond",          MD_BOND_FLAG_NONE,
                         "A bond of the bond graph: covalent, or coordinate between a metal and a non-metal\n(drawn dashed, thick with long dashes). It joins the molecules of its atoms."},
                        {"Hydrogen Bond", md_bond_flags_set_kind(MD_BOND_FLAG_KIND_GIVEN, MD_BOND_KIND_HYDROGEN),
                         "An interaction, D-H...A, drawn with even dashes. bond(kind='hydrogen') in the script."},
                        {"Ionic Bond",    md_bond_flags_set_kind(MD_BOND_FLAG_KIND_GIVEN, MD_BOND_KIND_IONIC),
                         "An interaction, between two ions or charged groups (a salt bridge), drawn with dashes\nthicker and longer than a hydrogen bond's. bond(kind='ionic') in the script."},
                        {"Halogen Bond",  md_bond_flags_set_kind(MD_BOND_FLAG_KIND_GIVEN, MD_BOND_KIND_HALOGEN),
                         "An interaction, C-X...A, drawn with dashes thinner and shorter than a hydrogen bond's.\nbond(kind='halogen') in the script."},
                        {"Contact",       md_bond_flags_set_kind(MD_BOND_FLAG_KIND_GIVEN, MD_BOND_KIND_CONTACT),
                         "An interaction of no particular kind, drawn with short, sparse dashes.\nbond(kind='contact') in the script; bond(kind='interaction') takes in all four."},
                    };
                    for (size_t k = 0; k < MD_COUNTOF(kinds); ++k) {
                        if (ImGui::MenuItem(kinds[k].label)) {
                            // The user's, and the system inferred again with it: drawn once that is in place
                            system_core_edit_begin(state);
                            md_system_bond_insert(&sys, idx[0], idx[1], kinds[k].flags);
                            system_core_changed(state);
                            ImGui::CloseCurrentPopup();
                        }
                        ImGui::SetItemTooltip("%s", kinds[k].tip);
                    }
                    ImGui::EndMenu();
                }
            } else {
				md_bond_flags_t flags = md_system_bond_flags(&sys, bond_idx);
                const md_atom_pair_t pair = md_bond_pair(&sys.bond, bond_idx);
                char buf[256];
                snprintf(buf, sizeof(buf), "Show Bond (%i, %i) In", idx[0] + 1, idx[1] + 1);
                if (ImGui::BeginMenu(buf)) {
                    // A representation of its own, to style the bond by, or one of the Bonds representations of the
                    // whole system
                    if (ImGui::MenuItem("New Bonds Representation")) {
                        representation_show_bond(state, pair, flags, nullptr);
                        ImGui::CloseCurrentPopup();
                    }
                    ImGui::SetItemTooltip("A representation of this bond alone, drawn over the sticks, to style it by.\n"
                                          "Turn off 'interactions' in a licorice or ball and stick to have it drawn only here.");
                    bool separated = false;
                    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
                        Representation& rep = state->representation.reps[i];
                        if (!representation_can_show_bond(*state, rep)) continue;
                        if (!separated) {
                            ImGui::Separator();
                            separated = true;
                        }
                        ImGui::PushID((int)rep.node.id);
                        const bool shows = representation_shows_bond(rep, pair);
                        if (ImGui::MenuItem(rep.name, nullptr, shows, !shows)) {
                            if (!representation_show_bond(state, pair, flags, &rep)) {
                                VIAMD_LOG_INFO("The filter of '%s' has no room for the bond", rep.name);
                            }
                            ImGui::CloseCurrentPopup();
                        }
                        ImGui::SetItemTooltip(shows ? "Shows it already" : "Add the bond to what its filter picks");
                        ImGui::PopID();
                    }
                    ImGui::EndMenu();
                }
                snprintf(buf, sizeof(buf), "Remove Bond (%i, %i)", idx[0] + 1, idx[1] + 1);
                if (ImGui::MenuItem(buf)) {
                    // Any bond: the user's goes, one the data gives or inference finds is removed, as neither is
                    // certain. The system is inferred again without it (the index is of the bonds as they are drawn,
                    // which stay until then)
                    system_core_edit_begin(state);
                    md_system_bond_remove(&sys, pair.idx[0], pair.idx[1], flags);
                    system_core_changed(state);
                    ImGui::CloseCurrentPopup();
                }
            }
        }
        if (num_atoms_selected >= 1 && run_num_frames(state) > 0) {
            // The bond changes of the selection, written as the scope of the tracking: "x = <expression>;" of the
            // suggestions of the script. Written when it is asked for, it can take long for a large selection.
            auto selection_scope = [state]() -> md_str_t {
                const md_bitset_t sel = md_bitmask_view(&state->selection.selection_mask);
                const md_array(ScriptSuggestion) suggestions = script_suggest_selection(state->script.language, MD_STR_LIT("x"), sel, state->mold.sys, frame_alloc);
                for (size_t i = 0; i < md_array_size(suggestions); ++i) {
                    md_str_t expr = suggestions[i].text;
                    if (!md_str_begins_with(expr, MD_STR_LIT("x = "))) continue;
                    expr = md_str_trim(md_str_substr(expr, 4));
                    if (md_str_ends_with(expr, MD_STR_LIT(";"))) expr = md_str_trim(md_str_substr(expr, 0, expr.len - 1));
                    if (!md_str_empty(expr) && expr.len < sizeof(state->operations.bond_tracking.scope.text)) return expr;
                }
                return {};
            };
            if (ImGui::MenuItem("Track Bond Changes Here")) {
                const md_str_t scope = selection_scope();
                if (!md_str_empty(scope)) {
                    auto& tracking = state->operations.bond_tracking;
                    tracking.enabled = true;
                    md_str_copy_to_char_buf(tracking.scope.text, sizeof(tracking.scope.text), scope);
                    tracking.scope_dirty = true;
                } else {
                    VIAMD_LOG_INFO("The selection is too scattered to write as the scope of the bond changes tracked; write one in Operations");
                }
                ImGui::CloseCurrentPopup();
            }
            ImGui::SetItemTooltip("Show the bonds that form and break in every frame, for the bonds with an atom selected\n"
                                  "(Operations > Track bond changes, with the selection as its scope)");
        }
        if (ImGui::BeginMenu("Script")) {
            const ScriptSuggestions& sug = script_suggestions_get(state, ImGui::IsWindowAppearing());
            for (size_t i = 0; i < md_array_size(sug.measure); ++i) {
                ImGui::PushID((int)i);
                draw_script_suggestion(state, sug.measure[i]);
                ImGui::PopID();
            }
            if (md_array_size(sug.measure) && md_array_size(sug.select)) {
                ImGui::Separator();
            }
            for (size_t i = 0; i < md_array_size(sug.select); ++i) {
                ImGui::PushID((int)(1000 + i));
                draw_script_suggestion(state, sug.select[i]);
                ImGui::PopID();
            }
            if (!md_str_empty(sug.smiles)) {
                ImGui::Separator();
                if (ImGui::MenuItem("Copy SMILES")) {
                    ImGui::SetClipboardText(sug.smiles.ptr);    // zero terminated
                    ImGui::CloseCurrentPopup();
                }
                if (ImGui::BeginItemTooltip()) {
                    ImGui::PushTextWrapPos(ImGui::GetFontSize() * 40.0f);
                    ImGui::TextUnformatted(sug.smiles.ptr, sug.smiles.ptr + MD_MIN(sug.smiles.len, (size_t)2048));
                    ImGui::TextDisabled("The canonical SMILES of the selection's heavy atoms, the same whatever their order in the file:\n"
                                        "smiles('...') finds every place with this chemistry");
                    ImGui::PopTextWrapPos();
                    ImGui::EndTooltip();
                }
            }
            if (!md_array_size(sug.measure) && !md_array_size(sug.select)) {
                ImGui::TextDisabled(num_atoms_selected ? "No suggestions for the current selection" :
                                    md_bitset_empty(context_targets.hit_atoms) ? "Nothing is selected" : "No suggestions for what was right-clicked");
            }
            ImGui::EndMenu();
        }

        /*
        if (data->selection.atom_idx.right_click != -1 && data->mold.sys.atom.element) {
            int idx = data->selection.atom_idx.right_click;
            if (0 <= idx && idx < (int)data->mold.sys.atom.count) {
                char label[64] = "";
                md_str_t type = data->mold.sys.atom.type[idx];
                snprintf(label, sizeof(label), "Remap Element for '%.*s'", (int)type.len, type.ptr);
                if (ImGui::BeginMenu(label)) {
                    static char input_buf[32] = "";
                    md_atomic_number_t elem = data->mold.sys.atom.element[idx];
                    md_str_t name = md_atomic_number_name(elem);
                    md_str_t sym  = md_atomic_number_symbol(elem);

                    ImGui::Text("Current Element: %.*s (%.*s)", (int)name.len, name.ptr, (int)sym.len, sym.ptr);

                    md_str_t elem_str = {input_buf, strnlen(input_buf, sizeof(input_buf))};
                    md_atomic_number_t new_elem = md_atomic_number_from_symbol(elem_str);
                    const bool is_valid = new_elem != 0;

                    ImGui::InputQuery("##Symbol", input_buf, sizeof(input_buf), is_valid, "Cannot recognize Element symbol");
                    md_str_t new_name = md_atomic_number_name(new_elem);
                    md_str_t new_sym  = md_atomic_number_symbol(new_elem);
                    ImGui::Text("New Element: %.*s (%.*s)", (int)new_name.len, new_name.ptr, (int)new_sym.len, new_sym.ptr);
                    if (!is_valid) ImGui::PushDisabled();
                    if (ImGui::Button("Apply") && is_valid) {
                        add_atom_elem_mapping(data, type, new_elem);
                        apply_atom_elem_mappings(data);
                        ImGui::CloseCurrentPopup();
                    }
                    if (!is_valid) ImGui::PopDisabled();
                    ImGui::EndMenu();
                }
            }
        }
        */

        if (ImGui::BeginMenu("Selection")) {
            if (ImGui::MenuItem("Invert")) {
                md_bitmask_invert_range(&state->selection.selection_mask, 0, (uint32_t)state->mold.sys.atom.count);
                ImGui::CloseCurrentPopup();
            }
            if (ImGui::IsItemHovered()) {
                md_bitmask_assign(&state->selection.highlight_mask, md_bitmask_view(&state->selection.selection_mask));
                md_bitmask_invert_range(&state->selection.highlight_mask, 0, (uint32_t)state->mold.sys.atom.count);
            }
            if (ImGui::MenuItem("Query")) {
                state->selection.query.show_window = true;
                ImGui::CloseCurrentPopup();
            }
            if (num_atoms_selected > 0) {
                if (ImGui::MenuItem("Grow")) {
                    state->selection.grow.show_window = true;
                    ImGui::CloseCurrentPopup();
                }
                if (ImGui::MenuItem("Clear")) {
                    md_bitmask_clear(&state->selection.selection_mask);
                    single_selection_sequence_clear(&state->selection.single_selection_sequence);
                }
                if (ImGui::MenuItem("Store as Group")) {
                    store_selection_as_group(state);
                    ImGui::CloseCurrentPopup();
                }
                if (ImGui::IsItemHovered()) {
                    md_bitmask_assign(&state->selection.highlight_mask, md_bitmask_view(&state->selection.selection_mask));
                    ImGui::SetTooltip("Keep the selection as a group of the system (System > Groups), group('sel1') in VIAL");
                }
            }
            ImGui::EndMenu();
        }
        
        if (num_atoms_selected > 0) {
            if (ImGui::MenuItem("Set as Centering Target")) {
                md_bitset_assign(&state->operations.selection_mask, md_bitmask_view(&state->selection.selection_mask), persistent_alloc);
                state->operations.recenter_query.enabled = false;
                recenter_update_target_data(state);
                ImGui::CloseCurrentPopup();
            }
            if (ImGui::IsItemHovered()) {
                md_bitmask_assign(&state->selection.highlight_mask, md_bitmask_view(&state->selection.selection_mask));
            }
        }

        // A representation of what was under the cursor, or of the selection
        const RepresentationTarget* targets[3] = { &context_targets.hovered, &context_targets.all, &context_targets.selection };
        if (!md_bitset_empty(context_targets.selection.atoms) && !md_bitset_empty(context_targets.hovered.atoms)) {
            // What was pointed at is part of the selection: the selection is what is meant first
            md_temp_scope_t temp = md_temp_begin();
            const md_bitset_t outside = md_bitset_andnot(context_targets.hovered.atoms, context_targets.selection.atoms, md_temp_allocator(temp));
            if (md_bitset_empty(outside)) {
                targets[0] = &context_targets.selection;
                targets[1] = &context_targets.hovered;
                targets[2] = &context_targets.all;
            }
            md_temp_end(temp);
        }
        bool any_target = false;
        for (const RepresentationTarget* t : targets) any_target |= !md_bitset_empty(t->atoms);
        if (any_target) {
            ImGui::SeparatorText("New Representation");
            for (const RepresentationTarget* t : targets) draw_new_representation_menu(state, *t);
        }

        ImGui::EndPopup();
    }
}

static void draw_selection_grow_window(ApplicationState* data) {
    ImGui::SetNextWindowSize(ImVec2(300,150), ImGuiCond_Always);
    if (ImGui::Begin("Selection Grow", &data->selection.grow.show_window, ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoCollapse)) {
        ImGui::PushItemWidth(-1);
        static uint64_t sel_popcount = 0;
        const uint64_t popcount = md_bitmask_count(&data->selection.selection_mask);
        const bool mode_changed = ImGui::Combo("##Mode", (int*)(&data->selection.grow.mode), "Covalent Bond\0Radial\0\0");
        const char* fmt = (data->selection.grow.mode == SelectionGrowthMode::CovalentBond) ? "%.0f" : "%.2f";
        const bool extent_changed = ImGui::SliderFloat("##Extent", &data->selection.grow.extent, 1.0f, 20.f, fmt);
        const bool appearing = ImGui::IsWindowAppearing();
        const bool sel_changed = popcount != sel_popcount;
        ImGui::PopItemWidth();

        const bool apply = ImGui::Button("Apply");

        // Need to invalidate when selection changes
        data->selection.grow.mask_invalid |= (mode_changed || extent_changed || appearing || sel_changed);

        if (data->selection.grow.mask_invalid) {
            sel_popcount = popcount;
            data->selection.grow.mask_invalid = false;
            md_bitmask_t* grow = &data->selection.grow.mask;
            md_bitmask_assign(grow, md_bitmask_view(&data->selection.selection_mask));
            const md_bitset_t viable = md_bitmask_view(&data->representation.visibility_mask);

            switch (data->selection.grow.mode) {
            case SelectionGrowthMode::CovalentBond:
                md_bond_mask_grow(grow, &data->mold.sys.bond, data->mold.sys.atom.count, (size_t)data->selection.grow.extent, &viable);
                break;
            case SelectionGrowthMode::Radial: {
                mask_grow_by_radius(grow, &data->mold.state, data->selection.grow.extent, &viable);
                break;
            }
            default:
                MD_ASSERT(false);
            }

            grow_mask_by_selection_granularity(grow, data->selection.granularity, data->mold.sys);
        }

        const bool show_preview =   (ImGui::GetHoveredID() == ImGui::GetID("##Extent")) ||
                                    (ImGui::GetActiveID()  == ImGui::GetID("##Extent")) ||
                                    (ImGui::GetHoveredID() == ImGui::GetID("Apply"));

        if (show_preview) {
            md_bitmask_assign(&data->selection.highlight_mask, md_bitmask_view(&data->selection.grow.mask));
        }
        if (apply) {
            md_bitmask_assign(&data->selection.selection_mask, md_bitmask_view(&data->selection.grow.mask));
            data->selection.grow.mask_invalid = true;
        }
    }
    ImGui::End();
}

static void draw_selection_query_window(ApplicationState* data) {
    ImGui::SetNextWindowSize(ImVec2(300,100), ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Selection Query", &data->selection.query.show_window, ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoCollapse)) {

        auto& query = data->selection.query;
        // Escape closes the window, unless it closes the suggestions of the query
        if (ImGui::IsKeyPressed(ImGuiKey_Escape, false) && !filter_completions_open()) {
            query.show_window = false;
        }

        static double query_frame = 0.0;

        ImGui::PushItemWidth(-1);
        bool apply = false;
        if (filter_input("##query", &query.filter, data->script.language, filter_context(data), ImGuiInputTextFlags_AutoSelectAll, &apply)) {
            query.query_invalid = true;
        }
        ImGui::PopItemWidth();

        // What depends on the coordinates is picked again in another frame
        if (query.filter.result.is_dynamic && data->animation.frame != query_frame) {
            query.query_invalid = true;
        }
        bool preview = ImGui::IsItemFocused() || ImGui::IsItemHovered();

        if (ImGui::IsWindowAppearing()) {
            ImGui::SetKeyboardFocusHere(-1);
        }

        if (!query.filter.result.success) ImGui::PushDisabled();
        apply |= ImGui::Button("Apply");
        if (!query.filter.result.success) ImGui::PopDisabled();

        preview |= ImGui::IsItemHovered();

        if (query.query_invalid) {
            query.query_invalid = false;
            md_bitset_t result = md_bitset_empty_set();
            filter_evaluate(&query.filter, &result, data->script.language, filter_context(data), frame_alloc);
            query_frame = data->animation.frame;

            md_bitmask_assign(&query.mask, query.filter.result.success ? result : md_bitset_empty_set());
            grow_mask_by_selection_granularity(&query.mask, data->selection.granularity, data->mold.sys);
        }

        if (preview) {
            md_bitmask_assign(&data->selection.highlight_mask, md_bitmask_view(&query.mask));
        }

        if (apply && query.filter.result.success) {
            md_bitmask_assign(&data->selection.selection_mask, md_bitmask_view(&data->selection.query.mask));
            data->selection.query.show_window = false;
        }
    }
    ImGui::End();
}

static void draw_animation_window(ApplicationState* data) {
    MD_ASSERT(data);
    size_t num_frames = run_num_frames(data);
    if (num_frames == 0) return;

    ImGui::SetNextWindowSize({300,200}, ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Animation", &data->animation.show_window, ImGuiWindowFlags_NoFocusOnAppearing)) {
        ImGui::Text("Num Frames: %zu", num_frames);
        // The slider picks a frame, whole when dragged, and shows its time in the display unit beside it. A run
        // without time of its own prints no unit, and its frames' numbers are all there is to show.
        char unit_buf[32];
        const double scl = display_units::factor_print(unit_buf, sizeof(unit_buf), run_time_unit(data));
        char frame_fmt[64] = "%.0f";
        if (unit_buf[0] != '\0') {
            snprintf(frame_fmt, sizeof(frame_fmt), "%%.0f  (%.4g %s)", run_time_at_frame(data, data->animation.frame) * scl, unit_buf);
        }
        const double min_frame = 0.0;
        const double max_frame = (double)(num_frames - 1);
        const float w = ImGui::CalcTextSize("Time (ps)").x;
        const float item_width = MD_MAX(ImGui::GetContentRegionAvail().x - w, 100.f);
        ImGui::PushItemWidth(item_width);
        if (ImGui::BeginCombo("Interp.", interpolation_mode_str[(int)data->animation.interpolation])) {
            static const char* mode_tooltip[(int)InterpolationMode::Count] = {
                "The nearest frame, as it is",
                "Straight from frame to frame, through each of them",
                "Smooth (C1) from frame to frame, through each of them",
                "Smoother (C2), and damps the jitter from frame to frame,\n"
                "but passes through none of the frames but the first and the last:\n"
                "the coordinates shown are never a frame's own, not even when stopped on one",
            };
            for (int i = 0; i < (int)InterpolationMode::Count; ++i) {
                if (ImGui::Selectable(interpolation_mode_str[i], (int)data->animation.interpolation == i)) {
                    data->animation.interpolation = (InterpolationMode)i;
					data->mold.interpolate_system_state = true;
                    data->mold.dirty_gpu_buffers |= MolBit_ClearVelocity;
                }
                ImGui::SetItemTooltip("%s", mode_tooltip[i]);
            }
            ImGui::EndCombo();
        }
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("Interpolation Mode for Atom Positions");
        }
        ImGui::SliderScalar("Frame", ImGuiDataType_Double, &data->animation.frame, &min_frame, &max_frame, frame_fmt);
        ImGui::SliderFloat("Speed", &data->animation.fps, -200.0f, 200.f, "%.2f", ImGuiSliderFlags_Logarithmic);
        if (ImGui::IsItemHovered()) {
            ImGui::SetTooltip("Animation Speed in Frames Per Second");
        }
        {
            // animation.stride: while playing, only every Nth frame is kept and the motion between them is interpolated.
            // Not called keyframes: that name is kept for the keyframes of animations to come.
            // The slider covers up to 10 (or the last frame, beyond which a larger stride changes nothing), a larger one is
            // typed in (Ctrl+click): only the lower bound is enforced.
            const int max_stride = (int)MD_CLAMP((int64_t)num_frames - 1, (int64_t)2, (int64_t)10);
            const char* fmt = data->animation.stride == 1 ? "every frame" : "every %d frames";
            ImGui::SliderInt("Stride", &data->animation.stride, 1, max_stride, fmt);
            data->animation.stride = MD_MAX(1, data->animation.stride);
            if (ImGui::IsItemHovered()) {
                ImGui::SetTooltip("While playing, interpolate between every Nth frame only: smoother motion\n"
                                  "at the expense of the frames in between (and the usual interpolation artifacts).\n"
                                  "The speed is unchanged. A stopped animation shows the trajectory's own frames.\n"
                                  "Ctrl+click to type a value beyond the slider's range.");
            }
        }
        if (data->animation.interpolation == InterpolationMode::CubicSpline) {
            ImGui::SliderFloat("Tension", &data->animation.tension, 0.0f, 1.0f, "%.2f");
            if (ImGui::IsItemHovered()) {
                ImGui::SetTooltip("Tension of the Cubic Spline (0 = Catmull-Rom, 1 = ease in and out of every frame)");
            }
        }
        switch (data->animation.mode) {
            case PlaybackMode::Playing:
                if (ImGui::Button((const char*)ICON_FA_PAUSE)) {
                    data->animation.mode = PlaybackMode::Stopped;
                }
                break;
            case PlaybackMode::Stopped:
                if (ImGui::Button((const char*)ICON_FA_PLAY)) {
                    data->animation.mode = PlaybackMode::Playing;
                }
                break;
            default:
                MD_ASSERT(false);
        }
        ImGui::SameLine();
        if (ImGui::Button((const char*)ICON_FA_STOP)) {
            data->animation.mode = PlaybackMode::Stopped;
            data->animation.frame = 0.0;
        }
        ImGui::PopItemWidth();
    }
    ImGui::End();
}

// A thin one along the lower edge of the main view, under the windows, once the view has stood still for a moment
static void draw_convergence_bar(const ApplicationState* state) {
    constexpr double MIN_SECONDS = 0.75;
    constexpr float  FADE_SECONDS = 0.25f, HEIGHT = 3.0f;
    const bool  still = ImGui::GetTime() - convergence.since > MIN_SECONDS && !screenshot_pending(state);
    const float step  = ImGui::GetIO().DeltaTime / FADE_SECONDS;
    convergence.alpha = still ? MD_CLAMP(convergence.alpha + (convergence.fraction < 1.0f ? step : -step), 0.0f, 1.0f) : 0.0f;
    if (convergence.alpha == 0.0f) return;

    const ImVec2 p0 = {state->view.screen_pos.x, state->view.screen_pos.y + state->view.screen_size.y - HEIGHT};
    const ImVec2 p1 = {p0.x + state->view.screen_size.x, p0.y + HEIGHT};
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    list->AddRectFilled(p0, p1, ImGui::GetColorU32(ImVec4(0.5f, 0.5f, 0.5f, 0.35f * convergence.alpha)));
    list->AddRectFilled(p0, {p0.x + (p1.x - p0.x) * convergence.fraction, p1.y}, ImGui::GetColorU32(ImGuiCol_PlotHistogram, convergence.alpha));
}

static void draw_async_task_window(ApplicationState* data) {
    constexpr float WIDTH = 300.f;
    constexpr float MARGIN = 10.f;
    // What ends within a few frames shows nothing: a bar that flashes says nothing
    constexpr double MIN_SECONDS = 0.25;

    // Everything under way over time, in one list (task_system activities): the pool's labelled jobs (what the GPU
    // evaluations wait for: density matrices, fields, orbitals read on demand), the step jobs (the surface fields and
    // the isosurface meshes and the volumes evaluated on the GPU)
    task_system::ActivityInfo all[32];
    const size_t num_all = task_system::activity_list(all, MD_COUNTOF(all));
    task_system::ActivityInfo activities[32];
    size_t num_activities = 0;
    for (size_t i = 0; i < num_all; ++i) {
        const bool is_evaluate = all[i].id == data->tasks.evaluate.activity_id();
        if (all[i].seconds >= MIN_SECONDS || is_evaluate) activities[num_activities++] = all[i];
    }
    bool any_task_label_visible = num_activities > 0;

    // The representations shown whose filter, or the context of their groups, is not valid: they show what it picked
    // when it last was, or nothing (representation_filter_invalid). Said once it has stayed so for a moment, so that a
    // filter being typed does not flash it here; its row in the Representations window says it at once.
    constexpr double INVALID_SECONDS = 1.0;
    Representation* invalid[4];
    size_t num_invalid = 0;
    const double now = ImGui::GetTime();
    for (size_t i = 0; i < md_array_size(data->representation.reps); ++i) {
        Representation& rep = data->representation.reps[i];
        if (!representation_filter_invalid(rep)) {
            rep.invalid_since = 0.0;
            continue;
        }
        if (rep.invalid_since == 0.0) rep.invalid_since = now;
        if (!representation_shown(*data, rep) || now - rep.invalid_since < INVALID_SECONDS) continue;
        if (num_invalid < MD_COUNTOF(invalid)) invalid[num_invalid] = &rep;
        num_invalid += 1;
    }
    any_task_label_visible |= num_invalid > 0;
    
    if (any_task_label_visible) {
        // In the top right corner of the main view (view.screen_pos), not over the windows docked about it
        const md_float2_t org = data->view.screen_pos, ext = data->view.screen_size;
        ImGui::SetNextWindowPos(ImVec2(org.x + ext.x - WIDTH - MARGIN, org.y + MARGIN));
        ImGui::SetNextWindowSize(ImVec2(WIDTH, 0));
        ImGui::PushStyleColor(ImGuiCol_WindowBg, ImVec4(0, 0, 0, 0.5f));
        ImGui::Begin("##Async Info", 0,
                     ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoScrollbar |
                     ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoFocusOnAppearing);

        const float pad = 3.0f;
        const float size = ImGui::GetFontSize() + pad * 2;

        char buf[96];
        for (size_t i = 0; i < num_activities; i++) {
            const task_system::ActivityInfo& a = activities[i];
            const bool is_evaluate = a.id == data->tasks.evaluate.activity_id();
            float fract = a.progress;
            // One task over every frame (v2): the evaluation says how far it is
            if (is_evaluate && data->script.eval && script::eval_whole(data->script.eval)) fract = script::eval_progress(data->script.eval);

            const float width = ImGui::GetContentRegionAvail().x - (a.cancellable ? size + pad : 0.0f);
            if (fract < 0.0f) {
                // no fraction to show: an indeterminate bar, to say it is not stuck
                ImGui::ProgressBar(-0.5f * (float)ImGui::GetTime() - 1.0e-3f, ImVec2(width, 0), a.label);
            } else {
                snprintf(buf, sizeof(buf), "%s %.0f%%", a.label, fract * 100.f);
                ImGui::ProgressBar(fract, ImVec2(width, 0), buf);
            }
            if (a.cancellable) {
                ImGui::SameLine();
                ImGui::PushID((int)i);
                if (ImGui::DeleteButton((const char*)ICON_FA_XMARK, ImVec2(size, size))) {
                    task_system::activity_cancel(a.id);
                    if (is_evaluate) {
                        script::eval_interrupt(data->script.eval);
                    }
                }
                ImGui::PopID();
            }
        }
        for (size_t i = 0; i < MD_MIN(num_invalid, MD_COUNTOF(invalid)); ++i) {
            Representation& rep = *invalid[i];
            const bool none = md_bitset_empty(rep.atom_mask);
            char label[160];
            snprintf(label, sizeof(label), "%s %s: %s##invalid %u", (const char*)ICON_FA_TRIANGLE_EXCLAMATION, rep.name, none ? "nothing shown" : "earlier result", rep.node.id);
            ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.75f, 0.3f, 1.0f));
            const bool clicked = ImGui::Selectable(label);
            ImGui::PopStyleColor();
            if (ImGui::IsItemHovered()) {
                ImGui::SetTooltip("%s\n\n%s\n\nClick to open it in the Representations window",
                    none ? "Its filter is not valid, and has not been since the system was loaded: it shows nothing."
                         : "Its filter is not valid: it shows what the filter picked when it last was.",
                    rep.filter.result.error);
            }
            if (clicked) {
                data->representation.show_window = true;
                rep.open_properties = true;
            }
        }
        if (num_invalid > MD_COUNTOF(invalid)) {
            ImGui::TextColored(ImVec4(1.0f, 0.75f, 0.3f, 1.0f), "and %zu more", (size_t)(num_invalid - MD_COUNTOF(invalid)));
        }

        ImGui::End();
        ImGui::PopStyleColor();
    }
}

static double distance_to_linesegment(ImPlotPoint p0, ImPlotPoint p1, ImPlotPoint p) {
    double vx = p1.x - p0.x;
    double vy = p1.y - p0.y;

    double ux = p.x - p0.x;
    double uy = p.y - p0.y;

    double d_uv = ux*vx + uy*vy;
    double d_vv = vx*vx + vy*vy;

    if (d_vv < 1.0e-7) {
        double d_uu = ux*ux + uy*uy;
        return sqrt(d_uu);
    }

    double t = d_uv / d_vv;

    if (t < 0.0) {
        double d_uu = ux*ux + uy*uy;
        return sqrt(d_uu);
    } else if (t > 1.0) {
        double wx = p.x - p1.x;
        double wy = p.y - p1.y;
        double d_ww = wx*wx + wy*wy;
        return sqrt(d_ww);
    } else {
        double wx = p.x - (p0.x + vx * t);
        double wy = p.y - (p0.y + vy * t);
        double d_ww = wx*wx + wy*wy;
        return sqrt(d_ww);
    }
}

// #plots
//
// The Timelines and Distributions windows. Both draw series named by attribute path (see
// plot_series.h) into subplots that own them, and share the lists, the drag and drop and the
// styling of a legend entry.

// The colour of population member k of an entry drawn with a population of population_size
static ImVec4 plot_series_member_color(const PlotSeries& s, int k, int population_size) {
    ImVec4 color = s.color;
    if (s.use_colormap && population_size > 1) {
        if (ImPlot::ColormapQualitative(s.colormap)) {
            color = ImPlot::GetColormapColor(k, s.colormap);
        } else {
            color = ImPlot::SampleColormap((float)k / (float)(population_size - 1), s.colormap);
        }
        color.w *= s.colormap_alpha;
    }
    return color;
}

static ImVec4 plot_highlight(ImVec4 color) {
    const float scl = 1.5f;
    return ImVec4(ImSaturate(color.x * scl), ImSaturate(color.y * scl), ImSaturate(color.z * scl), color.w);
}

// The part of a legend entry's popup both windows share: colour or colormap, and which members of
// a population are drawn. A member hovered in the popup is written to hovered_pop_idx.
static void plot_series_style_popup(ApplicationState* data, PlotSeries& s, int dim, const char* script_ident, script::Ref vis_ref, int* hovered_pop_idx) {
    if (dim > 1) {
        const char* color_type_labels[] = {"Solid", "Colormap"};
        int color_type = s.use_colormap ? 1 : 0;
        if (ImGui::Combo("Color Type", &color_type, color_type_labels, IM_ARRAYSIZE(color_type_labels))) {
            s.use_colormap = color_type == 1;
        }
    }
    if (s.use_colormap && dim > 1) {
        ImPlot::ColormapSelection("##Colormap", &s.colormap);
        ImGui::SliderFloat("Alpha", &s.colormap_alpha, 0.0f, 1.0f);
    } else {
        ImGui::ColorEdit4("Color", &s.color.x);
    }

    if (dim > 1) {
        ImGui::Separator();
        if (ImGui::Button("Set All")) {
            s.population_mask.set();
        }
        ImGui::SameLine();
        if (ImGui::Button("Clear All")) {
            s.population_mask.reset();
        }

        const float sz = ImGui::GetFontSize() * 1.5f;
        ImGui::PushStyleVar(ImGuiStyleVar_SelectableTextAlign, ImVec2(0.5f, 0.5f));
        for (int k = 0; k < MD_MIN(dim, PLOT_MAX_POPULATION); ++k) {
            char lbl[32];
            snprintf(lbl, sizeof(lbl), "%d", k+1);
            if (ImGui::Selectable(lbl, s.population_mask.test(k), ImGuiSelectableFlags_DontClosePopups, ImVec2(sz, sz))) {
                s.population_mask.flip(k);
            }
            const md_str_t member = series_member_label(data, s.key, k);
            if (!md_str_empty(member)) {
                ImGui::SetItemTooltip(MD_STR_FMT, MD_STR_ARG(member));
            }
            if (ImGui::IsItemHovered()) {
                if (script_ident[0] != '\0') {
                    script_visualize_ref(data, vis_ref, k, script::DRAW_HOVER);
                    script_set_hovered_property(data, md_str_from_cstr(script_ident), k);
                }
                *hovered_pop_idx = k;
            }
            if (!k || ((k+1) % 10)) {
                ImGui::SameLine();
            }
        }
        ImGui::PopStyleVar();
    }
}

// One entry in a list of series: a click toggles it in the first subplot, a drag puts it in any
static void plot_series_list_item(ApplicationState* data, const char* dnd_type, PlotSubplot& first, const SeriesKey& key) {
    char label[96];
    series_label(label, sizeof(label), data, key);
    const ImVec4 color = series_default_color(data, key);
    const int idx = plot_find_series(first, key);

    ImGui::PushID(key.path);
    ImGui::PushID((int)key.variant * SeriesSource_Count + (int)key.source);
    ImPlot::ItemIcon(color);
    ImGui::SameLine();
    if (ImGui::Selectable(label, idx != -1, ImGuiSelectableFlags_DontClosePopups)) {
        if (idx != -1) {
            plot_remove_series(first, idx);
        } else {
            plot_add_series(data, first, key);
        }
    }
    if (ImGui::IsItemHovered()) {
        const md_str_t ident = series_script_ident(key);
        if (!md_str_empty(ident)) {
            script_visualize_ref(data, script::output_ref(data->script.eval_ir, ident), -1, script::DRAW_HOVER);
            script_set_hovered_property(data, ident);
        } else {
            ImGui::SetTooltip("%s\nClick to show in the first subplot, drag into any", key.path);
        }
    }
    if (ImGui::BeginDragDropSource()) {
        series_set_drag_payload(dnd_type, key, -1, label, color);
        ImGui::EndDragDropSource();
    }
    ImGui::PopID();
    ImGui::PopID();
}

// The series loaded along the run, one submenu per file
static void plot_system_series_menu(ApplicationState* data, const char* dnd_type, PlotSubplot& first) {
    md_str_t groups[64];
    const size_t num_groups = MD_MIN(system_series_groups(groups, MD_COUNTOF(groups), data), MD_COUNTOF(groups));
    size_t num_listed = 0;
    for (size_t g = 0; g < num_groups; ++g) {
        md_temp_scope_t temp = md_temp_begin();
        const size_t num = system_series_members(nullptr, 0, data, groups[g]);
        md_str_t* paths = md_temp_alloc_array(temp, md_str_t, num + 1);
        system_series_members(paths, num, data, groups[g]);
        if (num > 0) {
            char group_label[256];
            system_series_group_label(group_label, sizeof(group_label), data, groups[g]);
            if (ImGui::BeginMenu(group_label)) {
                for (size_t i = 0; i < num; ++i) {
                    plot_series_list_item(data, dnd_type, first, series_key(SeriesSource_System, paths[i]));
                }
                ImGui::EndMenu();
            }
            num_listed += 1;
        }
        md_temp_end(temp);
    }
    if (num_listed == 0) {
        ImGui::TextDisabled("Nothing loaded");
    }
}

// The members of a script property's population, if it has one: the extent of its value axis
static size_t script_property_population(const ApplicationState* data, const SeriesKey& key) {
    const md_attributes_t* table = series_table(data, key.source, md_str_from_cstr(key.path));
    const md_attribute_t* attr = table ? md_attributes_find(table, md_str_from_cstr(key.path)) : nullptr;
    if (!attr || attr->format.rank < 1 || attr->format.shape[0] == 0) return 0;
    return md_attribute_element_count(&attr->format) / attr->format.shape[0];
}

// #timeline

// What a getter is handed: the resolved series, and which member of its population. Periodic values (len > 0) are placed a
// whole number of periods away from where they are: into the window [ref, ref + len[, or, for near, as near ref as they come
// (what is measured against the mouse).
struct TemporalGetterPayload {
    const SeriesTemporalView* view;
    int k;
    double ref = 0.0;
    double len = 0.0;
    bool near = false;
};

static inline double temporal_place(const TemporalGetterPayload* p, double y) {
    if (p->len <= 0.0) return y;
    return p->near ? periodic_near(y, p->ref, p->len) : periodic_wrap(y, p->ref, p->len);
}

static ImPlotPoint temporal_getter_line(int i, void* payload) {
    const TemporalGetterPayload* p = (const TemporalGetterPayload*)payload;
    ImPlotPoint pt = series_temporal_point(*p->view, i, p->k);
    pt.y = temporal_place(p, pt.y);
    return pt;
}

// A band is placed by its centre, and keeps its width
static ImPlotPoint temporal_getter_band_lo(int i, void* payload) {
    const TemporalGetterPayload* p = (const TemporalGetterPayload*)payload;
    double lo, hi;
    series_temporal_band(*p->view, i, &lo, &hi);
    const double c = 0.5 * (lo + hi);
    return ImPlotPoint(p->view->x[i], lo + (temporal_place(p, c) - c));
}

static ImPlotPoint temporal_getter_band_hi(int i, void* payload) {
    const TemporalGetterPayload* p = (const TemporalGetterPayload*)payload;
    double lo, hi;
    series_temporal_band(*p->view, i, &lo, &hi);
    const double c = 0.5 * (lo + hi);
    return ImPlotPoint(p->view->x[i], hi + (temporal_place(p, c) - c));
}

// Arrays of points moved by a whole number of periods (off), for drawing a run of a periodic band below and above itself
struct PeriodicBandPayload {
    const double* x;
    const double* y;
    double off;
};

static ImPlotPoint periodic_band_getter(int i, void* payload) {
    const PeriodicBandPayload* p = (const PeriodicBandPayload*)payload;
    return ImPlotPoint(p->x[i], p->y[i] + p->off);
}

// A periodic series over time, drawn into the window [base, base + len[ of its view (plot_periodic.h): as a polyline cut where it
// crosses the edges of the window, as points in it, or as a band about its centre. copies is how many periods below and above
// the band is drawn as well: on an axis of the period, where the window covers what is shown, 1; otherwise none, and the band
// may stick out of the window.
static void plot_periodic_temporal(const SeriesTemporalView& v, int k, PlotType plot_type, double base, double len, int copies) {
    md_temp_scope_t temp = md_temp_begin();
    const int n = v.num_samples;
    if (v.band) {
        double* x  = md_temp_alloc_array(temp, double, n);
        double* lo = md_temp_alloc_array(temp, double, n);
        double* hi = md_temp_alloc_array(temp, double, n);
        for (int i = 0; i < n; ++i) {
            x[i] = v.x[i];
            series_temporal_band(v, i, &lo[i], &hi[i]);
        }
        double* rx  = md_temp_alloc_array(temp, double, 2 * n);
        double* rlo = md_temp_alloc_array(temp, double, 2 * n);
        double* rhi = md_temp_alloc_array(temp, double, 2 * n);
        int* run_beg   = md_temp_alloc_array(temp, int, n);
        int* run_count = md_temp_alloc_array(temp, int, n);
        const int num_runs = periodic_band_runs(rx, rlo, rhi, run_beg, run_count, x, lo, hi, n, base, len, len * PERIODIC_MAX_STEP);
        for (int r = 0; r < num_runs; ++r) {
            if (run_count[r] < 1) continue;
            for (int c = -copies; c <= copies; ++c) {
                PeriodicBandPayload pl_lo = { rx + run_beg[r], rlo + run_beg[r], c * len };
                PeriodicBandPayload pl_hi = { rx + run_beg[r], rhi + run_beg[r], c * len };
                ImPlot::PlotShadedG(v.plot_id, periodic_band_getter, &pl_lo, periodic_band_getter, &pl_hi, run_count[r]);
            }
        }
    } else if (plot_type == PlotType_Scatter) {
        TemporalGetterPayload payload = { &v, k, base, len, false };
        ImPlot::PlotScatterG(v.plot_id, temporal_getter_line, &payload, n);
    } else {
        const int cap = 4 * n + 1;
        double* px = md_temp_alloc_array(temp, double, cap);
        double* py = md_temp_alloc_array(temp, double, cap);
        const int m = periodic_polyline(px, py, cap, v.x, v.y, n, v.stride, k, v.y_scale, base, len, len * PERIODIC_MAX_STEP);
        ImPlot::PlotLine(v.plot_id, px, py, m);
    }
    md_temp_end(temp);
}

// Cuts the circle of view where the distributions in hist are least populated: the density of every member of every one of them
// which is of the period of view, all counted alike, resampled to a common resolution
static void periodic_cut_least_populated(PeriodicView* view, const SeriesHistogramView* hist, int count) {
    const int nb = 360;
    float density[nb] = {};
    bool any = false;
    for (int j = 0; j < count; ++j) {
        const SeriesHistogramView& h = hist[j];
        if (!h.bins || h.num_bins <= 0 || !series_periodic_valid(h.periodic)) continue;
        if (!series_periodic_equal(h.periodic, view->period)) continue;
        const int members = h.num_periods > 0 ? h.num_periods : h.dim;
        for (int k = 0; k < members; ++k) {
            if (h.num_periods > 0 && !h.periods[k].valid) continue;
            for (int b = 0; b < nb; ++b) {
                const int src = MD_MIN((int)((b + 0.5) * h.num_bins / nb), h.num_bins - 1);
                density[b] += h.bins[(size_t)k * h.num_bins + src];
            }
            any = true;
        }
    }
    if (any) periodic_view_cut_least_populated(view, density, nb);
}

// The same for the series of a timeline subplot: their values over every frame
static void timeline_cut_least_populated(ApplicationState* data, const PlotSubplot& sp, PeriodicView* view) {
    SeriesHistogramView hist[PLOT_MAX_SERIES_PER_SUBPLOT];
    int count = 0;
    for (int j = 0; j < sp.count; ++j) {
        SeriesKey key = sp.series[j].key;
        key.variant = SeriesVariant_Values;
        if (series_resolve_histogram(&hist[count], data, key, 128)) count += 1;
    }
    periodic_cut_least_populated(view, hist, count);
}

static void draw_timeline_properties_menu(ApplicationState* data) {
    PlotSubplot& first = data->timeline.subplots[0];

    ImGui::SeparatorText("Script");
    int num_listed = 0;
    series_for_each_script_property(data, SeriesSource_Script, script::OUTPUT_TEMPORAL, [&](const SeriesKey& key) {
        plot_series_list_item(data, TIMELINE_SERIES_DND, first, key);
        num_listed += 1;

        // A property with a population also has its summary over it
        char mean_path[SERIES_PATH_CAP + 8];
        const int len = snprintf(mean_path, sizeof(mean_path), "%s/mean", key.path);
        const md_attributes_t* table = series_table(data, key.source);
        if (table && len > 0 && md_attributes_find(table, md_str_t{mean_path, (size_t)len})) {
            ImGui::Indent();
            const SeriesVariant variants[] = { SeriesVariant_Mean, SeriesVariant_Sigma, SeriesVariant_Extent };
            for (SeriesVariant v : variants) {
                SeriesKey summary = key;
                summary.variant = v;
                plot_series_list_item(data, TIMELINE_SERIES_DND, first, summary);
            }
            ImGui::Unindent();
        }
    });
    if (num_listed == 0) {
        ImGui::TextDisabled("No temporal properties, define and evaluate them in the script editor");
    }

    ImGui::SeparatorText("Loaded along the run");
    plot_system_series_menu(data, TIMELINE_SERIES_DND, first);
}

// A tick label of the timeline's time axis: the run's time, in its own unit, shown in the display unit (user_data, the factor)
static int format_scaled(double value, char* buf, int size, void* user_data) {
    return snprintf(buf, size, "%g", value * *(const double*)user_data);
}

static void draw_timeline_window(ApplicationState* data) {
    MD_ASSERT(data);
    ImGui::SetNextWindowSize(ImVec2(600, 300), ImGuiCond_FirstUseEver);

    if (ImGui::Begin("Timelines", &data->timeline.show_window, ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_MenuBar)) {
        int& num_subplots = data->timeline.num_subplots;
        num_subplots = MD_CLAMP(num_subplots, 1, PLOT_MAX_SUBPLOTS);

        // The plots are in the run's time, in its own unit: the display unit is applied to the tick labels and
        // the tooltips only, so changing it moves nothing
        const double* frame_times = run_frame_times(data);
        const int     num_frames  = (int)run_num_frames(data);
        const double  min_time    = num_frames > 0 ? frame_times[0] : 0.0;
        const double  max_time    = num_frames > 0 ? frame_times[num_frames - 1] : 1.0;

        ImPlot::PushStyleVar(ImPlotStyleVar_PlotPadding, ImVec2(ImPlot::GetStyle().PlotPadding.x, 2));
        MD_DEFER { ImPlot::PopStyleVar(); };

        if (ImGui::BeginMenuBar()) {
            if (ImGui::BeginMenu("Properties")) {
                draw_timeline_properties_menu(data);
                ImGui::EndMenu();
            }
            if (ImGui::BeginMenu("Periods")) {
                timeline_periods_menu(&data->timeline.periods);
                ImGui::EndMenu();
            }
            if (ImGui::BeginMenu("Subplots")) {
                ImGui::SliderInt("Num Subplots", &num_subplots, 1, PLOT_MAX_SUBPLOTS);
                if (ImGui::Button("Add Subplot")) {
                    num_subplots = MD_CLAMP(num_subplots + 1, 1, PLOT_MAX_SUBPLOTS);
                }
                if (ImGui::Button("Clear All")) {
                    plot_clear(data->timeline.subplots, PLOT_MAX_SUBPLOTS);
                }
                ImGui::EndMenu();
            }
            ImGui::EndMenuBar();
        }

        // (Space plays and pauses from here as from anywhere: main())

        if (num_frames > 0) {
            ImPlotInputMap old_map = ImPlot::GetInputMap();

            static bool is_dragging  = false;

            if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
                is_dragging = false;
            }
            if (!ImGui::IsKeyDown(ImGuiKey_LeftCtrl)) {
                is_dragging = false;
            }

            // Shift-drag marks a period and ctrl-drag moves the current frame: neither may pan the plots meanwhile, and
            // nor may a period being dragged in the lane. The left button is theirs then; the right still pans
            // (plot_input.h).
            if (ImGui::GetIO().KeyShift || ImGui::GetIO().KeyCtrl || timeline_periods_dragging()) {
                ImPlot::GetInputMap().Pan = ImGuiMouseButton_Right;
                ImPlot::GetInputMap().PanAlt = -1;
            }

            // A run without time of its own has its frames numbered: its unit prints as nothing, and the factor is one
            char x_label[64] = "Frame";
            char x_unit_str[32] = "";
            const double x_scale = display_units::factor_print(x_unit_str, sizeof(x_unit_str), run_time_unit(data));
            if (x_unit_str[0] != '\0') {
                snprintf(x_label, sizeof(x_label), "Time (%s)", x_unit_str);
            }

            // The periods, above the plots and on their time axis
            TimelinePeriodAxis range_axis;
            range_axis.frame_times   = frame_times;
            range_axis.num_frames    = num_frames;
            range_axis.view_beg      = &data->timeline.view_range.beg_x;
            range_axis.view_end      = &data->timeline.view_range.end_x;
            range_axis.time_unit     = x_unit_str;
            range_axis.display_scale = x_scale;
            timeline_periods_lane(&data->timeline.periods, range_axis, &data->animation.frame);

            // After the lane, which ctrl-drag in it may have moved. The current frame is set from the time only when
            // something below moves the time: a frame taken to its time and back may not be the same frame.
            double time = run_time_at_frame(data, data->animation.frame);
            bool   time_moved = false;

            ImPlot::BeginSubplots("##Temporal", num_subplots, 1, ImVec2(-1,-1));

            const ImPlotFlags plot_flags = ImPlotFlags_NoBoxSelect | ImPlotFlags_NoFrame;
            // The labels of the axes are drawn within the plots (DrawInsetAxes): the plots take all of the width and height
            const ImPlotAxisFlags axis_flags   = ImPlotAxisFlags_NoSideSwitch | ImPlot::InsetAxisFlags;
            const ImPlotAxisFlags axis_flags_y = axis_flags | ImPlotAxisFlags_Opposite | ImPlotAxisFlags_AutoFit | ImPlotAxisFlags_RangeFit;

            for (int i = 0; i < num_subplots; ++i) {
                PlotSubplot& sp = data->timeline.subplots[i];

                // Every entry is resolved once per plot, and everything below reads the views
                SeriesTemporalView views[PLOT_MAX_SERIES_PER_SUBPLOT];
                bool resolved[PLOT_MAX_SERIES_PER_SUBPLOT] = {};
                for (int j = 0; j < sp.count; ++j) {
                    resolved[j] = series_resolve_temporal(&views[j], data, sp.series[j].key);
                }

                // Periodic values are drawn into the window of their view, where it is cut (plot_periodic.h). When every series
                // here is of one period, the y axis is an axis of it: at most a period, turned by panning it, and linked to
                // every other axis of the period, in the Distributions as well.
                PeriodicView* pviews[PLOT_MAX_SERIES_PER_SUBPLOT] = {};
                PeriodicView* axis_view = nullptr;
                {
                    bool all_one = true;
                    int num = 0;
                    for (int j = 0; j < sp.count; ++j) {
                        if (!resolved[j]) continue;
                        num += 1;
                        pviews[j] = periodic_view(views[j].periodic, views[j].unit_str);
                        if (!pviews[j] || (axis_view && pviews[j] != axis_view)) all_one = false;
                        if (!axis_view) axis_view = pviews[j];
                    }
                    if (!all_one || num == 0) axis_view = nullptr;
                }

                int remove_idx = -1;

                if (ImPlot::BeginPlot("", ImVec2(), plot_flags)) {
                    ImPlot::SetupAxisLinks(ImAxis_X1, &data->timeline.view_range.beg_x, &data->timeline.view_range.end_x);
                    ImPlot::SetupAxisLimitsConstraints(ImAxis_X1, min_time, max_time);

                    const ImPlotAxisFlags axis_flags_x = axis_flags;

                    // When every series in the subplot is shown in the same unit, that unit labels the y axis
                    char y_unit_str[32] = "";
                    for (int j = 0; j < sp.count; ++j) {
                        if (!resolved[j]) continue;
                        if (y_unit_str[0] == '\0') {
                            md_str_copy_to_char_buf(y_unit_str, sizeof(y_unit_str), md_str_from_cstr(views[j].unit_str));
                        } else if (strcmp(y_unit_str, views[j].unit_str) != 0) {
                            y_unit_str[0] = '\0';
                            break;
                        }
                    }

                    char y_label[64] = "";
                    if (y_unit_str[0] != '\0') {
                        snprintf(y_label, sizeof(y_label), "(%s)", y_unit_str);
                    }

                    ImPlot::SetupAxis(ImAxis_X1, x_label, axis_flags_x);
                    ImPlot::SetupAxisFormat(ImAxis_X1, format_scaled, (void*)&x_scale);
                    if (axis_view) {
                        // Not fitted to the values: they fill the period, wherever it is cut
                        periodic_axis_setup(ImAxis_Y1, y_label, axis_view, axis_flags | ImPlotAxisFlags_Opposite);
                    } else {
                        ImPlot::SetupAxis(ImAxis_Y1, y_label, axis_flags_y);
                    }
                    ImPlot::SetupFinish();

                    // A double click (plot_input.h) zooms out fully: to the whole run, not to where its series have values.
                    // The y axis is fitted as before.
                    {
                        ImPlotAxis& x_axis = ImPlot::GetCurrentPlot()->Axes[ImAxis_X1];
                        if (x_axis.FitThisFrame) {
                            x_axis.FitThisFrame = false;
                            x_axis.SetRange(min_time, max_time);
                        }
                    }

                    // The truths (a script's bools) are drawn as masks over the frames, each with a band of its own along the
                    // top edge: its lane, in the order of the series and their members shown (of the plot's items: within it)
                    int truth_lane[PLOT_MAX_SERIES_PER_SUBPLOT] = {};
                    {
                        int lanes = 0;
                        for (int j = 0; j < sp.count; ++j) {
                            truth_lane[j] = lanes;
                            if (!resolved[j] || !views[j].truth) continue;
                            const ImPlotItem* item = ImPlot::GetItem(views[j].plot_id);
                            if (item && !item->Show) continue;
                            const int dim = MD_CLAMP(views[j].dim, 1, PLOT_MAX_POPULATION);
                            for (int k = 0; k < dim; ++k) lanes += (dim == 1 || sp.series[j].population_mask.test(k)) ? 1 : 0;
                        }
                    }
                    // The lane of member k of series j
                    auto lane_of = [&](int j, int k) {
                        int lane = truth_lane[j];
                        for (int m = 0; m < k; ++m) lane += sp.series[j].population_mask.test(m) ? 1 : 0;
                        return lane;
                    };

                    if (axis_view && periodic_axis_popup(ImAxis_Y1, axis_view)) {
                        timeline_cut_least_populated(data, sp, axis_view);
                    }

                    // The periods shaded below the series, and shift-press marking a new one
                    timeline_periods_plot(&data->timeline.periods, range_axis, data->animation.frame);
                    // The frames selected (a temporal selection, as the Shapespace makes) and highlighted
                    timeline_frames_plot(&data->selection.frame_mask, &data->selection.frame_highlight_mask, range_axis,
                        ImGui::ColorConvertFloat4ToU32(vec_cast(data->selection.color.selection.outline)),
                        ImGui::ColorConvertFloat4ToU32(vec_cast(data->selection.color.highlight.outline)));

                    // The entry, and the member of its population, under the mouse
                    int  hovered_idx      = -1;
                    int  hovered_pop_idx  = -1;
                    char hovered_label[192] = "";

                    bool print_timeline_tooltip = false;

                    if (plot_input_hovered()) {
                        md_bitmask_clear(&data->selection.highlight_mask);
                        script_set_hovered_property(data,  MD_STR_LIT(""));

                        print_timeline_tooltip = true;
                        const ImPlotPoint mouse_pos = ImPlot::GetPlotMousePos();
                        const ImVec2 mouse_coord = ImPlot::PlotToPixels(mouse_pos);
                        const float max_rad = 20; // 20 pixels
                        const float area_dist = max_rad * 0.2f;

                        float min_dist = max_rad;

                        for (int j = 0; j < sp.count; ++j) {
                            if (!resolved[j]) continue;
                            const PlotSeries& s = sp.series[j];
                            const SeriesTemporalView& v = views[j];

                            ImPlotItem* item = ImPlot::GetItem(v.plot_id);
                            if (!item || !item->Show) {
                                continue;
                            }

                            // Each series has an axis of its own, so the samples around the mouse are its own
                            const int n = v.num_samples;
                            const double fi = series_temporal_index_at(v, mouse_pos.x);
                            const int fn = MD_CLAMP((int)(fi + 0.5), 0, n - 1);  // Nearest index
                            const int f[4] = {
                                MD_CLAMP((int)fi - 1, 0, n - 1),
                                MD_CLAMP((int)fi,     0, n - 1),
                                MD_CLAMP((int)fi + 1, 0, n - 1),
                                MD_CLAMP((int)fi + 2, 0, n - 1),
                            };

                            const int dim = MD_CLAMP(v.dim, 1, PLOT_MAX_POPULATION);
                            for (int k = 0; k < dim; ++k) {
                                if (dim > 1 && !s.population_mask.test(k)) {
                                    continue;
                                }
                                // Periodic values: the place of each sample nearest the mouse, of all a period apart
                                TemporalGetterPayload payload = { &v, k, mouse_pos.y, pviews[j] ? periodic_view_length(*pviews[j]) : 0.0, true };
                                double d = DBL_MAX;

                                if (v.truth) {
                                    // On its band, true or not; over the frames it is true in, as over an area
                                    float b0 = 0.0f, b1 = 0.0f;
                                    if (timeline_truth_band(lane_of(j, k), &b0, &b1) && mouse_coord.y >= b0 - 2.0f && mouse_coord.y < b1 + 2.0f) {
                                        d = 0.0;
                                    } else if (v.y[(size_t)fn * v.stride + k] > 0.5f) {
                                        d = area_dist;
                                    }
                                } else if (v.band) {
                                    const ImVec2 p_min[4] = {
                                        ImPlot::PlotToPixels(temporal_getter_band_lo(f[0], &payload)),
                                        ImPlot::PlotToPixels(temporal_getter_band_lo(f[1], &payload)),
                                        ImPlot::PlotToPixels(temporal_getter_band_lo(f[2], &payload)),
                                        ImPlot::PlotToPixels(temporal_getter_band_lo(f[3], &payload)),
                                    };
                                    const ImVec2 p_max[4] = {
                                        ImPlot::PlotToPixels(temporal_getter_band_hi(f[0], &payload)),
                                        ImPlot::PlotToPixels(temporal_getter_band_hi(f[1], &payload)),
                                        ImPlot::PlotToPixels(temporal_getter_band_hi(f[2], &payload)),
                                        ImPlot::PlotToPixels(temporal_getter_band_hi(f[3], &payload)),
                                    };
                                    // Each segment forms a trapezoid with its left and right sides parallel to the y axis:
                                    // clamp the mouse to it and measure the distance to the clamped point
                                    for (int l = 0; l < 2; ++l) {
                                        const float x_min = MD_MIN(p_min[l].x, p_min[l+1].x);
                                        const float x_max = MD_MAX(p_min[l].x, p_min[l+1].x);
                                        const float t = (x_max > x_min) ? MD_CLAMP((mouse_coord.x - x_min) / (x_max - x_min), 0.0f, 1.0f) : 0.0f;
                                        const float y[2] = {
                                            lerp(p_min[l].y, p_min[l+1].y, t),
                                            lerp(p_max[l].y, p_max[l+1].y, t)
                                        };
                                        const ImVec2 p = {
                                            MD_CLAMP(mouse_coord.x, x_min, x_max),
                                            MD_CLAMP(mouse_coord.y, MD_MIN(y[0], y[1]), MD_MAX(y[0], y[1]))
                                        };
                                        d = MD_MIN(d, sqrt(ImLengthSqr(mouse_coord - p)));
                                    }
                                    d += area_dist;
                                } else if (s.plot_type == PlotType_Scatter) {
                                    ImVec2 p = ImPlot::PlotToPixels(temporal_getter_line(fn, &payload));
                                    d = sqrt(ImLengthSqr(mouse_coord - p));
                                } else {
                                    // Distance to the segments before, at and after the mouse:
                                    // the current one alone is not enough near a vertex
                                    ImVec2 p[4] = {
                                        ImPlot::PlotToPixels(temporal_getter_line(f[0], &payload)),
                                        ImPlot::PlotToPixels(temporal_getter_line(f[1], &payload)),
                                        ImPlot::PlotToPixels(temporal_getter_line(f[2], &payload)),
                                        ImPlot::PlotToPixels(temporal_getter_line(f[3], &payload)),
                                    };
                                    d = distance_to_linesegment(p[0], p[1], mouse_coord);
                                    d = MD_MIN(distance_to_linesegment(p[1], p[2], mouse_coord), d);
                                    d = MD_MIN(distance_to_linesegment(p[2], p[3], mouse_coord), d);
                                }

                                if (d < min_dist) {
                                    min_dist = (float)d;
                                    char value_buf[64] = "";
                                    series_temporal_print_value(value_buf, sizeof(value_buf), v, fn, k);

                                    hovered_idx = j;
                                    hovered_pop_idx = k;
                                    const md_str_t member = v.dim > 1 ? series_member_label(data, s.key, k) : md_str_t{};
                                    if (!md_str_empty(member)) {
                                        snprintf(hovered_label, sizeof(hovered_label), "%s[%i] (" MD_STR_FMT "): %s %s", v.label, k + 1, MD_STR_ARG(member), value_buf, v.unit_str);
                                    } else if (v.dim > 1) {
                                        snprintf(hovered_label, sizeof(hovered_label), "%s[%i]: %s %s", v.label, k + 1, value_buf, v.unit_str);
                                    } else {
                                        snprintf(hovered_label, sizeof(hovered_label), "%s: %s %s", v.label, value_buf, v.unit_str);
                                    }
                                }
                            }
                        }

                        if (hovered_idx != -1 && views[hovered_idx].script_ident[0] != '\0') {
                            script_set_hovered_property(data, md_str_from_cstr(views[hovered_idx].script_ident), hovered_pop_idx);
                        } else if (hovered_idx != -1 && sp.series[hovered_idx].key.source == SeriesSource_System) {
                            // The curve of an energy term of groups: the groups
                            highlight_energy_term_groups(data, md_attributes_find(&data->mold.sys.attributes, md_str_from_cstr(sp.series[hovered_idx].key.path)));
                        }
                    } else if (data->hovered_property_label[0] != '\0') {
                        // Hovered in another view of it (the other plot window, a list): light up its values here
                        for (int j = 0; j < sp.count; ++j) {
                            if (!resolved[j] || sp.series[j].key.variant != SeriesVariant_Values) continue;
                            if (strcmp(data->hovered_property_label, views[j].script_ident) == 0) {
                                hovered_idx = j;
                                hovered_pop_idx = data->hovered_property_pop_idx;
                                break;
                            }
                        }
                    }

                    if (is_dragging) {
                        time = ImPlot::GetPlotMousePos().x;
                        time_moved = true;
                    } else if (plot_input_hovered() && ImGui::IsMouseDown(ImGuiMouseButton_Left) && ImGui::IsKeyDown(ImGuiKey_LeftCtrl)) {
                        is_dragging = true;
                    }

                    for (int j = 0; j < sp.count; ++j) {
                        PlotSeries& s = sp.series[j];
                        const SeriesTemporalView& v = views[j];

                        if (ImPlot::IsLegendEntryHovered(v.plot_id)) {
                            if (v.script_ident[0] != '\0') {
                                script_visualize_ref(data, v.vis_ref, -1, script::DRAW_HOVER);
                                script_set_hovered_property(data, md_str_from_cstr(v.script_ident));
                            } else if (s.key.source == SeriesSource_System) {
                                // An energy term of groups: the groups
                                highlight_energy_term_groups(data, md_attributes_find(&data->mold.sys.attributes, md_str_from_cstr(s.key.path)));
                            }
                            if (!resolved[j]) {
                                ImGui::SetTooltip("Nothing to plot at '%s' right now", s.key.path);
                            } else if (v.state.status != SeriesStatus_Current) {
                                char text[160];
                                series_state_describe(text, sizeof(text), v.state);
                                ImGui::SetTooltip("%s", text);
                            }
                            hovered_idx = j;
                            hovered_pop_idx = -1;
                        }

                        // legend context menu
                        if (ImPlot::BeginLegendPopup(v.plot_id)) {
                            if (ImGui::DeleteButton("Remove")) {
                                remove_idx = j;
                                ImGui::CloseCurrentPopup();
                            }

                            if (resolved[j] && !v.band && !v.truth) {
                                const char* plot_type_names[] = {"Line", "Scatter"};
                                int plot_type = s.plot_type == PlotType_Scatter ? 1 : 0;
                                if (ImGui::Combo("Plot Type", &plot_type, plot_type_names, IM_ARRAYSIZE(plot_type_names))) {
                                    s.plot_type = plot_type == 1 ? PlotType_Scatter : PlotType_Line;
                                }
                                if (s.plot_type == PlotType_Scatter) {
                                    if (ImGui::BeginCombo("Marker", ImPlot::GetMarkerName(s.marker))) {
                                        for (int k = 0; k < ImPlotMarker_COUNT; ++k) {
                                            if (ImGui::Selectable(ImPlot::GetMarkerName(k), s.marker == k)) {
                                                s.marker = (ImPlotMarker)k;
                                            }
                                        }
                                        ImGui::EndCombo();
                                    }
                                    ImGui::SliderFloat("Marker Size", &s.marker_size, 0.1f, 10.0f, "%.2f");
                                }
                            }

                            int popup_hovered_pop = -1;
                            plot_series_style_popup(data, s, resolved[j] ? v.dim : 1, v.script_ident, v.vis_ref, &popup_hovered_pop);
                            if (popup_hovered_pop != -1) {
                                hovered_idx = j;
                                hovered_pop_idx = popup_hovered_pop;
                            }
                            ImPlot::EndLegendPopup();
                        }

                        if (!resolved[j]) {
                            // Still in the legend, so it can be seen and removed
                            ImPlot::PlotDummy(v.plot_id);
                        } else {
                            const int population_size = MD_CLAMP(v.dim, 1, PLOT_MAX_POPULATION);
                            auto plot = [&](int k) {
                                ImVec4 color = plot_series_member_color(s, k, population_size);
                                if (v.state.status >= SeriesStatus_Outdated) {
                                    // Not what the script says any more: shown, faintly, until it is evaluated
                                    color.w *= 0.35f;
                                }
                                ImVec4 marker_line_color = {};
                                float  marker_line_weight = 0;
                                float  fill_alpha = 1.0f;
                                float  weight = 1.0f;

                                if (hovered_idx == j) {
                                    if (hovered_pop_idx == -1 || hovered_pop_idx == k) {
                                        color = plot_highlight(color);
                                        fill_alpha = 1.25f;
                                        marker_line_color = {1,1,1,1};
                                        marker_line_weight = 1.0f;
                                    }
                                    if (hovered_pop_idx == k) {
                                        weight = 2.0f;
                                    }
                                }

                                if (v.truth) {
                                    // The frames it is true in, as the frames selected are shown: in its colour, in the legend
                                    ImPlot::SetNextFillStyle(color);
                                    if (ImPlot::BeginItem(v.plot_id, ImPlotItemFlags_NoFit, ImPlotCol_Fill)) {
                                        const bool hl = hovered_idx == j && (hovered_pop_idx == -1 || hovered_pop_idx == k);
                                        timeline_truth_plot(v.y, v.stride, k, range_axis, ImGui::ColorConvertFloat4ToU32(color), lane_of(j, k), hl);
                                        ImPlot::EndItem();
                                    }
                                    return;
                                }

                                if (v.band) {
                                    ImPlot::SetNextFillStyle(color, fill_alpha);
                                } else if (s.plot_type == PlotType_Scatter) {
                                    ImPlot::SetNextMarkerStyle(s.marker, s.marker_size, color, marker_line_weight, marker_line_color);
                                } else {
                                    ImPlot::SetNextLineStyle(color, weight);
                                }

                                if (pviews[j]) {
                                    // On an axis of the period, into the window of its view, the band below and above it as
                                    // well. Beside values of other kinds, on an axis which reads them as they are, into the
                                    // period they are given in.
                                    const double base = axis_view ? pviews[j]->min : pviews[j]->period.beg;
                                    plot_periodic_temporal(v, k, s.plot_type, base, periodic_view_length(*pviews[j]), axis_view ? 1 : 0);
                                    return;
                                }

                                TemporalGetterPayload payload = { &v, k };
                                if (v.band) {
                                    ImPlot::PlotShadedG(v.plot_id, temporal_getter_band_lo, &payload, temporal_getter_band_hi, &payload, v.num_samples);
                                } else if (s.plot_type == PlotType_Scatter) {
                                    ImPlot::PlotScatterG(v.plot_id, temporal_getter_line, &payload, v.num_samples);
                                } else {
                                    ImPlot::PlotLineG(v.plot_id, temporal_getter_line, &payload, v.num_samples);
                                }
                            };

                            for (int k = 0; k < population_size; ++k) {
                                if (population_size > 1 && !s.population_mask.test(k)) continue;
                                if (hovered_idx == j && hovered_pop_idx == k) continue;
                                plot(k);
                            }
                            // The hovered member last, on top
                            if (hovered_idx == j && hovered_pop_idx != -1 && hovered_pop_idx < population_size) {
                                plot(hovered_pop_idx);
                            }
                        }

                        if (ImPlot::BeginDragDropSourceItem(v.plot_id)) {
                            series_set_drag_payload(TIMELINE_SERIES_DND, s.key, i, v.label, s.color);
                            ImPlot::EndDragDropSource();
                        }
                    }

                    if (ImPlot::DragLineX(0, &time, ImVec4(1,1,0,1), 1.0f, ImPlotDragToolFlags_NoFit)) {
                        time_moved = true;
                    }

                    if (plot_input_hovered() && hovered_idx != -1 && views[hovered_idx].script_ident[0] != '\0') {
                        const SeriesTemporalView& v = views[hovered_idx];
                        const int pop_idx = v.dim > 1 ? hovered_pop_idx : -1;
                        script_visualize_ref(data, v.vis_ref, pop_idx, script::DRAW_HOVER);
                        script_set_hovered_property(data, md_str_from_cstr(v.script_ident), hovered_pop_idx);
                    }

                    if (ImPlot::BeginDragDropTargetPlot()) {
                        if (const ImGuiPayload* payload = ImGui::AcceptDragDropPayload(TIMELINE_SERIES_DND)) {
                            MD_ASSERT(payload->DataSize == sizeof(SeriesDragPayload));
                            const SeriesDragPayload* dnd = (const SeriesDragPayload*)(payload->Data);
                            if (dnd->src_subplot >= 0 && dnd->src_subplot < PLOT_MAX_SUBPLOTS) {
                                // Out of one plot and into another moves it, keeping its style
                                plot_move_series(data, data->timeline.subplots[dnd->src_subplot], sp, dnd->key);
                            } else {
                                plot_add_series(data, sp, dnd->key);
                            }
                        }
                        ImPlot::EndDragDropTarget();
                    }

                    // A period being marked or dragged has a tooltip of its own
                    if (print_timeline_tooltip && !timeline_periods_dragging()) {
                        ImPlotPoint plot_pos = ImPlot::GetPlotMousePos();
                        ImVec2 screen_pos = ImPlot::PlotToPixels(plot_pos);
                        ImVec2 p0 = {screen_pos.x, ImPlot::GetPlotPos().y};
                        ImVec2 p1 = {screen_pos.x, ImPlot::GetPlotPos().y + ImPlot::GetPlotSize().y};
                        ImPlot::PushPlotClipRect();
                        ImPlot::GetPlotDrawList()->AddLine(p0, p1, IM_COL32(255, 255, 255, 120));
                        ImPlot::PopPlotClipRect();

                        const double t = plot_pos.x;
                        if (x_unit_str[0] == '\0') {
                            const int frame_idx = (int)(frame_at_time(frame_times, num_frames, t) + 0.5);
                            ImGui::SetTooltip("Frame: %i\n%s", frame_idx, hovered_label);
                        } else {
                            ImGui::SetTooltip("Time: %.2f (%s)\n%s", t * x_scale, x_unit_str, hovered_label);
                        }
                    }

                    // Over everything else. The x axis labelled only under the last plot: they all share it.
                    ImPlot::DrawInsetAxes(i < num_subplots - 1 ? ImPlotInsetFlags_NoX : 0);

                    ImPlot::EndPlot();
                }

                if (remove_idx != -1) {
                    plot_remove_series(sp, remove_idx);
                }
            }

            ImPlot::EndSubplots();

            if (time_moved) {
                data->animation.frame = frame_at_time(frame_times, num_frames, time);
            }

            ImPlot::GetInputMap() = old_map;
        }


        // A series dragged out of a plot and dropped outside any of them is taken out of that plot
        if (ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
            const ImGuiPayload* payload = ImGui::GetDragDropPayload();
            if (payload && payload->IsDataType(TIMELINE_SERIES_DND) && !ImGui::IsDragDropPayloadBeingAccepted()) {
                const SeriesDragPayload* dnd = (const SeriesDragPayload*)(payload->Data);
                if (dnd && dnd->src_subplot >= 0 && dnd->src_subplot < PLOT_MAX_SUBPLOTS) {
                    PlotSubplot& src = data->timeline.subplots[dnd->src_subplot];
                    plot_remove_series(src, plot_find_series(src, dnd->key));
                }
            }
        }
    }
    ImGui::End();
}

// #distribution_window

// What a getter is handed: the histogram, which member of it, and from which bin. Point i is bin u0 + i, which for periodic
// values may lie outside [0, num_bins[: the bin a whole number of periods away, at its place there (series_histogram_point_at).
struct HistogramGetterPayload {
    const SeriesHistogramView* view;
    int k;
    long long u0 = 0;
};

static ImPlotPoint histogram_getter(int i, void* payload) {
    const HistogramGetterPayload* p = (const HistogramGetterPayload*)payload;
    return series_histogram_point_at(*p->view, p->k, p->u0 + i);
}

static ImPlotPoint histogram_getter_zero(int i, void* payload) {
    const HistogramGetterPayload* p = (const HistogramGetterPayload*)payload;
    return ImPlotPoint(series_histogram_point_at(*p->view, p->k, p->u0 + i).x, 0.0);
}

// The bins of a histogram to draw, as the first (u0) and how many. All of them, unless the values are periodic: then those
// over [x_min, x_max] and one beyond each end, so that a curve runs on to the edges of the plot; or, for x_max <= x_min, the
// bins around the period from where it is cut at x_min, and one more, which closes a curve onto its beginning.
static void histogram_draw_range(long long* u0, int* count, const SeriesHistogramView& v, double x_min, double x_max) {
    const double w = series_histogram_bin_width(v);
    if (!series_periodic_valid(v.periodic) || w <= 0.0) {
        *u0 = 0;
        *count = v.num_bins;
        return;
    }
    if (x_max > x_min) {
        const long long a = (long long)floor((x_min - v.x_min) / w - 0.5) - 1;
        const long long b = (long long)ceil ((x_max - v.x_min) / w - 0.5) + 1;
        *u0 = a;
        *count = (int)MD_MIN(b - a + 1, (long long)v.num_bins * 4);
    } else {
        *u0 = (long long)ceil((x_min - v.x_min) / w - 0.5);
        *count = v.num_bins + 1;
    }
}

// A polyline drawn dashed, carrying the dashes on across its corners and from one call to the next through phase
static void dashed_polyline(ImDrawList* dl, const ImVec2* pts, int count, ImU32 col, float* phase, float thickness = 1.5f) {
    const float dash = 6.0f, gap = 4.0f;
    for (int i = 1; i < count; ++i) {
        const ImVec2 prev = pts[i - 1];
        const ImVec2 d = pts[i] - prev;
        const float len = sqrtf(d.x * d.x + d.y * d.y);
        if (len <= 0.0f) continue;
        const ImVec2 u = d / len;
        float t = 0.0f;
        while (t < len) {
            const float in_cycle = fmodf(*phase + t, dash + gap);
            const float step = in_cycle < dash ? MD_MIN(dash - in_cycle, len - t) : MD_MIN(dash + gap - in_cycle, len - t);
            if (in_cycle < dash) dl->AddLine(prev + u * t, prev + u * (t + step), col, thickness);
            t += MD_MAX(step, 0.01f);
        }
        *phase = fmodf(*phase + len, dash + gap);
    }
}

// A histogram member over the plot as a preview, not a curve of the plot's own: drawn as the series is (a line, an area
// or bars), with a dashed outline and, for an area or bars, a faint fill
static void plot_histogram_preview(const SeriesHistogramView& v, int k, ImVec4 color, const PlotSeries& s, long long u0, int count) {
    if (v.num_bins <= 0 || count <= 0) return;
    ImDrawList* dl = ImPlot::GetPlotDrawList();
    ImPlot::PushPlotClipRect();
    const ImU32 line_col = ImGui::ColorConvertFloat4ToU32(color);
    const ImU32 fill_col = ImGui::ColorConvertFloat4ToU32(ImVec4(color.x, color.y, color.z, color.w * 0.25f));
    // Fills which meet edge to edge, without the seams anti-aliasing would leave between them
    const ImDrawListFlags flags = dl->Flags;
    float phase = 0.0f;

    if (s.plot_type == PlotType_Bars) {
        const double half = series_histogram_bin_width(v) * s.bar_width * 0.5;
        const bool joined = s.bar_width >= 0.999f;
        md_temp_scope_t temp = md_temp_begin();
        // Joined, the outline is one step along the tops of the bars; apart, each bar has its own
        ImVec2* outline = md_temp_alloc_array(temp, ImVec2, (size_t)count * 2 + 2);
        int n = 0;
        dl->Flags &= ~ImDrawListFlags_AntiAliasedFill;
        for (int i = 0; i < count; ++i) {
            const ImPlotPoint p = series_histogram_point_at(v, k, u0 + i);
            const ImVec2 a = ImPlot::PlotToPixels(p.x - half, 0.0);
            const ImVec2 b = ImPlot::PlotToPixels(p.x + half, p.y);
            dl->AddRectFilled(ImVec2(MD_MIN(a.x, b.x), MD_MIN(a.y, b.y)), ImVec2(MD_MAX(a.x, b.x), MD_MAX(a.y, b.y)), fill_col);
            if (joined) {
                if (n == 0) outline[n++] = a;
                outline[n++] = ImVec2(a.x, b.y);
                outline[n++] = b;
            } else {
                const ImVec2 bar[4] = { a, ImVec2(a.x, b.y), b, ImVec2(b.x, a.y) };
                dashed_polyline(dl, bar, 4, line_col, &phase);
            }
        }
        dl->Flags = flags;
        if (joined && n > 0) {
            outline[n] = ImVec2(outline[n - 1].x, outline[0].y);
            dashed_polyline(dl, outline, n + 1, line_col, &phase);
        }
        md_temp_end(temp);
    } else {
        md_temp_scope_t temp = md_temp_begin();
        ImVec2* pts = md_temp_alloc_array(temp, ImVec2, (size_t)count);
        for (int i = 0; i < count; ++i) {
            pts[i] = ImPlot::PlotToPixels(series_histogram_point_at(v, k, u0 + i));
        }
        if (s.plot_type == PlotType_Area) {
            // Down to zero, one quad per stretch between two bins
            dl->Flags &= ~ImDrawListFlags_AntiAliasedFill;
            for (int i = 1; i < count; ++i) {
                const ImVec2 base0 = ImPlot::PlotToPixels(series_histogram_point_at(v, k, u0 + i - 1).x, 0.0);
                const ImVec2 base1 = ImPlot::PlotToPixels(series_histogram_point_at(v, k, u0 + i).x, 0.0);
                dl->AddQuadFilled(pts[i - 1], pts[i], base1, base0, fill_col);
            }
            dl->Flags = flags;
        }
        // As thick as the series' own line, and no thinner than the dashes were
        const float thickness = s.plot_type == PlotType_Line ? MD_MAX(1.5f, 1.5f * s.line_weight) : 1.5f;
        dashed_polyline(dl, pts, count, line_col, &phase, thickness);
        md_temp_end(temp);
    }
    ImPlot::PopPlotClipRect();
}

// Over periods: every period's value at the bin, beside its frames, the hovered one first among equals
static void plot_periods_tooltip(const SeriesHistogramView& v, const PlotSeries& s, int bin, int hovered) {
    ImGui::BeginTooltip();
    const ImPlotPoint at = series_histogram_point(v, bin, 0);
    ImGui::Text("%s at %.4g %s", v.label, at.x, v.x_unit_str);
    if (ImGui::BeginTable("##periods", 3, ImGuiTableFlags_SizingFixedFit)) {
        for (int k = 0; k < v.num_periods; ++k) {
            const SeriesPeriodInfo& p = v.periods[k];
            ImGui::TableNextRow();
            ImGui::TableNextColumn();
            const ImVec4 color = p.own_color ? p.color : s.color;
            ImGui::ColorButton("##c", ImVec4(color.x, color.y, color.z, 1.0f), ImGuiColorEditFlags_NoTooltip | ImGuiColorEditFlags_NoBorder,
                ImVec2(ImGui::GetTextLineHeight(), ImGui::GetTextLineHeight()));
            ImGui::SameLine();
            if (k == hovered) ImGui::TextUnformatted(p.name);
            else              ImGui::TextDisabled("%s", p.name);
            ImGui::TableNextColumn();
            if (p.valid) ImGui::Text("%.4g", series_histogram_point(v, bin, k).y);
            else         ImGui::TextDisabled("-");
            ImGui::TableNextColumn();
            if (p.num_frames < p.num_wanted) ImGui::TextDisabled("%u of %u frames", p.num_frames, p.num_wanted);
            else                             ImGui::TextDisabled("%u frames", p.num_frames);
        }
        ImGui::EndTable();
    }
    ImGui::EndTooltip();
}

// The part of a script series' legend popup which says over which periods it is shown, one curve each
static void plot_periods_popup(ApplicationState* data, PlotSeries& s, bool* refit) {
    ImGui::SeparatorText("Periods");
    const TimelinePeriods& rs = data->timeline.periods;
    auto item = [&](uint32_t id, const char* name, const ImVec4* color, const char* frames) {
        bool on = plot_series_has_period(s, id);
        const bool last = on && s.num_periods == 1;
        const bool full = !on && s.num_periods >= PLOT_MAX_PERIODS;
        ImGui::PushID((int)id);
        if (last || full) ImGui::BeginDisabled();
        if (ImGui::Checkbox("##on", &on)) {
            if (on) plot_series_add_period(s, id);
            else    plot_series_remove_period(s, id);
            *refit = true;
        }
        if (last || full) ImGui::EndDisabled();
        ImGui::SameLine();
        if (color) {
            ImGui::ColorButton("##c", *color, ImGuiColorEditFlags_NoTooltip | ImGuiColorEditFlags_NoBorder,
                ImVec2(ImGui::GetTextLineHeight(), ImGui::GetTextLineHeight()));
            ImGui::SameLine();
        }
        ImGui::TextUnformatted(name);
        if (frames[0]) {
            ImGui::SameLine();
            ImGui::TextDisabled("%s", frames);
        }
        const uint32_t period = id != 0 ? id : s.key.period;
        if (period != 0 && ImGui::IsItemHovered()) timeline_periods_highlight(period);
        ImGui::PopID();
    };

    // The key's own frames first, in the series' colour: every frame, or its period's
    const int num_frames = (int)run_num_frames(data);
    auto frames_of = [&](char* buf, size_t cap, const TimelinePeriod& r) {
        int beg, end;
        if (timeline_period_frames(&beg, &end, r, data->animation.frame, num_frames)) snprintf(buf, cap, "%d to %d", beg, end);
    };
    {
        char frames[48] = "";
        const TimelinePeriod* own = timeline_periods_find(&rs, s.key.period);
        if (own) frames_of(frames, sizeof(frames), *own);
        item(0, s.key.period != 0 ? series_period_name(data, s.key.period) : "All frames", nullptr, frames);
    }
    for (int i = 0; i < rs.count; ++i) {
        const TimelinePeriod& r = rs.items[i];
        if (r.id == s.key.period) continue;
        char frames[48] = "";
        frames_of(frames, sizeof(frames), r);
        const ImVec4 color(r.color.x, r.color.y, r.color.z, 1.0f);
        item(r.id, r.name, &color, frames);
    }
    if (rs.count == 0) {
        ImGui::TextDisabled("Mark periods in the timeline to compare it over them");
    } else {
        ImGui::TextDisabled("Or pull a period out of the timeline onto the plot");
    }
}

static void draw_distribution_properties_menu(ApplicationState* data) {
    PlotSubplot& first = data->distributions.subplots[0];
    const uint32_t kinds = script::OUTPUT_TEMPORAL | script::OUTPUT_DISTRIBUTION;

    // A temporal property is binned over its frames, a distribution is shown as evaluated. Over the
    // frames of a timeline period too: "r (Production)".
    auto script_section = [&](uint32_t period) -> int {
        int num_listed = 0;
        series_for_each_script_property(data, SeriesSource_Script, kinds, [&](const SeriesKey& over_all) {
            SeriesKey key = over_all;
            key.period = period;
            plot_series_list_item(data, DISTRIBUTION_SERIES_DND, first, key);
            num_listed += 1;
            const bool temporal = script::output_flags(data->script.eval_ir, series_script_ident(key)) & script::OUTPUT_TEMPORAL;
            if (temporal && script_property_population(data, key) > 1) {
                SeriesKey agg = key;
                agg.variant = SeriesVariant_Aggregate;
                ImGui::Indent();
                plot_series_list_item(data, DISTRIBUTION_SERIES_DND, first, agg);
                ImGui::Unindent();
            }
        });
        return num_listed;
    };

    ImGui::SeparatorText("Script");
    if (script_section(0) == 0) {
        ImGui::TextDisabled("No temporal or distribution properties, define and evaluate them in the script editor");
    } else if (data->timeline.periods.count > 0) {
        ImGui::SeparatorText("Script, over a period");
        const TimelinePeriods& rs = data->timeline.periods;
        for (int i = 0; i < rs.count; ++i) {
            const TimelinePeriod& r = rs.items[i];
            char label[TIMELINE_PERIOD_NAME_CAP + 16];
            snprintf(label, sizeof(label), "%s###period%u", r.name, r.id);
            const bool open = ImGui::BeginMenu(label);
            if (ImGui::IsItemHovered()) timeline_periods_highlight(r.id);
            if (open) {
                script_section(r.id);
                ImGui::EndMenu();
            }
        }
    }

    ImGui::SeparatorText("Loaded along the run");
    plot_system_series_menu(data, DISTRIBUTION_SERIES_DND, first);
}

// The density axis of a Distributions subplot. Fitted to what it shows every frame, it jumps about as a period is
// dragged or follows the current frame: a short period has peaks of its own, far above those of the rest. So it grows
// at once, never cutting a curve off, but shrinks only when what it shows has stayed well below it for a while, or a
// period dragged is let go, and then eases down.
struct DistributionYRange {
    double lo = 0.0, hi = 1.0;              // shown
    double goal_lo = 0.0, goal_hi = 1.0;    // eased towards when shrinking
    double loose_since = -1.0;              // since when it has been loose, -1 when it is not
    bool   valid = false;
};

#define DIST_Y_HEADROOM     1.1     // above the highest peak (below the lowest value, when there are negative ones)
#define DIST_Y_LOOSE        0.5     // loose when what it shows takes less than this of it
#define DIST_Y_SHRINK_DELAY 0.75    // seconds loose before it shrinks
#define DIST_Y_EASE_RATE    12.0    // per second, of what is left to shrink

// What the subplot draws, from lo to hi (y, in the display unit): of every series shown and resolved, the members
// it draws. False when it draws nothing. Within a plot (ImPlot::BeginPlot), for which series are hidden in its legend.
static bool distribution_y_extent(double* out_lo, double* out_hi, const PlotSubplot& sp, const SeriesHistogramView* views, const bool* resolved) {
    double lo = DBL_MAX, hi = -DBL_MAX;
    for (int j = 0; j < sp.count; ++j) {
        const SeriesHistogramView& v = views[j];
        if (!resolved[j] || v.num_bins <= 0 || !v.bins) continue;
        if (const ImPlotItem* item = ImPlot::GetItem(v.plot_id); item && !item->Show) continue;
        const PlotSeries& s = sp.series[j];
        const int population_size = MD_CLAMP(v.dim, 1, PLOT_MAX_POPULATION);
        bool every_member = v.num_periods > 0 || population_size == 1;
        if (!every_member) {
            every_member = true;
            for (int k = 0; k < population_size; ++k) {
                if (!s.population_mask.test(k)) { every_member = false; break; }
            }
        }
        if (every_member) {
            // Over every member, or every valid period: what the view says
            if (v.y_max < v.y_min) continue;
            lo = MD_MIN(lo, v.y_min);
            hi = MD_MAX(hi, v.y_max);
            continue;
        }
        for (int k = 0; k < population_size; ++k) {
            if (!s.population_mask.test(k)) continue;
            const float* bins = v.bins + (size_t)k * v.num_bins;
            for (int b = 0; b < v.num_bins; ++b) {
                const double y = bins[b] * v.y_scale;
                lo = MD_MIN(lo, y);
                hi = MD_MAX(hi, y);
            }
        }
    }
    if (hi < lo) return false;
    *out_lo = lo;
    *out_hi = hi;
    return true;
}

// The range to show in the plot this frame. snap: to what it draws at once, as when a series was added.
static void distribution_y_update(DistributionYRange* r, double lo, double hi, bool drawn, bool snap, bool dragging, bool released) {
    // A density from zero, and as far below as values go below it
    double fit_lo = lo < 0.0 ? lo * DIST_Y_HEADROOM : 0.0;
    double fit_hi = hi > 0.0 ? hi * DIST_Y_HEADROOM : 0.0;
    if (!drawn) {
        // Nothing to show: as it was
        if (r->valid && !snap) return;
        fit_lo = 0.0;
        fit_hi = 1.0;
    }
    if (fit_hi - fit_lo <= 0.0) fit_hi = fit_lo + 1.0;

    if (!r->valid || snap) {
        r->lo = r->goal_lo = fit_lo;
        r->hi = r->goal_hi = fit_hi;
        r->loose_since = -1.0;
        r->valid = true;
        return;
    }

    // Grows at once
    if (hi > r->hi) r->hi = r->goal_hi = fit_hi;
    if (lo < r->lo) r->lo = r->goal_lo = fit_lo;

    // Shrinks later
    const double span = r->goal_hi - r->goal_lo;
    const bool loose = (fit_hi - fit_lo) < span * DIST_Y_LOOSE;
    const double now = ImGui::GetTime();
    if (released) {
        r->goal_lo = fit_lo;
        r->goal_hi = fit_hi;
        r->loose_since = -1.0;
    } else if (dragging || !loose) {
        r->loose_since = -1.0;
    } else if (r->loose_since < 0.0) {
        r->loose_since = now;
    } else if (now - r->loose_since >= DIST_Y_SHRINK_DELAY) {
        r->goal_lo = fit_lo;
        r->goal_hi = fit_hi;
        r->loose_since = -1.0;
    }

    const double a = 1.0 - exp(-(double)ImGui::GetIO().DeltaTime * DIST_Y_EASE_RATE);
    r->lo += (r->goal_lo - r->lo) * a;
    r->hi += (r->goal_hi - r->hi) * a;
    if (fabs(r->hi - r->goal_hi) < 1.0e-3 * span) r->hi = r->goal_hi;
    if (fabs(r->lo - r->goal_lo) < 1.0e-3 * span) r->lo = r->goal_lo;
}

static void draw_distribution_window(ApplicationState* data) {
    ImGui::SetNextWindowSize(ImVec2(200, 300), ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Distributions", &data->distributions.show_window, ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_MenuBar)) {
        int& num_subplots = data->distributions.num_subplots;
        num_subplots = MD_CLAMP(num_subplots, 1, PLOT_MAX_SUBPLOTS);

        // Refit a subplot's axes to what it holds, after it gained a series or its binning changed
        static bool fit_subplot[PLOT_MAX_SUBPLOTS] = {};
        // The density axes, which follow what they show at a pace of their own (DistributionYRange)
        static DistributionYRange y_range[PLOT_MAX_SUBPLOTS];
        // A period dragged in the timeline, and whether it was let go this frame
        static bool was_dragging = false;
        const bool dragging = timeline_periods_dragging();
        const bool released = was_dragging && !dragging;
        was_dragging = dragging;

        if (ImGui::BeginMenuBar()) {
            if (ImGui::BeginMenu("Properties")) {
                draw_distribution_properties_menu(data);
                ImGui::EndMenu();
            }
            if (ImGui::BeginMenu("Subplots")) {
                ImGui::SliderInt("Num Subplots", &num_subplots, 1, PLOT_MAX_SUBPLOTS);
                if (ImGui::Button("Add Subplot")) {
                    num_subplots = MD_CLAMP(num_subplots + 1, 1, PLOT_MAX_SUBPLOTS);
                }
                if (ImGui::Button("Clear All")) {
                    plot_clear(data->distributions.subplots, PLOT_MAX_SUBPLOTS);
                }
                ImGui::EndMenu();
            }
            ImGui::EndMenuBar();
        }

        // The labels of the axes are drawn within the plots (DrawInsetAxes): the plots take all of the width and height
        const ImPlotAxisFlags axis_flags   = ImPlotAxisFlags_NoSideSwitch | ImPlotAxisFlags_NoHighlight | ImPlot::InsetAxisFlags;
        const ImPlotAxisFlags axis_flags_x = axis_flags;
        // Not fitted by ImPlot: set every frame from what is shown (distribution_y_update)
        const ImPlotAxisFlags axis_flags_y = axis_flags;
        const ImPlotFlags     plot_flags   = ImPlotFlags_NoBoxSelect | ImPlotFlags_NoFrame;

        if (ImPlot::BeginSubplots("##distribution_plots", num_subplots, 1, ImVec2(-1,-1))) {
            for (int i = 0; i < num_subplots; ++i) {
                PlotSubplot& sp = data->distributions.subplots[i];

                SeriesHistogramView views[PLOT_MAX_SERIES_PER_SUBPLOT];
                bool resolved[PLOT_MAX_SERIES_PER_SUBPLOT] = {};
                for (int j = 0; j < sp.count; ++j) {
                    PlotSeries& s = sp.series[j];
                    // A period removed takes its curve along
                    for (int p = s.num_periods - 1; p >= 0; --p) {
                        if (s.periods[p] != 0 && !timeline_periods_find(&data->timeline.periods, s.periods[p])) {
                            if (s.num_periods > 1) plot_series_remove_period(s, s.periods[p]);
                            else s.periods[0] = 0;
                        }
                    }
                    resolved[j] = series_resolve_histogram_periods(&views[j], data, s.key, s.num_bins, s.periods, s.num_periods, s.smoothing);
                }

                // Periodic values are drawn around their period from where their view cuts it (plot_periodic.h). When every
                // series here is of one period, the x axis is an axis of it: at most a period, turned by panning it, and linked
                // to every other axis of the period, in the Timelines as well.
                PeriodicView* pviews[PLOT_MAX_SERIES_PER_SUBPLOT] = {};
                PeriodicView* axis_view = nullptr;
                {
                    bool all_one = true;
                    int num = 0;
                    for (int j = 0; j < sp.count; ++j) {
                        if (!resolved[j] || views[j].num_bins <= 0) continue;
                        num += 1;
                        pviews[j] = periodic_view(views[j].periodic, views[j].x_unit_str);
                        if (!pviews[j] || (axis_view && pviews[j] != axis_view)) all_one = false;
                        if (!axis_view) axis_view = pviews[j];
                    }
                    if (!all_one || num == 0) axis_view = nullptr;
                }

                // More to show than before (a workspace loaded before anything was evaluated, an evaluation which
                // came through): fitted to it
                static int num_resolved[PLOT_MAX_SUBPLOTS] = {};
                int resolved_now = 0;
                for (int j = 0; j < sp.count; ++j) resolved_now += resolved[j] ? 1 : 0;
                if (resolved_now > num_resolved[i]) fit_subplot[i] = true;
                num_resolved[i] = resolved_now;

                // A period under the pointer in the timeline: each series over it too, as a preview
                const uint32_t preview_id = timeline_periods_hovered();
                const TimelinePeriod* preview_range = timeline_periods_find(&data->timeline.periods, preview_id);

                int remove_idx = -1;

                // An axis of a period shows it as it is cut: only the densities are fitted, and those are fitted here
                const bool snap_y = fit_subplot[i];
                if (fit_subplot[i]) {
                    if (!axis_view) ImPlot::SetNextAxisToFit(ImAxis_X1);
                    fit_subplot[i] = false;
                }

                if (ImPlot::BeginPlot("", ImVec2(-1,0), plot_flags)) {
                    // Labelled with what the series are shown in; empty when there is no unit, or several
                    char x_label[64] = "";
                    char y_label[64] = "";
                    bool first_label = true;
                    for (int j = 0; j < sp.count; ++j) {
                        if (!resolved[j]) continue;
                        if (first_label) {
                            md_str_copy_to_char_buf(x_label, sizeof(x_label), md_str_from_cstr(views[j].x_unit_str));
                            md_str_copy_to_char_buf(y_label, sizeof(y_label), md_str_from_cstr(views[j].y_unit_str));
                            first_label = false;
                        } else {
                            if (strcmp(x_label, views[j].x_unit_str) != 0) x_label[0] = '\0';
                            if (strcmp(y_label, views[j].y_unit_str) != 0) y_label[0] = '\0';
                        }
                    }

                    if (axis_view) {
                        periodic_axis_setup(ImAxis_X1, x_label, axis_view, axis_flags_x);
                    } else {
                        ImPlot::SetupAxis(ImAxis_X1, x_label, axis_flags_x);
                    }
                    ImPlot::SetupAxis(ImAxis_Y1, y_label, axis_flags_y);
                    {
                        double y_lo = 0.0, y_hi = 0.0;
                        const bool drawn = distribution_y_extent(&y_lo, &y_hi, sp, views, resolved);
                        DistributionYRange& yr = y_range[i];
                        distribution_y_update(&yr, y_lo, y_hi, drawn, snap_y, dragging, released);
                        ImPlot::SetupAxisLimits(ImAxis_Y1, yr.lo, yr.hi, ImPlotCond_Always);
                    }
                    ImPlot::SetupFinish();

                    if (axis_view && periodic_axis_popup(ImAxis_X1, axis_view)) {
                        periodic_cut_least_populated(axis_view, views, sp.count);
                    }

                    // Which bins each series draws: of periodic values, around the period from where it is cut, and on an
                    // axis of the period, over what it shows
                    const ImPlotRect limits = ImPlot::GetPlotLimits();
                    long long draw_u0[PLOT_MAX_SERIES_PER_SUBPLOT] = {};
                    int draw_count[PLOT_MAX_SERIES_PER_SUBPLOT] = {};
                    auto draw_range = [&](long long* u0, int* count, const SeriesHistogramView& hv, const PeriodicView* pv) {
                        if (axis_view)  histogram_draw_range(u0, count, hv, limits.X.Min, limits.X.Max);
                        else if (pv)    histogram_draw_range(u0, count, hv, pv->period.beg, pv->period.beg);
                        else            histogram_draw_range(u0, count, hv, 0.0, 0.0);
                    };
                    for (int j = 0; j < sp.count; ++j) {
                        if (resolved[j]) draw_range(&draw_u0[j], &draw_count[j], views[j], pviews[j]);
                    }

                    int  hovered_idx       = -1;
                    int  hovered_pop_idx   = -1;
                    int  hovered_bin       = -1;
                    char hovered_label[192] = "";

                    if (plot_input_hovered()) {
                        script_set_hovered_property(data, MD_STR_LIT(""));

                        const ImPlotPoint mouse_pos = ImPlot::GetPlotMousePos();
                        const ImVec2 mouse_coord = ImPlot::PlotToPixels(mouse_pos);

                        const double max_rad = 20; // 20 pixels
                        const double area_dist = max_rad * 0.2;
                        double min_dist = max_rad;

                        for (int j = 0; j < sp.count; ++j) {
                            if (!resolved[j]) continue;
                            const PlotSeries& s = sp.series[j];
                            const SeriesHistogramView& v = views[j];
                            if (v.num_bins <= 0 || v.x_max <= v.x_min) continue;

                            ImPlotItem* item = ImPlot::GetItem(v.plot_id);
                            if (!item || !item->Show) continue;

                            // Among the points it draws: from bin draw_u0, which for periodic values may lie a period or more off
                            const int nb = draw_count[j];
                            if (nb <= 0) continue;
                            const double x = (mouse_pos.x - v.x_min) / series_histogram_bin_width(v) - 0.5 - (double)draw_u0[j];
                            const int xn = MD_CLAMP((int)floor(x + 0.5), 0, nb - 1);
                            const int xf = (int)floor(x);
                            const int xi[4] = {
                                MD_CLAMP(xf - 1, 0, nb - 1),
                                MD_CLAMP(xf,     0, nb - 1),
                                MD_CLAMP(xf + 1, 0, nb - 1),
                                MD_CLAMP(xf + 2, 0, nb - 1),
                            };

                            const int dim = MD_CLAMP(v.dim, 1, PLOT_MAX_POPULATION);
                            for (int k = 0; k < dim; ++k) {
                                if (v.num_periods > 0 ? !v.periods[k].valid : (dim > 1 && !s.population_mask.test(k))) continue;
                                HistogramGetterPayload payload = { &v, k, draw_u0[j] };
                                // Later entries lie on top: prefer them a little when two are equally near
                                const double layer = j + k / (double)(PLOT_MAX_POPULATION - 1);
                                const double layer_dist = ((sp.count - layer) / sp.count) * (max_rad * 0.1);
                                double d = DBL_MAX;

                                if (s.plot_type == PlotType_Bars) {
                                    const double half_width = 0.5 * series_histogram_bin_width(v) * s.bar_width;
                                    for (int l = 0; l < 3; ++l) {
                                        const ImPlotPoint top = histogram_getter(xi[l], &payload);
                                        const ImVec2 p0 = ImPlot::PlotToPixels(ImPlotPoint(top.x - half_width, 0.0));
                                        const ImVec2 p1 = ImPlot::PlotToPixels(ImPlotPoint(top.x + half_width, top.y));
                                        const ImVec2 ll = ImMin(p0, p1);
                                        const ImVec2 ur = ImMax(p0, p1);
                                        d = MD_MIN(d, sqrt(ImLengthSqr(mouse_coord - ImClamp(mouse_coord, ll, ur))));
                                    }
                                    d += area_dist + layer_dist;
                                } else if (s.plot_type == PlotType_Area) {
                                    for (int l = 0; l < 2; ++l) {
                                        const ImVec2 a = ImPlot::PlotToPixels(histogram_getter(xi[l], &payload));
                                        const ImVec2 b = ImPlot::PlotToPixels(histogram_getter(xi[l + 1], &payload));
                                        const ImVec2 z = ImPlot::PlotToPixels(histogram_getter_zero(xi[l], &payload));
                                        const float x_min = MD_MIN(a.x, b.x);
                                        const float x_max = MD_MAX(a.x, b.x);
                                        const float t = (x_max > x_min) ? MD_CLAMP((mouse_coord.x - x_min) / (x_max - x_min), 0.0f, 1.0f) : 0.0f;
                                        const float y_top = lerp(a.y, b.y, t);
                                        const ImVec2 p = {
                                            MD_CLAMP(mouse_coord.x, x_min, x_max),
                                            MD_CLAMP(mouse_coord.y, MD_MIN(y_top, z.y), MD_MAX(y_top, z.y))
                                        };
                                        d = MD_MIN(d, sqrt(ImLengthSqr(mouse_coord - p)));
                                    }
                                    d += area_dist + layer_dist;
                                } else {
                                    ImVec2 p[4] = {
                                        ImPlot::PlotToPixels(histogram_getter(xi[0], &payload)),
                                        ImPlot::PlotToPixels(histogram_getter(xi[1], &payload)),
                                        ImPlot::PlotToPixels(histogram_getter(xi[2], &payload)),
                                        ImPlot::PlotToPixels(histogram_getter(xi[3], &payload)),
                                    };
                                    d = distance_to_linesegment(p[0], p[1], mouse_coord);
                                    d = MD_MIN(distance_to_linesegment(p[1], p[2], mouse_coord), d);
                                    d = MD_MIN(distance_to_linesegment(p[2], p[3], mouse_coord), d);
                                    d += layer_dist;
                                }

                                if (d < min_dist) {
                                    min_dist = d;
                                    ImPlotPoint pt = histogram_getter(xn, &payload);
                                    if (series_periodic_valid(v.periodic)) {
                                        // As the values are given, wherever the period is cut
                                        pt.x = periodic_wrap(pt.x, v.periodic.beg, series_periodic_length(v.periodic));
                                    }
                                    hovered_idx = j;
                                    hovered_pop_idx = (dim > 1 || v.num_periods > 0) ? k : -1;
                                    hovered_bin = series_histogram_bin(v, draw_u0[j] + xn);
                                    if (v.num_periods > 0) {
                                        snprintf(hovered_label, sizeof(hovered_label), "%s, %s: %.4g at %.4g %s", v.label, v.periods[k].name, pt.y, pt.x, v.x_unit_str);
                                    } else if (dim > 1) {
                                        const md_str_t member = series_member_label(data, s.key, k);
                                        if (!md_str_empty(member)) {
                                            snprintf(hovered_label, sizeof(hovered_label), "%s[%i] (" MD_STR_FMT "): %.4g at %.4g %s", v.label, k + 1, MD_STR_ARG(member), pt.y, pt.x, v.x_unit_str);
                                        } else {
                                            snprintf(hovered_label, sizeof(hovered_label), "%s[%i]: %.4g at %.4g %s", v.label, k + 1, pt.y, pt.x, v.x_unit_str);
                                        }
                                    } else {
                                        snprintf(hovered_label, sizeof(hovered_label), "%s: %.4g at %.4g %s", v.label, pt.y, pt.x, v.x_unit_str);
                                    }
                                }
                            }
                        }

                        if (hovered_idx != -1) {
                            const SeriesHistogramView& v = views[hovered_idx];
                            // A period is not a member of a population: the property as a whole is what is shown
                            const int member = v.num_periods > 0 ? -1 : hovered_pop_idx;
                            if (v.script_ident[0] == '\0' && sp.series[hovered_idx].key.source == SeriesSource_System) {
                                // The bars of an energy term of groups: the groups
                                highlight_energy_term_groups(data, md_attributes_find(&data->mold.sys.attributes, md_str_from_cstr(sp.series[hovered_idx].key.path)));
                            }
                            if (v.script_ident[0] != '\0') {
                                script_set_hovered_property(data, md_str_from_cstr(v.script_ident), member);
                                script_visualize_ref(data, v.vis_ref, member, script::DRAW_HOVER);
                            }
                            if (v.num_periods > 0 && hovered_bin >= 0) {
                                if (hovered_pop_idx >= 0 && v.periods[hovered_pop_idx].id != 0) {
                                    timeline_periods_highlight(v.periods[hovered_pop_idx].id);
                                }
                                plot_periods_tooltip(v, sp.series[hovered_idx], hovered_bin, hovered_pop_idx);
                            } else if (hovered_label[0] != '\0') {
                                ImGui::SetTooltip("%s", hovered_label);
                            }
                        }
                    } else if (data->hovered_property_label[0] != '\0') {
                        for (int j = 0; j < sp.count; ++j) {
                            if (!resolved[j]) continue;
                            if (strcmp(data->hovered_property_label, views[j].script_ident) == 0) {
                                hovered_idx = j;
                                // A member of a population elsewhere is not a period here
                                hovered_pop_idx = views[j].num_periods > 0 ? -1 : data->hovered_property_pop_idx;
                                break;
                            }
                        }
                    }

                    for (int j = 0; j < sp.count; ++j) {
                        PlotSeries& s = sp.series[j];
                        const SeriesHistogramView& v = views[j];

                        if (ImPlot::IsLegendEntryHovered(v.plot_id)) {
                            if (v.script_ident[0] != '\0') {
                                script_visualize_ref(data, v.vis_ref, -1, script::DRAW_HOVER);
                                script_set_hovered_property(data, md_str_from_cstr(v.script_ident));
                            } else if (s.key.source == SeriesSource_System) {
                                // An energy term of groups: the groups
                                highlight_energy_term_groups(data, md_attributes_find(&data->mold.sys.attributes, md_str_from_cstr(s.key.path)));
                            }
                            if (!resolved[j]) {
                                ImGui::SetTooltip("Nothing to show for '%s' right now", s.key.path);
                            } else if (v.state.status != SeriesStatus_Current) {
                                char text[160];
                                series_state_describe(text, sizeof(text), v.state);
                                ImGui::SetTooltip("%s", text);
                            }
                            hovered_idx = j;
                            hovered_pop_idx = -1;
                        }

                        if (ImPlot::BeginLegendPopup(v.plot_id)) {
                            if (ImGui::DeleteButton("Remove")) {
                                remove_idx = j;
                                ImGui::CloseCurrentPopup();
                            }

                            const char* plot_type_names[] = {"Line", "Area", "Bars"};
                            const PlotType plot_types[]   = {PlotType_Line, PlotType_Area, PlotType_Bars};
                            int plot_type = 0;
                            for (int k = 0; k < IM_ARRAYSIZE(plot_types); ++k) {
                                if (s.plot_type == plot_types[k]) plot_type = k;
                            }
                            if (ImGui::Combo("Plot Type", &plot_type, plot_type_names, IM_ARRAYSIZE(plot_type_names))) {
                                s.plot_type = plot_types[plot_type];
                            }
                            if (s.plot_type == PlotType_Bars) {
                                ImGui::SliderFloat("Bar Width", &s.bar_width, 0.01f, 1.0f, "%.3f");
                            } else if (s.plot_type == PlotType_Line) {
                                ImGui::SliderFloat("Line Width", &s.line_weight, PLOT_LINE_WEIGHT_MIN, PLOT_LINE_WEIGHT_MAX, "%.1f px", ImGuiSliderFlags_AlwaysClamp);
                            }

                            // Powers of two: a script distribution only divides into those
                            int bins_exp = (int)log2((double)MD_MAX(s.num_bins, 2));
                            char bins_fmt[32];
                            snprintf(bins_fmt, sizeof(bins_fmt), "%d", 1 << bins_exp);
                            if (ImGui::SliderInt("Num Bins", &bins_exp, 5, 10, bins_fmt)) {
                                s.num_bins = 1 << bins_exp;
                                fit_subplot[i] = true;
                            }
                            if (resolved[j] && v.num_bins != s.num_bins) {
                                ImGui::TextDisabled("Evaluated at %d bins", v.num_bins);
                            }

                            // Values binned, rather than a distribution as the script evaluated it: they may be smoothed
                            const bool binned = s.key.source != SeriesSource_Script ||
                                (script::output_flags(data->script.eval_ir, series_script_ident(s.key)) & script::OUTPUT_TEMPORAL);
                            if (binned) {
                                bool smooth = s.smoothing > 0.0f;
                                if (ImGui::Checkbox("Smooth", &smooth)) {
                                    s.smoothing = smooth ? 1.0f : 0.0f;
                                    fit_subplot[i] = true;
                                }
                                ImGui::SetItemTooltip("A kernel density estimate rather than the histogram: a Gaussian about every value, as\n"
                                                      "wide as Silverman's rule of thumb makes it over every frame of the property%s.\n"
                                                      "The same over every period, so that their curves compare. Near the ends of the\n"
                                                      "range, divided by the part of the Gaussian within it.",
                                                      series_periodic_valid(v.periodic) ? ", wrapped around the period" : "");
                                if (smooth) {
                                    ImGui::SameLine();
                                    ImGui::SetNextItemWidth(ImGui::GetFontSize() * 8);
                                    ImGui::SliderFloat("Bandwidth", &s.smoothing, 0.25f, 4.0f, "%.2fx", ImGuiSliderFlags_Logarithmic);
                                    ImGui::SetItemTooltip("Of Silverman's rule of thumb, which oversmooths what has several peaks:\nless than 1 to see them apart");
                                    // What to report beside a figure of it
                                    if (resolved[j] && v.bandwidth_max > 0.0) {
                                        const char* unit = v.x_unit_str;
                                        if (v.bandwidth_max <= v.bandwidth_min * 1.0005) {
                                            ImGui::TextDisabled("Gaussian kernel, standard deviation %.3g %s", v.bandwidth_max, unit);
                                        } else {
                                            ImGui::TextDisabled("Gaussian kernel, standard deviation %.3g to %.3g %s (by member)", v.bandwidth_min, v.bandwidth_max, unit);
                                        }
                                        // gaussian_smooth leaves what is narrower than a quarter of a bin as it is
                                        const double quarter = 0.25 * series_histogram_bin_width(v);
                                        if (v.bandwidth_min < quarter) {
                                            ImGui::SameLine();
                                            ImGui::TextDisabled(v.bandwidth_max < quarter ? "(under a quarter bin: not smoothed)" : "(some under a quarter bin: not smoothed)");
                                        }
                                    }
                                }
                            }

                            int popup_hovered_pop = -1;
                            plot_series_style_popup(data, s, resolved[j] && v.num_periods == 0 ? v.dim : 1, v.script_ident, v.vis_ref, &popup_hovered_pop);
                            if (popup_hovered_pop != -1) {
                                hovered_idx = j;
                                hovered_pop_idx = popup_hovered_pop;
                            }
                            if (v.script_ident[0] != '\0') {
                                plot_periods_popup(data, s, &fit_subplot[i]);
                            }
                            ImPlot::EndLegendPopup();
                        }

                        if (!resolved[j] || v.num_bins <= 0) {
                            ImPlot::PlotDummy(v.plot_id);
                        } else {
                            const int population_size = MD_CLAMP(v.dim, 1, PLOT_MAX_POPULATION);
                            auto plot = [&](int k) {
                                // A period in its own colour, so that it reads with the timeline
                                ImVec4 color = v.num_periods > 0 && v.periods[k].own_color ? v.periods[k].color : plot_series_member_color(s, k, population_size);
                                if (v.state.status >= SeriesStatus_Outdated) {
                                    // Not what the script says any more: shown, faintly, until it is evaluated
                                    color.w *= 0.35f;
                                }
                                float  fill_alpha = 1.0f;
                                float  weight = s.line_weight;
                                if (hovered_idx == j) {
                                    if (hovered_pop_idx == -1 || hovered_pop_idx == k) {
                                        color = plot_highlight(color);
                                        fill_alpha = 1.25f;
                                    }
                                    if (hovered_pop_idx == k) {
                                        weight *= 2.0f;
                                    }
                                }

                                HistogramGetterPayload payload = { &v, k, draw_u0[j] };
                                // Around a period from where it is cut, bars without the one which closes a curve: it would
                                // stand outside the period, beside the others
                                const bool rotated = pviews[j] && !axis_view;
                                const int count = draw_count[j] - (rotated && s.plot_type == PlotType_Bars ? 1 : 0);
                                switch (s.plot_type) {
                                case PlotType_Area:
                                    ImPlot::SetNextFillStyle(color, fill_alpha);
                                    ImPlot::PlotShadedG(v.plot_id, histogram_getter_zero, &payload, histogram_getter, &payload, count);
                                    break;
                                case PlotType_Bars:
                                    ImPlot::SetNextFillStyle(color, fill_alpha);
                                    ImPlot::PlotBarsG(v.plot_id, histogram_getter, &payload, count, series_histogram_bin_width(v) * s.bar_width);
                                    break;
                                default:
                                    ImPlot::SetNextLineStyle(color, weight);
                                    ImPlot::PlotLineG(v.plot_id, histogram_getter, &payload, count);
                                    break;
                                }
                            };

                            for (int k = 0; k < population_size; ++k) {
                                if (v.num_periods > 0 ? !v.periods[k].valid : (population_size > 1 && !s.population_mask.test(k))) continue;
                                if (hovered_idx == j && hovered_pop_idx == k) continue;
                                plot(k);
                            }
                            if (hovered_idx == j && hovered_pop_idx != -1 && hovered_pop_idx < population_size) {
                                plot(hovered_pop_idx);
                            }
                        }

                        // The period under the pointer in the timeline, drawn as the series is but dashed, unless the series is
                        // shown over it already
                        if (preview_range && v.script_ident[0] != '\0' && !plot_series_has_period(s, preview_id)) {
                            SeriesHistogramView pv;
                            if (series_resolve_histogram_periods(&pv, data, s.key, s.num_bins, &preview_id, 1, s.smoothing) && pv.num_bins > 0 && pv.periods[0].valid) {
                                const md_float4_t rc = preview_range->color;
                                long long pu0 = 0;
                                int pcount = 0;
                                draw_range(&pu0, &pcount, pv, pviews[j]);
                                if (pviews[j] && !axis_view && s.plot_type == PlotType_Bars) pcount -= 1;
                                plot_histogram_preview(pv, 0, ImVec4(rc.x, rc.y, rc.z, 1.0f), s, pu0, pcount);
                            }
                        }

                        if (ImPlot::BeginDragDropSourceItem(v.plot_id)) {
                            series_set_drag_payload(DISTRIBUTION_SERIES_DND, s.key, i, v.label, s.color);
                            ImPlot::EndDragDropSource();
                        }
                    }

                    // A period pulled out of the timeline, dropped on a legend entry: that series over it too
                    if (ImPlot::BeginDragDropTargetLegend()) {
                        if (const ImGuiPayload* payload = ImGui::AcceptDragDropPayload(TIMELINE_PERIOD_DND)) {
                            MD_ASSERT(payload->DataSize == sizeof(uint32_t));
                            const uint32_t id = *(const uint32_t*)payload->Data;
                            for (int j = 0; j < sp.count; ++j) {
                                if (ImPlot::IsLegendEntryHovered(views[j].plot_id) && views[j].script_ident[0] != '\0') {
                                    plot_series_add_period(sp.series[j], id);
                                }
                            }
                        }
                        ImPlot::EndDragDropTarget();
                    }

                    if (ImPlot::BeginDragDropTargetPlot()) {
                        if (const ImGuiPayload* payload = ImGui::AcceptDragDropPayload(DISTRIBUTION_SERIES_DND)) {
                            MD_ASSERT(payload->DataSize == sizeof(SeriesDragPayload));
                            const SeriesDragPayload* dnd = (const SeriesDragPayload*)(payload->Data);
                            if (dnd->src_subplot >= 0 && dnd->src_subplot < PLOT_MAX_SUBPLOTS) {
                                plot_move_series(data, data->distributions.subplots[dnd->src_subplot], sp, dnd->key);
                            } else {
                                plot_add_series(data, sp, dnd->key);
                            }
                            fit_subplot[i] = true;
                        } else if (const ImGuiPayload* range_payload = ImGui::AcceptDragDropPayload(TIMELINE_PERIOD_DND)) {
                            // A period pulled out of the timeline: every script series here over it too
                            MD_ASSERT(range_payload->DataSize == sizeof(uint32_t));
                            const uint32_t id = *(const uint32_t*)range_payload->Data;
                            for (int j = 0; j < sp.count; ++j) {
                                if (views[j].script_ident[0] != '\0') {
                                    plot_series_add_period(sp.series[j], id);
                                }
                            }
                        } else if (const ImGuiPayload* tl_payload = ImGui::AcceptDragDropPayload(TIMELINE_SERIES_DND)) {
                            // Something plotted over time, dropped here: the distribution of its
                            // values, whichever view of them (a mean, a spread) was dragged
                            MD_ASSERT(tl_payload->DataSize == sizeof(SeriesDragPayload));
                            SeriesKey key = ((const SeriesDragPayload*)tl_payload->Data)->key;
                            key.variant = SeriesVariant_Values;
                            plot_add_series(data, sp, key);
                            fit_subplot[i] = true;
                        }
                        ImPlot::EndDragDropTarget();
                    }

                    if (plot_input_hovered()) {
                        ImPlotPoint plot_pos = ImPlot::GetPlotMousePos();
                        ImVec2 screen_pos = ImPlot::PlotToPixels(plot_pos);
                        ImVec2 p0 = {screen_pos.x, ImPlot::GetPlotPos().y};
                        ImVec2 p1 = {screen_pos.x, ImPlot::GetPlotPos().y + ImPlot::GetPlotSize().y};
                        ImPlot::PushPlotClipRect();
                        ImPlot::GetPlotDrawList()->AddLine(p0, p1, IM_COL32(255, 255, 255, 120));
                        ImPlot::PopPlotClipRect();
                    }

                    // Over everything else
                    ImPlot::DrawInsetAxes();

                    ImPlot::EndPlot();
                }

                if (remove_idx != -1) {
                    plot_remove_series(sp, remove_idx);
                }
            }
            ImPlot::EndSubplots();
        }

        // A series dragged out of a plot and dropped outside any of them is taken out of that plot
        if (ImGui::IsMouseReleased(ImGuiMouseButton_Left)) {
            const ImGuiPayload* payload = ImGui::GetDragDropPayload();
            if (payload && payload->IsDataType(DISTRIBUTION_SERIES_DND) && !ImGui::IsDragDropPayloadBeingAccepted()) {
                const SeriesDragPayload* dnd = (const SeriesDragPayload*)(payload->Data);
                if (dnd && dnd->src_subplot >= 0 && dnd->src_subplot < PLOT_MAX_SUBPLOTS) {
                    PlotSubplot& src = data->distributions.subplots[dnd->src_subplot];
                    plot_remove_series(src, plot_find_series(src, dnd->key));
                }
            }
        }
    }
    ImGui::End();
}

// What the profiler's times were measured at, a line each, for the head of an export (profiler::write_csv)
static void profiler_export_info(md_str_writer_t* sw, const ApplicationState* state) {
    md_str_writer_fmt(sw, "framebuffer: %u x %u\n", (unsigned)state->app.framebuffer.width, (unsigned)state->app.framebuffer.height);
    md_str_writer_fmt(sw, "viewport: %u x %u shown, render scale %.3f, %u x %u rendered\n",
                      (unsigned)state->image.width, (unsigned)state->image.height, state->settings.render_scale,
                      (unsigned)state->gbuffer.width, (unsigned)state->gbuffer.height);
    if (iso_mesh_history.width) {
        md_str_writer_fmt(sw, "isosurface meshes: %d x %d, %llu triangles, ", iso_mesh_history.width,
                          iso_mesh_history.height, (unsigned long long)iso_mesh_history.triangle_count);
        if (state->profiler_keep_isomeshes) {
            md_str_writer_fmt(sw, "drawn every frame, %u frames since the view or the scene changed\n", iso_mesh_history.frame);
        } else {
            md_str_writer_fmt(sw, "%u of %d frames in the mean\n", iso_mesh_history.frame, MD_GL_SURFACES_MAX_FRAMES);
        }
    }
}

// The profiler's times (profiler::write_csv) as a CSV file
static void profiler_export_csv(const ApplicationState* state, md_str_t path) {
    md_file_t file = {};
    if (!md_file_open(&file, path, MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE)) {
        VIAMD_LOG_ERROR("Failed to open '" MD_STR_FMT "' to write the profiler's times", MD_STR_ARG(path));
        return;
    }
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    md_str_writer_t info = md_str_writer_create(md_temp_allocator(temp));
    profiler_export_info(&info, state);

    md_file_writer_t fw = md_file_writer_create(file, NULL, 0);
    profiler::write_csv(&fw.w, md_str_writer_to_cstr(&info));
    const bool ok = md_file_writer_close(&fw);
    md_file_close(&file);
    if (ok) {
        VIAMD_LOG_INFO("Exported the profiler's times to '" MD_STR_FMT "'", MD_STR_ARG(path));
    } else {
        VIAMD_LOG_ERROR("Failed to write the profiler's times to '" MD_STR_FMT "'", MD_STR_ARG(path));
    }
}

// The frame's sections and their times (gfx/profiler.h)
static void draw_profiler_window(ApplicationState* data) {
    ImGui::SetNextWindowSize(ImVec2(ImGui::GetFontSize() * 36.0f, ImGui::GetFontSize() * 32.0f), ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Profiler", &data->show_profiler_window)) {
        ImGui::PushTextWrapPos(0.0f);
        ImGui::TextDisabled("Per frame, averaged over 30 frames. GPU: the work a section issued; CPU: from its start to its "
                            "end. The wait for vsync is outside the frame.");
        const int made = (int)md_popcnt64(data->render.history);
        ImGui::TextDisabled("The scene was made in %d of the last 64 frames%s.", made,
                            data->settings.lazy_rendering ? "; shown again as it was in the others" : " (lazy rendering is off)");
        ImGui::PopTextWrapPos();

        // The table as it is shown, with what it was measured at
        ImGui::BeginDisabled(profiler::frame_cpu_ms() <= 0.0f);
        if (ImGui::Button("Export...")) {
            char path_buf[2048] = {};
            if (application::file_dialog(path_buf, sizeof(path_buf), application::FileDialogFlag_Save, MD_STR_LIT("csv"))) {
                profiler_export_csv(data, md_str_from_cstr(path_buf));
            }
        }
        ImGui::SetItemTooltip("The times as CSV, with the renderer and the sizes they were measured at");
        ImGui::SameLine();
        if (ImGui::Button("Copy")) {
            md_temp_scope_t temp = md_temp_begin();
            md_str_writer_t info = md_str_writer_create(md_temp_allocator(temp));
            profiler_export_info(&info, data);
            md_str_writer_t csv = md_str_writer_create(md_temp_allocator(temp));
            profiler::write_csv(&csv.w, md_str_writer_to_cstr(&info));
            ImGui::SetClipboardText(md_str_writer_to_cstr(&csv));
            md_temp_end(temp);
        }
        ImGui::SetItemTooltip("The same, to the clipboard");
        ImGui::EndDisabled();
        ImGui::SameLine();
        ImGui::Checkbox("Isosurface meshes every frame", &data->profiler_keep_isomeshes);
        ImGui::SetItemTooltip("Their passes run every frame, also once the image has settled: times to compare with the "
                              "view kept still");

        profiler::draw_table();
    }
    ImGui::End();
}

static void draw_debug_window(ApplicationState* data) {
    MD_ASSERT(data);

    ImGui::SetNextWindowSize(ImVec2(400, 400), ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Debug", &data->show_debug_window)) {       
        task_system::ActivityInfo activities[64];
        const size_t num_activities = task_system::activity_list(activities, MD_COUNTOF(activities));
        if (num_activities > 0) {
            ImGui::Text("Running Jobs:");
            for (size_t i = 0; i < num_activities; ++i) {
                ImGui::Text("[%i]: %s", (int)i, activities[i].label);
            }
        }

        ImGuiID active = ImGui::GetActiveID();
        ImGuiID hover  = ImGui::GetHoveredID();
        ImGui::Text("Active ID: %u, Hover ID: %u", active, hover);

        ImGui::Text("Mouse Pos: (%.3f, %.3f)", ImGui::GetMousePos().x, ImGui::GetMousePos().y);
        ImGui::Text("Camera Position: (%g, %g, %g)", data->view.camera.position.x, data->view.camera.position.y, data->view.camera.position.z);
        ImGui::Text("Camera Orientation: (%g, %g, %g, %g)", data->view.camera.orientation.x, data->view.camera.orientation.y, data->view.camera.orientation.z, data->view.camera.orientation.w);

        md_float4x4_t P = data->view.param.matrix.curr.proj;
        ImGui::Text("proj_matrix:");
        ImGui::Text("[%g %g %g %g]", P.col[0].x, P.col[0].y, P.col[0].z, P.col[0].w);
        ImGui::Text("[%g %g %g %g]", P.col[1].x, P.col[1].y, P.col[1].z, P.col[1].w);
        ImGui::Text("[%g %g %g %g]", P.col[2].x, P.col[2].y, P.col[2].z, P.col[2].w);
        ImGui::Text("[%g %g %g %g]", P.col[3].x, P.col[3].y, P.col[3].z, P.col[3].w);
    }
    ImGui::End();
}

// Opens the script reference at topic (a procedure name, alias or heading anchor). Anything else is searched for,
// and an empty topic puts the focus in the search box (which always takes the focus). Without take_focus the keyboard
// focus stays where it is, so lookups from the script editor keep its caret.
static void open_script_reference(ApplicationState* state, md_str_t topic, bool take_focus) {
    MD_ASSERT(state);
    script_reference::set_language(state->script.language);     // the reference of what the script is written in
    if (md_str_empty(topic)) {
        script_reference::focus_search();
        take_focus = true;
    } else if (!script_reference::show(topic)) {
        script_reference::search(topic);
    }
    state->show_script_reference_window = true;
    script_reference::reveal(take_focus);
}

static void draw_script_reference_window(ApplicationState* state) {
    MD_ASSERT(state);
    script_reference::set_language(state->script.language);
    const script_reference::Action action = script_reference::draw_window(&state->show_script_reference_window);
    if (!md_str_empty(action.insert_code)) {
        // Examples go in as whole lines at the cursor of the script editor
        script_editor::insert_lines_at_cursor(state->editor, action.insert_code);
        state->show_script_window = true;
    }
}

// What a payload dragged over the script editor is written as in the script, false if it does not go there. An attribute
// of the system dragged as a series (from the Attributes or System window, a plot's legend, ...) goes in as the
// expression that reads it, attr("edr/potential"), text for the script as it is.
static bool script_drop_text(char* buf, size_t cap, const ApplicationState* state, const ImGuiPayload* payload) {
    MD_ASSERT(buf && cap > 0);
    MD_ASSERT(state);
    MD_ASSERT(payload);
    buf[0] = '\0';

    if (payload->IsDataType(SCRIPT_TEXT_DND)) {
        if (!payload->Data || payload->DataSize <= 0) return false;
        const size_t len = strnlen((const char*)payload->Data, (size_t)payload->DataSize);
        if (len == 0 || len >= cap) return false;
        memcpy(buf, payload->Data, len);
        buf[len] = '\0';
        return true;
    }

    if ((payload->IsDataType(TIMELINE_SERIES_DND) || payload->IsDataType(DISTRIBUTION_SERIES_DND)) && payload->DataSize == (int)sizeof(SeriesDragPayload)) {
        // The values themselves: a summary of them (mean, extent) is not what attr() reads
        const SeriesKey& key = ((const SeriesDragPayload*)payload->Data)->key;
        if (key.source != SeriesSource_System || key.variant != SeriesVariant_Values) return false;
        const md_str_t path = md_str_from_cstr(key.path);
        const md_attributes_t* table = series_table(state, SeriesSource_System, path);
        const md_attribute_t* attr = table ? md_attributes_find(table, path) : nullptr;
        return attr && script_editor::attr_expression(buf, cap, state->script.language, table, attr);
    }

    return false;
}

// A value's numbers drawn small beside its text in the editor's hover (script::value_plot): a population binned, each
// column of it overlaid, a distribution over its bins, a matrix as a heatmap. Nothing in it reacts to the pointer,
// which the tooltip follows.
static void draw_value_plot(const script::ValuePlot& p) {
    const float em = ImGui::GetFontSize();
    const ImPlotFlags flags = ImPlotFlags_NoInputs | ImPlotFlags_NoMenus | ImPlotFlags_NoBoxSelect | ImPlotFlags_NoMouseText | ImPlotFlags_NoFrame;
    const size_t n = (size_t)(p.ndim > 0 ? p.dims[0] : 1) * (p.ndim > 1 ? p.dims[1] : 1);
    if (!p.data || n == 0) return;

    if (p.kind == script::PlotKind::Heatmap) {
        if (p.ndim != 2) return;
        // At most 128 cells a side: blocks of cells as one, a truth where any of them is, a number their mean
        const uint32_t rows = p.dims[0], cols = p.dims[1];
        const uint32_t br = (rows + 127) / 128, bc = (cols + 127) / 128;
        const int nr = (int)((rows + br - 1) / br), nc = (int)((cols + bc - 1) / bc);
        ImVector<float> cells;
        cells.resize(nr * nc);
        double lo = INFINITY, hi = -INFINITY;
        for (int r = 0; r < nr; ++r) {
            for (int c = 0; c < nc; ++c) {
                double sum = 0.0, top = -INFINITY;
                int count = 0;
                for (uint32_t i = r * br; i < MD_MIN((r + 1) * br, rows); ++i) {
                    for (uint32_t j = c * bc; j < MD_MIN((c + 1) * bc, cols); ++j) {
                        const double x = p.data[(size_t)i * cols + j];
                        if (isnan(x)) continue;
                        sum += x;
                        top = MD_MAX(top, x);
                        ++count;
                    }
                }
                const double v = count == 0 ? NAN : p.truth ? top : sum / count;
                cells[r * nc + c] = (float)v;
                if (!isnan(v)) { lo = MD_MIN(lo, v); hi = MD_MAX(hi, v); }
            }
        }
        if (p.truth) { lo = 0.0; hi = 1.0; }
        if (!(hi >= lo)) return;
        if (hi == lo) hi = lo + 1.0;
        // Missing cells as the least
        for (int i = 0; i < cells.Size; ++i) if (isnan(cells[i])) cells[i] = (float)lo;
        const float w = 14.0f * em;
        const float h = MD_CLAMP(w * (float)rows / (float)cols, 4.0f * em, 20.0f * em);
        ImPlot::PushColormap(ImPlotColormap_Viridis);
        if (ImPlot::BeginPlot("##value_heatmap", ImVec2(w, h), flags | ImPlotFlags_NoLegend | ImPlotFlags_NoTitle)) {
            ImPlot::SetupAxes(nullptr, nullptr, ImPlotAxisFlags_NoDecorations, ImPlotAxisFlags_NoDecorations);
            ImPlot::PlotHeatmap("##cells", cells.Data, nr, nc, lo, hi, nullptr, ImPlotPoint(0, 0), ImPlotPoint(1, 1));
            ImPlot::EndPlot();
        }
        ImPlot::PopColormap();
        auto label = [&](int d, uint32_t i) { return p.labels[d] ? p.labels[d][i] : md_str_t{}; };
        if (p.labels[0] && p.labels[1]) {
            ImGui::TextDisabled("Rows " MD_STR_FMT " to " MD_STR_FMT ", columns " MD_STR_FMT " to " MD_STR_FMT,
                MD_STR_ARG(label(0, 0)), MD_STR_ARG(label(0, rows - 1)), MD_STR_ARG(label(1, 0)), MD_STR_ARG(label(1, cols - 1)));
        } else {
            ImGui::TextDisabled("%u rows, %u columns", rows, cols);
        }
        if (!p.truth) {
            char unit[64] = "";
            const double f = display_units::factor_print(unit, sizeof(unit), p.unit);
            ImGui::TextDisabled("From %.4g to %.4g %s", lo * f, hi * f, unit);
        }
        return;
    }

    // The series: a histogram's columns, the rows of bins; of one dimension, one
    const bool hist = p.kind == script::PlotKind::Histogram;
    if (!hist && (p.kind != script::PlotKind::Bins || !p.has_range)) return;
    const uint32_t num_series = p.ndim == 2 ? (hist ? p.dims[1] : p.dims[0]) : 1;
    const uint32_t len = p.ndim == 2 ? (hist ? p.dims[0] : p.dims[1]) : p.dims[0];
    auto at = [&](uint32_t s, uint32_t i) { return p.ndim != 2 ? p.data[i] : hist ? p.data[(size_t)i * p.dims[1] + s] : p.data[(size_t)s * p.dims[1] + i]; };
    char unit[64] = "";
    const double f = display_units::factor_print(unit, sizeof(unit), hist ? p.unit : p.range_unit);

    double lo, hi;
    int bins;
    if (hist) {
        size_t num_finite = 0;
        lo = INFINITY;
        hi = -INFINITY;
        for (uint32_t s = 0; s < num_series; ++s) {
            for (uint32_t i = 0; i < len; ++i) {
                const double x = at(s, i);
                if (isnan(x)) continue;
                lo = MD_MIN(lo, x);
                hi = MD_MAX(hi, x);
                ++num_finite;
            }
        }
        if (num_finite == 0) return;
        const double per_series = (double)num_finite / num_series;
        if (p.has_period && p.period[1] > p.period[0]) {
            // Over the circle, in bins of whole parts of it: of 360°, 30°, 10° or 5°
            lo = p.period[0];
            hi = p.period[1];
            bins = per_series < 50 ? 12 : per_series < 500 ? 36 : 72;
        } else {
            if (hi == lo) { lo -= 0.5; hi += 0.5; }
            bins = MD_CLAMP((int)ceil(2.0 * sqrt(per_series)), 8, 60);
        }
    } else {
        lo = p.range[0];
        hi = p.range[1];
        bins = (int)len;
    }
    if (!(hi > lo) || bins <= 0) return;

    // Edges, one more than the bins, the last bin's height repeated at the last edge to close it
    ImVector<double> xs, ys;
    xs.resize(bins + 1);
    ys.resize((bins + 1) * (int)num_series);
    for (int b = 0; b <= bins; ++b) xs[b] = (lo + (hi - lo) * b / bins) * f;
    double top = 0.0;
    for (uint32_t s = 0; s < num_series; ++s) {
        double* y = ys.Data + (size_t)s * (bins + 1);
        for (int b = 0; b <= bins; ++b) y[b] = 0.0;
        if (hist) {
            const double width = hi - lo;
            for (uint32_t i = 0; i < len; ++i) {
                const double x = at(s, i);
                if (isnan(x)) continue;
                double t = x - lo;
                if (p.has_period) { t = fmod(t, width); if (t < 0) t += width; }
                y[MD_CLAMP((int)(t / width * bins), 0, bins - 1)] += 1.0;
            }
        } else {
            for (int b = 0; b < bins; ++b) { const double v = at(s, (uint32_t)b); y[b] = isnan(v) ? 0.0 : v; }
        }
        y[bins] = y[bins - 1];
        for (int b = 0; b < bins; ++b) top = MD_MAX(top, y[b]);
    }

    const bool legend = hist && p.ndim == 2 && num_series > 1 && p.labels[1];
    if (ImPlot::BeginPlot("##value_plot", ImVec2(20.0f * em, 8.0f * em), flags | ImPlotFlags_NoTitle | (legend ? 0 : ImPlotFlags_NoLegend))) {
        ImPlot::SetupAxes(unit[0] ? unit : nullptr, nullptr, 0, ImPlotAxisFlags_NoTickLabels);
        ImPlot::SetupAxisLimits(ImAxis_X1, xs[0], xs[bins], ImPlotCond_Always);
        ImPlot::SetupAxisLimits(ImAxis_Y1, 0.0, top > 0.0 ? top * 1.08 : 1.0, ImPlotCond_Always);
        if (legend) ImPlot::SetupLegend(ImPlotLocation_NorthEast);
        for (uint32_t s = 0; s < num_series; ++s) {
            char name[64];
            const md_str_t lbl = legend ? p.labels[1][s] : md_str_t{};
            if (lbl.len) snprintf(name, sizeof(name), MD_STR_FMT "##%u", MD_STR_ARG(lbl), s);
            else snprintf(name, sizeof(name), "##series%u", s);
            ImPlot::SetNextFillStyle(IMPLOT_AUTO_COL, 0.25f);
            ImPlot::PlotStairs(name, xs.Data, ys.Data + (size_t)s * (bins + 1), bins + 1, ImPlotStairsFlags_Shaded);
        }
        ImPlot::EndPlot();
    }
}

static void draw_script_editor_window(ApplicationState* state) {
    MD_ASSERT(state);

    ImGui::SetNextWindowSize({300,200}, ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Script Editor", &state->show_script_window, ImGuiWindowFlags_HorizontalScrollbar | ImGuiWindowFlags_MenuBar | ImGuiWindowFlags_NoFocusOnAppearing)) {
        ImGui::SetWindowSize(ImVec2(800, 600), ImGuiCond_FirstUseEver);
        if (ImGui::BeginMenuBar())
        {
            if (ImGui::BeginMenu("File")) {
                char path_buf[1024] = "";
                if (ImGui::MenuItem("Load")) {
                    if (application::file_dialog(path_buf, sizeof(path_buf), application::FileDialogFlag_Open, MD_STR_LIT("txt"))) {
                        md_str_t txt = md_load_textfile(md_str_from_cstr(path_buf), frame_alloc);
                        std::string str(txt.ptr, txt.len);
                        state->editor.SetText(str);
                    }
                }
                if (ImGui::MenuItem("Save")) {
                    auto textToSave = state->editor.GetText();
                    if (application::file_dialog(path_buf, sizeof(path_buf), application::FileDialogFlag_Save, MD_STR_LIT("txt"))) {
                        md_str_t path = md_str_t{path_buf, strnlen(path_buf, sizeof(path_buf))};
                        md_file_t file = {0};
                        if (md_file_open(&file, path, MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE)) {
                            md_file_write(file, textToSave.c_str(), textToSave.length());
                            md_file_close(&file);
                        } else {
                            VIAMD_LOG_ERROR("Failed to open file '%s' for saving script", path_buf);
                        }
                    }
                }
                if (ImGui::MenuItem("Export")) {
                    state->show_property_export_window = true;
                }
                ImGui::EndMenu();
            }
            if (ImGui::BeginMenu("Edit")) {
                bool ro = state->editor.IsReadOnlyEnabled();
                if (ImGui::MenuItem("Read-only mode", nullptr, &ro))
                    state->editor.SetReadOnlyEnabled(ro);
                ImGui::Separator();

                const bool sel = state->editor.AnyCursorHasSelection();
                if (ImGui::MenuItem("Undo", "Ctrl-Z", nullptr, !ro && state->editor.CanUndo()))
                    state->editor.Undo();
                if (ImGui::MenuItem("Redo", "Ctrl-Y", nullptr, !ro && state->editor.CanRedo()))
                    state->editor.Redo();

                ImGui::Separator();

                if (ImGui::MenuItem("Copy", "Ctrl-C", nullptr, sel))
                    state->editor.Copy();
                if (ImGui::MenuItem("Cut", "Ctrl-X", nullptr, !ro && sel))
                    state->editor.Cut();
                if (ImGui::MenuItem("Delete", "Del", nullptr, !ro && sel))
                    state->editor.ReplaceTextInAllCursors("");
                if (ImGui::MenuItem("Paste", "Ctrl-V", nullptr, !ro && ImGui::GetClipboardText() != nullptr))
                    state->editor.Paste();

                ImGui::Separator();

                if (ImGui::MenuItem("Select all", "Ctrl-A"))
                    state->editor.SelectAll();
                if (ImGui::MenuItem("Find / Replace", "Ctrl-F"))
                    state->editor.OpenFindReplaceWindow();

                ImGui::EndMenu();
            }
            if (ImGui::BeginMenu("Settings")) {
                if (ImGui::MenuItem("Dark palette"))
                    state->editor.SetPalette(TextEditor::GetDarkPalette());
                if (ImGui::MenuItem("Light palette"))
                    state->editor.SetPalette(TextEditor::GetLightPalette());
                if (ImGui::MenuItem("Retro blue palette"))
                    state->editor.SetPalette(script_editor::retro_blue_palette());
                ImGui::Separator();
                ImGui::ColorEdit4("Point Color",    state->script.point_color.elem);
                ImGui::ColorEdit4("Line Color",     state->script.line_color.elem);
                ImGui::ColorEdit4("Triangle Color", state->script.triangle_color.elem);
                ImGui::ColorEdit4("Text Color",     state->script.text_color.elem);
                ImGui::ColorEdit4("Text Bg Color",  state->script.text_bg_color.elem);
                ImGui::EndMenu();
            }
            if (ImGui::BeginMenu("Help")) {
                if (ImGui::MenuItem("Script reference", "F1")) {
                    open_script_reference(state, {});
                }
                const std::string word = script_editor::word_at_cursor(state->editor);
                char label[128];
                if (word.empty()) snprintf(label, sizeof(label), "Look up word under cursor");
                else snprintf(label, sizeof(label), "Look up '%s'", word.c_str());
                if (ImGui::MenuItem(label, "F1", nullptr, !word.empty())) {
                    open_script_reference(state, {word.data(), word.size()}, false);
                }
                ImGui::EndMenu();
            }
            // Which language the script is in, which is chosen under Settings in the main menu
            {
                const char* lang = state->script.language == script::Language::V2 ? "VIAL (v2)" : "mdscript (v1)";
                // At the right, or after the menus when the window is too narrow for both
                const float right = ImGui::GetWindowContentRegionMax().x - ImGui::CalcTextSize(lang).x;
                ImGui::SetCursorPosX(MD_MAX(ImGui::GetCursorPosX(), right));
                ImGui::TextDisabled("%s", lang);
                ImGui::SetItemTooltip("The script's language: Settings > Script Language switches it, and the script with it");
            }

            ImGui::EndMenuBar();
        }

        // What Evaluate would do. It says so, and does nothing when there is nothing to do.
        const ScriptPlan plan = script_plan(*state, frame_alloc);
        char btn_text[96];
        bool can_eval = false;
        if (!plan.valid) {
            snprintf(btn_text, sizeof(btn_text), "Evaluate###evaluate");
        } else if (plan.running && plan.same) {
            snprintf(btn_text, sizeof(btn_text), "Evaluating, %u frames left###evaluate", plan.num_pending);
        } else if (plan.num_pending > 0) {
            snprintf(btn_text, sizeof(btn_text), "Evaluate %u frames###evaluate", plan.num_pending);
            can_eval = true;
        } else if (plan.changes) {
            snprintf(btn_text, sizeof(btn_text), "Evaluate###evaluate");
            can_eval = true;
        } else {
            snprintf(btn_text, sizeof(btn_text), "Up to date###evaluate");
        }

        // How each property stands, beside the line it is named on
        md_array(ScriptGutterMark) marks = nullptr;
        if (plan.valid) {
            const uint32_t* line_offsets = state->editor_markers.line_offsets;
            const size_t num_lines = md_array_size(line_offsets);
            for (size_t i = 0; i < plan.num_props; ++i) {
                const script::Range range = script::output_range(state->script.ir, plan.names[i]);
                if (range.end <= range.beg || num_lines == 0) continue;
                // The last line which begins at or before it
                size_t lo = 0, hi = num_lines;
                while (hi - lo > 1) {
                    const size_t mid = (lo + hi) / 2;
                    if (line_offsets[mid] <= (uint32_t)range.beg) lo = mid; else hi = mid;
                }
                const script::Plan& p = plan.props[i];
                ScriptGutterMark mark = { (int)lo, p.status, 0.0f, "", "", 0 };
                md_str_copy_to_char_buf(mark.ident, sizeof(mark.ident), plan.names[i]);
                mark.kinds = (uint32_t)script::output_flags(state->script.ir, plan.names[i]);
                const uint32_t needed = p.num_frames + p.num_pending;
                mark.done = p.num_pending == 0 ? 1.0f : needed ? (float)p.num_frames / (float)needed : 0.0f;
                script_plan_describe(mark.text, sizeof(mark.text), plan, i);
                md_array_push(marks, mark, frame_alloc);
            }
        }
        const size_t num_marks = md_array_size(marks);
        state->editor.SetLineDecorator(1, [state, marks, num_marks](TextEditor::Decorator& d) {
            for (size_t i = 0; i < num_marks; ++i) {
                if ((size_t)marks[i].line == d.line) {
                    draw_script_gutter_mark(state, d, marks[i]);
                    break;
                }
            }
        });

        const ImVec2 content_size = ImGui::GetContentRegionAvail();
        const ImVec2 label_size = ImGui::CalcTextSize(btn_text, NULL, true) * ImVec2(1.2, 1.0);
        const ImVec2 btn_size = ImGui::CalcItemSize(ImVec2(0,0), label_size.x + ImGui::GetStyle().FramePadding.x * 2.0f, label_size.y + ImGui::GetStyle().FramePadding.y * 2.0f);
        const ImVec2 text_size(content_size - ImVec2(0, btn_size.y + ImGui::GetStyle().ItemSpacing.y));

        // Shift+Enter evaluates the script. The editor binds it to "insert line above", so claim it before the editor
        // sees it (shortcut routes are resolved from the previous frame, hence the focus from the last draw).
        bool eval = false;
        if (ImGui::Shortcut(KEY_SCRIPT_EVALUATE, ImGuiInputFlags_RouteGlobal | ImGuiInputFlags_RouteOverFocused)) {
            eval = true;
        }

        // While a visualization is hovered, the mouse wheel steps through its elements instead of scrolling
        const script_editor::Marker* prev_hovered = script_editor::markers_hovered(&state->editor_markers);
        ImGuiWindowFlags editor_flags = ImGuiWindowFlags_NoMove | ImGuiWindowFlags_HorizontalScrollbar;
        if (prev_hovered && prev_hovered->type == script_editor::MarkerType_Visualization) {
            editor_flags |= ImGuiWindowFlags_NoScrollWithMouse;
        }

        if (state->editor.Render("TextEditor", text_size, ImGuiChildFlags_None, editor_flags)) {
            state->script.compile_ir = true;
            state->script.time_since_last_change = 0;
        }
        const bool editor_hovered = ImGui::IsItemHovered();
        state->editor_focused = script_editor::has_focus_after_render();

        // Attributes dropped in go where a click would put the cursor, as the expression that reads them
        if (ImGui::BeginDragDropTarget()) {
            const ImGuiPayload* payload = ImGui::GetDragDropPayload();
            char text[512];
            if (payload && script_drop_text(text, sizeof(text), state, payload)) {
                script_editor::accept_drop(state->editor, payload->DataType, md_str_from_cstr(text));
            }
            ImGui::EndDragDropTarget();
        }

        const script_editor::Marker* hovered_marker = script_editor::markers_update(&state->editor_markers, &state->editor, editor_hovered);

        // F1 looks up the identifier under the mouse in the script reference, or else the one at the text cursor.
        // Hovering does not require focus: opening the reference takes the focus, and a second F1 over another
        // identifier would otherwise be ignored until the editor is clicked again.
        if ((editor_hovered || state->editor_focused) && ImGui::IsKeyPressed(ImGuiKey_F1, false)) {
            std::string word;
            if (editor_hovered) {
                word = script_editor::word_at_mouse(state->editor, ImGui::GetMousePos());
            }
            if (word.empty() && state->editor_focused) {
                word = script_editor::word_at_cursor(state->editor);
            }
            open_script_reference(state, {word.data(), word.size()}, false);
        }

        ImGui::SetCursorPosX(ImGui::GetCursorPosX() + content_size.x - btn_size.x);
        ImGui::SetCursorPosY(ImGui::GetCursorPosY() + ImGui::GetStyle().ItemSpacing.y);

        if (!can_eval) ImGui::PushDisabled();
        if (ImGui::Button(btn_text, btn_size)) {
            eval = true;
        }
        if (!can_eval) ImGui::PopDisabled();
        if (plan.valid && ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled | ImGuiHoveredFlags_DelayShort)) {
            ImGui::BeginTooltip();
            char line[160];
            for (size_t i = 0; i < plan.num_props; ++i) {
                script_plan_describe(line, sizeof(line), plan, i);
                ImGui::TextUnformatted(line);
            }
            // What is shown which the script no longer has
            if (state->script.eval_ir && !plan.same) {
                const md_str_t* evaluated = script::output_names(state->script.eval_ir);
                for (size_t j = 0; j < script::num_outputs(state->script.eval_ir); ++j) {
                    bool kept = false;
                    for (size_t i = 0; i < plan.num_props && !kept; ++i) {
                        kept = md_str_eq(plan.names[i], evaluated[j]) || (plan.props[i].status == script::Status::Held && md_str_eq(plan.props[i].from, evaluated[j]));
                    }
                    if (!kept) ImGui::TextDisabled(MD_STR_FMT ": no longer in the script", MD_STR_ARG(evaluated[j]));
                }
            }
            ImGui::EndTooltip();
        }

        if (eval && can_eval) {
            // The script as it was evaluated: what remains of it. Otherwise a new evaluation, which takes over what
            // it can from this one.
            if (plan.same) {
                state->script.evaluate = true;
            } else {
                state->script.eval_init = true;
            }
        }

        if (editor_hovered) {
            md_bitmask_clear(&state->selection.highlight_mask);
        }

        if (hovered_marker) {
            if (hovered_marker->atoms || !script::ref_empty(hovered_marker->vis_ref)) {
                if (hovered_marker->atoms) {
                    // Errors and warnings: the atoms the message is about
                    md_bitmask_assign(&state->selection.highlight_mask, *hovered_marker->atoms);
                }
                else if (hovered_marker->type == script_editor::MarkerType_Visualization) {
                    // Clear hovered property
                    script_set_hovered_property(state, MD_STR_LIT(""));
                    // The markers come from the IR last compiled. One which did not compile is gone, and its
                    // markers resolve in nothing
                    const script::Ref ref = hovered_marker->vis_ref;
                    if (const script::Program* ir = script_ir_of(state, ref)) {
                        md_str_t ref_ident = script::ref_name(ir, ref);
                        int ref_dim  = script::ref_dim(ir, ref);

                        if (ref_dim > 1) {
                            int delta = (int)ImGui::GetIO().MouseWheel;
                            if (ImGui::IsKeyDown(ImGuiMod_Shift)) {
                                delta *= 10;
                            }
                            state->script.sub_idx += delta;
                            state->script.sub_idx = MD_CLAMP(state->script.sub_idx, -1, (int)ref_dim - 1);
                        }

                        script_visualize_ref(state, ref, state->script.sub_idx, 0);
                        script_set_hovered_property(state, ref_ident, state->script.sub_idx);
                    }
                }

                bool lm_click = ImGui::IsMouseClicked(ImGuiMouseButton_Left);
                bool rm_click = ImGui::IsMouseClicked(ImGuiMouseButton_Right);
                if (ImGui::IsKeyDown(ImGuiMod_Shift) && (lm_click || rm_click)) {
                    SelectionOperator op = lm_click ? SelectionOperator::Or : SelectionOperator::AndNot;
                    modify_selection(state, md_bitmask_view(&state->selection.highlight_mask), op);
                }
            }

            // After the visualization is set: the value is computed with it
            if (!md_str_empty(hovered_marker->text)) {
                ImGui::BeginTooltip();
                ImGui::Text(MD_STR_FMT, MD_STR_ARG(hovered_marker->text));
                if (hovered_marker->type == script_editor::MarkerType_Visualization) {
                    const md_str_t value = script_vis_value_text(state);
                    // A value known since the compilation is in the text already, unless it was too long to keep there
                    const bool dynamic = md_str_contains_str(hovered_marker->text, MD_STR_LIT("[d]"));
                    const bool has_value = md_str_contains_char(hovered_marker->text, '\n');
                    if (!md_str_empty(value) && (dynamic || !has_value || state->script.sub_idx != -1)) {
                        ImGui::Separator();
                        if (dynamic) ImGui::TextDisabled("At the frame shown");
                        ImGui::Text(MD_STR_FMT, MD_STR_ARG(value));
                    }
                    if (const script::ValuePlot* plot = script_vis_value_plot(state)) {
                        ImGui::Separator();
                        draw_value_plot(*plot);
                    }
                }
                if (state->script.sub_idx != -1) {
                    ImGui::TextDisabled("Element %i, the mouse wheel steps through them", state->script.sub_idx + 1);
                }
                ImGui::EndTooltip();
            }
        } else {
            state->script.sub_idx = -1;
        }
    }
    ImGui::End();
}

static bool export_cube(const ApplicationState& data, const SeriesVolumeView& volume, md_str_t filename) {
    // @NOTE: First we need to extract some meta data for the cube format, we need the atom indices/bits for any SDF
    // And the origin + extent of the volume in spatial coordinates (Ångström)

    const float* volume_values = volume.data;
    const script::Ref vis_ref = volume.vis_ref;
    if (!volume_values) {
        VIAMD_LOG_ERROR("Export Cube: The property to be exported did not exist");
        return false;
    }

    if (script::ref_empty(vis_ref)) {
        VIAMD_LOG_ERROR("Export Cube: Missing input visualization data");
        return false;
    }

	md_temp_scope_t temp = md_temp_begin_in(frame_alloc);
	MD_DEFER { md_temp_end(temp); };

    const md_system_t& sys = data.mold.sys;
    // Frame 0, with room for its coordinates: an extract fills what has storage and allocates none
    md_system_state_t state = { .alloc = temp.arena };
    md_system_state_init(&state, sys.atom.count);
    if (!extract_frame(&data, 0, &state)) {
        return false;
    }

    bool result = false;
    script::Drawing vis = {};
    script::drawing_init(&vis, temp.arena);
        
    if (script::valid(data.script.eval_ir)) {
        // At frame 0, whose coordinates are written: the structure's pose and its atoms of one frame. (v1 places its
        // reference by the frame shown, as it always has.)
        script::DrawCtx ctx = {
            .prog = data.script.eval_ir,
            .sys = &data.mold.sys,
            .state = volume.placed ? &state : &data.mold.state,
            .eval = data.script.eval,
            .run = md_str_from_cstr(data.mold.run),
        };
        // The structures of the volume exported: of an array, those of its member
        result = script::draw_ref(&vis, vis_ref, (int)volume.member, ctx, script::DRAW_ATOMS | script::DRAW_SDF);
    }

    if (result == true) {
        md_file_t file = { 0 };
        if (!md_file_open(&file, filename, MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE)) {
            VIAMD_LOG_ERROR("Failed to open file '%.*s' in order to write to it.", (int)filename.len, filename.ptr);
            return false;
        }

        // Two comment lines; the first says the bulk density when the script gives one, which comparing reads
        if (volume.placed && volume.bulk > 0.0) {
            md_file_printf(file, "EXPORTED DENSITY VOLUME FROM VIAMD, UNITS IN BOHR, BULK %.9g\n", volume.bulk);
        } else {
            md_file_printf(file, "EXPORTED DENSITY VOLUME FROM VIAMD, UNITS IN BOHR\n");
        }
        md_file_printf(file, "OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z\n");

        if (volume.placed) {
            // v2: its voxels where the script placed them, its data x outermost and z innermost, as the cube format
            // reads it; the first structure of an sdf in the volume's frame, a density in the run's frame has none
            const double to_bohr = 1.0 / 0.529177210903;
            const int vol_dim[3] = {(int)volume.dim[0], (int)volume.dim[1], (int)volume.dim[2]};
            const md_bitset_t* bf = md_array_size(vis.sdf.structures) > 0 ? &vis.sdf.structures[0] : nullptr;
            const int num_atoms = bf ? (int)md_bitset_count(*bf) : 0;
            // A cube's origin is its first point, the centre of voxel [0][0][0]; the script's is that voxel's corner
            md_float3_t first = volume.origin;
            for (int a = 0; a < 3; ++a) first = md_float3_add(first, md_float3_mul1(volume.basis[a], 0.5f));
            md_file_printf(file, "%5i %12.6f %12.6f %12.6f\n", num_atoms, first.x * to_bohr, first.y * to_bohr, first.z * to_bohr);
            for (int a = 0; a < 3; ++a) {
                const md_float3_t b = volume.basis[a];
                md_file_printf(file, "%5i %12.6f %12.6f %12.6f\n", vol_dim[a], b.x * to_bohr, b.y * to_bohr, b.z * to_bohr);
            }
            if (bf) {
                const float scl = (float)to_bohr;
                const md_float4x4_t M = md_float4x4_mul(md_float4x4_scale(scl, scl, scl), vis.sdf.matrices[0]);
                md_bitset_iter_t it = md_bitset_iter(*bf);
                while (md_bitset_iter_next(&it)) {
                    const size_t i = it.idx;
                    const md_float3_t coord = md_float4x4_mul_float3(M, md_state_coord(&state, i), 1.0f);
                    const int anum = md_atom_atomic_number(&sys.atom, i);
                    md_file_printf(file, "%5i %12.6f %12.6f %12.6f %12.6f\n", anum, (float)anum, coord.x, coord.y, coord.z);
                }
            }
            const size_t n = (size_t)vol_dim[0] * vol_dim[1] * vol_dim[2];
            for (size_t i = 0; i < n; ++i) {
                md_file_printf(file, " %12.6E", volume_values[i]);
                const size_t k = i % (size_t)vol_dim[2];   // six to a line, each row of z on lines of its own
                if ((k + 1) % 6 == 0 || k + 1 == (size_t)vol_dim[2]) md_file_printf(file, "\n");
            }
        } else if (md_array_size(vis.sdf.structures) > 0) {
            const float angstrom_to_bohr = (float)(1.0 / 0.529177210903);

            // transformation matrix from world to volume
            md_float4x4_t M = vis.sdf.matrices[0];
            const md_bitset_t* bf = &vis.sdf.structures[0];
            const int num_atoms = (int)md_bitset_count(*bf);
            const int vol_dim[3] = {(int)volume.dim[0], (int)volume.dim[1], (int)volume.dim[2]};
            const float* values = volume_values;
            const double extent = vis.sdf.extent * 2.0 * angstrom_to_bohr;
            const double voxel_ext[3] = {
                (double)extent / (double)vol_dim[0],
                (double)extent / (double)vol_dim[1],
                (double)extent / (double)vol_dim[2],
            };

            const double half_ext = extent * 0.5;

            md_file_printf(file, "%5i %12.6f %12.6f %12.6f\n", -num_atoms, -half_ext, -half_ext, -half_ext);
            md_file_printf(file, "%5i %12.6f %12.6f %12.6f\n", vol_dim[0], voxel_ext[0], 0.0, 0.0);
            md_file_printf(file, "%5i %12.6f %12.6f %12.6f\n", vol_dim[1], 0.0, voxel_ext[1], 0.0);
            md_file_printf(file, "%5i %12.6f %12.6f %12.6f\n", vol_dim[2], 0.0, 0.0, voxel_ext[2]);

            const float scl = angstrom_to_bohr;
            M = md_float4x4_mul(md_float4x4_scale(scl, scl, scl), M);

            md_bitset_iter_t it = md_bitset_iter(*bf);
            while (md_bitset_iter_next(&it)) {
                size_t i = it.idx;
                md_float3_t coord = md_state_coord(&state, i);
                coord = md_float4x4_mul_float3(M, coord, 1.0f);
                int anum     = md_atom_atomic_number(&sys.atom, i);
                float charge = (float)anum;
                md_file_printf(file, "%5i %12.6f %12.6f %12.6f %12.6f\n", anum, charge, coord.x, coord.y, coord.z);
            }

            // This entry somehow relates to the number of densities
            md_file_printf(file, "%5i %5i\n", 1, 1);

            // Write density data
            int count = 0;
            for (int x = 0; x < vol_dim[0]; ++x) {
                for (int y = 0; y < vol_dim[1]; ++y) {
                    for (int z = 0; z < vol_dim[2]; ++z) {
                        int idx = z * vol_dim[0] * vol_dim[1] + y * vol_dim[0] + x;
                        float val = values[idx];
                        md_file_printf(file, " %12.6E", val);
                        if (++count % 6 == 0) md_file_printf(file, "\n");
                    }
                }
            }
        }

        md_file_close(&file);
    } else {
        VIAMD_LOG_ERROR("Failed to visualize volume for export.");
        return false;
    }

    return true;
}

#define APPEND_BUF(buf, len, fmt, ...) (len += snprintf(buf + len, MD_MAX(0, (int)sizeof(buf) - len), fmt, ##__VA_ARGS__) + 1)

static void draw_property_export_window(ApplicationState* data) {
    MD_ASSERT(data);

    struct ExportFormat {
        md_str_t lbl;
        md_str_t ext;
    };

    ExportFormat table_formats[] {
        {MD_STR_INIT("XVG"), MD_STR_INIT("xvg")},
        {MD_STR_INIT("CSV"), MD_STR_INIT("csv")}
    };

    ExportFormat volume_formats[] {
        {MD_STR_INIT("Gaussian Cube"), MD_STR_INIT("cube")},
    };

    enum ExportKind {
        ExportKind_Temporal = 0,
        ExportKind_Distribution,
        ExportKind_Volume,
    };

    if (ImGui::Begin("Property Export", &data->show_property_export_window)) {
        static int kind = ExportKind_Temporal;
        static SeriesKey selected = {};
        static int table_format  = 0;
        static int volume_format = 0;
        static int volume_member = 0;   // of an array of volumes; -1 for each of them, in a file of its own
        static int bins_exp      = 7;   // 128 bins

        if (data->tasks.evaluate.running()) {
            ImGui::Text("The properties are currently being evaluated, please wait...");
            ImGui::End();
            return;
        }

        md_temp_scope_t temp = md_temp_begin_in(frame_alloc);
        MD_DEFER { md_temp_end(temp); };
        md_allocator_i* alloc = md_temp_allocator(temp);

        // What there is to export of the chosen kind: the same series the plots offer
        md_array(SeriesKey) candidates = 0;
        {
            const uint32_t script_kinds =
                kind == ExportKind_Temporal     ? (uint32_t)script::OUTPUT_TEMPORAL :
                kind == ExportKind_Distribution ? (uint32_t)(script::OUTPUT_TEMPORAL | script::OUTPUT_DISTRIBUTION) :
                                                  (uint32_t)script::OUTPUT_VOLUME;
            auto push_script = [&](uint32_t period) {
                series_for_each_script_property(data, SeriesSource_Script, script_kinds, [&](const SeriesKey& over_all) {
                    SeriesKey key = over_all;
                    key.period = period;
                    md_array_push(candidates, key, alloc);
                    const bool temporal = script::output_flags(data->script.eval_ir, series_script_ident(key)) & script::OUTPUT_TEMPORAL;
                    if (kind == ExportKind_Distribution && temporal && script_property_population(data, key) > 1) {
                        SeriesKey agg = key;
                        agg.variant = SeriesVariant_Aggregate;
                        md_array_push(candidates, agg, alloc);
                    }
                });
            };
            // Over each period too, "r (Production)": what is over time is the same over a period
            push_script(0);
            if (kind != ExportKind_Temporal) {
                for (int i = 0; i < data->timeline.periods.count; ++i) {
                    push_script(data->timeline.periods.items[i].id);
                }
            }
            if (kind != ExportKind_Volume) {
                md_str_t groups[64];
                const size_t num_groups = MD_MIN(system_series_groups(groups, MD_COUNTOF(groups), data), MD_COUNTOF(groups));
                for (size_t g = 0; g < num_groups; ++g) {
                    const size_t num = system_series_members(nullptr, 0, data, groups[g]);
                    md_str_t* paths = md_temp_alloc_array(temp, md_str_t, num + 1);
                    system_series_members(paths, num, data, groups[g]);
                    for (size_t i = 0; i < num; ++i) {
                        md_array_push(candidates, series_key(SeriesSource_System, paths[i]), alloc);
                    }
                }
            }
        }

        bool selected_valid = false;
        for (size_t i = 0; i < md_array_size(candidates); ++i) {
            if (series_key_equal(candidates[i], selected)) { selected_valid = true; break; }
        }
        if (!selected_valid) {
            selected = md_array_size(candidates) ? candidates[0] : SeriesKey{};
            selected_valid = md_array_size(candidates) > 0;
        }

        ImGui::PushItemWidth(200);
        ImGui::Combo("Data Type", &kind, "Temporal\0Distribution\0Density Volume\0");
        ImGui::Separator();

        char selected_label[96] = "";
        if (selected_valid) {
            series_label(selected_label, sizeof(selected_label), data, selected);
        }
        if (ImGui::BeginCombo("Property", selected_label)) {
            for (size_t i = 0; i < md_array_size(candidates); ++i) {
                char label[96];
                series_label(label, sizeof(label), data, candidates[i]);
                ImGui::PushID((int)i);
                if (ImGui::Selectable(label, series_key_equal(candidates[i], selected))) {
                    selected = candidates[i];
                }
                if (ImGui::IsItemHovered() && candidates[i].source == SeriesSource_System) {
                    ImGui::SetTooltip("%s", candidates[i].path);
                }
                ImGui::PopID();
            }
            ImGui::EndCombo();
        }
        if (md_array_size(candidates) == 0) {
            ImGui::TextDisabled("Nothing of this kind, evaluate the script or load an energy file");
        }

        if (kind == ExportKind_Distribution) {
            char bins_fmt[32];
            snprintf(bins_fmt, sizeof(bins_fmt), "%d", 1 << bins_exp);
            ImGui::SliderInt("Num Bins", &bins_exp, 5, 10, bins_fmt);
        }

        md_str_t file_extension = {};
        if (kind == ExportKind_Volume) {
            if (ImGui::BeginCombo("File Format", volume_formats[volume_format].lbl.ptr)) {
                for (int i = 0; i < (int)MD_COUNTOF(volume_formats); ++i) {
                    if (ImGui::Selectable(volume_formats[i].lbl.ptr, volume_format == i)) {
                        volume_format = i;
                    }
                }
                ImGui::EndCombo();
            }
            file_extension = volume_formats[volume_format].ext;

            // Of an array of volumes ('sdf(...) in residue(1:n)'), one as the script names it, or each to a file of its
            // own: each volume is about its own reference structures, which go along in the file
            const uint32_t count = selected_valid ? series_volume_count(data, selected) : 0;
            if (count > 1) {
                const md_str_t ident = series_script_ident(selected);
                volume_member = MD_CLAMP(volume_member, -1, (int)count - 1);
                char preview[96];
                if (volume_member < 0) {
                    snprintf(preview, sizeof(preview), "All, one file each");
                } else {
                    snprintf(preview, sizeof(preview), MD_STR_FMT "[%d]", MD_STR_ARG(ident), volume_member + 1);
                }
                if (ImGui::BeginCombo("Volume", preview)) {
                    if (ImGui::Selectable("All, one file each", volume_member < 0)) {
                        volume_member = -1;
                    }
                    if (ImGui::IsItemHovered()) {
                        ImGui::SetTooltip("'name.cube' is written as 'name_1.cube' to 'name_%u.cube'", count);
                    }
                    for (uint32_t m = 0; m < count; ++m) {
                        char item[96];
                        snprintf(item, sizeof(item), MD_STR_FMT "[%u]", MD_STR_ARG(ident), m + 1);
                        if (ImGui::Selectable(item, volume_member == (int)m)) {
                            volume_member = (int)m;
                        }
                        if (ImGui::IsItemHovered()) {
                            script_visualize_ref(data, script::output_ref(data->script.eval_ir, ident), (int)m, script::DRAW_DEFAULT);
                        }
                    }
                    ImGui::EndCombo();
                }
            }
        } else {
            if (ImGui::BeginCombo("File Format", table_formats[table_format].lbl.ptr)) {
                for (int i = 0; i < (int)MD_COUNTOF(table_formats); ++i) {
                    if (ImGui::Selectable(table_formats[i].lbl.ptr, table_format == i)) {
                        table_format = i;
                    }
                }
                ImGui::EndCombo();
            }
            file_extension = table_formats[table_format].ext;
        }

        if (!selected_valid) ImGui::PushDisabled();
        const bool export_clicked = ImGui::Button("Export");
        if (!selected_valid) ImGui::PopDisabled();
        ImGui::PopItemWidth();

        char path_buf[1024];
        if (export_clicked && application::file_dialog(path_buf, sizeof(path_buf), application::FileDialogFlag_Save, file_extension)) {
            const md_str_t path = {path_buf, strnlen(path_buf, sizeof(path_buf))};
            char label[96];
            series_label(label, sizeof(label), data, selected);

            if (kind == ExportKind_Volume) {
                // One volume, or of an array each to a file of its own: 'name.cube' as 'name_1.cube', 'name_2.cube', ...
                const uint32_t count = series_volume_count(data, selected);
                const bool each = count > 1 && volume_member < 0;
                const uint32_t beg = each ? 0 : (uint32_t)MD_MAX(volume_member, 0);
                const uint32_t end = each ? count : beg + 1;
                const md_str_t path_ext = md_path_ext(path);
                md_str_t stem = path;
                md_str_t ext  = file_extension;
                if (each && !md_str_empty(path_ext)) {
                    stem = md_path_without_ext(path);
                    ext  = path_ext;
                }
                for (uint32_t m = beg; m < end; ++m) {
                    SeriesVolumeView view;
                    const md_str_t file = each ? md_alloc_printf(alloc, MD_STR_FMT "_%u." MD_STR_FMT, MD_STR_ARG(stem), m + 1, MD_STR_ARG(ext)) : path;
                    if (!series_resolve_volume(&view, data, selected, m)) {
                        VIAMD_LOG_ERROR("'%s' has no volume to export", label);
                        break;
                    }
                    if (!md_str_eq(file_extension, MD_STR_LIT("cube")) || !export_cube(*data, view, file)) {
                        break;
                    }
                    VIAMD_LOG_SUCCESS("Successfully exported property '%s' to '" MD_STR_FMT "'", view.label, MD_STR_ARG(file));
                }
            } else {
                // Columns in the units the plots show them in, so a column and its axis label agree
                md_array(const float*) column_data   = 0;
                md_array(md_str_t)        column_labels = 0;
                md_array(md_str_t)        legends       = 0;
                md_str_t x_label = {};
                md_str_t y_label = md_str_from_cstr(label);
                size_t num_rows = 0;
                bool ok = false;

                auto push_columns = [&](int dim, auto value) {
                    for (int k = 0; k < dim; ++k) {
                        float* col = md_temp_alloc_array(temp, float, num_rows);
                        for (size_t r = 0; r < num_rows; ++r) {
                            col[r] = value(r, k);
                        }
                        md_array_push(column_data, col, alloc);
                        if (dim > 1) {
                            const md_str_t member = series_member_label(data, selected, k);
                            const md_str_t legend = md_str_empty(member) ? md_alloc_printf(alloc, "%s[%i]", label, k + 1)
                                                                   : md_alloc_printf(alloc, "%s[%i] " MD_STR_FMT, label, k + 1, MD_STR_ARG(member));
                            md_array_push(legends, legend, alloc);
                            md_array_push(column_labels, legend, alloc);
                        } else {
                            md_array_push(column_labels, y_label, alloc);
                        }
                    }
                };

                if (kind == ExportKind_Temporal) {
                    SeriesTemporalView view;
                    if (series_resolve_temporal(&view, data, selected)) {
                        num_rows = (size_t)view.num_samples;
                        char time_unit_str[32] = "";
                        const double time_scl = display_units::factor_print(time_unit_str, sizeof(time_unit_str), run_time_unit(data));
                        x_label = time_unit_str[0] == '\0' ? MD_STR_LIT("Frame") : md_alloc_printf(alloc, "Time (%s)", time_unit_str);
                        if (view.unit_str[0]) y_label = md_alloc_printf(alloc, "%s (%s)", label, view.unit_str);

                        // The columns written are float (md_csv, md_xvg)
                        float* x = md_temp_alloc_array(temp, float, num_rows);
                        for (size_t r = 0; r < num_rows; ++r) {
                            x[r] = (float)(view.x[r] * time_scl);
                        }
                        md_array_push(column_data, x, alloc);
                        md_array_push(column_labels, x_label, alloc);
                        push_columns(view.dim, [&](size_t r, int k) { return (float)series_temporal_point(view, (int)r, k).y; });
                        ok = true;
                    }
                } else {
                    SeriesHistogramView view;
                    if (series_resolve_histogram(&view, data, selected, 1 << bins_exp)) {
                        num_rows = (size_t)view.num_bins;
                        x_label = md_alloc_str(alloc, md_str_from_cstr(view.x_unit_str));
                        if (view.y_unit_str[0]) y_label = md_alloc_printf(alloc, "%s (%s)", label, view.y_unit_str);

                        // The centre of each bin, where the plot draws it
                        float* x = md_temp_alloc_array(temp, float, num_rows);
                        for (size_t r = 0; r < num_rows; ++r) {
                            x[r] = (float)series_histogram_point(view, (int)r, 0).x;
                        }
                        md_array_push(column_data, x, alloc);
                        md_array_push(column_labels, x_label, alloc);
                        push_columns(view.dim, [&](size_t r, int k) { return (float)series_histogram_point(view, (int)r, k).y; });
                        ok = true;
                    }
                }

                if (!ok) {
                    VIAMD_LOG_ERROR("'%s' has nothing to export right now", label);
                } else {
                    md_str_t out_str = {};
                    if (md_str_eq(file_extension, MD_STR_LIT("xvg"))) {
                        md_str_t header = md_xvg_format_header(md_str_from_cstr(label), x_label, y_label, md_array_size(legends), legends, alloc);
                        out_str = md_xvg_format(header, md_array_size(column_data), num_rows, column_data, alloc);
                    } else if (md_str_eq(file_extension, MD_STR_LIT("csv"))) {
                        out_str = md_csv_write_to_str(column_data, column_labels, md_array_size(column_data), num_rows, alloc);
                    }
                    md_file_t file = {0};
                    if (!md_str_empty(out_str) && md_file_open(&file, path, MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE)) {
                        md_file_write(file, out_str.ptr, out_str.len);
                        md_file_close(&file);
                        VIAMD_LOG_SUCCESS("Successfully exported property '%s' to '" MD_STR_FMT "'", label, MD_STR_ARG(path));
                    } else {
                        VIAMD_LOG_ERROR("Failed to write '" MD_STR_FMT "'", MD_STR_ARG(path));
                    }
                }
            }
        }
    }
    ImGui::End();
}

md_array(int) extract_bitfield_indices(const md_bitset_t* bf, md_allocator_i* alloc) {
    size_t count = md_bitset_count(*bf);
    md_array(int) indices = md_array_create(int, count, alloc);
    md_bitset_iter_extract_indices(indices, count, md_bitset_iter(*bf));
    return indices;
}

static void xyz_write_frame(md_file_t file, const int* atomic_nr, const md_system_state_t* state, const int32_t* atom_indices, size_t num_atoms) {
    md_file_printf(file, "%zu\n", num_atoms);
    md_file_printf(file, "XYZ format exported from VIAMD\n");
    for (size_t i = 0; i < num_atoms; ++i) {
        int idx = atom_indices ? atom_indices[i] : (int)i;
        md_file_printf(file, "%-2d %12.6f %12.6f %12.6f\n", atomic_nr[idx], state->xyz[idx].x, state->xyz[idx].y, state->xyz[idx].z);
    }
}

void draw_structure_export_window(ApplicationState* data) {
    MD_ASSERT(data);

    if (ImGui::Begin("Structure Export", &data->structure_export.show_window)) {
        md_temp_scope_t temp = md_temp_begin_in(frame_alloc);
        MD_DEFER { md_temp_end(temp); };

        const md_system_t* sys = &data->mold.sys;
        const md_system_state_t* state = &data->mold.state;
        const bool traj = run_num_frames(data) > 0;
        auto& struct_exp = data->structure_export;

        static const char* atom_mask_options[] = {
            "Active Selection",
            "Visible Atoms",
            "Query",
            "All Atoms",
        };

        static const char* frame_mask_options[] = {
            "All Frames",
            "Current Frame",
        };

        static const char* file_formats[] = {
            "xyz",
            "pdb"
        };

        //ImGui::PushItemWidth(200);

        struct_exp.selected_atom_filter = MD_CLAMP(struct_exp.selected_atom_filter, 0, (int)MD_COUNTOF(atom_mask_options) - 1);
        ImGui::Combo("Atoms to Export", &struct_exp.selected_atom_filter, atom_mask_options, (int)MD_COUNTOF(atom_mask_options));

        if (struct_exp.selected_atom_filter == 2) { // Query
            auto& query = struct_exp.query;
            query.requires_evaluation |= filter_input("Query", &query.filter, data->script.language, filter_context(data));
            bool preview = ImGui::IsItemFocused() || ImGui::IsItemHovered();

            if (query.requires_evaluation) {
                filter_evaluate(&query.filter, &query.mask, data->script.language, filter_context(data), persistent_alloc);
                query.requires_evaluation = false;
            }

            if (ImGui::IsWindowHovered()) {
                // Clear highlight mask
                md_bitmask_clear(&data->selection.highlight_mask);
            }

            if (query.filter.result.success && preview) {
                md_bitmask_assign(&data->selection.highlight_mask, query.mask);
            }
        }

        // Every frame, the current one, or those of a timeline period
        const TimelinePeriod* traj_period = timeline_periods_find(&data->timeline.periods, struct_exp.selected_traj_period);
        struct_exp.selected_traj_filter = MD_CLAMP(struct_exp.selected_traj_filter, 0, 2);
        if (struct_exp.selected_traj_filter == 2 && !traj_period) struct_exp.selected_traj_filter = 0;
        if (traj) {
            const char* preview = struct_exp.selected_traj_filter == 2 ? traj_period->name : frame_mask_options[struct_exp.selected_traj_filter];
            if (ImGui::BeginCombo("Frames to Export", preview)) {
                for (int i = 0; i < (int)MD_COUNTOF(frame_mask_options); ++i) {
                    if (ImGui::Selectable(frame_mask_options[i], struct_exp.selected_traj_filter == i)) struct_exp.selected_traj_filter = i;
                }
                const TimelinePeriods& rs = data->timeline.periods;
                if (rs.count > 0) ImGui::SeparatorText("Period");
                for (int i = 0; i < rs.count; ++i) {
                    const TimelinePeriod& r = rs.items[i];
                    char label[TIMELINE_PERIOD_NAME_CAP + 16];
                    snprintf(label, sizeof(label), "%s###period%u", r.name, r.id);
                    if (ImGui::Selectable(label, struct_exp.selected_traj_filter == 2 && r.id == struct_exp.selected_traj_period)) {
                        struct_exp.selected_traj_filter = 2;
                        struct_exp.selected_traj_period = r.id;
                    }
                    if (ImGui::IsItemHovered()) timeline_periods_highlight(r.id);
                }
                ImGui::EndCombo();
            }
        }

        struct_exp.selected_file_format = MD_CLAMP(struct_exp.selected_file_format, 0, (int)MD_COUNTOF(file_formats) - 1);
        ImGui::Combo("File Format", &struct_exp.selected_file_format, file_formats, (int)MD_COUNTOF(file_formats));

        //ImGui::PopItemWidth();

        auto extract_atom_indices = [data](int* out_atom_indices, size_t atom_index_cap, const md_system_state_t* state) -> size_t {
            switch (data->structure_export.selected_atom_filter) {
                case 0: { // Active Selection
                    return md_bitset_iter_extract_indices(out_atom_indices, atom_index_cap, md_bitmask_iter(&data->selection.selection_mask));
                } break;
                case 1: { // Visible Atoms
                    return md_bitset_iter_extract_indices(out_atom_indices, atom_index_cap, md_bitmask_iter(&data->representation.visibility_mask));
                } break;
                case 2: { // Query
                    auto& query = data->structure_export.query;
                    if (query.filter.result.is_dynamic) {
                        // What it picks depends on the coordinates: picked again in each frame exported (script::filter
                        // replaces what the mask held, so nothing of the previous frame stays)
                        script::FilterCtx ctx = filter_context(data);
                        ctx.state = state;
                        filter_evaluate(&query.filter, &query.mask, data->script.language, ctx, persistent_alloc);
                    }
                    if (!query.filter.result.success) {
                        VIAMD_LOG_ERROR("Cannot export structure, the query expression is invalid: %s", query.filter.result.error);
                        return 0;
                    } else {
                        return md_bitset_iter_extract_indices(out_atom_indices, atom_index_cap, md_bitset_iter(query.mask));
                    }
                } break;
                case 3: { // All Atoms
                    for (size_t i = 0; i < data->mold.sys.atom.count && i < atom_index_cap; ++i) {
                        out_atom_indices[i] = (int)i;
                    }
                    return data->mold.sys.atom.count;
                } break;
                default: {
                    VIAMD_LOG_ERROR("Invalid atom filter selection.");
                } break;
            }
            return 0;
        };

        if (ImGui::Button("Export")) {
            md_array(int32_t) frame_indices = 0;
            if (traj) {
                switch (struct_exp.selected_traj_filter) {
                case 0: { // All Frames
                    size_t num_frames = run_num_frames(data);
                    for (size_t i = 0; i < num_frames; ++i) {
                        md_array_push(frame_indices, (int32_t)i, frame_alloc);
                    }
                } break;
                case 1: { // Current Frame
                    int32_t current_frame = (int)(data->animation.frame + 0.5); // Round to nearest
                    md_array_push(frame_indices, current_frame, frame_alloc);
                } break;
                case 2: { // A timeline period
                    int beg = 0, end = -1;
                    if (!traj_period || !timeline_period_frames(&beg, &end, *traj_period, data->animation.frame, (int)run_num_frames(data))) {
                        beg = 0;
                        end = -1;
                    }
                    for (int i = beg; i <= end; ++i) {
                        md_array_push(frame_indices, (int32_t)i, frame_alloc);
                    }
                } break;
                default: {
                    VIAMD_LOG_ERROR("Invalid trajectory filter selection.");
                } break;
                }
            }

            char path_buf[1024] = { 0 };
            md_str_t ext = md_str_from_cstr(file_formats[struct_exp.selected_file_format]);
            if (application::file_dialog(path_buf, sizeof(path_buf), application::FileDialogFlag_Save, ext)) {
                md_str_t path = md_str_from_cstrn(path_buf, sizeof(path_buf));
                md_file_t file = {0};
                if (md_file_open(&file, path, MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE)) {
                    // Write header for file format
                    switch (struct_exp.selected_file_format) {
                        case 0: { // XYZ
                            // No header needed
                        } break;
                        case 1: { // PDB
                            md_file_printf(file, "HEADER    EXPORTED FROM VIAMD\n");
                            md_file_printf(file, "REMARK    Exported from VIAMD\n");
                            
                            // Write CRYST1 record with unit cell if available
                            if (traj) {
                                // Coordinates are not needed, only the cell of the first exported
                                // frame, which is delivered on the state.
                                md_system_state_t frame_state = {};
                                int first_frame = md_array_size(frame_indices) > 0 ? frame_indices[0] : 0;
                                if (extract_frame(data, first_frame, &frame_state)) {
                                    if (frame_state.unitcell.flags != 0) {
                                        double a, b, c, alpha, beta, gamma;
                                        md_unitcell_extract_extent_angles(&a, &b, &c, &alpha, &beta, &gamma, &frame_state.unitcell);
                                        md_file_printf(file, "CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1           1\n", a, b, c, alpha, beta, gamma);
                                    }
                                }
                            } else if (state->unitcell.flags != 0) {
                                double a, b, c, alpha, beta, gamma;
                                md_unitcell_extract_extent_angles(&a, &b, &c, &alpha, &beta, &gamma, &state->unitcell);
                                md_file_printf(file, "CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1           1\n", a, b, c, alpha, beta, gamma);
                            }
                        } break;
                        default: {
                            VIAMD_LOG_ERROR("Unsupported export format: '" MD_STR_FMT "'", MD_STR_ARG(ext));
                        } break;
                    }

                    // Write body
                    md_array(int32_t) atom_indices = 0;
                    md_array_ensure(atom_indices, sys->atom.count, frame_alloc);

                    md_array(int) atomic_numbers = md_array_create(int, sys->atom.count, frame_alloc);
                    for (size_t i = 0; i < sys->atom.count; ++i) {
                        atomic_numbers[i] = md_atom_atomic_number(&sys->atom, i);
                    }

                    size_t num_frames = md_array_size(frame_indices);
                    if (num_frames > 0) {
						md_system_state_t frame_state = { .alloc = frame_alloc };
                        md_system_state_init(&frame_state, sys->atom.count);

                        // Many frames: one context for all of them, so the run's files stay open.
                        const md_str_t paths[] = { MD_STR_INIT("atom/position"), MD_STR_INIT("unitcell") };
                        md_system_extract_t* ex = md_system_extract_begin(sys, md_str_from_cstr(data->mold.run), paths, MD_COUNTOF(paths), md_get_heap_allocator());
                        MD_DEFER { md_system_extract_end(ex); };

                        for (size_t f = 0; f < num_frames; ++f) {
                            int frame_idx = frame_indices[f];
                            if (!ex || !md_system_extract_frame(ex, frame_idx, &frame_state)) {
                                VIAMD_LOG_ERROR("Failed to load frame %d from trajectory for structure export.", frame_idx);
                                continue;
                            }

                            size_t num_atoms = extract_atom_indices(atom_indices, md_array_capacity(atom_indices), &frame_state);
                            
                            if (struct_exp.selected_file_format == 0) { // XYZ
                                xyz_write_frame(file, atomic_numbers, &frame_state, atom_indices, num_atoms);
                            } else if (struct_exp.selected_file_format == 1) { // PDB
                                int model_num = (num_frames > 1) ? (int)(f + 1) : 0;
                                md_pdb_system_write_state_to_file(file, sys, &frame_state, atom_indices, num_atoms, model_num);
                            }
                        }
                    }
                    else {
                        // Single frame from system
                        size_t num_atoms = extract_atom_indices(atom_indices, md_array_capacity(atom_indices), &data->mold.state);
                        
                        if (struct_exp.selected_file_format == 0) { // XYZ
                            xyz_write_frame(file, atomic_numbers, state, atom_indices, num_atoms);
                        } else if (struct_exp.selected_file_format == 1) { // PDB
                            md_pdb_system_write_state_to_file(file, sys, state, atom_indices, num_atoms, 0);
                        }
                    }

                    VIAMD_LOG_INFO("Successfully exported structure to: '" MD_STR_FMT "'", MD_STR_ARG(path));
                    md_file_close(&file);
                } else {
                    VIAMD_LOG_ERROR("Failed to open file '" MD_STR_FMT "' for writing.", MD_STR_ARG(path));
                }
            }
        }
    }
    ImGui::End();
}

static void update_md_buffers(ApplicationState* data) {
    MD_ASSERT(data);
    const md_system_t& sys = data->mold.sys;
	const md_system_state_t& state = data->mold.state;

    data->render.atoms_moved = false;
    if (sys.atom.count == 0) return;

    if (data->mold.dirty_gpu_buffers) {
        data->mold.gpu_buffers_version += 1;
    }
    if (data->mold.dirty_gpu_buffers & ~MolBit_DirtyFlags) {
        data->mold.gpu_scene_version += 1;
    }

    // The atoms move from where they were in the last frame, or are at rest where they are
    const bool   moved = (data->mold.dirty_gpu_buffers & MolBit_DirtyPosition) && !(data->mold.dirty_gpu_buffers & MolBit_ClearVelocity);
    data->render.atoms_moved = moved;
    data->render.atoms_moving = moved ? data->render.atoms_moving + 1 : 0;

    if (data->mold.dirty_gpu_buffers & (MolBit_DirtyPosition | MolBit_ClearVelocity)) {
        if (state.num_atoms >= sys.atom.count) {
            md_gl_mol_set_xyz(&data->mold.gl_mol, state.xyz, &state.unitcell, moved);
            for (size_t i = 0; i < md_array_size(data->view.assembly_subsets); ++i) {
                md_gl_subset_set_box(&data->view.assembly_subsets[i], state.xyz);
            }
        }
    }

    if (data->mold.dirty_gpu_buffers & MolBit_ResetBackboneHistory) {
        md_gl_spline_reset(&data->mold.gl_mol.backbone);
    }

    if (data->mold.dirty_gpu_buffers & MolBit_DirtyRadius) {
        md_temp_scope_t tmp = md_temp_begin_in(frame_alloc);
        MD_DEFER { md_temp_end(tmp); };

        float* radii = (float*)md_vm_arena_push(frame_alloc, sys.atom.count * sizeof(float));
        md_atom_extract_radii(radii, 0, sys.atom.count, &sys.atom);

        md_gl_points_set_radius(&data->mold.gl_mol.atoms, radii, sys.atom.count);
    }

    if (data->mold.dirty_gpu_buffers & MolBit_DirtyFlags) {
        md_temp_scope_t tmp = md_temp_begin_in(frame_alloc);
        MD_DEFER { md_temp_end(tmp); };

        uint8_t* flags = (uint8_t*)md_vm_arena_push(frame_alloc, sys.atom.count * sizeof(uint8_t));
        md_memset(flags, 0, sys.atom.count * sizeof(uint8_t));

        {
            md_bitset_iter_t it = md_bitmask_iter(&data->selection.highlight_mask);
            while (md_bitset_iter_next(&it)) {
                uint64_t idx = it.idx;
                flags[idx] |= MD_GL_FLAG_HIGHLIGHTED;
            }
        }
        {
            // The colour of the group of the highlight each atom is in: of the last group it is in
            const auto& groups = data->selection.highlight_groups;
            for (size_t g = 0; g < groups.count; ++g) {
                const uint8_t color = (uint8_t)((g % HIGHLIGHT_GROUP_COLORS) << MD_GL_FLAG_GROUP_SHIFT);
                md_bitset_iter_t it = md_bitset_iter(groups.sets[g]);
                while (md_bitset_iter_next(&it)) {
                    if (it.idx < sys.atom.count) flags[it.idx] = (uint8_t)((flags[it.idx] & ~MD_GL_FLAG_GROUP_MASK) | color);
                }
            }
        }
        {
            md_bitset_iter_t it = md_bitmask_iter(&data->selection.selection_mask);
            while (md_bitset_iter_next(&it)) {
                uint64_t idx = it.idx;
                flags[idx] |= MD_GL_FLAG_SELECTED;
            }
        }
        if (!md_bitmask_empty(&data->selection.selection_mask)) {
            for (size_t i = 0; i < sys.atom.count; ++i) {
                if (!(flags[i] & MD_GL_FLAG_SELECTED)) flags[i] |= MD_GL_FLAG_DIMMED;
            }
        }
        md_gl_points_set_flags(&data->mold.gl_mol.atoms, flags, sys.atom.count, persistent_alloc);
    }

    if (data->mold.dirty_gpu_buffers & MolBit_DirtyBonds) {
        // The bonds of the graph, and of the frame shown while tracking them those broken and formed, with the orders they
        // changed (bond_tracking_chem)
        md_gl_mol_set_bonds(&data->mold.gl_mol, &sys, bond_tracking_delta(data), bond_tracking_chem(data));

        // The interactions of the system are drawn dashed by the licorice and ball and stick representations
        for (size_t i = 0; i < md_array_size(data->representation.reps); ++i) {
            representation_set_weak_bonds(data, &data->representation.reps[i]);
        }
    }

    data->mold.dirty_gpu_buffers = 0;
}

void create_screenshot(md_str_t path) {
    md_temp_scope_t tmp = md_temp_begin_in(frame_alloc);
    MD_DEFER { md_temp_end(tmp); };

    int viewport[4] = {};
    int fbo = 0;
    glGetIntegerv(GL_VIEWPORT, viewport);
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &fbo);

    int width  = viewport[2];
    int height = viewport[3];

    size_t bytes = width * height * sizeof(uint32_t);
    uint32_t* rgba = (uint32_t*)md_vm_arena_push(frame_alloc, bytes);
    MD_DEFER { md_vm_arena_pop(frame_alloc, bytes); };

    GLenum read_buffer = fbo ? GL_COLOR_ATTACHMENT0 : GL_BACK;

    glBindFramebuffer(GL_READ_FRAMEBUFFER, fbo);
    glReadBuffer(read_buffer);

    glBindBuffer(GL_PIXEL_PACK_BUFFER, 0);
    glReadPixels(0, 0, width, height, GL_RGBA, GL_UNSIGNED_BYTE, rgba);

    {
        // @NOTE: Swap Rows to flip image with respect to y-axis
        const uint32_t row_byte_size = width * sizeof(uint32_t);
        uint32_t* row_t = (uint32_t*)md_alloc(frame_alloc, row_byte_size);
        MD_DEFER { md_free(frame_alloc, row_t, row_byte_size); };
        for (uint32_t i = 0; i < (uint32_t)height / 2; ++i) {
            uint32_t* row_a = rgba + i * width;
            uint32_t* row_b = rgba + (height - 1 - i) * width;
            if (row_a != row_b) {
                md_memcpy(row_t, row_a, row_byte_size);  // tmp = a;
                md_memcpy(row_a, row_b, row_byte_size);  // a = b;
                md_memcpy(row_b, row_t, row_byte_size);  // b = tmp;
            }
        }
    }

    md_str_t ext = md_path_ext(path);

    bool written = false;
    switch (image_format_from_ext(ext)) {
    case ImageFormat_JPG: {
        const int quality = 95;
        written = image_write_jpg(path, rgba, width, height, quality);
        break;
    }
    case ImageFormat_PNG:
        written = image_write_png(path, rgba, width, height);
        break;
    case ImageFormat_BMP:
        written = image_write_bmp(path, rgba, width, height);
        break;
    default:
        VIAMD_LOG_ERROR("Non supported file-extension '" MD_STR_FMT "' when saving screenshot", MD_STR_ARG(ext));
        return;
    }

    if (!written) {
        VIAMD_LOG_ERROR("Failed to save screenshot to: '" MD_STR_FMT "'", MD_STR_ARG(path));
        return;
    }

    VIAMD_LOG_SUCCESS("Screenshot saved to: '" MD_STR_FMT "'", MD_STR_ARG(path));
}

// In the main view, view_pos and view_size (view.screen_pos): where the user put it (with Alt), kept within the view, so that
// a window docked beside the view does not hide it
static void draw_coordinate_system_widget_window(ViewTransform* target, const ViewTransform& current, md_float2_t view_pos, md_float2_t view_size) {
    const int def_size = 150;
    const int min_size = 100;
    const int max_size = 500;

    ImGui::SetNextWindowSize(ImVec2(def_size, def_size), ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowSizeConstraints(ImVec2(min_size, min_size), ImVec2(max_size, max_size), [](ImGuiSizeCallbackData* data) {
        // Enforce a square aspect ratio
        data->DesiredSize = ImVec2(ImMax(data->DesiredSize.x, data->DesiredSize.y), ImMax(data->DesiredSize.x, data->DesiredSize.y));
    });

    // Scale down backround color to only show a faint outline
    ImGui::PushStyleColor(ImGuiCol_WindowBg, ImGui::GetStyleColorVec4(ImGuiCol_WindowBg) * ImVec4(1.0f, 1.0f ,1.0f ,0.1f));
    MD_DEFER { ImGui::PopStyleColor(); };

    const bool editable = ImGui::IsKeyDown(ImGuiMod_Alt);

    int window_flags = ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoBringToFrontOnFocus;
    if (!editable && view_size.x > 0.0f && view_size.y > 0.0f) {
        if (const ImGuiWindow* last = ImGui::FindWindowByName("Coordinate Widget")) {
            const ImVec2 lo = vec_cast(view_pos);
            const ImVec2 hi = ImMax(lo, vec_cast(view_pos + view_size) - last->Size);
            const ImVec2 pos = ImClamp(last->Pos, lo, hi);
            if (pos.x != last->Pos.x || pos.y != last->Pos.y) ImGui::SetNextWindowPos(pos);
        }
    }
    if (!editable) {
        window_flags |= ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoNavFocus;
    }

    if (ImGui::Begin("Coordinate Widget", nullptr, window_flags)) {
        // Of the 3D view, under every window over it: directly behind the dockspace's host, whose docked windows are
        // drawn with it, and before the view's canvas (CreateDockspace, BeginCanvas: both at the back), which would take
        // the mouse over it. The host lets the mouse through its middle, where the view shows.
        ImGuiWindow* window = ImGui::GetCurrentWindow();
        ImGuiWindow* host = ImGui::FindWindowByName("DockspaceWindow");
        if (host && host != window && ImGui::FindWindowDisplayIndex(window) > ImGui::FindWindowDisplayIndex(host)) {
            ImGui::BringWindowToDisplayBehind(window, host);
        }
        md_quat_t out_orientation = target->orientation;
        if (ImGui::CoordinateSystemWidget(&out_orientation, current.orientation, ImGui::GetContentRegionAvail())) {
            const md_float3_t look_at = camera_get_look_at(*target);
            target->orientation = md_quat_normalize(out_orientation);
            target->position = camera_position_from_look_at(look_at, target->orientation, target->distance);
        }
    }
    ImGui::End();
}

// Input that may change what the main view draws, though not in its key: a click or a drag anywhere (a button, a
// slider), the wheel, a key that is not typed into a text field (which edits a script or a filter, whose results are in
// the key). Hovering is not: what it changes is in the keys, the highlight in the marks'.
static bool input_activity() {
    const ImGuiIO& io = ImGui::GetIO();
    for (int i = 0; i < ImGuiMouseButton_COUNT; ++i) {
        if (io.MouseDown[i] || ImGui::IsMouseReleased(i)) return true;
    }
    if (io.MouseWheel != 0.0f || io.MouseWheelH != 0.0f) return true;
    if (!io.WantTextInput) {
        for (int k = ImGuiKey_NamedKey_BEGIN; k < ImGuiKey_NamedKey_END; ++k) {
            if (ImGui::IsKeyDown((ImGuiKey)k) || ImGui::IsKeyReleased((ImGuiKey)k)) return true;
        }
    }
    return false;
}

static bool drawn_as_volume(const ApplicationState* state, const Representation& rep);

// Volumes are drawn at half the resolution until they, and the view, have been the same for so many frames
static constexpr int VOLUMES_STILL_FRAMES = 2;

// The frames the image takes to settle after a change: the TAA's history to within a percent of the new image (by its
// feedback on a still view) and twice through the jitter, the shadows and the ambient occlusion likewise when they are
// filtered over time, volumes until they are drawn at the full resolution; else the one frame
static uint32_t settle_frames(const ApplicationState* state) {
    uint32_t n = 1;
    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
        if (drawn_as_volume(state, state->representation.reps[i])) n = VOLUMES_STILL_FRAMES + 1;
    }
    if (taa_active(state)) {
        const double feedback = MD_CLAMP((double)state->visuals.temporal_aa.feedback_max, 0.5, 0.99);
        n = (uint32_t)ceil(log(0.01) / log(feedback));
        n = MD_MAX(n, 2 * jitter_count(state));
    }
    if (occlusion_temporal_active(state)) {
        n = MD_MAX(n, OCCLUSION_SETTLE_FRAMES);
    }
    return MD_CLAMP(n, 1u, 2u * JITTER_SEQUENCE_MAX);
}

// What the image of the scene is made from (render_scene), but for the marks, and for what input changes (input_activity):
// while it is the same and the image has settled, the image is shown again rather than made again
static uint64_t scene_key(const ApplicationState* state) {
    uint64_t h = 0;
    const int size[4] = {state->gbuffer.width, state->gbuffer.height, state->image.width, state->image.height};
    h = md_hash64(size, sizeof(size), h);

    // The view
    const Camera& c = state->view.camera;
    const float camera[11] = {c.orientation.x, c.orientation.y, c.orientation.z, c.orientation.w, c.position.x, c.position.y, c.position.z,
                              c.distance, c.near_plane, c.far_plane, c.fov_y};
    h = md_hash64(camera, sizeof(camera), h);
    h = md_hash64(&state->view.mode, sizeof(state->view.mode), h);
    h = md_hash64(&state->mold.unitcell_transform, sizeof(state->mold.unitcell_transform), h);

    // How it looks
    h = md_hash64(&state->visuals, sizeof(state->visuals), h);
    h = md_hash64(&state->settings, sizeof(state->settings), h);

    // What it shows: the representations and the atoms (their visibility, the dimmed by the selection: not the
    // highlighted), the volumes, what the script shows, what the components draw
    h = md_hash64_combine(h, opaque_scene_hash(state));
    h = md_hash64(&state->render.selection_hash, sizeof(state->render.selection_hash), h);
    const uint64_t volumes = volume::data_version_any();
    h = md_hash64(&volumes, sizeof(volumes), h);
    const uint64_t vis = script_vis_shown_key(state);
    h = md_hash64(&vis, sizeof(vis), h);
    const md_float4_t vis_colors[3] = {state->script.point_color, state->script.line_color, state->script.triangle_color};
    h = md_hash64(vis_colors, sizeof(vis_colors), h);
    h = md_hash64(&state->render.version, sizeof(state->render.version), h);

    RenderKey rk = {state, h};
    viamd::event_system_broadcast_event(viamd::EventType_ViamdRenderKey, viamd::EventPayloadType_RenderKey, &rk);
    return rk.key ? rk.key : 1;
}

// Batches as the main view shows them
static md_gl_frame_t main_frame(const ApplicationState* state, const md_array(md_gl_batch_t) batches, bool jittered = true) {
    return {
        .camera      = gl_camera(state->view.param, jittered),
        .saturation  = state->selection.color.saturation,
        .batches     = batches,
        .batch_count = md_array_size(batches),
    };
}

// Into the G-buffer bound
static void draw_batches(const ApplicationState* state, const md_array(md_gl_batch_t) batches) {
    const md_gl_frame_t frame = main_frame(state, batches);
    md_gl_draw(&frame);
}

// What was put into a list for this frame, which is then empty for the next
static void draw_list(ApplicationState* state, md_gl_list_t* list) {
    const size_t count = md_gl_list_batch_count(list);
    md_array(md_gl_batch_t) batches = md_array_create(md_gl_batch_t, count, frame_alloc);
    md_gl_list_batches(batches, count, list);
    draw_batches(state, batches);
    md_gl_list_clear(list);
}

// What the script shows (script::Drawing), over the image
static void draw_script_visualization(ApplicationState* state, const script::Drawing& vis) {
    md_gl_list_t* overlay = &state->gfx.overlay;

    // The script's vertices are drawn as they are
    static_assert(sizeof(script::Vertex) == sizeof(md_gl_vertex_t) && offsetof(script::Vertex, normal) == offsetof(md_gl_vertex_t, normal), "script::Vertex mirrors md_gl_vertex_t");
    constexpr float POINT_RADIUS = 0.1f;    // Å

    md_gl_list_points   (overlay, (const md_gl_vertex_t*)vis.points,    md_array_size(vis.points),    POINT_RADIUS, &state->script.point_color);
    md_gl_list_triangles(overlay, (const md_gl_vertex_t*)vis.triangles, md_array_size(vis.triangles), &state->script.triangle_color);
    md_gl_list_lines    (overlay, (const md_gl_vertex_t*)vis.lines,     md_array_size(vis.lines),     &state->script.line_color);

    const size_t num_matrices = md_array_size(vis.sdf.matrices);
    const size_t num_structures = md_array_size(vis.sdf.structures);
    const size_t num_sdf_items = MD_MIN(MD_MIN(num_matrices, num_structures), 100);

    if (num_matrices != num_structures) {
        VIAMD_LOG_DEBUG("SDF visualization returned mismatched matrix and structure counts (%zu, %zu)", num_matrices, num_structures);
    }
    const uint32_t axis_color[3] = {
        convert_color(md_float4_set(1, 0, 0, 0.7f)),
        convert_color(md_float4_set(0, 1, 0, 0.7f)),
        convert_color(md_float4_set(0, 0, 1, 0.7f)),
    };
    const md_float3_t box_ext = md_float3_set1(vis.sdf.extent);
    for (size_t i = 0; i < num_sdf_items; ++i) {
        const md_float4x4_t model_matrix = md_float4x4_inverse(vis.sdf.matrices[i]);
        md_gl_list_axes(overlay, &model_matrix, vis.sdf.extent * 0.25f, axis_color);
        md_gl_list_box(&state->gfx.world, -box_ext, box_ext, &model_matrix, 0xFFFFFFFF);
    }
}

constexpr int   LENS_VIEWS = 128;
constexpr int   LENS_STILL_FRAMES = 6;      // before it begins
constexpr int   LENS_LIGHT_SAMPLES = 8;     // and samples of the traced light, which gets the others meanwhile
constexpr int   LENS_LIGHT_PART = 64;       // The next view, once there are LENS_VIEWS, is at one in so many samples more
constexpr float LENS_BLUR  = 0.16f;         // About the distance between as many points of a unit disk

// Depth of field as of a camera is of a view that stands still. Else, and until there are enough views, it is that of post-processing
static bool lens_wanted(const ApplicationState* state) {
    return state->visuals.dof.enabled && state->visuals.dof.aperture > 0.0f && state->view.mode == CameraMode::Perspective && !lens.off && !measure_quick();
}

static void lens_free() {
    lens_mean::shutdown();
    raytrace::drop_beside();
    if (lens.gbuffer.fbo) md_gl_gbuffer_free(&lens.gbuffer);
}

static bool lens_settled(const ApplicationState* state) {
    return !lens_wanted(state) || (lens.count >= LENS_VIEWS && !lens.again);
}

// The first ones at once. They all have the noise of the light there is, so that more follow as it gets less, until the light is done:
// about as many each time its samples double, or the last few would make up most of the mean and not be spread evenly over the lens
static bool lens_due(const ApplicationState* state) {
    if (lens.count < LENS_VIEWS) return true;
    if (!state->render.traced) return abs(ray_tracing.traced.samples - lens.samples) >= MD_MAX(1, lens.samples / LENS_LIGHT_PART);
    return lens.again || !state->settings.lazy_rendering;
}

// Evenly spread over the unit disk however many there are (the R2 sequence)
static md_float2_t lens_point(int i) {
    const float r = sqrtf((float)fmod(0.5 + i * 0.7548776662466927, 1.0)), a = (float)(fmod(0.5 + i * 0.5698402909980532, 1.0) * 2.0 * MD_PI);
    return {r * cosf(a), r * sinf(a)};
}

// How the main view is made into an image
static md_gl_post_settings_t main_view_settings(const ApplicationState* state) {
    const auto& v = state->visuals;
    md_gl_post_settings_t s = visuals_post_settings(*state, state->view.param.matrix.curr.view);

    // Kept, and presented after (render())
    s.output = MD_GL_OUTPUT_KEEP;
    if (v.shadows.enabled)  s.flags |= MD_GL_POST_FLAG_SHADOWS;
    if (state->image.matte) s.flags |= MD_GL_POST_FLAG_MATTE;

    if (v.ssao.enabled) {
        s.ao.mode = v.ssao.mode == AmbientOcclusionMode::Quality ? MD_GL_AO_QUALITY : MD_GL_AO_PERFORMANCE;
        // Traced light starts from this and has no strength: what is occluded and what is passed on are in balance as they are found
        s.ao.intensity = v.ray_tracing.enabled ? decltype(v.ssao){}.intensity : v.ssao.intensity;
    }

    if (v.dof.enabled) {
        // Through the lens each frame is one of those averaged. What is far out of focus would show as so many images: each is blurred
        // by as much as they are apart
        s.dof.focus_depth = v.dof.focus_depth;
        s.dof.aperture    = v.dof.aperture * 0.01f * (lens.on ? LENS_BLUR : 1.0f);
    }

    s.aa.mode = fxaa_active(state) ? MD_GL_AA_FXAA : MD_GL_AA_NONE;
    if (taa_active(state) && !lens.on) {
        s.aa.mode             = MD_GL_AA_TAA;
        s.aa.taa.feedback_min = v.temporal_aa.feedback_min;
        s.aa.taa.feedback_max = v.temporal_aa.feedback_max;
        // Of atoms that move, not of a view that does: of a scene that stands still it would only take time and hide what turns
        if (v.temporal_aa.motion_blur.enabled && state->render.atoms_moved) {
            // That of a frame of 1/60 s, whatever this one takes
            constexpr float MOTION_BLUR_REFERENCE_DT = 1.0f / 60.0f;
            s.aa.taa.motion_blur = v.temporal_aa.motion_blur.motion_scale * MOTION_BLUR_REFERENCE_DT / (float)state->app.timing.delta_s;
        }
    }
    return s;
}

// ### RAY TRACING ###

// How many samples of a slice (trace_light): for each pixel, or over so many slices, each of a part of the image
static constexpr struct { int samples, parts; } RAY_TRACING_PACES[] = {{1, 16}, {1, 8}, {1, 4}, {1, 3}, {1, 2}, {1, 1}, {2, 1}, {3, 1}, {4, 1}, {6, 1}, {8, 1}, {12, 1}, {16, 1}, {24, 1}, {32, 1}};

// And while the view moves, when all frames are filtered: those of the key light are of all pixels. The pixels are those of the coarse
// grid, one for so many of the image along either side (raytrace::Desc::moving_scale): a coarser one takes less for the filters too, and
// is hardly seen in a view that moves
static constexpr struct { int scale, parts, samples, key_samples; } RAY_TRACING_PACES_MOVING[] = {{4, 8, 1, 1}, {4, 4, 1, 1}, {3, 4, 1, 1}, {2, 4, 1, 1}, {2, 2, 1, 2}, {2, 1, 1, 3}, {2, 1, 2, 4}, {2, 1, 3, 6}, {2, 1, 4, 8}, {2, 1, 6, 12}};

// Longer frames converge sooner, as less of each goes to drawing the scene again: a view that is left alone may take so many times as
// long. Not while anything is touched, the windows neither: they would answer late
static constexpr double RAY_TRACING_PATIENT_AFTER = 1.0;    // seconds
static constexpr float  RAY_TRACING_PATIENCE = 2.0f;
static constexpr float  RAY_TRACING_SLICE_MS = 32.0f;       // at most
static constexpr int    RAY_TRACING_PACE_FIRST = 2;         // of a view: what the last one had time for may take seconds in this one

// Between the slices of a view that stands still (raytrace::Desc::more): one at a time on the GPU, so that a frame ends when its time
// is up, or as soon as someone wants another view. What was asked of the GPU can not be taken back
static bool ray_tracing_more() {
    auto& v = ray_tracing.still_view;
    glFinish();
    const md_tick_t now = md_tick_now();
    const float ms = (float)md_tick_to_milliseconds(now - v.asked);
    v.slices_ms += ms;
    v.slices += 1;
    v.asked = now;
    const int input = application::input_waiting();
    if (input == application::Input_Pressed || (input != application::Input_None && v.patient)) return false;
    return (float)md_tick_to_milliseconds(now - v.began) + 0.5f * ms < v.budget_ms;
}

// Of a view that moves: as many samples as there is time for. The time of a frame does not tell how much of it is left, as it is waited
// out for the display: so more, a step at a time, until the frames are late. What made them late is not tried again for a while
static void ray_tracing_pace(RayTracingPace& p, int count, float ms, float target_ms) {
    constexpr int   N = RayTracingPace::FRAMES;
    constexpr int   HOLD_FRAMES = 300;
    constexpr float LATE = 1.12f;       // 60 frames a second, by default, also where the display makes them wait for it
    if (p.hold > 0) p.hold -= 1;
    p.frame_ms[p.frames % N] = ms;
    if (++p.frames < N + 1) return;             // The first after a change is still of what was before
    p.frames = 0;
    std::sort(p.frame_ms, p.frame_ms + N);
    const float median = p.frame_ms[N / 2];
    if (median > LATE * target_ms) {
        const int steps = MD_MAX(1, (int)log2f(median / target_ms));
        p.pace = MD_MAX(p.pace - steps, 0);
        p.pace_max = p.pace;
        p.hold = HOLD_FRAMES;
    } else if (p.pace < (p.hold > 0 ? p.pace_max : count - 1)) {
        p.pace += 1;
    }
}

// How far the splines that are traced may be from those drawn: so much of a pixel
static constexpr float RAY_TRACING_TOLERANCE = 0.5f;

static raytrace::Tolerance ray_tracing_tolerance(const ApplicationState* state) {
    const auto& m = state->view.param.matrix;
    const md_float4x4_t& proj = m.curr.proj_no_jitter;
    const float pixels = proj.elem[1][1] * 0.5f * (float)state->gbuffer.height;     // of 1 Å, at a distance of 1 unless orthographic
    const float error  = RAY_TRACING_TOLERANCE / MD_MAX(pixels, 1.0e-6f);
    const bool  ortho  = proj.elem[2][3] == 0.0f;
    return {.error = ortho ? error : 0.0f, .error_distance = ortho ? 0.0f : error, .eye = md_float3_from_float4(m.inv.view.col[3])};
}

// Whether the view is another one than what is traced is as detailed as it should be for, by twice as much or half: from how much
// closer to any of it, or farther, the eye is. Not within the distance at which all is as fine as it gets
static bool ray_tracing_detail_off(const raytrace::Tolerance& now) {
    constexpr float FINEST = 0.04f;     // what the next coarser splines are off, Å
    const SceneDetail& detail = ray_tracing.detail;
    if (!detail.key) return false;
    const float ratio = (now.error + now.error_distance) / (detail.asked.error + detail.asked.error_distance);
    if (ratio > 1.5f || ratio < 1.0f / 1.5f) return true;
    if (now.error_distance == 0.0f) return false;
    const md_float3_t* box = raytrace::scene_info().box;
    const float nearest = md_float3_distance(now.eye, md_float3_max(box[0], md_float3_min(box[1], now.eye)));
    return md_float3_distance(now.eye, detail.asked.eye) > MD_MAX(nearest, 0.5f * FINEST / now.error_distance);
}

static constexpr size_t RAY_TRACING_SOLIDS_MAX = 5000000;           // which take 350 MB, and half a second to make,
static constexpr size_t RAY_TRACING_SOLIDS_MAX_FOLLOWED = 300000;   // and in every frame, 6 ms

static bool ray_tracing_on(const ApplicationState* state) {
    return state->visuals.ray_tracing.enabled;
}

// About how far the atoms shown moved since it was asked for the last time, Å: some of them
static float ray_tracing_moved(const ApplicationState* state) {
    constexpr size_t SOME = 4096;
    constexpr float  JUMP = 5.0f;       // Those that go farther came through the side of the box
    std::vector<md_float3_t>& was = ray_tracing.atoms;
    const md_bitmask_t* shown = &state->representation.visibility_mask;
    const size_t step = md_bitmask_count(shown) / SOME + 1;
    double sum = 0.0;
    size_t i = 0, count = 0, moved = 0;
    md_bitset_iter_t it = md_bitmask_iter(shown);
    while (md_bitset_iter_next(&it)) {
        if (i++ % step != 0 || it.idx >= state->mold.state.num_atoms) continue;
        const md_float3_t p = state->mold.state.xyz[it.idx];
        if (count == was.size()) {
            was.push_back(p);
        } else {
            const float d2 = md_float3_distance_squared(p, was[count]);
            if (d2 < JUMP * JUMP) { sum += d2; ++moved; }
            was[count] = p;
        }
        ++count;
    }
    was.resize(count);
    return moved > 0 ? sqrtf((float)(sum / (double)moved)) : 0.0f;
}

static uint64_t ray_tracing_scene(const ApplicationState* state, const IsoMeshSurfaces& meshes) {
    return md_hash64_combine(opaque_scene_hash(state), translucent_scene_hash(state, meshes));
}

// The scene goes with the atoms: from frame to frame as they are drawn, for as long as there is time for it. Its isosurfaces go
// with them where they are made anew, every few frames. Not with volumes, unless they stay as they are. This before the image is
// begun, so that the GPU is done with it by the time that it is read (ray_tracing_followed), and goes on with the image meanwhile
static bool ray_tracing_follow(ApplicationState* state, const IsoMeshSurfaces& meshes) {
    auto& rt = ray_tracing;
    // Not in every frame that they do where they jump from one of the trajectory to the next
    if (!state->render.atoms_moved && state->animation.mode != PlaybackMode::Playing) {
        rt.follows_late = false;
        if (!rt.follows) return false;      // Else this may be the frame in which they come to rest, somewhere else (playback_stride)
    }
    if (rt.follows_late || !ray_tracing_on(state)) return false;
    if (volumes_hash(state) != rt.volumes) return false;
    const uint64_t scene = ray_tracing_scene(state, meshes);
    if (scene == rt.scene) return false;
    const raytrace::Tolerance tolerance = ray_tracing_tolerance(state);
    rt.moved_atoms = ray_tracing_moved(state);
    if (rt.given) {
        // What is being made is of where they were
        if (!raytrace::scene_made()) return false;
        raytrace::scene_drop();
        rt.given = 0;
    }
    if (!rt.follows) rt.follows_ms = 0.0f;
    if (!rt.follows || ray_tracing_detail_off(tolerance)) {
        const SceneDetail detail = capture_detail(state, tolerance, RAY_TRACING_SOLIDS_MAX_FOLLOWED);
        // Known before it is tried: unlike splines, the others are as many whatever the detail
        rt.follows_late = detail.solids > RAY_TRACING_SOLIDS_MAX_FOLLOWED;
        if (rt.follows_late) return false;
        rt.detail = detail;
    }
    // First, as OpenGL on macOS waits for the GPU where a capture begins: they are grouped meanwhile
    if (const uint64_t key = iso_meshes_hash(meshes); key != rt.meshes || !rt.follows) {
        md_gl_surface_t* all = nullptr;
        for (const md_gl_surface_t* some : {meshes.opaque, meshes.translucent}) {
            for (size_t i = 0; i < md_array_size(some); ++i) md_array_push(all, some[i], frame_alloc);
        }
        raytrace::meshes_follow(raytrace::surfaces_read(all, md_array_size(all)));
        rt.meshes = key;
    }
    raytrace::scene_begin();
    capture_scene(state, meshes, rt.detail, true);
    if (rt.captured) glDeleteSync(rt.captured);
    rt.captured = glFenceSync(GL_SYNC_GPU_COMMANDS_COMPLETE, 0);
    glFlush();
    rt.scene = scene;
    return true;
}

// Once the surfaces are drawn, which the GPU does while it is read what it captured before
static void ray_tracing_followed() {
    constexpr float LATE_MS = 8.0f;
    auto& rt = ray_tracing;
    glFlush();
    // For the last frame too, which is not of the time it takes
    glClientWaitSync(rt.captured, GL_SYNC_FLUSH_COMMANDS_BIT, 1000000000);
    glDeleteSync(rt.captured);
    rt.captured = 0;
    const md_tick_t began = md_tick_now();
    md_gl_capture_read();
    raytrace::scene_follow(rt.detail.used);
    const float ms = (float)md_tick_to_milliseconds(md_tick_now() - began);
    rt.follows_ms = rt.follows_ms > 0.0f ? lerp(rt.follows_ms, MD_MIN(ms, 4.0f * LATE_MS), 0.1f) : 0.01f;     // The first has to get its memory
    rt.follows_late = rt.follows_ms > LATE_MS && rt.fixed_pace_moving < 0;
}

// The light of the surfaces in the G-buffer, traced (gfx/raytrace.h), once nothing moves: nothing until then. From there on it
// goes along with the view, for as long as the scene stays as it is, and with the atoms (ray_tracing_follow). The scene is given
// again when it changed and has stood still for a moment, as that takes tens of milliseconds, and so it is when it is not as
// detailed as the view would have it
static raytrace::Light trace_light(ApplicationState* state, const IsoMeshSurfaces& meshes) {
    const raytrace::Settings& settings = state->visuals.ray_tracing;
    auto& rt = ray_tracing;
    if (!ray_tracing_on(state)) {
        raytrace::shutdown();
        rt.scene = rt.volumes = rt.meshes = rt.given = 0;
        return {.done = true};
    }

    const ViewParam& view = state->view.param;
    const uint64_t scene = ray_tracing_scene(state, meshes);
    raytrace::Desc desc = {
        .gbuffer = &state->gbuffer,
        .view = &view,
        .shading = visuals_shading(*state, state->view.param.matrix.curr.view),
        .light_radius = (float)MD_DEG_TO_RAD(state->visuals.shadows.softness),
        .shadows = state->visuals.shadows.enabled,
        .scene_key = scene,
        .bounces = settings.bounces,
        .bounce_light = settings.bounce_light,
    };
    if (lens.on) {
        // By that of the view from the middle
        desc.samples = desc.key_samples = 2;
        desc.moving  = desc.beside = true;
        desc.carry_most = settings.samples;
        desc.moving_scale = 2;
        rt.still_view.asked = 0;    // The time it takes is not what drawing leaves of the next slice's frame
        return raytrace::trace(desc);
    }

    if (rt.follows) ray_tracing_followed();
    uint64_t seen = md_hash64(&view.matrix.curr.view, sizeof(view.matrix.curr.view), scene);
    seen = md_hash64(&view.matrix.curr.proj_no_jitter, sizeof(view.matrix.curr.proj_no_jitter), seen);

    constexpr int STILL_FRAMES = RAY_TRACING_STILL_FRAMES, STILL_FRAMES_SCENE = 4, STILL_FRAMES_DETAIL = 15;
    rt.scene_still = scene == rt.last_scene ? rt.scene_still + 1 : 0;
    rt.still       = seen  == rt.last_seen  ? rt.still + 1 : 0;
    rt.last_scene  = scene;
    rt.last_seen   = seen;

    const raytrace::Tolerance tolerance = ray_tracing_tolerance(state);
    const bool fixed = rt.fixed_pace_moving >= 0;
    const bool follows = rt.follows && scene == rt.scene;
    const bool detail_off = scene == rt.scene && !follows && (rt.detail.solids_max < RAY_TRACING_SOLIDS_MAX || ray_tracing_detail_off(tolerance));
    if (!rt.given && rt.still >= STILL_FRAMES && (scene != rt.scene ? rt.scene_still >= STILL_FRAMES_SCENE : detail_off && (fixed || rt.still >= STILL_FRAMES_DETAIL))) {
        const SceneDetail detail = capture_detail(state, tolerance, RAY_TRACING_SOLIDS_MAX);
        // One that went with the atoms was grouped in a hurry, and is made again of the same too
        if (scene == rt.scene && detail.key == rt.detail.key && rt.detail.solids_max == RAY_TRACING_SOLIDS_MAX) {
            rt.detail.asked = tolerance;
        } else {
            raytrace::scene_begin();
            if (raytrace::scene_fits(detail.solids)) {
                capture_scene(state, meshes, detail);
                raytrace::scene_end(detail.used);
            }
            ray_tracing_moved(state);   // From there on
            rt.given = scene;
            rt.given_detail = detail;
        }
    }
    if (rt.given && raytrace::scene_made(fixed)) {
        if (rt.given == scene) {
            raytrace::scene_take();
            rt.scene  = scene;
            rt.detail = rt.given_detail;
            rt.volumes = volumes_hash(state);
            rt.meshes  = iso_meshes_hash(meshes);
        } else {
            raytrace::scene_drop();
        }
        rt.given = 0;
    }
    if (scene != rt.scene) return {};
    // While the view moves the light goes along, once there is some
    const bool goes_on = rt.traced.light || follows;
    const bool moving  = goes_on && rt.still < STILL_FRAMES;
    if (rt.still < STILL_FRAMES && !goes_on) return {};

    // By the frame before this one
    if (!fixed && rt.moved && moving) {
        ray_tracing_pace(rt.pace_moving, (int)MD_COUNTOF(RAY_TRACING_PACES_MOVING), (float)(state->app.timing.delta_s * 1000.0), settings.frame_ms * 0.5f);
    }
    const bool sliced = !moving && !fixed;
    const ImGuiIO& io = ImGui::GetIO();
    if (moving || input_activity() || io.MouseDelta.x != 0.0f || io.MouseDelta.y != 0.0f || io.InputQueueCharacters.Size > 0) rt.touched = ImGui::GetTime();
    auto& v = rt.still_view;
    if (sliced) {
        // What the drawing leaves of the frame, by what it took since the last slice. Where it takes most of the time itself they get half
        // as much: fewer would not make the frames shorter, only more of them
        glFinish();
        const md_tick_t now = md_tick_now();
        const float drawn_ms = rt.moved || !rt.traced.light || !v.asked ? 0.0f : (float)md_tick_to_milliseconds(now - v.asked);
        v.patient   = ImGui::GetTime() - rt.touched > RAY_TRACING_PATIENT_AFTER;
        v.budget_ms = settings.frame_ms * (v.patient ? RAY_TRACING_PATIENCE : 1.0f);
        v.budget_ms = MD_MAX(v.budget_ms - drawn_ms, 0.5f * v.budget_ms);
        if (rt.moved || !rt.traced.light) {
            v.pace = RAY_TRACING_PACE_FIRST;
            v.slices = 0;
            v.slices_ms = 0.0f;
        }
        // The largest that are short enough, by whole samples of them: the parts of the image take more or less. Each takes some time by
        // itself, all targets being loaded and stored (5 ms of an image of 5 million pixels with translucent surfaces), so that twice
        // as much is done in less than twice the time
        if (v.slices >= RAY_TRACING_PACES[v.pace].parts) {
            const auto work = [](int pace) { return (float)RAY_TRACING_PACES[pace].samples / (float)RAY_TRACING_PACES[pace].parts; };
            const float ms = v.slices_ms / (float)v.slices, most = MD_MIN(RAY_TRACING_SLICE_MS, v.budget_ms);
            if (ms > most) v.pace = MD_MAX(v.pace - 1, 0);
            else if (v.pace + 1 < (int)MD_COUNTOF(RAY_TRACING_PACES) && ms * work(v.pace + 1) / work(v.pace) < most) v.pace += 1;
            v.slices = 0;
            v.slices_ms = 0.0f;
        }
        v.began = v.asked = now;
    }
    rt.moved = moving;
    const auto& pace_moving = RAY_TRACING_PACES_MOVING[fixed ? rt.fixed_pace_moving : rt.pace_moving.pace];
    desc.samples = moving ? pace_moving.samples : fixed ? 1 : RAY_TRACING_PACES[v.pace].samples;
    desc.parts   = moving ? pace_moving.parts   : fixed ? 1 : RAY_TRACING_PACES[v.pace].parts;
    desc.more    = sliced ? ray_tracing_more : nullptr;
    desc.samples_max = settings.samples;
    desc.carry_most  = fixed ? 24 : MD_MIN(24, settings.samples / 8);     // outnumbered by those to come
    desc.followed = follows;
    desc.moved    = rt.moved_atoms;
    desc.moving   = moving;
    desc.moving_scale = pace_moving.scale;
    desc.key_samples  = pace_moving.key_samples;
    raytrace::Light light = raytrace::trace(desc);
    if (rt.given || detail_off) {
        // It begins anew with what is to come
        light.done = false;
        light.samples = 0;
    }
    return light;
}

#include "raytrace_measure.inl"

// The image of the scene: the G-buffer, made into the image kept (image) by post-processing, which render() presents
static void render_scene(ApplicationState* state) {
    update_view_param(state);
    IsoMeshSurfaces iso_meshes;
    iso_mesh_surfaces_update(&iso_meshes, state);
    ray_tracing.follows = ray_tracing_follow(state, iso_meshes);

    PUSH_GPU_SECTION("G-Buffer fill")
    md_gl_gbuffer_begin(&state->gbuffer);

    if (state->script.vis_shown) {
        draw_script_visualization(state, *state->script.vis_shown);
    }

    PUSH_GPU_SECTION("Draw Opaque")
    draw_representations_opaque(state);
    draw_isosurfaces_opaque(state, iso_meshes);
    viamd::event_system_broadcast_event(viamd::EventType_ViamdRenderOpaque, viamd::EventPayloadType_ApplicationState, state);
    draw_list(state, &state->gfx.world);
    POP_GPU_SECTION()

    // The transparent representations test the depth of the opaque ones, but do not write it: into the radiance. Before the light, so
    // that the GPU has something to do while what it is traced through is made to follow the atoms
    // How far away they are is for the depth of field. The isosurfaces raycast through their volume do not tell: then all stay sharp
    bool distances = state->visuals.dof.enabled;
    for (size_t i = 0; i < md_array_size(state->representation.reps) && distances; ++i) {
        distances = !isosurfaces_are_raycast(state, state->representation.reps[i]);
    }
    const uint32_t radiance_depth = distances ? md_gl_gbuffer_radiance_depth(&state->gbuffer) : 0;
    const bool radiance_written = draw_representations_transparent(state, iso_meshes, radiance_depth);

    ray_tracing.traced = measure_trace(state, iso_meshes);
    state->render.traced = ray_tracing.traced.done;
    if (radiance_written) raytrace::shade_layers(ray_tracing.traced, state->gbuffer.radiance);
    viamd::event_system_broadcast_event(viamd::EventType_ViamdRenderTransparent, viamd::EventPayloadType_ApplicationState, state);

    PUSH_GPU_SECTION("Overlay")
    md_gl_gbuffer_bind_overlay(&state->gbuffer);
    draw_list(state, &state->gfx.overlay);
    POP_GPU_SECTION()

    POP_GPU_SECTION()  // G-buffer

    PUSH_GPU_SECTION("Postprocessing")
    const md_gl_post_input_t input = {
        .gbuffer  = &state->gbuffer,
        .camera   = gl_camera(state->view.param),
        // Not of the views through the lens: the frames of the one from the middle go on from the last of it
        .history  = accumulates(state) && !lens.on ? state->gl.history : nullptr,
        .radiance = radiance_written ? state->gbuffer.radiance : 0,
        .radiance_depth = radiance_depth,
        .traced   = {.light = ray_tracing.traced.light, .visibility = ray_tracing.traced.visibility},
    };
    const md_gl_post_settings_t settings = main_view_settings(state);

    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, state->image.fbo);
    glDrawBuffer(GL_COLOR_ATTACHMENT0);
    glViewport(0, 0, state->image.width, state->image.height);
    md_gl_post_process(state->gl.post, &input, &settings);
    POP_GPU_SECTION()
}

// The mean of the views through the lens in the place of the image kept
static void lens_show(ApplicationState* state) {
    iso_mesh_converged = true;      // By the mean of the views
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, state->image.fbo);
    glDrawBuffer(GL_COLOR_ATTACHMENT0);
    glViewport(0, 0, state->image.width, state->image.height);
    // Soon, although few are seen as so many images: from about 6 on the mean is closer to what it comes to than post-processing is.
    // Later if there is a mean already, to one that is most likely the same
    const float from = lens.renews ? 0.5f * LENS_VIEWS : 0.0f, to = lens.renews ? 1.0f * LENS_VIEWS : 8.0f;
    const float t = MD_CLAMP(((float)lens.count - from) / (to - from), 0.0f, 1.0f);
    lens_mean::draw(t * t * (3.0f - 2.0f * t));
}

// The scene from the next point of the lens, into the mean of those there are
static void render_lens(ApplicationState* state) {
    if (lens.count == 0 || (lens.count >= LENS_VIEWS && state->render.traced)) {
        lens.renews = lens.count > 0;
        lens.count = 0;
        lens.again = false;
        lens.param = state->view.param;
        if (!lens_mean::begin(state->image.tex, state->image.width, state->image.height, state->visuals.background.color)) {
            lens.off = true;
            return;
        }
    }
    const ViewParam param = state->view.param;
    const raytrace::Light light = ray_tracing.traced;
    const bool traced = state->render.traced;

    lens.on = true;
    md_gl_gbuffer_resize(&lens.gbuffer, state->gbuffer.width, state->gbuffer.height);
    std::swap(state->gbuffer, lens.gbuffer);
    state->view.param = lens.param;
    state->view.lens  = lens_point(lens.count);
    render_scene(state);
    state->view.lens  = {0, 0};
    std::swap(state->gbuffer, lens.gbuffer);
    lens.param = state->view.param;
    state->view.param = param;
    lens.on = false;
    state->render.traced = traced;
    ray_tracing.traced = light;

    // Worth as much as its light: those with little of it soon make up little of the mean
    lens_mean::add(state->image.tex, (float)MD_MAX(light.samples, 1));
    lens.samples = light.samples;
    lens.count += 1;
    lens_show(state);
}

// Saves the screenshot from the framebuffer bound (create_screenshot), and it is no longer pending
static void screenshot_save(ApplicationState* state) {
    create_screenshot(state->screenshot.path_to_file);
    md_free_str(state->allocator.persistent, state->screenshot.path_to_file);
    state->screenshot.path_to_file = {};
}

// How much there is of the traced light and the views through the lens, by about the time they take
static float converged(const ApplicationState* state) {
    constexpr float LENS_VIEW = 0.25f;      // in samples of the light
    const float samples = ray_tracing_on(state) ? (float)state->visuals.ray_tracing.samples : 0.0f;
    const float views   = lens_wanted(state) ? LENS_VIEW * LENS_VIEWS : 0.0f;
    const float done    = (state->render.traced ? samples : MD_MIN((float)ray_tracing.traced.samples, samples)) + MD_MIN(LENS_VIEW * (float)lens.count, views);
    return samples + views > 0.0f ? done / (samples + views) : 1.0f;
}

static void render(ApplicationState* state) {
    // A screenshot pending (screenshot_pending): saved below once the image has settled, without the GUI at its own size
    const bool screenshot = screenshot_pending(state);
    const bool offscreen  = screenshot_offscreen(state);

    // The image shown, of the main view's size (view_pixels), and the G-buffer it is made from: the render scale of it,
    // upscaled in post-processing. A screenshot without the GUI is at its own resolution, in full.
    const ViewPixels vpx = view_pixels(state);
    uint32_t out_width  = vpx.width;
    uint32_t out_height = vpx.height;
    uint32_t gbuffer_target_width  = out_width;
    uint32_t gbuffer_target_height = out_height;
    if (offscreen) {
        out_width  = gbuffer_target_width  = state->screenshot.res_x;
        out_height = gbuffer_target_height = state->screenshot.res_y;
    } else {
        render_size(state, out_width, out_height, &gbuffer_target_width, &gbuffer_target_height);
    }

    if (gbuffer_target_width != 0 && gbuffer_target_height != 0 && out_width != 0 && out_height != 0) {
        if (state->gbuffer.width != (int)gbuffer_target_width || state->gbuffer.height != (int)gbuffer_target_height) {
            state->render.image_valid = false;
        }
        md_gl_gbuffer_resize(&state->gbuffer, (int)gbuffer_target_width, (int)gbuffer_target_height);
        md_gl_marks_resize(&state->marks, (int)out_width, (int)out_height);
        image_resize(state, (int)out_width, (int)out_height, screenshot_transparent(state));
    }

    // The scene is made when something in it changed, until it settles (and the isosurface meshes' mean has converged, and the
    // ray traced light has its samples, which takes far more frames than all else);
    // else the image kept is shown again. Always without lazy rendering. Input may change what the key does not show, so
    // it starts the settling again, but not while a screenshot waits for it.
    auto& lazy = state->render;
    const uint64_t key = scene_key(state);
    const bool changed = key != lazy.scene_key || !lazy.image_valid;
    if (changed) {
        lens.count = lens.still = 0;
        lens.again = false;
        convergence.fraction = 0.0f;
        convergence.since = ImGui::GetTime();
    }
    if (changed || (!screenshot && input_activity())) {
        lazy.scene_key = key;
        if (lens.count > 0) lens.again = true;
        else lazy.settle_frames = settle_frames(state);
    }
    // Once it stands still, from many points of the lens. That settles all else too, but for the ray traced light, which these go by:
    // it goes on between them
    const bool by_lens = lens_wanted(state);
    lens.still = by_lens && !changed ? lens.still + 1 : 0;
    const bool lens_ready = lens.still > LENS_STILL_FRAMES && (lazy.traced || ray_tracing.traced.samples >= LENS_LIGHT_SAMPLES);
    const bool lens_view = lens_ready && lens_due(state);
    if (lens_ready) lazy.settle_frames = 0;
    if (!by_lens) {
        lens_free();
    }

    const bool scene = lens_view || !lazy.traced || (lens.count == 0 && (!state->settings.lazy_rendering || lazy.settle_frames > 0 || !lazy.image_valid || !iso_mesh_converged));
    lazy.history = (lazy.history << 1) | (scene ? 1 : 0);
    if (lens_view) {
        PUSH_GPU_SECTION("Lens")
        render_lens(state);
        POP_GPU_SECTION()
    } else if (scene) {
        PUSH_GPU_SECTION("Scene")
        render_scene(state);
        if (lens.count > 0) lens_show(state);
        POP_GPU_SECTION()
        lazy.image_valid = true;
        if (lazy.settle_frames > 0) lazy.settle_frames -= 1;
    }
    // Settled: as made as it gets. The meshes' mean that the profiler keeps drawing never converges: then its frames.
    const bool meshes_settled = iso_mesh_converged || iso_mesh_history.frame >= MD_GL_SURFACES_MAX_FRAMES || measure_quick();
    // A screenshot also waits for the isosurface meshes being made: until they are there the last ones are shown, or none,
    // and without the colours of a field until those are
    bool meshes_pending = false;
    for (size_t i = 0; screenshot && i < md_array_size(state->representation.reps); ++i) {
        meshes_pending |= electronic_structure_meshes_pending(state, &state->representation.reps[i]);
    }
    const bool settled = lazy.image_valid && lazy.settle_frames == 0 && meshes_settled && !meshes_pending && lazy.traced && lens_settled(state);
    // Not back where only input makes the views through the lens once more
    convergence.fraction = settled ? 1.0f : MD_MAX(convergence.fraction, converged(state));

    // The marks of the selection and the highlight: the selected and highlighted atoms drawn once, both, into a target
    // of the size of the image made, unjittered, each fragment marked in view or behind the scene (its depth, from the
    // G-buffer); put over the image as it is presented. They are not part of the scene: changing them changes nothing in
    // it, nor in its history. Drawn again when they change, or the scene was made.
    const bool selection_empty = md_bitmask_empty(&state->selection.selection_mask);
    const bool highlight_empty = md_bitmask_empty(&state->selection.highlight_mask);
    const bool glyph_hovered = state->glyph_hover.rep_id != 0 || state->glyph_hover_ui.rep_id != 0;
    const bool draw_marks = !selection_empty || !highlight_empty || glyph_hovered;
    if (draw_marks) {
        uint64_t marks_key = md_hash64(&lazy.selection_hash, sizeof(lazy.selection_hash), lazy.scene_key);
        marks_key = md_hash64(&state->glyph_hover, sizeof(state->glyph_hover), marks_key);
        marks_key = md_hash64(&state->glyph_hover_ui, sizeof(state->glyph_hover_ui), marks_key);
        marks_key = md_hash64(&lazy.highlight_hash, sizeof(lazy.highlight_hash), marks_key);
        marks_key = md_hash64(&state->selection.highlight_groups.key, sizeof(state->selection.highlight_groups.key), marks_key);
        marks_key = marks_key ? marks_key : 1;
        if ((scene && !lens_view) || marks_key != lazy.marks_key) {
            PUSH_GPU_SECTION("Marks")
            md_gl_marks_begin(&state->marks, &state->gbuffer);
            draw_representations_marks(state);
            md_gl_marks_end();
            POP_GPU_SECTION()
            lazy.marks_key = marks_key;
        }
    } else {
        lazy.marks_key = 0;
    }

    // The image kept, the marks over it, into the framebuffer bound, over its viewport
    auto present = [&]() {
        PUSH_GPU_SECTION("Present")
        md_gl_marks_style_t style = {};
        if (draw_marks) {
            // The highlight fades in, the outline is as wide on a display of more pixels per point
            constexpr double HIGHLIGHT_FADE_IN_S = 0.12;
            const float t = (float)MD_CLAMP((ImGui::GetTime() - state->selection.highlight_time) / HIGHLIGHT_FADE_IN_S, 0.0, 1.0);
            const int outline_step = MD_MAX(1, (int)roundf(ImGui::GetIO().DisplayFramebufferScale.x));
            style = marks_style(*state, t * t * (3.0f - 2.0f * t), outline_step);
        }
        md_gl_post_present(state->gl.post, state->image.tex, draw_marks ? &state->marks : nullptr, &style, state->image.matte ? &state->visuals.background.color : nullptr);
        POP_GPU_SECTION()
    };

    // Without the GUI: once settled, the image presented into the G-buffer's target (its size) and saved from there
    if (offscreen && settled) {
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, state->gbuffer.fbo);
        glViewport(0, 0, state->gbuffer.width, state->gbuffer.height);
        glDrawBuffer(GL_COLOR_ATTACHMENT0);
        present();
        screenshot_save(state);
    }

    // The window: the image, in the main view (view_pixels), or while a screenshot without the GUI is made (at a size of
    // its own), how far it has come
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, 0);
    glViewport(0, 0, state->app.framebuffer.width, state->app.framebuffer.height);
    glDrawBuffer(GL_BACK);
    // About the view, under the windows docked there: the scene's background, so that they look as they do over the view
    const md_float3_t bg = state->visuals.background.color;
    GLfloat last_clear[4];
    glGetFloatv(GL_COLOR_CLEAR_VALUE, last_clear);
    glClearColor(bg.x, bg.y, bg.z, 1.0f);
    glClear(GL_COLOR_BUFFER_BIT);
    glClearColor(last_clear[0], last_clear[1], last_clear[2], last_clear[3]);
    if (!offscreen) {
        glViewport(vpx.x, vpx.y, vpx.width, vpx.height);
        present();
        // The planes' outlines over it, behind what of the scene is in front of them (es_planes.h)
        es_planes_draw_outlines(state->gbuffer.depth, state->gbuffer.width, state->gbuffer.height,
                                vpx.x, vpx.y, (int)vpx.width, (int)vpx.height, ImGui::GetIO().DisplayFramebufferScale.x);
        glViewport(0, 0, state->app.framebuffer.width, state->app.framebuffer.height);
    } else {
        const uint32_t total = MD_MAX(settle_frames(state), 1u);
        float fraction = screenshot_pending(state) ? MD_MIN(convergence.fraction, 1.0f - (float)lazy.settle_frames / (float)total) : 1.0f;
        if (!meshes_settled) fraction = MD_MIN(fraction, (float)iso_mesh_history.frame / (float)MD_GL_SURFACES_MAX_FRAMES);
        if (screenshot_pending(state)) ImGui::OpenPopup("Capturing Frame");
        ImVec2 size = ImGui::CalcTextSize("Capturing Frame");
        ImGui::SetNextWindowSize(size * ImVec2(2, 5), ImGuiCond_Always);
        if (ImGui::BeginPopupModal("Capturing Frame", 0, ImGuiWindowFlags_NoResize)) {
            ImGui::ProgressBar(MD_CLAMP(fraction, 0.0f, 1.0f));
            if (!screenshot_pending(state)) ImGui::CloseCurrentPopup();     // saved this frame
            ImGui::EndPopup();
        }
    }

    PUSH_GPU_SECTION("Imgui render")
    application::render_imgui(&state->app);
    POP_GPU_SECTION()

    // With the GUI: the window as shown, once settled
    if (screenshot && !offscreen && settled) {
        screenshot_save(state);
    }
}

// The longest bond md_gl draws, covalent or weak (md_gl_draw_args_t max_bond_length): a longer one is taken to be across
// a periodic boundary, from an atom to the far side of the cell, and is left out.
//   In a cell: half its smallest width (the minimum image), at least 3 Å.
//   Without a cell the boundary is not known, but the coordinates may still be wrapped (a periodic trajectory without
//   its cell). Then: BOND_LENGTH_MARGIN times the longest bond of the system in the frame where its topology last
//   changed (where its bonds were made, read or edited), at least BOND_LENGTH_MIN for the weak bonds, which are not of
//   the topology. A bond stays near the length it had, one wrapped across a cell since is about as long as the cell.
//   A bond already wrapped in that frame cannot be told from a long one, and lifts the limit with it.
static constexpr float BOND_LENGTH_MARGIN = 1.5f;
static constexpr float BOND_LENGTH_MIN    = 5.0f;

static float bond_length_limit(ApplicationState* state) {
    const md_unitcell_t& cell = state->mold.state.unitcell;
    if (md_unitcell_flags(&cell) != 0) {
        md_float3_t ext = {0};
        md_unitcell_diag_extract_float(ext.elem, &cell);
        return MD_MAX(3.0f, md_float3_reduce_min(ext) * 0.5f);
    }

    const md_system_t& sys = state->mold.sys;
    if (state->mold.bond_length_limit_version != sys.topology_version || !(state->mold.bond_length_limit > 0.0f)) {
        const md_system_state_t& frame = state->mold.state;
        float max_d2 = 0.0f;
        if (frame.xyz && frame.num_atoms == sys.atom.count) {
            md_atom_pair_t pair;
            for (md_bond_walk_t w = md_bond_walk(&sys.bond, 0, sys.bond.count); md_bond_walk_next(&w, &pair, nullptr);) {
                if ((size_t)pair.idx[0] < frame.num_atoms && (size_t)pair.idx[1] < frame.num_atoms) {
                    max_d2 = MD_MAX(max_d2, md_float3_distance_squared(frame.xyz[pair.idx[0]], frame.xyz[pair.idx[1]]));
                }
            }
        }
        state->mold.bond_length_limit = MD_MAX(BOND_LENGTH_MIN, BOND_LENGTH_MARGIN * sqrtf(max_d2));
        state->mold.bond_length_limit_version = sys.topology_version;
    }
    return state->mold.bond_length_limit;
}

// The copies of the scene the periodic images show (view.periodic_images): its own, as it is, then the translations of
// the scene into the neighboring cells, through the turn the coordinates carry if the orientation is kept (as the box).
// None without a cell or images.
static void compute_periodic_transforms(md_array(md_float4x4_t)* transforms, const ApplicationState& state, md_allocator_i* alloc) {
    md_array_shrink(*transforms, 0);
    const md_unitcell_t& cell = state.mold.state.unitcell;
    const int* n = state.view.periodic_images;
    if (md_unitcell_flags(&cell) == 0 || (n[0] | n[1] | n[2]) == 0 || state.view.assembly >= 0) return;

    md_float3x3_t A = {0};
    md_unitcell_A_extract_float(A.elem, &cell);
    const md_float4x4_t M = state.operations.state_rotation * md_float4x4_from_float3x3(A);
    md_array_push(*transforms, md_float4x4_ident(), alloc);
    for (int k = -n[2]; k <= n[2]; ++k) {
        for (int j = -n[1]; j <= n[1]; ++j) {
            for (int i = -n[0]; i <= n[0]; ++i) {
                if (i == 0 && j == 0 && k == 0) continue;
                const md_float3_t t = md_float3_from_float4(md_float4x4_mul_float4(M, md_float4_set((float)i, (float)j, (float)k, 0.0f)));
                md_array_push(*transforms, md_float4x4_translate(t.x, t.y, t.z), alloc);
            }
        }
    }
}

// The copies a representation is drawn in without an assembly: the periodic images if it has them, by instancing.
// md_gl culls those out of view on the CPU. Read from the view state, which outlives the draw.
static md_gl_copies_t rep_copies(const ApplicationState& state, const Representation& rep) {
    md_gl_copies_t copies = {};
    const size_t n = md_array_size(state.view.periodic_transforms);
    if (rep.periodic_images && n > 1) {
        copies.transforms = &state.view.periodic_transforms[0].elem[0][0];
        copies.prev_transforms = md_array_size(state.view.periodic_transforms_prev) == n ? &state.view.periodic_transforms_prev[0].elem[0][0] : NULL;
        copies.count = (uint32_t)n;
    }
    return copies;
}

// The batches of a representation of atoms or bonds, in the copies of the scene. With an assembly shown, once per part of it: of
// the instances of the part (assembly_subsets_update) in the copies its operators make. Otherwise once, in the periodic images
// of the representation. Read from the system and the view state, which outlive the draw.
static void place_representation(md_array(md_gl_batch_t)* batches, ApplicationState* state, const Representation& rep, float max_bond_length) {
    RepresentationPlace place = {};
    place.max_bond_length = max_bond_length;

    const auto& view = state->view;
    const md_assembly_data_t& a = state->mold.sys.assembly;
    const bool shown = view.assembly >= 0 && (size_t)view.assembly < a.count;
    const size_t num_parts = shown ? a.group_offset[view.assembly + 1] - a.group_offset[view.assembly] : 0;
    // Without an assembly, or its copies or subsets not of it (yet)
    if (num_parts == 0 || md_array_size(view.assembly_copy_offset) != num_parts + 1 || view.assembly_subsets_of != view.assembly ||
        md_array_size(view.assembly_subsets) != num_parts) {
        place.copies = rep_copies(*state, rep);
        representation_batches(batches, state, rep, place, frame_alloc);
        return;
    }
    for (size_t p = 0; p < num_parts; ++p) {
        const uint32_t c0 = view.assembly_copy_offset[p];
        const uint32_t c1 = view.assembly_copy_offset[p + 1];
        if (c0 == c1) continue;
        place.copies.transforms = &view.assembly_transforms[c0].elem[0][0];
        place.copies.count      = c1 - c0;
        place.subset = view.assembly_subsets[p].count ? &view.assembly_subsets[p] : nullptr;
        representation_batches(batches, state, rep, place, frame_alloc);
    }
}

// The edges of the unit cell of the frame shown (a SimulationBox representation), through the turn the coordinates
// carry if the orientation is kept (the cell itself cannot hold one). Tubes of the thickness in points on the screen,
// shaded as the rest of the scene, never thinner than a pixel; or lines of a
// pixel. With axes, the edges along a, b and c from the origin red, green and blue. The cells out of view are left out.
static void draw_simulation_box(ApplicationState* state, const Representation& rep) {
    const md_unitcell_t& cell = state->mold.state.unitcell;
    if (md_unitcell_flags(&cell) == 0) return;

    md_float3x3_t A = {0};
    md_unitcell_A_extract_float(A.elem, &cell);
    const md_float4x4_t M = state->operations.state_rotation * md_float4x4_from_float3x3(A);
    const uint32_t color = convert_color(md_float4_set(rep.box.color.x, rep.box.color.y, rep.box.color.z, 1.0f));
    const uint32_t axis_color[3] = { convert_color(md_float4_set(0.85f, 0.15f, 0.15f, 1.0f)), convert_color(md_float4_set(0.15f, 0.70f, 0.15f, 1.0f)), convert_color(md_float4_set(0.15f, 0.30f, 0.90f, 1.0f)) };

    md_gl_list_t* list = &state->gfx.world;

    // The corners: bit b of i is the coordinate along cell vector b
    md_float3_t corner[8];
    for (int i = 0; i < 8; ++i) {
        corner[i] = md_float3_from_float4(md_float4x4_mul_float4(M, md_float4_set((float)(i & 1), (float)((i >> 1) & 1), (float)((i >> 2) & 1), 1.0f)));
    }

    // A pixel at the depth d of view space: 2 d / (P11 h) in a perspective, 2 / (P11 h) in an orthographic projection.
    // A point likewise, with h the view's height in points (view.screen_size), and a screenshot at another resolution is
    // the same view, its points as much larger as the image is.
    const md_float4x4_t& V = state->view.param.matrix.curr.view;
    const md_float4x4_t& P = state->view.param.matrix.curr.proj;
    const float   h_px = (float)MD_MAX(state->image.height, 1);    // the pixels shown, whatever the render scale
    const float   h_pt = state->view.screen_size.y > 0.0f ? state->view.screen_size.y : h_px;
    const bool    ortho = P.elem[3][3] == 1.0f;

    // The radius of a tube in the world is k times the depth (k itself in an orthographic projection): its diameter the
    // thickness in points, and at least about a pixel. As the radius is linear in the depth, an edge drawn as a
    // truncated cone from the radius at one end to that at the other is of the same width on screen all along it.
    const float k = MD_MAX(0.5f * rep.box.thickness * 2.0f / (P.elem[1][1] * h_pt), 0.6f * 2.0f / (P.elem[1][1] * h_px));
    // Where the depth is less than this, the tube is clipped to it: just past the near plane with its radius k d, so that
    // md_gl draws it as a tube in front of the camera (a stick through the near plane is bounded by its box on the screen)
    const float min_depth = ortho ? 0.0f : state->view.param.clip_planes.near / MD_MAX(1.0f - k, 0.5f) * 1.001f;
    auto depth_of = [&](md_float3_t p) {
        return ortho ? 1.0f : -md_float3_from_float4(md_float4x4_mul_float4(V, md_float4_from_float3(p, 1.0f))).z;
    };

    // The planes of the view volume, inward, and the sphere of a cell about its center: a cell wholly outside of one is
    // out of view, the tubes' radius at the far side of the cell taken as the margin.
    const md_float4x4_t PV = P * V;
    md_float4_t plane[6];
    for (int p = 0; p < 6; ++p) {
        const int r = p / 2;
        const float s = (p & 1) ? -1.0f : 1.0f;
        const md_float4_t row_w = {PV.elem[0][3], PV.elem[1][3], PV.elem[2][3], PV.elem[3][3]};
        const md_float4_t row_r = {PV.elem[0][r], PV.elem[1][r], PV.elem[2][r], PV.elem[3][r]};
        plane[p] = md_float4_add(row_w, md_float4_mul1(row_r, s));
        const float len = md_float3_length(md_float3_from_float4(plane[p]));
        plane[p] = len > 0.0f ? md_float4_mul1(plane[p], 1.0f / len) : md_float4_t{0, 0, 0, 1};
    }
    const md_float3_t cell_center = (corner[0] + corner[7]) * 0.5f;
    float cell_radius = 0.0f;
    for (int i = 0; i < 8; ++i) cell_radius = MD_MAX(cell_radius, md_float3_length(corner[i] - cell_center));
    cell_radius *= 1.01f;

    // Its own cell, then those of the periodic images (whose shared edges are drawn twice); the axes in its own only
    const md_array(md_float4x4_t) transforms = state->view.periodic_transforms;
    const size_t num_cells = rep.periodic_images ? MD_MAX(md_array_size(transforms), (size_t)1) : 1;
    for (size_t c = 0; c < num_cells; ++c) {
        const md_float3_t t = c == 0 ? md_float3_t{0, 0, 0} : md_float3_from_float4(transforms[c].col[3]);
        const float margin = rep.box.thickness > 0.0f ? k * MD_MAX(depth_of(cell_center + t) + cell_radius, 0.0f) : 0.0f;
        const md_float4_t center = md_float4_from_float3(cell_center + t, 1.0f);
        bool out_of_view = false;
        for (int p = 0; p < 6 && !out_of_view; ++p) {
            out_of_view = md_float4_dot(plane[p], center) < -(cell_radius + margin);
        }
        if (out_of_view) continue;

        if (rep.box.thickness <= 0.0f) {
            for (int i = 0; i < 8; ++i) {
                for (int b = 0; b < 3; ++b) {
                    if (i & (1 << b)) continue;
                    const uint32_t col = (rep.box.axes && c == 0 && i == 0) ? axis_color[b] : color;
                    md_gl_list_line(list, corner[i] + t, corner[i | (1 << b)] + t, col);
                }
            }
            continue;
        }

        // The corners as spheres, one each, of the tubes' radius there: it closes the three tubes that meet in it. The
        // origin's is of the box's colour too with axes, where the three axes start.
        float depth[8];
        for (int i = 0; i < 8; ++i) {
            depth[i] = depth_of(corner[i] + t);
            if (depth[i] >= min_depth) {
                md_gl_list_sphere(list, corner[i] + t, k * depth[i], color, INVALID_PICKING_IDX);
            }
        }
        for (int i = 0; i < 8; ++i) {
            for (int b = 0; b < 3; ++b) {
                if (i & (1 << b)) continue;
                const int j = i | (1 << b);
                const uint32_t col = (rep.box.axes && c == 0 && i == 0) ? axis_color[b] : color;
                md_float3_t p0 = corner[i] + t, p1 = corner[j] + t;
                float  d0 = depth[i],      d1 = depth[j];
                if (d0 < min_depth && d1 < min_depth) continue;
                // Clipped to min_depth where it passes behind the camera, so that the radius stays k times the depth
                if (d0 < min_depth) { p0 = md_float3_lerp(p0, p1, (min_depth - d0) / (d1 - d0)); d0 = min_depth; }
                if (d1 < min_depth) { p1 = md_float3_lerp(p1, p0, (min_depth - d1) / (d0 - d1)); d1 = min_depth; }
                md_gl_list_cone(list, p0, p1, k * d0, k * d1, col, INVALID_PICKING_IDX);
            }
        }
    }
}

static void draw_representations_opaque(ApplicationState* state) {
    MD_ASSERT(state);

    if (state->mold.sys.atom.count == 0) {
        return;
    }

    const size_t num_representations = md_array_size(state->representation.reps);
    if (num_representations == 0) return;

    const float max_bond_length = bond_length_limit(state);

    md_array(md_gl_batch_t) batches = 0;
    for (size_t i = 0; i < num_representations; ++i) {
        const Representation& rep = state->representation.reps[i];

        if (rep.type <= RepresentationType::Cartoon || rep.type == RepresentationType::Bonds) {
            if (representation_shown(*state, rep) && rep.type_is_valid) {
                place_representation(&batches, state, rep, max_bond_length);
            }
        } else if (rep.type == RepresentationType::DipoleMoment) {
            if (representation_shown(*state, rep)) {
                // As an arrow
                md_float3_t dipole_vec = { 0, 0, 0 };
                md_float3_t dipole_org = { 0, 0, 0 };
                if (dipole_moment_read(&dipole_vec, &dipole_org, state->mold.sys, rep.dipole.dipole_key, rep.dipole.dipole_index)) {
                    // The representation's own (key, index) IS the picking address: the group's
                    // range was reserved under that key this frame, and the element is the index in it.
                    // A group that did not fit in the picking space draws with INVALID_PICKING_IDX:
                    // visible, just not pickable.
                    const PickingSpace* space = picking_handler_current_space(&state->picking_handler);
                    const PickingRange* range = space ? picking_space_find_range(*space, PickingDomain_Dipole, rep.dipole.dipole_key) : nullptr;

                    const md_float3_t beg = rep.dipole.offset + dipole_org;
                    const md_float3_t vec = dipole_vec * (float)rep.dipole.scale;
                    const float  len = md_float3_length(vec);

                    // The head is a fixed shape in units of the shaft radius, never a share of the
                    // length: a longer dipole is a longer shaft under the same head. Below the length
                    // where the head would take more than its share of the arrow, the arrow is that
                    // shortest one compressed along its length only: the radii stay, so a small dipole
                    // flattens toward a disc that is still as easy to see and hover as a large one.
                    const float HEAD_RADIUS   = 2.0f;   // x shaft radius
                    const float HEAD_LENGTH   = 5.0f;   // x shaft radius
                    const float HEAD_FRACTION = 0.4f;   // at most this share of the length is head

                    const float shaft_radius = rep.dipole.radius;
                    const float head_radius  = shaft_radius * HEAD_RADIUS;
                    float       head_length  = shaft_radius * HEAD_LENGTH;
                    const float min_len = head_length / HEAD_FRACTION;
                    if (len < min_len) {
                        head_length *= len / min_len;   // the shaft, the rest of the length, follows
                    }

                    const uint32_t color_u32   = convert_color(rep.dipole.color);
                    const uint32_t picking_idx = range ? range->beg + (uint32_t)rep.dipole.dipole_index : INVALID_PICKING_IDX;

                    md_gl_list_arrow(&state->gfx.world, beg, beg + vec, shaft_radius, head_radius, head_length, color_u32, picking_idx);
                }
            }
        } else if (rep.type == RepresentationType::SimulationBox) {
            // As thick on screen wherever it is seen from, which no light can go by
            if (representation_shown(*state, rep) && rep.type_is_valid && !md_gl_capturing()) {
                draw_simulation_box(state, rep);
            }
        } else if (rep.type == RepresentationType::Glyphs) {
            if (representation_shown(*state, rep) && rep.type_is_valid) {
                // Picking as their points, for which the range was reserved as they were updated
                const PickingSpace* space = picking_handler_current_space(&state->picking_handler);
                const PickingRange* range = space ? picking_space_find_range(*space, PickingDomain_Glyph, rep.node.id) : nullptr;
                md_gl_batch_t batch;
                if (range && glyphs_batch(&batch, rep.glyphs, range->beg)) md_array_push(batches, batch, frame_alloc);
            }
        }
    }

    draw_batches(state, batches);
}

// A surface which hides all that is behind it is drawn with the opaque geometry, into the G-buffer: lit, shadowed and
// occluded as that is, rather than over it
static bool surface_is_opaque(const md_float4_t& color) {
    return color.w >= 0.999f;
}

// The isosurfaces of a representation, the opaque ones or the others
static IsoDesc isosurfaces_of(const ElectronicStructureRepresentation& es, bool opaque) {
    IsoDesc all;
    electronic_structure_iso_desc_init(&all, es);
    IsoDesc iso = {};
    for (size_t i = 0; i < all.count; ++i) {
        if (surface_is_opaque(all.colors[i]) != opaque) continue;
        iso.values[iso.count] = all.values[i];
        iso.colors[iso.count] = all.colors[i];
        iso.optical_densities[iso.count] = all.optical_densities[i];
        iso.count += 1;
    }
    return iso;
}

// What the opaque image under the isosurfaces depends on, as far as the mesh mode's accumulation is concerned:
// the depth of what the representations draw (draw_representations_opaque): not what is highlighted or selected
static uint64_t opaque_scene_hash(const ApplicationState* state) {
    uint64_t h = md_hash64(&state->mold.gpu_scene_version, sizeof(state->mold.gpu_scene_version), state->representation.gl_version);
    h = md_hash64(&state->representation.visibility_mask_hash, sizeof(state->representation.visibility_mask_hash), h);
    h = md_hash64(&state->animation.frame, sizeof(state->animation.frame), h);
    h = md_hash64(state->view.periodic_images, sizeof(state->view.periodic_images), h);
    h = md_hash64(&state->view.assembly, sizeof(state->view.assembly), h);
    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
        const Representation& rep = state->representation.reps[i];
        const bool shown = representation_shown(*state, rep) && rep.type_is_valid;
        h = md_hash64(&shown, sizeof(shown), h);
        if (!shown) continue;
        h = md_hash64(&rep.type, sizeof(rep.type), h);
        h = md_hash64(&rep.sphere_fallback, sizeof(rep.sphere_fallback), h);
        h = md_hash64(&rep.node.id, sizeof(rep.node.id), h);
        h = md_hash64(&rep.scale, sizeof(rep.scale), h);
        h = md_hash64(&rep.bond_orders, sizeof(rep.bond_orders), h);
        h = md_hash64(&rep.chain_gaps, sizeof(rep.chain_gaps), h);
        h = md_hash64(&rep.elastic_bonds, sizeof(rep.elastic_bonds), h);
        h = md_hash64(&rep.interaction_bonds, sizeof(rep.interaction_bonds), h);
        h = md_hash64(&rep.coordinate_bonds_dashed, sizeof(rep.coordinate_bonds_dashed), h);
        if (rep.type == RepresentationType::Bonds) {
            h = md_hash64(&rep.bond_dashes, sizeof(rep.bond_dashes), h);
        }
        h = md_hash64(&rep.periodic_images, sizeof(rep.periodic_images), h);
        if (rep.type == RepresentationType::Cartoon) {
            h = md_hash64(&rep.two_head_spheres, sizeof(rep.two_head_spheres), h);
            h = md_hash64(&rep.nucleic_band_radius, sizeof(rep.nucleic_band_radius), h);
            h = md_hash64(&rep.nucleic_ring_radius, sizeof(rep.nucleic_ring_radius), h);
        }
        if (rep.type == RepresentationType::SimulationBox) {
            h = md_hash64(&rep.box.thickness, sizeof(rep.box.thickness), h);
            h = md_hash64(&rep.box.axes, sizeof(rep.box.axes), h);
        }
        if (rep.type == RepresentationType::ElectronicStructure) {
            // how it is drawn as a volume or on a plane (its isosurfaces are in what draws them)
            const ElectronicStructureRepresentation& es = rep.electronic_structure;
            h = md_hash64(&es.display, sizeof(es.display), h);
            if (es.display == ElectronicStructureDisplay::Isosurface) {
                // its opaque surfaces, which are part of that depth (those of its meshes are in their key below)
                const IsoDesc iso = isosurfaces_of(es, true);
                const uint64_t version = es.density_vol.tex_id ? volume::data_version(es.density_vol.tex_id) : 0;
                h = md_hash64(iso.values, sizeof(float) * iso.count, h ^ iso.count);
                h = md_hash64(&version, sizeof(version), h);
                h = md_hash64(&es.coloring, sizeof(es.coloring), h);
                h = md_hash64(&es.col_hash, sizeof(es.col_hash), h);
            }
            h = md_hash64(&es.cuts, sizeof(es.cuts), h);
            h = md_hash64(&es.slices, sizeof(es.slices), h);
            // the slices' edges: which is picked (its edge is drawn over the view instead), and whether they are drawn
            for (int k = 0; k < es.slices.count; ++k) {
                const md_float4_t e = es_slice_edge_color(state, rep.node.id, k, es.slices.items[k].enabled);
                h = md_hash64(&e, sizeof(e), h);
            }
            for (const ElectronicStructurePlaneImage& im : es.plane_images) {
                h = md_hash64(&im.key[im.front], sizeof(uint64_t), h);
                h = md_hash64(&im.serial, sizeof(im.serial), h);
                h = md_hash64(&im.current, sizeof(im.current), h);
            }
            h = md_hash64_combine(h, transfer_function_hash(es.volume.tf));
            // What arrives over frames, whether or not the view is drawn: the meshes of its isosurfaces and the values
            // at their vertices (electronic_structure_meshes_update), the field its surfaces are coloured by
            // (electronic_structure_field_poll), and the range of its colour scale, which follows the values
            const uint64_t meshes = electronic_structure_mesh_key(es);
            h = md_hash64(&meshes, sizeof(meshes), h);
            h = md_hash64(&es.field_vol.tex_id, sizeof(es.field_vol.tex_id), h);
            h = md_hash64(&es.field_vol.version, sizeof(es.field_vol.version), h);
            const float field_map[3] = {(float)es.field_map.colormap, es.field_map.range_beg, es.field_map.range_end};
            h = md_hash64(field_map, sizeof(field_map), h);
        }
        if (rep.type == RepresentationType::Glyphs) {
            const uint64_t c = glyphs_hash(rep.glyphs);
            h = md_hash64(&c, sizeof(c), h);
        }
        if (rep.type == RepresentationType::VdwSurface) {
            const uint64_t c = vdw_surface_hash(rep.vdw);
            h = md_hash64(&c, sizeof(c), h);
        }
        if (rep.type == RepresentationType::DipoleMoment) {
            h = md_hash64(&rep.dipole.dipole_key, sizeof(rep.dipole.dipole_key), h);
            h = md_hash64(&rep.dipole.dipole_index, sizeof(rep.dipole.dipole_index), h);
            h = md_hash64(&rep.dipole.offset, sizeof(rep.dipole.offset), h);
            h = md_hash64(&rep.dipole.scale, sizeof(rep.dipole.scale), h);
            h = md_hash64(&rep.dipole.radius, sizeof(rep.dipole.radius), h);
        }
    }
    return h;
}

// Pixels of the render target to a point of the UI, for what is sized in points over the view (the width of an
// isoline): the framebuffer scale, and in a screenshot at another resolution as much larger as it is
static float isoline_px_per_point(const ApplicationState* state) {
    const float h = state->view.screen_size.y;
    return h > 0.0f ? (float)state->gbuffer.height / h : 1.0f;
}

// Once a frame: it is also what has the meshes made that are not there yet (electronic_structure_mesh_surfaces)
static void iso_mesh_surfaces_update(IsoMeshSurfaces* out, ApplicationState* state) {
    static constexpr size_t MAX_SURFACES = 256;     // of a representation
    md_gl_surface_t surfaces[MAX_SURFACES];

    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
        Representation& rep = state->representation.reps[i];
        if (!representation_shown(*state, rep) || !rep.type_is_valid) continue;
        if (rep.type == RepresentationType::VdwSurface) {
            // Updated where the picking is reserved. All that it depends on is in opaque_scene_hash (vdw_surface_hash)
            md_gl_surface_t s;
            if (vdw_surface_describe(&s, rep.vdw, state->picking_range_atom.beg, color_scale_isoline_desc(rep.vdw.isolines, isoline_px_per_point(state)))) {
                if (surface_is_opaque(s.color)) {
                    md_array_push(out->opaque, s, frame_alloc);
                } else {
                    md_array_push(out->translucent, s, frame_alloc);
                }
            }
            continue;
        }
        if (rep.type != RepresentationType::ElectronicStructure) continue;
        ElectronicStructureRepresentation& es = rep.electronic_structure;
        if (es.display != ElectronicStructureDisplay::Isosurface || !electronic_structure_source_meshable(es.shown.source)) continue;

        IsoDesc iso;
        electronic_structure_iso_desc_init(&iso, es);
        const size_t n = electronic_structure_mesh_surfaces(surfaces, MAX_SURFACES, state, &rep, iso);

        // A field is evaluated at the vertices (MD_GL_SURFACE_VERTEX_FIELD, set by electronic_structure_mesh_surfaces);
        // the colour volume spans the box of the density volume
        const md_float4x4_t world_to_volume = md_float4x4_inverse(es.density_vol.texture_to_world);
        const bool use_field  = es.coloring == SurfaceColoring::Field;
        const bool use_colors = es.coloring == SurfaceColoring::AtomColors && es.color_vol.tex_id;
        const uint32_t colormap = use_field ? surface_field_colormap_texture(&es.field_vol, es.field_map.colormap) : 0;
        const md_gl_isolines_t isolines = color_scale_isoline_desc(es.field_isolines, isoline_px_per_point(state));
        for (size_t j = 0; j < n; ++j) {
            md_gl_surface_t& s = surfaces[j];
            s.world_to_volume = world_to_volume;
            if (s.coloring == MD_GL_SURFACE_VERTEX_FIELD) {
                s.field_colormap = colormap;
                s.field_range_beg = es.field_map.range_beg;
                s.field_range_end = es.field_map.range_end;
                s.isolines = isolines;
            } else if (use_colors) {
                s.coloring = MD_GL_SURFACE_COLOR_VOLUME;
                s.color_volume = es.color_vol.tex_id;
            }
            if (surface_is_opaque(s.color)) {
                md_array_push(out->opaque, s, frame_alloc);
            } else {
                md_array_push(out->translucent, s, frame_alloc);
            }
        }
        // The contents of the colour volume (the vertex values are in the mesh's version)
        if (use_colors) out->colors_hash = md_hash64(&es.col_hash, sizeof(es.col_hash), out->colors_hash);
        if (use_field)  out->colors_hash = md_hash64(&es.field_map.colormap, sizeof(es.field_map.colormap), out->colors_hash);
    }
}

// The translucent ones, in one composite
static bool draw_iso_meshes_transparent(ApplicationState* state, const IsoMeshSurfaces& meshes, uint32_t distance) {
    if (md_array_size(meshes.translucent) == 0) {
        md_gl_surfaces_history_free(&iso_mesh_history);
        return false;
    }
    const auto& matrix = state->view.param.matrix;
    const md_gl_surfaces_desc_t desc = {
        .target = {
            .width = state->gbuffer.width,
            .height = state->gbuffer.height,
            .depth = state->gbuffer.depth,
            .radiance = md_gl_gbuffer_radiance(&state->gbuffer),
            .radiance_depth = distance,
            .clear = true,
        },
        .camera = {
            .view = &matrix.curr.view.elem[0][0],
            .proj = &matrix.layers_proj.elem[0][0],
        },
        .proj_no_jitter = &matrix.curr.proj_no_jitter.elem[0][0],
        .surfaces = meshes.translucent,
        .surface_count = md_array_size(meshes.translucent),
        .roughness = 0.3f,
        .shading = visuals_shading(*state, matrix.curr.view),
        .scene_key = md_hash64_combine(opaque_scene_hash(state), meshes.colors_hash),
        .keep_drawing = state->profiler_keep_isomeshes,
    };
    return md_gl_surfaces_draw(state->gl.surfaces, &iso_mesh_history, &desc, &iso_mesh_converged);
}

// Whether the isosurfaces of a representation are raycast through its volume: those of the fields meshes are not made of
static bool isosurfaces_are_raycast(const ApplicationState* state, const Representation& rep) {
    return rep.type == RepresentationType::ElectronicStructure && representation_shown(*state, rep) &&
           rep.electronic_structure.display == ElectronicStructureDisplay::Isosurface && !electronic_structure_source_meshable(rep.electronic_structure.shown.source);
}

// Those of one kind, opaque or not, as they are raycast
static uint32_t isosurfaces_raycast_of(md_gl_volume_isosurface_t out[MD_GL_VOLUME_MAX_ISOSURFACES], const ElectronicStructureRepresentation& es, bool opaque) {
    static_assert(sizeof(IsoDesc::values) <= sizeof(float) * MD_GL_VOLUME_MAX_ISOSURFACES);
    const IsoDesc iso = isosurfaces_of(es, opaque);
    for (size_t i = 0; i < iso.count; ++i) out[i] = {.value = iso.values[i], .color = iso.colors[i], .optical_density = iso.optical_densities[i]};
    return (uint32_t)iso.count;
}

// They, or some of them (surfaces, which have to outlive the desc), without a target
static md_gl_volume_isosurfaces_desc_t isosurfaces_desc(ApplicationState* state, ElectronicStructureRepresentation* es, const md_gl_volume_isosurface_t* surfaces, uint32_t count) {
    const bool use_field = es->coloring == SurfaceColoring::Field && es->field_vol.tex_id;
    return {
        .target = {
            .width  = state->gbuffer.width,
            .height = state->gbuffer.height,
            .depth  = state->gbuffer.depth,
        },
        .camera          = gl_camera(state->view.param),
        .volume          = es->density_vol.tex_id,
        .model           = es->density_vol.texture_to_world,
        .surfaces        = surfaces,
        .surface_count   = count,
        .coloring        = use_field ? MD_GL_SURFACE_FIELD : es->coloring == SurfaceColoring::AtomColors ? MD_GL_SURFACE_COLOR_VOLUME : MD_GL_SURFACE_UNIFORM,
        .color_volume    = es->color_vol.tex_id,
        .field_volume    = use_field ? es->field_vol.tex_id : 0,
        .field_colormap  = use_field ? surface_field_colormap_texture(&es->field_vol, es->field_map.colormap) : 0,
        .field_range_beg = es->field_map.range_beg,
        .field_range_end = es->field_map.range_end,
        .isolines        = use_field ? color_scale_isoline_desc(es->field_isolines, isoline_px_per_point(state)) : md_gl_isolines_t{},
        .roughness       = 0.3f,
        .ior             = 1.5f,
        .shading         = visuals_shading(*state, state->view.param.matrix.curr.view),
    };
}

// The opaque isosurfaces, into the G-buffer with the other opaque geometry
static void draw_isosurfaces_opaque(ApplicationState* state, const IsoMeshSurfaces& meshes) {
    const md_gl_camera_t camera = gl_camera(state->view.param);
    md_gl_surfaces_draw_opaque(state->gl.surfaces, meshes.opaque, md_array_size(meshes.opaque), &camera, &state->gbuffer);
    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
        Representation& rep = state->representation.reps[i];
        if (!isosurfaces_are_raycast(state, rep)) continue;
        md_gl_volume_isosurface_t surfaces[MD_GL_VOLUME_MAX_ISOSURFACES];
        const uint32_t count = isosurfaces_raycast_of(surfaces, rep.electronic_structure, true);
        if (count == 0) continue;
        const md_gl_volume_isosurfaces_desc_t desc = isosurfaces_desc(state, &rep.electronic_structure, surfaces, count);
        md_gl_volumes_draw_isosurfaces_opaque(volume::context(), &desc, &state->gbuffer);
    }
}

// Whether a representation is drawn as a volume, by direct volume rendering
static bool drawn_as_volume(const ApplicationState* state, const Representation& rep) {
    const ElectronicStructureRepresentation& es = rep.electronic_structure;
    return rep.type == RepresentationType::ElectronicStructure && representation_shown(*state, rep) && rep.type_is_valid &&
           es.display == ElectronicStructureDisplay::Volume && es.has_box && es.density_vol.tex_id;
}

static uint64_t iso_meshes_hash(const IsoMeshSurfaces& meshes) {
    uint64_t h = meshes.colors_hash;
    for (const md_gl_surface_t* surfaces : {meshes.opaque, meshes.translucent}) {
        for (size_t i = 0; i < md_array_size(surfaces); ++i) {
            const md_gl_surface_t& s = surfaces[i];
            if (!s.mesh) continue;      // A VdW surface, whose own is in opaque_scene_hash
            const uint64_t mesh[4] = {(uint64_t)(uintptr_t)s.mesh, s.mesh ? s.mesh->version : 0, s.index_offset, s.index_count};
            const float    look[4] = {s.optical_density, s.field_range_beg, s.field_range_end, (float)s.coloring};
            h = md_hash64(mesh, sizeof(mesh), h);
            h = md_hash64(look, sizeof(look), h);
            h = md_hash64(&s.model, sizeof(s.model), h);
            h = md_hash64(&s.color, sizeof(s.color), h);
        }
    }
    return h;
}

static uint64_t volumes_hash(const ApplicationState* state) {
    uint64_t h = 0;
    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
        const Representation& rep = state->representation.reps[i];
        if (!drawn_as_volume(state, rep)) continue;
        const ElectronicStructureRepresentation& es = rep.electronic_structure;
        const uint64_t volume[3] = {es.density_vol.tex_id, volume::data_version(es.density_vol.tex_id), transfer_function_hash(es.volume.tf)};
        h = md_hash64(volume, sizeof(volume), h);
        h = md_hash64(&es.box_to_world, sizeof(es.box_to_world), h);
        h = md_hash64(&es.cuts, sizeof(es.cuts), h);
    }
    return h;
}

static uint64_t translucent_scene_hash(const ApplicationState* state, const IsoMeshSurfaces& meshes) {
    return md_hash64_combine(iso_meshes_hash(meshes), volumes_hash(state));
}

static md_gl_capture_info_t capture_drawn(ApplicationState* state, const raytrace::Tolerance& tolerance, md_gl_capture_fn fn, bool later) {
    const md_gl_capture_desc_t desc = {
        .fn = fn,
        .error = tolerance.error,
        .error_distance = tolerance.error_distance,
        .eye = {tolerance.eye.x, tolerance.eye.y, tolerance.eye.z},
        .copies = true,
        .later = later,
    };
    md_gl_capture_begin(&desc);
    draw_representations_opaque(state);         // which adds to the list what it did for the image
    draw_list(state, &state->gfx.world);
    return md_gl_capture_end();
}

// How coarse the splines are to be: as asked for, or else coarser, until there are not too many triangles
static SceneDetail capture_detail(ApplicationState* state, const raytrace::Tolerance& asked, size_t solids_max) {
    constexpr float  STEP = 1.5f;
    constexpr int    STEPS = 8;                 // to where they are as coarse as they get in any view
    SceneDetail detail = {.asked = asked, .used = asked, .solids_max = solids_max};
    for (int i = 0; ; ++i) {
        const md_gl_capture_info_t info = capture_drawn(state, detail.used, nullptr, false);
        detail.used.error_max = info.error;
        detail.key    = info.detail;
        detail.solids = info.count;
        if (!info.detail || info.count <= solids_max || i == STEPS) break;
        detail.used.error          *= STEP;
        detail.used.error_distance *= STEP;
    }
    return detail;
}

// Not: the isosurfaces raycast through their volume, and fields drawn on planes. Later: only what goes with the atoms, by md_gl_capture_read
static void capture_scene(ApplicationState* state, const IsoMeshSurfaces& meshes, const SceneDetail& detail, bool later) {
    capture_drawn(state, detail.used, raytrace::scene_add, later);
    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
        Representation& rep = state->representation.reps[i];
        if (rep.type == RepresentationType::VdwSurface && representation_shown(*state, rep) && rep.type_is_valid) {
            vdw_surface_capture(rep.vdw, raytrace::scene_add, nullptr);
        }
        if (drawn_as_volume(state, rep) && !later) {
            ElectronicStructureRepresentation& es = rep.electronic_structure;
            raytrace::Volume volume = {
                .values    = es.density_vol.tex_id,
                .transfer  = es_volume_transfer_function(&es),
                .range_beg = es.volume.tf.range_beg,
                .range_end = es.volume.tf.range_end,
                .texture_to_world = es.box_to_world,
            };
            static_assert(ES_MAX_PLANES <= MD_COUNTOF(volume.planes));
            volume.plane_count = es_volume_clip_planes(volume.planes, es);
            raytrace::scene_add_volume(volume);
        }
    }
    if (later) return;
    raytrace::surfaces_read(meshes.opaque,      md_array_size(meshes.opaque))(raytrace::scene_add_mesh);
    raytrace::surfaces_read(meshes.translucent, md_array_size(meshes.translucent))(raytrace::scene_add_mesh);
}

// The electronic structure representations drawn from their volumes, over what the isosurfaces drew into the same
// (HDR) target: a volume display by direct volume rendering of the field through the colour map and alpha ramp of
// each, cut by its planes; a planes display as the field on its planes through the colour map, each of its opacity. True when anything was
// drawn.
static bool draw_representations_volumes(ApplicationState* state, bool target_written, uint32_t distance) {
    // At half the resolution while anything about them moves or changes
    static uint64_t last_seen = 0;
    static int      still = 0;
    if (!lens.on) {
        const auto& m = state->view.param.matrix.curr;
        uint64_t seen = md_hash64(&m.view, sizeof(m.view), volumes_hash(state));
        seen  = md_hash64(&m.proj_no_jitter, sizeof(m.proj_no_jitter), seen);
        still = seen == last_seen && !state->render.atoms_moved ? still + 1 : 0;
        last_seen = seen;
    }
    const bool quickly = !lens.on && still < VOLUMES_STILL_FRAMES;

    bool written = false;
    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
        Representation& rep = state->representation.reps[i];
        if (rep.type != RepresentationType::ElectronicStructure || !representation_shown(*state, rep) || !rep.type_is_valid) continue;
        ElectronicStructureRepresentation& es = rep.electronic_structure;
        const bool slice = es.display == ElectronicStructureDisplay::Planes;
        // the planes evaluated on themselves: each from its image where it is of the plane as it is, else the volume
        const bool on_planes = slice && es_plane_images_supported(state, es);
        if (!(es.display == ElectronicStructureDisplay::Volume || slice) || !es.has_box || (!on_planes && !es.density_vol.tex_id)) continue;
        md_float4_t planes[ES_MAX_PLANES];
        float  slice_opacity[ES_MAX_PLANES];
        uint32_t images[ES_MAX_PLANES];
        md_float4x4_t rect_from_model[ES_MAX_PLANES];
        md_float4_t edges[ES_MAX_PLANES];
        int num_planes = 0;
        if (slice) {
            es_slices_conform(&es);
            const uint32_t rep_id = rep.node.id;
            num_planes = es_volume_slices(planes, slice_opacity, rect_from_model, es);
            bool any = false;
            for (int k = 0; k < num_planes; ++k) {
                images[k] = 0;
                if (on_planes) {
                    const ElectronicStructurePlaneImage& im = es.plane_images[k];
                    const Volume& v = im.img[im.front];
                    if (im.current && v.tex_id) images[k] = v.tex_id;
                }
                // nothing to draw it from yet: its edges only
                if (!images[k] && !es.density_vol.tex_id) slice_opacity[k] = 0.0f;
                edges[k] = es_slice_edge_color(state, rep_id, k, es.slices.items[k].enabled);
                any |= slice_opacity[k] > 0.0f || edges[k].w > 0.0f;
            }
            if (!any) continue;
        } else {
            num_planes = es_volume_clip_planes(planes, es);
        }
        md_gl_volume_slice_t slices[ES_MAX_PLANES];
        for (int k = 0; slice && k < num_planes; ++k) {
            slices[k] = {.plane = planes[k], .rect = rect_from_model[k], .opacity = slice_opacity[k], .image = images[k], .edge = edges[k]};
        }
        const md_gl_volume_desc_t desc = {
            .target = {
                .width    = state->gbuffer.width,
                .height   = state->gbuffer.height,
                .depth    = state->gbuffer.depth,
                .color    = md_gl_gbuffer_radiance(&state->gbuffer),
                .distance = distance,
                .clear    = !(target_written || written),
            },
            .camera            = gl_camera(state->view.param),
            .volume            = es.density_vol.tex_id,
            .model             = es.box_to_world,
            .transfer_function = es_volume_transfer_function(&es),
            .range_beg         = es.volume.tf.range_beg,
            .range_end         = es.volume.tf.range_end,
            .linear            = true,
            .planes            = slice ? nullptr : planes,
            .plane_count       = slice ? 0 : (uint32_t)num_planes,
            .slices            = slice ? slices : nullptr,
            .slice_count       = slice ? (uint32_t)num_planes : 0,
            // a line of 1.5 points (as the outlines drawn over the view), in the target's pixels
            .slice_edge        = 0.75f * ImGui::GetIO().DisplayFramebufferScale.x * (float)state->gbuffer.width / (float)MD_MAX(view_pixels(state).width, 1u),
            .fast              = quickly,
        };
        written |= md_gl_volumes_draw(volume::context(), &desc);
    }
    return written;
}

// distance: of the G-buffer's radiance_depth, or 0
static bool draw_representations_transparent(ApplicationState* state, const IsoMeshSurfaces& meshes, uint32_t distance) {
    MD_ASSERT(state);
    // The isosurfaces drawn as meshes first, then those raycast through their volume over them
    iso_mesh_converged = true;
    bool written = draw_iso_meshes_transparent(state, meshes, distance);

    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
        Representation& rep = state->representation.reps[i];
        if (!isosurfaces_are_raycast(state, rep)) continue;
        ElectronicStructureRepresentation& es = rep.electronic_structure;

#if VIAMD_RECOMPUTE_ORBITAL_PER_FRAME
        flag_representation_as_dirty(&rep);
#endif
#if MD_DEBUG
        // Drawn with the next frame's
        md_gl_list_box(&state->gfx.world, { 0,0,0 }, { 1,1,1 }, &es.density_vol.texture_to_world, 0xFF000000);
#endif

        md_gl_volume_isosurface_t surfaces[MD_GL_VOLUME_MAX_ISOSURFACES];
        const uint32_t count = isosurfaces_raycast_of(surfaces, es, false);
        if (count == 0) continue;
        md_gl_volume_isosurfaces_desc_t desc = isosurfaces_desc(state, &es, surfaces, count);
        desc.target.color = md_gl_gbuffer_radiance(&state->gbuffer);
        desc.target.clear = !written;
        written |= md_gl_volumes_draw_isosurfaces(volume::context(), &desc);
    }
    return draw_representations_volumes(state, written, distance) || written;
}

static void draw_representations_marks(ApplicationState* state) {
    const float max_bond_length = bond_length_limit(state);

    // In the copies as the opaque pass draws them (the periodic images, an assembly), so the selected and highlighted
    // atoms show in them too. The same batches: their depth tells the marks in view from those behind it. And the glyph
    // hovered, in a window or in the view.
    const bool     glyph_ui    = state->glyph_hover_ui.rep_id != 0;
    const uint32_t glyph_rep   = glyph_ui ? state->glyph_hover_ui.rep_id : state->glyph_hover.rep_id;
    const uint32_t glyph_point = glyph_ui ? state->glyph_hover_ui.point  : state->glyph_hover.point;
    md_array(md_gl_batch_t) batches = 0;
    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) {
        Representation& rep = state->representation.reps[i];
        if (!representation_shown(*state, rep) || !rep.type_is_valid) continue;
        if (rep.type <= RepresentationType::Cartoon || rep.type == RepresentationType::Bonds) {
            place_representation(&batches, state, rep, max_bond_length);
        } else if (rep.type == RepresentationType::Glyphs && rep.node.id == glyph_rep) {
            glyphs_set_highlight(&rep.glyphs, glyph_point);
            md_gl_batch_t batch;
            if (glyphs_batch(&batch, rep.glyphs, 0)) md_array_push(batches, batch, frame_alloc);
        }
    }

    const md_gl_frame_t frame = main_frame(state, batches, false);
    md_gl_draw_marks(&frame);
}
