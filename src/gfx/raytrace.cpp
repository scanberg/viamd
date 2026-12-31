#include "raytrace.h"

#include <task_system.h>

#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_sphere_union.h>
#include <core/md_os.h>

#include <vector>

namespace raytrace {

static struct {
    md_gl_rt_t* rt = nullptr;
    bool failed = false;
} gl;

// What is to be traced
static struct {
    md_gl_rt_scene_t* scene = nullptr;
    std::vector<Volume> volumes;
    Tolerance tolerance = {};
    md_tick_t began = 0;
    float build_ms = 0.0f;
    size_t solids = 0;
    task_system::Job making;
    bool  made = false;         // or being made
    bool  ok = false;
} next;

// The meshes of a scene that follows the atoms, which are made anew only every few frames, and the next ones
static struct {
    md_gl_rt_scene_t *scene = nullptr, *next = nullptr;
    md_gl_rt_surfaces_t* read = nullptr;
    task_system::Job making;
    bool made = false;
} followed;

static float build_ms = 0.0f;   // Of what is traced

// The scenes are filled on this thread, and built on one of the pool at a time
static md_allocator_i* scene_alloc() { return md_get_heap_allocator(); }

static md_gl_rt_t* rt() {
    if (!gl.rt && !gl.failed) {
        gl.rt = md_gl_rt_create();
        gl.failed = !gl.rt;
    }
    return gl.rt;
}

const md_gl_rt_info_t& scene_info() {
    static const md_gl_rt_info_t none = {};
    return gl.rt ? *md_gl_rt_info(gl.rt) : none;
}

float scene_build_ms() { return build_ms; }

bool scene_fits(size_t solid_count) {
    return solid_count <= md_gl_rt_solids_max();
}

void scene_begin() {
    next.making.cancel_and_wait();
    if (next.made) scene_drop();
    if (!next.scene) next.scene = md_gl_rt_scene_create(scene_alloc());
    md_gl_rt_scene_clear(next.scene);
    next.volumes.clear();
    next.solids = 0;
    next.began = md_tick_now();
}

// Its memory too, but for one that follows the atoms, which begins again
void scene_drop() {
    next.making.cancel_and_wait();
    md_gl_rt_scene_destroy(next.scene);
    next.scene = nullptr;
    next.volumes.clear();
    next.made = next.ok = false;
}

void scene_add(void*, const md_gl_solid_t* solids, size_t count, const md_gl_copies_t* copies) {
    md_gl_rt_scene_add(next.scene, solids, count, copies);
    next.solids += count;
}

void scene_add_surfaces(const md_gl_surface_t* surfaces, size_t count) {
    md_gl_rt_surfaces_t* read = md_gl_rt_surfaces_read(surfaces, count);
    md_gl_rt_surfaces_add(next.scene, read, task_system::executor());
    md_gl_rt_surfaces_free(read);
    for (size_t i = 0; i < count; ++i) next.solids += surfaces[i].index_count / 3;
}

void scene_add_spheres(const md_gl_rt_spheres_t& spheres) {
    md_gl_rt_scene_add_spheres(next.scene, &spheres);
    next.solids += spheres.surface->count;
}

void scene_add_volume(const Volume& volume) {
    next.volumes.push_back(volume);
}

void scene_end(const Tolerance& tolerance) {
    next.tolerance = tolerance;
    next.made = true;
    next.ok   = false;
    if (!scene_fits(next.solids)) return;
    next.making.start({}, [] {
        next.ok = md_gl_rt_scene_build(next.scene, MD_GL_RT_BUILD_BEST, task_system::executor());
        next.build_ms = (float)md_tick_to_milliseconds(md_tick_now() - next.began);
    });
}

bool scene_made(bool wait) {
    if (wait) next.making.wait();
    return !next.making.running();
}

static void scene_set(const md_gl_rt_scene_t* const* scenes, size_t count, const Tolerance& tolerance, bool often) {
    md_gl_rt_tree_t tree;
    md_gl_rt_tree_init(&tree, scenes, count, md_get_heap_allocator());
    md_gl_rt_set_scene(rt(), &tree, &tolerance, often);
    md_gl_rt_tree_free(&tree, md_get_heap_allocator());
}

void scene_take() {
    next.making.wait();
    if (rt()) {
        if (next.ok) {
            md_gl_rt_set_volumes(rt(), next.volumes.data(), next.volumes.size(), task_system::executor());
            scene_set(&next.scene, 1, next.tolerance, false);
            build_ms = next.build_ms;
            const md_gl_rt_info_t& info = scene_info();
            MD_LOG_DEBUG("Ray tracing: %zu spheres, %zu capsules, %zu triangles (%zu translucent), %zu copies, %zu volumes (%.1f MB), %.1f ms", info.scene.spheres,
                         info.scene.capsules, info.scene.triangles, info.scene.translucent, info.scene.copies, info.volumes, (double)info.bytes / (1024.0 * 1024.0), build_ms);
        } else {
            md_gl_rt_set_scene(rt(), nullptr, nullptr, false);
        }
    }
    scene_drop();
    followed.making.cancel_and_wait();
    md_gl_rt_scene_destroy(followed.scene);
    followed.scene = nullptr;
}

void surfaces_follow(const md_gl_surface_t* surfaces, size_t count) {
    followed.making.cancel_and_wait();
    md_gl_rt_surfaces_free(followed.read);
    followed.read = md_gl_rt_surfaces_read(surfaces, count);
    if (!followed.next) followed.next = md_gl_rt_scene_create(scene_alloc());
    followed.made = false;
    followed.making.start({}, [] {
        md_gl_rt_scene_clear(followed.next);
        md_gl_rt_surfaces_add(followed.next, followed.read, task_system::executor());
        followed.made = md_gl_rt_scene_build(followed.next, MD_GL_RT_BUILD_QUICK, task_system::executor());
    });
}

void scene_follow(const Tolerance& tolerance) {
    followed.making.wait();
    if (followed.made) {
        std::swap(followed.scene, followed.next);
        followed.made = false;
        md_gl_rt_surfaces_free(followed.read);
        followed.read = nullptr;
    }
    if (!rt() || !md_gl_rt_scene_build(next.scene, MD_GL_RT_BUILD_QUICK, task_system::executor())) return;
    const md_gl_rt_scene_t* const scenes[2] = {followed.scene, next.scene};
    scene_set(scenes, 2, tolerance, true);
}

bool between_parts() { return md_gl_rt_between_parts(gl.rt); }

Light trace(const Desc& desc) { return md_gl_rt_trace(rt(), &desc); }

void shade_layers(const Light& light, uint32_t radiance) { md_gl_rt_shade_layers(gl.rt, &light, radiance); }

void restart(int first_sample) { md_gl_rt_restart(gl.rt, first_sample); }

void drop_beside() { md_gl_rt_drop_beside(gl.rt); }

void shutdown() {
    scene_drop();
    followed.making.cancel_and_wait();
    md_gl_rt_surfaces_free(followed.read);
    md_gl_rt_scene_destroy(followed.scene);
    md_gl_rt_scene_destroy(followed.next);
    followed.read  = nullptr;
    followed.scene = followed.next = nullptr;
    followed.made  = false;
    md_gl_rt_destroy(gl.rt);
    gl = {};
}

}  // namespace raytrace
