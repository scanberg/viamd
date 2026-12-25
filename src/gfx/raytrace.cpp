#include "raytrace.h"

#include <gfx/gl.h>
#include <gfx/gl_utils.h>
#include <gfx/in_parts.h>
#include <gfx/profiler.h>
#include <gfx/view_param.h>

#include <core/md_common.h>
#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_os.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include <algorithm>
#include <atomic>
#include <functional>
#include <future>
#include <mutex>
#include <vector>

#include <shaders.inl>

namespace raytrace {

static constexpr md_str_t v_shader_src_fs_triangle = MD_STR_LIT(R"(
#version 410 core
void main() {
    gl_Position = vec4(vec2(gl_VertexID & 1, gl_VertexID >> 1) * 4.0 - 1.0, 0.0, 1.0);
}
)");

// A texture over a buffer
struct Buffer {
    GLuint buf = 0;
    GLuint tex = 0;
    size_t size = 0;        // of its memory, more than is in it where it is given again and again (upload)
};

// Render targets of the size of the G-buffer
struct Pair {
    GLuint light = 0;
    GLuint visibility = 0;
    GLuint fbo = 0;
};

// Of the light of the translucent
struct Layers {
    GLuint light = 0;           // The sums (RGBA32F)
    GLuint reference = 0;
    GLuint features = 0;
    GLuint result = 0;          // What their image is to be scaled by, less 1 (RGBA16F)
    GLuint fbo = 0;
    GLuint fbo_result = 0;
    GLuint fbo_carry = 0;       // Three textures of others
    GLuint fbo_look = 0;        // Another one
};

// The pixels the light is found for: those of the G-buffer, or while the view moves one in so many along either side
struct Grid {
    int    scale = 1;
    int    width = 0, height = 0;
    GLuint depth = 0, normal = 0;   // Of the surfaces, 0: those of the G-buffer
    GLuint fbo_surfaces = 0;
    Pair   sum;                 // Of the samples (RGBA32F)
    Pair   means;               // (RGBA16F, as the rest)
    Pair   guide;               // The first RGBA32F, as it has a depth
    Pair   result;
    Layers layers;
    GLuint surface = 0;         // Of the view the sums are of, for the next one (RG32UI): written with their beginning
    GLuint fbo_begin = 0;       // The sums and it
    struct {
        md_float4x4_t view, proj, proj_no_jitter;
        md_float3_t light_dir;  // World space
        float near;
    } last;                     // That view
};

static struct {
    bool   failed = false;
    GLuint vao = 0;
    GLuint trace[2][2][VOLUMES_MAX + 1][3] = {};    // With copies, translucent faces, so many volumes, of the layers, only what these are: made when first used
    GLuint mean = 0;
    GLuint fit = 0;
    GLuint resolve = 0;
    GLuint carry = 0;
    GLuint begin = 0;
    GLuint shrink = 0;
    GLuint enlarge = 0;
    GLuint layers_mean = 0;
    GLuint layers_fit = 0;
    GLuint layers_apply = 0;
    GLuint layers_enlarge = 0;
    GLuint layers_carry = 0;
    GLuint layers_begin = 0;
    GLuint beside = 0;
    GLuint fbo = 0;             // Of a target of others
    bool   rehearsing = false;  // Draws beside the targets (rehearse)
    bool   rehearsed[2][2][VOLUMES_MAX + 1] = {};   // For scenes of the kinds of 'trace'

    Buffer nodes, children, solids, normals;

    int    width = 0, height = 0;
    Grid   grids[GRID_SCALE_MAX];   // Of all pixels, and the coarse ones: made when first used. Each its own, so that the samples go along
                                // from one to another
    Grid*  grid = nullptr;      // The one the samples are in
    Grid*  shown = nullptr;     // The one the result is of: until there is one of a view that stands still, that of the coarse grid
    Pair   of_beside;           // The result of a view beside that (Desc::beside), made when first used

    uint64_t key = 0;           // Of what the samples are of
    uint64_t lit_key = 0;       // The same but for the view
    int    first = 0;           // Where the samples go on in their sequence, over all views
    int    turn = 0;            // The part next to have samples while the view moves
    bool   lit = false;         // There is a result, of this view
    int    samples = 0;         // Of each pixel, those carried over from other views not among them
    int    part = 0;            // Those of parts [0, part) have more, which are not counted until all have
    int    parts = 1;
    int    part_samples = 1;
    uint64_t resolved = 0;      // What the result is of, and of how many samples
    int    resolved_samples = 0;
} gl;

// ### HIERARCHY ###

struct Box {
    float min[3] = {FLT_MAX, FLT_MAX, FLT_MAX};
    float max[3] = {-FLT_MAX, -FLT_MAX, -FLT_MAX};

    void add(const Box& b) {
        for (int k = 0; k < 3; ++k) {
            min[k] = MD_MIN(min[k], b.min[k]);
            max[k] = MD_MAX(max[k], b.max[k]);
        }
    }
    float half_area() const {
        const float x = max[0] - min[0], y = max[1] - min[1], z = max[2] - min[2];
        return x < 0.0f ? 0.0f : x * y + y * z + z * x;
    }
};

// As a Box, in the form that processors take
struct Extent {
    float min[4] = {FLT_MAX, FLT_MAX, FLT_MAX, FLT_MAX};
    float max[4] = {-FLT_MAX, -FLT_MAX, -FLT_MAX, -FLT_MAX};

    void add(const Extent& e) {
        for (int k = 0; k < 4; ++k) min[k] = MD_MIN(min[k], e.min[k]);
        for (int k = 0; k < 4; ++k) max[k] = MD_MAX(max[k], e.max[k]);
    }
    void add(const float p[4]) {
        for (int k = 0; k < 4; ++k) min[k] = MD_MIN(min[k], p[k]);
        for (int k = 0; k < 4; ++k) max[k] = MD_MAX(max[k], p[k]);
    }
    float half_area() const {
        const float x = max[0] - min[0], y = max[1] - min[1], z = max[2] - min[2];
        return x < 0.0f ? 0.0f : x * y + y * z + z * x;
    }
    Box box() const { return {{min[0], min[1], min[2]}, {max[0], max[1], max[2]}}; }
};

struct Item {
    Extent   box;
    float    center[4] = {};
    uint32_t solid = 0;
};

struct Node {
    Box box[2];
    int child[2];       // A node, or a leaf: ~(first solid << 3 | count - 1)
};

static constexpr uint32_t LEAF_SIZE = 2;
static constexpr uint32_t LEAF_SIZE_MAX = 7;            // What the code of a leaf holds, but for that of the door to a copy:
static constexpr uint32_t DOOR = 7;                     // ~(its node << 3 | DOOR), as raytrace.frag (top_of)
static constexpr uint32_t THREAD_ITEMS = 6000;          // Half of a node with more is built on another thread
static constexpr int      THREAD_DEPTH = 5;
static constexpr int      STACK_SIZE = 48;              // As raytrace.frag, without copies

static int leaf_code(uint32_t first, uint32_t count) {
    return ~(int)(first << 3 | (count - 1));
}

// Of items next to each other: the box about them, and about their centers
struct Group {
    Extent   box, centers;
    uint32_t count = 0;

    void add(const Item& item) {
        box.add(item.box);
        centers.add(item.center);
        ++count;
    }
    void add(const Group& r) {
        box.add(r.box);
        centers.add(r.centers);
        count += r.count;
    }
};

// Of the items from first on, which are those of all: appends its nodes and returns its code. By the surface area heuristic over
// bins (Wald 2007), along the longest axis alone where there are many. A node comes before what is below it. single: one to a leaf
static int build(std::vector<Node>& nodes, Item* items, uint32_t first, const Group& all, int depth, bool single = false) {
    const uint32_t count = all.count;
    if (count <= (single ? 1 : LEAF_SIZE)) return leaf_code(first, count);

    constexpr int      BINS = 16;
    constexpr uint32_t FEW = 32, MANY = 128, PART = 16384;
    const int bins = count < FEW ? BINS / 2 : BINS;
    const auto bin_of = [&](const Item& item, int axis, float scale) {
        return MD_CLAMP((int)((item.center[axis] - all.centers.min[axis]) * scale), 0, bins - 1);
    };

    float extent[3];
    int   longest = 0;
    for (int k = 0; k < 3; ++k) {
        extent[k] = all.centers.max[k] - all.centers.min[k];
        if (extent[k] > extent[longest]) longest = k;
    }

    float best = FLT_MAX;
    int   axis = -1, split = 0;
    Group half[2];
    for (int k = 0; k < 3; ++k) {
        if (extent[k] < 1.0e-6f || (count > MANY && k != longest)) continue;
        const float scale = (float)bins * 0.9999f / extent[k];
        Group bin[BINS];
        if (count < 2 * PART) {
            for (uint32_t i = first; i < first + count; ++i) bin[bin_of(items[i], k, scale)].add(items[i]);
        } else {
            std::mutex mutex;
            in_parts(count, PART, [&](size_t beg, size_t end) {
                Group some[BINS];
                for (size_t i = first + beg; i < first + end; ++i) some[bin_of(items[i], k, scale)].add(items[i]);
                const std::lock_guard<std::mutex> lock(mutex);
                for (int b = 0; b < bins; ++b) bin[b].add(some[b]);
            });
        }
        Group above[BINS], below;       // above: from this one on
        above[bins - 1] = bin[bins - 1];
        for (int b = bins - 2; b > 0; --b) {
            above[b] = bin[b];
            above[b].add(above[b + 1]);
        }
        for (int b = 0; b < bins - 1; ++b) {
            below.add(bin[b]);
            if (below.count == 0 || below.count == count) continue;
            const float cost = below.box.half_area() * (float)below.count + above[b + 1].box.half_area() * (float)above[b + 1].count;
            if (cost < best) {
                best = cost;
                axis = k;
                split = b;
                half[0] = below;
                half[1] = above[b + 1];
            }
        }
    }

    if (axis >= 0) {
        const float whole = all.box.half_area();
        if (!single && count <= LEAF_SIZE_MAX && best + whole >= whole * (float)count) return leaf_code(first, count);
        const float scale = (float)bins * 0.9999f / extent[axis];
        std::partition(items + first, items + first + count, [&](const Item& item) { return bin_of(item, axis, scale) <= split; });
    } else {
        // All centers in one place: any half
        for (uint32_t i = 0; i < count; ++i) half[i >= count / 2].add(items[first + i]);
    }

    const size_t self = nodes.size();
    const uint32_t mid = first + half[0].count;
    Node node = {{half[0].box.box(), half[1].box.box()}};
    nodes.push_back(node);

    if (depth < THREAD_DEPTH && count > THREAD_ITEMS) {
        std::vector<Node> other;
        auto second = std::async(std::launch::async, [&] {
            other.reserve(half[1].count);
            return build(other, items, mid, half[1], depth + 1, single);
        });
        node.child[0] = build(nodes, items, first, half[0], depth + 1, single);
        node.child[1] = second.get();
        const int base = (int)nodes.size();
        for (Node& n : other) {
            for (int& c : n.child) c += c >= 0 ? base : 0;
        }
        node.child[1] += node.child[1] >= 0 ? base : 0;
        nodes.insert(nodes.end(), other.begin(), other.end());
    } else {
        node.child[0] = build(nodes, items, first, half[0], depth + 1, single);
        node.child[1] = build(nodes, items, mid, half[1], depth + 1, single);
    }
    nodes[self] = node;
    return (int)self;
}

// As the shader has it: twice as wide, so that a ray takes half the steps
struct WideNode {
    Box box[4];
    int child[4] = {NOTHING, NOTHING, NOTHING, NOTHING};

    static constexpr int NOTHING = INT32_MAX;
};

// Appends the node and those below it, each with its children and, for the largest of them, theirs in its place. Returns how
// deep it is
static int widen(std::vector<WideNode>& wide, const std::vector<Node>& nodes, int node) {
    WideNode w;
    int count = 0;
    const auto add = [&](int at, const Node& n, int c) {
        w.box[at]   = n.box[c];
        w.child[at] = n.child[c];
    };
    add(count++, nodes[(size_t)node], 0);
    add(count++, nodes[(size_t)node], 1);
    while (count < 4) {
        int largest = -1;
        for (int i = 0; i < count; ++i) {
            if (w.child[i] >= 0 && (largest < 0 || w.box[i].half_area() > w.box[largest].half_area())) largest = i;
        }
        if (largest < 0) break;
        const Node& n = nodes[(size_t)w.child[largest]];
        add(largest, n, 0);
        add(count++, n, 1);
    }
    const size_t self = wide.size();
    wide.push_back(w);
    int depth = 0;
    for (int i = 0; i < count; ++i) {
        if (w.child[i] < 0) continue;
        wide[self].child[i] = (int)wide.size();
        const int below = widen(wide, nodes, w.child[i]);       // (not within MD_MAX, which would do it twice)
        depth = MD_MAX(depth, below);
    }
    return depth + 1;
}

// Whether every way through it ends: each node below its parent, each leaf within the solids. A shader in a loop hangs the GPU
static bool valid(const std::vector<WideNode>& nodes, size_t solid_count) {
    for (size_t i = 0; i < nodes.size(); ++i) {
        for (int c : nodes[i].child) {
            if (c == WideNode::NOTHING) continue;
            if (c >= 0) {
                if ((size_t)c <= i || (size_t)c >= nodes.size()) return false;
            } else {
                if ((size_t)(~c >> 3) + (size_t)(~c & 7) >= solid_count) return false;
            }
        }
    }
    return true;
}

// What a triangle has beside its solid where it is of a mesh
struct Face {
    uint32_t normals[3];        // Octahedral, two times 16 bits
    uint32_t code;              // 0: opaque, else the opacity, of 255, and the medium << 8
};

// How the solids are grouped, wherever they are
struct Hierarchy {
    std::vector<uint32_t> order;        // The solids, from leaf to leaf
    std::vector<int>      children;     // Four of each node, as WideNode has them
    float cost = 0.0f;                  // Of what it was made for (fit), 0: not known yet
    size_t count = 0, nodes = 0;        // Those that are not of solids set aside (set_aside), 0: all
};

// The nodes of a part of the scene among those of all: where its own begin, and its solids
static void place(std::vector<int>& to, const std::vector<int>& children, size_t node, size_t solid) {
    const size_t at = to.size();
    to.resize(at + children.size());
    for (size_t i = 0; i < children.size(); ++i) {
        const int child = children[i];
        to[at + i] = child == WideNode::NOTHING ? child : child >= 0 ? child + (int)node : ~(~child + ((int)solid << 3));
    }
}

static Box solid_box(const md_gl_solid_t& s) {
    const float reach = fabsf(s.radius) + 1.0e-4f;
    Box box;
    for (int k = 0; k < 3; ++k) {
        // A sphere has its center for all three, a capsule its second point for the last
        box.min[k] = MD_MIN(s.p0[k], MD_MIN(s.p1[k], s.p2[k])) - reach;
        box.max[k] = MD_MAX(s.p0[k], MD_MAX(s.p1[k], s.p2[k])) + reach;
    }
    return box;
}

static Item item_of(const Box& box, size_t solid) {
    Item item = {.solid = (uint32_t)solid};
    for (int k = 0; k < 3; ++k) {
        item.box.min[k] = box.min[k];
        item.box.max[k] = box.max[k];
        item.center[k]  = 0.5f * (box.min[k] + box.max[k]);
    }
    return item;
}

static Hierarchy group(const std::vector<md_gl_solid_t>& solids) {
    const size_t count = solids.size();
    std::vector<Item> items(count);
    Group all;
    std::mutex mutex;
    in_parts(count, 16384, [&](size_t first, size_t last) {
        Group some;
        for (size_t i = first; i < last; ++i) {
            items[i] = item_of(solid_box(solids[i]), i);
            some.add(items[i]);
        }
        const std::lock_guard<std::mutex> lock(mutex);
        all.add(some);
    });
    std::vector<WideNode> nodes;
    {
        std::vector<Node> narrow;
        narrow.reserve(count);
        const int root = build(narrow, items.data(), 0, all, 0);
        if (root >= 0) {
            nodes.reserve(narrow.size() / 2 + 1);
            const int depth = widen(nodes, narrow, root);
            // At most three are put aside at each. Too deep a scene is missing things, and does not break
            if (depth * 3 > STACK_SIZE) MD_LOG_DEBUG("Ray tracing: %i levels, a stack of %i", depth, STACK_SIZE);
        } else {
            nodes.emplace_back();
            nodes[0].child[0] = root;
        }
    }
    if (!valid(nodes, count)) {
        MD_LOG_ERROR("Ray tracing: the hierarchy is broken");
        MD_ASSERT(false);
        return {};
    }
    Hierarchy h;
    h.order.resize(count);
    for (size_t i = 0; i < count; ++i) h.order[i] = items[i].solid;
    h.children.resize(nodes.size() * 4);
    for (size_t i = 0; i < nodes.size(); ++i) memcpy(&h.children[i * 4], nodes[i].child, sizeof(nodes[i].child));
    return h;
}

// Of solids of about the same size, spread evenly, as the triangles of a mesh are: in the order of a Morton curve, split where it
// changes sides (Lauterbach 2009). In a tenth of the time, for a scene of a few frames: rays take a fifth longer through it
static Hierarchy group_quickly(const std::vector<md_gl_solid_t>& solids) {
    struct Key { uint32_t at, solid; };
    struct Range { uint32_t first, last; };
    constexpr int CELLS_SHIFT = 21, CELLS = 1 << (30 - CELLS_SHIFT);      // Of the curve, each of which is sorted and grouped by itself
    const size_t count = solids.size();
    const auto center = [&](size_t i, int k) { return solids[i].p0[k] + solids[i].p1[k] + solids[i].p2[k]; };

    Box all;
    std::mutex mutex;
    in_parts(count, 16384, [&](size_t first, size_t last) {
        Box box;
        for (size_t i = first; i < last; ++i) for (int k = 0; k < 3; ++k) {
            box.min[k] = MD_MIN(box.min[k], center(i, k));
            box.max[k] = MD_MAX(box.max[k], center(i, k));
        }
        const std::lock_guard<std::mutex> lock(mutex);
        all.add(box);
    });
    const float extent = MD_MAX(MD_MAX(all.max[0] - all.min[0], all.max[1] - all.min[1]), MD_MAX(all.max[2] - all.min[2], 1.0e-6f));

    std::vector<Key> found(count), keys(count);
    in_parts(count, 16384, [&](size_t first, size_t last) {
        for (size_t i = first; i < last; ++i) {
            uint32_t at = 0;
            for (int k = 0; k < 3; ++k) {
                uint32_t x = (uint32_t)((center(i, k) - all.min[k]) / extent * 1023.0f);
                x = (x | x << 16) & 0x030000FF;
                x = (x | x << 8)  & 0x0300F00F;
                x = (x | x << 4)  & 0x030C30C3;
                x = (x | x << 2)  & 0x09249249;
                at |= x << k;
            }
            found[i] = {at, (uint32_t)i};
        }
    });
    uint32_t cell_first[CELLS + 1] = {}, where[CELLS];
    for (const Key& key : found) cell_first[(key.at >> CELLS_SHIFT) + 1] += 1;
    for (int c = 0; c < CELLS; ++c) cell_first[c + 1] += cell_first[c];
    memcpy(where, cell_first, sizeof(where));
    for (const Key& key : found) keys[where[key.at >> CELLS_SHIFT]++] = key;

    Hierarchy h;
    h.order.resize(count);
    const auto split = [&](const Range& r) {
        const uint32_t differ = keys[r.first].at ^ keys[r.last - 1].at;
        if (differ == 0) return (r.first + r.last) / 2;
        const uint32_t bit = 1u << (31 - md_clz32(differ));
        return (uint32_t)(std::partition_point(keys.begin() + r.first, keys.begin() + r.last, [&](const Key& key) { return (key.at & bit) == 0; }) - keys.begin());
    };
    // The nodes of a range, in the order they are to be in, those of a range that is whole by those of it
    const auto group_range = [&](const auto& self, std::vector<int>& children, const Range& r, const auto& whole) -> void {
        const size_t node = children.size();
        children.resize(node + 4, WideNode::NOTHING);
        Range parts[4] = {r};
        int   n = 1;
        for (; n < 4; ++n) {
            int largest = -1;
            for (int i = 0; i < n; ++i) {
                const uint32_t size = parts[i].last - parts[i].first;
                if (size > LEAF_SIZE && !whole(parts[i]) && (largest < 0 || size > parts[largest].last - parts[largest].first)) largest = i;
            }
            if (largest < 0) break;
            const Range p = parts[largest];
            const uint32_t middle = split(p);
            for (int i = n; i > largest + 1; --i) parts[i] = parts[i - 1];
            parts[largest]     = {p.first, middle};
            parts[largest + 1] = {middle, p.last};
        }
        for (int i = 0; i < n; ++i) {
            const uint32_t size = parts[i].last - parts[i].first;
            const int child = (int)(children.size() / 4);
            children[node + (size_t)i] = size <= LEAF_SIZE ? leaf_code(parts[i].first, size) : child;
            if (size <= LEAF_SIZE) continue;
            if (const std::vector<int>* of = whole(parts[i])) place(children, *of, (size_t)child, 0);
            else self(self, children, parts[i], whole);
        }
    };
    const auto cell_of = [&](const Range& r) { return keys[r.first].at >> CELLS_SHIFT; };

    std::vector<int> cells[CELLS];
    std::atomic<int> next_cell = 0;
    in_parts(8, count < 16384 ? 8 : 1, [&](size_t, size_t) {
        for (int c; (c = next_cell++) < CELLS;) {
            const Range r = {cell_first[c], cell_first[c + 1]};
            if (r.first == r.last) continue;
            std::sort(keys.begin() + r.first, keys.begin() + r.last, [](const Key& a, const Key& b) { return a.at < b.at || (a.at == b.at && a.solid < b.solid); });
            for (uint32_t i = r.first; i < r.last; ++i) h.order[i] = keys[i].solid;
            if (r.last - r.first > LEAF_SIZE) group_range(group_range, cells[c], r, [](const Range&) { return (const std::vector<int>*)nullptr; });
        }
    });
    h.children.reserve(count * 2);
    if (count > 0) {
        group_range(group_range, h.children, {0, (uint32_t)count}, [&](const Range& r) -> const std::vector<int>* {
            const uint32_t c = cell_of(r);
            return r.first == cell_first[c] && r.last == cell_first[c + 1] && !cells[c].empty() ? &cells[c] : nullptr;
        });
    }
    return h;
}

// As the shaders read it
struct Texels {
    std::vector<float> nodes;           // The least of the four along each axis, then the most
    std::vector<float> solids;          // In the order of the leaves
};

static Box node_box(const std::vector<float>& texels, size_t node) {
    const float* t = &texels[node * 24];
    Box box;
    for (int k = 0; k < 3; ++k) for (int c = 0; c < 4; ++c) {
        box.min[k] = MD_MIN(box.min[k], t[k * 8 + c]);
        box.max[k] = MD_MAX(box.max[k], t[k * 8 + c + 4]);
    }
    return box;
}

// The boxes about the solids where they are, from the leaves up. Returns about what a ray takes: how large the nodes are, to all of it
static float fit(Texels& texels, const Hierarchy& h, const std::vector<md_gl_solid_t>& solids, const std::vector<Face>& faces) {
    const size_t count = h.order.size(), node_count = h.children.size() / 4;
    texels.solids.resize(count * 12);
    texels.nodes.resize(node_count * 24);
    in_parts(count, 8192, [&](size_t first, size_t last) {
        for (size_t i = first; i < last; ++i) {
            // The colors as numbers: their bits as a float may be none, which need not come through
            const md_gl_solid_t& s = solids[h.order[i]];
            const uint32_t code = s.radius != 0.0f ? s.color1 & 0xFFFFFF : h.order[i] < faces.size() ? faces[h.order[i]].code : 0;
            const float t[12] = {s.p0[0], s.p0[1], s.p0[2], s.radius,
                                 s.p1[0], s.p1[1], s.p1[2], (float)(s.color0 & 0xFFFFFF),
                                 s.p2[0], s.p2[1], s.p2[2], (float)code};
            memcpy(&texels.solids[i * 12], t, sizeof(t));
        }
    });

    // What is below a node comes right after it. So many of them that are apart from each other, and those above them after that
    struct Range { size_t first, last; };
    std::vector<Range>  apart = {{0, node_count}};
    std::vector<size_t> above;
    while (apart.size() < 64) {
        size_t largest = 0;
        for (size_t i = 1; i < apart.size(); ++i) if (apart[i].last - apart[i].first > apart[largest].last - apart[largest].first) largest = i;
        const Range r = apart[largest];
        if (r.last - r.first < 256) break;
        above.push_back(r.first);
        size_t end = r.last;
        apart[largest] = {r.last, r.last};
        for (int c = 3; c >= 0; --c) {
            const int child = h.children[r.first * 4 + (size_t)c];
            if (child < 0 || child == WideNode::NOTHING) continue;
            apart.push_back({(size_t)child, end});
            end = (size_t)child;
        }
    }
    const auto node_fit = [&](size_t i) {
        float  area = 0.0f;
        float* t = &texels.nodes[i * 24];
        for (size_t c = 0; c < 4; ++c) {
            const int child = h.children[i * 4 + c];
            Box box;
            if (child == WideNode::NOTHING) {
                // None: nothing is within it
            } else if (child >= 0) {
                box = node_box(texels.nodes, (size_t)child);
                area += box.half_area();
            } else {
                const size_t first = (size_t)(~child >> 3), last = first + (size_t)(~child & 7);
                for (size_t k = first; k <= last; ++k) box.add(solid_box(solids[h.order[k]]));
                area += box.half_area() * (float)(last - first + 1);
            }
            for (size_t k = 0; k < 3; ++k) {
                t[k * 8 + c]     = box.min[k];
                t[k * 8 + c + 4] = box.max[k];
            }
        }
        return (double)area;
    };
    std::vector<double> areas(apart.size(), 0.0);
    in_parts(apart.size(), node_count < 2048 ? apart.size() : 1, [&](size_t first, size_t last) {
        for (size_t a = first; a < last; ++a) {
            double area = 0.0;
            for (size_t i = apart[a].last; i-- > apart[a].first;) area += node_fit(i);
            areas[a] = area;
        }
    });
    double area = 0.0;
    for (double a : areas) area += a;
    // Those above were found from the top down
    std::sort(above.begin(), above.end());
    for (size_t i = above.size(); i-- > 0;) area += node_fit(above[i]);
    return (float)(area / (double)MD_MAX(node_box(texels.nodes, 0).half_area(), 1.0e-6f));
}

// ### THE SCENE ###

struct Scene {
    SceneInfo info;
    std::vector<float>  densities = {0.0f};     // Of the media
    std::vector<Volume> volumes;
    GLuint    bounds[VOLUMES_MAX] = {};
    Box       volumes_box;                      // Around them,
    Box       layers;                           // and all else light passes through
    Tolerance tolerance;
    bool      valid = false;
    // The meshes come first, grouped by themselves: they stay as they are where the rest goes with the atoms (scene_follow). 0: there
    // are none
    size_t mesh_nodes = 0, mesh_solids = 0;
    Box    mesh_box;
    bool   together = false;    // The solids that are not in copies are among them: faster for the rays, but not to follow the atoms
    int    root = 0;            // Where a ray begins
};

// The solids that are where they are, or those that are in the same copies: these are there once, where they are given, and grouped by
// themselves
struct Model {
    std::vector<md_float4x4_t> copies;          // The transforms from there
    std::vector<md_gl_solid_t> solids;          // As they are given. Of what is traced: where they were as they were grouped, or fit
                                                // since, empty if that is not known
    Hierarchy hierarchy;
    Texels    texels;
};

// The meshes among what is given, by themselves
struct Meshes {
    std::vector<md_gl_solid_t> solids;
    std::vector<Face>  faces;                   // Of each, then as they are grouped
    std::vector<float> densities = {0.0f};      // Of the media
    size_t translucent = 0;
    Box    layers;                              // Around those
    size_t count = 0;
    Hierarchy hierarchy;
    Texels    texels;
    std::vector<Face>  ordered;
    bool make(bool quickly = false);
    void clear();
};

static Scene scene;                             // What is traced,
static std::vector<Model> models;               // but for the meshes: the first is of what is not in copies

// As it follows the atoms (scene_follow)
static struct Followed {
    struct Grouping {
        Hierarchy hierarchy;
        std::vector<md_gl_solid_t> solids;
    };
    std::future<Grouping> grouping;             // Another one, of where the solids of one of them are by now,
    size_t model = 0;                           // which,
    bool   other = false;                       // or were in a scene that is gone
    std::future<Meshes> meshes;                 // Other ones in the place of those there are (meshes_follow),
    Meshes meshes_done;                         // and those that were, for their memory: getting it anew takes as long as filling it
} followed;

// And what is to be, as it is given and then as the shaders read it
static struct {
    Scene     scene;
    md_tick_t began = 0;
    std::vector<Model> models;                  // More than are used: for their memory, as getting it anew takes as long as filling it
    size_t    used = 1;
    size_t    expected = 0;                     // Solids
    Meshes    meshes;
    std::future<void>  making;
} next;

static thread_local Meshes* meshes_given = nullptr;     // What scene_add_mesh adds to, else those of the next scene

static bool scene_has_layers();

template <typename T>
static bool ready(const std::future<T>& f) {
    return f.valid() && f.wait_for(std::chrono::seconds(0)) == std::future_status::ready;
}

static void scene_free(Scene& s) {
    glDeleteTextures(VOLUMES_MAX, s.bounds);
    s = {};
}

const SceneInfo& scene_info() {
    return scene.info;
}

void scene_drop() {
    if (next.making.valid()) next.making.get();
    scene_free(next.scene);
    next = {};
}

void scene_begin(size_t solid_count) {
    std::vector<Model> kept;
    if (!next.making.valid()) kept.swap(next.models);
    scene_drop();
    for (Model& m : kept) m.solids.clear();
    if (kept.empty()) kept.emplace_back();
    next.models.swap(kept);
    next.began = md_tick_now();
    next.expected = solid_count;
}

void scene_add(void*, const md_gl_solid_t* solids, size_t count, const md_gl_copies_t* copies) {
    size_t i = 0;
    if (copies) {
        const auto same = [&](const Model& m) { return m.copies.size() == copies->count && memcmp(m.copies.data(), copies->transforms, copies->count * sizeof(md_float4x4_t)) == 0; };
        for (i = 1; i < next.used && !same(next.models[i]); ++i) {}
        if (i == next.used) {
            if (++next.used > next.models.size()) next.models.emplace_back();
            const md_float4x4_t* first = (const md_float4x4_t*)copies->transforms;
            next.models[i].copies.assign(first, first + copies->count);
        }
    }
    std::vector<md_gl_solid_t>& to = next.models[i].solids;
    if (to.capacity() == 0) to.reserve(next.expected);
    to.insert(to.end(), solids, solids + count);
}

static uint32_t encode_octahedral(const float* n) {
    const float sum = fabsf(n[0]) + fabsf(n[1]) + fabsf(n[2]), inv = sum > 0.0f ? 1.0f / sum : 0.0f;
    float x = n[0] * inv, y = n[1] * inv;
    if (n[2] < 0.0f) {
        const float fx = (1.0f - fabsf(y)) * (x >= 0.0f ? 1.0f : -1.0f);
        y = (1.0f - fabsf(x)) * (y >= 0.0f ? 1.0f : -1.0f);
        x = fx;
    }
    const auto bits = [](float v) { return (uint32_t)MD_CLAMP((v * 0.5f + 0.5f) * 65535.0f + 0.5f, 0.0f, 65535.0f); };
    return bits(x) | bits(y) << 16;
}

void scene_add_mesh(const Mesh& mesh) {
    // The media are few, told apart by their density
    constexpr size_t MEDIA_MAX = 32;
    Meshes& to = meshes_given ? *meshes_given : next.meshes;
    uint32_t medium = 0;
    if (mesh.density > 0.0f) {
        while (medium < to.densities.size() && to.densities[medium] != mesh.density) ++medium;
        if (medium == to.densities.size()) {
            if (medium < MEDIA_MAX) to.densities.push_back(mesh.density); else --medium;
        }
    }
    std::vector<uint32_t> normals(mesh.vertex_count);
    in_parts(mesh.vertex_count, 8192, [&](size_t first, size_t last) {
        for (size_t i = first; i < last; ++i) normals[i] = encode_octahedral(mesh.normals + 3 * i);
    });
    const size_t before = to.solids.size();
    to.solids.resize(before + mesh.triangle_count);
    to.faces.resize(before + mesh.triangle_count);
    std::mutex mutex;
    in_parts(mesh.triangle_count, 8192, [&](size_t first, size_t last) {
        size_t translucent_count = 0;
        Box    layers;
        for (size_t i = first; i < last; ++i) {
            const uint32_t* v = mesh.indices + 3 * i;
            const uint32_t color = mesh.colors[i], opacity = color >> 24;
            md_gl_solid_t& solid = to.solids[before + i];
            Face& face = to.faces[before + i];
            solid = {.color0 = color, .color1 = color};
            float* const corner[3] = {solid.p0, solid.p1, solid.p2};
            const bool translucent = opacity < 255;
            // A code of 0 is an opaque one: nor would light notice a face with neither an opacity nor a medium
            face.code = !translucent ? 0 : opacity == 0 && medium == 0 ? 1 : (opacity | medium << 8);
            for (int k = 0; k < 3; ++k) {
                memcpy(corner[k], mesh.positions + 3 * (size_t)v[k], sizeof(float) * 3);
                face.normals[k] = normals[v[k]];
                for (int c = 0; c < 3 && translucent; ++c) {
                    layers.min[c] = MD_MIN(layers.min[c], corner[k][c]);
                    layers.max[c] = MD_MAX(layers.max[c], corner[k][c]);
                }
            }
            translucent_count += translucent;
        }
        const std::lock_guard<std::mutex> lock(mutex);
        to.translucent += translucent_count;
        to.layers.add(layers);
    });
}

static std::vector<float> texture_read(GLenum target, GLuint tex, GLenum format, int channels, int dim[3]) {
    dim[2] = 1;
    glBindTexture(target, tex);
    glGetTexLevelParameteriv(target, 0, GL_TEXTURE_WIDTH,  &dim[0]);
    glGetTexLevelParameteriv(target, 0, GL_TEXTURE_HEIGHT, &dim[1]);
    if (target == GL_TEXTURE_3D) glGetTexLevelParameteriv(target, 0, GL_TEXTURE_DEPTH, &dim[2]);
    std::vector<float> data((size_t)dim[0] * (size_t)dim[1] * (size_t)dim[2] * (size_t)channels);
    glGetTexImage(target, 0, format, GL_FLOAT, data.data());
    glBindTexture(target, 0);
    return data;
}

// How much of the light is stopped at most in each block of a volume, per length of the volume (raytrace.frag, track)
static void bounds_create(GLuint* tex, const Volume& volume) {
    constexpr int   BLOCK = 8;          // As raytrace.frag, and
    constexpr float SLABS = 150.0f;
    int dim[3], width[3];
    const std::vector<float> values   = texture_read(GL_TEXTURE_3D, volume.values, GL_RED, 1, dim);
    const std::vector<float> transfer = texture_read(GL_TEXTURE_2D, volume.transfer, GL_RGBA, 4, width);
    const int   blocks[3] = {MD_DIV_UP(dim[0], BLOCK), MD_DIV_UP(dim[1], BLOCK), MD_DIV_UP(dim[2], BLOCK)};
    const float extent = volume.range_end - volume.range_beg;
    std::vector<float> bounds((size_t)blocks[0] * (size_t)blocks[1] * (size_t)blocks[2]);

    auto layer = [&](int z) {
        for (int y = 0; y < blocks[1]; ++y) for (int x = 0; x < blocks[0]; ++x) {
            // With the voxels beside it, which those in it are blended with
            const int b[3] = {x, y, z};
            int from[3], to[3];
            for (int k = 0; k < 3; ++k) {
                from[k] = MD_MAX(b[k] * BLOCK - 1, 0);
                to[k]   = MD_MIN(b[k] * BLOCK + BLOCK, dim[k] - 1);
            }
            float least = FLT_MAX, most = -FLT_MAX;
            for (int k = from[2]; k <= to[2]; ++k) for (int j = from[1]; j <= to[1]; ++j) {
                const float* row = &values[(size_t)dim[0] * ((size_t)j + (size_t)dim[1] * (size_t)k)];
                for (int i = from[0]; i <= to[0]; ++i) {
                    least = MD_MIN(least, row[i]);
                    most  = MD_MAX(most,  row[i]);
                }
            }
            const auto entry = [&](float v) { return MD_CLAMP(extent != 0.0f ? (v - volume.range_beg) / extent : 0.0f, 0.0f, 1.0f) * (float)width[0] - 0.5f; };
            const float e0 = entry(least), e1 = entry(most);
            float opacity = 0.0f;
            for (int i = MD_MAX((int)floorf(MD_MIN(e0, e1)), 0); i <= MD_MIN((int)floorf(MD_MAX(e0, e1)) + 1, width[0] - 1); ++i) opacity = MD_MAX(opacity, transfer[(size_t)i * 4 + 3]);
            bounds[(size_t)x + (size_t)blocks[0] * ((size_t)y + (size_t)blocks[1] * (size_t)z)] = -logf(MD_MAX(1.0f - opacity, 1.0e-6f)) * SLABS;
        }
    };
    std::vector<std::future<void>> threads;
    constexpr int THREADS = 8;
    for (int i = 0; i < THREADS; ++i) threads.push_back(std::async(std::launch::async, [&, i] { for (int z = i; z < blocks[2]; z += THREADS) layer(z); }));
    for (auto& t : threads) t.get();

    glDeleteTextures(1, tex);
    glGenTextures(1, tex);
    glBindTexture(GL_TEXTURE_3D, *tex);
    glTexImage3D(GL_TEXTURE_3D, 0, GL_R32F, blocks[0], blocks[1], blocks[2], 0, GL_RED, GL_FLOAT, bounds.data());
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glBindTexture(GL_TEXTURE_3D, 0);
}

void scene_add_volume(const Volume& volume) {
    if (!volume.values || !volume.transfer) return;
    if (next.scene.volumes.size() == VOLUMES_MAX) {
        MD_LOG_DEBUG("Ray tracing: more than %i volumes, the rest is left out", VOLUMES_MAX);
        return;
    }
    bounds_create(&next.scene.bounds[next.scene.volumes.size()], volume);
    next.scene.volumes.push_back(volume);
    for (int i = 0; i < 8; ++i) {
        const md_float4_t p = md_float4x4_mul_float4(volume.texture_to_world, md_float4_set((float)(i & 1), (float)(i >> 1 & 1), (float)(i >> 2), 1.0f));
        for (int c = 0; c < 3; ++c) {
            next.scene.volumes_box.min[c] = MD_MIN(next.scene.volumes_box.min[c], p.elem[c]);
            next.scene.volumes_box.max[c] = MD_MAX(next.scene.volumes_box.max[c], p.elem[c]);
        }
    }
}

struct Part { const void* data; size_t size; };

// With room: for what is given in every frame, of about the same size (scene_follow). Memory of the same size is used again, and that
// of others is kept by the driver
static size_t with_room(size_t size) {
    return size + size / 4 + 4096;
}

static size_t size_of(const std::vector<Part>& parts) {
    size_t size = 0;
    for (const Part& p : parts) size += p.size;
    return size;
}

static size_t upload(Buffer* buffer, GLenum format, const std::vector<Part>& parts, bool room = false) {
    const size_t size = size_of(parts);
    if (!buffer->buf) {
        glGenBuffers(1, &buffer->buf);
        glGenTextures(1, &buffer->tex);
    }
    if (!room) buffer->size = size;
    else if (size > buffer->size || size < buffer->size / 2) buffer->size = with_room(size);
    glBindBuffer(GL_TEXTURE_BUFFER, buffer->buf);
    glBufferData(GL_TEXTURE_BUFFER, (GLsizeiptr)buffer->size, nullptr, room ? GL_STREAM_DRAW : GL_STATIC_DRAW);
    size_t at = 0;
    for (const Part& p : parts) {
        glBufferSubData(GL_TEXTURE_BUFFER, (GLintptr)at, (GLsizeiptr)p.size, p.data);
        at += p.size;
    }
    glBindTexture(GL_TEXTURE_BUFFER, buffer->tex);
    glTexBuffer(GL_TEXTURE_BUFFER, format, buffer->buf);
    glBindTexture(GL_TEXTURE_BUFFER, 0);
    glBindBuffer(GL_TEXTURE_BUFFER, 0);
    return size;
}

// In the place of all there is from there on, what is before it stays
static void upload_from(Buffer* buffer, GLenum format, size_t at, const std::vector<Part>& parts) {
    const size_t added = size_of(parts);
    if (at + added > buffer->size) {
        const size_t size = at + with_room(added);
        GLuint larger = 0;
        glGenBuffers(1, &larger);
        glBindBuffer(GL_COPY_READ_BUFFER, buffer->buf);
        glBindBuffer(GL_COPY_WRITE_BUFFER, larger);
        glBufferData(GL_COPY_WRITE_BUFFER, (GLsizeiptr)size, nullptr, GL_DYNAMIC_DRAW);
        glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, 0, 0, (GLsizeiptr)at);
        glBindBuffer(GL_COPY_READ_BUFFER, 0);
        glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
        glDeleteBuffers(1, &buffer->buf);
        buffer->buf  = larger;
        buffer->size = size;
        glBindTexture(GL_TEXTURE_BUFFER, buffer->tex);
        glTexBuffer(GL_TEXTURE_BUFFER, format, buffer->buf);
        glBindTexture(GL_TEXTURE_BUFFER, 0);
    }
    glBindBuffer(GL_TEXTURE_BUFFER, buffer->buf);
    for (const Part& p : parts) {
        glBufferSubData(GL_TEXTURE_BUFFER, (GLintptr)at, (GLsizeiptr)p.size, p.data);
        at += p.size;
    }
    glBindBuffer(GL_TEXTURE_BUFFER, 0);
}

template <typename T>
static Part part_of(const std::vector<T>& v) {
    return {v.data(), v.size() * sizeof(T)};
}

// Around the box where a copy has it
static Box box_in(const Box& box, const md_float4x4_t& T) {
    Box to;
    for (int k = 0; k < 3; ++k) {
        float center = T.elem[3][k], reach = 0.0f;
        for (int c = 0; c < 3; ++c) {
            center += T.elem[c][k] * 0.5f * (box.min[c] + box.max[c]);
            reach  += fabsf(T.elem[c][k]) * 0.5f * (box.max[c] - box.min[c]);
        }
        to.min[k] = center - reach;
        to.max[k] = center + reach;
    }
    return to;
}

// What is above the meshes and the models, after the nodes of these: nothing if there is but one of them. A copy is there as a door,
// a node of its own: the first below it is where a ray goes on, its boxes are the rows of the transform to there
struct Top {
    std::vector<int>   children;
    std::vector<float> nodes;
    int root = 0;
    Box box;            // Around all
};

static Top top_of(const Scene& s, const std::vector<Model>& models) {
    struct Entry { Box box; int code; const md_float4x4_t* copy; };
    Top top;
    std::vector<Entry> entries;
    int nodes = (int)s.mesh_nodes;
    if (s.mesh_nodes) entries.push_back({s.mesh_box, 0, nullptr});
    for (const Model& m : models) {
        if (m.hierarchy.order.empty()) continue;
        const Box box = node_box(m.texels.nodes, 0);
        if (m.copies.empty()) entries.push_back({box, nodes, nullptr});
        for (const md_float4x4_t& T : m.copies) entries.push_back({box_in(box, T), nodes, &T});
        nodes += (int)(m.hierarchy.children.size() / 4);
    }
    for (const Entry& e : entries) top.box.add(e.box);
    if (entries.size() == 1 && !entries[0].copy) {
        top.root = entries[0].code;
        return top;
    }

    std::vector<Item> items(entries.size());
    Group all;
    for (size_t i = 0; i < items.size(); ++i) {
        items[i] = item_of(entries[i].box, i);
        all.add(items[i]);
    }
    std::vector<Node>     narrow;
    std::vector<WideNode> wide;
    const int root = items.empty() ? WideNode::NOTHING : build(narrow, items.data(), 0, all, 0, true);
    if (!narrow.empty()) {
        widen(wide, narrow, root);
    } else {
        wide.emplace_back();
        wide[0].child[0] = root;
        wide[0].box[0]   = top.box;
    }
    top.root = nodes;
    top.children.resize(wide.size() * 4);
    top.nodes.resize(wide.size() * 24);
    for (size_t i = 0; i < wide.size(); ++i) for (size_t c = 0; c < 4; ++c) {
        int child = wide[i].child[c];
        if (child >= 0 && child != WideNode::NOTHING) {
            child += nodes;
        } else if (child < 0) {
            const Entry& e = entries[items[(size_t)(~child >> 3)].solid];
            child = e.code;
            if (e.copy) {
                const md_float4x4_t T = md_float4x4_inverse(*e.copy);
                float rows[24] = {};
                for (int k = 0; k < 12; ++k) rows[k] = T.elem[k % 4][k / 4];
                const int below[4] = {e.code, WideNode::NOTHING, WideNode::NOTHING, WideNode::NOTHING};
                child = ~((nodes + (int)(top.children.size() / 4)) << 3 | (int)DOOR);
                top.children.insert(top.children.end(), below, below + 4);
                top.nodes.insert(top.nodes.end(), rows, rows + 24);
            }
        }
        top.children[i * 4 + c] = child;
        for (size_t k = 0; k < 3; ++k) {
            top.nodes[i * 24 + k * 8 + c]     = wide[i].box[c].min[k];
            top.nodes[i * 24 + k * 8 + c + 4] = wide[i].box[c].max[k];
        }
    }
    return top;
}

static void count_solids(SceneInfo& info, const std::vector<md_gl_solid_t>& solids) {
    for (const md_gl_solid_t& s : solids) (s.radius > 0.0f ? info.spheres : s.radius < 0.0f ? info.capsules : info.triangles) += 1;
}

// One far away stands for none, so that the shader has a node to begin at
static void stand_in(std::vector<Model>& models, size_t used, bool meshes) {
    for (size_t i = 0; i < used; ++i) if (!models[i].solids.empty()) return;
    if (!meshes) models[0].solids.push_back({.p0 = {1.0e8f, 1.0e8f, 1.0e8f}, .radius = 1.0f, .p1 = {1.0e8f, 1.0e8f, 1.0e8f}, .p2 = {1.0e8f, 1.0e8f, 1.0e8f}});
}

// False if they are broken
bool Meshes::make(bool quickly) {
    count = solids.size();
    if (solids.empty()) return true;
    hierarchy = quickly ? group_quickly(solids) : group(solids);
    if (hierarchy.order.empty()) return false;
    fit(texels, hierarchy, solids, faces);
    ordered.resize(faces.size());
    in_parts(ordered.size(), 16384, [&](size_t first, size_t last) {
        for (size_t i = first; i < last; ++i) ordered[i] = faces[hierarchy.order[i]];
    });
    faces.swap(ordered);
    return true;
}

// But for the memory
void Meshes::clear() {
    solids.clear();
    faces.clear();
    densities   = {0.0f};
    translucent = count = 0;
    layers      = {};
}

// The meshes of a scene, once they are made
static void meshes_set(Scene& s, const Meshes& meshes) {
    s.densities        = meshes.densities;
    s.info.translucent = meshes.translucent;
    s.layers           = s.volumes_box;
    s.mesh_nodes       = s.mesh_solids = 0;
    if (meshes.translucent) s.layers.add(meshes.layers);
    if (meshes.count == 0) return;
    s.mesh_nodes  = meshes.hierarchy.children.size() / 4;
    s.mesh_solids = meshes.count;
    s.mesh_box    = node_box(meshes.texels.nodes, 0);
}

// The models and what is above them, and the meshes before them if they are given: else these stay as they are, and so does how all of
// it is grouped unless it did change
static size_t upload_scene(Scene& s, const Meshes* meshes, const std::vector<Model>& models, bool grouped, bool room) {
    const Top top = top_of(s, models);
    s.root = top.root;
    s.info.box[0] = md_float3_load(top.box.min);
    s.info.box[1] = md_float3_load(top.box.max);
    std::vector<Part> nodes, solids;
    std::vector<int>  children;
    size_t node_count = s.mesh_nodes, solid_count = s.mesh_solids;
    if (meshes && s.mesh_nodes) {
        nodes.push_back(part_of(meshes->texels.nodes));
        solids.push_back(part_of(meshes->texels.solids));
        children = meshes->hierarchy.children;
    }
    for (const Model& m : models) {
        if (m.hierarchy.order.empty()) continue;
        nodes.push_back(part_of(m.texels.nodes));
        solids.push_back(part_of(m.texels.solids));
        if (grouped) place(children, m.hierarchy.children, node_count, solid_count);
        node_count  += m.hierarchy.children.size() / 4;
        solid_count += m.hierarchy.order.size();
    }
    nodes.push_back(part_of(top.nodes));
    children.insert(children.end(), top.children.begin(), top.children.end());
    if (meshes || s.mesh_nodes == 0) {
        size_t bytes = upload(&gl.nodes, GL_RGBA32F, nodes, room) + upload(&gl.solids, GL_RGBA32F, solids, room);
        if (grouped) bytes += upload(&gl.children, GL_RGBA32I, {part_of(children)}, room);
        else upload_from(&gl.children, GL_RGBA32I, node_count * 4 * sizeof(int), {part_of(children)});
        if (meshes && s.info.translucent) bytes += upload(&gl.normals, GL_RGBA32UI, {part_of(meshes->faces)}, room);
        return bytes;
    }
    upload_from(&gl.nodes,    GL_RGBA32F, s.mesh_nodes * 24 * sizeof(float), nodes);
    upload_from(&gl.solids,   GL_RGBA32F, s.mesh_solids * 12 * sizeof(float), solids);
    upload_from(&gl.children, GL_RGBA32I, (grouped ? s.mesh_nodes : node_count) * 4 * sizeof(int), {part_of(children)});
    return 0;
}

// On its own thread, of which there are more within
static void scene_make() {
    SceneInfo& info = next.scene.info;
    for (const Model& m : next.models) {
        count_solids(info, m.solids);
        info.copies += m.copies.size();
    }
    Meshes& meshes = next.meshes;
    info.triangles += meshes.solids.size();
    if (next.scene.together) {
        std::vector<md_gl_solid_t>& rest = next.models[0].solids;
        meshes.solids.insert(meshes.solids.end(), rest.begin(), rest.end());
        meshes.faces.resize(meshes.solids.size());
        rest = {};
    }
    std::future<bool> made = std::async(std::launch::async, [] { return next.meshes.make(); });
    bool broken = false;
    for (Model& m : next.models) {
        if (m.solids.empty()) continue;
        m.hierarchy = group(m.solids);
        if (m.hierarchy.order.empty()) broken = true;
        else m.hierarchy.cost = fit(m.texels, m.hierarchy, m.solids, {});
        m.solids = {};
    }
    if (!made.get() || broken) return;
    meshes_set(next.scene, meshes);
    info.build_ms = (float)md_tick_to_milliseconds(md_tick_now() - next.began);
    next.scene.valid = true;
}

void scene_end(const Tolerance& tolerance) {
    constexpr size_t TOGETHER_MOST = 50000;     // As many are grouped anew, once the atoms move, within a frame
    next.models.resize(next.used);
    const size_t rest = next.models[0].solids.size();
    next.scene.together = rest > 0 && rest <= TOGETHER_MOST && !next.meshes.solids.empty();
    stand_in(next.models, next.used, !next.meshes.solids.empty());
    next.scene.tolerance    = tolerance;
    next.scene.info.volumes = next.scene.volumes.size();
    GLint texels_max = 0;
    glGetIntegerv(GL_MAX_TEXTURE_BUFFER_SIZE, &texels_max);
    size_t count = next.meshes.solids.size();
    for (const Model& m : next.models) count += m.solids.size();
    if (count * 6 > (size_t)texels_max || count >= (1u << 28)) {
        MD_LOG_ERROR("Ray tracing: the scene has more than fits (%zu solids)", count);
        return;
    }
    next.making = std::async(std::launch::async, scene_make);
}

bool scene_made(bool wait) {
    if (wait && next.making.valid()) next.making.wait();
    return !next.making.valid() || next.making.wait_for(std::chrono::seconds(0)) == std::future_status::ready;
}

void scene_take() {
    if (next.making.valid()) next.making.get();
    scene_free(scene);
    std::swap(scene, next.scene);
    if (scene.valid) {
        SceneInfo& info = scene.info;
        std::swap(models, next.models);
        info.bytes = upload_scene(scene, &next.meshes, models, true, false);
        size_t nodes = scene.mesh_nodes;
        for (Model& m : models) {
            nodes += m.hierarchy.children.size() / 4;
            m.texels = {};
        }
        MD_LOG_DEBUG("Ray tracing: %zu spheres, %zu capsules, %zu triangles (%zu translucent), %zu copies, %zu volumes in %zu nodes (%.1f MB), %.1f ms", info.spheres,
                     info.capsules, info.triangles, info.translucent, info.copies, info.volumes, nodes, (double)info.bytes / (1024.0 * 1024.0), info.build_ms);
    }
    next = {};
    followed.other = followed.grouping.valid();
    followed.meshes = {};
}

// Solids that jump, from one side of the box to the other, would have the nodes they are in reach across it, and as many rays go through
// those: they are put into nodes of their own, beside all others. So are those there are more of than before, as splines have a few more or
// less of them from frame to frame: those after them go by what the one before them was, which is next to it. Whether any did. Not all of
// them are in it if there are not as many as before and it is false: then there are too many of those
static bool set_aside(Hierarchy& h, const std::vector<md_gl_solid_t>& was, const std::vector<md_gl_solid_t>& solids) {
    constexpr float JUMP = 10.0f;       // Å
    if (was.empty()) return false;
    const auto jumped = [&](uint32_t k) {
        return k >= was.size() || k >= solids.size() || md_float3_distance_squared(md_float3_load(was[k].p0), md_float3_load(solids[k].p0)) > JUMP * JUMP;
    };
    const auto gone = [&](uint32_t k) { return k >= solids.size(); };
    const size_t count = h.nodes ? h.count : h.order.size();
    std::vector<uint32_t> aside(h.order.begin() + (ptrdiff_t)count, h.order.end());
    const size_t before = aside.size();
    for (size_t i = 0; i < count; ++i) if (jumped(h.order[i])) aside.push_back(h.order[i]);
    for (size_t k = was.size(); k < solids.size(); ++k) aside.push_back((uint32_t)k);
    if (aside.size() == before && std::none_of(aside.begin(), aside.end(), jumped)) return false;
    aside.erase(std::remove_if(aside.begin(), aside.end(), gone), aside.end());
    if (aside.size() > solids.size() / 8 + 64) return false;    // Rather all of it anew

    // In their place the one before is there twice, or the first that stays
    uint32_t stays = 0;
    for (size_t i = count; i-- > 0;) if (!jumped(h.order[i])) stays = h.order[i];
    for (size_t i = 0; i < count; ++i) {
        if (jumped(h.order[i])) h.order[i] = stays; else stays = h.order[i];
    }
    // which jump twice then
    std::sort(aside.begin(), aside.end());
    aside.erase(std::unique(aside.begin(), aside.end()), aside.end());
    if (aside.empty()) {
        if (h.nodes == 0) return true;
        h.order.resize(h.count);
        h.children.resize(h.nodes * 4);
        h.children[1] = WideNode::NOTHING;
        return true;
    }
    if (h.nodes == 0) {
        // A node above all, for both
        for (int& child : h.children) if (child >= 0 && child != WideNode::NOTHING) child += 1;
        const int root[4] = {1, WideNode::NOTHING, WideNode::NOTHING, WideNode::NOTHING};
        h.children.insert(h.children.begin(), root, root + 4);
        h.count = count;
        h.nodes = h.children.size() / 4;
    }
    std::vector<md_gl_solid_t> some(aside.size());
    for (size_t i = 0; i < some.size(); ++i) some[i] = solids[aside[i]];
    const Hierarchy g = group(some);
    h.order.resize(h.count);
    h.children.resize(h.nodes * 4);
    h.children[1] = (int)h.nodes;
    for (uint32_t i : g.order) h.order.push_back(aside[i]);
    place(h.children, g.children, h.nodes, h.count);
    return true;
}

void meshes_follow(std::function<void()> give) {
    followed.meshes = std::async(std::launch::async, [give = std::move(give), meshes = std::move(followed.meshes_done)]() mutable {
        meshes.clear();
        meshes_given = &meshes;
        give();
        meshes_given = nullptr;
        // There is about a frame for it, in which the GPU is at the last one
        constexpr size_t WELL_MOST = 150000;
        if (!meshes.make(meshes.solids.size() > WELL_MOST)) meshes = {};
        return std::move(meshes);
    });
}

bool scene_wants_meshes() {
    return scene.together;
}

// The solids of a model are elsewhere by now, those of the next scene. Whether it can go on, and whether any are grouped otherwise
static bool follow(Model& m, size_t index, const std::vector<md_gl_solid_t>& solids, bool* grouped) {
    constexpr float  WORN = 1.25f;      // It is grouped anew when a ray takes so much longer. Until then it goes on as it is,
    constexpr float  BROKEN = 2.5f;     // unless that is as long as it takes to
    constexpr size_t BROKEN_MOST = 150000;  // More are grouped quickly, and well meanwhile
    Hierarchy& hierarchy = m.hierarchy;
    if (solids.empty()) {
        *grouped |= !hierarchy.order.empty();
        hierarchy = {};
        return true;
    }
    float cost = 0.0f;
    // Where they were is not known of a scene just taken, which has none aside
    bool all = solids.size() == (m.solids.empty() ? hierarchy.order.size() : m.solids.size());
    if (set_aside(hierarchy, m.solids, solids)) all = *grouped = true;
    if (all) {
        cost = fit(m.texels, hierarchy, solids, {});
        if (hierarchy.cost == 0.0f) hierarchy.cost = cost;
    }
    if (!all || (cost > BROKEN * hierarchy.cost && solids.size() <= BROKEN_MOST)) {
        const bool quickly = solids.size() > BROKEN_MOST;
        Hierarchy h = quickly ? group_quickly(solids) : group(solids);
        if (h.order.empty()) return false;
        std::swap(hierarchy, h);
        cost = fit(m.texels, hierarchy, solids, {});
        hierarchy.cost = quickly ? 0.5f * cost / WORN : cost;
        *grouped = true;
        if (followed.model == index) followed.other = followed.grouping.valid();
    }
    if (cost > WORN * hierarchy.cost && !followed.grouping.valid()) {
        followed.model = index;
        followed.grouping = std::async(std::launch::async, [copy = solids]() mutable {
            Hierarchy h = group(copy);
            return Followed::Grouping{std::move(h), std::move(copy)};
        });
    }
    return true;
}

bool scene_follow(const Tolerance& tolerance) {
    if (!scene.valid || (scene.together && !followed.meshes.valid())) return false;
    stand_in(next.models, next.used, scene.mesh_nodes > 0 || followed.meshes.valid());

    bool grouped = false;
    if (ready(followed.grouping)) {
        auto g = followed.grouping.get();
        if (!followed.other && !g.hierarchy.order.empty()) {
            std::swap(models[followed.model].hierarchy, g.hierarchy);
            std::swap(models[followed.model].solids, g.solids);
            grouped = true;
        }
        followed.other = false;
    }
    if (models.size() != next.used) {       // Others are in copies than before
        models.resize(next.used);
        followed.other = followed.grouping.valid();
        grouped = true;
    }
    for (size_t i = 0; i < models.size(); ++i) if (!follow(models[i], i, next.models[i].solids, &grouped)) return false;
    scene.info.copies = 0;
    for (size_t i = 0; i < models.size(); ++i) {
        std::swap(models[i].solids, next.models[i].solids);
        models[i].copies = next.models[i].copies;
        scene.info.copies += models[i].copies.size();
    }

    const bool renewed = followed.meshes.valid();
    Meshes meshes;
    if (renewed) {
        meshes = followed.meshes.get();
        scene.together = false;
        meshes_set(scene, meshes);
    }
    SceneInfo& info = scene.info;
    if (renewed || grouped) {
        info.spheres = info.capsules = 0;
        info.triangles = scene.mesh_solids;
        for (const Model& m : models) count_solids(info, m.solids);
    }
    scene.tolerance = tolerance;
    const size_t bytes = upload_scene(scene, renewed ? &meshes : nullptr, models, renewed || grouped, true);
    if (renewed) {
        info.bytes = bytes;
        followed.meshes_done = std::move(meshes);
    }
    return true;
}

// ### PROGRAMS AND TARGETS ###

static GLuint program_create(md_str_t frag, const char* defines, const char* name) {
    const GLuint shaders[2] = {
        gl::compile_shader_from_source(v_shader_src_fs_triangle, GL_VERTEX_SHADER),
        gl::compile_shader_from_source(frag, GL_FRAGMENT_SHADER, md_str_from_cstr(defines)),
    };
    GLuint program = 0;
    if (shaders[0] && shaders[1]) {
        program = glCreateProgram();
        if (!gl::attach_link_detach(program, shaders, 2)) {
            glDeleteProgram(program);
            program = 0;
        }
    }
    for (GLuint s : shaders) glDeleteShader(s);
    if (!program) MD_LOG_ERROR("Ray tracing: the %s program failed to build", name);
    return program;
}

static bool ensure_programs() {
    if (gl.failed) return false;
    if (gl.mean) return true;
    glGenVertexArrays(1, &gl.vao);
    const md_str_t filter = {(const char*)raytrace_filter_frag, raytrace_filter_frag_size};
    gl.mean    = program_create(filter, "#define PASS 0\n", "mean");
    gl.fit     = program_create(filter, "#define PASS 1\n", "fit");
    gl.resolve = program_create(filter, "#define PASS 2\n", "resolve");
    gl.carry   = program_create(filter, "#define PASS 3\n", "carry");
    gl.begin   = program_create(filter, "#define PASS 4\n", "begin");
    gl.shrink  = program_create(filter, "#define PASS 5\n", "shrink");
    gl.enlarge = program_create(filter, "#define PASS 6\n", "enlarge");
    gl.layers_mean  = program_create(filter, "#define PASS 7\n", "mean of the layers");
    gl.layers_fit   = program_create(filter, "#define PASS 8\n", "fit of the layers");
    gl.layers_apply = program_create(filter, "#define PASS 9\n", "light of the layers");
    gl.layers_carry = program_create(filter, "#define PASS 10\n", "carry of the layers");
    gl.layers_begin = program_create(filter, "#define PASS 11\n", "begin of the layers");
    gl.beside  = program_create(filter, "#define PASS 12\n", "beside");
    gl.layers_enlarge = program_create(filter, "#define PASS 13\n", "enlarge of the layers");
    gl.failed  = !(gl.layers_enlarge && gl.mean && gl.fit && gl.resolve && gl.carry && gl.begin && gl.shrink && gl.enlarge && gl.layers_mean && gl.layers_fit && gl.layers_apply && gl.layers_carry && gl.layers_begin && gl.beside);
    return !gl.failed;
}

// That for the scene there is, 0 if it failed
static GLuint trace_program(bool layers, bool look) {
    const int volumes = look ? 0 : (int)scene.info.volumes;
    GLuint& program = gl.trace[scene.info.copies > 0][scene.info.translucent > 0][volumes][look ? 2 : layers];
    if (!program && !gl.failed) {
        char defines[128];
        snprintf(defines, sizeof(defines), "#define COPIES %i\n#define TRANSLUCENT %i\n#define VOLUMES %i\n#define LAYERS %i\n#define LOOK %i\n", scene.info.copies > 0, scene.info.translucent > 0,
                 volumes, layers, look);
        program = program_create({(const char*)raytrace_frag, raytrace_frag_size}, defines, "trace");
        gl.failed = !program;
    }
    return program;
}

static bool scene_has_layers() {
    return scene.info.translucent > 0 || scene.info.volumes > 0;
}

static void texture_create(GLuint* tex, GLenum format, int width, int height) {
    glDeleteTextures(1, tex);
    glGenTextures(1, tex);
    glBindTexture(GL_TEXTURE_2D, *tex);
    const bool integer = format == GL_RG32UI;
    glTexImage2D(GL_TEXTURE_2D, 0, (GLint)format, width, height, 0, integer ? GL_RGBA_INTEGER : GL_RGBA, integer ? GL_UNSIGNED_INT : GL_FLOAT, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    glBindTexture(GL_TEXTURE_2D, 0);
}

static void fbo_create(GLuint* fbo, GLuint a, GLuint b, GLuint c) {
    static const GLenum buffers[3] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1, GL_COLOR_ATTACHMENT2};
    if (!*fbo) glGenFramebuffers(1, fbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, *fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, buffers[0], GL_TEXTURE_2D, a, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, buffers[1], GL_TEXTURE_2D, b, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, buffers[2], GL_TEXTURE_2D, c, 0);
    glDrawBuffers(c ? 3 : 2, buffers);
}

static void pair_create(Pair* p, GLenum format, int width, int height, GLenum format_light = 0) {
    texture_create(&p->light, format_light ? format_light : format, width, height);
    texture_create(&p->visibility, format, width, height);
    if (!p->fbo) glGenFramebuffers(1, &p->fbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, p->fbo);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, p->light, 0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, p->visibility, 0);
    static const GLenum buffers[2] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};
    glDrawBuffers(2, buffers);
}

static void layers_free(Layers& l) {
    for (GLuint* t : {&l.light, &l.reference, &l.features, &l.result}) glDeleteTextures(1, t);
    glDeleteFramebuffers(1, &l.fbo);
    glDeleteFramebuffers(1, &l.fbo_result);
    glDeleteFramebuffers(1, &l.fbo_carry);
    glDeleteFramebuffers(1, &l.fbo_look);
    l = {};
}

static void pair_free(Pair* p) {
    glDeleteTextures(1, &p->light);
    glDeleteTextures(1, &p->visibility);
    glDeleteFramebuffers(1, &p->fbo);
    *p = {};
}

static void grid_free(Grid& g) {
    for (Pair* p : {&g.sum, &g.means, &g.guide, &g.result}) pair_free(p);
    layers_free(g.layers);
    for (GLuint* t : {&g.surface, &g.depth, &g.normal}) glDeleteTextures(1, t);
    glDeleteFramebuffers(1, &g.fbo_begin);
    glDeleteFramebuffers(1, &g.fbo_surfaces);
    g = {};
}

static void ensure_size(int width, int height) {
    if (gl.width == width && gl.height == height) return;
    for (Grid& g : gl.grids) grid_free(g);
    pair_free(&gl.of_beside);
    gl.width  = width;
    gl.height = height;
    gl.grid   = gl.shown = nullptr;
    gl.key    = 0;
    gl.resolved = 0;
}

// That of all pixels, or the coarse one. The layers have a place in it while there are any
static Grid& ensure_grid(int scale) {
    Grid& g = gl.grids[scale - 1];
    if (g.width == 0) {
        g.scale  = scale;
        g.width  = (gl.width  + scale - 1) / scale;
        g.height = (gl.height + scale - 1) / scale;
        pair_create(&g.sum,    GL_RGBA32F, g.width, g.height);
        pair_create(&g.means,  GL_RGBA16F, g.width, g.height);
        pair_create(&g.guide,  GL_RGBA16F, g.width, g.height, GL_RGBA32F);
        pair_create(&g.result, GL_RGBA16F, g.width, g.height);
        texture_create(&g.surface, GL_RG32UI, g.width, g.height);
        fbo_create(&g.fbo_begin, g.sum.light, g.sum.visibility, g.surface);
        if (scale > 1) {
            texture_create(&g.depth,  GL_R32F, g.width, g.height);
            texture_create(&g.normal, GL_RG16, g.width, g.height);
            fbo_create(&g.fbo_surfaces, g.depth, g.normal, 0);
        }
    }
    Layers& l = g.layers;
    if (!scene_has_layers()) {
        if (l.fbo) layers_free(l);
    } else if (!l.fbo) {
        texture_create(&l.light,     GL_RGBA32F, g.width, g.height);
        texture_create(&l.reference, GL_RGBA32F, g.width, g.height);
        texture_create(&l.features,  GL_RGBA32F, g.width, g.height);
        texture_create(&l.result,    GL_RGBA16F, g.width, g.height);
        fbo_create(&l.fbo, l.light, l.reference, l.features);
        fbo_create(&l.fbo_carry, g.means.light, g.means.visibility, g.guide.visibility);
        glGenFramebuffers(1, &l.fbo_look);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, l.fbo_look);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, g.guide.light, 0);
        glDrawBuffer(GL_COLOR_ATTACHMENT0);
        glGenFramebuffers(1, &l.fbo_result);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, l.fbo_result);
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, l.result, 0);
        glDrawBuffer(GL_COLOR_ATTACHMENT0);
        if (&g == gl.grid || &g == gl.shown) gl.key = 0;    // There are no sums of them yet
    }
    return g;
}

void shutdown() {
    scene_drop();
    scene_free(scene);
    if (followed.grouping.valid()) followed.grouping.wait();
    if (followed.meshes.valid())   followed.meshes.wait();
    followed = {};
    models   = {};
    if (!gl.vao && !gl.nodes.buf) return;
    for (GLuint p : {gl.mean, gl.fit, gl.resolve, gl.carry, gl.begin, gl.shrink, gl.enlarge, gl.layers_mean, gl.layers_fit, gl.layers_apply, gl.layers_enlarge, gl.layers_carry, gl.layers_begin, gl.beside}) glDeleteProgram(p);
    for (auto& translucent : gl.trace) for (auto& volumes : translucent) for (auto& programs : volumes) for (GLuint p : programs) glDeleteProgram(p);
    for (Buffer* b : {&gl.nodes, &gl.children, &gl.solids, &gl.normals}) {
        glDeleteTextures(1, &b->tex);
        glDeleteBuffers(1, &b->buf);
    }
    for (Grid& g : gl.grids) grid_free(g);
    pair_free(&gl.of_beside);
    glDeleteFramebuffers(1, &gl.fbo);
    glDeleteVertexArrays(1, &gl.vao);
    gl = {};
}

// ### PASSES ###

// The program in use
struct Program {
    GLuint id;
    int    units = 0;

    explicit Program(GLuint p) : id(p) { glUseProgram(p); }
    GLint at(const char* name) const { return glGetUniformLocation(id, name); }
    void set(const char* name, int v)           const { glUniform1i(at(name), v); }
    void set(const char* name, float v)         const { glUniform1f(at(name), v); }
    void set(const char* name, float x, float y) const { glUniform2f(at(name), x, y); }
    void set(const char* name, md_float3_t v)   const { glUniform3f(at(name), v.x, v.y, v.z); }
    void set(const char* name, md_float4_t v)   const { glUniform4f(at(name), v.x, v.y, v.z, v.w); }
    void set(const char* name, const md_float4x4_t& m) const { glUniformMatrix4fv(at(name), 1, GL_FALSE, &m.elem[0][0]); }
    void set(const char* name, const md_float3x3_t& m) const { glUniformMatrix3fv(at(name), 1, GL_FALSE, &m.elem[0][0]); }
    void texture(const char* name, GLenum target, GLuint tex) {
        glUniform1i(at(name), units);
        glActiveTexture(GL_TEXTURE0 + units++);
        glBindTexture(target, tex);
    }
};

static void draw_into(GLuint fbo) {
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, fbo);
    if (gl.rehearsing) glViewport(-2, -2, 1, 1);
    glDrawArrays(GL_TRIANGLES, 0, 3);
}

static void draw_into(const Pair& target) {
    draw_into(target.fbo);
}

constexpr float LAYERS_ROUGHNESS = 0.3f;
constexpr float LAYERS_F0 = 0.04f;
// The light of the translucent is not carried far (CARRY_LAYERS), so while the view moves there is little of it in a pixel: a path in
// each frame where there is less than one. That costs about a millisecond in a fast turn, so not where the parts are as many as this
// already, for want of time
constexpr float LAYERS_NEEDED = 1.0f;
constexpr int   PARTS_HURRIED = 8;
static int units_used = 6;              // Of the textures

static md_float3_t direction_to_world(const md_float4x4_t& view_to_world, md_float3_t d) {
    return md_float3_normalize(md_float3_from_float4(md_float4x4_mul_float4(view_to_world, md_float4_from_float3(d, 0.0f))));
}

static bool is_perspective(const md_float4x4_t& P) { return P.elem[2][3] != 0.0f; }

// The projection to a grid: as that of the pixels its own are, their middles where its own are
static md_float4x4_t proj_on(const Grid& g, md_float4x4_t P) {
    if (g.scale == 1) return P;
    const float full[2] = {(float)gl.width, (float)gl.height}, coarse[2] = {(float)g.width, (float)g.height};
    for (int i = 0; i < 2; ++i) {
        const float a = coarse[i] * (float)g.scale / full[i], b = a - 1.0f + (1.0f - (float)g.scale) / full[i];
        for (int c = 0; c < 4; ++c) P.elem[c][i] = (P.elem[c][i] - b * P.elem[c][3]) / a;
    }
    return P;
}

static int key_samples(const Desc& desc) {
    return desc.moving ? desc.key_samples : gl.part_samples;
}

// Or of the layers only what there is in each pixel (look), into the guide, which has no use until the light is filtered
static void add_samples(const Desc& desc, const md_gl_lighting_t& light, float environment, bool layers, bool look = false) {
    const auto& m = desc.view->matrix.curr;
    const Grid& g = *gl.grid;
    const md_float4x4_t view_to_world = md_float4x4_inverse(m.view);

    const GLuint program = trace_program(layers, look);
    if (!program) return;
    Program p(program);
    p.texture("u_depth",    GL_TEXTURE_2D, g.depth  ? g.depth  : desc.gbuffer->depth);
    p.texture("u_normal",   GL_TEXTURE_2D, g.normal ? g.normal : desc.gbuffer->normal);
    p.texture("u_nodes",    GL_TEXTURE_BUFFER, gl.nodes.tex);
    p.texture("u_children", GL_TEXTURE_BUFFER, gl.children.tex);
    p.texture("u_solids",   GL_TEXTURE_BUFFER, gl.solids.tex);
    p.set("u_root", scene.root);
    p.set("u_clip_to_world", md_float4x4_mul(view_to_world, md_float4x4_inverse(proj_on(g, m.proj))));
    p.set("u_view_to_world", md_float3x3_from_float4x4(view_to_world));
    p.set("u_eye", md_float3_from_float4(view_to_world.col[3]));
    p.set("u_tolerance", md_float3_set(scene.tolerance.error, scene.tolerance.error_distance, scene.tolerance.error_max));
    p.set("u_tolerance_eye", scene.tolerance.eye);
    p.set("u_up",  direction_to_world(view_to_world, md_float3_set(0.0f, 1.0f, 0.0f)));
    p.set("u_inv_size", 1.0f / (float)g.width, 1.0f / (float)g.height);
    p.set("u_light_dir", direction_to_world(view_to_world, light.light_dir));
    p.set("u_light_radius", desc.light_radius);
    p.set("u_light_irradiance", light.light_irradiance * MD_MAX(desc.shading.light, 0.0f));
    p.set("u_sky",    light.sky_radiance * environment);
    p.set("u_ground", light.ground_radiance * environment);
    p.set("u_linear_colors", desc.shading.colors == MD_GL_COLORS_LINEAR ? 1.0f : 0.0f);
    p.set("u_bounces", desc.bounces);
    p.set("u_bounce_light", desc.bounce_light);
    p.set("u_samples", gl.part_samples);
    p.set("u_first_sample", gl.first + gl.samples);
    p.set("u_parts", gl.parts);
    p.set("u_part", gl.part);
    p.texture("u_carried_light", GL_TEXTURE_2D, g.means.light);
    p.set("u_needed", desc.moving ? MD_MAX(layers && gl.parts < PARTS_HURRIED ? MD_MAX(desc.needed, LAYERS_NEEDED) : desc.needed, 1.0e-3f) : 0.0f);
    p.set("u_key_samples", key_samples(desc));
    p.set("u_key_everywhere", desc.moving && !desc.beside ? 1 : 0);
    if (scene.info.translucent) {
        p.texture("u_normals", GL_TEXTURE_BUFFER, gl.normals.tex);
        glUniform1fv(p.at("u_density"), (GLsizei)scene.densities.size(), scene.densities.data());
    }
    for (size_t i = 0; i < scene.volumes.size() && !look; ++i) {
        const Volume& v = scene.volumes[i];
        const auto at = [](const char* name, size_t k) {
            static char text[64];
            snprintf(text, sizeof(text), "%s[%zu]", name, k);
            return (const char*)text;
        };
        p.texture(at("u_volume", i),   GL_TEXTURE_3D, v.values);
        p.texture(at("u_transfer", i), GL_TEXTURE_2D, v.transfer);
        p.texture(at("u_bounds", i),   GL_TEXTURE_3D, scene.bounds[i]);
        p.set(at("u_world_to_volume", i), md_float4x4_inverse(v.texture_to_world));
        const float extent = v.range_end - v.range_beg;
        p.set(at("u_transfer_range", i), v.range_beg, extent != 0.0f ? 1.0f / extent : 0.0f);
        p.set(at("u_volume_plane_count", i), v.plane_count);
        for (int k = 0; k < v.plane_count; ++k) p.set(at("u_volume_planes", i * 8 + (size_t)k), v.planes[k]);
    }
    if (layers) {
        // As what they are drawn with (isosurface_desc, draw_iso_meshes_transparent in main.cpp)
        p.set("u_roughness", LAYERS_ROUGHNESS);
        p.set("u_F0", LAYERS_F0);
        p.set("u_basic", desc.shading.mode == MD_GL_SHADING_BASIC ? 1.0f : 0.0f);
        p.set("u_basic_ambient",  MD_CLAMP(desc.shading.ambient, 0.0f, 1.0f));
        p.set("u_basic_specular", MD_MAX(desc.shading.specular, 0.0f));
        p.set("u_light_strength", MD_MAX(desc.shading.light, 0.0f));
        p.set("u_shadows", desc.shadows ? 1.0f : 0.0f);
        p.set("u_layers_min", md_float3_set(scene.layers.min[0], scene.layers.min[1], scene.layers.min[2]));
        p.set("u_layers_max", md_float3_set(scene.layers.max[0], scene.layers.max[1], scene.layers.max[2]));
    }

    if (look) {
        draw_into(g.layers.fbo_look);
    } else {
        glEnable(GL_BLEND);
        glBlendEquation(GL_FUNC_ADD);
        glBlendFunc(GL_ONE, GL_ONE);
        draw_into(layers ? g.layers.fbo : g.sum.fbo);
        glDisable(GL_BLEND);
    }
    units_used = MD_MAX(units_used, p.units);
}

// View space from the pixel and the depth: x = ((2 px / w - 1) + P20) / P00 * -z, of an orthographic view (.. - P30) / P00
static md_float4_t unproject(const Grid& g, const md_float4x4_t& proj) {
    const md_float4x4_t P = proj_on(g, proj);
    const float ox = is_perspective(P) ? P.elem[2][0] : -P.elem[3][0], oy = is_perspective(P) ? P.elem[2][1] : -P.elem[3][1];
    return md_float4_set(2.0f / ((float)g.width * P.elem[0][0]), 2.0f / ((float)g.height * P.elem[1][1]), (ox - 1.0f) / P.elem[0][0], (oy - 1.0f) / P.elem[1][1]);
}

// A pair of the light and the visibility, and the surfaces they are at
static void set_input(Program& p, const Desc& desc, const Grid& g, const Pair& from) {
    const md_float4x4_t& P = desc.view->matrix.curr.proj;
    p.texture("u_light",      GL_TEXTURE_2D, from.light);
    p.texture("u_visibility", GL_TEXTURE_2D, from.visibility);
    p.texture("u_depth",      GL_TEXTURE_2D, g.depth  ? g.depth  : desc.gbuffer->depth);
    p.texture("u_normal",     GL_TEXTURE_2D, g.normal ? g.normal : desc.gbuffer->normal);
    // z of view space from that of the device: (P32 - d P33) / (d P23 - P22)
    p.set("u_linearize", md_float4_set(-P.elem[3][3], P.elem[3][2], P.elem[2][3], -P.elem[2][2]));
    p.set("u_unproject", unproject(g, P));
    p.set("u_perspective", is_perspective(P) ? 1.0f : 0.0f);
}

// ### FROM VIEW TO VIEW ###
//
// The light is at the surfaces, whatever they are seen from: what was found of it is looked up where they were on screen in the last
// view, and the sums of this one begin with it. But the lights turn with the view. How much of what was found is still true then
// was measured (a protein of spheres, a key light of 10 degrees): turned by 16 degrees, what lights the surfaces from all around
// and from each other is off by as much as the mean of 400 samples is. The shadow of the key light is off by as much as that of
// 35 after 2 degrees, and of 3 after 8.

//
// What is seen through the translucent is at many distances at once, and only one of them can be followed (PASS_LAYERS_CARRY): it is
// soon off, by the more the longer it is carried, and has the shortest memory but for the key light.

constexpr float CARRY_LIGHT = 15.0f;            // Degrees the lights turn until a third (1 / e) of them is left
constexpr float CARRY_LAYERS = 3.0f;
constexpr float CARRY_KEY = 0.07f;              // The same for the key light, in radii of it
constexpr float CARRY_KEY_RADIUS_MIN = 1.0e-3f;
constexpr float CARRY_LIGHT_MOVED = 1.0f;       // And how far the atoms move until then (Desc::moved), Å
constexpr float CARRY_KEY_MOVED = 0.3f;
constexpr float CARRY_LAYERS_MOVED = 1.0f;

struct Turned { float light, key, layers; };    // What is left of the samples of each

static Turned turned(const Desc& desc, md_float3_t light_dir, const Grid& from) {
    const float angle = acosf(MD_CLAMP(md_float3_dot(light_dir, from.last.light_dir), -1.0f, 1.0f));
    const float moved = desc.followed ? desc.moved : 0.0f;
    return {
        .light  = expf(-angle / (float)MD_DEG_TO_RAD(CARRY_LIGHT) - moved / CARRY_LIGHT_MOVED),
        .key    = expf(-angle / (CARRY_KEY * MD_MAX(desc.light_radius, CARRY_KEY_RADIUS_MIN)) - moved / CARRY_KEY_MOVED),
        .layers = expf(-angle / (float)MD_DEG_TO_RAD(CARRY_LAYERS) - moved / CARRY_LAYERS_MOVED),
    };
}

// Samples of the one grid to one of the other: a finer one shares each between more pixels
static float worth(const Grid& to, const Grid& from) {
    const float r = (float)to.scale / (float)from.scale;
    return MD_MIN(r * r, 1.0f);
}

static void begin_surfaces(const Desc& desc, md_float3_t light_dir, const Grid* from) {
    const auto& m = desc.view->matrix.curr;
    const Grid& g = *gl.grid;
    PUSH_GPU_SECTION("Carry")
    if (from) {
        const Turned keep = turned(desc, light_dir, *from);
        Program p(gl.carry);
        set_input(p, desc, g, from->sum);
        p.texture("u_last_surface", GL_TEXTURE_2D, from->surface);
        p.set("u_to_last", md_float4x4_mul(from->last.view, md_float4x4_inverse(m.view)));
        p.set("u_last_proj", proj_on(*from, from->last.proj_no_jitter));
        p.set("u_proj", proj_on(g, m.proj_no_jitter));
        p.set("u_last_unproject", unproject(*from, from->last.proj));
        p.set("u_most", (float)desc.carry_most);
        p.set("u_keep", keep.light, keep.key);
        p.set("u_worth", worth(g, *from));
        p.texture("u_velocity", GL_TEXTURE_2D, desc.gbuffer->velocity);
        p.set("u_followed", desc.followed ? 1 : 0);
        p.set("u_moved", desc.moved);
        p.set("u_scale", g.scale);
        draw_into(g.means);
    }
    Program p(gl.begin);
    set_input(p, desc, g, g.means);
    p.set("u_any", from ? 1.0f : 0.0f);
    draw_into(g.fbo_begin);
    POP_GPU_SECTION()
}

static void begin_layers(const Desc& desc, const md_gl_lighting_t& light, float environment, md_float3_t light_dir, const Grid* from) {
    const auto& m = desc.view->matrix.curr;
    const Grid& g = *gl.grid;
    PUSH_GPU_SECTION("Carry layers")
    if (from) {
        add_samples(desc, light, environment, true, true);
        const md_float4x4_t to_last = md_float4x4_mul(from->last.view, md_float4x4_inverse(m.view));
        const md_float3_t middle = md_float3_set(0.5f * (scene.layers.min[0] + scene.layers.max[0]), 0.5f * (scene.layers.min[1] + scene.layers.max[1]), 0.5f * (scene.layers.min[2] + scene.layers.max[2]));
        Program p(gl.layers_carry);
        p.texture("u_light",     GL_TEXTURE_2D, from->layers.light);
        p.texture("u_reference", GL_TEXTURE_2D, from->layers.reference);
        p.texture("u_features",  GL_TEXTURE_2D, from->layers.features);
        p.texture("u_here",      GL_TEXTURE_2D, g.guide.light);
        p.set("u_unproject", unproject(g, m.proj_no_jitter));
        p.set("u_last_unproject", unproject(*from, from->last.proj_no_jitter));
        p.set("u_near", desc.view->clip_planes.near);
        p.set("u_last_near", from->last.near);
        p.set("u_perspective", is_perspective(m.proj) ? 1.0f : 0.0f);
        p.set("u_to_last", to_last);
        p.set("u_last_proj", proj_on(*from, from->last.proj_no_jitter));
        p.set("u_middle", md_float4x4_mul_float3(m.view, middle, 1.0f));
        p.set("u_most", (float)desc.carry_most);
        p.set("u_keep", turned(desc, light_dir, *from).layers);
        p.set("u_worth", worth(g, *from));
        draw_into(g.layers.fbo_carry);
    }
    Program p(gl.layers_begin);
    p.texture("u_light",     GL_TEXTURE_2D, g.means.light);
    p.texture("u_reference", GL_TEXTURE_2D, g.means.visibility);
    p.texture("u_features",  GL_TEXTURE_2D, g.guide.visibility);
    p.set("u_any", from ? 1.0f : 0.0f);
    draw_into(g.layers.fbo);
    POP_GPU_SECTION()
}

// What the samples come to: their means, the noise taken out, and how much of them to use
static void resolve(const Desc& desc) {
    const Grid& g = *gl.grid;
    // Screen space is off by about a tenth, more where things are thin
    constexpr float SCREEN_SPACE_ERROR = 0.12f;
    auto set_resolve = [&](const Program& p, bool on) {
        p.set("u_output", on ? 1 : 0);
        p.set("u_expected", desc.prior ? SCREEN_SPACE_ERROR * SCREEN_SPACE_ERROR : 0.0f);
        p.set("u_strength", desc.occlusion_power);
        p.set("u_shadows", desc.shadows ? 1.0f : 0.0f);
    };

    {
        Program p(gl.mean);
        set_input(p, desc, g, g.sum);
        p.set("u_even", 0.2f);
        draw_into(g.means);
    }
    if (!desc.denoise) {
        Program p(gl.resolve);
        set_input(p, desc, g, g.means);
        set_resolve(p, true);
        draw_into(g.result);
        return;
    }

    PUSH_GPU_SECTION("Denoise")
    {
        Program p(gl.fit);
        set_input(p, desc, g, g.means);
        set_resolve(p, false);
        // There is none yet, but something has to be bound
        p.texture("u_guide",          GL_TEXTURE_2D, g.means.light);
        p.texture("u_guide_variance", GL_TEXTURE_2D, g.means.visibility);
        p.set("u_guided", 0);
        p.set("u_radius", 2);
        p.set("u_sparse", desc.moving ? 1 : 0);
        draw_into(g.guide);
    }
    {
        Program p(gl.fit);
        set_input(p, desc, g, g.means);
        set_resolve(p, true);
        p.texture("u_guide",          GL_TEXTURE_2D, g.guide.light);
        p.texture("u_guide_variance", GL_TEXTURE_2D, g.guide.visibility);
        p.set("u_guided", 1);
        p.set("u_radius", 6);
        p.set("u_sparse", desc.moving ? 1 : 0);
        p.set("u_guard", md_float3_set(3.0f, 3.0f, 2.0f));
        draw_into(g.result);
    }
    POP_GPU_SECTION()
}

// The surfaces for the coarse grid
static void shrink_surfaces(const Desc& desc) {
    const Grid& g = *gl.grid;
    Program p(gl.shrink);
    p.texture("u_depth",  GL_TEXTURE_2D, desc.gbuffer->depth);
    p.texture("u_normal", GL_TEXTURE_2D, desc.gbuffer->normal);
    p.set("u_scale", g.scale);
    draw_into(g.fbo_surfaces);
}

// Its result for all pixels
static void enlarge(const Desc& desc) {
    const Grid& g = *gl.grid;
    const Grid& all = gl.grids[0];
    PUSH_GPU_SECTION("Enlarge")
    glViewport(0, 0, gl.width, gl.height);
    Program p(desc.beside ? gl.beside : gl.enlarge);
    if (desc.beside) {
        p.texture("u_still_light",      GL_TEXTURE_2D, all.result.light);
        p.texture("u_still_visibility", GL_TEXTURE_2D, all.result.visibility);
        p.texture("u_last_surface",     GL_TEXTURE_2D, all.surface);
        p.set("u_to_last", md_float4x4_mul(all.last.view, md_float4x4_inverse(desc.view->matrix.curr.view)));
        p.set("u_last_proj", all.last.proj);
        p.set("u_last_unproject", unproject(all, all.last.proj));
    }
    set_input(p, desc, all, g.result);
    p.texture("u_coarse_depth",  GL_TEXTURE_2D, g.depth);
    p.texture("u_coarse_normal", GL_TEXTURE_2D, g.normal);
    p.set("u_coarse_unproject", unproject(g, desc.view->matrix.curr.proj));
    p.set("u_scale", g.scale);
    draw_into(desc.beside ? gl.of_beside : all.result);
    POP_GPU_SECTION()
}

// What the image of the translucent is to be scaled by, from the samples of them. The means and the guide are done with by then
static void resolve_layers(const Desc& desc) {
    const Grid& g = *gl.grid;
    PUSH_GPU_SECTION("Layers")
    {
        Program p(gl.layers_mean);
        p.texture("u_light",     GL_TEXTURE_2D, g.layers.light);
        p.texture("u_reference", GL_TEXTURE_2D, g.layers.reference);
        p.texture("u_features",  GL_TEXTURE_2D, g.layers.features);
        p.set("u_even", 0.2f);
        draw_into(g.means);
    }
    auto fit = [&](GLuint fbo, bool guided, int radius, bool output) {
        Program p(gl.layers_fit);
        p.texture("u_light",     GL_TEXTURE_2D, g.means.light);
        p.texture("u_reference", GL_TEXTURE_2D, g.means.visibility);
        p.texture("u_features",  GL_TEXTURE_2D, g.layers.features);
        p.texture("u_guide",     GL_TEXTURE_2D, guided ? g.guide.light : g.means.light);
        p.set("u_guided", guided ? 1 : 0);
        p.set("u_radius", radius);
        p.set("u_sparse", desc.moving ? 1 : 0);
        p.set("u_output", output ? 1 : 0);
        // The image has no shadows at all of its own
        constexpr float UNLIT_ERROR = 0.25f;
        p.set("u_expected", desc.prior ? UNLIT_ERROR * UNLIT_ERROR : 0.0f);
        draw_into(fbo);
    };
    if (desc.denoise) {
        fit(g.guide.fbo, false, 2, false);
        fit(g.layers.fbo_result, true, 6, true);
    } else {
        fit(g.layers.fbo_result, false, 0, true);
    }
    POP_GPU_SECTION()
}

// The passes of a view that moves, from this one that does not, drawn beside their targets. The driver compiles a program when it is
// first drawn with, and again for other kinds of textures and targets: the first frame of a turn would wait half a second for them
static void rehearse(Desc desc, const md_gl_lighting_t& light, float environment, md_float3_t light_dir) {
    Grid* const still = gl.grid;
    const Grid* from = still;
    desc.moving = true;
    Grid& g = ensure_grid(MD_CLAMP(desc.moving_scale, 2, GRID_SCALE_MAX));
    gl.rehearsing = true;
    gl.grid = &g;
    shrink_surfaces(desc);
    begin_surfaces(desc, light_dir, from);
    add_samples(desc, light, environment, false);
    if (scene_has_layers()) {
        begin_layers(desc, light, environment, light_dir, from);
        add_samples(desc, light, environment, true);
    }
    resolve(desc);
    if (scene_has_layers()) resolve_layers(desc);
    enlarge(desc);
    gl.rehearsing = false;
    gl.grid = still;
}

// The light of a view beside the one that stands still, whose samples stay as they are
static Light trace_beside(const Desc& desc, const md_gl_lighting_t& light, float environment, md_float3_t light_dir) {
    constexpr int PARTS = 4096;         // All but none, as samples are of what is new
    Grid* const still = gl.grid;
    const int parts = gl.parts, part = gl.part, part_samples = gl.part_samples, samples = gl.samples;
    if (!gl.of_beside.fbo) pair_create(&gl.of_beside, GL_RGBA16F, gl.width, gl.height);
    Grid& g = ensure_grid(MD_CLAMP(desc.moving_scale, 2, GRID_SCALE_MAX));
    const bool layers = scene_has_layers();

    gl.grid = &g;
    gl.first  += samples;
    gl.samples = 0;
    gl.parts   = PARTS;
    gl.part    = 0;
    gl.part_samples = MD_MAX(desc.samples, 1);
    glViewport(0, 0, g.width, g.height);
    shrink_surfaces(desc);
    begin_surfaces(desc, light_dir, still);
    PUSH_GPU_SECTION("Trace")
    add_samples(desc, light, environment, false);
    POP_GPU_SECTION()
    if (layers) {
        begin_layers(desc, light, environment, light_dir, still);
        PUSH_GPU_SECTION("Trace layers")
        add_samples(desc, light, environment, true);
        POP_GPU_SECTION()
    }
    resolve(desc);
    if (layers) resolve_layers(desc);
    enlarge(desc);

    gl.first  += gl.part_samples - samples;
    gl.grid    = still;
    gl.samples = samples;
    gl.parts   = parts;
    gl.part    = part;
    gl.part_samples = part_samples;
    return {
        .light      = gl.of_beside.light,
        .visibility = gl.of_beside.visibility,
        .layers     = layers ? g.layers.result : 0,
        .layers_scale = g.scale,
        .samples    = samples,
        .done       = true,
    };
}

void drop_beside() {
    if (gl.of_beside.fbo) pair_free(&gl.of_beside);
}

void restart(int first_sample) {
    gl.key = 0;
    gl.resolved = 0;
    gl.first = first_sample;
    gl.turn = 0;
    gl.samples = gl.part = 0;
}

Light trace(const Desc& desc) {
    MD_ASSERT(desc.gbuffer && desc.view);
    const int width = desc.gbuffer->width, height = desc.gbuffer->height;
    if (!scene.valid || width <= 0 || height <= 0 || !ensure_programs()) return {.done = true};

    GLint fbo = 0, viewport[4] = {};
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &fbo);
    glGetIntegerv(GL_VIEWPORT, viewport);
    PUSH_GPU_SECTION("Ray tracing")
    ensure_size(width, height);
    Grid& g = ensure_grid(desc.moving && !desc.beside ? MD_CLAMP(desc.moving_scale, 1, GRID_SCALE_MAX) : 1);
    const bool layers = scene_has_layers();

    const md_gl_lighting_t light = md_gl_lighting(desc.shading.mode);
    const float environment = MD_MAX(desc.shading.environment, 0.0f);

    // What the samples are of
    const auto& m = desc.view->matrix.curr;
    uint64_t key = md_hash64(&light, sizeof(light), desc.scene_key);
    const float lit[5] = {environment, desc.shading.light, desc.light_radius, (float)desc.bounces, desc.bounce_light};
    key = md_hash64(lit, sizeof(lit), key);
    const float look[5] = {(float)desc.shading.mode, (float)desc.shading.colors, desc.shading.ambient, desc.shading.specular, desc.shadows ? 1.0f : 0.0f};
    key = md_hash64(look, sizeof(look), key);
    const uint64_t lit_key = key;
    key = md_hash64(&m.view, sizeof(m.view), key);
    key = md_hash64(&m.proj_no_jitter, sizeof(m.proj_no_jitter), key);
    key = key ? key : 1;

    glBindVertexArray(gl.vao);
    glViewport(0, 0, g.width, g.height);
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_CULL_FACE);
    glDisable(GL_BLEND);
    glColorMask(1, 1, 1, 1);

    const auto end = [&] {
        for (int i = units_used - 1; i >= 0; --i) {
            glActiveTexture(GL_TEXTURE0 + i);
            glBindTexture(GL_TEXTURE_2D, 0);
            glBindTexture(GL_TEXTURE_3D, 0);
            glBindTexture(GL_TEXTURE_BUFFER, 0);
        }
        glUseProgram(0);
        glBindVertexArray(0);
        glEnable(GL_DEPTH_TEST);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)fbo);
        glViewport(viewport[0], viewport[1], viewport[2], viewport[3]);
        POP_GPU_SECTION()
    };
    if (desc.beside) {
        Light beside = {.done = true};
        if (&g == gl.grid && gl.lit && lit_key == gl.lit_key) {
            beside = trace_beside(desc, light, environment, direction_to_world(md_float4x4_inverse(m.view), light.light_dir));
        }
        end();
        return beside;
    }

    const bool other = key != gl.key || &g != gl.grid || desc.moving;               // than the last frame's
    const bool carry = other && desc.carry && gl.key && (lit_key == gl.lit_key || desc.followed);   // what is seen, but from elsewhere, or as it moves
    // A view that stops is shown as it was while it moved, until each of its pixels has a sample: with those of some parts only, the parts
    // would be seen. Should it go on before that, then so does the light from there, which has more samples to it
    const bool stopped = other && !desc.moving && key == gl.key && gl.lit;
    const Grid* from = carry ? gl.shown : nullptr;
    gl.grid = &g;
    if (other && !stopped) gl.shown = &g;
    if (g.scale > 1) shrink_surfaces(desc);
    const md_float3_t light_dir = direction_to_world(md_float4x4_inverse(m.view), light.light_dir);
    if (other) {
        gl.first += gl.samples + (gl.part > 0 ? gl.part_samples : 0);
        gl.samples = gl.part = gl.resolved_samples = 0;
        gl.lit = stopped;
        begin_surfaces(desc, light_dir, from);
    }

    // Only between the parts are the sums of as many samples everywhere, but for what was carried over. The result stays until there
    // are a fifth more samples than it is of, or all of them: filtering takes as long as a few samples, and what so few add to many
    // is not seen
    const float how[4] = {desc.denoise ? 1.0f : 0.0f, desc.prior ? 1.0f : 0.0f, desc.shadows ? 1.0f : 0.0f, desc.occlusion_power};
    const uint64_t of = md_hash64(how, sizeof(how), key);
    const auto all = [&]() { return gl.samples >= desc.samples_max && !desc.moving; };
    const auto due = [&]() {
        return gl.part == 0 && (of != gl.resolved || (gl.samples > gl.resolved_samples && (all() || gl.samples * 5 >= gl.resolved_samples * 6)));
    };

    bool first = true;
    for (bool trace = !all(); trace; first = false) {
        if (desc.moving) {
            gl.parts = MD_MAX(desc.parts, 1);
            gl.part  = gl.turn++ % gl.parts;
            gl.part_samples = MD_MAX(desc.samples, 1);
        } else if (gl.part == 0) {
            gl.parts = MD_MAX(desc.parts, 1);
            gl.part_samples = MD_MAX(desc.samples, 1);
        }
        PUSH_GPU_SECTION("Trace")
        add_samples(desc, light, environment, false);
        POP_GPU_SECTION()
        if (layers) {
            if (other && first) begin_layers(desc, light, environment, light_dir, from);
            PUSH_GPU_SECTION("Trace layers")
            add_samples(desc, light, environment, true);
            POP_GPU_SECTION()
        }
        if (desc.moving) {
            // Not all have as many of them: not counted, but those of a view that stands still go on from there
            gl.first += key_samples(desc);
            gl.part = 0;
            break;
        }
        if (++gl.part == gl.parts) {
            gl.part = 0;
            gl.samples += gl.part_samples;
        }
        trace = desc.more && desc.more(desc.user) && !all() && !due();
    }
    if (other) {
        gl.key     = key;
        gl.lit_key = lit_key;
        g.last     = {m.view, m.proj, m.proj_no_jitter, light_dir, desc.view->clip_planes.near};
    }

    const bool done = all();
    if ((carry && !stopped) || due()) {
        resolve(desc);
        if (layers) resolve_layers(desc);
        if (g.scale > 1) enlarge(desc);
        gl.resolved = of;
        gl.resolved_samples = gl.samples;
        gl.shown = &g;
        gl.lit = true;
    }

    bool& rehearsed = gl.rehearsed[scene.info.copies > 0][scene.info.translucent > 0][scene.info.volumes];
    if (!rehearsed && desc.carry && !desc.moving && gl.shown == &g) {
        rehearse(desc, light, environment, light_dir);
        rehearsed = true;
    }

    end();
    return {
        .light      = gl.lit ? gl.grids[0].result.light : 0,
        .visibility = gl.lit ? gl.grids[0].result.visibility : 0,
        .layers     = gl.lit && layers ? gl.shown->layers.result : 0,
        .layers_scale = gl.shown->scale,
        .samples    = gl.samples,
        .done       = done,
    };
}

// Into the target that is bound
static void enlarge_layers(GLuint layers, int scale, GLuint radiance) {
    Program p(gl.layers_enlarge);
    p.texture("u_light",    GL_TEXTURE_2D, layers);
    p.texture("u_radiance", GL_TEXTURE_2D, radiance);
    p.set("u_scale", scale);
    glDrawArrays(GL_TRIANGLES, 0, 3);
    glBindTexture(GL_TEXTURE_2D, 0);        // The last, the other is bound over
}

void shade_layers(const Light& light, uint32_t radiance) {
    if (!light.layers || !radiance) return;
    GLint fbo = 0, viewport[4] = {};
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &fbo);
    glGetIntegerv(GL_VIEWPORT, viewport);
    PUSH_GPU_SECTION("Light layers")
    if (!gl.fbo) glGenFramebuffers(1, &gl.fbo);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, gl.fbo);
    glDrawBuffer(GL_COLOR_ATTACHMENT0);
    glBindVertexArray(gl.vao);
    glViewport(0, 0, gl.width, gl.height);
    glDisable(GL_DEPTH_TEST);
    glDisable(GL_CULL_FACE);
    glDisable(GL_BLEND);
    uint32_t layers = light.layers;
    if (light.layers_scale > 1) {
        layers = gl.grids[0].guide.visibility;      // Of no use after its pass
        glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, layers, 0);
        enlarge_layers(light.layers, light.layers_scale, radiance);
    }
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, radiance, 0);
    // What is there and as much of it as the texture says, which may be less than nothing. The coverage stays
    glEnable(GL_BLEND);
    glBlendEquation(GL_FUNC_ADD);
    glBlendFuncSeparate(GL_DST_COLOR, GL_ONE, GL_ZERO, GL_ONE);
    {
        Program p(gl.layers_apply);
        p.texture("u_light", GL_TEXTURE_2D, layers);
        glDrawArrays(GL_TRIANGLES, 0, 3);
        glBindTexture(GL_TEXTURE_2D, 0);
    }
    glDisable(GL_BLEND);
    glEnable(GL_DEPTH_TEST);
    glUseProgram(0);
    glBindVertexArray(0);
    glFramebufferTexture2D(GL_DRAW_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, 0, 0);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, (GLuint)fbo);
    glViewport(viewport[0], viewport[1], viewport[2], viewport[3]);
    POP_GPU_SECTION()
}

}  // namespace raytrace
