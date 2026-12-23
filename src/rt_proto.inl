// PROTOTYPE (scratch only): the light at the surfaces of the G-buffer, path traced in a fragment shader against a BVH over what
// is drawn: the spheres, capsules and triangles captured from the renderer's own vertex shaders.
extern "C" {
    typedef void (*md_gl_capture_fn)(void* user, const md_gl_batch_t* batch, const float* data, size_t vertices, size_t stride);
    extern md_gl_capture_fn md_gl_capture; extern void* md_gl_capture_user;
}
} namespace isomesh { extern int proto_pieces; extern void (*proto_capture)(const float* xyz, size_t triangles, md_float4_t color); }
namespace proto {
struct RtPrim { float p0[3], w; float p1[3], c0; float p2[3], c1; };      // w > 0: a sphere of it, < 0: a capsule p0 p1 of -w, 0: a triangle
struct RtNode { float lo[2][3], hi[2][3]; int child[2]; };              // child < 0: ~(first << 3 | count - 1)
struct RtBuf { GLuint buf, tex; };
static std::vector<RtPrim> rt_prims; static std::vector<RtNode> rt_nodes; static size_t rt_kind[3];
static RtBuf rt_prim_buf, rt_node_buf, rt_kid_buf; static GLuint rt_prog, rt_resolve, rt_fbo, rt_tex[2], rt_out_fbo, rt_out[2]; static int rt_w, rt_h, rt_frame; static uint64_t rt_key, rt_scene; static bool rt_built; static int rt_still, rt_scene_still, rt_base, rt_spp = 1, rt_stride = 4; static float rt_dt = 0, rt_build_ms = 0;

static void rt_reset() { rt_built = false; rt_frame = 0; rt_key = 0; if (rt_prog) { glDeleteProgram(rt_prog); rt_prog = 0; } }
static float rt_pack(const float* c) { auto q = [](float x) { return (uint32_t)(MD_CLAMP(x, 0.0f, 1.0f) * 255.0f + 0.5f); }; return (float)(q(c[0]) | q(c[1]) << 8 | q(c[2]) << 16); }
static void rt_sphere(md_float3_t c, float r, float col) { if (r > 0) { rt_prims.push_back({{c.x, c.y, c.z}, r, {}, col, {}, col}); rt_kind[0]++; } }
static void rt_capsule(md_float3_t a, md_float3_t b, float r, float ca, float cb) { const md_float3_t d = b - a; if (!(r > 0)) return; if (md_float3_dot(d, d) < 1e-10f) { rt_sphere(a, r, ca); return; } rt_prims.push_back({{a.x, a.y, a.z}, -r, {b.x, b.y, b.z}, ca, {}, cb}); rt_kind[1]++; }
static void rt_triangle(md_float3_t a, md_float3_t b, md_float3_t c, float col) { const md_float3_t n = md_float3_cross(b - a, c - a); if (md_float3_dot(n, n) < 1e-14f) return; rt_prims.push_back({{a.x, a.y, a.z}, 0, {b.x, b.y, b.z}, col, {c.x, c.y, c.z}, col}); rt_kind[2]++; }

static void rt_capture(void*, const md_gl_batch_t* batch, const float* data, size_t vertices, size_t stride) {
    auto v3 = [](const float* p) { return md_float3_set(p[0], p[1], p[2]); };
    if (batch->kind == MD_GL_SPLINES || batch->kind == MD_GL_TRIANGLES) {
        for (size_t i = 0; i + 2 < vertices; i += 3) {
            const float *a = data + i * stride, *b = a + stride, *c = b + stride;
            if ((a[0] == 2 && a[1] == 2 && a[2] == 2) || a[10] <= 0) continue;
            const float col[3] = {(a[7] + b[7] + c[7]) / 3, (a[8] + b[8] + c[8]) / 3, (a[9] + b[9] + c[9]) / 3};
            rt_triangle(v3(a + 4), v3(b + 4), v3(c + 4), rt_pack(col));
        }
        return;
    }
    for (size_t i = 0; i < vertices; i += 6) {       // a quad each, all six alike but for the position
        const float* d = data + i * stride;
        if (d[0] == 2 && d[1] == 2 && d[2] == 2) continue;
        d += 4;
        if (batch->kind == MD_GL_SPHERES) { rt_sphere(v3(d), d[3], rt_pack(d + 4)); continue; }
        if (batch->kind == MD_GL_STICKS) {
            const md_float3_t pa = v3(d), pb = v3(d + 3), side = v3(d + 8), e = pb - pa; const float r = d[6]; int shape; memcpy(&shape, d + 7, 4); uint32_t n; memcpy(&n, d + 13, 4); n = MD_MIN(n, 4096u);
            const float* sub = d + 11; const float* dash = d + 14; const float ca = rt_pack(d + 18), cb = rt_pack(d + 22);
            enum { ROUND, CYLINDER, DOUBLE, TRIPLE, PARTNER, GAP, CONE, DASHED };
            if (shape == ROUND) rt_capsule(pa, pb, r, ca, cb);
            else if (shape == DOUBLE || shape == TRIPLE) {
                const md_float3_t o = side * sub[0];
                rt_capsule(pa - o, pb - o, sub[1], ca, cb); rt_capsule(pa + o, pb + o, sub[1], ca, cb); if (shape == TRIPLE) rt_capsule(pa, pb, sub[1], ca, cb);
                rt_sphere(pa, r, ca); rt_sphere(pb, r, cb);
            } else if (shape == CONE) {     // as a row of spheres, roughly
                const int k = 12; for (int j = 0; j <= k; ++j) { const float t = (float)j / k; rt_sphere(pa + e * t, sub[0] + (sub[1] - sub[0]) * t, t < 0.5f ? ca : cb); }
            } else {
                if (shape == DASHED) { rt_sphere(pa, r, ca); rt_sphere(pb, r, cb); }
                const float s0 = dash[2], s1 = 1 - dash[3], rd = dash[0], fill = dash[1], len = md_float3_length(e);
                const float period = (s1 - s0) / ((float)n - 1 + fill), pull = MD_MIN(rd / len, 0.45f * period * fill);      // flat ends, as round ones as long
                for (uint32_t j = 0; j < n; ++j) { const float t0 = s0 + j * period + pull, t1 = s0 + j * period + period * fill - pull; const float col = 0.5f * (t0 + t1) < 0.5f ? ca : cb; rt_capsule(pa + e * t0, pa + e * t1, rd, n == 1 ? ca : col, n == 1 ? cb : col); }
            }
        } else if (batch->kind == MD_GL_CIRCLES) {
            const md_float3_t c = v3(d), x = v3(d + 6), y = md_float3_cross(v3(d + 3), x); const float R = d[9], r = d[10]; uint32_t n, dashes, q; memcpy(&n, d + 11, 4); memcpy(&dashes, d + 12, 4); memcpy(&q, d + 13, 4);
            const float col = (float)(q & 0xFFFFFF); if (n > 8 || dashes > 8) continue; const int k = dashes ? (int)(n * dashes) : 18; const float step = 6.2831853f / k, fill = dashes ? 0.5f : 1.0f;
            auto at = [&](float a) { return c + (x * cosf(a) + y * sinf(a)) * R; };
            for (int j = 0; j < k; ++j) rt_capsule(at((j + 0.5f - 0.5f * fill) * step), at((j + 0.5f + 0.5f * fill) * step), r, col, col);
        } else if (batch->kind == MD_GL_SLABS) {
            const md_float3_t c = v3(d), nn = v3(d + 3), x = v3(d + 6), y = md_float3_cross(nn, x); uint32_t n; memcpy(&n, d + 25, 4); const float col = rt_pack(d + 26), r = batch->slabs.radius, h = r * MD_CLAMP(batch->slabs.plate, 0.0f, 1.0f);
            auto at = [&](uint32_t k) { return c + x * d[9 + 2 * k] + y * d[10 + 2 * k]; };
            for (uint32_t k = 0; k < n && (n > 2 || k == 0); ++k) rt_capsule(at(k), at((k + 1) % n), r, col, col);
            for (uint32_t k = 1; k + 1 < n; ++k) for (int s = -1; s <= 1; s += 2) rt_triangle(at(0) + nn * (h * s), at(k) + nn * (h * s), at(k + 1) + nn * (h * s), col);
        }
    }
}
static void rt_capture_mesh(const float* p, size_t n, md_float4_t color) { const float c = rt_pack(color.elem); for (size_t i = 0; i < n; ++i, p += 9) rt_triangle({p[0], p[1], p[2]}, {p[3], p[4], p[5]}, {p[6], p[7], p[8]}, c); }

struct RtBox { float lo[3] = {1e30f, 1e30f, 1e30f}, hi[3] = {-1e30f, -1e30f, -1e30f};
    void add(const RtBox& b) { for (int k = 0; k < 3; ++k) { lo[k] = MD_MIN(lo[k], b.lo[k]); hi[k] = MD_MAX(hi[k], b.hi[k]); } }
    float area() const { const float x = hi[0] - lo[0], y = hi[1] - lo[1], z = hi[2] - lo[2]; return x < 0 ? 0 : x * y + y * z + z * x; } };
struct RtRef { RtBox b; float c[3]; uint32_t i; };
// Of refs[first, first + count): appends the nodes and returns the child code. Binned SAH
static int rt_build(RtRef* refs, uint32_t first, uint32_t count, std::vector<RtNode>& out, const RtBox& box, int depth, uint32_t leaf) {
    auto leaf_of = [&] { return ~(int)(first << 3 | (count - 1)); };
    if (count <= leaf) return leaf_of();
    RtBox cb; for (uint32_t i = first; i < first + count; ++i) for (int k = 0; k < 3; ++k) { cb.lo[k] = MD_MIN(cb.lo[k], refs[i].c[k]); cb.hi[k] = MD_MAX(cb.hi[k], refs[i].c[k]); }
    const int B = 16; float best = 1e30f; int axis = -1, split = 0;
    for (int k = 0; k < 3; ++k) {
        const float e = cb.hi[k] - cb.lo[k]; if (e < 1e-6f) continue;
        RtBox bb[B]; uint32_t bn[B] = {}; const float s = B * 0.9999f / e;
        for (uint32_t i = first; i < first + count; ++i) { const int j = (int)((refs[i].c[k] - cb.lo[k]) * s); bb[j].add(refs[i].b); bn[j]++; }
        float ra[B]; RtBox r; uint32_t n = 0; for (int j = B - 1; j > 0; --j) { r.add(bb[j]); n += bn[j]; ra[j] = r.area() * n; }
        RtBox l; n = 0; for (int j = 0; j < B - 1; ++j) { l.add(bb[j]); n += bn[j]; if (n == 0 || n == count) continue; const float c = l.area() * n + ra[j + 1]; if (c < best) { best = c; axis = k; split = j; } }
    }
    uint32_t mid;
    if (axis < 0) mid = first + count / 2;
    else {
        if (count <= 8 && best + box.area() >= box.area() * count) return leaf_of();
        const float s = B * 0.9999f / (cb.hi[axis] - cb.lo[axis]), o = cb.lo[axis];
        mid = (uint32_t)(std::partition(refs + first, refs + first + count, [&](const RtRef& r) { return (int)((r.c[axis] - o) * s) <= split; }) - refs);
    }
    RtBox b[2]; for (uint32_t i = first; i < first + count; ++i) b[i >= mid].add(refs[i].b);
    const int self = (int)out.size(); out.push_back({});
    int child[2];
    if (depth < 4 && count > 20000) {   // the second half on another thread, its nodes appended after
        std::vector<RtNode> other; auto f = std::async(std::launch::async, [&] { return rt_build(refs, mid, first + count - mid, other, b[1], depth + 1, leaf); });
        child[0] = rt_build(refs, first, mid - first, out, b[0], depth + 1, leaf); child[1] = f.get();
        const int base = (int)out.size(); for (auto& n : other) for (int& x : n.child) if (x >= 0) x += base;
        if (child[1] >= 0) child[1] += base;
        out.insert(out.end(), other.begin(), other.end());
    } else { child[0] = rt_build(refs, first, mid - first, out, b[0], depth + 1, leaf); child[1] = rt_build(refs, mid, first + count - mid, out, b[1], depth + 1, leaf); }
    RtNode& n = out[self]; for (int j = 0; j < 2; ++j) { for (int k = 0; k < 3; ++k) { n.lo[j][k] = b[j].lo[k]; n.hi[j][k] = b[j].hi[k]; } n.child[j] = child[j]; }
    return self;
}
static void rt_upload(RtBuf& b, GLenum format, const void* data, size_t size) {
    if (!b.buf) { glGenBuffers(1, &b.buf); glGenTextures(1, &b.tex); }
    glBindBuffer(GL_TEXTURE_BUFFER, b.buf); glBufferData(GL_TEXTURE_BUFFER, (GLsizeiptr)size, data, GL_STATIC_DRAW); glBindTexture(GL_TEXTURE_BUFFER, b.tex); glTexBuffer(GL_TEXTURE_BUFFER, format, b.buf); glBindTexture(GL_TEXTURE_BUFFER, 0); glBindBuffer(GL_TEXTURE_BUFFER, 0);
}

static void rt_scene_build(ApplicationState* state, const IsoMeshSurfaces& meshes) {
    const double t0 = now_ms();
    rt_prims.clear(); rt_nodes.clear(); rt_kind[0] = rt_kind[1] = rt_kind[2] = 0;
    // An orthographic view of world space as it is, with everything in it
    md_float3_t lo, hi; bounds(state, &lo, &hi);
    const float grow = (float)get("room", 100), res = (float)get("capture", 4096); float R = 0; for (float x : {lo.x, lo.y, lo.z, hi.x, hi.y, hi.z}) R = MD_MAX(R, fabsf(x)); R += grow;
    const ViewParam cam = state->view.param; ViewParam& vp = state->view.param;
    md_float4x4_t P = md_float4x4_ident(); P.elem[0][0] = P.elem[1][1] = 1 / R; P.elem[2][2] = -1 / R;
    vp.matrix.curr.view = md_float4x4_ident(); vp.matrix.curr.proj = vp.matrix.curr.proj_no_jitter = P; vp.matrix.curr.norm = md_float4x4_ident(); vp.matrix.prev = vp.matrix.curr; vp.jitter.curr = vp.jitter.prev = {0, 0};
    md_gl_capture = rt_capture; isomesh::proto_capture = rt_capture_mesh; isomesh::proto_pieces = (int)get("pieces", 1);
    md_gl_gbuffer_bind(&state->gbuffer); glViewport(0, 0, (int)res, (int)res);
    draw_representations_opaque(state);
    draw_list(state, &state->gfx.world);
    isomesh::draw_opaque(meshes.opaque, md_array_size(meshes.opaque), vp, state->gbuffer);
    md_gl_capture = nullptr; isomesh::proto_capture = nullptr;
    state->view.param = cam;
    const double t1 = now_ms();
    if (rt_prims.empty()) rt_prims.push_back({{1e6f, 1e6f, 1e6f}, 1e-3f, {}, 0, {}, 0});
    std::vector<RtRef> refs(rt_prims.size()); RtBox all;
    for (size_t i = 0; i < refs.size(); ++i) {
        const RtPrim& p = rt_prims[i]; RtRef& r = refs[i]; const float w = fabsf(p.w);
        for (int k = 0; k < 3; ++k) { float a = p.p0[k], b = a; if (p.w <= 0) { a = MD_MIN(a, p.p1[k]); b = MD_MAX(b, p.p1[k]); } if (p.w == 0) { a = MD_MIN(a, p.p2[k]); b = MD_MAX(b, p.p2[k]); } r.b.lo[k] = a - w - 1e-4f; r.b.hi[k] = b + w + 1e-4f; r.c[k] = 0.5f * (a + b); }
        r.i = (uint32_t)i; all.add(r.b);
    }
    const uint32_t leaf = (uint32_t)get("leaf", 2);
    int root = rt_build(refs.data(), 0, (uint32_t)refs.size(), rt_nodes, all, 0, leaf);
    if (root < 0) { RtNode n; for (int k = 0; k < 3; ++k) { n.lo[0][k] = all.lo[k]; n.hi[0][k] = all.hi[k]; n.lo[1][k] = 1e30f; n.hi[1][k] = 1e30f; } n.child[0] = n.child[1] = root; rt_nodes.push_back(n); }
    std::vector<RtPrim> sorted(refs.size()); for (size_t i = 0; i < refs.size(); ++i) sorted[i] = rt_prims[refs[i].i];
    rt_prims.swap(sorted);
    const double t2 = now_ms();
    std::vector<md_float4_t> nodes(rt_nodes.size() * 4);
    for (size_t i = 0; i < rt_nodes.size(); ++i) { const RtNode& n = rt_nodes[i]; md_float4_t* o = &nodes[i * 4];
        o[0] = md_float4_set(n.lo[0][0], n.lo[0][1], n.lo[0][2], (float)n.child[0]); o[1] = md_float4_set(n.hi[0][0], n.hi[0][1], n.hi[0][2], 0); o[2] = md_float4_set(n.lo[1][0], n.lo[1][1], n.lo[1][2], (float)n.child[1]); o[3] = md_float4_set(n.hi[1][0], n.hi[1][1], n.hi[1][2], 0);
        memcpy(&o[1].w, &n.child[0], 4); memcpy(&o[3].w, &n.child[1], 4); }
    // The children as integers: floats would not hold them all, and their bits can be a NaN
    std::vector<int> kids(rt_nodes.size() * 2); for (size_t i = 0; i < rt_nodes.size(); ++i) { kids[2 * i] = rt_nodes[i].child[0]; kids[2 * i + 1] = rt_nodes[i].child[1]; nodes[i * 4 + 1].w = nodes[i * 4 + 3].w = 0; }
    rt_upload(rt_node_buf, GL_RGBA32F, nodes.data(), nodes.size() * 16); rt_upload(rt_prim_buf, GL_RGBA32F, rt_prims.data(), rt_prims.size() * sizeof(RtPrim));
    rt_upload(rt_kid_buf, GL_RG32I, kids.data(), kids.size() * 4);
    glBindFramebuffer(GL_FRAMEBUFFER, state->gbuffer.fbo); rt_build_ms = (float)(now_ms() - t0);
    fprintf(stderr, "PROTO rt: %zu spheres %zu capsules %zu triangles, %zu nodes; capture %.1f ms, build %.1f ms, upload %.1f ms, %.1f MB\n", rt_kind[0], rt_kind[1], rt_kind[2], rt_nodes.size(), t1 - t0, t2 - t1, now_ms() - t2, (nodes.size() * 16 + kids.size() * 4 + rt_prims.size() * sizeof(RtPrim)) / 1048576.0);
}

static void rt_update(ApplicationState* state, const IsoMeshSurfaces& meshes) {
    GLint fbo, vp[4]; glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &fbo); glGetIntegerv(GL_VIEWPORT, vp);
    const int w = state->gbuffer.width, h = state->gbuffer.height;
    const ViewParam& cam = state->view.param; const md_gl_gbuffer_t gb = state->gbuffer;
    // Anything else drawn: the scene again. Anything else seen: the light from nothing
    uint64_t scene = opaque_scene_hash(state), key = md_hash64(&cam.matrix.curr.view, sizeof(cam.matrix.curr.view), md_hash64(&cam.matrix.curr.proj_no_jitter, sizeof(cam.matrix.curr.proj_no_jitter), scene ^ (uint64_t)w << 32 ^ (uint64_t)h));
    const auto light = md_gl_lighting(state->visuals.shading.mode); const float env = MD_MAX(state->visuals.shading.environment, 0.0f), key_s = MD_MAX(state->visuals.shading.light, 0.0f), soft = (float)MD_DEG_TO_RAD(state->visuals.shadows.softness);
    const float lk[3] = {env, key_s, soft}; key = md_hash64(lk, sizeof(lk), key);
    for (size_t i = 0; i < md_array_size(meshes.opaque); ++i) { const auto& m = meshes.opaque[i]; scene = md_hash64(&m.mesh->version, 8, scene); scene = md_hash64(&m.color, 16, scene); scene = md_hash64(&m.model, 64, scene); scene = md_hash64(&m.index_offset, 8, scene); }
    key ^= scene * 31;
    const bool live = get("live", 0) > 0;
    if (live) {     // while anything moves: as today. The tree once the scene has stood still for a moment
        static uint64_t last_scene, last_key; rt_scene_still = scene == last_scene ? rt_scene_still + 1 : 0; rt_still = key == last_key ? rt_still + 1 : 0; last_scene = scene; last_key = key;
        md_gl_post_vis_in = md_gl_post_gi_in = md_gl_post_rt_in = 0;
        if (rt_still < 2 || (scene != rt_scene && rt_scene_still < 4)) { glBindFramebuffer(GL_FRAMEBUFFER, (GLuint)fbo); return; }
        // As many samples as the time given allows: fewer pixels a frame where one for each is too much
        const float dt = 1000.0f * (float)state->app.timing.delta_s, budget = (float)get("budget", 16); rt_dt += (dt - rt_dt) * 0.2f;
        static int wait = 0; if (++wait > 6) { wait = 0; if (rt_dt > 1.2f * budget) { if (rt_spp > 1) rt_spp = MD_MAX(1, (int)(rt_spp * budget / rt_dt)); else rt_stride = MD_MIN(rt_stride * 2, 16); } else if (rt_dt < 0.75f * budget) { if (rt_stride > 1) rt_stride /= 2; else rt_spp = MD_MIN(rt_spp + 1, 16); } }
    }
    if (!rt_built || scene != rt_scene) { rt_scene_build(state, meshes); rt_built = true; rt_scene = scene; rt_key = 0; }
    if (!rt_prog) rt_prog = prog(QUAD, "", slurp("rt.frag"));
    if (!rt_resolve) rt_resolve = prog(QUAD, "", "#version 410 core\nuniform sampler2D a, b; uniform float prior; float w(float n, float k) { return n <= 0.0 ? 0.0 : prior > 0.0 ? n / (n + k * max(0.0, 1.0 - n / 256.0)) : 1.0; } layout(location = 0) out vec4 o0; layout(location = 1) out vec4 o1; void main(){ ivec2 p = ivec2(gl_FragCoord.xy); vec4 s = texelFetch(a, p, 0), t = texelFetch(b, p, 0); float n = max(s.w, 1.0); o0 = vec4(s.rgb / n, w(s.w, 32.0)); o1 = s.w > 0.0 ? vec4(t.xy / n, w(s.w, 4.0), w(s.w, 32.0)) : vec4(1, 1, 0, 0); }\n");
    if (w != rt_w || h != rt_h || !rt_tex[0]) {
        rt_w = w; rt_h = h; rt_key = 0;
        for (GLuint* t : {&rt_tex[0], &rt_tex[1], &rt_out[0], &rt_out[1]}) { if (*t) glDeleteTextures(1, t); glGenTextures(1, t); glBindTexture(GL_TEXTURE_2D, *t); glTexImage2D(GL_TEXTURE_2D, 0, t < &rt_tex[2] && t >= rt_tex ? GL_RGBA32F : GL_RGBA16F, w, h, 0, GL_RGBA, GL_FLOAT, 0); for (GLenum f : {GL_TEXTURE_MIN_FILTER, GL_TEXTURE_MAG_FILTER}) glTexParameteri(GL_TEXTURE_2D, f, GL_NEAREST); }
        if (!rt_fbo) { glGenFramebuffers(1, &rt_fbo); glGenFramebuffers(1, &rt_out_fbo); }
        for (int k = 0; k < 2; ++k) { glBindFramebuffer(GL_FRAMEBUFFER, k ? rt_out_fbo : rt_fbo); for (int j = 0; j < 2; ++j) glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0 + j, GL_TEXTURE_2D, k ? rt_out[j] : rt_tex[j], 0); }
    }
    static const GLenum both[] = {GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1};
    glBindFramebuffer(GL_FRAMEBUFFER, rt_fbo); glDrawBuffers(2, both); glViewport(0, 0, w, h); glDisable(GL_DEPTH_TEST); glDisable(GL_CULL_FACE); glColorMask(1, 1, 1, 1); glDisable(GL_BLEND);
    if (key != rt_key) { rt_key = key; rt_frame = 0; rt_base = 0; const float zero[4] = {}; glClearBufferfv(GL_COLOR, 0, zero); glClearBufferfv(GL_COLOR, 1, zero); }
    glBindVertexArray(empty_vao);
    const int spp = live ? rt_spp : (int)get("spp", 1), stride = live ? rt_stride : (int)get("stride", 1), stop = (int)get("frames", 1 << 20);
    // A tree with a node that leads back up would not end: checked once here, on the CPU
    if (rt_frame == 0) for (size_t i = 0; i < rt_nodes.size(); ++i) for (int c : rt_nodes[i].child) if (c >= 0 ? (size_t)c <= i || (size_t)c >= rt_nodes.size() : (size_t)(~c >> 3) + (~c & 7) >= rt_prims.size()) { fprintf(stderr, "PROTO rt: node %zu is bad\n", i); return; }
    if (glGetUniformLocation(rt_prog, "u_steps") < 0) return;
    if (rt_frame < stop) {
        Timer tm("rt");
        glEnable(GL_BLEND); glBlendEquation(GL_FUNC_ADD); glBlendFunc(GL_ONE, GL_ONE);
        const GLuint p = rt_prog; glUseProgram(p);
        tex(0, GL_TEXTURE_2D, gb.depth); tex(1, GL_TEXTURE_2D, gb.normal); tex(2, GL_TEXTURE_BUFFER, rt_node_buf.tex); tex(3, GL_TEXTURE_BUFFER, rt_prim_buf.tex); tex(4, GL_TEXTURE_BUFFER, rt_kid_buf.tex); ui(p, "u_steps", (int)get("steps", 400));
        ui(p, "u_depth", 0); ui(p, "u_normal", 1); ui(p, "u_nodes", 2); ui(p, "u_prims", 3); ui(p, "u_kids", 4);
        const md_float4x4_t inv_view = md_float4x4_inverse(cam.matrix.curr.view);
        um4(p, "u_inv_vp", inv_view * md_float4x4_inverse(cam.matrix.curr.proj)); um4(p, "u_inv_view", inv_view); um4(p, "u_view", cam.matrix.curr.view);
        glUniform2f(glGetUniformLocation(p, "u_res"), (float)w, (float)h);
        const md_float4_t l4 = md_float4x4_mul_float4(inv_view, md_float4_set(light.light_dir.x, light.light_dir.y, light.light_dir.z, 0)), e4 = md_float4x4_mul_float4(inv_view, md_float4_set(0, 0, 0, 1));
        u3(p, "u_light", md_float3_normalize({l4.x, l4.y, l4.z})); u3(p, "u_eye", {e4.x, e4.y, e4.z}); uf(p, "u_soft", soft);
        u3(p, "u_key", light.light_irradiance * key_s); u3(p, "u_sky", light.sky_radiance * env); u3(p, "u_ground", light.ground_radiance * env);
        if (get("furnace", 0) > 0) { ui(p, "u_furnace", 1); u3(p, "u_key", {0, 0, 0}); u3(p, "u_sky", {1, 1, 1}); u3(p, "u_ground", {1, 1, 1}); }
        ui(p, "u_frame", rt_frame); ui(p, "u_spp", spp); ui(p, "u_stride", stride); ui(p, "u_base", rt_base); ui(p, "u_bounces", (int)get("bounces", 0)); uf(p, "u_eps", (float)get("eps", 0.01)); ui(p, "u_linear", state->visuals.shading.colors == MD_GL_COLORS_LINEAR);
        glDrawArrays(GL_TRIANGLES, 0, 3); glDisable(GL_BLEND);
        rt_frame++; rt_base += spp;
    }
    glBindFramebuffer(GL_FRAMEBUFFER, rt_out_fbo); glDrawBuffers(2, both); glUseProgram(rt_resolve); tex(0, GL_TEXTURE_2D, rt_tex[0]); tex(1, GL_TEXTURE_2D, rt_tex[1]); ui(rt_resolve, "a", 0); ui(rt_resolve, "b", 1); uf(rt_resolve, "prior", live ? 1.0f : 0.0f); glDrawArrays(GL_TRIANGLES, 0, 3);
    if (live) { md_gl_post_rt_in = rt_out[1]; md_gl_post_gi_in = rt_out[0]; }
    else { md_gl_post_vis_in = rt_out[1]; md_gl_post_gi_in = get("bounces", 0) > 0 ? rt_out[0] : 0; }
    for (int i = 0; i < 2; ++i) tex(i, GL_TEXTURE_2D, 0);
    for (int i = 2; i < 5; ++i) tex(i, GL_TEXTURE_BUFFER, 0);
    glBindVertexArray(0); glUseProgram(0); glEnable(GL_DEPTH_TEST); glBindFramebuffer(GL_FRAMEBUFFER, (GLuint)fbo); glViewport(vp[0], vp[1], vp[2], vp[3]);
}

static void rt_window(ApplicationState* state) {
    static bool init = false, on = true; static int bounces = 3; static float budget = 16;
    if (!init) { init = true; reset(state); state->visuals.temporal_aa.jitter = true; state->visuals.ssao.intensity = 5; if (!empty_vao) glGenVertexArrays(1, &empty_vao); }
    ImGui::SetNextWindowPos(ImVec2(20, 60), ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Ray tracing (prototype)", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::Checkbox("Converge when still", &on);
        bool again = ImGui::SliderInt("Bounces", &bounces, 0, 8);
        ImGui::SliderFloat("Frame time, ms", &budget, 6, 60, "%.0f");
        if (again) rt_key = 0;
        ImGui::Text("%zu spheres, %zu sticks, %zu triangles", rt_kind[0], rt_kind[1], rt_kind[2]);
        ImGui::Text("Tree made in %.0f ms", rt_build_ms);
        if (on && rt_still >= 2) ImGui::Text("%d samples (%d a frame, 1 of %d pixels), %.1f ms", rt_base / MD_MAX(rt_stride, 1), rt_spp, rt_stride, rt_dt); else ImGui::Text("%s", on ? "Moving: screen space" : "Off: screen space");
        for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) { const auto& r = state->representation.reps[i]; if (!representation_shown(*state, r)) continue;
            if (r.type == RepresentationType::VdwSurface || (r.type == RepresentationType::ElectronicStructure && !es_mesh_mode(state, r.electronic_structure))) { ImGui::TextUnformatted("Not all shown is traced: raycast surfaces and volumes are not in the tree"); break; } }
    }
    ImGui::End();
    cfg["mode"] = on ? 4 : 0; cfg["live"] = 1; cfg["bounces"] = bounces; cfg["budget"] = budget; cfg["steps"] = 400;
    if (!on) { md_gl_post_vis_in = md_gl_post_gi_in = md_gl_post_rt_in = 0; rt_still = 0; }
}
