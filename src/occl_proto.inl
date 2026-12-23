// PROTOTYPE (scratch only): the visibility of the surroundings (ao) and of the key light (sh) at every pixel, as the mean over
// directions that change with the frame. What answers "is this direction free" is the mode:
//   1 a shadow map from that direction, 2 a march through a density volume, 3 a march through the isosurface's own field
#include <map>
#include <algorithm>
#include <future>
#include <string>
#include <vector>
#include <time.h>
extern "C" { extern uint32_t md_gl_post_gi_in, md_gl_post_rt_in; extern uint32_t md_gl_post_vis_in, md_gl_post_vis_out, md_gl_post_vis_mul; extern float md_gl_post_world_max; }

namespace isomesh { extern int proto_seed; }
namespace proto {
static std::map<std::string, double> cfg;
static double get(const char* k, double d) { auto it = cfg.find(k); return it == cfg.end() ? d : it->second; }
static double now_ms() { timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec * 1e3 + t.tv_nsec * 1e-6; }
static std::map<std::string, std::vector<double>> times;
struct Timer { const char* n; double t0; bool on; Timer(const char* n) : n(n), on(get("bench", 0) > 0) { if (on) { glFinish(); t0 = now_ms(); } } ~Timer() { if (on) { glFinish(); times[n].push_back(now_ms() - t0); } } };

static GLuint accum_tex, accum_fbo, vis_tex, vis_fbo, empty_vao, vol_tex, vol_fbo, atom_vao, atom_vbo;
static std::vector<md_float3_t> recv;
static int W, H, frame, vol_dim[3], vol_mips;
static md_float3_t vol_min, vol_ext; static float voxel;
static size_t atom_n;
static md_gl_gbuffer_t light;
static GLuint p_accum, p_resolve, p_splat, p_field;

static GLuint sh(GLenum t, const std::string& s) {
    GLuint o = glCreateShader(t); const char* c = s.c_str(); glShaderSource(o, 1, &c, 0); glCompileShader(o);
    GLint ok; glGetShaderiv(o, GL_COMPILE_STATUS, &ok); if (!ok) { char b[4096]; glGetShaderInfoLog(o, 4096, 0, b); fprintf(stderr, "PROTO shader error: %s\n", b); }
    return o;
}
static GLuint prog(const std::string& v, const std::string& g, const std::string& f) {
    GLuint p = glCreateProgram(); glAttachShader(p, sh(GL_VERTEX_SHADER, v)); if (!g.empty()) glAttachShader(p, sh(GL_GEOMETRY_SHADER, g)); glAttachShader(p, sh(GL_FRAGMENT_SHADER, f)); glLinkProgram(p);
    GLint ok; glGetProgramiv(p, GL_LINK_STATUS, &ok); if (!ok) { char b[4096]; glGetProgramInfoLog(p, 4096, 0, b); fprintf(stderr, "PROTO link error: %s\n", b); }
    return p;
}
static std::string slurp(const char* name) {
    std::string path = std::string(getenv("AO_SHADER_DIR") ? getenv("AO_SHADER_DIR") : "") + "/" + name;
    FILE* f = fopen(path.c_str(), "rb"); if (!f) { path = std::string(getenv("AO_PROTO") ? getenv("AO_PROTO") : "tools/occlusion_proto") + "/" + name; f = fopen(path.c_str(), "rb"); }
    std::string s; if (f) { char b[4096]; size_t n; while ((n = fread(b, 1, 4096, f)) > 0) s.append(b, n); fclose(f); } return s;
}
static const char* QUAD = "#version 410 core\nvoid main(){ vec2 p = vec2(gl_VertexID & 1, gl_VertexID >> 1) * 4.0 - 1.0; gl_Position = vec4(p, 0, 1); }\n";

static void rt_reset();
// Called when a variant starts
static void reset(ApplicationState* state) {
    cfg.clear(); times.clear(); frame = 0; W = 0;
    std::string c = slurp("proto.cfg"); size_t i = 0;
    while (i < c.size()) { size_t e = c.find('\n', i); if (e == std::string::npos) e = c.size(); std::string l = c.substr(i, e - i); size_t q = l.find('='); if (q != std::string::npos) cfg[l.substr(0, q)] = atof(l.c_str() + q + 1); i = e + 1; }
    for (GLuint* p : {&p_accum, &p_resolve, &p_splat, &p_field}) { if (*p) glDeleteProgram(*p); *p = 0; }
    if (vol_tex) { glDeleteTextures(1, &vol_tex); vol_tex = 0; }
    if (!empty_vao) glGenVertexArrays(1, &empty_vao);
    p_accum   = prog(QUAD, "", slurp("proto_accum.frag"));
    p_resolve = prog(QUAD, "", "#version 410 core\nuniform sampler2D a; uniform float power; out vec4 o; void main(){ vec4 s = texelFetch(a, ivec2(gl_FragCoord.xy), 0); float ao = s.y > 0.0 ? s.x / s.y : 1.0; o = vec4(pow(ao, power), s.w > 0.0 ? s.z / s.w : 1.0, 0, 0); }\n");
    p_splat   = prog(slurp("proto_splat.vert"), slurp("proto_splat.geom"), slurp("proto_splat.frag"));
    p_field   = prog(QUAD, "", slurp("proto_field.frag"));
    state->visuals.temporal_aa.jitter = get("jitter", 0) > 0;
    state->visuals.ssao.intensity = (float)get("intensity", 5);
    rt_reset(); md_gl_post_gi_in = md_gl_post_rt_in = 0;
    md_gl_post_vis_in = 0; md_gl_post_vis_mul = 0; md_gl_post_world_max = (float)get("near", 0);
}
static void um4(GLuint p, const char* n, const md_float4x4_t& m) { glUniformMatrix4fv(glGetUniformLocation(p, n), 1, GL_FALSE, &m.elem[0][0]); }
static void uf(GLuint p, const char* n, float v) { glUniform1f(glGetUniformLocation(p, n), v); }
static void ui(GLuint p, const char* n, int v) { glUniform1i(glGetUniformLocation(p, n), v); }
static void u3(GLuint p, const char* n, md_float3_t v) { glUniform3f(glGetUniformLocation(p, n), v.x, v.y, v.z); }
static void tex(int unit, GLenum t, GLuint id) { glActiveTexture(GL_TEXTURE0 + unit); glBindTexture(t, id); glActiveTexture(GL_TEXTURE0); }

static const ElectronicStructureRepresentation* field_rep(ApplicationState* state) {
    for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) { auto& r = state->representation.reps[i]; if (r.type == RepresentationType::ElectronicStructure && representation_shown(*state, r) && r.electronic_structure.density_vol.tex_id) return &r.electronic_structure; }
    return nullptr;
}
static float iso_of(ApplicationState* state) { auto* es = field_rep(state); if (!es) return 1e30f; return (float)(electronic_structure_uses_density_iso_squared(*es) ? es->iso_value * es->iso_value : es->iso_value); }
static float stick_radius(ApplicationState* state) { for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) { auto& r = state->representation.reps[i]; if (r.type == RepresentationType::Licorice && representation_shown(*state, r)) return (float)get("stick", 0.25); } return 0; }
static void bounds(ApplicationState* state, md_float3_t* lo, md_float3_t* hi) {
    *lo = {1e30f, 1e30f, 1e30f}; *hi = {-1e30f, -1e30f, -1e30f};
    const auto& st = state->mold.state; const float pad = 2.2f;
    for (size_t i = 0; i < st.num_atoms; ++i) { const auto p = st.xyz[i]; lo->x = MD_MIN(lo->x, p.x - pad); lo->y = MD_MIN(lo->y, p.y - pad); lo->z = MD_MIN(lo->z, p.z - pad); hi->x = MD_MAX(hi->x, p.x + pad); hi->y = MD_MAX(hi->y, p.y + pad); hi->z = MD_MAX(hi->z, p.z + pad); }
    if (field_rep(state)) { const float e = 2.0f; *lo = *lo - md_float3_set(e, e, e); *hi = *hi + md_float3_set(e, e, e); }
}
static bool has_atoms(ApplicationState* state) { for (size_t i = 0; i < md_array_size(state->representation.reps); ++i) { auto& r = state->representation.reps[i]; if (r.type == RepresentationType::SpaceFill && representation_shown(*state, r)) return true; } return false; }

static void volume_build(ApplicationState* state) {
    md_float3_t hi; bounds(state, &vol_min, &hi); vol_ext = hi - vol_min;
    const int maxd = (int)get("dim", 128); const float m = MD_MAX(vol_ext.x, MD_MAX(vol_ext.y, vol_ext.z)); voxel = m / maxd;
    const float ex[3] = {vol_ext.x, vol_ext.y, vol_ext.z};
    for (int i = 0; i < 3; ++i) vol_dim[i] = MD_MAX(8, (int)ceilf(ex[i] / voxel / 8) * 8);
    vol_ext = {vol_dim[0] * voxel, vol_dim[1] * voxel, vol_dim[2] * voxel};
    if (!vol_tex) {
        glGenTextures(1, &vol_tex); glBindTexture(GL_TEXTURE_3D, vol_tex);
        glTexImage3D(GL_TEXTURE_3D, 0, GL_R16F, vol_dim[0], vol_dim[1], vol_dim[2], 0, GL_RED, GL_FLOAT, 0);
        glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_LINEAR_MIPMAP_LINEAR); glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        for (GLenum w : {GL_TEXTURE_WRAP_S, GL_TEXTURE_WRAP_T, GL_TEXTURE_WRAP_R}) glTexParameteri(GL_TEXTURE_3D, w, GL_CLAMP_TO_BORDER);
        if (auto* es = field_rep(state)) { GLint a, b, c; glBindTexture(GL_TEXTURE_3D, es->density_vol.tex_id); glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_WIDTH, &a); glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_HEIGHT, &b); glGetTexLevelParameteriv(GL_TEXTURE_3D, 0, GL_TEXTURE_DEPTH, &c); std::vector<float> v((size_t)a * b * c); glGetTexImage(GL_TEXTURE_3D, 0, GL_RED, GL_FLOAT, v.data()); float m = 0; size_t k = 0; for (float x : v) { m = MD_MAX(m, x); k += x > iso_of(state); } fprintf(stderr, "PROTO field %d %d %d max %g inside %zu iso %g\n", a, b, c, m, k, iso_of(state)); glBindTexture(GL_TEXTURE_3D, vol_tex); }
        fprintf(stderr, "PROTO volume %d %d %d voxel %.3f\n", vol_dim[0], vol_dim[1], vol_dim[2], voxel);
    }
    if (!vol_fbo) glGenFramebuffers(1, &vol_fbo);
    glBindFramebuffer(GL_FRAMEBUFFER, vol_fbo); glDrawBuffer(GL_COLOR_ATTACHMENT0); glViewport(0, 0, vol_dim[0], vol_dim[1]);
    glDisable(GL_DEPTH_TEST); glDisable(GL_CULL_FACE); glColorMask(1, 1, 1, 1);
    const float zero[4] = {}; glFramebufferTexture(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, vol_tex, 0); glClearBufferfv(GL_COLOR, 0, zero);
    glEnable(GL_BLEND); glBlendEquation(GL_FUNC_ADD); glBlendFunc(GL_ONE, GL_ONE);
    const float sr = stick_radius(state);
    if (has_atoms(state) || sr > 0) {
        const auto& st = state->mold.state;
        if (!atom_vao) { glGenVertexArrays(1, &atom_vao); glGenBuffers(1, &atom_vbo); }
        std::vector<md_float4_t> d(st.num_atoms); for (size_t i = 0; i < st.num_atoms; ++i) d[i] = md_float4_set(st.xyz[i].x, st.xyz[i].y, st.xyz[i].z, md_atom_radius(&state->mold.sys.atom, i));
        if (sr > 0) { for (auto& q : d) q.w = sr; const auto& bd = state->mold.sys.bond; const float step = MD_MAX(sr, 0.5f * voxel); for (size_t b = 0; b < bd.count; ++b) { const auto pr = md_bond_pair(&bd, (md_bond_idx_t)b); const auto p = st.xyz[pr.idx[0]], q = st.xyz[pr.idx[1]]; const md_float3_t e = {q.x - p.x, q.y - p.y, q.z - p.z}; const int n = (int)(sqrtf(md_float3_dot(e, e)) / step); if (n > 20) continue; for (int k = 1; k < n; ++k) { const float t = (float)k / n; d.push_back(md_float4_set(p.x + e.x * t, p.y + e.y * t, p.z + e.z * t, sr)); } } }
        atom_n = d.size(); glBindVertexArray(atom_vao); glBindBuffer(GL_ARRAY_BUFFER, atom_vbo); glBufferData(GL_ARRAY_BUFFER, d.size() * 16, d.data(), GL_STREAM_DRAW); glEnableVertexAttribArray(0); glVertexAttribPointer(0, 4, GL_FLOAT, GL_FALSE, 16, 0);
        glUseProgram(p_splat); u3(p_splat, "u_min", vol_min); uf(p_splat, "u_voxel", voxel); glUniform3i(glGetUniformLocation(p_splat, "u_dim"), vol_dim[0], vol_dim[1], vol_dim[2]);
        glDrawArraysInstanced(GL_POINTS, 0, (GLsizei)atom_n, 2 * (int)ceilf(2.0f / voxel + 0.5f) + 1);
    }
    if (auto* es = field_rep(state)) {
        glBindVertexArray(empty_vao); glUseProgram(p_field); tex(0, GL_TEXTURE_3D, es->density_vol.tex_id); ui(p_field, "u_field", 0);
        um4(p_field, "u_world_to_tex", md_float4x4_inverse(es->density_vol.texture_to_world)); u3(p_field, "u_min", vol_min); uf(p_field, "u_voxel", voxel); uf(p_field, "u_iso", iso_of(state)); uf(p_field, "u_alpha", (float)get("alpha", 1)); uf(p_field, "u_sigma", (float)get("sigma", 3)); uf(p_field, "u_scale", (float)get("fscale", 1));
        for (int z = 0; z < vol_dim[2]; ++z) { glFramebufferTextureLayer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, vol_tex, 0, z); ui(p_field, "u_z", z); glDrawArrays(GL_TRIANGLES, 0, 3); }
    }
    glDisable(GL_BLEND); glBindTexture(GL_TEXTURE_3D, vol_tex); glGenerateMipmap(GL_TEXTURE_3D);
}
static float vdc(uint32_t i, uint32_t b) { float f = 1, r = 0; while (i) { f /= b; r += f * (i % b); i /= b; } return r; }

#include "rt_proto.inl"

static void update(ApplicationState* state, const IsoMeshSurfaces& meshes) {
    const int mode = (int)get("mode", 0);
    if (!mode) return;
    if (mode == 4) { rt_update(state, meshes); return; }
    GLint fbo; glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &fbo);
    const int w = state->gbuffer.width, h = state->gbuffer.height;
    if (w != W || h != H) {
        W = w; H = h; frame = 0;
        for (GLuint* t : {&accum_tex, &vis_tex}) { if (*t) glDeleteTextures(1, t); glGenTextures(1, t); glBindTexture(GL_TEXTURE_2D, *t); glTexImage2D(GL_TEXTURE_2D, 0, t == &accum_tex ? GL_RGBA32F : GL_RG16F, w, h, 0, GL_RGBA, GL_FLOAT, 0); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST); }
        if (!accum_fbo) { glGenFramebuffers(1, &accum_fbo); glGenFramebuffers(1, &vis_fbo); }
        glBindFramebuffer(GL_FRAMEBUFFER, accum_fbo); glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, accum_tex, 0); const float zero[4] = {}; glDrawBuffer(GL_COLOR_ATTACHMENT0); glClearBufferfv(GL_COLOR, 0, zero);
        glBindFramebuffer(GL_FRAMEBUFFER, vis_fbo); glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, vis_tex, 0);
    }
    if (mode == 2 && (!vol_tex || get("rebuild", 0) > 0)) { Timer t("volume build"); volume_build(state); }

    const ViewParam cam = state->view.param; const md_gl_gbuffer_t gb = state->gbuffer;
    const md_float4x4_t inv_view = md_float4x4_inverse(cam.matrix.curr.view);
    const md_float4x4_t inv_vp = inv_view * md_float4x4_inverse(cam.matrix.curr.proj);
    md_float3_t lo, hi; bounds(state, &lo, &hi);
    md_float3_t Lv = md_gl_lighting(state->visuals.shading.mode).light_dir;
    const float rad = (float)MD_DEG_TO_RAD(state->visuals.shadows.softness);
    if (get("fit", 0) > 0 && frame == 0) {   // what is seen, sparsely: the map is fitted to it
        std::vector<float> d((size_t)w * h); glBindTexture(GL_TEXTURE_2D, gb.depth); glGetTexImage(GL_TEXTURE_2D, 0, GL_DEPTH_COMPONENT, GL_FLOAT, d.data()); recv.clear();
        for (int y = 0; y < h; y += 8) for (int x = 0; x < w; x += 8) { const float z = d[(size_t)y * w + x]; if (z >= 1) continue; const md_float4_t q = md_float4x4_mul_float4(inv_vp, md_float4_set((x + .5f) / w * 2 - 1, (y + .5f) / h * 2 - 1, z * 2 - 1, 1)); recv.push_back({q.x / q.w, q.y / q.w, q.z / q.w}); }
    }
    const int dirs = (int)get("dirs", 4), stop = (int)get("frames", 100000);
    for (int j = 0; j < 2 * dirs && frame < stop; ++j) {
        const bool is_sh = j & 1; const uint32_t idx = (uint32_t)(frame * dirs + j / 2) + 1;
        const float u = vdc(idx, 2), v = vdc(idx, 3), a = v * 6.2831853f;
        md_float3_t dv;     // view space, z toward the viewer
        if (is_sh) {
            md_float3_t t = md_float3_normalize(md_float3_cross(Lv, fabsf(Lv.y) < 0.9f ? md_float3_set(0, 1, 0) : md_float3_set(1, 0, 0))), b = md_float3_cross(Lv, t);
            const float r = sqrtf(u) * rad; dv = md_float3_normalize(Lv * cosf(r) + (t * cosf(a) + b * sinf(a)) * sinf(r));
        } else { const float z = 1 - 2 * u, s = sqrtf(MD_MAX(0.0f, 1 - z * z)); dv = {s * cosf(a), s * sinf(a), z}; }
        const md_float4_t d4 = md_float4x4_mul_float4(inv_view, md_float4_set(dv.x, dv.y, dv.z, 0)); const md_float3_t D = md_float3_normalize({d4.x, d4.y, d4.z});
        md_float4x4_t lvp = md_float4x4_ident(); float texel = 0;
        if (mode == 1) {
            Timer tm("shadow map draw");
            const int M = (int)get("map", 2048);
            md_gl_gbuffer_resize(&light, M, M);
            const md_float3_t X = md_float3_normalize(md_float3_cross(fabsf(D.y) < 0.9f ? md_float3_set(0, 1, 0) : md_float3_set(1, 0, 0), D)), Y = md_float3_cross(D, X);
            float mn[3] = {1e30f, 1e30f, 1e30f}, mx[3] = {-1e30f, -1e30f, -1e30f};
            for (int c = 0; c < 8; ++c) { const md_float3_t p = {c & 1 ? hi.x : lo.x, c & 2 ? hi.y : lo.y, c & 4 ? hi.z : lo.z}; const float q[3] = {md_float3_dot(p, X), md_float3_dot(p, Y), md_float3_dot(p, D)}; for (int k = 0; k < 3; ++k) { mn[k] = MD_MIN(mn[k], q[k]); mx[k] = MD_MAX(mx[k], q[k]); } }
            if (get("fit", 0) > 0 && !recv.empty()) { float a[2] = {1e30f, 1e30f}, b[2] = {-1e30f, -1e30f}; for (auto& q : recv) { const float x = md_float3_dot(q, X), y = md_float3_dot(q, Y); a[0] = MD_MIN(a[0], x); b[0] = MD_MAX(b[0], x); a[1] = MD_MIN(a[1], y); b[1] = MD_MAX(b[1], y); } for (int k = 0; k < 2; ++k) { const float m = 0.02f * (b[k] - a[k]) + 0.5f; mn[k] = MD_MAX(mn[k], a[k] - m); mx[k] = MD_MIN(mx[k], b[k] + m); } }
            const float ext = MD_MAX(mx[0] - mn[0], mx[1] - mn[1]) * (1 + 4.0f / M); texel = ext / M;
            const float cx = (mn[0] + mx[0]) / 2 + (vdc(idx, 5) - 0.5f) * texel, cy = (mn[1] + mx[1]) / 2 + (vdc(idx, 7) - 0.5f) * texel, zt = mx[2] + 1, zb = mn[2] - 1;
            md_float4x4_t V = md_float4x4_ident(), P = md_float4x4_ident();
            const md_float3_t ax[3] = {X, Y, D}; const float tr[3] = {-cx, -cy, -zt};
            for (int r = 0; r < 3; ++r) { V.elem[0][r] = ax[r].x; V.elem[1][r] = ax[r].y; V.elem[2][r] = ax[r].z; V.elem[3][r] = tr[r]; }
            const float n = 0.0f, f = zt - zb;     // eye at the top, looking along -D
            P.elem[0][0] = 2 / ext; P.elem[1][1] = 2 / ext; P.elem[2][2] = -2 / (f - n); P.elem[3][2] = -(f + n) / (f - n);
            ViewParam& vp = state->view.param; vp.matrix.curr.view = V; vp.matrix.curr.proj = P; vp.matrix.curr.proj_no_jitter = P; vp.matrix.curr.norm = V; vp.matrix.prev = vp.matrix.curr; vp.jitter.curr = vp.jitter.prev = {0, 0}; vp.resolution = {(float)M, (float)M};
            state->gbuffer = light; md_gl_gbuffer_begin(&state->gbuffer);
            if (!get("noatoms", 0)) draw_representations_opaque(state); draw_isosurfaces_opaque(state, meshes);
            if (get("alpha", 1) < 1) { isomesh::proto_seed = (int)idx; isomesh::draw_opaque(meshes.translucent, md_array_size(meshes.translucent), state->view.param, state->gbuffer); isomesh::proto_seed = 0; }
            state->view.param = cam; state->gbuffer = gb;
            lvp = P * V;
        }
        Timer tm(mode == 1 ? "shadow map test" : "march");
        glBindFramebuffer(GL_FRAMEBUFFER, accum_fbo); glDrawBuffer(GL_COLOR_ATTACHMENT0); glViewport(0, 0, w, h);
        glDisable(GL_DEPTH_TEST); glDisable(GL_CULL_FACE); glEnable(GL_BLEND); glBlendEquation(GL_FUNC_ADD); glBlendFunc(GL_ONE, GL_ONE); glColorMask(1, 1, 1, 1);
        const GLuint p = p_accum; glUseProgram(p); glBindVertexArray(empty_vao);
        tex(0, GL_TEXTURE_2D, gb.depth); tex(1, GL_TEXTURE_2D, gb.normal); tex(2, GL_TEXTURE_2D, mode == 1 ? light.depth : 0); tex(3, GL_TEXTURE_3D, mode == 2 ? vol_tex : 0);
        ui(p, "u_depth", 0); ui(p, "u_normal", 1); ui(p, "u_map", 2); ui(p, "u_vol", 3); ui(p, "u_field", 4);
        um4(p, "u_inv_vp", inv_vp); um4(p, "u_inv_view", inv_view); um4(p, "u_light", lvp); u3(p, "u_dir", D); ui(p, "u_mode", mode); ui(p, "u_shadow", is_sh); ui(p, "u_frame", (int)idx);
        glUniform2f(glGetUniformLocation(p, "u_res"), (float)w, (float)h); uf(p, "u_texel", texel); uf(p, "u_bias", (float)get("bias", 1)); uf(p, "u_nbias", (float)get("nbias", 1));
        u3(p, "u_vmin", vol_min); u3(p, "u_vext", vol_ext); uf(p, "u_voxel", voxel); uf(p, "u_sigma", (float)get("sigma", 3)); uf(p, "u_start", (float)get("start", 1.5)); uf(p, "u_noff", (float)get("noff", 1)); uf(p, "u_iso", iso_of(state)); uf(p, "u_tmin", (float)get("tmin", get("near", 0))); uf(p, "u_alpha", (float)get("alpha", 1)); uf(p, "u_ramp", (float)get("ramp", 0));
        if (auto* es = field_rep(state)) { tex(4, GL_TEXTURE_3D, es->density_vol.tex_id); um4(p, "u_world_to_tex", md_float4x4_inverse(es->density_vol.texture_to_world)); uf(p, "u_fstep", es->density_vol.voxel_size.x * 0.5f); }
        glDrawArrays(GL_TRIANGLES, 0, 3); glDisable(GL_BLEND);
    }
    ++frame;
    glBindFramebuffer(GL_FRAMEBUFFER, vis_fbo); glDrawBuffer(GL_COLOR_ATTACHMENT0); glViewport(0, 0, w, h); glDisable(GL_BLEND);
    glUseProgram(p_resolve); glBindVertexArray(empty_vao); tex(0, GL_TEXTURE_2D, accum_tex); ui(p_resolve, "a", 0); uf(p_resolve, "power", (float)get("intensity", 5) * 0.2f); glDrawArrays(GL_TRIANGLES, 0, 3);
    if (get("near", 0) > 0) md_gl_post_vis_mul = vis_tex; else md_gl_post_vis_in = vis_tex;
    for (int i = 0; i < 5; ++i) { tex(i, GL_TEXTURE_2D, 0); tex(i, GL_TEXTURE_3D, 0); }
    glBindVertexArray(0); glUseProgram(0); glEnable(GL_DEPTH_TEST); glBindFramebuffer(GL_FRAMEBUFFER, (GLuint)fbo);
}

// The raw visibilities (rg32f), and once the surface points and what occludes them, for the CPU reference
static void dump(ApplicationState* state, const char* png) {
    const int w = state->gbuffer.width, h = state->gbuffer.height; std::string b(png); b.resize(b.size() - 4);
    std::vector<float> d((size_t)w * h * 4);
    auto save = [&](const std::string& f, size_t n) { FILE* o = fopen(f.c_str(), "wb"); if (o) { fwrite(d.data(), 4, n, o); fclose(o); } };
    glBindTexture(GL_TEXTURE_2D, md_gl_post_vis_out); GLint tw, th; glGetTexLevelParameteriv(GL_TEXTURE_2D, 0, GL_TEXTURE_WIDTH, &tw); glGetTexLevelParameteriv(GL_TEXTURE_2D, 0, GL_TEXTURE_HEIGHT, &th);
    { std::vector<float> all((size_t)tw * th * 2); glGetTexImage(GL_TEXTURE_2D, 0, GL_RG, GL_FLOAT, all.data()); for (int y = 0; y < h; ++y) memcpy(&d[(size_t)y * w * 2], &all[(size_t)y * tw * 2], (size_t)w * 8); save(b + ".vis", (size_t)w * h * 2); }
    { const auto& m = state->view.param.matrix.curr; md_float4x4_t iv = md_float4x4_inverse(m.view), ip = md_float4x4_inverse(m.proj); FILE* o = fopen((b + ".cam").c_str(), "wb"); fwrite(&iv, 4, 16, o); fwrite(&ip, 4, 16, o); fclose(o); }
    if (md_gl_post_gi_in) { std::vector<float> g((size_t)w * h * 4); GLint gw; glBindTexture(GL_TEXTURE_2D, md_gl_post_gi_in); glGetTexLevelParameteriv(GL_TEXTURE_2D, 0, GL_TEXTURE_WIDTH, &gw); if (gw == w) { glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, g.data()); FILE* o = fopen((b + ".gi").c_str(), "wb"); fwrite(g.data(), 4, g.size(), o); fclose(o); } }
    if (get("dumpgeo", 0) > 0) {
        glBindTexture(GL_TEXTURE_2D, state->gbuffer.depth); glGetTexImage(GL_TEXTURE_2D, 0, GL_DEPTH_COMPONENT, GL_FLOAT, d.data()); save(b + ".depth", (size_t)w * h);
        glBindTexture(GL_TEXTURE_2D, state->gbuffer.normal); glGetTexImage(GL_TEXTURE_2D, 0, GL_RG, GL_FLOAT, d.data()); save(b + ".normal", (size_t)w * h * 2);
        const auto& m = state->view.param.matrix.curr; md_float4x4_t iv = md_float4x4_inverse(m.view), ip = md_float4x4_inverse(m.proj); const auto L = md_gl_lighting(state->visuals.shading.mode).light_dir;
        FILE* o = fopen((b + ".meta").c_str(), "wb"); int hdr[4] = {w, h, (int)state->mold.state.num_atoms, 0}; fwrite(hdr, 4, 4, o); fwrite(&iv, 4, 16, o); fwrite(&ip, 4, 16, o); fwrite(&L, 4, 3, o); float r = (float)MD_DEG_TO_RAD(state->visuals.shadows.softness); fwrite(&r, 4, 1, o);
        for (size_t i = 0; i < state->mold.state.num_atoms; ++i) { const auto q = state->mold.state.xyz[i]; float a[4] = {q.x, q.y, q.z, md_atom_radius(&state->mold.sys.atom, i)}; fwrite(a, 4, 4, o); } fclose(o);
    }
    glBindTexture(GL_TEXTURE_2D, 0);
    for (auto& t : times) { auto v = t.second; std::sort(v.begin(), v.end()); fprintf(stderr, "PROTOMS %s %s n=%zu median %.3f\n", b.substr(b.rfind('/') + 1).c_str(), t.first.c_str(), v.size(), v[v.size() / 2]); }
}
}
