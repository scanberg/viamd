// The script interface (script_engine.h) for v2: VIAL, mdlib's md_vial.

#include <atomic>
#include "script_engine_impl.h"

#include <md_vial.h>
#include <md_system.h>
#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_bitset.h>
#include <core/md_common.h>
#include <core/md_writer.h>
#include <core/md_arena_allocator.h>
#include <core/md_vec_math.h>
#include <core/md_os.h>

#include <md_attributes.h>

#include <string.h>
#include <vector>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

namespace script {

// A program: VIAL's, and what the interface hands out of it, made when compiling
struct ProgramV2 {
    md_vial_program_t*          prog;       // NULL for empty source
    uint64_t                    id;         // Ref.program: this compilation, never 0
    const md_system_t*          sys;
    md_str_t                       run;
    md_array(md_vial_named_set_t) sets;     // the stored selections, as VIAL takes them
    md_array(md_str_t)             idents;     // every top-level name it binds, and the stored selections'
    md_array(md_str_t)             outputs;    // the published values plots read: not selections
    md_array(uint32_t)          output_idx; // into md_vial_outputs, by outputs
};

// A volume over chosen frames, made on a thread of its own: nothing of a volume is kept per frame, so its frames are
// read again (md_vial_eval_aggregate), which takes as long as evaluating them did, and the UI does not wait for it
struct VolumeJob {
    md_vial_eval_t*     eval;
    char                name[64];
    md_bitset_t         frames;     // what it was asked for, heap
    uint8_t*            mask;       // the same, a byte per frame
    size_t              num_frames;
    float*              values;
    size_t              num_values;
    uint64_t            runs;       // the runs it was made after
    bool                ok;
    uint64_t            done;       // atomic (atomic_ref)
    md_thread_t*        thread;
};

// An aggregate asked for over chosen frames (a plot period): recomputed from the kept per-frame values whenever its
// frames change or a run finishes; a volume's, by a job
struct AggSlot {
    uint64_t        key;
    char            name[64];
    md_bitset_t     frames;
    uint64_t        version;
    uint64_t        seen_runs;  // the runs it was computed after
    bool            computed;
    bool            volume;
    VolumeJob*      job;        // a volume being made, or NULL
    md_array(float) values;
};

struct EvalV2 {
    md_vial_eval_t*     eval;
    const Program*      prog;
    uint64_t            fingerprint;
    size_t              num_frames;
    uint64_t            running;    // eval_frames is running; atomic (atomic_ref), as runs
    uint64_t            runs;       // runs finished
    md_array(AggSlot)   slots;
    md_array(Diagnostic) errs;      // what failed in the last run, written before running is cleared
    md_array(Diagnostic) warns;     // and where values are missing
    uint64_t            errs_version;
};

namespace v2 {



// The fields shared with a thread are plain integers in structs that are md_alloc'ed and zeroed, reached atomically
// through std::atomic_ref: portable, where the compiler builtins are GCC's and Clang's alone
static inline uint64_t load_acquire(uint64_t& v) { return std::atomic_ref<uint64_t>(v).load(std::memory_order_acquire); }
static inline void store_release(uint64_t& v, uint64_t x) { std::atomic_ref<uint64_t>(v).store(x, std::memory_order_release); }

static uint64_t next_version() {
    static std::atomic<uint64_t> counter{0};
    return counter.fetch_add(1, std::memory_order_relaxed) + 1;
}

static inline ProgramV2* pv(const Program* p) { return p && p->lang == Language::V2 ? p->v2 : nullptr; }
static inline EvalV2* ev(const Eval* e) { return e && e->lang == Language::V2 ? e->v2 : nullptr; }
static inline md_vial_eval_t* ve(const Eval* e) { EvalV2* x = ev(e); return x ? x->eval : nullptr; }
static inline const md_vial_program_t* vp(const Program* p) { const ProgramV2* x = pv(p); return x ? x->prog : nullptr; }

static uint64_t next_program_id() {
    static std::atomic<uint64_t> counter{0};
    return (counter.fetch_add(1, std::memory_order_relaxed) + 1) | (1ull << 62);  // apart from v1's ids
}

static inline Range range_of(md_vial_span_t s) { return Range{(int)s.beg, (int)s.end}; }

// The output of a name, among md_vial_outputs; nullptr if none
static const md_vial_output_t* output_of(const Program* p, md_str_t name) {
    const ProgramV2* x = pv(p);
    if (!x || !x->prog) return nullptr;
    const md_vial_output_t* o;
    const size_t n = md_vial_outputs(x->prog, &o);
    for (size_t i = 0; i < n; ++i) if (md_str_eq(o[i].name, name)) return &o[i];
    return nullptr;
}


Program* compile(Language lang, md_str_t src, const CompileDesc& desc, md_allocator_i* alloc) {
    Program* p = (Program*)md_alloc(alloc, sizeof(Program));
    memset(p, 0, sizeof(*p));
    p->lang = lang;
    p->alloc = alloc;
    ProgramV2* x = (ProgramV2*)md_alloc(alloc, sizeof(ProgramV2));
    memset(x, 0, sizeof(*x));
    p->v2 = x;
    x->id = next_program_id();
    x->sys = desc.sys;
    x->run = md_alloc_str(alloc, desc.run);
    // The stored selections, as lists of atoms
    for (size_t i = 0; i < desc.num_sets; ++i) {
        const md_bitset_t& b = desc.sets[i].atoms;
        const size_t n = md_bitset_count(b);
        uint32_t* atoms = (uint32_t*)md_alloc(alloc, (n ? n : 1) * sizeof(uint32_t));
        size_t k = 0;
        md_bitset_iter_t it = md_bitset_iter(b);
        while (k < n && md_bitset_iter_next(&it)) atoms[k++] = (uint32_t)it.idx;
        md_vial_named_set_t ns = {md_alloc_str(alloc, desc.sets[i].name), atoms, k};
        md_array_push(x->sets, ns, alloc);
        md_array_push(x->idents, ns.name, alloc);
    }
    // Empty source is not compiled: the program holds the sets alone
    if (md_str_empty(src)) return p;
    md_vial_compile_desc_t cd = {};
    cd.sys = desc.sys;
    cd.run = x->run;
    cd.sets = x->sets;
    cd.num_sets = md_array_size(x->sets);
    x->prog = md_vial_compile(src, &cd, alloc);
    if (!x->prog) return p;

    const md_vial_diagnostic_t* dg;
    const size_t nd = md_vial_diagnostics(x->prog, &dg);
    for (size_t i = 0; i < nd; ++i) {
        // The code first, as the reference lists it
        char buf[512];
        const int len = snprintf(buf, sizeof(buf), "%.5s: %.*s", dg[i].code, (int)dg[i].message.len, dg[i].message.ptr);
        Diagnostic d = {range_of(dg[i].span), md_alloc_str(alloc, md_str_t{buf, (size_t)(len > 0 ? MD_MIN(len, (int)sizeof(buf) - 1) : 0)}), nullptr};
        if (dg[i].severity == MD_VIAL_SEVERITY_ERROR) md_array_push(p->errs, d, alloc);
        else md_array_push(p->warns, d, alloc);
    }
    // Marks: every expression with a type, its type and, where known when compiling, its value
    const md_vial_mark_t* mk;
    const size_t nm = md_vial_marks(x->prog, &mk);
    for (size_t i = 0; i < nm; ++i) {
        md_vial_hover_t h;
        if (!md_vial_expr_info(x->prog, mk[i].expr, &h)) continue;
        // The type, the value where known, and a note about the expression: the frame an at() reads and its time
        char buf[256];
        int len = h.value[0] ? snprintf(buf, sizeof(buf), "%s -> %s", h.type, h.value) : snprintf(buf, sizeof(buf), "%s", h.type);
        if (h.note[0] && len > 0 && len < (int)sizeof(buf)) len += snprintf(buf + len, sizeof(buf) - (size_t)len, " (%s)", h.note);
        Mark m = {range_of(mk[i].span), (int)mk[i].depth, md_alloc_str(alloc, md_str_t{buf, (size_t)(len > 0 ? MD_MIN(len, (int)sizeof(buf) - 1) : 0)}), Ref{x->id, mk[i].expr}};
        m.unit = h.unit;
        m.unit_at = h.unit_at;
        m.unit_len = h.unit_len;
        m.type_len = (uint32_t)MD_MIN(strlen(h.type), m.text.len);
        m.has_number = h.has_number;
        m.number = h.number;
        md_array_push(p->marks, m, alloc);
    }
    const md_vial_output_t* o;
    const size_t no = md_vial_outputs(x->prog, &o);
    for (size_t i = 0; i < no; ++i) {
        md_array_push(x->idents, o[i].name, alloc);
        if (o[i].selection) continue;
        md_array_push(x->outputs, o[i].name, alloc);
        md_array_push(x->output_idx, (uint32_t)i, alloc);
    }
    return p;
}

void program_free(Program* p) {
    if (!p) return;
    md_allocator_i* alloc = p->alloc;
    if (ProgramV2* x = p->v2) {
        if (x->prog) md_vial_program_free(x->prog);
        md_array_free(x->sets, alloc);
        md_array_free(x->idents, alloc);
        md_array_free(x->outputs, alloc);
        md_array_free(x->output_idx, alloc);
        md_free(alloc, x, sizeof(ProgramV2));
    }
    md_array_free(p->errs, alloc);
    md_array_free(p->warns, alloc);
    md_array_free(p->marks, alloc);
    md_free(alloc, p, sizeof(Program));
}

Language language(const Program*) { return Language::V2; }

bool valid(const Program* p) { return vp(p) && md_array_size(p->errs) == 0; }

uint64_t fingerprint(const Program* p) {
    // What every output is computed from, and what it is called
    const md_vial_program_t* v = vp(p);
    if (!v) return 0;
    const md_vial_output_t* o;
    const size_t n = md_vial_outputs(v, &o);
    uint64_t h = 0xCBF29CE484222325ull;
    for (size_t i = 0; i < n; ++i) {
        for (size_t k = 0; k < o[i].name.len; ++k) h = (h ^ (uint8_t)o[i].name.ptr[k]) * 0x100000001B3ull;
        h = (h ^ o[i].fingerprint) * 0x100000001B3ull;
    }
    return h ? h : 1;
}

size_t num_errors(const Program* p) { return p ? md_array_size(p->errs) : 0; }

const Diagnostic* errors(const Program* p) { return p ? p->errs : nullptr; }

size_t num_warnings(const Program* p) { return p ? md_array_size(p->warns) : 0; }

const Diagnostic* warnings(const Program* p) { return p ? p->warns : nullptr; }

size_t num_marks(const Program* p) { return p ? md_array_size(p->marks) : 0; }

const Mark* marks(const Program* p) { return p ? p->marks : nullptr; }

void write_diagnostics(md_writer_i* w, const Program* p) {
    if (!w || !p) return;
    char buf[640];
    for (int pass = 0; pass < 2; ++pass) {
        const Diagnostic* d = pass == 0 ? p->errs : p->warns;
        for (size_t i = 0; i < md_array_size(d); ++i) {
            const int len = snprintf(buf, sizeof(buf), "%s [%d, %d): %.*s\n", pass == 0 ? "error" : "warning", d[i].range.beg, d[i].range.end, (int)d[i].text.len, d[i].text.ptr);
            if (len > 0) md_write(w, buf, (size_t)MD_MIN(len, (int)sizeof(buf) - 1));
        }
    }
}

size_t num_identifiers(const Program* p) { return pv(p) ? md_array_size(pv(p)->idents) : 0; }

const md_str_t* identifiers(const Program* p) { return pv(p) ? pv(p)->idents : nullptr; }

size_t num_outputs(const Program* p) { return pv(p) ? md_array_size(pv(p)->outputs) : 0; }

const md_str_t* output_names(const Program* p) { return pv(p) ? pv(p)->outputs : nullptr; }

uint32_t output_flags(const Program* p, md_str_t name) {
    const md_vial_output_t* o = output_of(p, name);
    if (!o || o->selection) return 0;
    uint32_t f = 0;
    if (o->flags & MD_VIAL_OUTPUT_TEMPORAL)     f |= OUTPUT_TEMPORAL;
    if (o->flags & MD_VIAL_OUTPUT_DISTRIBUTION) f |= OUTPUT_DISTRIBUTION;
    if (o->flags & MD_VIAL_OUTPUT_PERIODIC)     f |= OUTPUT_PERIODIC;
    if (o->flags & MD_VIAL_OUTPUT_VOLUME)       f |= OUTPUT_VOLUME;
    if (o->flags & MD_VIAL_OUTPUT_POINT_CLOUD)  f |= OUTPUT_VOLUME | OUTPUT_POINT_CLOUD;   // shown as the volume it makes
    if (o->flags & MD_VIAL_OUTPUT_SDF)          f |= OUTPUT_SDF;
    if (o->flags & MD_VIAL_OUTPUT_MATRIX)       f |= OUTPUT_MATRIX;
    return f;
}

Range output_range(const Program* p, md_str_t name) { const md_vial_output_t* o = output_of(p, name); return o ? range_of(o->span) : Range{}; }

uint64_t output_fingerprint(const Program* p, md_str_t name) { const md_vial_output_t* o = output_of(p, name); return o ? o->fingerprint : 0; }

size_t output_atoms(const Program* p, md_str_t name, int dim, uint32_t index, uint32_t* out, size_t cap) {
    if (!pv(p) || dim < 0 || dim > 1) return 0;
    return md_vial_output_atoms(vp(p), name, (uint8_t)dim, index, out, cap);
}

Ref output_ref(const Program* p, md_str_t name) {
    const md_vial_output_t* o = output_of(p, name);
    if (!o) return Ref{};
    const uint32_t e = md_vial_expr_at(vp(p), o->span.beg);
    return e ? Ref{pv(p)->id, e} : Ref{};
}

bool ref_valid(const Program* p, Ref ref) { return pv(p) && ref.program == pv(p)->id && ref.node != 0; }

md_str_t ref_name(const Program* p, Ref ref) {
    // The output it is the name of, as plots know it; empty for any other expression
    if (!v2::ref_valid(p, ref)) return md_str_t{};
    const md_vial_output_t* o;
    const size_t n = md_vial_outputs(vp(p), &o);
    for (size_t i = 0; i < n; ++i) {
        if (!o[i].selection && md_vial_expr_at(vp(p), o[i].span.beg) == ref.node) return o[i].name;
    }
    return md_str_t{};
}

int ref_dim(const Program* p, Ref ref) {
    // The outer extent of its type, as hover prints it: float[433][3] is 433, a scalar 1, an extent known only when
    // evaluating -1
    if (!v2::ref_valid(p, ref)) return 0;
    md_vial_hover_t h;
    if (!md_vial_expr_info(vp(p), ref.node, &h)) return 0;
    const char* b = strchr(h.type, '[');
    if (!b) return 1;
    char* end = nullptr;
    const long n = strtol(b + 1, &end, 10);
    return end && *end == ']' && n >= 0 ? (int)n : -1;
}

Eval* eval_create(const Eval* prev, const Program* prog, const EvalDesc& desc, md_allocator_i* alloc) {
    if (!v2::valid(prog) || !desc.sys) return nullptr;
    md_vial_eval_desc_t d = {};
    d.sys = desc.sys;
    d.run = desc.run;
    d.executor = desc.executor;
    // What an earlier evaluation of v2 computed alike is taken over
    md_vial_eval_t* v = ve(prev) ? md_vial_eval_create_from(ve(prev), vp(prog), &d, alloc) : md_vial_eval_create(vp(prog), &d, alloc);
    if (!v) return nullptr;
    Eval* e = (Eval*)md_alloc(alloc, sizeof(Eval));
    memset(e, 0, sizeof(*e));
    e->lang = Language::V2;
    e->alloc = alloc;
    EvalV2* x = (EvalV2*)md_alloc(alloc, sizeof(EvalV2));
    memset(x, 0, sizeof(*x));
    x->eval = v;
    x->prog = prog;
    x->fingerprint = v2::fingerprint(prog);
    x->num_frames = desc.num_frames;
    e->v2 = x;
    // The periods' requests come along, to be computed for this evaluation
    if (EvalV2* px = ev(prev)) {
        for (size_t i = 0; i < md_array_size(px->slots); ++i) {
            AggSlot s = {};
            s.key = px->slots[i].key;
            memcpy(s.name, px->slots[i].name, sizeof(s.name));
            s.frames = md_bitset_copy(px->slots[i].frames, alloc);
            s.version = next_version();
            md_array_push(x->slots, s, alloc);
        }
    }
    return e;
}

static void job_free(VolumeJob* j) {
    if (!j) return;
    md_allocator_i* heap = md_get_heap_allocator();
    if (j->thread) md_thread_join(j->thread);
    md_bitset_free(&j->frames, heap);
    if (j->mask) md_free(heap, j->mask, j->num_frames ? j->num_frames : 1);
    if (j->values) md_free(heap, j->values, j->num_values * sizeof(float));
    md_free(heap, j, sizeof(VolumeJob));
}

// The volumes being made, stopped and waited for: before the evaluation they read goes, or runs again
static void jobs_end(EvalV2* x) {
    bool any = false;
    for (size_t i = 0; i < md_array_size(x->slots); ++i) any = any || x->slots[i].job;
    if (!any) return;
    md_vial_eval_interrupt(x->eval);
    for (size_t i = 0; i < md_array_size(x->slots); ++i) {
        job_free(x->slots[i].job);
        x->slots[i].job = nullptr;
    }
    md_vial_eval_reset_interrupt(x->eval);
}

void eval_free(Eval* e) {
    EvalV2* x = ev(e);
    if (!x) return;
    md_allocator_i* alloc = e->alloc;
    jobs_end(x);
    md_vial_eval_free(x->eval);
    for (size_t i = 0; i < md_array_size(x->slots); ++i) {
        md_bitset_free(&x->slots[i].frames, alloc);
        md_array_free(x->slots[i].values, alloc);
    }
    md_array_free(x->slots, alloc);
    for (int w = 0; w < 2; ++w) {
        md_array(Diagnostic)& list = w ? x->warns : x->errs;
        for (size_t i = 0; i < md_array_size(list); ++i) if (list[i].text.ptr) md_free(alloc, (void*)list[i].text.ptr, list[i].text.len + 1);
        md_array_free(list, alloc);
    }
    md_free(alloc, x, sizeof(EvalV2));
    md_free(alloc, e, sizeof(Eval));
}

uint64_t eval_fingerprint(const Eval* e) { return ev(e) ? ev(e)->fingerprint : 0; }

size_t eval_num_outputs(const Eval* e) { return ev(e) ? v2::num_outputs(ev(e)->prog) : 0; }

uint64_t eval_output_fingerprint(const Eval* e, md_str_t name) { return ev(e) ? v2::output_fingerprint(ev(e)->prog, name) : 0; }

size_t eval_num_frames(const Eval* e) { return ev(e) ? ev(e)->num_frames : 0; }

md_bitset_t eval_output_frames(const Eval* e, md_str_t name, md_allocator_i* alloc) {
    EvalV2* x = ev(e);
    if (!x || !x->num_frames) return md_bitset_empty_set();
    md_allocator_i* temp = md_get_heap_allocator();
    uint8_t* held = (uint8_t*)md_alloc(temp, x->num_frames);
    const size_t n = md_vial_eval_output_frames(x->eval, name, held, x->num_frames);
    md_bitset_t r = md_bitset_empty_set();
    if (n == x->num_frames) {
        uint32_t* idx = (uint32_t*)md_alloc(temp, n * sizeof(uint32_t));
        size_t k = 0;
        for (size_t f = 0; f < n; ++f) if (held[f]) idx[k++] = (uint32_t)f;
        r = md_bitset_from_indices(idx, k, alloc);
        md_free(temp, idx, n * sizeof(uint32_t));
    }
    md_free(temp, held, x->num_frames);
    return r;
}

md_bitset_t eval_pending_frames(Eval* e, md_allocator_i* alloc) {
    // The frames some output does not hold yet; nothing when every output is held, as when all are taken over
    EvalV2* x = ev(e);
    if (!x || !x->num_frames) return md_bitset_empty_set();
    md_allocator_i* temp = md_get_heap_allocator();
    uint8_t* held = (uint8_t*)md_alloc(temp, x->num_frames);
    uint8_t* pending = (uint8_t*)md_alloc(temp, x->num_frames);
    memset(pending, 0, x->num_frames);
    const size_t no = v2::num_outputs(x->prog);
    const md_str_t* names = v2::output_names(x->prog);
    for (size_t i = 0; i < no; ++i) {
        if (md_vial_eval_output_frames(x->eval, names[i], held, x->num_frames) != x->num_frames) continue;
        for (size_t f = 0; f < x->num_frames; ++f) pending[f] |= !held[f];
    }
    uint32_t* idx = (uint32_t*)md_alloc(temp, x->num_frames * sizeof(uint32_t));
    size_t k = 0;
    for (size_t f = 0; f < x->num_frames; ++f) if (pending[f]) idx[k++] = (uint32_t)f;
    md_bitset_t r = md_bitset_from_indices(idx, k, alloc);
    md_free(temp, idx, x->num_frames * sizeof(uint32_t));
    md_free(temp, pending, x->num_frames);
    md_free(temp, held, x->num_frames);
    return r;
}

bool eval_frames(Eval* e, const Program*, const md_system_t*, md_str_t, const uint32_t*, size_t) {
    // Every frame in one run, spread over the evaluation's threads: a call while one runs does nothing
    EvalV2* x = ev(e);
    if (!x) return false;
    uint64_t idle = 0;
    if (!std::atomic_ref<uint64_t>(x->running).compare_exchange_strong(idle, 1, std::memory_order_acq_rel, std::memory_order_acquire)) return true;
    jobs_end(x);
    const bool ok = md_vial_eval_run(x->eval);
    // What failed, for the editor, copied while nothing reads it (eval_errors reads none while this runs)
    for (int w = 0; w < 2; ++w) {
        md_array(Diagnostic)& list = w ? x->warns : x->errs;
        for (size_t i = 0; i < md_array_size(list); ++i) if (list[i].text.ptr) md_free(e->alloc, (void*)list[i].text.ptr, list[i].text.len + 1);
        md_array_shrink(list, 0);
    }
    const md_vial_diagnostic_t* dg;
    const size_t nd = md_vial_eval_diagnostics(x->eval, &dg);
    for (size_t i = 0; i < nd; ++i) {
        char buf[512];
        const int len = snprintf(buf, sizeof(buf), "%.5s: %.*s", dg[i].code, (int)dg[i].message.len, dg[i].message.ptr);
        Diagnostic d = {range_of(dg[i].span), md_alloc_str(e->alloc, md_str_t{buf, (size_t)(len > 0 ? MD_MIN(len, (int)sizeof(buf) - 1) : 0)}), nullptr};
        // R0101 and R0102 leave a value missing and fail nothing (the reference's "a value can be missing")
        const bool missing = !strncmp(dg[i].code, "R0101", 5) || !strncmp(dg[i].code, "R0102", 5);
        if (missing) md_array_push(x->warns, d, e->alloc);
        else md_array_push(x->errs, d, e->alloc);
    }
    x->errs_version = next_version();
    std::atomic_ref<uint64_t>(x->runs).fetch_add(1, std::memory_order_release);
    store_release(x->running, 0);
    return ok;
}

bool eval_whole(const Eval* e) { return ev(e) != nullptr; }

float eval_progress(const Eval* e) {
    EvalV2* x = ev(e);
    if (!x) return 1.0f;
    if (load_acquire(x->running)) return (float)md_vial_eval_progress(x->eval);
    return load_acquire(x->runs) ? 1.0f : 0.0f;
}

EvalErrors eval_errors(const Eval* e) {
    EvalV2* x = ev(e);
    EvalErrors r;
    if (!x || load_acquire(x->running)) return r;
    r.items = x->errs;
    r.count = md_array_size(x->errs);
    r.warnings = x->warns;
    r.num_warnings = md_array_size(x->warns);
    r.version = x->errs_version;
    return r;
}

void eval_interrupt(Eval* e) { if (ve(e)) md_vial_eval_interrupt(ve(e)); }

void eval_reset_interrupt(Eval* e) { if (ve(e)) md_vial_eval_reset_interrupt(ve(e)); }

const md_attributes_t* attributes(const Eval* e) { return ve(e) ? md_vial_eval_attributes(ve(e)) : nullptr; }

const md_pair_frames_t* eval_pairs(const Eval* e, md_str_t name) { return ve(e) ? md_vial_eval_pairs(ve(e), name) : nullptr; }

bool plan(Plan* out, size_t cap, md_bitset_t* out_pending, const Eval* eval, const Program* prog, size_t num_frames, md_allocator_i* alloc) {
    ProgramV2* x = pv(prog);
    if (!v2::valid(prog) || cap < md_array_size(x->outputs)) return false;
    const md_vial_output_t* o;
    const size_t n = md_vial_outputs(x->prog, &o);
    md_allocator_i* temp = md_get_heap_allocator();
    md_vial_plan_t* tmp = (md_vial_plan_t*)md_alloc(temp, (n ? n : 1) * sizeof(md_vial_plan_t));
    const bool ok = md_vial_eval_plan(tmp, n, ve(eval), x->prog, num_frames);
    bool any_pending = false;
    if (ok) {
        // One per output plots see: md_vial_outputs less the selections
        for (size_t i = 0; i < md_array_size(x->outputs); ++i) {
            const md_vial_plan_t& t = tmp[x->output_idx[i]];
            out[i].status      = t.status == MD_VIAL_PLAN_HELD ? Status::Held : t.status == MD_VIAL_PLAN_CHANGED ? Status::Changed : Status::New;
            out[i].from        = t.from;
            out[i].num_frames  = t.num_frames;
            out[i].num_pending = t.num_pending;
            any_pending = any_pending || t.num_pending;
        }
    }
    md_free(temp, tmp, (n ? n : 1) * sizeof(md_vial_plan_t));
    // A run evaluates every frame for what it does not hold
    if (ok && out_pending) *out_pending = any_pending ? md_bitset_range(0, (uint32_t)num_frames) : md_bitset_empty_set();
    (void)alloc;
    return ok;
}

static AggSlot* find_slot(EvalV2* x, uint64_t key, md_str_t name) {
    for (size_t i = 0; i < md_array_size(x->slots); ++i) {
        AggSlot* s = &x->slots[i];
        if (s->key == key && md_str_eq(md_str_from_cstr(s->name), name)) return s;
    }
    return nullptr;
}

bool aggregate_request(Eval* e, uint64_t key, md_str_t name, const md_bitset_t* frames) {
    EvalV2* x = ev(e);
    if (!x || !frames || name.len >= sizeof(AggSlot::name)) return false;
    const uint32_t kinds = v2::output_flags(x->prog, name);
    if (!(kinds & (OUTPUT_DISTRIBUTION | OUTPUT_VOLUME))) return false;
    AggSlot* s = find_slot(x, key, name);
    if (!s) {
        AggSlot n = {};
        n.key = key;
        n.volume = (kinds & OUTPUT_VOLUME) != 0;
        memcpy(n.name, name.ptr, name.len);
        n.frames = md_bitset_empty_set();
        md_array_push(x->slots, n, e->alloc);
        s = md_array_last(x->slots);
        s->version = next_version();
    }
    if (!md_bitset_equal(s->frames, *frames)) {
        md_bitset_free(&s->frames, e->alloc);
        s->frames = md_bitset_copy(*frames, e->alloc);
        s->computed = false;
        s->version = next_version();
    }
    return true;
}

void aggregate_release(Eval* e, uint64_t key, md_str_t name) {
    EvalV2* x = ev(e);
    if (!x) return;
    for (size_t i = 0; i < md_array_size(x->slots); ++i) {
        AggSlot* s = &x->slots[i];
        if (s->key != key || !md_str_eq(md_str_from_cstr(s->name), name)) continue;
        if (s->job) {
            // Its frames are read to the end, there being no stopping one job alone
            job_free(s->job);
            s->job = nullptr;
        }
        md_bitset_free(&s->frames, e->alloc);
        md_array_free(s->values, e->alloc);
        md_array_swap_back_and_pop(x->slots, i);
        return;
    }
}

static void job_main(void* data) {
    VolumeJob* j = (VolumeJob*)data;
    j->ok = md_vial_eval_aggregate(j->eval, md_str_from_cstr(j->name), j->mask, j->values, j->num_values) == j->num_values;
    store_release(j->done, 1);
}

// A volume's slot: what a job made, once it is done, and a job started for what the slot wants and does not hold
static bool volume_update(EvalV2* x, AggSlot* s, uint64_t runs, md_allocator_i* alloc) {
    if (s->job) {
        VolumeJob* j = s->job;
        if (!load_acquire(j->done)) return s->computed;
        // Done: taken when it is what the slot wants still
        if (j->ok && j->runs == runs && md_bitset_equal(j->frames, s->frames)) {
            md_array_resize(s->values, j->num_values, alloc);
            memcpy(s->values, j->values, j->num_values * sizeof(float));
            s->computed = true;
            s->seen_runs = runs;
            s->version = next_version();
        }
        job_free(j);
        s->job = nullptr;
        if (s->computed && s->seen_runs == runs) return true;
    }
    md_allocator_i* heap = md_get_heap_allocator();
    if (!x->num_frames) return s->computed;
    VolumeJob* j = (VolumeJob*)md_alloc(heap, sizeof(VolumeJob));
    memset(j, 0, sizeof(*j));
    j->eval = x->eval;
    memcpy(j->name, s->name, sizeof(j->name));
    j->frames = md_bitset_copy(s->frames, heap);
    j->num_frames = x->num_frames;
    j->mask = (uint8_t*)md_alloc(heap, x->num_frames);
    memset(j->mask, 0, x->num_frames);
    md_bitset_iter_t it = md_bitset_iter(s->frames);
    while (md_bitset_iter_next(&it)) if (it.idx < x->num_frames) j->mask[it.idx] = 1;
    // Its size, known without reading a frame
    const size_t nv = md_vial_eval_aggregate(x->eval, md_str_from_cstr(s->name), j->mask, nullptr, 0);
    if (!nv) { job_free(j); return s->computed; }
    j->num_values = nv;
    j->values = (float*)md_alloc(heap, nv * sizeof(float));
    j->runs = runs;
    j->thread = md_thread_create(job_main, j);
    if (!j->thread) { job_free(j); return s->computed; }
    s->job = j;
    return s->computed;
}

// The slot computed for what the evaluation holds now: over its frames, once the run has finished
static bool slot_update(EvalV2* x, AggSlot* s, md_allocator_i* alloc) {
    const uint64_t runs = load_acquire(x->runs);
    if (load_acquire(x->running)) return s->computed;
    if (s->computed && s->seen_runs == runs) return true;
    if (s->volume) return volume_update(x, s, runs, alloc);
    // Kept per frame, so recomputed over the period's frames: nothing is evaluated again
    uint8_t* mask = (uint8_t*)md_alloc(md_get_heap_allocator(), x->num_frames ? x->num_frames : 1);
    memset(mask, 0, x->num_frames);
    md_bitset_iter_t it = md_bitset_iter(s->frames);
    while (md_bitset_iter_next(&it)) if (it.idx < x->num_frames) mask[it.idx] = 1;
    const size_t n = md_vial_eval_aggregate(x->eval, md_str_from_cstr(s->name), mask, nullptr, 0);
    bool ok = n > 0;
    if (ok) {
        md_array_resize(s->values, n, alloc);
        ok = md_vial_eval_aggregate(x->eval, md_str_from_cstr(s->name), mask, s->values, n) == n;
    }
    md_free(md_get_heap_allocator(), mask, x->num_frames ? x->num_frames : 1);
    if (ok) {
        s->computed = true;
        s->seen_runs = runs;
        s->version = next_version();
    }
    return ok;
}

static AggregateInfo slot_info(const EvalV2* x, const AggSlot* s) {
    AggregateInfo a;
    a.version = s->version;
    const uint32_t want = (uint32_t)md_bitset_count(s->frames);
    a.num_frames = s->computed ? want : 0;
    a.num_pending = s->computed ? 0 : want;
    a.num_values = s->computed ? md_array_size(s->values) : 0;
    (void)x;
    return a;
}

bool aggregate_info(AggregateInfo* out, const Eval* e, uint64_t key, md_str_t name) {
    EvalV2* x = ev(e);
    AggSlot* s = x ? find_slot(x, key, name) : nullptr;
    if (!s) return false;
    slot_update(x, s, e->alloc);
    *out = slot_info(x, s);
    return true;
}

bool aggregate_read(AggregateInfo* out, float* values, float* weights, size_t num_values, const Eval* e, uint64_t key, md_str_t name) {
    EvalV2* x = ev(e);
    AggSlot* s = x ? find_slot(x, key, name) : nullptr;
    if (!s || !slot_update(x, s, e->alloc)) return false;
    if (out) *out = slot_info(x, s);
    const size_t n = md_array_size(s->values);
    if (num_values != n) return false;
    if (values) memcpy(values, s->values, n * sizeof(float));
    // Every bin counts alike when bins are merged for drawing
    for (size_t i = 0; weights && i < n; ++i) weights[i] = 1.0f;
    return true;
}

// ### DRAWING ###
// VIAL's primitives as viamd's vertices: white, so viamd's own colours for each kind show, as the reference has it

static const uint32_t WHITE = 0xFFFFFFFFu;

static inline md_float3_t v3(const float p[3]) { return md_float3_t{p[0], p[1], p[2]}; }
static inline Vertex vtx(md_float3_t p) { Vertex v; v.pos = p; v.color = WHITE; v.normal = md_float3_t{0, 0, 1}; v.picking_idx = 0xFFFFFFFFu; return v; }

static void line(Drawing* d, md_float3_t a, md_float3_t b) {
    md_array_push(d->lines, vtx(a), d->alloc);
    md_array_push(d->lines, vtx(b), d->alloc);
}

// Two unit vectors at right angles to n and to each other
static void basis_of(md_float3_t n, md_float3_t* u, md_float3_t* w) {
    n = md_float3_normalize(n);
    const md_float3_t t = fabsf(n.x) < 0.9f ? md_float3_t{1, 0, 0} : md_float3_t{0, 1, 0};
    *u = md_float3_normalize(md_float3_cross(n, t));
    *w = md_float3_cross(n, *u);
}

static void circle(Drawing* d, md_float3_t c, md_float3_t u, md_float3_t w, float r, bool fill) {
    const int N = 32;
    md_float3_t prev = md_float3_add(c, md_float3_mul1(u, r));
    for (int i = 1; i <= N; ++i) {
        const float a = 6.2831853f * (float)i / (float)N;
        const md_float3_t p = md_float3_add(c, md_float3_add(md_float3_mul1(u, r * cosf(a)), md_float3_mul1(w, r * sinf(a))));
        line(d, prev, p);
        if (fill) {
            md_array_push(d->triangles, vtx(c), d->alloc);
            md_array_push(d->triangles, vtx(prev), d->alloc);
            md_array_push(d->triangles, vtx(p), d->alloc);
        }
        prev = p;
    }
}

static void prim(Drawing* d, const md_vial_prim_t& p) {
    const md_float3_t a = v3(p.p[0]), b = v3(p.p[1]);
    switch (p.kind) {
    case MD_VIAL_PRIM_MARKER:
        md_array_push(d->points, vtx(a), d->alloc);
        break;
    case MD_VIAL_PRIM_LINE:
        line(d, a, b);
        break;
    case MD_VIAL_PRIM_ARROW: {
        line(d, a, b);
        const md_float3_t dir = md_float3_sub(b, a);
        const float len = md_float3_length(dir);
        if (len <= 0.0f) break;
        md_float3_t u, w;
        basis_of(dir, &u, &w);
        const float h = MD_MIN(0.25f * len, 1.0f);
        const md_float3_t back = md_float3_sub(b, md_float3_mul1(md_float3_normalize(dir), h));
        line(d, b, md_float3_add(back, md_float3_mul1(u, 0.4f * h)));
        line(d, b, md_float3_sub(back, md_float3_mul1(u, 0.4f * h)));
        line(d, b, md_float3_add(back, md_float3_mul1(w, 0.4f * h)));
        line(d, b, md_float3_sub(back, md_float3_mul1(w, 0.4f * h)));
        break;
    }
    case MD_VIAL_PRIM_SPHERE:
        // Three great circles
        circle(d, a, md_float3_t{1, 0, 0}, md_float3_t{0, 1, 0}, p.r, false);
        circle(d, a, md_float3_t{0, 1, 0}, md_float3_t{0, 0, 1}, p.r, false);
        circle(d, a, md_float3_t{0, 0, 1}, md_float3_t{1, 0, 0}, p.r, false);
        break;
    case MD_VIAL_PRIM_ARC: {
        // The angle at a from b to c: a filled sector, at a third of the shorter arm
        const md_float3_t c = v3(p.p[2]);
        const md_float3_t x = md_float3_sub(b, a), y = md_float3_sub(c, a);
        const float lx = md_float3_length(x), ly = md_float3_length(y);
        if (lx <= 0.0f || ly <= 0.0f) break;
        const float r = 0.33f * MD_MIN(lx, ly);
        const md_float3_t ux = md_float3_div1(x, lx), uy = md_float3_div1(y, ly);
        const float ang = acosf(MD_CLAMP(md_float3_dot(ux, uy), -1.0f, 1.0f));
        md_float3_t perp = md_float3_sub(uy, md_float3_mul1(ux, md_float3_dot(ux, uy)));
        const float lp = md_float3_length(perp);
        if (lp <= 1e-6f) break;
        perp = md_float3_div1(perp, lp);
        const int N = MD_MAX(4, (int)(ang * 16.0f));
        md_float3_t prev = md_float3_add(a, md_float3_mul1(ux, r));
        line(d, a, prev);
        for (int i = 1; i <= N; ++i) {
            const float t = ang * (float)i / (float)N;
            const md_float3_t q = md_float3_add(a, md_float3_add(md_float3_mul1(ux, r * cosf(t)), md_float3_mul1(perp, r * sinf(t))));
            line(d, prev, q);
            md_array_push(d->triangles, vtx(a), d->alloc);
            md_array_push(d->triangles, vtx(prev), d->alloc);
            md_array_push(d->triangles, vtx(q), d->alloc);
            prev = q;
        }
        line(d, a, prev);
        break;
    }
    case MD_VIAL_PRIM_DISK: {
        md_float3_t u, w;
        basis_of(b, &u, &w);
        circle(d, a, u, w, p.r, true);
        break;
    }
    }
}

static md_vial_draw_desc_t draw_desc(const DrawCtx& ctx, int subidx) {
    md_vial_draw_desc_t d = {};
    d.prog = vp(ctx.prog);
    d.sys = ctx.sys;
    d.run = ctx.run;
    d.state = ctx.state;
    d.frame = ctx.state ? (int64_t)floor(ctx.state->frame) : 0;
    d.eval = ve(ctx.eval);
    d.element = subidx;
    d.value_scale = ctx.value_scale;
    return d;
}

static void group(Drawing* out, const uint32_t* atoms, size_t n) {
    md_bitset_t g = md_bitset_from_indices(atoms, n, out->alloc);
    md_bitset_t mask = md_bitset_or(out->atom_mask, g, out->alloc);
    md_bitset_free(&out->atom_mask, out->alloc);
    out->atom_mask = mask;
    md_array_push(out->groups, g, out->alloc);
}

bool draw_ref(Drawing* out, Ref ref, int subidx, const DrawCtx& ctx, uint32_t flags) {
    if (!out || !v2::ref_valid(ctx.prog, ref) || !ctx.sys) return false;
    const bool all = flags == DRAW_DEFAULT;
    md_allocator_i* temp = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    const md_vial_draw_desc_t d = draw_desc(ctx, subidx);
    md_vial_drawing_t dr;
    const bool ok = md_vial_draw(&dr, &d, ref.node, temp);
    if (ok) {
        if (all || (flags & DRAW_GEOMETRY)) for (size_t i = 0; i < dr.num_prims; ++i) prim(out, dr.prims[i]);
        if (all || (flags & DRAW_ATOMS)) for (size_t i = 0; i < dr.num_groups; ++i) group(out, dr.atoms + dr.groups[i].beg, dr.groups[i].end - dr.groups[i].beg);
        if (all || (flags & DRAW_SDF)) {
            // An sdf's structures, each with the matrix from the run's frame to the volume's; where the volume's voxels
            // are is published beside it, script/<name>/origin and /basis
            for (size_t i = 0; i < dr.num_poses; ++i) {
                const md_vial_pose_t& ps = dr.poses[i];
                md_float4x4_t M;
                memcpy(M.elem, ps.m, sizeof(M.elem));
                md_array_push(out->sdf.matrices, M, out->alloc);
                md_array_push(out->sdf.structures, md_bitset_from_indices(dr.atoms + ps.beg, ps.end - ps.beg, out->alloc), out->alloc);
            }
        }
        if (all || (flags & DRAW_TEXT)) {
            for (size_t i = 0; i < dr.num_labels; ++i) {
                Text t;
                t.pos = v3(dr.labels[i].pos);
                t.str = md_alloc_str(out->alloc, dr.labels[i].text);
                t.value = dr.labels[i].value;
                t.unit = dr.labels[i].unit;
                md_array_push(out->text, t, out->alloc);
            }
        }
    }
    md_arena_allocator_destroy(temp);
    return ok;
}

bool draw_text(Drawing* out, md_str_t expr, const DrawCtx& ctx, uint32_t flags) {
    // What an expression picks, as a filter of the program's language picks it
    if (!out || !ctx.sys || (flags != DRAW_DEFAULT && !(flags & DRAW_ATOMS))) return false;
    md_allocator_i* temp = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_vial_filter_desc_t fd = {};
    fd.sys = ctx.sys;
    fd.state = ctx.state;
    fd.run = ctx.run;
    fd.prog = vp(ctx.prog);
    if (const ProgramV2* x = pv(ctx.prog)) { fd.sets = x->sets; fd.num_sets = md_array_size(x->sets); }
    md_vial_filter_t f;
    const bool ok = md_vial_filter(&f, expr, &fd, temp);
    for (size_t i = 0; ok && i < f.num_sets; ++i) group(out, f.atoms + f.offsets[i], f.offsets[i + 1] - f.offsets[i]);
    md_arena_allocator_destroy(temp);
    return ok;
}

size_t value_text(char* buf, size_t cap, Ref ref, int subidx, const DrawCtx& ctx) {
    if (!buf || !cap) return 0;
    buf[0] = 0;
    if (!v2::ref_valid(ctx.prog, ref) || !ctx.sys) return 0;
    const md_vial_draw_desc_t d = draw_desc(ctx, subidx);
    return md_vial_value_text(buf, cap, &d, ref.node);
}

bool value_plot(ValuePlot* out, Ref ref, int subidx, const DrawCtx& ctx, md_allocator_i* alloc) {
    if (!out) return false;
    *out = {};
    if (!v2::ref_valid(ctx.prog, ref) || !ctx.sys || !alloc) return false;
    md_vial_hover_t h;
    if (!md_vial_expr_info(vp(ctx.prog), ref.node, &h)) return false;
    const bool over_trajectory = h.stage == MD_VIAL_STAGE_TRAJECTORY || h.stage == MD_VIAL_STAGE_TRAJECTORY_PER_FRAME;
    if (over_trajectory != (ctx.eval != nullptr)) return false;
    const md_vial_draw_desc_t d = draw_desc(ctx, subidx);
    md_vial_value_t v;
    if (!md_vial_value(&v, &d, ref.node, alloc)) return false;
    switch (v.plot) {
    case MD_VIAL_PLOT_HISTOGRAM: out->kind = PlotKind::Histogram; break;
    case MD_VIAL_PLOT_BINS:      out->kind = PlotKind::Bins; break;
    case MD_VIAL_PLOT_HEATMAP:   out->kind = PlotKind::Heatmap; break;
    default: return false;
    }
    out->truth = v.truth;
    out->ndim = v.ndim;
    out->dims[0] = v.dims[0];
    out->dims[1] = v.dims[1];
    out->data = v.data;
    out->unit = v.unit;
    out->labels[0] = v.labels[0];
    out->labels[1] = v.labels[1];
    out->has_period = v.has_period;
    out->period[0] = v.period[0];
    out->period[1] = v.period[1];
    out->has_range = v.has_range;
    out->range[0] = v.range[0];
    out->range[1] = v.range[1];
    out->range_unit = v.range_unit;
    return true;
}

// The language's lists, made once
static const std::vector<md_str_t>& keyword_list() {
    static const std::vector<md_str_t> list = [] {
        std::vector<md_str_t> v(md_vial_keywords(nullptr, 0));
        md_vial_keywords(v.data(), v.size());
        return v;
    }();
    return list;
}

size_t num_keywords(Language) { return keyword_list().size(); }

const md_str_t* keywords(Language) { return keyword_list().data(); }

size_t builtin_names(Language, md_str_t* out, size_t cap) { return md_vial_builtin_names(out, cap); }

static CompletionKind kind_of(md_vial_completion_kind_t k) {
    switch (k) {
    case MD_VIAL_COMPLETION_KEYWORD:   return CompletionKind::Keyword;
    case MD_VIAL_COMPLETION_FUNCTION:  return CompletionKind::Procedure;
    case MD_VIAL_COMPLETION_PROPERTY:  return CompletionKind::Procedure;
    case MD_VIAL_COMPLETION_CONSTANT:  return CompletionKind::Constant;
    case MD_VIAL_COMPLETION_VARIABLE:  return CompletionKind::Variable;
    case MD_VIAL_COMPLETION_PARAMETER: return CompletionKind::Parameter;
    case MD_VIAL_COMPLETION_VALUE:     return CompletionKind::Value;
    }
    return CompletionKind::Keyword;
}

static Completions completions_of(const md_vial_completions_t& c, md_allocator_i* alloc) {
    Completions r;
    r.range = range_of(c.span);
    r.prefix = c.prefix;
    r.count = c.count;
    r.items = c.count ? (Completion*)md_alloc(alloc, c.count * sizeof(Completion)) : nullptr;
    for (size_t i = 0; i < c.count; ++i) {
        r.items[i].label = c.items[i].label;
        r.items[i].text  = c.items[i].text;
        r.items[i].kind  = kind_of(c.items[i].kind);
        // A parameter of the call, or a value of the keyword: what fits where the cursor is
        r.items[i].fits  = c.items[i].kind == MD_VIAL_COMPLETION_PARAMETER || c.items[i].kind == MD_VIAL_COMPLETION_VALUE;
    }
    return r;
}

Completions complete(Language, md_str_t src, int cursor, const md_system_t* sys, md_allocator_i* alloc) {
    if (cursor < 0 || (size_t)cursor > src.len) return Completions{};
    md_vial_compile_desc_t d = {};
    d.sys = sys;
    md_vial_program_t* prog = md_vial_compile(src, &d, alloc);
    Completions r;
    md_vial_completions_t c;
    if (prog && md_vial_complete(&c, prog, (uint32_t)cursor, alloc)) r = completions_of(c, alloc);
    // What the completions hold is alloc's, not the program's
    if (prog) md_vial_program_free(prog);
    return r;
}

md_str_t attr_path(Language, const md_attributes_t* table, const md_attribute_t* attr) {
    // attr(path) reads <run>/<path>: the run is the prefix of attr's path with a frame axis, <run>/time
    if (!table || !attr) return md_str_t{};
    const md_str_t path = attr->path;
    char buf[512];
    for (size_t i = 1; i < path.len && i + 6 < sizeof(buf); ++i) {
        if (path.ptr[i] != '/') continue;
        memcpy(buf, path.ptr, i);
        memcpy(buf + i, "/time", 5);
        const md_attribute_t* t = md_attributes_find(table, md_str_t{buf, i + 5});
        if (t && t != attr) return md_vial_attr_path(md_str_t{path.ptr, i}, path);
    }
    return md_str_t{};
}

bool name_valid(Language, md_str_t name) { return md_vial_name_valid(name); }

// ### FILTERS ###
// An expression compiled alone, with the stored selections and the program's published selections as names

struct Filtered {
    md_allocator_i*  temp;
    md_vial_filter_t f;
    FilterResult     r;
};

static void run_filter(Filtered* out, md_str_t expr, const FilterCtx& ctx) {
    out->temp = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    md_vial_filter_desc_t d = {};
    d.sys = ctx.sys;
    d.state = ctx.state;
    d.run = ctx.run;
    d.prog = vp(ctx.prog);
    if (const ProgramV2* x = pv(ctx.prog)) { d.sets = x->sets; d.num_sets = md_array_size(x->sets); }
    if (ctx.atoms) {
        const size_t n = md_bitset_count(*ctx.atoms);
        uint32_t* scope = (uint32_t*)md_alloc(out->temp, (n ? n : 1) * sizeof(uint32_t));
        size_t k = 0;
        md_bitset_iter_t it = md_bitset_iter(*ctx.atoms);
        while (k < n && md_bitset_iter_next(&it)) scope[k++] = (uint32_t)it.idx;
        d.scope = scope;
        d.num_scope = k;
    }
    out->r = FilterResult{};
    if (!ctx.sys) {
        snprintf(out->r.error, sizeof(out->r.error), "no system");
        return;
    }
    if (md_vial_filter(&out->f, expr, &d, out->temp)) {
        out->r.success = true;
        out->r.is_dynamic = out->f.dynamic;
    } else {
        const md_vial_diagnostic_t& e = out->f.error;
        out->r.error_range = range_of(e.span);
        snprintf(out->r.error, sizeof(out->r.error), "%.5s: %.*s", e.code, (int)e.message.len, e.message.ptr);
    }
}

static void filter_done(Filtered* f) { md_arena_allocator_destroy(f->temp); }

FilterResult filter(Language, md_bitset_t* dst, md_str_t expr, const FilterCtx& ctx, md_allocator_i* alloc) {
    // Every particle it picks: the union of its sets
    Filtered f;
    run_filter(&f, expr, ctx);
    if (f.r.success && dst) {
        const size_t n = f.f.offsets[f.f.num_sets];
        md_bitset_t b = md_bitset_from_indices(f.f.atoms, n, alloc);
        md_bitset_free(dst, alloc);
        *dst = b;
    }
    const FilterResult r = f.r;
    filter_done(&f);
    return r;
}

FilterResult filter_sets(Language, md_array(md_bitset_t)* dst, md_str_t expr, const FilterCtx& ctx, md_allocator_i* alloc) {
    // Each set it picks: one, or an array of them
    Filtered f;
    run_filter(&f, expr, ctx);
    if (f.r.success && dst) {
        for (size_t i = 0; i < md_array_size(*dst); ++i) md_bitset_free(&(*dst)[i], alloc);
        md_array_shrink(*dst, 0);
        for (size_t i = 0; i < f.f.num_sets; ++i) {
            md_array_push(*dst, md_bitset_from_indices(f.f.atoms + f.f.offsets[i], f.f.offsets[i + 1] - f.f.offsets[i], alloc), alloc);
        }
    }
    const FilterResult r = f.r;
    filter_done(&f);
    return r;
}

FilterResult filter_bonds(Language, md_array(md_atom_pair_t)* dst, md_array(uint32_t)* flags, md_str_t expr, const FilterCtx& ctx, md_allocator_i* alloc) {
    // bond(...) gives pairs of one particle each, with the flags of their bonds; atoms give the system's bonds among
    // them, every kind, as v1 does
    Filtered f;
    run_filter(&f, expr, ctx);
    if (f.r.success && dst) {
        md_array_shrink(*dst, 0);
        if (flags) md_array_shrink(*flags, 0);
        const md_vial_filter_t& v = f.f;
        bool pairs = v.ndim == 2 && v.dims[1] == 2;
        for (size_t i = 0; pairs && i < v.num_sets; ++i) pairs = v.offsets[i + 1] - v.offsets[i] == 1;
        if (pairs) {
            for (size_t i = 0; i + 1 < v.num_sets; i += 2) {
                md_atom_pair_t p = {};
                p.idx[0] = (md_atom_idx_t)v.atoms[v.offsets[i]];
                p.idx[1] = (md_atom_idx_t)v.atoms[v.offsets[i + 1]];
                md_array_push(*dst, p, alloc);
                if (flags) md_array_push(*flags, v.pair_flags ? v.pair_flags[i / 2] : (uint32_t)MD_BOND_FLAG_INACTIVE, alloc);
            }
        } else {
            const md_system_t* sys = ctx.sys;
            const size_t na = sys->atom.count;
            uint8_t* in = (uint8_t*)md_alloc(f.temp, na ? na : 1);
            memset(in, 0, na);
            for (uint32_t k = 0; k < v.offsets[v.num_sets]; ++k) if (v.atoms[k] < na) in[v.atoms[k]] = 1;
            const size_t total = sys->bond.count + sys->bond.interaction_count;
            md_atom_pair_t p;
            md_bond_flags_t pf;
            for (md_bond_walk_t w = md_bond_walk(&sys->bond, 0, total); md_bond_walk_next(&w, &p, &pf);) {
                if ((size_t)p.idx[0] < na && (size_t)p.idx[1] < na && in[p.idx[0]] && in[p.idx[1]]) {
                    md_array_push(*dst, p, alloc);
                    if (flags) md_array_push(*flags, (uint32_t)pf, alloc);
                }
            }
        }
    }
    const FilterResult r = f.r;
    filter_done(&f);
    return r;
}

Completions filter_complete(Language, md_str_t expr, int cursor, const FilterCtx& ctx, md_allocator_i* alloc) {
    if (!ctx.sys || cursor < 0 || (size_t)cursor > expr.len) return Completions{};
    md_vial_filter_desc_t d = {};
    d.sys = ctx.sys;
    d.state = ctx.state;
    d.run = ctx.run;
    d.prog = vp(ctx.prog);
    if (const ProgramV2* x = pv(ctx.prog)) { d.sets = x->sets; d.num_sets = md_array_size(x->sets); }
    md_vial_completions_t c;
    return md_vial_filter_complete(&c, expr, (uint32_t)cursor, &d, alloc) ? completions_of(c, alloc) : Completions{};
}

}  // namespace v2
}  // namespace script
