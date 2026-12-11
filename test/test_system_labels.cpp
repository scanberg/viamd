#include "utest.h"

#include <system_labels.h>
#include <script_suggestions.h>

#include <md_system.h>
#include <md_infer.h>
#include <md_pdb.h>
#include <md_gro.h>
#include <core/md_arena_allocator.h>
#include <core/md_writer.h>
#include <core/md_bitset.h>
#include <script_engine.h>

#include <string.h>

/* How the primitives of a system are named, the same in every tooltip, table and map (system_labels.h): a residue by its
 * name and the file's number, its chain only where the chain ids tell anything apart, and what has no name of the file
 * by its index in the script's terms. */

namespace {

struct Sys {
    md_allocator_i* alloc = nullptr;
    md_system_t sys = {};
};

bool load(Sys* l, const char* file) {
    char path[512];
    snprintf(path, sizeof(path), "%s/%s", VIAMD_TEST_DATA_DIR, file);
    l->alloc = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(4));
    l->sys = {.alloc = l->alloc};
    md_system_state_t st = {.alloc = l->alloc};
    const md_str_t p = md_str_from_cstr(path);
    const bool ok = strstr(file, ".gro") ? md_gro_system_init_from_file(&l->sys, &st, p, NULL) : md_pdb_system_init_from_file(&l->sys, &st, p, NULL);
    return ok && md_system_infer(&l->sys, &st, NULL);
}

void unload(Sys* l) { md_arena_allocator_destroy(l->alloc); }

struct Text {
    char buf[256];
    md_buf_writer_t bw;
    Text() { bw = md_buf_writer_create(buf, sizeof(buf)); }
    md_writer_i* w() { return &bw.w; }
    const char* str() { md_buf_writer_to_str(&bw); return buf; }
};

// Whether the VIAL expression picks exactly the atoms of part p
bool picks_part(const md_system_t& sys, const char* expr, size_t p) {
    md_allocator_i* temp = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(1));
    script::FilterCtx ctx = {};
    ctx.sys = &sys;
    md_bitset_t got = {};
    const bool ok = script::filter(script::Language::V2, &got, md_str_from_cstr(expr), ctx, temp).success;
    const md_urange_t r = md_system_part_atom_range(&sys, p);
    const bool same = ok && md_bitset_count(got) == r.end - r.beg && md_bitset_count_range(got, r.beg, r.end) == r.end - r.beg;
    md_arena_allocator_destroy(temp);
    return same;
}

constexpr script::Language V1 = script::Language::V1;
constexpr script::Language V2 = script::Language::V2;

}  // namespace

// Chains A, B and C tell the strands apart: every label says its chain, and the index never does
UTEST(system_labels, chains_which_tell_apart) {
    Sys l;
    ASSERT_TRUE(load(&l, "1k4r.pdb"));
    ASSERT_TRUE(script_chain_ids_tell_apart(l.sys));
    const int val = 592;    // VAL 198 of chain B; chain A has a VAL 198 as well
    ASSERT_TRUE(md_str_eq_cstr(md_system_residue_name(&l.sys, val), "VAL"));
    { Text t; label_residue(t.w(), l.sys, val);                                       EXPECT_STREQ("VAL 198 \xC2\xB7 chain B", t.str()); }
    { Text t; label_atom(t.w(), l.sys, md_system_residue_atom_range(&l.sys, val).beg); EXPECT_STREQ("N \xC2\xB7 VAL 198 \xC2\xB7 chain B", t.str()); }
    { Text t; label_append_index(t.w(), l.sys, label_place_of_residue(l.sys, val), V2); EXPECT_STREQ("residue[592] polymer[1]", t.str()); }
    { Text t; label_append_index(t.w(), l.sys, label_place_of_residue(l.sys, val), V1); EXPECT_STREQ("residue(593) polymer(2)", t.str()); }
    // A molecule of two strands joined (A and C): its parts count within it, molecule[0].part[1] is chain C's strand
    EXPECT_TRUE(picks_part(l.sys, "molecule[0].part[1]", 2));
    { Text t; label_residue_pair(t.w(), l.sys, 0, 1);                                  EXPECT_STREQ("SER 1 / ARG 2 \xC2\xB7 chain A", t.str()); }
    { Text t; label_part(t.w(), l.sys, 1, V2);                                         EXPECT_STREQ("peptide \xC2\xB7 chain B", t.str()); }
    // Two strands joined in one molecule (A and C): both chains
    { Text t; label_molecule(t.w(), l.sys, 0, V2);                                     EXPECT_STREQ("peptide + peptide \xC2\xB7 chains A, C", t.str()); }
    unload(&l);
}

// 1LAF files its protein, its ligand and its waters under its one chain E, as MDAnalysis writes chain X for every atom
// of a system without chain ids: no label says the chain, and what has no name of the file goes by its index
UTEST(system_labels, one_chain_over_the_whole_system) {
    Sys l;
    ASSERT_TRUE(load(&l, "1LAF.pdb"));
    ASSERT_FALSE(script_chain_ids_tell_apart(l.sys));
    { Text t; label_residue(t.w(), l.sys, 172);                    EXPECT_STREQ("PRO 173", t.str()); }
    { Text t; label_residue_pair(t.w(), l.sys, 0, 1);              EXPECT_STREQ("ALA 1 / LEU 2", t.str()); }
    { Text t; label_molecule(t.w(), l.sys, 0, V2);                 EXPECT_STREQ("peptide \xC2\xB7 polymer[0]", t.str()); }
    { Text t; label_part(t.w(), l.sys, 0, V1);                     EXPECT_STREQ("peptide \xC2\xB7 polymer(1)", t.str()); }
    { Text t; label_molecule(t.w(), l.sys, 1, V2);                 EXPECT_STREQ("ARG 240", t.str()); }
    { Text t; label_append_index(t.w(), l.sys, label_place_of_residue(l.sys, 344), V2); EXPECT_STREQ("residue[344] molecule[107]", t.str()); }
    unload(&l);
}

// A GRO file gives no chain ids: the same labels as 1LAF's
UTEST(system_labels, no_chain_ids) {
    Sys l;
    ASSERT_TRUE(load(&l, "npt.gro"));
    ASSERT_EQ(0u, (unsigned)md_system_chain_count(&l.sys));
    { Text t; label_residue(t.w(), l.sys, 0);      EXPECT_STREQ("LYS 1", t.str()); }
    { Text t; label_molecule(t.w(), l.sys, 0, V2); EXPECT_STREQ("peptide \xC2\xB7 polymer[0]", t.str()); }
    { Text t; label_molecule(t.w(), l.sys, 2, V2); EXPECT_STREQ("SOL 17", t.str()); }
    unload(&l);
}

// Tubulin's chain A goes on over its gap (38 to 46) in two segments, the parts, of one strand: the index counts the
// strand, the part says which segment, and a segment is told by the numbers of its ends
UTEST(system_labels, strand_of_segments) {
    Sys l;
    ASSERT_TRUE(load(&l, "tubulin-A-B.pdb"));
    ASSERT_EQ(md_system_part_strand(&l.sys, 0), md_system_part_strand(&l.sys, 1));
    const int res = (int)md_system_part_residue_range(&l.sys, 1).beg;
    { Text t; label_append_index(t.w(), l.sys, label_place_of_residue(l.sys, res), V2); EXPECT_STREQ("residue[38] polymer[0].part[1]", t.str()); }
    // The path picks the segment, and the strand of one segment has no part
    EXPECT_TRUE(picks_part(l.sys, "polymer[0].part[1]", 1));
    { Text t; label_append_index(t.w(), l.sys, label_place_of_residue(l.sys, (int)md_system_part_residue_range(&l.sys, 2).beg), V2); EXPECT_STREQ("residue[433] polymer[1]", t.str()); }
    { Text t; label_part(t.w(), l.sys, 1, V2); EXPECT_STREQ("peptide 46-440 \xC2\xB7 chain A", t.str()); }
    { Text t; label_part(t.w(), l.sys, 2, V2); EXPECT_STREQ("peptide \xC2\xB7 chain B", t.str()); }
    const md_molecule_idx_t m = md_system_molecule_find_by_atom_idx(&l.sys, md_system_part_atom_range(&l.sys, 0).beg);
    ASSERT_GE(m, 0);
    { Text t; label_molecule(t.w(), l.sys, (size_t)m, V2); EXPECT_STREQ("peptide \xC2\xB7 chain A", t.str()); }
    unload(&l);
}

// A residue's standard lines: what it is, the caller's own rows, then where it is, the index row last
UTEST(system_labels, residue_context) {
    Sys l;
    ASSERT_TRUE(load(&l, "1k4r.pdb"));
    TooltipLines t = {.alloc = l.alloc};
    context_residue_what(&t, l.sys, 3);
    tooltip_row(&t, MD_STR_LIT("own"), "x");
    context_residue_where(&t, l.sys, 3, V2);
    const size_t n = md_array_size(t.lines);
    ASSERT_GE(n, 5u);
    EXPECT_TRUE(t.lines[0].kind == TooltipLineKind::Title);
    EXPECT_TRUE(md_str_eq_cstr(t.lines[0].text, "residue \xC2\xB7 THR 4 \xC2\xB7 chain A"));
    EXPECT_TRUE(md_str_eq_cstr(t.lines[1].key, "kind"));
    EXPECT_TRUE(md_str_eq_cstr(t.lines[2].key, "own"));
    EXPECT_TRUE(md_str_eq_cstr(t.lines[3].key, "atoms"));
    // A strand's row is keyed as polymer() takes it
    EXPECT_TRUE(md_str_eq_cstr(t.lines[4].key, "polymer"));
    EXPECT_TRUE(md_str_eq_cstr(t.lines[4].text, "peptide"));
    EXPECT_TRUE(md_str_eq_cstr(t.lines[n - 1].key, "index"));
    EXPECT_TRUE(md_str_eq_cstr(t.lines[n - 1].text, "residue[3] polymer[0]"));
    unload(&l);
}
