#pragma once

#include <core/md_str.h>
#include <core/md_array.h>

#include <stddef.h>
#include <stdint.h>

#include <script_engine.h>

struct md_system_t;
struct md_allocator_i;
struct md_writer_i;

// SYSTEM LABELS: what the primitives of a system (an atom, a residue, a part, a molecule, a fragment) are called, the
// same wherever they are shown: the viewport's tooltip, a component's tooltip, a cell of a table, a group of a map.
//
// Two forms, which keep two kinds of numbers apart:
//   - The label, one line of the names the file gives: "ALA 42", "CA · ALA 42 · chain A". A residue is named by its name
//     and the number the file gives it, a chain by its id, and only where the chain ids tell anything apart
//     (script_chain_ids_tell_apart): one id over the whole system, as MDAnalysis writes for a system it has no chain
//     ids for, is no hint. What has no name of the file (a strand of a GRO file) is named by its index.
//   - The index, where it is in the script's terms, as the script's language writes positions (script_write_position):
//     residue[41] polymer[0] in VIAL, residue(42) polymer(1) in mdscript. Never a chain: a chain index counts ids, not
//     strands, and a chain holds whatever the file filed under its id.
//
// A tooltip is lines (TooltipLine): titles and rows of key and value, a title after rows beginning a new section. The
// context of a residue is its standard lines in two halves, around what the caller adds of its own: what it is (the
// title and the rows of residue()), then where it is (its atoms, part, molecule and the index row, which ends it).
// ImGui::DrawTooltipLines (imgui_widgets.h) draws lines; nothing here knows of ImGui or the application, which is what
// lets test/test_system_labels.cpp check the labels against real files.
//
// The label procedures write to a writer (md_writer.h): a string writer's &sb.w, or a fixed array's through an
// md_buf_writer_t. Those named *_append_* write after whatever the writer holds, with TOOLTIP_SEP between where it holds
// something; the others write the label alone.

// In UTF-8 escapes: not every compiler reads the source as UTF-8
#define TOOLTIP_SEP      " \xC2\xB7 "   // ' · ' between the parts of a title or a label
#define TOOLTIP_ANGSTROM "\xC3\x85"     // Å

// ### LINES ###

enum class TooltipLineKind : uint8_t { Title, Row };

struct TooltipLine {
    TooltipLineKind kind = TooltipLineKind::Title;
    md_str_t key  = {};    // Row only, and must live as long as the lines (a literal, a label of the system, alloc's)
    md_str_t text = {};
};

struct TooltipLines {
    md_allocator_i* alloc = nullptr;    // For the lines and their text: frame memory, as they are drawn and dropped
    md_array(TooltipLine) lines = 0;
};

void tooltip_title(TooltipLines* t, const char* format, ...);
void tooltip_row(TooltipLines* t, md_str_t key, const char* format, ...);
// A row of a list written to sb, left out when the list is empty
void tooltip_row_list(TooltipLines* t, md_str_t key, md_str_t list);
// An item of a list: "a, b, c"
void tooltip_list_add(struct md_str_writer_t* sb, const char* item);

// ### PLACES ###

// Where something sits: its residue and its part, -1 for either it is not in, and an atom of it, which tells its molecule
struct LabelPlace {
    int res_idx = -1;
    int part_idx = -1;
    int atom_idx = -1;
};

LabelPlace label_place_of_atom(const md_system_t& sys, size_t atom_idx);
LabelPlace label_place_of_residue(const md_system_t& sys, int res_idx);

// The chain of a place, -1 for one in none, and for every place where the chain ids tell nothing apart
int label_place_chain(const md_system_t& sys, const LabelPlace& place);

// The strand a part is a segment of, as polymer[i] counts them (md_system_part_strand), -1 for a part which is none
int label_polymer_position(const md_system_t& sys, int part_idx);

// ### LABELS ###

// "ALA 42": the residue's name and the number the file gives it, else "residue 43" by its position from 1. No chain.
void label_append_residue_name(md_writer_i* w, const md_system_t& sys, int res_idx);
// The atom's name, else its element's symbol, else "atom 13" by its position from 1
void label_append_atom_name(md_writer_i* w, const md_system_t& sys, size_t atom_idx);
// A fragment by its name, as fragment(name) selects it, else its kind
void label_append_fragment(md_writer_i* w, const md_system_t& sys, int32_t frag_idx);
// The place: "ALA 42 · chain A"; for two, the two ends of a bond or of a break, "ALA 42 / GLY 43 · chain A" or
// "CYS 10 · chain A / CYS 50 · chain B"
void label_append_place(md_writer_i* w, const md_system_t& sys, const LabelPlace& a, const LabelPlace* b = nullptr);

// "ALA 42 · chain A"
void label_residue(md_writer_i* w, const md_system_t& sys, int res_idx);
// Two residues: "ALA 3 / ALA 4 · chain A"
void label_residue_pair(md_writer_i* w, const md_system_t& sys, int res_a, int res_b);
// "CA · ALA 42 · chain A"
void label_atom(md_writer_i* w, const md_system_t& sys, size_t atom_idx);
// A part: of one residue, the residue ("POPC 12", "HOH 301 · chain A"); else its name or kind, as part(name=, kind=)
// take them, a segment of a strand broken by a gap with the numbers of its ends ("peptide 46-440"), where it is
// ("peptide · chain A"), and where its chain says nothing, its strand ("peptide · polymer[1]")
void label_part(md_writer_i* w, const md_system_t& sys, size_t part_idx, script::Language lang);
// Where a molecule is, after whatever w holds: its chain ids ("chain A", "chains A, B"), else its index in the script's
// terms ("polymer[1]", "molecule[7]")
void label_append_molecule_place(md_writer_i* w, const md_system_t& sys, size_t mol_idx, script::Language lang);
// A molecule: of one part, the part's label; else its type's name, its first part's where it has none, and where it is
// ("Protein · chain A", "peptide · molecule[0]")
void label_molecule(md_writer_i* w, const md_system_t& sys, size_t mol_idx, script::Language lang);

// The index row's text, after whatever w holds: "residue[55] polymer[0]". The part is written within what it is of, and
// only where it is less: a segment of a strand broken by a gap, "polymer[0].part[1]"; else a part less than its
// molecule (a glycan, a bonded ligand), "molecule[3].part[2]". mdscript has no such path: part(2) of the system.
void label_append_index(md_writer_i* w, const md_system_t& sys, const LabelPlace& place, script::Language lang);
// Two of a kind: particle[[2, 8]] in VIAL, which measurements take as their one argument; atom(3) atom(9) in mdscript
void label_append_index_pair(md_writer_i* w, script::Language lang, const char* kind, int64_t a, int64_t b);

// ### CONTEXT ###

// What a place is of: its part, by its name and kind, keyed "polymer" for a strand and "part" else, as the selectors
// which take them; and its molecule, by its type, where that says more than the part (a dimer, a glycoprotein)
void context_part_and_molecule_rows(TooltipLines* t, const md_system_t& sys, const LabelPlace& place);
// What chemical piece of its molecule the atom is in, and the other residues the piece is of: "ester, with POPC 12"
void context_fragment_row(TooltipLines* t, const md_system_t& sys, size_t atom_idx);
// The rows of residue() which select the residue: kind, role, gap, resolved
void context_residue_rows(TooltipLines* t, const md_system_t& sys, int res_idx);

// A residue's standard lines, in two halves around the caller's own rows. What it is: the title, "residue · ALA 42 ·
// chain A", and its rows of residue(). Where it is: its atoms, its part and molecule, and the index row.
void context_residue_what(TooltipLines* t, const md_system_t& sys, int res_idx);
void context_residue_where(TooltipLines* t, const md_system_t& sys, int res_idx, script::Language lang);
