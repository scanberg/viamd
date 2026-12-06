#pragma once

#include <core/md_array.h>
#include <core/md_bitset.h>
#include <core/md_str.h>

#include <stddef.h>
#include <stdint.h>

#include <script_engine.h>

struct md_system_t;
struct md_allocator_i;

// The lines the Script menu of the viewport's context menu offers for what is selected: the selection, to keep in a
// variable, and the distance, angle or dihedral of atoms picked one by one.
//
// A line is only offered when it does what it says. The expression of a selection is evaluated against the system
// (script::filter) and has to pick exactly the selected atoms. A measurement has to take the picked atoms and no others:
// each of its arguments is evaluated in the context the line puts it in and has to pick its atom alone, and the line
// has to compile. Whatever does not hold is dropped, so a form which does not fit the system - chain() of a molecule
// which is not a chain, resid() where the sequence numbers repeat, an atom name that is not unique - never reaches
// the menu, rather than failing once it is in the script.
//
// The lines are written in the language of the script they go into (script::Language): mdscript's name("CA") and
// chain("A"), VIAL's particle(name='CA', chain='A'). The forms differ, the checks do not.
//
// Nothing here knows of the application: the system and the atoms in, the lines out, which is what lets
// test/test_script_suggestions.cpp check them against real files.

struct ScriptSuggestion {
    md_str_t text;     // The line, ready to append to the script: 'sel1 = name("CA") and chain("A");', 'sel1 = particle(name='CA', chain='A')'
    md_str_t hint;     // What the line gives, which it does not show itself: "11 residues", "one value for each of 12 ALA"
};

// Ways of writing the selected atoms, the most telling first: by what they are (water(), name("CA") and chain("A")),
// by the chains, residues and atom names which hold them, by their positions in the system, and as atom indices.
// ident is the name the lines assign to. Empty for an empty selection.
md_array(ScriptSuggestion) script_suggest_selection(script::Language lang, md_str_t ident, md_bitset_t sel, const md_system_t& sys, md_allocator_i* alloc);

// The distance (2 atoms), angle (3) or dihedral (4) of the atoms, in the order they are given (the order they were
// picked: the vertex of an angle is the second). By index; then by the residues which hold them, as the system counts
// them and as the file numbers them, by name and by position within the residue; where they share a residue, the same
// measurement in every residue of its name; and in VIAL, by the chemistry around them, a SMILES with the atoms tagged
// [N:1][C:2]..., one and two bonds out, wherever it occurs. Empty for any other number of atoms.
md_array(ScriptSuggestion) script_suggest_measurement(script::Language lang, md_str_t ident, const int32_t* atoms, size_t count, const md_system_t& sys, md_allocator_i* alloc);

// Whether the chain ids the data gives tell anything in the system apart: not where it gives none, nor where it gives
// every residue the one id (MDAnalysis writes chain X for every atom of a system it has no chain ids for; a crystal
// structure may file its ligands and waters under its one chain). Such a chain is the whole system and names nothing,
// so the lines here, the tooltip and its index write no chain for it, as for a file which gives none.
bool script_chain_ids_tell_apart(const md_system_t& sys);

// A unit of the system by its position (from 0), as the script's language writes it, appended to sb after a space
// unless sb is empty: mdscript counts from 1 with a call, atom(5) residue(12); VIAL from 0 with a subscript,
// particle[4] residue[11] (mdscript's atom counts every particle, as VIAL's particle does). unit: "atom", "residue",
// "part", "chain", "polymer", "molecule".
void script_write_position(struct md_writer_i* w, script::Language lang, const char* unit, int64_t idx);
void script_write_position(struct md_str_writer_t* sb, script::Language lang, const char* unit, int64_t idx);
// The same into buf (no separator); returns its length
int  script_print_position(char* buf, size_t cap, script::Language lang, const char* unit, int64_t idx);

// The canonical SMILES of the selected atoms: the heavy atoms, the hydrogens implicit, the same text whatever their
// order in the file, so two selections of the same chemistry read the same. What smiles('...') finds them by. Empty
// where there is nothing to write or too much. Zero terminated.
md_str_t script_selection_smiles(md_bitset_t sel, const md_system_t& sys, md_allocator_i* alloc);
