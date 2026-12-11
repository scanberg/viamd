#include "system_labels.h"

#include <script_suggestions.h>

#include <md_system.h>
#include <md_element.h>
#include <md_fragment.h>
#include <md_vial.h>
#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_writer.h>

#include <stdarg.h>
#include <stdio.h>
#include <string.h>

// ### LINES ###

static md_str_t tooltip_vprintf(md_allocator_i* alloc, const char* format, va_list args) {
    va_list args_len;
    va_copy(args_len, args);
    const int len = vsnprintf(NULL, 0, format, args_len);
    va_end(args_len);
    if (len <= 0) return {};

    char* buf = (char*)md_alloc(alloc, (size_t)len + 1);
    vsnprintf(buf, (size_t)len + 1, format, args);
    return {buf, (size_t)len};
}

void tooltip_title(TooltipLines* t, const char* format, ...) {
    MD_ASSERT(t && t->alloc);
    va_list args;
    va_start(args, format);
    const TooltipLine line = {.kind = TooltipLineKind::Title, .text = tooltip_vprintf(t->alloc, format, args)};
    va_end(args);
    md_array_push(t->lines, line, t->alloc);
}

void tooltip_row(TooltipLines* t, md_str_t key, const char* format, ...) {
    MD_ASSERT(t && t->alloc);
    va_list args;
    va_start(args, format);
    const TooltipLine line = {.kind = TooltipLineKind::Row, .key = key, .text = tooltip_vprintf(t->alloc, format, args)};
    va_end(args);
    md_array_push(t->lines, line, t->alloc);
}

void tooltip_row_list(TooltipLines* t, md_str_t key, md_str_t list) {
    if (!md_str_empty(list)) {
        tooltip_row(t, key, MD_STR_FMT, MD_STR_ARG(list));
    }
}

void tooltip_list_add(md_str_writer_t* sb, const char* item) {
    if (!md_str_writer_empty(sb)) *sb += ", ";
    *sb += item;
}

// ### PLACES ###

static inline bool writer_empty(const md_writer_i* w) { return md_writer_tell(w) == 0; }

static inline void write_sep(md_writer_i* w) {
    if (!writer_empty(w)) md_write_cstr(w, TOOLTIP_SEP);
}

LabelPlace label_place_of_atom(const md_system_t& sys, size_t atom_idx) {
    return {
        .res_idx = md_system_residue_find_by_atom_idx(&sys, atom_idx),
        .part_idx = md_system_part_find_by_atom_idx(&sys, atom_idx),
        .atom_idx = (int)atom_idx,
    };
}

LabelPlace label_place_of_residue(const md_system_t& sys, int res_idx) {
    return {
        .res_idx = res_idx,
        .part_idx = res_idx >= 0 ? md_system_part_find_by_residue_idx(&sys, (size_t)res_idx) : -1,
    };
}

int label_place_chain(const md_system_t& sys, const LabelPlace& place) {
    if (place.res_idx < 0 || !script_chain_ids_tell_apart(sys)) return -1;
    return md_system_chain_find_by_residue_idx(&sys, (size_t)place.res_idx);
}

int label_polymer_position(const md_system_t& sys, int part_idx) {
    return part_idx >= 0 ? md_system_part_strand(&sys, (size_t)part_idx) : -1;
}

// The parts of the strand the part is a segment of, [beg, end), consecutive: the part alone where it is no segment
static md_urange_t strand_parts(const md_system_t& sys, size_t part_idx) {
    const int32_t strand = md_system_part_strand(&sys, part_idx);
    md_urange_t r = {(uint32_t)part_idx, (uint32_t)part_idx + 1};
    if (strand < 0) return r;
    while (r.beg > 0 && md_system_part_strand(&sys, r.beg - 1) == strand) --r.beg;
    while (r.end < md_system_part_count(&sys) && md_system_part_strand(&sys, r.end) == strand) ++r.end;
    return r;
}

// An atom of the place, which tells its molecule: its own, else its residue's first
static int place_atom(const md_system_t& sys, const LabelPlace& place) {
    if (place.atom_idx != -1) return place.atom_idx;
    if (place.res_idx != -1) return (int)md_system_residue_atom_range(&sys, place.res_idx).beg;
    return -1;
}

// ### LABELS ###

void label_append_residue_name(md_writer_i* w, const md_system_t& sys, int res_idx) {
    const md_str_t name = md_system_residue_name(&sys, res_idx);
    if (!md_str_empty(name)) {
        md_writef(w, MD_STR_FMT " %d", MD_STR_ARG(name), (int)md_system_residue_seq_id(&sys, res_idx));
    } else {
        md_writef(w, "residue %d", res_idx + 1);
    }
}

void label_append_atom_name(md_writer_i* w, const md_system_t& sys, size_t atom_idx) {
    md_str_t name = md_atom_name(&sys.atom, atom_idx);
    if (md_str_empty(name)) {
        const md_atomic_number_t z = md_atom_atomic_number(&sys.atom, atom_idx);
        if (z) name = md_atomic_number_symbol(z);
    }
    if (!md_str_empty(name)) {
        md_write_str(w, name);
    } else {
        md_writef(w, "atom %zu", atom_idx + 1);
    }
}

void label_append_fragment(md_writer_i* w, const md_system_t& sys, int32_t frag_idx) {
    const md_fragment_idx_t frag = (md_fragment_idx_t)frag_idx;
    const md_str_t name = md_system_fragment_name(&sys, frag);
    if (!md_str_empty(name)) {
        md_write_str(w, name);
    } else {
        md_write_cstr(w, md_fragment_kind_str(md_system_fragment_kind(&sys, frag)));
    }
}

// "chain A", the id the data gives the chain
static void label_append_chain(md_writer_i* w, const md_system_t& sys, int chain) {
    md_writef(w, "chain " MD_STR_FMT, MD_STR_ARG(md_system_chain_id(&sys, (size_t)chain)));
}

void label_append_place(md_writer_i* w, const md_system_t& sys, const LabelPlace& a, const LabelPlace* b) {
    const int chain_a = label_place_chain(sys, a);
    const int chain_b = b ? label_place_chain(sys, *b) : -1;
    const bool two_chains = b && chain_b != chain_a;
    const bool two_residues = b && b->res_idx != a.res_idx;

    if (a.res_idx != -1) {
        write_sep(w);
        label_append_residue_name(w, sys, a.res_idx);
        if (two_residues && !two_chains && b->res_idx != -1) {
            md_write_cstr(w, " / ");
            label_append_residue_name(w, sys, b->res_idx);
        }
    }
    if (chain_a != -1) {
        write_sep(w);
        label_append_chain(w, sys, chain_a);
    }
    if (two_chains && (b->res_idx != -1 || chain_b != -1)) {
        md_write_cstr(w, " / ");
        if (b->res_idx != -1) {
            label_append_residue_name(w, sys, b->res_idx);
            if (chain_b != -1) md_write_cstr(w, TOOLTIP_SEP);
        }
        if (chain_b != -1) {
            label_append_chain(w, sys, chain_b);
        }
    }
}

void label_residue(md_writer_i* w, const md_system_t& sys, int res_idx) {
    if (res_idx < 0) return;
    const LabelPlace place = label_place_of_residue(sys, res_idx);
    // Alone: no separator before it, whatever w holds
    label_append_residue_name(w, sys, res_idx);
    const int chain = label_place_chain(sys, place);
    if (chain != -1) {
        md_write_cstr(w, TOOLTIP_SEP);
        label_append_chain(w, sys, chain);
    }
}

void label_residue_pair(md_writer_i* w, const md_system_t& sys, int res_a, int res_b) {
    if (res_a < 0) return;
    if (res_b < 0 || res_b == res_a) {
        label_residue(w, sys, res_a);
        return;
    }
    const LabelPlace a = label_place_of_residue(sys, res_a);
    const LabelPlace b = label_place_of_residue(sys, res_b);
    const int chain_a = label_place_chain(sys, a);
    const int chain_b = label_place_chain(sys, b);
    label_append_residue_name(w, sys, res_a);
    if (chain_a == chain_b) {
        md_write_cstr(w, " / ");
        label_append_residue_name(w, sys, res_b);
        if (chain_a != -1) {
            md_write_cstr(w, TOOLTIP_SEP);
            label_append_chain(w, sys, chain_a);
        }
    } else {
        if (chain_a != -1) {
            md_write_cstr(w, TOOLTIP_SEP);
            label_append_chain(w, sys, chain_a);
        }
        md_write_cstr(w, " / ");
        label_residue(w, sys, res_b);
    }
}

void label_atom(md_writer_i* w, const md_system_t& sys, size_t atom_idx) {
    label_append_atom_name(w, sys, atom_idx);
    const md_residue_idx_t res = md_system_residue_find_by_atom_idx(&sys, atom_idx);
    if (res >= 0) {
        md_write_cstr(w, TOOLTIP_SEP);
        label_residue(w, sys, res);
    }
}

// The part's name and kind as part(name=, kind=) take them: "peptide", "Spike glycoprotein (peptide)"
static void label_append_part_name(md_writer_i* w, const md_system_t& sys, size_t part_idx) {
    const md_str_t name = md_vial_part_name(&sys, part_idx);
    const char* kind = md_vial_part_kind(&sys, part_idx);
    if (md_str_empty(name) || md_str_eq_cstr(name, kind)) {
        md_write_cstr(w, kind);
    } else {
        md_writef(w, MD_STR_FMT " (%s)", MD_STR_ARG(name), kind);
    }
}

void label_part(md_writer_i* w, const md_system_t& sys, size_t part_idx, script::Language lang) {
    const md_urange_t res = md_system_part_residue_range(&sys, part_idx);
    if (res.end - res.beg == 1) {
        label_residue(w, sys, (int)res.beg);
        return;
    }
    label_append_part_name(w, sys, part_idx);
    // A segment of a strand of several, by the numbers the file gives its first and last residue: "peptide 46-440"
    const md_urange_t segments = strand_parts(sys, part_idx);
    if (segments.end - segments.beg > 1) {
        md_writef(w, " %d-%d", (int)md_system_residue_seq_id(&sys, res.beg), (int)md_system_residue_seq_id(&sys, res.end - 1));
    }
    const LabelPlace place = label_place_of_residue(sys, res.beg < res.end ? (int)res.beg : -1);
    const int chain = label_place_chain(sys, place);
    md_write_cstr(w, TOOLTIP_SEP);
    if (chain != -1) {
        label_append_chain(w, sys, chain);
        return;
    }
    const int strand = label_polymer_position(sys, (int)part_idx);
    char buf[64];
    if (strand >= 0) script_print_position(buf, sizeof(buf), lang, "polymer", strand);
    else             script_print_position(buf, sizeof(buf), lang, "part", (int64_t)part_idx);
    md_write_cstr(w, buf);
}

void label_append_molecule_place(md_writer_i* w, const md_system_t& sys, size_t mol_idx, script::Language lang) {
    const md_molecule_t mol = md_system_molecule(&sys, mol_idx);
    if (mol.count == 0) return;

    // Its chains in the order its atoms are reached, the first two, where they tell anything apart
    int chains[2] = {-1, -1};
    size_t num_chains = 0;
    bool more = false;
    if (script_chain_ids_tell_apart(sys)) {
        md_residue_idx_t last_res = -1;
        for (size_t k = 0; k < mol.count; ++k) {
            const md_residue_idx_t r = md_system_residue_find_by_atom_idx(&sys, (size_t)md_molecule_atom(&mol, k));
            if (r < 0 || r == last_res) continue;
            last_res = r;
            const int c = md_system_chain_find_by_residue_idx(&sys, (size_t)r);
            if (c < 0 || (num_chains > 0 && chains[0] == c) || (num_chains > 1 && chains[1] == c)) continue;
            if (num_chains < 2) chains[num_chains++] = c;
            else more = true;
        }
    }
    write_sep(w);
    if (num_chains == 1) {
        label_append_chain(w, sys, chains[0]);
        return;
    }
    if (num_chains == 2) {
        md_writef(w, "chains " MD_STR_FMT ", " MD_STR_FMT "%s", MD_STR_ARG(md_system_chain_id(&sys, (size_t)chains[0])),
            MD_STR_ARG(md_system_chain_id(&sys, (size_t)chains[1])), more ? ", ..." : "");
        return;
    }
    // A molecule of one strand is the strand, as polymer[i] has it, its segments all of it; else the molecule by its
    // position
    const int part = md_system_part_find_by_atom_idx(&sys, (size_t)md_molecule_atom(&mol, 0));
    const int strand = label_polymer_position(sys, part);
    bool one_strand = false;
    if (strand >= 0) {
        const md_urange_t sp = strand_parts(sys, (size_t)part);
        const uint32_t beg = md_system_part_atom_range(&sys, sp.beg).beg;
        const uint32_t end = md_system_part_atom_range(&sys, sp.end - 1).end;
        one_strand = end - beg == mol.count;
    }
    char buf[64];
    if (one_strand) script_print_position(buf, sizeof(buf), lang, "polymer", strand);
    else            script_print_position(buf, sizeof(buf), lang, "molecule", (int64_t)mol_idx);
    md_write_cstr(w, buf);
}

void label_molecule(md_writer_i* w, const md_system_t& sys, size_t mol_idx, script::Language lang) {
    const md_molecule_t mol = md_system_molecule(&sys, mol_idx);
    if (mol.count == 0) return;
    const int part = md_system_part_find_by_atom_idx(&sys, (size_t)md_molecule_atom(&mol, 0));
    if (part >= 0) {
        const md_urange_t pa = md_system_part_atom_range(&sys, (size_t)part);
        if (pa.end - pa.beg == mol.count) {
            label_part(w, sys, (size_t)part, lang);
            return;
        }
    }
    const md_molecule_type_idx_t type = md_system_molecule_type_idx(&sys, mol_idx);
    const md_str_t name = type != -1 ? md_system_molecule_type_name(&sys, (size_t)type) : md_str_t{};
    if (!md_str_empty(name)) {
        md_write_str(w, name);
    } else if (part >= 0) {
        label_append_part_name(w, sys, (size_t)part);
    } else {
        md_write_cstr(w, "molecule");
    }
    label_append_molecule_place(w, sys, mol_idx, lang);
}

// The position of a part among the parts of its molecule, as molecule[m].part counts them: in the order of the system
static int part_in_molecule(const md_system_t& sys, int part, md_molecule_idx_t mol) {
    int k = 0;
    for (int p = 0; p < part; ++p) {
        const md_urange_t r = md_system_part_atom_range(&sys, (size_t)p);
        if (r.beg < r.end && md_system_molecule_find_by_atom_idx(&sys, r.beg) == mol) ++k;
    }
    return k;
}

void label_append_index(md_writer_i* w, const md_system_t& sys, const LabelPlace& place, script::Language lang) {
    const int atom = place_atom(sys, place);
    const md_molecule_idx_t mol = atom != -1 ? md_system_molecule_find_by_atom_idx(&sys, (size_t)atom) : -1;
    const bool vial = lang == script::Language::V2;

    if (place.res_idx != -1) script_write_position(w, lang, "residue", place.res_idx);
    const int32_t part = place.part_idx;

    // A segment of a strand: the strand, and the segment within it where it has several. In VIAL the part is written
    // within what it is of, polymer[0].part[1]; mdscript has no such path, and gives the system's part(2)
    const int strand = label_polymer_position(sys, part);
    if (strand >= 0) {
        const md_urange_t sp = strand_parts(sys, (size_t)part);
        const bool segment = sp.end - sp.beg > 1;
        if (vial) {
            md_writef(w, "%spolymer[%d]", writer_empty(w) ? "" : " ", strand);
            if (segment) md_writef(w, ".part[%u]", (uint32_t)part - sp.beg);
        } else {
            if (segment) script_write_position(w, lang, "part", part);
            script_write_position(w, lang, "polymer", strand);
        }
        return;
    }
    // Anything else of a molecule: the molecule, and the part within it where it is less (a glycan, a bonded ligand)
    if (mol == -1) return;
    bool narrower = false;
    if (part != -1) {
        const md_urange_t part_atoms = md_system_part_atom_range(&sys, (size_t)part);
        narrower = part_atoms.end - part_atoms.beg < md_system_molecule_atom_count(&sys, (size_t)mol);
    }
    if (vial) {
        md_writef(w, "%smolecule[%d]", writer_empty(w) ? "" : " ", (int)mol);
        if (narrower) md_writef(w, ".part[%d]", part_in_molecule(sys, part, mol));
    } else {
        if (narrower) script_write_position(w, lang, "part", part);
        script_write_position(w, lang, "molecule", mol);
    }
}

void label_append_index_pair(md_writer_i* w, script::Language lang, const char* kind, int64_t a, int64_t b) {
    if (lang == script::Language::V2) {
        md_writef(w, "%s%s[[%lld, %lld]]", writer_empty(w) ? "" : " ", strcmp(kind, "atom") ? kind : "particle", (long long)a, (long long)b);
    } else {
        script_write_position(w, lang, kind, a);
        script_write_position(w, lang, kind, b);
    }
}

// ### CONTEXT ###

void context_part_and_molecule_rows(TooltipLines* t, const md_system_t& sys, const LabelPlace& place) {
    md_str_t part_name = {};
    if (place.part_idx != -1) {
        const md_str_t name = md_vial_part_name(&sys, (size_t)place.part_idx);
        const char* kind = md_vial_part_kind(&sys, (size_t)place.part_idx);
        // Keyed as the selector which takes it, as the index row writes it: a strand by polymer(), the rest by part()
        const md_str_t key = label_polymer_position(sys, place.part_idx) >= 0 ? MD_STR_LIT("polymer") : MD_STR_LIT("part");
        if (md_str_empty(name) || md_str_eq_cstr(name, kind)) {
            tooltip_row(t, key, "%s", kind);
        } else {
            tooltip_row(t, key, MD_STR_FMT " (%s)", MD_STR_ARG(name), kind);
        }
        part_name = name;
    }
    const int atom = place_atom(sys, place);
    const md_molecule_idx_t mol = atom != -1 ? md_system_molecule_find_by_atom_idx(&sys, (size_t)atom) : -1;
    if (mol != -1) {
        const md_molecule_type_idx_t type = md_system_molecule_type_idx(&sys, (size_t)mol);
        const md_str_t name = type != -1 ? md_system_molecule_type_name(&sys, (size_t)type) : md_str_t{};
        if (!md_str_empty(name) && !md_str_eq(name, part_name)) {
            tooltip_row(t, MD_STR_LIT("molecule"), MD_STR_FMT, MD_STR_ARG(name));
        }
    }
}

void context_fragment_row(TooltipLines* t, const md_system_t& sys, size_t atom_idx) {
    const md_fragment_idx_t frag = md_system_fragment_find_by_atom_idx(&sys, atom_idx);
    if (frag == MD_FRAGMENT_NONE) return;

    md_str_writer_t sb = md_str_writer_create(t->alloc);
    label_append_fragment(&sb.w, sys, (int32_t)frag);

    const md_residue_idx_t own = md_system_residue_find_by_atom_idx(&sys, atom_idx);
    md_residue_idx_t res[4];
    const size_t num_res = md_system_fragment_residues(res, MD_COUNTOF(res), &sys, frag);
    size_t shown = 0;
    for (size_t i = 0; i < MD_MIN(num_res, MD_COUNTOF(res)); ++i) {
        if (res[i] == own) continue;
        sb += shown == 0 ? MD_STR_LIT(", with ") : MD_STR_LIT(", ");
        label_append_residue_name(&sb.w, sys, res[i]);
        shown += 1;
    }
    // Of more residues than were looked up (a residue of its own is among them)
    if (num_res > MD_COUNTOF(res)) {
        md_str_writer_fmt(&sb, " and %zu more", (size_t)(num_res - MD_COUNTOF(res)));
    }
    tooltip_row_list(t, MD_STR_LIT("fragment"), md_str_writer_to_str(&sb));
}

void context_residue_rows(TooltipLines* t, const md_system_t& sys, int res_idx) {
    const md_residue_kind_t  kind  = md_system_residue_kind(&sys, res_idx);
    const md_residue_flags_t flags = md_system_residue_flags(&sys, res_idx);
    const bool nucleotide = kind == MD_RESIDUE_KIND_NUCLEOTIDE;

    // Indexed by md_residue_kind_t, as residue(kind=) spells them
    static const char* kinds[] = { "other", "amino_acid", "nucleotide", "water", "ion", "lipid" };
    if ((size_t)kind < MD_COUNTOF(kinds)) tooltip_row(t, MD_STR_LIT("kind"), "%s", kinds[kind]);

    md_str_writer_t role = md_str_writer_create(t->alloc);
    if (flags & MD_RESIDUE_FLAG_TERMINAL_BEG) tooltip_list_add(&role, nucleotide ? "5_terminus" : "n_terminus");
    if (flags & MD_RESIDUE_FLAG_TERMINAL_END) tooltip_list_add(&role, nucleotide ? "3_terminus" : "c_terminus");
    tooltip_row_list(t, MD_STR_LIT("role"), md_str_writer_to_str(&role));

    md_str_writer_t gap = md_str_writer_create(t->alloc);
    if (flags & MD_RESIDUE_FLAG_BREAK_BEFORE) tooltip_list_add(&gap, "before");
    if (flags & MD_RESIDUE_FLAG_BREAK_AFTER)  tooltip_list_add(&gap, "after");
    tooltip_row_list(t, MD_STR_LIT("gap"), md_str_writer_to_str(&gap));

    if ((kind == MD_RESIDUE_KIND_AMINO_ACID || nucleotide) && !(flags & MD_RESIDUE_FLAG_RESOLVED)) {
        tooltip_row(t, MD_STR_LIT("resolved"), "False");
    }
}

void context_residue_what(TooltipLines* t, const md_system_t& sys, int res_idx) {
    if (res_idx < 0 || (size_t)res_idx >= sys.residue.count) return;
    md_str_writer_t title = md_str_writer_create(t->alloc);
    title += MD_STR_LIT("residue");
    label_append_place(&title.w, sys, label_place_of_residue(sys, res_idx));
    tooltip_title(t, "%s", md_str_writer_to_cstr(&title));
    context_residue_rows(t, sys, res_idx);
}

void context_residue_where(TooltipLines* t, const md_system_t& sys, int res_idx, script::Language lang) {
    if (res_idx < 0 || (size_t)res_idx >= sys.residue.count) return;
    const LabelPlace place = label_place_of_residue(sys, res_idx);
    const md_urange_t range = md_system_residue_atom_range(&sys, res_idx);
    tooltip_row(t, MD_STR_LIT("atoms"), "%u", range.end - range.beg);
    context_part_and_molecule_rows(t, sys, place);
    md_str_writer_t index = md_str_writer_create(t->alloc);
    label_append_index(&index.w, sys, place, lang);
    tooltip_row_list(t, MD_STR_LIT("index"), md_str_writer_to_str(&index));
}
