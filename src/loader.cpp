#include "loader.h"

#include <core/md_log.h>
#include <core/md_path.h>
#include <core/md_arena_allocator.h>

#include <md_io.h>
#include <md_lammps.h>
#include <md_system.h>
#include <md_run.h>
#include <md_attributes.h>
#include <task_system.h>

#if MD_HDF5
#include <md_vlx.h>
#endif

namespace loader {

static const md_io_format_info_t* info(LoaderType type) {
    return md_io_format_info((md_io_format_t)type);
}

static md_load_desc_t load_desc(const LoaderState& state, md_str_t run) {
    md_load_desc_t desc = {};
    desc.executor = task_system::executor();
    desc.format   = state.arg ? md_str_from_cstr(state.arg) : md_str_t{};
    desc.run      = run;
    return desc;
}

bool type_available(LoaderType type) {
    return md_io_format_available((md_io_format_t)type);
}

void init(LoaderState* state, md_str_t filepath, const md_system_t* sys) {
    MD_ASSERT(state);
    *state = { 0 };
    (void)sys;

    const md_io_format_t format = md_io_format_from_file(filepath);
    if (format == MD_IO_FORMAT_UNKNOWN || !md_io_format_available(format)) {
        MD_LOG_INFO("Could not determine loader type of file '" MD_STR_FMT "'", MD_STR_ARG(filepath));
        state->flags |= LoaderFlag_RequiresDialogue;
        return;
    }
    state->type  = (LoaderType)format;
    state->flags = info(state->type)->flags;

    // Perform special check if LAMMPS to see if we can identify the format
    if (state->type == LoaderType_LAMMPSDATA) {
        md_lammps_atom_format_t lammps_format = md_lammps_atom_format_from_file(filepath);
        if (lammps_format) {
            state->arg = md_lammps_atom_format_strings()[lammps_format];
        } else {
            MD_LOG_INFO("Could not determine LAMMPS atom format for file '" MD_STR_FMT "'", MD_STR_ARG(filepath));
            state->flags |= LoaderFlag_RequiresDialogue;
        }
    }
#if MD_HDF5
    // Send check to vlx to see if we can supplement the existing system with qm data
    if (state->type == LoaderType_VLX_H5 && sys && md_vlx_system_is_file_supplemental(sys, filepath)) {
        state->flags |= LoaderFlag_Supplemental;
    }
#endif
}

bool load(md_system_t* out_sys, md_system_state_t* out_state, md_str_t filepath, const LoaderState& state) {
    MD_ASSERT(out_sys);
    MD_ASSERT(out_state);

    const md_io_format_info_t* f = info(state.type);
    if (f->flags & LoaderFlag_Coordinates) {
        MD_LOG_ERROR("'" MD_STR_FMT "' holds coordinates only; they are loaded for a topology of their atoms (prmtop, psf)", MD_STR_ARG(filepath));
        return false;
    }
    if (!f->system_init) {
        if (f->publish_run) {
            // A trajectory is not loaded into the system: it is published as a run (publish_run).
            MD_LOG_ERROR("'" MD_STR_FMT "' is a trajectory; it is opened with publish_run, not loaded", MD_STR_ARG(filepath));
        }
        return false;
    }

    const md_load_desc_t desc = load_desc(state, {});
    if (!f->system_init(out_sys, out_state, filepath, &desc)) return false;

    if (f->flags & LoaderFlag_NeedsCoordinates) {
        if (!state.coordinates || !state.coordinates[0]) {
            MD_LOG_ERROR("'" MD_STR_FMT "' is a topology without coordinates; load a restart, a structure file or a trajectory of its atoms with it", MD_STR_ARG(filepath));
            return false;
        }
        // A restart, a structure file or a trajectory of its atoms. The topology's own box stands where that brings none
        if (!md_io_state_init_from_file(out_state, md_str_from_cstr(state.coordinates), out_sys->atom.count, &desc)) return false;
    }
    return true;
}

bool load_supplemental(md_system_t* out_sys, md_str_t filepath, const LoaderState& state, md_str_t run) {
    MD_ASSERT(out_sys);
    const md_io_format_info_t* f = info(state.type);
    if (!f->supplement) return false;
    const md_load_desc_t desc = load_desc(state, run);
    return f->supplement(out_sys, filepath, &desc);
}

md_str_t type_name(LoaderType type) {
    return info(type)->name;
}

md_str_t type_ext(LoaderType type) {
    return info(type)->ext;
}

LoaderFlags type_flags(LoaderType type) {
    return info(type)->flags;
}

bool publish_run(md_system_t* sys, md_str_t filepath, md_str_t run, LoaderFlags flags) {
    const md_io_format_t format = md_io_format_from_file(filepath);
    const md_io_format_info_t* f = md_io_format_info(format);
    md_load_desc_t desc = {};
    desc.executor = task_system::executor();
    desc.flags    = (flags & LoaderFlag_DisableCacheWrite) ? MD_LOAD_FLAG_DISABLE_CACHE_WRITE : MD_LOAD_FLAG_NONE;
    return f->publish_run ? f->publish_run(sys, filepath, run, &desc) : false;
}

LoaderType type_from_ext(md_str_t ext) {
    const md_io_format_t format = md_io_format_from_ext(ext);
    return md_io_format_available(format) ? (LoaderType)format : LoaderType_Undefined;
}

size_t atom_count(md_str_t filepath, const LoaderState& state) {
    const md_io_format_info_t* f = info(state.type);
    return f->atom_count ? f->atom_count(filepath) : 0;
}

}  // namespace loader
