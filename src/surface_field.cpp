#include <surface_field.h>
#include <density_cache.h>
#include <gostshyp.h>
#include <attribute_access.h>
#include <qm_placement.h>

#include <task_system.h>
#include <gfx/gl.h>
#include <gfx/gl_utils.h>

#include <md_system.h>
#include <md_attributes.h>
#include <md_gto.h>
#include <md_gto_int.h>
#include <md_gto_iso.h>
#include <md_qm.h>
#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_hash.h>
#include <core/md_log.h>
#include <core/md_os.h>

#include <imgui.h>
#include <implot.h>

#include <algorithm>
#include <atomic>
#include <memory>
#include <vector>
#include <float.h>
#include <math.h>
#include <string.h>

#define ANGSTROM_TO_BOHR_D 1.8897261246257702

// The spacing the electrostatic potential is sampled at, bohr. See surface_field_grid.
#define ESP_GRID_SPACING 0.4

// Screening of the QM density's gaussians: one whose potential cannot exceed this anywhere is
// dropped (hartree/e). That costs a few 1e-6 au on a molecule of tens of atoms and ~1e-4 au on C60
// (md_gto_int.h), against a spread of ~0.1 au over an isodensity surface, and drops a quarter to a
// third of the gaussians.
#define ESP_SCREENING_THRESHOLD 1.0e-6

static const md_str_t ESP_TOTAL_DENSITY_PATH    = MD_STR_INIT("orbital/total/density");
static const md_str_t ESP_ALPHA_DENSITY_PATH    = MD_STR_INIT("orbital/alpha/density");
static const md_str_t ESP_BETA_DENSITY_PATH     = MD_STR_INIT("orbital/beta/density");
static const md_str_t ESP_NUCLEAR_CHARGE_PATH   = MD_STR_INIT("qm/atom/nuclear_charge");
static const md_str_t ESP_MOLECULAR_CHARGE_PATH = MD_STR_INIT("vlx/molecular_charge");

// Read on the bits: viamd is built with fast math, where NAN need not compare as itself
static inline bool is_finite_f64(double v) {
    uint64_t u;
    md_memcpy(&u, &v, sizeof(u));
    return (u & 0x7FF0000000000000ull) != 0x7FF0000000000000ull;
}

// ---------------------------------------------------------------------------
// The kinds
// ---------------------------------------------------------------------------

static const SurfaceFieldKindInfo* kind_table() {
    // made once: the units are functions of md_unit
    static const SurfaceFieldKindInfo table[(int)SurfaceFieldKind::Count] = {
        // EmbeddingPotential
        { "Embedding Potential",     md_unit_div(md_unit_hartree(), md_unit_elementary_charge()), SurfaceFieldScale::Diverging,  COLOR_SCALE_COLORMAP_RDBU,    0.02 },
        // ElectrostaticPotential
        { "Electrostatic Potential", md_unit_div(md_unit_hartree(), md_unit_elementary_charge()), SurfaceFieldScale::Diverging,  COLOR_SCALE_COLORMAP_RDBU,    0.05 },
        // AverageLocalIonizationEnergy
        { "Local Ionization Energy", md_unit_hartree(),                                           SurfaceFieldScale::Sequential, COLOR_SCALE_COLORMAP_PLASMA,  0.5 },
        // LocalElectronAttachmentEnergy: never positive, 0 where nothing attracts; lowest (most reactive) dark, as above
        { "Local Electron Attachment Energy", md_unit_hartree(),                                  SurfaceFieldScale::Sequential, COLOR_SCALE_COLORMAP_PLASMA,  -0.01 },
        // DensityScaleLength: short (stiff) dark, long (soft) bright
        { "Density Scale Length",    md_unit_bohr_radius(),                                       SurfaceFieldScale::Sequential, COLOR_SCALE_COLORMAP_VIRIDIS, 1.0 },
        // GostshypWallPotential, the model potential: >= 0, nothing special but zero
        { "GOSTSHYP Model Potential", md_unit_hartree(),                                          SurfaceFieldScale::Sequential, COLOR_SCALE_COLORMAP_VIRIDIS, 0.1 },
        // GostshypEffectivePotential, the Fock contribution: repulsive outward, attractive inward of the tesserae: its sign is the physics
        { "GOSTSHYP Fock Contribution", md_unit_hartree(),                                       SurfaceFieldScale::Diverging,  COLOR_SCALE_COLORMAP_RDBU,    0.1 },
        // GostshypEnergyDensity: >= 0
        { "GOSTSHYP Energy Density", md_unit_div(md_unit_hartree(), md_unit_pow(md_unit_bohr_radius(), 3)), SurfaceFieldScale::Sequential, COLOR_SCALE_COLORMAP_VIRIDIS, 1.0e-4 },
        // ElectronDensity: >= 0, largest at the nuclei
        { "Electron Density",        md_unit_div(md_unit_elementary_charge(), md_unit_pow(md_unit_bohr_radius(), 3)), SurfaceFieldScale::Sequential, COLOR_SCALE_COLORMAP_VIRIDIS, 0.001 },
        // ElectronLocalization, LocalizedOrbitalLocator: in [0, 1]
        { "Electron Localization (ELF)",     md_unit_none(),                                      SurfaceFieldScale::Sequential, COLOR_SCALE_COLORMAP_VIRIDIS, 0.8, true },
        { "Localized Orbital Locator (LOL)", md_unit_none(),                                      SurfaceFieldScale::Sequential, COLOR_SCALE_COLORMAP_VIRIDIS, 0.5, true },
        // CpcmPotential: of the sign opposite to the molecule's own, a fraction of it
        { "C-PCM Reaction Potential", md_unit_div(md_unit_hartree(), md_unit_elementary_charge()), SurfaceFieldScale::Diverging,  COLOR_SCALE_COLORMAP_RDBU,    0.02 },
        // EmbeddingPotentialStandardError: >= 0, how uncertain the potential's average is
        { "Embedding Potential Standard Error", md_unit_div(md_unit_hartree(), md_unit_elementary_charge()), SurfaceFieldScale::Sequential, COLOR_SCALE_COLORMAP_VIRIDIS, 0.001 },
    };
    return table;
}

const SurfaceFieldKindInfo& surface_field_kind_info(SurfaceFieldKind kind) {
    const int k = (int)kind;
    MD_ASSERT(0 <= k && k < (int)SurfaceFieldKind::Count);
    return kind_table()[MD_CLAMP(k, 0, (int)SurfaceFieldKind::Count - 1)];
}

ColorScale surface_field_default_scale(SurfaceFieldKind kind) {
    const SurfaceFieldKindInfo& info = surface_field_kind_info(kind);
    ColorScale scale;
    scale.colormap   = info.colormap;
    scale.symmetric  = info.scale == SurfaceFieldScale::Diverging;
    scale.auto_range = true;
    // until the first values say otherwise, in the field's unit
    scale.range_beg  = scale.symmetric ? -0.05f : 0.0f;
    scale.range_end  = scale.symmetric ?  0.05f : 1.0f;
    // [0, 1] by definition: that is the range, whatever the values on a surface span
    if (info.unit_interval) scale.auto_range = false;
    return scale;
}

void surface_field_scale_for_kind(ColorScale* scale, SurfaceFieldKind from, SurfaceFieldKind to) {
    if (!scale) return;
    const SurfaceFieldKindInfo& next = surface_field_kind_info(to);
    scale->symmetric  = next.scale == SurfaceFieldScale::Diverging;
    scale->auto_range = !next.unit_interval;
    if (next.unit_interval) {
        scale->range_beg = 0.0f;
        scale->range_end = 1.0f;
    }
    if (scale->colormap == surface_field_kind_info(from).colormap) {
        scale->colormap = next.colormap;
    }
}

// ---------------------------------------------------------------------------
// Embedding potential: the environment's classical sites
// ---------------------------------------------------------------------------

// The charges of the system's atoms, NAN for an atom that has none
static const md_attribute_t* find_atom_charges(const md_system_t& sys) {
    const md_attribute_t* attr = md_attributes_find(&sys.attributes, MD_STR_LIT("atom/charge"));
    if (!attr || md_attribute_element_count(&attr->format) != md_system_atom_count(&sys)) {
        return nullptr;
    }
    return attr;
}

// The embedding potential is the environment's: the QM region is what the surfaces are drawn from,
// never a source of the field on them. A QM atom carries a charge too when the system came from a
// topology a QM calculation supplements (the force field's), and that charge sits inside the very
// surface it would colour, so the QM region excludes an atom whatever it carries.
static inline bool atom_in_environment(const md_system_t& sys, size_t i) {
    return !md_atom_is_qm(&sys.atom, i);
}

// Whether any atom is outside the QM region: what the 'environment' keyword requires as well
static bool has_environment(const md_system_t& sys) {
    const size_t num_atoms = md_system_atom_count(&sys);
    for (size_t i = 0; i < num_atoms; ++i) {
        if (atom_in_environment(sys, i)) return true;
    }
    return false;
}

// A per atom column of 'components' values in 'unit', or nothing when the system has none
static bool extract_atom_column(double* dst, const md_system_t& sys, md_str_t path, uint32_t components, md_unit_t unit) {
    const md_attribute_t* attr = md_attributes_find(&sys.attributes, path);
    const size_t num_atoms = md_system_atom_count(&sys);
    if (!attr || attr->format.components != components || md_attribute_value_count(&attr->format) != num_atoms) {
        return false;
    }
    const size_t n = num_atoms * components;
    return md_attribute_extract_f64(dst, n, &sys.attributes, attr, md_attribute_slice_all(), unit) == n;
}

// The dipoles a polarizable embedding induced on the environment's sites, over the system's atoms
// (md_vlx publishes them for a run that kept them): zero on a site that is not polarizable, NAN on
// the QM atoms. Part of the embedding potential - the QM region's Fock operator has the field of
// the induced dipoles in it beside that of the charges, as bare point dipoles - so they are added to
// the sites' permanent dipoles rather than offered as a field of their own: the permanent part alone
// is not a potential the QM density was ever in, and not that of a non-polarizable run either.
static const md_str_t EMBEDDING_INDUCED_DIPOLE_PATH = MD_STR_INIT("atom/induced_dipole");

// Environment sites whose `components` values in `path` are finite and not all zero; 0 without the column
static size_t count_environment_sites(const md_system_t& sys, double* scratch, md_str_t path, uint32_t components, md_unit_t unit) {
    if (!extract_atom_column(scratch, sys, path, components, unit)) {
        return 0;
    }
    const size_t num_atoms = md_system_atom_count(&sys);
    size_t count = 0;
    for (size_t i = 0; i < num_atoms; ++i) {
        if (!atom_in_environment(sys, i)) continue;
        const double* v = scratch + (size_t)components * i;
        bool finite = true, nonzero = false;
        for (uint32_t k = 0; k < components; ++k) {
            finite  &= is_finite_f64(v[k]);
            nonzero |= v[k] != 0.0;
        }
        count += finite && nonzero;
    }
    return count;
}

SurfaceFieldEmbeddingContent surface_field_embedding_content(const md_system_t& sys) {
    SurfaceFieldEmbeddingContent c = {};
    const size_t num_atoms = md_system_atom_count(&sys);
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    double* scratch = (double*)md_temp_alloc(temp, sizeof(double) * 6 * MD_MAX(num_atoms, (size_t)1));
    const md_unit_t e_bohr  = md_unit_elementary_charge_bohr();
    const md_unit_t e_bohr2 = md_unit_mul(md_unit_elementary_charge(), md_unit_pow(md_unit_bohr_radius(), 2));
    c.charges        = count_environment_sites(sys, scratch, MD_STR_LIT("atom/charge"),        1, md_unit_elementary_charge());
    c.dipoles        = count_environment_sites(sys, scratch, MD_STR_LIT("atom/dipole"),        3, e_bohr);
    c.quadrupoles    = count_environment_sites(sys, scratch, MD_STR_LIT("atom/quadrupole"),    6, e_bohr2);
    c.induced        = count_environment_sites(sys, scratch, EMBEDDING_INDUCED_DIPOLE_PATH, 3, e_bohr);
    c.polarizable    = count_environment_sites(sys, scratch, MD_STR_LIT("atom/polarizability"), 1, md_unit_none());
    return c;
}

// The environment's classical sites as points with their charge, and their dipole and quadrupole
// where the potential has them. A site's dipole is its permanent one and the one induced on it.
struct EmbeddingSites {
    std::vector<float>    xyz;      // bohr
    std::vector<double>   charge;
    std::vector<double>   dipole;   // empty when no site has one
    std::vector<double>   quad;     // empty when no site has one
    std::vector<uint32_t> atom;     // the atom each site is
    size_t count() const { return charge.size(); }
};

static bool collect_embedding_sites(EmbeddingSites* out, const SurfaceFieldDesc& desc) {
    const md_system_t& sys = *desc.sys;
    const md_attribute_t* attr = find_atom_charges(sys);
    const size_t num_atoms = md_system_atom_count(&sys);
    if (!attr || !desc.state || desc.state->num_atoms < num_atoms || !desc.state->xyz) {
        return false;
    }
    const md_system_state_t& state = *desc.state;

    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };

    double* q = (double*)md_temp_alloc(temp, sizeof(double) * num_atoms);
    if (md_attribute_extract_f64(q, num_atoms, &sys.attributes, attr, md_attribute_slice_all(), md_unit_elementary_charge()) != num_atoms) {
        return false;
    }
    double* mu = (double*)md_temp_alloc(temp, sizeof(double) * 3 * num_atoms);
    double* Q  = (double*)md_temp_alloc(temp, sizeof(double) * 6 * num_atoms);
    const md_unit_t e_bohr2 = md_unit_mul(md_unit_elementary_charge(), md_unit_pow(md_unit_bohr_radius(), 2));
    double* mu_ind = (double*)md_temp_alloc(temp, sizeof(double) * 3 * num_atoms);
    const bool has_mu  = extract_atom_column(mu, sys, MD_STR_LIT("atom/dipole"),     3, md_unit_elementary_charge_bohr());
    const bool has_ind = extract_atom_column(mu_ind, sys, EMBEDDING_INDUCED_DIPOLE_PATH, 3, md_unit_elementary_charge_bohr());
    const bool has_Q   = extract_atom_column(Q,  sys, MD_STR_LIT("atom/quadrupole"), 6, e_bohr2);

    const bool has_dipole = has_mu || has_ind;
    EmbeddingSites& s = *out;
    s = EmbeddingSites{};
    s.xyz.reserve(3 * num_atoms);
    s.charge.reserve(num_atoms);
    s.atom.reserve(num_atoms);
    if (has_dipole) s.dipole.reserve(3 * num_atoms);
    if (has_Q)      s.quad.reserve(6 * num_atoms);
    for (size_t i = 0; i < num_atoms; ++i) {
        // An atom of the QM region is not a site, whatever it carries
        if (!atom_in_environment(sys, i)) continue;
        // An atom with no charge at all (NAN) is not a site; a site is one whatever it carries, as an
        // expansion point can have a dipole or a quadrupole and no charge
        if (!is_finite_f64(q[i])) continue;
        bool any = q[i] != 0.0;
        double m[9] = {};
        for (int k = 0; has_mu && k < 3; ++k) m[k]     = is_finite_f64(mu[3 * i + k]) ? mu[3 * i + k] : 0.0;
        for (int k = 0; has_ind && k < 3; ++k) m[k]   += is_finite_f64(mu_ind[3 * i + k]) ? mu_ind[3 * i + k] : 0.0;
        for (int k = 0; has_Q  && k < 6; ++k) m[3 + k] = is_finite_f64(Q[6 * i + k])  ? Q[6 * i + k]  : 0.0;
        for (int k = 0; k < 9; ++k) any |= m[k] != 0.0;
        if (!any) continue;

        s.xyz.push_back((float)(state.xyz[i].x * ANGSTROM_TO_BOHR_D));
        s.xyz.push_back((float)(state.xyz[i].y * ANGSTROM_TO_BOHR_D));
        s.xyz.push_back((float)(state.xyz[i].z * ANGSTROM_TO_BOHR_D));
        s.charge.push_back(q[i]);
        if (has_dipole) s.dipole.insert(s.dipole.end(), m, m + 3);
        if (has_Q)      s.quad.insert(s.quad.end(), m + 3, m + 9);
        s.atom.push_back((uint32_t)i);
    }
    return s.count() > 0;
}

// The charge distribution of the sites idx[0, n) of s, of all of them when idx is null. far_field_theta: of
// md_gto_int_charges_desc_t, 0 for none (every site summed at every point)
static bool embedding_charges_of(md_gto_int_charges_t* out, const EmbeddingSites& s, const uint32_t* idx, size_t n, double far_field_theta,
                                 md_allocator_i* alloc) {
    if (!idx) n = s.count();
    if (n == 0) return false;
    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    MD_DEFER { md_temp_end(temp); };
    float*  xyz    = (float*)md_temp_alloc(temp, sizeof(float) * 3 * n);
    double* charge = (double*)md_temp_alloc(temp, sizeof(double) * n);
    double* dipole = s.dipole.empty() ? nullptr : (double*)md_temp_alloc(temp, sizeof(double) * 3 * n);
    double* quad   = s.quad.empty()   ? nullptr : (double*)md_temp_alloc(temp, sizeof(double) * 6 * n);
    for (size_t k = 0; k < n; ++k) {
        const size_t i = idx ? idx[k] : k;
        md_memcpy(xyz + 3 * k, &s.xyz[3 * i], sizeof(float) * 3);
        charge[k] = s.charge[i];
        if (dipole) md_memcpy(dipole + 3 * k, &s.dipole[3 * i], sizeof(double) * 3);
        if (quad)   md_memcpy(quad + 6 * k, &s.quad[6 * i], sizeof(double) * 6);
    }
    md_gto_int_charges_desc_t cd = {};
    cd.point_xyz        = xyz;
    cd.point_charge     = charge;
    cd.num_points       = n;
    cd.point_dipole     = dipole;
    cd.point_quadrupole = quad;
    cd.far_field_theta  = far_field_theta;
    return md_gto_int_charges_init(out, &cd, alloc);
}

static bool build_embedding_charges(md_gto_int_charges_t* out, const SurfaceFieldDesc& desc, md_allocator_i* alloc) {
    EmbeddingSites s;
    // an environment can be tens of thousands of sites
    return collect_embedding_sites(&s, desc) && embedding_charges_of(out, s, nullptr, 0, MD_GTO_INT_FAR_FIELD_THETA, alloc);
}

// ---------------------------------------------------------------------------
// The standard error of an environment of samples (SurfaceFieldKind::EmbeddingPotentialStandardError)
// ---------------------------------------------------------------------------

// Which sample a site is of (md_vlx), NAN for the QM atoms
static const md_str_t EMBEDDING_SAMPLE_PATH = MD_STR_INIT("atom/embedding_sample");

static bool embedding_samples_available(const md_system_t& sys) {
    const md_attribute_t* attr = md_attributes_find(&sys.attributes, EMBEDDING_SAMPLE_PATH);
    return attr && attr->format.components == 1 && md_attribute_value_count(&attr->format) == md_system_atom_count(&sys);
}

size_t surface_field_embedding_samples(const md_system_t& sys) {
    if (!embedding_samples_available(sys)) return 0;
    const size_t num_atoms = md_system_atom_count(&sys);
    std::vector<double> sample(num_atoms);
    const md_attribute_t* attr = md_attributes_find(&sys.attributes, EMBEDDING_SAMPLE_PATH);
    if (md_attribute_extract_f64(sample.data(), num_atoms, &sys.attributes, attr, md_attribute_slice_all(), md_unit_none()) != num_atoms) {
        return 0;
    }
    double top = -1.0;
    for (double v : sample) {
        if (is_finite_f64(v)) top = MD_MAX(top, v);
    }
    return top < 0.0 ? 0 : (size_t)top + 1;
}

// The charge distribution of each sample's sites, as the file weights them: the samples equally, 1/N each, so that
// all of them together are the average (md_vlx, pe_frame_total.py). Sample k's own potential is then N times its
// sites'. A sample whose sites all carry nothing has none, and a potential of zero.
struct EmbeddingSamples {
    std::vector<md_gto_int_charges_t> sets;     // [N]
    std::vector<uint8_t>              has;      // [N] whether sets[k] was made
    uint64_t                          work = 0; // per point, of all of them
};

static void samples_destroy(EmbeddingSamples* e) {
    if (!e) return;
    md_allocator_i* heap = md_get_heap_allocator();
    for (size_t k = 0; k < e->sets.size(); ++k) {
        if (e->has[k]) md_gto_int_charges_free(&e->sets[k], heap);
    }
    delete e;
}

static EmbeddingSamples* build_embedding_samples(const SurfaceFieldDesc& desc) {
    const md_system_t& sys = *desc.sys;
    if (!embedding_samples_available(sys)) return nullptr;
    EmbeddingSites s;
    if (!collect_embedding_sites(&s, desc)) return nullptr;
    const size_t num_atoms = md_system_atom_count(&sys);
    std::vector<double> sample(num_atoms);
    const md_attribute_t* attr = md_attributes_find(&sys.attributes, EMBEDDING_SAMPLE_PATH);
    if (md_attribute_extract_f64(sample.data(), num_atoms, &sys.attributes, attr, md_attribute_slice_all(), md_unit_none()) != num_atoms) {
        return nullptr;
    }
    // The sites by sample (a counting sort): sample k's are by[beg[k], beg[k+1])
    size_t num = 0;
    std::vector<uint32_t> of(s.count());
    for (size_t i = 0; i < s.count(); ++i) {
        const double v = sample[s.atom[i]];
        if (!is_finite_f64(v) || v < 0.0 || v != (double)(uint32_t)v) {
            MD_LOG_ERROR("Embedding Potential Standard Error: site %u is of no sample", s.atom[i]);
            return nullptr;
        }
        of[i] = (uint32_t)v;
        num = MD_MAX(num, (size_t)of[i] + 1);
    }
    if (num < 2) {
        MD_LOG_ERROR("Embedding Potential Standard Error: the environment is one sample, of which there is no spread");
        return nullptr;
    }
    std::vector<uint32_t> beg(num + 1, 0), by(s.count());
    for (uint32_t k : of) beg[k + 1] += 1;
    for (size_t k = 0; k < num; ++k) beg[k + 1] += beg[k];
    std::vector<uint32_t> at(beg.begin(), beg.end() - 1);
    for (size_t i = 0; i < s.count(); ++i) by[at[of[i]]++] = (uint32_t)i;

    EmbeddingSamples* e = new EmbeddingSamples();
    e->sets.resize(num);
    e->has.assign(num, 0);
    // Each sample summed site by site, without a far field: a frame of a solvent shell is a few thousand sites, and at
    // the points of a QM surface 2-15 Angstrom from them md_gto_int's far field (theta 0.4) costs ~120 us a point where
    // the sum costs ~13 (4700 point charges and dipoles, one thread) - its tree pays off for many more sites
    md_allocator_i* heap = md_get_heap_allocator();
    for (size_t k = 0; k < num; ++k) {
        md_memset(&e->sets[k], 0, sizeof(md_gto_int_charges_t));
        if (embedding_charges_of(&e->sets[k], s, by.data() + beg[k], beg[k + 1] - beg[k], 0.0, heap)) {
            e->has[k] = 1;
            e->work += md_gto_int_charges_work_per_point(&e->sets[k]);
        }
    }
    MD_LOG_DEBUG("Embedding Potential Standard Error: %zu samples of %zu sites", num, s.count());
    return e;
}

// The standard error at the points: each sample's potential phi_k = N v_k (v_k that of its sites as weighted, 1/N),
// their variance s^2 = sum (phi_k - mean)^2 / (N - 1), and s / sqrt(N). Of v: var(phi) = N^2 var(v), so
// var(phi) / N = N var(v). In double, from the sums of v and v^2 over the samples: the snapshots spread about as much
// as their mean is large, which leaves nearly all of double's digits.
static void samples_evaluate(double* out, const float* xyz, size_t n, const EmbeddingSamples* e) {
    const double N = (double)e->sets.size();
    double sum[8], sq[8], v[8];
    for (size_t b = 0; b < n; b += 8) {
        const size_t m = MD_MIN(n - b, (size_t)8);
        for (size_t i = 0; i < m; ++i) sum[i] = sq[i] = 0.0;
        for (size_t k = 0; k < e->sets.size(); ++k) {
            if (!e->has[k]) continue;   // a potential of zero
            md_gto_int_potential_xyz(v, NULL, xyz + 3 * b, m, 0, &e->sets[k]);
            for (size_t i = 0; i < m; ++i) {
                sum[i] += v[i];
                sq[i]  += v[i] * v[i];
            }
        }
        for (size_t i = 0; i < m; ++i) {
            const double mean = sum[i] / N;
            const double var  = MD_MAX(0.0, (sq[i] - N * mean * mean) / (N - 1.0));
            out[b + i] = sqrt(N * var);
        }
    }
}

// ---------------------------------------------------------------------------
// Electrostatic potential: the QM region's nuclei and electron density
// ---------------------------------------------------------------------------

// The total density; or, where the calculation has no beta channel and md_qm publishes no total, the
// alpha density, which then carries the whole occupation.
// The ground state density the ESP is of: the total, or alpha's for a file of one channel; empty without orbitals.
// Names the orbitals are read under (md_qm_density_factors_available), not attributes.
static md_str_t find_esp_density(const md_system_t& sys) {
    if (md_qm_density_factors_available(&sys, ESP_TOTAL_DENSITY_PATH)) return ESP_TOTAL_DENSITY_PATH;
    if (!md_attributes_find(&sys.attributes, MD_STR_LIT("orbital/beta/coefficient")) && md_qm_density_factors_available(&sys, ESP_ALPHA_DENSITY_PATH)) {
        return ESP_ALPHA_DENSITY_PATH;
    }
    return md_str_t{};
}

static bool esp_available(const md_system_t& sys) {
    return md_attributes_find(&sys.attributes, MD_STR_LIT("basis/shell/atom_index")) != nullptr &&
           md_attributes_find(&sys.attributes, MD_STR_LIT("basis/primitive/exponent")) != nullptr &&
           md_attributes_find(&sys.attributes, ESP_NUCLEAR_CHARGE_PATH) != nullptr &&
           find_esp_density(sys).len > 0;
}

// The nuclear charges are what the readers publish as qm/atom/nuclear_charge: the effective ones where
// the format states them (TREXIO), the atomic numbers where it does not. A calculation with effective
// core potentials read from a format of the second kind leaves the density short of the core
// electrons the atomic numbers count, and the potential off by a long range Q / r - on a molecule
// with one iodine, 46 e / r. That cannot be corrected here, only noticed: the net charge of nuclei
// and density against the molecular charge the calculation states, and failing that against what a
// molecule plausibly carries.
static void esp_check_net_charge(const md_gto_int_charges_t* q, const md_system_t& sys) {
    const double Q = md_gto_int_charges_moments(q, nullptr).charge;

    double stated = 0.0;
    bool has_stated = false;
    if (const md_attribute_t* attr = md_attributes_find(&sys.attributes, ESP_MOLECULAR_CHARGE_PATH)) {
        has_stated = md_attribute_extract_f64(&stated, 1, &sys.attributes, attr, md_attribute_slice_all(), md_unit_none()) == 1 && is_finite_f64(stated);
    }

    // Said once per distinct mismatch, not on every frame of a trajectory (main thread only)
    static double last_reported = NAN;
    const bool mismatch = has_stated ? fabs(Q - stated) > 0.05 : (fabs(Q) > 3.5 || fabs(Q - round(Q)) > 0.05);
    if (mismatch && is_finite_f64(last_reported) && fabs(Q - last_reported) < 1.0e-3) {
        MD_LOG_DEBUG("Electrostatic potential: net charge of nuclei and density %.4f e (reported before)", Q);
        return;
    }
    if (mismatch) last_reported = Q;

    if (has_stated && fabs(Q - stated) > 0.05) {
        MD_LOG_INFO("Electrostatic potential: the nuclei and the electron density add up to %.2f e, and the calculation states a charge of %.0f e. "
                    "With effective core potentials the file does not state, the nuclear charges count core electrons the density does not have, and the potential is off by the difference over r.",
                    Q, stated);
    } else if (!has_stated && (fabs(Q) > 3.5 || fabs(Q - round(Q)) > 0.05)) {
        MD_LOG_INFO("Electrostatic potential: the nuclei and the electron density add up to %.2f e. "
                    "If the calculation used effective core potentials the file does not state, the nuclear charges count core electrons the density does not have, and the potential is off by the difference over r.",
                    Q);
    } else {
        MD_LOG_DEBUG("Electrostatic potential: net charge of nuclei and density %.4f e", Q);
    }
}

// The QM region as a charge distribution: the basis and the density over it, and the nuclei at the
// basis atoms with their nuclear charges. Positions are the caller's (desc.basis_atom_xyz).
static bool build_esp_charges(md_gto_int_charges_t* out, const SurfaceFieldDesc& desc, md_allocator_i* alloc) {
    const md_system_t& sys = *desc.sys;

    md_temp_scope_t temp = md_temp_begin_avoid(alloc);
    MD_DEFER { md_temp_end(temp); };

    md_gto_basis_t basis = {};
    if (!md_gto_basis_extract_attributes(&basis, &sys.attributes, md_temp_allocator(temp))) {
        MD_LOG_ERROR("Electrostatic potential: the system publishes no usable basis");
        return false;
    }
    const size_t num_atoms = md_gto_basis_num_atoms(&basis);
    const size_t num_ao    = md_gto_basis_num_ao(&basis);
    if (!desc.basis_atom_xyz || desc.num_basis_atoms < num_atoms) {
        MD_LOG_ERROR("Electrostatic potential: the basis spans %zu atoms and %zu positions were given", num_atoms, desc.num_basis_atoms);
        return false;
    }

    const md_str_t d_path = find_esp_density(sys);
    if (!d_path.len) {
        MD_LOG_ERROR("Electrostatic potential: no ground state density");
        return false;
    }
    // Its tiles (density_cache.h): built from its orbitals once, kept while they and the atoms' places hold. On a
    // worker thread: their loops on the task pool.
    const std::shared_ptr<const DensityTiles> D = density_cache_tiles(desc.density_cache, sys, d_path, nullptr, &basis, desc.basis_atom_xyz[0].elem,
                                                                      sizeof(md_float3_t));
    if (!D) {
        MD_LOG_ERROR("Electrostatic potential: no orbitals for '" MD_STR_FMT "' over the %zu atomic orbitals of the basis", MD_STR_ARG(d_path), num_ao);
        return false;
    }

    // The nuclear charges are of the QM atoms, which is what the basis' atom indices are too
    const md_attribute_t* z_attr = md_attributes_find(&sys.attributes, ESP_NUCLEAR_CHARGE_PATH);
    const size_t num_z = z_attr ? md_attribute_element_count(&z_attr->format) : 0;
    if (num_z < num_atoms) {
        MD_LOG_ERROR("Electrostatic potential: the basis spans %zu atoms and '" MD_STR_FMT "' holds %zu", num_atoms, MD_STR_ARG(ESP_NUCLEAR_CHARGE_PATH), num_z);
        return false;
    }
    double* Z = (double*)md_temp_alloc(temp, sizeof(double) * num_z);
    if (!Z || md_attribute_extract_f64(Z, num_z, &sys.attributes, z_attr, md_attribute_slice_all(), md_unit_elementary_charge()) != num_z) {
        return false;
    }

    md_gto_int_charges_desc_t cd = {};
    cd.basis            = &basis;
    cd.atom_xyz         = desc.basis_atom_xyz[0].elem;
    cd.atom_xyz_stride  = sizeof(md_float3_t);
    cd.dmat             = &D->dm;
    cd.density_scale    = -1.0;
    cd.point_xyz        = desc.basis_atom_xyz[0].elem;
    cd.point_xyz_stride = sizeof(md_float3_t);
    cd.point_charge     = Z;
    cd.num_points       = num_atoms;
    cd.threshold        = ESP_SCREENING_THRESHOLD;
    // Beyond the reach of its gaussians, a part of the density is its multipole expansion: on a
    // 1152 atom protein ~25x less work per point near its surface, within ~5e-5 au of the exact sum
    // (md_gto_int.h). Without it every gaussian is evaluated at every point, ~12 M steps a point there.
    cd.far_field_theta  = MD_GTO_INT_FAR_FIELD_THETA;
    if (!md_gto_int_charges_init(out, &cd, alloc)) {
        MD_LOG_ERROR("Electrostatic potential: could not build the charge distribution");
        return false;
    }
    esp_check_net_charge(out, sys);
    return true;
}

// ---------------------------------------------------------------------------
// Orbital ratios: the local ionization and electron attachment energies
// ---------------------------------------------------------------------------
// Both are a ratio of two orbital densities, num(r) / rho(r), as md_gto_iso product fields. On the CPU they are
// evaluated at the points (md_gto_iso_field_evaluate), on the GPU as the two fields of one set
// (md_gto_iso_gpu_evaluate_launch), and the ratio is taken on the host.
//   average local ionization energy   I(r) = sum n |e| |phi|^2 / sum n |phi|^2 over the occupied orbitals
//                                     (md_qm_alie_orbitals): the same orbitals, weighted two ways
//   local electron attachment energy  E(r) = sum (1 - n) e |phi|^2 over the bound virtual spin orbitals
//                                     (md_qm_attachment_orbitals) / the ground state density
//
// Where the density is next to nothing the ratio is of two vanishing sums and means nothing in a gaussian basis
// (the tails are the diffuse primitives'; virtuals are more diffuse than the occupied orbitals, and E(r) runs
// away below the floor). There the value is the kind's own: |e_HOMO| for I(r), the bound it never goes below,
// and 0 for E(r), no attraction counted. A surface the field colours is an isodensity surface in practice,
// rho ~1e-3, far above this.
#define RATIO_RHO_FLOOR 1.0e-10

// The density scale length rho / |grad rho| is taken the same way, from the density field alone with its gradient:
// no numerator (num is NULL). It is infinite where the gradient vanishes, which on a surface happens only where it
// passes through a critical point of the density: capped there (bohr), far beyond what a surface has (0.3 - 1 bohr on
// an isodensity surface of 0.001 au). 0 where rho is below RATIO_RHO_FLOOR.
#define SCALE_LENGTH_MAX 100.0

struct OrbitalRatio {
    md_gto_basis_t      basis = {};         // from the heap: the fields and the GPU set are made of it
    float*              atom_xyz = nullptr; // bohr, packed, one per basis atom
    size_t              num_atoms = 0;
    md_gto_iso_field_t* rho = nullptr;      // the denominator: the electron density
    md_gto_iso_field_t* num = nullptr;      // the numerator, hartree times density; NULL for the scale length
    size_t              num_orbitals = 0;   // in the numerator (the scale length: in the density)
    double              floor_value = 0.0;  // where rho is below RATIO_RHO_FLOOR, hartree
    std::shared_ptr<const void> rho_tiles;  // what rho's hint on the device points at (SurfaceFieldDesc.gpu_density_tiles):
                                            // held while the ratio, and so every set of it, lives; let go of on the main thread
    // Of more than DENSITY_FIELD_PRODUCTS_MAX orbitals the fields are of tiles (total_density_field), which they read
    std::shared_ptr<const DensityTiles> rho_host;   // the total density's
    std::shared_ptr<const DensityTiles> num_host;   // the ionization energy's numerator (md_qm_alie_dmat_build)
    std::shared_ptr<const void> num_tiles;  // the numerator's on the device (DensityGpuTiles, its upload): held as rho_tiles
};

// The density scale length: rho / |grad rho| of the density field, without a numerator
static inline bool ratio_is_scale_length(const OrbitalRatio* a) {
    return a && !a->num;
}

static inline float scale_length_value(double rho, double g2) {
    return (float)md_qm_density_scale_length(rho, g2, RATIO_RHO_FLOOR, SCALE_LENGTH_MAX);
}

static inline bool basis_published(const md_system_t& sys) {
    return md_attributes_find(&sys.attributes, MD_STR_LIT("basis/shell/atom_index")) != nullptr &&
           md_attributes_find(&sys.attributes, MD_STR_LIT("basis/primitive/exponent")) != nullptr;
}

static inline float ratio_value(double num, double rho, double floor_value) {
    return rho > RATIO_RHO_FLOOR ? (float)(num / rho) : (float)floor_value;
}

static void ratio_destroy(OrbitalRatio* a) {
    if (!a) return;
    md_allocator_i* heap = md_get_heap_allocator();
    if (a->rho) md_gto_iso_field_destroy(a->rho);
    if (a->num) md_gto_iso_field_destroy(a->num);
    md_gto_basis_free(&a->basis, heap);
    free(a->atom_xyz);
    delete a;
}

#if MD_ENABLE_GPU
// A field's tiles uploaded on stream for the field to read (md_gto_iso_field_set_gpu_dmat), destroyed on gl_stream when
// let go of (on the main thread: DensityGpuTiles)
static std::shared_ptr<const void> field_tiles_upload(md_gto_iso_field_t* f, const std::shared_ptr<const DensityTiles>& host, md_gpu_stream_t stream,
                                                      md_gpu_stream_t gl_stream) {
    std::shared_ptr<DensityGpuTiles> g = std::make_shared<DensityGpuTiles>();
    g->dm = md_gto_gpu_dmat_upload(stream, &host->dm);
    if (!g->dm) return nullptr;
    g->src = host;
    g->stream = gl_stream;
    md_gto_iso_field_set_gpu_dmat(f, g->dm);
    return g;
}

// What the ratio's fields read on the device, which a set of a field of tiles needs: the density's tiles given (their
// copy every GPU path reads) where they hold at the ratio's atoms, else, where the density is of tiles, its own upload;
// the numerator's upload where it is of tiles. Uploads on stream (the task's, or the GL thread's: none without it),
// destroyed on gl_stream when the ratio goes.
static void ratio_gpu_tiles(OrbitalRatio* a, const std::shared_ptr<const DensityGpuTiles>& given, md_gpu_stream_t stream, md_gpu_stream_t gl_stream) {
    if (!a->rho_tiles && given && given->dm && md_gto_gpu_dmat_pattern_valid(given->dm, a->atom_xyz, 0)) {
        md_gto_iso_field_set_gpu_dmat(a->rho, given->dm);
        a->rho_tiles = given;
    }
    if (!stream || !gl_stream) return;
    if (!a->rho_tiles && a->rho_host) a->rho_tiles = field_tiles_upload(a->rho, a->rho_host, stream, gl_stream);
    if (!a->num_tiles && a->num_host) a->num_tiles = field_tiles_upload(a->num, a->num_host, stream, gl_stream);
}
#endif

// Rows and weights handed out by md_qm, freed together
struct OrbitalRows {
    double* rows = nullptr;
    double* w = nullptr;
    size_t  count = 0;
    size_t  num_ao = 0;
};

static void rows_free(OrbitalRows* r) {
    md_allocator_i* heap = md_get_heap_allocator();
    if (r->rows) md_free(heap, r->rows, sizeof(double) * r->count * r->num_ao);
    if (r->w)    md_free(heap, r->w, sizeof(double) * r->count);
    *r = OrbitalRows{};
}

// The ground state's total density over basis at atom_xyz (bohr, packed, one per basis atom), as a field: of its
// orbitals' products (md_gto_iso_field_create_products) up to DENSITY_FIELD_PRODUCTS_MAX of them, else of its tiles
// (md_gto_iso_field_create_dmat), into *out_tiles, which the field reads for as long as it lives: prefer where they hold
// at these positions (the tiles a copy on the device is of, which a GPU set of the field then reads), else the cache's
// (null: built for it). A protein's occupied orbitals are then never all held. The orbitals into *out_count. NULL
// without the density.
static md_gto_iso_field_t* total_density_field(size_t* out_count, std::shared_ptr<const DensityTiles>* out_tiles, const md_gto_basis_t& basis,
                                               const float* atom_xyz, const md_system_t& sys, DensityCache* cache,
                                               std::shared_ptr<const DensityTiles> prefer) {
    md_allocator_i* heap = md_get_heap_allocator();
    const size_t num_ao = md_gto_basis_num_ao(&basis);
    *out_count = md_qm_density_factor_count(&sys, ESP_TOTAL_DENSITY_PATH, nullptr, nullptr);
    if (*out_count == 0) return nullptr;
    if (*out_count > DENSITY_FIELD_PRODUCTS_MAX) {
        std::shared_ptr<const DensityTiles> t = prefer && prefer->dm.num_ao == num_ao && md_gto_dmat_pattern_valid(&prefer->dm, atom_xyz, 0) ? prefer :
                                                density_cache_tiles(cache, sys, ESP_TOTAL_DENSITY_PATH, nullptr, &basis, atom_xyz, 0);
        if (!t) return nullptr;
        md_gto_iso_field_t* f = md_gto_iso_field_create_dmat(&basis, atom_xyz, 0, &t->dm, true, heap);
        if (f) *out_tiles = std::move(t);
        return f;
    }
    double* rows = nullptr;
    double* w = nullptr;
    size_t na = 0;
    md_gto_iso_field_t* rho = nullptr;
    const size_t n = md_qm_density_orbitals(&rows, &w, &na, &sys, ESP_TOTAL_DENSITY_PATH, heap);
    if (n && na == num_ao) rho = md_gto_iso_field_create_products(&basis, atom_xyz, 0, rows, nullptr, w, n, heap);
    if (rows) md_free(heap, rows, sizeof(double) * n * na);
    if (w)    md_free(heap, w, sizeof(double) * n);
    return rho;
}

// The ratio of the kind at the basis atoms' positions (desc.basis_atom_xyz), as two fields: the total density's
// (total_density_field) and the numerator's, of products, or for the ionization energy of more than
// DENSITY_FIELD_PRODUCTS_MAX orbitals of tiles in the density's pattern. prefer: as total_density_field's.
static OrbitalRatio* build_ratio(const SurfaceFieldDesc& desc, std::shared_ptr<const DensityTiles> prefer) {
    const md_system_t& sys = *desc.sys;
    const char* what = surface_field_kind_info(desc.kind).label;
    md_allocator_i* heap = md_get_heap_allocator();
    OrbitalRatio* a = new OrbitalRatio();
    if (!md_gto_basis_extract_attributes(&a->basis, &sys.attributes, heap)) {
        MD_LOG_ERROR("%s: the system publishes no usable basis", what);
        ratio_destroy(a);
        return nullptr;
    }
    a->num_atoms = md_gto_basis_num_atoms(&a->basis);
    const size_t num_ao = md_gto_basis_num_ao(&a->basis);
    if (!desc.basis_atom_xyz || desc.num_basis_atoms < a->num_atoms) {
        MD_LOG_ERROR("%s: the basis spans %zu atoms and %zu positions were given", what, a->num_atoms, desc.num_basis_atoms);
        ratio_destroy(a);
        return nullptr;
    }
    a->atom_xyz = (float*)malloc(sizeof(float) * 3 * MD_MAX(a->num_atoms, (size_t)1));
    if (!a->atom_xyz) { ratio_destroy(a); return nullptr; }
    for (size_t i = 0; i < a->num_atoms; ++i) {
        for (int c = 0; c < 3; ++c) a->atom_xyz[3 * i + c] = desc.basis_atom_xyz[i].elem[c];
    }

    // the denominator: the total density
    size_t den_count = 0;
    a->rho = total_density_field(&den_count, &a->rho_host, a->basis, a->atom_xyz, sys, desc.density_cache, std::move(prefer));
    if (!a->rho) {
        MD_LOG_ERROR("%s: no orbitals with occupations over the %zu atomic orbitals of the basis", what, num_ao);
        ratio_destroy(a);
        return nullptr;
    }
    if (desc.kind == SurfaceFieldKind::DensityScaleLength) {
        // the density alone, with its gradient
        a->num_orbitals = den_count;
        return a;
    }
    // the numerator
    if (desc.kind == SurfaceFieldKind::AverageLocalIonizationEnergy && a->rho_host) {
        // the density's orbitals at their energy weights, in tiles of the density's pattern
        std::shared_ptr<DensityTiles> t = std::make_shared<DensityTiles>();
        double lowest = 0.0;
        if (md_gto_dmat_init_like(&t->dm, &a->rho_host->dm, heap) && md_qm_alie_dmat_build(&t->dm, &lowest, &sys, 0, task_system::executor()) > 0) {
            a->num = md_gto_iso_field_create_dmat(&a->basis, a->atom_xyz, 0, &t->dm, true, heap);
        }
        if (!a->num) {
            MD_LOG_ERROR("%s: no canonical orbitals with energies over the %zu atomic orbitals of the basis", what, num_ao);
            ratio_destroy(a);
            return nullptr;
        }
        a->num_host = std::move(t);
        a->num_orbitals = den_count;
        a->floor_value = lowest;    // |e_HOMO|
        return a;
    }
    OrbitalRows nom, den;
    if (desc.kind == SurfaceFieldKind::AverageLocalIonizationEnergy) {
        double* we = nullptr;
        den.count = md_qm_alie_orbitals(&den.rows, &den.w, &we, &den.num_ao, &sys, heap);
        if (den.count) {
            // the same orbitals at their energy weights
            nom.rows = den.rows; nom.w = we; nom.count = den.count; nom.num_ao = den.num_ao;
            den.rows = nullptr;
            a->floor_value = DBL_MAX;
            for (size_t k = 0; k < den.count; ++k) a->floor_value = MD_MIN(a->floor_value, we[k] / den.w[k]);   // |e_HOMO|
        }
    } else {
        nom.count = md_qm_attachment_orbitals(&nom.rows, &nom.w, &nom.num_ao, &sys, heap);
        a->floor_value = 0.0;
    }
    if (den.w) md_free(heap, den.w, sizeof(double) * den.count);
    if (!nom.count || nom.num_ao != num_ao) {
        MD_LOG_ERROR("%s: no canonical orbitals with energies over the %zu atomic orbitals of the basis%s", what, num_ao,
                     desc.kind == SurfaceFieldKind::LocalElectronAttachmentEnergy ? ", or no virtual orbital below zero" : "");
        rows_free(&nom);
        ratio_destroy(a);
        return nullptr;
    }
    a->num_orbitals = nom.count;
    a->num = md_gto_iso_field_create_products(&a->basis, a->atom_xyz, 0, nom.rows, nullptr, nom.w, nom.count, heap);
    rows_free(&nom);
    if (!a->num) {
        MD_LOG_ERROR("%s: could not make the orbital fields", what);
        ratio_destroy(a);
        return nullptr;
    }
    return a;
}

// The ratio at n <= 8 points, packed float3
static void ratio_evaluate(double* out, const float* xyz, size_t n, const OrbitalRatio* a) {
    double r[8], q[8];
    if (ratio_is_scale_length(a)) {
        double g[3 * 8];
        md_gto_iso_field_evaluate(a->rho, xyz, n, 0, r, g);
        for (size_t i = 0; i < n; ++i) out[i] = scale_length_value(r[i], g[3 * i] * g[3 * i] + g[3 * i + 1] * g[3 * i + 1] + g[3 * i + 2] * g[3 * i + 2]);
        return;
    }
    md_gto_iso_field_evaluate(a->rho, xyz, n, 0, r, nullptr);
    md_gto_iso_field_evaluate(a->num, xyz, n, 0, q, nullptr);
    for (size_t i = 0; i < n; ++i) out[i] = ratio_value(q[i], r[i], a->floor_value);
}

// ---------------------------------------------------------------------------
// Kinds
// ---------------------------------------------------------------------------

static bool cpcm_available(const md_system_t& sys);    // the C-PCM surface charges, below

bool surface_field_available(SurfaceFieldKind kind, const md_system_t& sys) {
    switch (kind) {
    case SurfaceFieldKind::EmbeddingPotential:
        return find_atom_charges(sys) != nullptr && has_environment(sys);
    case SurfaceFieldKind::ElectrostaticPotential:
        return esp_available(sys);
    case SurfaceFieldKind::AverageLocalIonizationEnergy:
        return basis_published(sys) && md_qm_alie_available(&sys);
    case SurfaceFieldKind::LocalElectronAttachmentEnergy:
        return basis_published(sys) && md_qm_attachment_available(&sys);
    case SurfaceFieldKind::DensityScaleLength:
        return basis_published(sys) && md_qm_density_available(&sys);
    case SurfaceFieldKind::GostshypWallPotential:
    case SurfaceFieldKind::GostshypEffectivePotential:
        return gostshyp_available(sys);
    case SurfaceFieldKind::GostshypEnergyDensity:
        return gostshyp_available(sys) && basis_published(sys) && md_qm_density_available(&sys);
    case SurfaceFieldKind::CpcmPotential:
        return cpcm_available(sys);
    case SurfaceFieldKind::EmbeddingPotentialStandardError:
        return find_atom_charges(sys) != nullptr && has_environment(sys) && embedding_samples_available(sys);
    case SurfaceFieldKind::ElectronDensity:
        return basis_published(sys) && md_qm_density_available(&sys);
    case SurfaceFieldKind::ElectronLocalization:
    case SurfaceFieldKind::LocalizedOrbitalLocator:
        return basis_published(sys) && md_qm_kinetic_available(&sys);
    default:
        return false;
    }
}

SurfaceFieldKind surface_field_first_available(const md_system_t& sys) {
    for (int k = 0; k < (int)SurfaceFieldKind::Count; ++k) {
        if (surface_field_available((SurfaceFieldKind)k, sys)) return (SurfaceFieldKind)k;
    }
    return SurfaceFieldKind::Count;
}

// The C-PCM surface charges (md_vlx: vlx/scf/cpcm/tessera/*, in the frame of the file's QM atoms)
static const md_str_t CPCM_COORDINATE_PATH = MD_STR_INIT("vlx/scf/cpcm/tessera/coordinate");
static const md_str_t CPCM_CHARGE_PATH     = MD_STR_INIT("vlx/scf/cpcm/tessera/charge");
static const md_str_t CPCM_ZETA_PATH       = MD_STR_INIT("vlx/scf/cpcm/tessera/zeta");
static const md_str_t CPCM_QM_COORD_PATH   = MD_STR_INIT("qm/atom/coordinate");

static bool cpcm_available(const md_system_t& sys) {
    return attribute_shaped(sys, CPCM_COORDINATE_PATH, 1, 3) && attribute_exists(sys, CPCM_CHARGE_PATH) && attribute_exists(sys, CPCM_ZETA_PATH);
}

// Each tessera's charge as a Gaussian of exponent zeta^2 (bohr), placed where the QM atoms are (basis_atom_xyz)
static bool build_cpcm_charges(md_gto_int_charges_t* out, const SurfaceFieldDesc& desc, md_allocator_i* alloc) {
    const md_system_t& sys = *desc.sys;
    const size_t n = attribute_count(sys, CPCM_COORDINATE_PATH);
    if (n == 0) return false;
    const md_unit_t ang = md_unit_angstrom();
    const std::vector<double> xyz  = attribute_values(sys, CPCM_COORDINATE_PATH, ang, 3, n);
    const std::vector<double> q    = attribute_values(sys, CPCM_CHARGE_PATH, md_unit_elementary_charge(), 1, n);
    const std::vector<double> zeta = attribute_values(sys, CPCM_ZETA_PATH, md_unit_inv(md_unit_bohr_radius()), 1, n);
    const std::vector<double> qm   = attribute_values(sys, CPCM_QM_COORD_PATH, ang, 3);
    if (xyz.empty() || q.empty() || zeta.empty() || qm.empty()) {
        MD_LOG_ERROR("C-PCM: the surface charges are incomplete");
        return false;
    }
    QmPlacement pl;
    if (!qm_place(&pl, qm.data(), (uint32_t)(qm.size() / 3), desc.basis_atom_xyz, desc.num_basis_atoms, nullptr, ANGSTROM_TO_BOHR_D)) {
        MD_LOG_ERROR("C-PCM: the QM atoms are not where the surface charges are (qm/atom/coordinate)");
        return false;
    }
    std::vector<float>  pos(3 * n);
    std::vector<double> p(n);
    for (size_t j = 0; j < n; ++j) {
        double x[3];
        qm_place_point(pl, &xyz[3 * j], x);
        pos[3 * j + 0] = (float)x[0];
        pos[3 * j + 1] = (float)x[1];
        pos[3 * j + 2] = (float)x[2];
        p[j] = zeta[j] * zeta[j];
    }
    md_gto_int_charges_desc_t d = {};
    d.gaussian_xyz         = pos.data();
    d.gaussian_charge      = q.data();
    d.gaussian_exponent    = p.data();
    d.num_gaussian_charges = n;
    d.far_field_theta      = MD_GTO_INT_FAR_FIELD_THETA;
    return md_gto_int_charges_init(out, &d, alloc);
}

static bool build_charges(md_gto_int_charges_t* out, const SurfaceFieldDesc& desc, md_allocator_i* alloc) {
    switch (desc.kind) {
    case SurfaceFieldKind::EmbeddingPotential:     return build_embedding_charges(out, desc, alloc);
    case SurfaceFieldKind::ElectrostaticPotential: return build_esp_charges(out, desc, alloc);
    case SurfaceFieldKind::CpcmPotential:          return build_cpcm_charges(out, desc, alloc);
    default: return false;
    }
}

md_grid_t surface_field_grid(SurfaceFieldKind kind, const md_grid_t& density_grid) {
    // The potentials of many charges, smooth where the surfaces are: the ESP of the density's gaussians, the C-PCM's of
    // the surface charges (beyond a few tenths of a bohr of the tesserae, where no density surface is)
    if (kind != SurfaceFieldKind::ElectrostaticPotential && kind != SurfaceFieldKind::CpcmPotential) {
        return density_grid;
    }
    // The same box (origin, orientation, extent) at about ESP_GRID_SPACING, never finer than the
    // density's: the field texture is sampled with the density's normalised coordinates
    md_grid_t grid = density_grid;
    for (int a = 0; a < 3; ++a) {
        const double extent = (double)density_grid.spacing.elem[a] * density_grid.dim[a];
        const int dim = (int)ceil(extent / ESP_GRID_SPACING - 1.0e-3);
        grid.dim[a] = MD_CLAMP(dim, MD_MIN(2, density_grid.dim[a]), density_grid.dim[a]);
        grid.spacing.elem[a] = (float)(extent / grid.dim[a]);
    }
    return grid;
}

// Whether two grids sample the same points, to float rounding: a grid derived again from the same box
// can differ in the last bits of its spacing, which is not a reason to evaluate again
static bool grid_same(const md_grid_t& a, const md_grid_t& b) {
    for (int i = 0; i < 3; ++i) {
        if (a.dim[i] != b.dim[i]) return false;
        if (fabsf(a.spacing.elem[i] - b.spacing.elem[i]) > 1.0e-6f * MD_MAX(fabsf(a.spacing.elem[i]), 1.0f)) return false;
        if (fabsf(a.origin.elem[i] - b.origin.elem[i]) > 1.0e-4f) return false;
        for (int j = 0; j < 3; ++j) {
            if (fabsf(a.orientation.elem[i][j] - b.orientation.elem[i][j]) > 1.0e-6f) return false;
        }
    }
    return true;
}

// ---------------------------------------------------------------------------
// The band and the volume
// ---------------------------------------------------------------------------

static inline bool bit_get(const uint64_t* bits, size_t i) { return (bits[i >> 6] >> (i & 63)) & 1; }
static inline void bit_set(uint64_t* bits, size_t i)       { bits[i >> 6] |= (1ull << (i & 63)); }

// ---------------------------------------------------------------------------
// The charge distribution of a source, made on a worker thread
// ---------------------------------------------------------------------------
// For a QM region that is reading the density matrix and making md_gto_int's distribution of it:
// seconds on a protein, so it is a pool task and the frame goes on. What the build reads is copied
// when it is asked for (the positions), or does not change while pool tasks run (the system's
// attributes: a load waits for the pool, interrupt_async_tasks; the on demand density reader takes the
// HDF5 lock). One build at a time per source: a request for another while one runs is kept, and
// started when it ends, unless a newer request has replaced it.
// What a field is evaluated from: a charge distribution (the potentials, md_gto_int), or an orbital ratio (the
// ionization and attachment energies, md_gto_iso)
// ---------------------------------------------------------------------------
// The electron density, ELF and LOL: product fields of the orbitals (md_gto_iso), in double on the CPU
// ---------------------------------------------------------------------------
// ELF has no floor of rho: it is a ratio of two vanishing quantities far from the atoms, taken as Multiwfn has it,
// D + MD_QM_ELF_D_MIN (md_qm_elf), which goes to 0 smoothly by rho 1e-4. LOL is a plain ratio and goes to 0 there
// itself.

// The total density of the ground state at the basis atoms (bohr), over the system's basis (into basis):
// total_density_field's, its tiles into *out_tiles where it is of them
static md_gto_iso_field_t* density_field_create(md_gto_basis_t* basis, std::shared_ptr<const DensityTiles>* out_tiles, const md_system_t& sys,
                                                DensityCache* cache, const md_float3_t* atom_xyz, size_t num_atoms) {
    if (!md_gto_basis_extract_attributes(basis, &sys.attributes, md_get_heap_allocator()) || md_gto_basis_num_atoms(basis) > num_atoms) return nullptr;
    size_t count = 0;
    return total_density_field(&count, out_tiles, *basis, (const float*)atom_xyz, sys, cache, nullptr);
}

// The densities of the spins (one, the total, for a closed shell) as their tiles, the cache's: md_gto_dmat_evaluate
// gives rho, its gradient and tau of each at a point, from the tiles at DENSITY_TILES_CUTOFF (ELF and LOL within 1.1e-4
// where rho > 1e-3, as the GPU's kernel), with no orbitals held, nor their derivatives
struct LocalizationFields {
    md_gto_basis_t      basis = {};     // heap
    std::vector<float>  xyz;            // the basis atoms, packed (bohr)
    std::shared_ptr<const DensityTiles> tiles[2];   // null for a spin without electrons: zero
    int                 num_spins = 0;  // 1: closed shell (the total density), 2: alpha and beta
    bool                lol = false;
};

static void localization_destroy(LocalizationFields* f) {
    if (!f) return;
    md_gto_basis_free(&f->basis, md_get_heap_allocator());
    delete f;
}

int localization_fields_create(md_gto_iso_field_t* out_rho[2], md_gto_iso_field_t* out_tau[2], const md_system_t& sys, const md_float3_t* atom_xyz,
                               size_t num_atoms) {
    out_rho[0] = out_rho[1] = out_tau[0] = out_tau[1] = nullptr;
    md_allocator_i* heap = md_get_heap_allocator();
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    md_allocator_i* alloc = md_temp_allocator(temp);
    // the fields copy what they take of the bases
    md_gto_basis_t basis = {};
    if (!md_gto_basis_extract_attributes(&basis, &sys.attributes, alloc) || md_gto_basis_num_atoms(&basis) > num_atoms) return 0;
    // a closed shell: the same orbitals and occupations in both spins, which are then one density (from the occupations:
    // md_qm_density_spins_closed, md_qm_density_factor_count)
    const size_t an = md_qm_density_factor_count(&sys, ESP_ALPHA_DENSITY_PATH, nullptr, nullptr);
    const size_t bn = md_qm_density_factor_count(&sys, ESP_BETA_DENSITY_PATH, nullptr, nullptr);
    if (an == 0 && bn == 0) return 0;
    const bool closed = md_qm_density_spins_closed(&sys);
    // A spin without occupied orbitals has no density: it is left out, as md_qm_elf takes a spin of none
    md_str_t paths[2];
    int num = 0;
    if (closed) {
        paths[num++] = ESP_TOTAL_DENSITY_PATH;
    } else {
        if (an) paths[num++] = ESP_ALPHA_DENSITY_PATH;
        if (bn) paths[num++] = ESP_BETA_DENSITY_PATH;
    }
    const float* xyz = (const float*)atom_xyz;
    bool ok = true;
    for (int i = 0; i < num && ok; ++i) {
        double *rr = nullptr, *rw = nullptr, *kr = nullptr, *kw = nullptr;
        size_t rna = 0, kna = 0;
        md_gto_basis_t dbasis = {};
        const size_t rn = md_qm_density_orbitals(&rr, &rw, &rna, &sys, paths[i], alloc);
        const size_t kn = rn ? md_qm_kinetic_orbitals(&kr, &kw, &kna, &dbasis, &sys, paths[i], heap) : 0;
        if (rn && kn) {
            out_rho[i] = md_gto_iso_field_create_products(&basis,  xyz, 0, rr, nullptr, rw, rn, heap);
            out_tau[i] = md_gto_iso_field_create_products(&dbasis, xyz, 0, kr, nullptr, kw, kn, heap);
        }
        if (kn) {
            md_free(heap, kr, sizeof(double) * kn * kna);
            md_free(heap, kw, sizeof(double) * kn);
        }
        md_gto_basis_free(&dbasis, heap);
        ok = out_rho[i] && out_tau[i];
    }
    if (!ok) {
        for (int i = 0; i < 2; ++i) {
            md_gto_iso_field_destroy(out_rho[i]);
            md_gto_iso_field_destroy(out_tau[i]);
            out_rho[i] = out_tau[i] = nullptr;
        }
        return 0;
    }
    // Not the spin form with one spin's terms twice: closed is what says one spin means the total
    return closed ? 1 : num;
}

static LocalizationFields* localization_create(const md_system_t& sys, DensityCache* cache, const md_float3_t* atom_xyz, size_t num_atoms, bool lol) {
    LocalizationFields* f = new LocalizationFields();
    f->lol = lol;
    if (!md_gto_basis_extract_attributes(&f->basis, &sys.attributes, md_get_heap_allocator()) || md_gto_basis_num_atoms(&f->basis) > num_atoms) {
        localization_destroy(f);
        return nullptr;
    }
    f->xyz.assign((const float*)atom_xyz, (const float*)atom_xyz + 3 * md_gto_basis_num_atoms(&f->basis));
    const bool closed = md_qm_density_spins_closed(&sys);
    f->num_spins = closed ? 1 : 2;
    const md_str_t paths[2] = { closed ? ESP_TOTAL_DENSITY_PATH : ESP_ALPHA_DENSITY_PATH, ESP_BETA_DENSITY_PATH };
    bool any = false;
    for (int s = 0; s < f->num_spins; ++s) {
        // a spin without electrons has no density: zero, as md_qm_elf takes a spin of none
        if (md_qm_density_factor_count(&sys, paths[s], nullptr, nullptr) == 0) continue;
        f->tiles[s] = density_cache_tiles(cache, sys, paths[s], nullptr, &f->basis, f->xyz.data(), 0);
        if (!f->tiles[s]) {
            localization_destroy(f);
            return nullptr;
        }
        any = true;
    }
    if (!any) {
        localization_destroy(f);
        return nullptr;
    }
    return f;
}

static inline double localization_value(bool lol, int num_spins, const double rho[2], const double g2[2], const double tau[2]) {
    if (num_spins == 1) {   // a closed shell: two equal halves
        const double r[2] = {0.5 * rho[0], 0.5 * rho[0]}, g[2] = {0.25 * g2[0], 0.25 * g2[0]}, t[2] = {0.5 * tau[0], 0.5 * tau[0]};
        return localization_value(lol, 2, r, g, t);
    }
    if (lol) return md_qm_lol(rho[0], tau[0], rho[1], tau[1], 0.0);
    return md_qm_elf(rho[0], g2[0], tau[0], rho[1], g2[1], tau[1], 0.0, MD_QM_ELF_D_MIN);
}

// At most 8 points (evaluate_points_range's step)
static void localization_evaluate(double* out, const float* xyz, size_t n, const LocalizationFields* f) {
    MD_ASSERT(n <= 8);
    const int ns = f->num_spins;
    double rho[2][8] = {}, grad[2][24] = {}, tau[2][8] = {};
    for (int s = 0; s < ns; ++s) {
        if (f->tiles[s] && !md_gto_dmat_evaluate(rho[s], grad[s], tau[s], &f->tiles[s]->dm, &f->basis, f->xyz.data(), 0, xyz, n, 0, nullptr)) {
            for (size_t i = 0; i < n; ++i) out[i] = NAN;
            return;
        }
    }
    for (size_t i = 0; i < n; ++i) {
        double r[2] = {}, g2[2] = {}, t[2] = {};
        for (int s = 0; s < ns; ++s) {
            const double* g = grad[s] + 3 * i;
            r[s]  = rho[s][i];
            g2[s] = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
            t[s]  = tau[s][i];
        }
        out[i] = localization_value(f->lol, ns, r, g2, t);
    }
}

struct FieldData {
    md_gto_int_charges_t* charges = nullptr;
    OrbitalRatio*         ratio = nullptr;
    GostshypWall*         wall = nullptr;       // the GOSTSHYP potentials: analytic, on the CPU
    GostshypField         wall_field = GostshypField::WallPotential;
    md_gto_iso_field_t*   rho = nullptr;        // the electron density; with the wall, the energy density rho sum_j G_j
    md_gto_basis_t*       rho_basis = nullptr;  // its basis, owned
    std::shared_ptr<const DensityTiles> rho_tiles;  // what rho reads where it is of tiles (total_density_field)
    LocalizationFields*   loc = nullptr;        // ELF or LOL
    EmbeddingSamples*     samples = nullptr;    // the standard error of an environment of samples
};

static inline bool field_data_valid(const FieldData& d) { return d.charges || d.ratio || d.wall || d.rho || d.loc || d.samples; }

// What a point costs on the CPU, roughly, for the size of a pool task's grain
static uint64_t field_data_work_per_point(const FieldData& d) {
    if (d.charges) return md_gto_int_charges_work_per_point(d.charges);
    if (d.samples) return d.samples->work;
    if (d.ratio)   return 64 * (uint64_t)(d.ratio->num_orbitals + 16);  // two fields, ~64 AOs reaching a point
    if (d.loc)     return 512;                                          // a density with its gradient and tau, per spin
    if (d.rho)     return 128;
    if (d.wall)    return 64;                                           // tens of Gaussians reach a point
    return 1;
}

// The field at xyz[beg, end) into out, a few points at a time until cancel is set. A pool task's
// interrupt is only looked at between the ranges it hands out, which can be a good part of the task.
// On the pool, in a job: a cancel is looked at every few points, and waits for no more than that
static void evaluate_points_range(double* out, const float* xyz, uint32_t beg, uint32_t end, const FieldData& d) {
    for (uint32_t b = beg; b < end && !task_system::cancelled(); b += 8) {
        const uint32_t e = MD_MIN(b + 8, end);
        const float* p = xyz + 3 * (size_t)b;
        if (d.charges)   md_gto_int_potential_xyz(out + b, NULL, p, e - b, 0, d.charges);
        else if (d.samples) samples_evaluate(out + b, p, e - b, d.samples);
        else if (d.ratio) ratio_evaluate(out + b, p, e - b, d.ratio);
        else if (d.loc)   localization_evaluate(out + b, p, e - b, d.loc);
        else if (d.wall && d.rho) {
            // rho V1, the density only where the wall reaches: zero elsewhere
            gostshyp_wall_evaluate(d.wall, GostshypField::WallPotential, p, e - b, out + b);
            float q[3 * 8];
            double r[8];
            uint32_t at[8], m = 0;
            for (uint32_t i = 0; i < e - b; ++i) {
                if (out[b + i] == 0.0) continue;
                md_memcpy(q + 3 * m, p + 3 * i, sizeof(float) * 3);
                at[m++] = i;
            }
            if (m) md_gto_iso_field_evaluate(d.rho, q, m, 0, r, nullptr);
            for (uint32_t k = 0; k < m; ++k) out[b + at[k]] *= r[k];
        }
        else if (d.wall)  gostshyp_wall_evaluate(d.wall, d.wall_field, p, e - b, out + b);
        else if (d.rho)   md_gto_iso_field_evaluate(d.rho, p, e - b, 0, out + b, nullptr);
    }
}

struct FieldBuild {
    uint64_t           hash = 0;
    SurfaceFieldKind   kind = SurfaceFieldKind::EmbeddingPotential;
    const md_system_t* sys = nullptr;
    DensityCache*      density_cache = nullptr;     // the application's: outlives the build
    md_float3_t*            basis_atom_xyz = nullptr;
    size_t             num_basis_atoms = 0;
    md_float3_t*            state_xyz = nullptr;
    size_t             num_state_atoms = 0;
    // An orbital ratio's fields go to the device here too, on a stream of the task's own (made on the GL thread,
    // destroyed by the task once its work is done): a set in the D form (more than 1024 functions: a protein's
    // occupied orbitals) builds its matrices on the device and waits for them, seconds that would otherwise be
    // the GL thread's (source_ratio_gpu). NULL: on the GL thread when first wanted.
    md_gpu_stream_t    stream = nullptr;
#if MD_ENABLE_GPU
    std::shared_ptr<const DensityGpuTiles> gpu_density_tiles;    // SurfaceFieldDesc's, for the ratio's density field
    md_gpu_stream_t    gl_stream = nullptr;     // SurfaceFieldDesc's: where what the task puts on the device goes
#endif
    // made by the task
    FieldData          data;
    void*              gpu_set = nullptr;   // md_gto_iso_gpu_set_t of data.ratio
    bool               ok = false;
    double             seconds = 0.0;
};

static void charges_destroy(md_gto_int_charges_t* q) {
    if (!q) return;
    md_allocator_i* heap = md_get_heap_allocator();
    md_gto_int_charges_free(q, heap);
    md_free(heap, q, sizeof(md_gto_int_charges_t));
}

static void field_data_destroy(FieldData* d) {
    charges_destroy(d->charges);
    ratio_destroy(d->ratio);
    gostshyp_wall_destroy(d->wall);
    if (d->rho) md_gto_iso_field_destroy(d->rho);
    if (d->rho_basis) {
        md_gto_basis_free(d->rho_basis, md_get_heap_allocator());
        delete d->rho_basis;
    }
    localization_destroy(d->loc);
    samples_destroy(d->samples);
    *d = FieldData{};
}

// The task must have ended (or never run). gl_stream: for a GPU set it made that nobody took
static void build_destroy(FieldBuild* b, md_gpu_stream_t gl_stream = nullptr) {
    if (!b) return;
#if MD_ENABLE_GPU
    if (b->gpu_set && gl_stream) md_gto_iso_gpu_set_destroy(gl_stream, (md_gto_iso_gpu_set_t*)b->gpu_set);   // before the fields it is of
    if (b->stream) md_gpu_stream_destroy(b->stream);    // of a task that never ran
#else
    (void)gl_stream;
#endif
    field_data_destroy(&b->data);
    free(b->basis_atom_xyz);
    free(b->state_xyz);
    delete b;
}

static inline bool kind_is_ratio(SurfaceFieldKind kind) {
    return surface_field_is_orbital_ratio(kind);
}

static FieldBuild* build_create(const SurfaceFieldDesc& desc) {
    FieldBuild* b = new FieldBuild();
    b->hash = desc.source_hash;
    b->kind = desc.kind;
    b->sys  = desc.sys;
    b->density_cache = desc.density_cache;
#if MD_ENABLE_GPU
    if (desc.gpu_stream && kind_is_ratio(desc.kind)) {
        b->stream = md_gpu_stream_create(md_gpu_stream_device(desc.gpu_stream), MD_GPU_STREAM_COMPUTE, "surface field");
        b->gpu_density_tiles = desc.gpu_density_tiles;
        b->gl_stream = desc.gpu_stream;
    }
#endif
    if (desc.basis_atom_xyz && desc.num_basis_atoms) {
        b->basis_atom_xyz = (md_float3_t*)malloc(sizeof(md_float3_t) * desc.num_basis_atoms);
        if (b->basis_atom_xyz) {
            md_memcpy(b->basis_atom_xyz, desc.basis_atom_xyz, sizeof(md_float3_t) * desc.num_basis_atoms);
            b->num_basis_atoms = desc.num_basis_atoms;
        }
    }
    if (desc.state && desc.state->xyz && desc.state->num_atoms) {
        b->state_xyz = (md_float3_t*)malloc(sizeof(md_float3_t) * desc.state->num_atoms);
        if (b->state_xyz) {
            md_memcpy(b->state_xyz, desc.state->xyz, sizeof(md_float3_t) * desc.state->num_atoms);
            b->num_state_atoms = desc.state->num_atoms;
        }
    }
    return b;
}

// On a worker thread
static void build_run(FieldBuild* b) {
    const md_tick_t t0 = md_tick_now();
    md_system_state_t state = {};
    state.num_atoms = b->num_state_atoms;
    state.xyz       = b->state_xyz;
    SurfaceFieldDesc desc = {};
    desc.kind            = b->kind;
    desc.sys             = b->sys;
    desc.state           = b->state_xyz ? &state : nullptr;
    desc.basis_atom_xyz  = b->basis_atom_xyz;
    desc.num_basis_atoms = b->num_basis_atoms;
    desc.source_hash     = b->hash;
    desc.density_cache   = b->density_cache;
    md_allocator_i* heap = md_get_heap_allocator();
    if (kind_is_ratio(b->kind)) {
#if MD_ENABLE_GPU
        // the density's fields of tiles, where they are, of the tiles the copy on the device is of
        std::shared_ptr<const DensityTiles> prefer = b->gpu_density_tiles ? b->gpu_density_tiles->src : nullptr;
#else
        std::shared_ptr<const DensityTiles> prefer;
#endif
        b->data.ratio = build_ratio(desc, std::move(prefer));
        b->ok = b->data.ratio != nullptr;
#if MD_ENABLE_GPU
        // the density's tiles on the device, read by the set in place rather than built for it
        if (OrbitalRatio* a = b->data.ratio) ratio_gpu_tiles(a, b->gpu_density_tiles, b->stream, b->gl_stream);
        if (b->stream) {
            if (const OrbitalRatio* a = b->data.ratio) {
                const md_gto_iso_field_t* fields[2] = { a->rho, a->num };
                b->gpu_set = md_gto_iso_gpu_set_create(b->stream, &a->basis, a->atom_xyz, 0, fields, a->num ? 2 : 1, heap);
            }
            md_gpu_stream_destroy(b->stream);   // once its work is done: the set is then ready for any stream
            b->stream = nullptr;
        }
#endif
    } else if (b->kind == SurfaceFieldKind::GostshypWallPotential || b->kind == SurfaceFieldKind::GostshypEffectivePotential ||
               b->kind == SurfaceFieldKind::GostshypEnergyDensity) {
        // The tesserae placed on the QM atoms where the basis is (bohr)
        GostshypTesserae t;
        GostshypPlacement pl;
        if (gostshyp_read(&t, *b->sys) &&
            gostshyp_place(&pl, t, b->basis_atom_xyz, b->num_basis_atoms, nullptr, 1.0 / 0.52917721092)) {
            b->data.wall = gostshyp_wall_create(t, pl);
            b->data.wall_field = b->kind == SurfaceFieldKind::GostshypEffectivePotential ? GostshypField::EffectivePotential : GostshypField::WallPotential;
        }
        if (b->kind == SurfaceFieldKind::GostshypEnergyDensity && b->data.wall) {
            b->data.rho_basis = new md_gto_basis_t{};
            b->data.rho = density_field_create(b->data.rho_basis, &b->data.rho_tiles, *b->sys, b->density_cache, b->basis_atom_xyz, b->num_basis_atoms);
            if (!b->data.rho) MD_LOG_ERROR("GOSTSHYP energy density: no ground state density to make it of");
        }
        b->ok = b->data.wall != nullptr && (b->kind != SurfaceFieldKind::GostshypEnergyDensity || b->data.rho);
    } else if (b->kind == SurfaceFieldKind::ElectronDensity) {
        b->data.rho_basis = new md_gto_basis_t{};
        b->data.rho = density_field_create(b->data.rho_basis, &b->data.rho_tiles, *b->sys, b->density_cache, b->basis_atom_xyz, b->num_basis_atoms);
        b->ok = b->data.rho != nullptr;
    } else if (b->kind == SurfaceFieldKind::EmbeddingPotentialStandardError) {
        b->data.samples = build_embedding_samples(desc);
        b->ok = b->data.samples != nullptr;
    } else if (b->kind == SurfaceFieldKind::ElectronLocalization || b->kind == SurfaceFieldKind::LocalizedOrbitalLocator) {
        b->data.loc = localization_create(*b->sys, b->density_cache, b->basis_atom_xyz, b->num_basis_atoms, b->kind == SurfaceFieldKind::LocalizedOrbitalLocator);
        b->ok = b->data.loc != nullptr;
    } else if (md_gto_int_charges_t* q = (md_gto_int_charges_t*)md_alloc(heap, sizeof(md_gto_int_charges_t))) {
        md_memset(q, 0, sizeof(*q));
        if (build_charges(q, desc, heap)) {
            b->data.charges = q;
            b->ok = true;
        } else {
            md_free(heap, q, sizeof(md_gto_int_charges_t));
        }
    }
    b->seconds = md_tick_to_seconds(md_tick_now() - t0);
}

struct FieldSource {
    uint64_t              hash = 0;          // what data is of
    FieldData             data;
    void*                 gpu = nullptr;     // md_gto_int_gpu_charges_t or md_gto_iso_gpu_set_t, made when first wanted
    bool                  gpu_failed = false;
    uint64_t              failed_hash = 0;   // a source whose build failed: not tried again
    FieldBuild*           build = nullptr;   // under way
    task_system::Job      task;              // of build: a cancelled one (a load) made nothing to be taken
    FieldBuild*           next = nullptr;    // asked for while it ran
};

static void source_start(FieldSource* fs, FieldBuild* b) {
    fs->build = b;
    // listed while it runs (seconds on a protein), and the worker's temp arenas given back after: the charges of a
    // protein's density read its orbitals there
    char label[task_system::ACTIVITY_LABEL_SIZE];
    snprintf(label, sizeof(label), "%s: preparing", surface_field_kind_info(b->kind).label);
    fs->task.start(md_str_from_cstr(label), [b]() { build_run(b); md_temp_trim(); });
}

// The data, and their copy on the device. Whatever reads them on the device must have ended.
static void source_drop_charges(FieldSource* fs, md_gpu_stream_t stream) {
#if MD_ENABLE_GPU
    if (fs->gpu && stream) {
        if (fs->data.charges) md_gto_int_gpu_charges_destroy(stream, (md_gto_int_gpu_charges_t)fs->gpu);
        else                  md_gto_iso_gpu_set_destroy(stream, (md_gto_iso_gpu_set_t*)fs->gpu);     // before the fields it is of
    }
#else
    (void)stream;
#endif
    fs->gpu = nullptr;
    fs->gpu_failed = false;
    field_data_destroy(&fs->data);
    fs->hash = 0;
}

static bool source_ready(const FieldSource& fs, uint64_t hash)  { return field_data_valid(fs.data) && fs.hash == hash; }
static bool source_failed(const FieldSource& fs, uint64_t hash) { return hash != 0 && fs.failed_hash == hash; }
static bool source_building(const FieldSource& fs)              { return fs.build != nullptr || fs.next != nullptr; }

// Asks for the charges of desc's source, unless they are there, being made, or failed to be
static void source_request(FieldSource* fs, const SurfaceFieldDesc& desc) {
    const uint64_t h = desc.source_hash;
    if (source_ready(*fs, h) || source_failed(*fs, h)) return;
    if (fs->build && fs->build->hash == h) {
        build_destroy(fs->next);    // what was asked for after it is not wanted any more (never ran: nothing on the device)
        fs->next = nullptr;
        return;
    }
    if (fs->next && fs->next->hash == h) return;
    FieldBuild* b = build_create(desc);
    if (!fs->build) {
        source_start(fs, b);
    } else {
        build_destroy(fs->next);
        fs->next = b;
    }
}

// Takes a finished build: its charges replace the source's if they are of the source wanted. Whatever
// reads the old ones on the device must have ended (they go when the new ones come). True when the
// charges changed.
static bool source_poll(FieldSource* fs, uint64_t wanted, md_gpu_stream_t stream, const char* what) {
    bool changed = false;
    if (fs->build && !fs->task.running()) {
        FieldBuild* b = fs->build;
        fs->build = nullptr;
        const bool made = fs->task.status() == task_system::Status::Completed;
        if (!made && b->hash == wanted && !fs->next) {
            // cancelled before it was done (a load): again, from nothing (it may have made some of it, on the device too)
            field_data_destroy(&b->data);
#if MD_ENABLE_GPU
            if (b->gpu_set) md_gto_iso_gpu_set_destroy(stream, (md_gto_iso_gpu_set_t*)b->gpu_set);
            b->gpu_set = nullptr;
            if (!b->stream && stream && kind_is_ratio(b->kind)) b->stream = md_gpu_stream_create(md_gpu_stream_device(stream), MD_GPU_STREAM_COMPUTE, "surface field");
#endif
            b->ok = false;
            source_start(fs, b);
            return false;
        }
        if (made && b->hash == wanted) {
            if (b->ok) {
                source_drop_charges(fs, stream);
                fs->data = b->data;
                fs->hash = b->hash;
                b->data  = FieldData{};
                // the ratio's fields on the device, made by the task (source_ratio_gpu makes them here otherwise)
                fs->gpu = b->gpu_set;
                b->gpu_set = nullptr;
                changed = true;
                if (const md_gto_int_charges_t* q = fs->data.charges) {
                    MD_LOG_DEBUG("Surface field '%s': %u gaussians and %u points, %llu steps per point, made in %.1f ms on a worker thread", what,
                                 q->num_gaussians, q->num_points, (unsigned long long)md_gto_int_charges_work_per_point(q), b->seconds * 1.0e3);
                } else if (const OrbitalRatio* a = fs->data.ratio; a && ratio_is_scale_length(a)) {
                    MD_LOG_DEBUG("Surface field '%s': the density of %zu orbitals over %zu atomic orbitals, made in %.1f ms on a worker thread", what,
                                 a->num_orbitals, md_gto_basis_num_ao(&a->basis), b->seconds * 1.0e3);
                } else if (const OrbitalRatio* a = fs->data.ratio) {
                    MD_LOG_DEBUG("Surface field '%s': %zu orbitals in the numerator over %zu atomic orbitals, %.4f Eh where there is no density, made in %.1f ms on a worker thread", what,
                                 a->num_orbitals, md_gto_basis_num_ao(&a->basis), a->floor_value, b->seconds * 1.0e3);
                }
            } else {
                fs->failed_hash = b->hash;
                MD_LOG_ERROR("Surface field: the system has nothing to make '%s' of", what);
            }
        }
        build_destroy(b, stream);
    }
    if (!fs->build && fs->next) {
        FieldBuild* n = fs->next;
        fs->next = nullptr;
        if (n->hash == wanted) source_start(fs, n);
        else build_destroy(n, stream);
    }
    return changed;
}

// Waits for a build under way (a few seconds at most, and only when a field goes while it is made)
static void source_free(FieldSource* fs, md_gpu_stream_t stream) {
    if (fs->build) {
        fs->task.wait();
        build_destroy(fs->build, stream);
        fs->build = nullptr;
    }
    build_destroy(fs->next, stream);
    fs->next = nullptr;
    source_drop_charges(fs, stream);
    fs->failed_hash = 0;
}

#if MD_ENABLE_GPU
// The charges on the device; NULL where md_gto_int cannot evaluate them there (point multipoles)
static md_gto_int_gpu_charges_t source_gpu(FieldSource* fs, md_gpu_stream_t stream) {
    if (!fs->data.charges || !stream) return nullptr;
    if (fs->data.charges->point_dipole || fs->data.charges->point_quadrupole) return nullptr;
    if (!fs->gpu && !fs->gpu_failed) {
        fs->gpu = md_gto_int_gpu_charges_create(stream, fs->data.charges);
        fs->gpu_failed = fs->gpu == nullptr;
    }
    return (md_gto_int_gpu_charges_t)fs->gpu;
}

// An orbital ratio's two fields on the device, as one set: field 0 the density, field 1 the numerator (the scale
// length: the density alone)
static md_gto_iso_gpu_set_t* source_ratio_gpu(FieldSource* fs, md_gpu_stream_t stream) {
    OrbitalRatio* a = fs->data.ratio;
    if (!a || !stream) return nullptr;
    if (!fs->gpu && !fs->gpu_failed) {
        ratio_gpu_tiles(a, nullptr, stream, stream);
        const md_gto_iso_field_t* fields[2] = { a->rho, a->num };
        fs->gpu = md_gto_iso_gpu_set_create(stream, &a->basis, a->atom_xyz, 0, fields, a->num ? 2 : 1, md_get_heap_allocator());
        fs->gpu_failed = fs->gpu == nullptr;
    }
    return (md_gto_iso_gpu_set_t*)fs->gpu;
}

// The floats per point ratio_gpu_job writes: the two fields of a ratio, or the density's gradient and value (float4)
// for the scale length
static inline size_t ratio_gpu_floats(const OrbitalRatio* a) {
    return ratio_is_scale_length(a) ? 4 : 2;
}

// The bytes ratio_gpu_job writes for count points, the count of failures included
static inline size_t ratio_gpu_bytes(const OrbitalRatio* a, size_t count) {
    return sizeof(float) * ratio_gpu_floats(a) * count + 16;
}

// An orbital ratio's two fields at count points on the device (xyz, stride bytes apart, 0 packed) into out: rho at
// [0, count), the numerator at [count, 2 count); for the scale length the density's gradient and value, float4 per
// point. Then the count of failures (uint32). As a job, in pieces of a few ms of GPU time (md_gpu_pieces.h): a
// protein's band is seconds of GPU work. NULL when nothing was issued. The points are best in a spatially coherent
// order (md_gto_iso_gpu_morton_order): a group of them lists the AOs reaching its box.
static md_gto_iso_gpu_eval_job_t* ratio_gpu_job(md_gpu_stream_t stream, md_gto_iso_gpu_set_t* set, md_gpu_addr_t xyz, uint32_t stride, size_t count, md_gpu_addr_t out,
                                                const OrbitalRatio* a) {
    if (!set || !xyz || !out || count == 0 || count > UINT32_MAX) return nullptr;
    md_gto_iso_gpu_eval_desc_t ed = {};
    ed.xyz        = xyz;
    ed.xyz_stride = stride;
    ed.num_xyz    = (uint32_t)count;
    if (ratio_is_scale_length(a)) {
        ed.num_fields   = 1;
        ed.fields[0]    = 0;
        ed.out_gradient = out;
    } else {
        ed.num_fields = 2;
        ed.fields[0]  = 0;
        ed.fields[1]  = 1;
        ed.out_value  = out;
    }
    ed.out_failed = out + sizeof(float) * ratio_gpu_floats(a) * count;
    return md_gto_iso_gpu_evaluate_job_begin(stream, set, &ed, nullptr);
}

// What ratio_gpu_job wrote, read back: the ratio at point i into out[i], NaN where the GPU could not make it
static void ratio_gpu_values(float* out, const void* rb, size_t count, const OrbitalRatio* a) {
    const float* v = (const float*)rb;
    const uint32_t failed = *(const uint32_t*)(v + ratio_gpu_floats(a) * count);
    if (failed) MD_LOG_INFO("Surface field: %u values could not be made on the GPU (too many shells reach their points)", failed);
    if (ratio_is_scale_length(a)) {
        for (size_t i = 0; i < count; ++i) {
            const float* g = v + 4 * i;     // df/dx, df/dy, df/dz, f
            out[i] = scale_length_value(g[3], (double)g[0] * g[0] + (double)g[1] * g[1] + (double)g[2] * g[2]);
        }
        return;
    }
    const double floor_value = a ? a->floor_value : 0.0;
    for (size_t i = 0; i < count; ++i) out[i] = ratio_value(v[count + i], v[i], floor_value);
}

// The device's evaluations as step jobs (task_system.h): md_gto_int's (the potential, on a grid or at points) and
// md_gto_iso's (a ratio at points, ratio_gpu_job). Done, either has written the owner's buffers; the job is ended
// however it ends.
static void start_gpu_job(task_system::Job* job, md_gto_int_gpu_job_t* j, md_str_t label) {
    job->start_steps(label,
        [j](double budget_ms) {
            const md_gto_int_gpu_job_status_t st = md_gto_int_gpu_job_poll(j, budget_ms);
            task_system::set_progress(md_gto_int_gpu_job_progress(j));
            return st == MD_GTO_INT_GPU_JOB_RUNNING ? task_system::Status::Running
                 : st == MD_GTO_INT_GPU_JOB_DONE    ? task_system::Status::Completed
                                                    : task_system::Status::Failed;
        },
        [j]() { md_gto_int_gpu_job_end(j); });
}

static void start_gpu_job(task_system::Job* job, md_gto_iso_gpu_eval_job_t* j, md_str_t label) {
    job->start_steps(label,
        [j](double budget_ms) {
            const md_gto_iso_gpu_job_status_t st = md_gto_iso_gpu_evaluate_job_poll(j, budget_ms);
            task_system::set_progress(md_gto_iso_gpu_evaluate_job_progress(j));
            return st == MD_GTO_ISO_GPU_JOB_RUNNING ? task_system::Status::Running
                 : st == MD_GTO_ISO_GPU_JOB_DONE    ? task_system::Status::Completed
                                                    : task_system::Status::Failed;
        },
        [j]() { md_gto_iso_gpu_evaluate_job_end(j); });
}
#endif

// ---------------------------------------------------------------------------
// The volume's work
// ---------------------------------------------------------------------------
struct SurfaceFieldWork {
    md_gpu_stream_t stream = nullptr;
    SurfaceFieldKind kind = SurfaceFieldKind::EmbeddingPotential;
    FieldSource   source;

    bool     full = false;          // all of the grid wanted, no surfaces: the span is over all the values
    uint8_t* want = nullptr;        // [num_voxels] the voxels the surfaces of the last update can sample
    size_t   num_left = 0;          // of those, holding no value yet
    float*   samples = nullptr;     // [3 * num_samples] where the surfaces cross the density grid's edges,
    size_t   num_samples = 0;       // in the field grid's index space (surface_statistics)
    size_t   cap_samples = 0;

    // The evaluation under way
    enum Stage { Idle, Gpu, Readback, Cpu } stage = Idle;
    uint8_t* got = nullptr;         // [num_voxels] what it fills
    bool     gpu_failed = false;    // the device could not serve this source: the CPU does
    md_tick_t t0 = 0;
#if MD_ENABLE_GPU
    task_system::Job job;           // the evaluation on the device: the potential's, or the ratio's at the points
    md_gpu_texture_t tex = nullptr; // the field grid, written by the potential's job
    int      tex_dim[3] = {};
    md_gpu_mem_t  rb = {};          // its readback
    md_gpu_sync_t rb_sync = {};
#endif
    task_system::Job cpu_task;      // over cpu_xyz into cpu_out
    uint32_t* cpu_index = nullptr;  // the voxel of each point (in the order evaluated: Morton for the ratio on the GPU)
    float*    cpu_xyz = nullptr;
    double*   cpu_out = nullptr;
    size_t    cpu_count = 0;
    FieldData cpu_data;             // what the task evaluates (borrowed from the source)
#if MD_ENABLE_GPU
    // an orbital ratio on the GPU: the voxels of cpu_index at cpu_xyz, evaluated as points (no texture)
    bool          ratio_points = false;
    md_gpu_mem_t  pts_gpu = {};
    md_gpu_mem_t  out_gpu = {};
#endif
};

static void work_cpu_free(SurfaceFieldWork* w) {
#if MD_ENABLE_GPU
    // stream ordered: after whatever reads or writes them
    if (w->pts_gpu.gpu) md_gpu_free(w->stream, w->pts_gpu.gpu);
    if (w->out_gpu.gpu) md_gpu_free(w->stream, w->out_gpu.gpu);
    w->pts_gpu = {};
    w->out_gpu = {};
    w->ratio_points = false;
#endif
    free(w->cpu_index);
    free(w->cpu_xyz);
    free(w->cpu_out);
    w->cpu_index = nullptr;
    w->cpu_xyz = nullptr;
    w->cpu_out = nullptr;
    w->cpu_count = 0;
}

// Stops the evaluation under way; what it has made is lost
static void work_cancel(SurfaceFieldWork* w) {
#if MD_ENABLE_GPU
    w->job.cancel();    // what it has in flight completes; the buffers below are freed after it, stream ordered
    if (w->rb.gpu) {
        md_gpu_free(w->stream, w->rb.gpu);   // after the copy in flight, stream ordered
        w->rb = {};
    }
#endif
    w->cpu_task.cancel_and_wait();
    work_cpu_free(w);
    w->stage = SurfaceFieldWork::Idle;
}

static void work_destroy(SurfaceFieldWork* w) {
    if (!w) return;
    work_cancel(w);
    source_free(&w->source, w->stream);
#if MD_ENABLE_GPU
    if (w->tex) md_gpu_texture_destroy(w->tex);
#endif
    free(w->want);
    free(w->got);
    free(w->samples);
    delete w;
}

static void field_volume_reset(SurfaceFieldVolume* vol, const md_grid_t& grid) {
    const size_t n = md_grid_num_points(&grid);
    md_allocator_i* heap = md_get_heap_allocator();
    SurfaceFieldWork* w = vol->work;
    if (n != vol->num_voxels) {
        if (vol->values) md_free(heap, vol->values, sizeof(float) * vol->num_voxels);
        if (vol->done)   md_free(heap, vol->done, sizeof(uint64_t) * ((vol->num_voxels + 63) / 64));
        vol->values = (float*)md_alloc(heap, sizeof(float) * n);
        vol->done   = (uint64_t*)md_alloc(heap, sizeof(uint64_t) * ((n + 63) / 64));
        vol->num_voxels = n;
        free(w->want);
        free(w->got);
        w->want = (uint8_t*)malloc(n);
        w->got  = (uint8_t*)malloc(n);
    }
    md_memset(vol->values, 0, sizeof(float) * n);
    md_memset(vol->done, 0, sizeof(uint64_t) * ((n + 63) / 64));
    md_memset(w->want, 0, n);
    w->num_left = 0;
    w->num_samples = 0;
    vol->grid = grid;
    vol->num_evaluated = 0;
    vol->num_uploaded = 0;
    vol->complete = false;
    vol->on_gpu = false;
    vol->num_surface_samples = 0;
}

// The voxels of the density grid a surface can sample: the 8 corners of every cell that some
// isovalue passes through, grown by one voxel, because the raycaster places a hit by interpolating
// along the ray between two samples, which can put it just across the face of the cell the surface
// actually crosses.
static void band_mask(uint8_t* mask, const float* d, const int dim[3], const float* iso, size_t num_iso) {
    const size_t nx = dim[0], ny = dim[1], nz = dim[2];
    const size_t sx = 1, sy = nx, sz = nx * ny;
    md_memset(mask, 0, nx * ny * nz);

    for (size_t k = 0; k + 1 < nz; ++k) {
        for (size_t j = 0; j + 1 < ny; ++j) {
            for (size_t i = 0; i + 1 < nx; ++i) {
                const size_t c = k * sz + j * sy + i * sx;
                const float v[8] = {
                    d[c], d[c + sx], d[c + sy], d[c + sx + sy],
                    d[c + sz], d[c + sx + sz], d[c + sy + sz], d[c + sx + sy + sz],
                };
                float lo = v[0], hi = v[0];
                for (int m = 1; m < 8; ++m) { lo = MD_MIN(lo, v[m]); hi = MD_MAX(hi, v[m]); }
                bool crossed = false;
                for (size_t t = 0; t < num_iso; ++t) {
                    if (lo <= iso[t] && iso[t] <= hi && lo < hi) { crossed = true; break; }
                }
                if (!crossed) continue;
                mask[c] = mask[c + sx] = mask[c + sy] = mask[c + sx + sy] = 1;
                mask[c + sz] = mask[c + sx + sz] = mask[c + sy + sz] = mask[c + sx + sy + sz] = 1;
            }
        }
    }

    // Grow by one voxel, one axis at a time: bit 1 is the band so far, bit 2 what this pass adds,
    // so that a pass does not spread further than one voxel along its own axis
    for (int a = 0; a < 3; ++a) {
        const size_t step = a == 0 ? sx : a == 1 ? sy : sz;
        for (size_t k = 0; k < nz; ++k) {
            for (size_t j = 0; j < ny; ++j) {
                for (size_t i = 0; i < nx; ++i) {
                    const size_t idx = k * sz + j * sy + i;
                    if (!(mask[idx] & 1)) continue;
                    const size_t coord = a == 0 ? i : a == 1 ? j : k;
                    const size_t len   = a == 0 ? nx : a == 1 ? ny : nz;
                    if (coord > 0)       mask[idx - step] |= 2;
                    if (coord + 1 < len) mask[idx + step] |= 2;
                }
            }
        }
        for (size_t idx = 0; idx < nx * ny * nz; ++idx) {
            mask[idx] = mask[idx] ? 1 : 0;
        }
    }
}

// Where density voxel i falls on the field grid's axis, as a texture sampler sees it: the two field
// voxels its linear interpolation reads (equal at the clamped edges). On a grid of the same size that
// is the voxel itself.
static inline void field_support(int* lo, int* hi, int i, int ddim, int fdim) {
    if (ddim == fdim) {
        *lo = *hi = i;
        return;
    }
    const float u = ((float)i + 0.5f) * ((float)fdim / (float)ddim) - 0.5f;
    const int   f = (int)floorf(u);
    *lo = MD_CLAMP(f,     0, fdim - 1);
    *hi = MD_CLAMP(f + 1, 0, fdim - 1);
}

// The field voxels a surface of the band can sample: the support of every density voxel of the band.
// A point on a surface lies in a density cell whose corners are all in the band, and as the field grid
// is no finer than the density's, the support of any point between two density voxel centres lies
// within the union of theirs.
static void band_to_field(uint8_t* fmask, const uint8_t* dmask, const int ddim[3], const int fdim[3], md_temp_scope_t temp) {
    md_memset(fmask, 0, (size_t)fdim[0] * fdim[1] * fdim[2]);
    int* lo[3];
    int* hi[3];
    for (int a = 0; a < 3; ++a) {
        lo[a] = (int*)md_temp_alloc(temp, sizeof(int) * ddim[a]);
        hi[a] = (int*)md_temp_alloc(temp, sizeof(int) * ddim[a]);
        for (int i = 0; i < ddim[a]; ++i) field_support(&lo[a][i], &hi[a][i], i, ddim[a], fdim[a]);
    }
    for (int k = 0; k < ddim[2]; ++k) {
        for (int j = 0; j < ddim[1]; ++j) {
            const size_t row = ((size_t)k * ddim[1] + j) * ddim[0];
            for (int i = 0; i < ddim[0]; ++i) {
                if (!dmask[row + i]) continue;
                for (int z = lo[2][k]; z <= hi[2][k]; ++z) {
                    for (int y = lo[1][j]; y <= hi[1][j]; ++y) {
                        uint8_t* dst = fmask + ((size_t)z * fdim[1] + y) * fdim[0];
                        dst[lo[0][i]] = 1;
                        dst[hi[0][i]] = 1;
                    }
                }
            }
        }
    }
}

// The field at continuous field grid index u, interpolated as the texture sampler does (linear,
// clamped to the edge). False if a voxel it needs holds no value.
static bool field_sample(float* out, const SurfaceFieldVolume& vol, const float u[3]) {
    const int* dim = vol.grid.dim;
    int   i0[3], i1[3];
    float f[3];
    for (int a = 0; a < 3; ++a) {
        const float c = MD_CLAMP(u[a], 0.0f, (float)(dim[a] - 1));
        i0[a] = MD_MIN((int)c, dim[a] - 1);
        i1[a] = MD_MIN(i0[a] + 1, dim[a] - 1);
        f[a]  = c - (float)i0[a];
    }
    float acc = 0.0f;
    for (int c = 0; c < 8; ++c) {
        const float w = ((c & 1) ? f[0] : 1.0f - f[0]) * ((c & 2) ? f[1] : 1.0f - f[1]) * ((c & 4) ? f[2] : 1.0f - f[2]);
        if (w == 0.0f) continue;
        const size_t idx = ((size_t)((c & 4) ? i1[2] : i0[2]) * dim[1] + ((c & 2) ? i1[1] : i0[1])) * dim[0] + ((c & 1) ? i1[0] : i0[0]);
        if (!bit_get(vol.done, idx)) return false;
        acc += w * vol.values[idx];
    }
    *out = acc;
    return true;
}

// Where an isosurface crosses an edge of the density grid, in the field grid's index space: the
// samples of the field ON the surface, at the density grid's resolution. Kept with the band, since
// the values they read arrive later.
static void surface_samples_collect(SurfaceFieldWork* w, const SurfaceFieldVolume& vol, const int ddim[3], const float* d, const uint8_t* dmask,
                                    const float* iso, size_t num_iso) {
    const size_t nx = ddim[0], ny = ddim[1], nz = ddim[2];
    const size_t step[3] = { 1, nx, nx * ny };
    const size_t len[3]  = { nx, ny, nz };
    const float  ratio[3] = {
        (float)vol.grid.dim[0] / (float)ddim[0],
        (float)vol.grid.dim[1] / (float)ddim[1],
        (float)vol.grid.dim[2] / (float)ddim[2],
    };
    w->num_samples = 0;
    for (size_t k = 0; k < nz; ++k) {
        for (size_t j = 0; j < ny; ++j) {
            for (size_t i = 0; i < nx; ++i) {
                const size_t idx = (k * ny + j) * nx + i;
                if (!dmask[idx]) continue;
                const size_t coord[3] = { i, j, k };
                for (int a = 0; a < 3; ++a) {
                    if (coord[a] + 1 >= len[a]) continue;
                    const size_t nb = idx + step[a];
                    if (!dmask[nb]) continue;
                    const float d0 = d[idx], d1 = d[nb];
                    for (size_t t = 0; t < num_iso; ++t) {
                        if ((d0 - iso[t]) * (d1 - iso[t]) >= 0.0f) continue;
                        const float s = (iso[t] - d0) / (d1 - d0);
                        if (w->num_samples == w->cap_samples) {
                            const size_t cap = MD_MAX(w->cap_samples * 2, (size_t)4096);
                            float* bigger = (float*)realloc(w->samples, sizeof(float) * 3 * cap);
                            if (!bigger) return;
                            w->samples = bigger;
                            w->cap_samples = cap;
                        }
                        float* u = w->samples + 3 * w->num_samples++;
                        for (int b = 0; b < 3; ++b) {
                            u[b] = ((float)coord[b] + (b == a ? s : 0.0f) + 0.5f) * ratio[b] - 0.5f;
                        }
                    }
                }
            }
        }
    }
}

// The spread of the field over the samples that have values; for all of the grid (w.full), over its values that are
// there and not exactly zero (where a field of a cutoff does not reach), every so many of them for a large grid
static void surface_statistics(SurfaceFieldVolume* vol, const SurfaceFieldWork& w) {
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    size_t count = 0;
    float* samples = nullptr;
    if (w.full) {
        const size_t stride = MD_MAX((size_t)1, vol->num_voxels / (1u << 20));
        samples = (float*)md_temp_alloc(temp, sizeof(float) * MD_MAX(vol->num_voxels / stride + 1, (size_t)1));
        for (size_t i = 0; samples && i < vol->num_voxels; i += stride) {
            if (bit_get(vol->done, i) && vol->values[i] != 0.0f) samples[count++] = vol->values[i];
        }
    } else {
        samples = (float*)md_temp_alloc(temp, sizeof(float) * MD_MAX(w.num_samples, (size_t)1));
        for (size_t i = 0; samples && i < w.num_samples; ++i) {
            float v;
            if (field_sample(&v, *vol, w.samples + 3 * i)) samples[count++] = v;
        }
    }
    vol->num_surface_samples = count;
    if (count == 0) {
        vol->surface_min = vol->surface_max = vol->surface_lo = vol->surface_hi = vol->surface_mean = 0.0f;
        return;
    }
    double sum = 0.0;
    for (size_t i = 0; i < count; ++i) sum += samples[i];
    vol->surface_mean = (float)(sum / (double)count);
    const size_t lo_idx = (size_t)(0.01 * (double)(count - 1));
    const size_t hi_idx = (size_t)(0.99 * (double)(count - 1));
    std::nth_element(samples, samples + lo_idx, samples + count);
    vol->surface_lo = samples[lo_idx];
    std::nth_element(samples, samples + hi_idx, samples + count);
    vol->surface_hi = samples[hi_idx];
    vol->surface_min = *std::min_element(samples, samples + count);
    vol->surface_max = *std::max_element(samples, samples + count);
}

static void count_left(SurfaceFieldVolume* vol, SurfaceFieldWork* w) {
    size_t n = 0;
    for (size_t i = 0; i < vol->num_voxels; ++i) n += (w->want[i] && !bit_get(vol->done, i));
    w->num_left = n;
}

// ---------------------------------------------------------------------------
// Evaluation
// ---------------------------------------------------------------------------

// The positions of the voxels wanted that hold no value yet: cpu_index, cpu_xyz (bohr), cpu_count
static bool collect_wanted(SurfaceFieldVolume* vol, SurfaceFieldWork* w) {
    const size_t n = w->num_left;
    w->cpu_index = (uint32_t*)malloc(sizeof(uint32_t) * n);
    w->cpu_xyz   = (float*)malloc(sizeof(float) * 3 * n);
    w->cpu_out   = (double*)malloc(sizeof(double) * n);
    if (!w->cpu_index || !w->cpu_xyz || !w->cpu_out) {
        work_cpu_free(w);
        return false;
    }
    const md_grid_t& grid = vol->grid;
    const size_t nx = grid.dim[0], ny = grid.dim[1];
    size_t m = 0;
    for (size_t idx = 0; idx < vol->num_voxels && m < n; ++idx) {
        if (!w->want[idx] || bit_get(vol->done, idx)) continue;
        const size_t i = idx % nx, j = (idx / nx) % ny, k = idx / (nx * ny);
        const float l[3] = { ((float)i + 0.5f) * grid.spacing.x, ((float)j + 0.5f) * grid.spacing.y, ((float)k + 0.5f) * grid.spacing.z };
        for (int a = 0; a < 3; ++a) {
            // orientation columns are the grid axes in world space
            w->cpu_xyz[3 * m + a] = grid.origin.elem[a] + grid.orientation.elem[0][a] * l[0] + grid.orientation.elem[1][a] * l[1] + grid.orientation.elem[2][a] * l[2];
        }
        w->cpu_index[m++] = (uint32_t)idx;
    }
    w->cpu_count = m;
    return true;
}

// The voxels wanted that hold no value yet, on the CPU's worker threads: a pool task over copies of
// their positions
static bool start_cpu(SurfaceFieldVolume* vol, SurfaceFieldWork* w) {
    if (!collect_wanted(vol, w)) return false;
    const uint32_t m = (uint32_t)w->cpu_count;
    w->cpu_data = w->source.data;
    // A point of a QM density's potential is ~0.1-1 ms of work, of a few point charges microseconds
    const uint64_t work = field_data_work_per_point(w->cpu_data);
    const uint32_t grain = (uint32_t)MD_CLAMP(1000000 / MD_MAX(work, (uint64_t)1), (uint64_t)8, (uint64_t)1024);
    w->cpu_task.start_for(md_str_from_cstr(surface_field_kind_info(w->kind).label), m, grain, [w](uint32_t beg, uint32_t end) {
        evaluate_points_range(w->cpu_out, w->cpu_xyz, beg, end, w->cpu_data);
    });
    w->stage = SurfaceFieldWork::Cpu;
    return true;
}

#if MD_ENABLE_GPU
// The voxels wanted that hold no value yet, as a job on the device into the work's own texture. With a
// far field only the 4x4x4 bricks holding such a voxel are evaluated, and every voxel of those is kept
// (they are right, and the band moves with the isovalues); without one the whole grid is. False when
// the device cannot serve it - point multipoles (which md_gto_int evaluates on the CPU only), no
// texture, no job - and the CPU takes over then.
// The points in Morton order, their voxels with them: the band in scanline order makes groups of points that span the
// molecule (a protein's: ~35 bohr, 440-480 AOs reaching each group) where in Morton order they are 1.4-3.3 bohr
// across with 130-180, 6-11 times less work (1152 atoms, def2-SV(P), 4 to 8 samples per A)
static bool points_morton_order(SurfaceFieldWork* w) {
    const size_t m = w->cpu_count;
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    uint32_t* order = (uint32_t*)md_temp_alloc(temp, sizeof(uint32_t) * MD_MAX(m, (size_t)1));
    float*    xyz   = (float*)md_temp_alloc(temp, sizeof(float) * 3 * MD_MAX(m, (size_t)1));
    uint32_t* index = (uint32_t*)md_temp_alloc(temp, sizeof(uint32_t) * MD_MAX(m, (size_t)1));
    if (!order || !xyz || !index) return false;
    md_gto_iso_gpu_morton_order(order, w->cpu_xyz, 0, m);
    for (size_t r = 0; r < m; ++r) {
        md_memcpy(xyz + 3 * r, w->cpu_xyz + 3 * (size_t)order[r], sizeof(float) * 3);
        index[r] = w->cpu_index[order[r]];
    }
    md_memcpy(w->cpu_xyz, xyz, sizeof(float) * 3 * m);
    md_memcpy(w->cpu_index, index, sizeof(uint32_t) * m);
    return true;
}

// An orbital ratio at the voxels wanted that hold no value yet, as points on the device (md_gto_iso_gpu_evaluate_job_*,
// in Morton order): only the band, no texture; once the job is done both sums are read back and divided on the host
static bool start_gpu_ratio(SurfaceFieldVolume* vol, SurfaceFieldWork* w) {
    md_gpu_stream_t stream = w->stream;
    md_gto_iso_gpu_set_t* set = source_ratio_gpu(&w->source, stream);
    if (!set || !collect_wanted(vol, w)) return false;
    const size_t m = w->cpu_count;
    const size_t out_bytes = ratio_gpu_bytes(w->source.data.ratio, m);
    w->pts_gpu = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, sizeof(float) * 3 * MD_MAX(m, (size_t)1));
    w->out_gpu = md_gpu_malloc(stream, MD_GPU_MEM_DEVICE, out_bytes);
    bool ok = m > 0 && w->pts_gpu.gpu && w->out_gpu.gpu && points_morton_order(w);
    ok = ok && md_gpu_upload(stream, w->pts_gpu.gpu, w->cpu_xyz, sizeof(float) * 3 * m);
    md_gto_iso_gpu_eval_job_t* job = ok ? ratio_gpu_job(stream, set, w->pts_gpu.gpu, 0, m, w->out_gpu.gpu, w->source.data.ratio) : nullptr;
    if (!job) {
        work_cpu_free(w);
        return false;
    }
    start_gpu_job(&w->job, job, md_str_from_cstr(surface_field_kind_info(w->kind).label));
    w->ratio_points = true;
    w->stage = SurfaceFieldWork::Gpu;
    return true;
}

// The ratio's values are on the device (the job is done): to the host, looked for later
static bool start_ratio_readback(SurfaceFieldWork* w) {
    const size_t out_bytes = ratio_gpu_bytes(w->source.data.ratio, w->cpu_count);
    w->rb = md_gpu_malloc(w->stream, MD_GPU_MEM_HOST_READ, out_bytes);
    if (!w->rb.cpu || !md_gpu_copy(w->stream, w->rb.gpu, w->out_gpu.gpu, out_bytes)) {
        if (w->rb.gpu) md_gpu_free(w->stream, w->rb.gpu);
        w->rb = {};
        return false;
    }
    w->rb_sync = md_gpu_stream_record(w->stream);
    w->stage = SurfaceFieldWork::Readback;
    return true;
}

static bool start_gpu(SurfaceFieldVolume* vol, SurfaceFieldWork* w) {
    if (w->source.data.ratio) return start_gpu_ratio(vol, w);
    md_gpu_stream_t stream = w->stream;
    md_gto_int_gpu_charges_t gq = source_gpu(&w->source, stream);
    if (!gq) return false;
    const md_grid_t& grid = vol->grid;
    const int nx = grid.dim[0], ny = grid.dim[1], nz = grid.dim[2];
    if (!w->tex || w->tex_dim[0] != nx || w->tex_dim[1] != ny || w->tex_dim[2] != nz) {
        if (w->tex) md_gpu_texture_destroy(w->tex);
        md_gpu_texture_desc_t td = {};
        td.type   = MD_GPU_TEX_3D;
        td.format = MD_GPU_FORMAT_R32_FLOAT;
        td.usage  = MD_GPU_TEX_STORAGE;
        td.width  = (uint32_t)nx;
        td.height = (uint32_t)ny;
        td.depth_or_layers = (uint32_t)nz;
        td.label  = "surface field";
        w->tex = md_gpu_texture_create(stream, &td);
        w->tex_dim[0] = nx; w->tex_dim[1] = ny; w->tex_dim[2] = nz;
        if (!w->tex) {
            MD_LOG_ERROR("Surface field: no %dx%dx%d texture on the device", nx, ny, nz);
            w->tex_dim[0] = w->tex_dim[1] = w->tex_dim[2] = 0;
            return false;
        }
    }

    // What to evaluate, and what will have been
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    uint8_t* mask = (uint8_t*)md_temp_alloc(temp, vol->num_voxels);
    if (!mask) return false;
    for (size_t i = 0; i < vol->num_voxels; ++i) mask[i] = (w->want[i] && !bit_get(vol->done, i)) ? 1 : 0;
    if (w->source.data.charges->num_nodes > 0) {
        const int bx = (nx + 3) / 4, by = (ny + 3) / 4, bz = (nz + 3) / 4;
        uint8_t* brick = (uint8_t*)md_temp_alloc(temp, (size_t)bx * by * bz);
        if (!brick) return false;
        md_memset(brick, 0, (size_t)bx * by * bz);
        for (int z = 0; z < nz; ++z) for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) {
            if (mask[((size_t)z * ny + y) * nx + x]) brick[((size_t)(z / 4) * by + y / 4) * bx + x / 4] = 1;
        }
        for (int z = 0; z < nz; ++z) for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) {
            w->got[((size_t)z * ny + y) * nx + x] = brick[((size_t)(z / 4) * by + y / 4) * bx + x / 4];
        }
    } else {
        md_memset(w->got, 1, vol->num_voxels);
    }

    md_gto_int_gpu_potential_desc_t pd = {};
    pd.charges          = gq;
    pd.out_tex          = w->tex;
    pd.grid             = &grid;
    pd.sample_offset[0] = pd.sample_offset[1] = pd.sample_offset[2] = 0.5f;   // voxel centres, as the GL texture
    pd.op               = MD_GTO_OP_SET;
    pd.voxel_mask       = mask;     // copied by the job
    md_gto_int_gpu_job_t* job = md_gto_int_gpu_potential_job_begin(stream, &pd);
    if (!job) return false;
    start_gpu_job(&w->job, job, md_str_from_cstr(surface_field_kind_info(w->kind).label));
    w->stage = SurfaceFieldWork::Gpu;
    return true;
}

// The job is done: the texture to the host, looked for later
static bool start_readback(SurfaceFieldVolume* vol, SurfaceFieldWork* w) {
    const size_t bytes = sizeof(float) * vol->num_voxels;
    w->rb = md_gpu_malloc(w->stream, MD_GPU_MEM_HOST_READ, bytes);
    if (!w->rb.cpu) {
        MD_LOG_ERROR("Surface field: failed to allocate %zu bytes of readback", bytes);
        return false;
    }
    md_gpu_tex_region_t region = {};
    region.extent[0] = (uint32_t)vol->grid.dim[0];
    region.extent[1] = (uint32_t)vol->grid.dim[1];
    region.extent[2] = (uint32_t)vol->grid.dim[2];
    if (!md_gpu_copy_from_texture(w->stream, w->rb.gpu, w->tex, &region)) {
        md_gpu_free(w->stream, w->rb.gpu);
        w->rb = {};
        return false;
    }
    w->rb_sync = md_gpu_stream_record(w->stream);
    w->stage = SurfaceFieldWork::Readback;
    return true;
}
#endif

static uint64_t field_upload_count = 0;   // SurfaceFieldVolume::version: unique across volumes and their lives

static void field_upload(SurfaceFieldVolume* vol) {
    vol->version = ++field_upload_count;
    const int* dim = vol->grid.dim;
    if (!vol->tex_id) {
        gl::init_texture_3D(&vol->tex_id, dim[0], dim[1], dim[2], GL_R32F);
    } else {
        int tex_dim[3] = {};
        gl::get_texture_dim(tex_dim, vol->tex_id);
        if (tex_dim[0] != dim[0] || tex_dim[1] != dim[1] || tex_dim[2] != dim[2]) {
            gl::init_texture_3D(&vol->tex_id, dim[0], dim[1], dim[2], GL_R32F);
        }
    }
    const size_t bytes = sizeof(float) * vol->num_voxels;
    if (void* dst = gl::pbo_upload_begin(bytes)) {
        md_memcpy(dst, vol->values, bytes);
        if (!gl::pbo_upload_end_texture_3D(vol->tex_id, 0, GL_R32F)) {
            gl::set_texture_3D_data(vol->tex_id, 0, vol->values, GL_R32F);
        }
    } else {
        gl::set_texture_3D_data(vol->tex_id, 0, vol->values, GL_R32F);
    }
    vol->num_uploaded = vol->num_evaluated;
}

// The values, the span over the surfaces, the texture: after new values or a new band
static void field_publish(SurfaceFieldVolume* vol, SurfaceFieldWork* w) {
    surface_statistics(vol, *w);
    // all of the grid: for its owner to take whole, once complete (no texture of its own)
    if (w->full) return;
    if (!vol->tex_id || vol->num_uploaded != vol->num_evaluated) {
        field_upload(vol);
    }
}

// What the evaluation made, into the values
static void merge(SurfaceFieldVolume* vol, SurfaceFieldWork* w, const float* v, bool on_gpu) {
    size_t n = 0;
    for (size_t i = 0; i < vol->num_voxels; ++i) {
        if (!w->got[i] || bit_get(vol->done, i)) continue;
        vol->values[i] = v[i];
        bit_set(vol->done, i);
        n += 1;
    }
    vol->num_evaluated += n;
    vol->complete = vol->num_evaluated == vol->num_voxels;
    vol->on_gpu = on_gpu;
}

bool surface_field_poll(SurfaceFieldVolume* vol) {
    MD_ASSERT(vol);
    SurfaceFieldWork* w = vol->work;
    if (!w) return false;
    const char* name = surface_field_kind_info(w->kind).label;
    source_poll(&w->source, vol->source_hash, w->stream, name);

    bool changed = false;
    switch (w->stage) {
#if MD_ENABLE_GPU
    case SurfaceFieldWork::Gpu: {
        // advanced once a frame with every step job (task_system::poll), listed in the overlay while it runs
        const task_system::Status st = w->job.status();
        if (st == task_system::Status::Running) break;
        if (st == task_system::Status::Cancelled) {
            // from the overlay: what it holds is not the field's. Not asked again until the band or the source changes
            work_cpu_free(w);
            w->stage = SurfaceFieldWork::Idle;
            w->num_left = 0;
            break;
        }
        const bool ok = st == task_system::Status::Completed && (w->ratio_points ? start_ratio_readback(w) : start_readback(vol, w));
        if (!ok) {
            MD_LOG_ERROR("Surface field '%s': the evaluation on the GPU failed, the CPU takes over", name);
            work_cpu_free(w);
            w->gpu_failed = true;
            w->stage = SurfaceFieldWork::Idle;
        }
        break;
    }
    case SurfaceFieldWork::Readback:
        if (!md_gpu_sync_is_complete(w->rb_sync)) break;
        if (w->ratio_points) {
            // the points' values, to their voxels
            const size_t m = w->cpu_count;
            float* v = (float*)malloc(sizeof(float) * MD_MAX(m, (size_t)1));
            if (v) {
                ratio_gpu_values(v, w->rb.cpu, m, w->source.data.ratio);
                size_t n = 0;
                for (size_t i = 0; i < m; ++i) {
                    const uint32_t idx = w->cpu_index[i];
                    vol->values[idx] = v[i];
                    if (!bit_get(vol->done, idx)) {
                        bit_set(vol->done, idx);
                        n += 1;
                    }
                }
                vol->num_evaluated += n;
                vol->complete = vol->num_evaluated == vol->num_voxels;
                vol->on_gpu = true;
                free(v);
            }
            work_cpu_free(w);
        } else {
            merge(vol, w, (const float*)w->rb.cpu, true);
        }
        md_gpu_free(w->stream, w->rb.gpu);
        w->rb = {};
        w->stage = SurfaceFieldWork::Idle;
        changed = true;
        MD_LOG_DEBUG("Surface field '%s': %zu of %zu voxels evaluated on the GPU in %.1f ms (over frames)", name, vol->num_evaluated, vol->num_voxels,
                     md_tick_to_milliseconds(md_tick_now() - w->t0));
        break;
#endif
    case SurfaceFieldWork::Cpu: {
        if (w->cpu_task.running()) break;
        if (w->cpu_task.status() == task_system::Status::Cancelled) {
            // stopped part of the way (a load): what it holds is not the field's, so it is not taken
            work_cpu_free(w);
            w->stage = SurfaceFieldWork::Idle;
            break;
        }
        // the values for those voxels, as a field the size of the grid would be (merge reads got)
        md_memset(w->got, 0, vol->num_voxels);
        for (size_t m = 0; m < w->cpu_count; ++m) {
            vol->values[w->cpu_index[m]] = (float)w->cpu_out[m];
        }
        size_t n = 0;
        for (size_t m = 0; m < w->cpu_count; ++m) {
            if (!bit_get(vol->done, w->cpu_index[m])) {
                bit_set(vol->done, w->cpu_index[m]);
                n += 1;
            }
        }
        vol->num_evaluated += n;
        vol->complete = vol->num_evaluated == vol->num_voxels;
        vol->on_gpu = false;
        MD_LOG_DEBUG("Surface field '%s': %zu voxels evaluated on the CPU in %.1f ms (on worker threads)", name, w->cpu_count,
                     md_tick_to_milliseconds(md_tick_now() - w->t0));
        work_cpu_free(w);
        w->stage = SurfaceFieldWork::Idle;
        changed = true;
        break;
    }
    default:
        break;
    }

    if (changed) count_left(vol, w);

    // What is left of the band, once the distribution is there
    if (w->stage == SurfaceFieldWork::Idle && w->num_left > 0 && source_ready(w->source, vol->source_hash)) {
        w->t0 = md_tick_now();
        bool started = false;
#if MD_ENABLE_GPU
        if (!w->gpu_failed && w->stream) {
            started = start_gpu(vol, w);
            if (!started) w->gpu_failed = true;
        }
#endif
        if (!started) start_cpu(vol, w);
    }

    if (changed) {
        field_publish(vol, w);
        // Everything there is to evaluate is: the distribution has no further use
        if (vol->complete && w->stage == SurfaceFieldWork::Idle) source_drop_charges(&w->source, w->stream);
    }

    return changed;
}

bool surface_field_busy(const SurfaceFieldVolume& vol) {
    const SurfaceFieldWork* w = vol.work;
    if (!w) return false;
    if (w->stage != SurfaceFieldWork::Idle || source_building(w->source)) return true;
    // values wanted that will come once the distribution does
    return w->num_left > 0 && !source_failed(w->source, vol.source_hash) && source_ready(w->source, vol.source_hash);
}

bool surface_field_update(SurfaceFieldVolume* vol, const SurfaceFieldDesc& desc) {
    MD_ASSERT(vol);
    MD_ASSERT(desc.sys);
    MD_ASSERT(desc.grid);

    if (!vol->work) vol->work = new SurfaceFieldWork();
    SurfaceFieldWork* w = vol->work;
    if (desc.gpu_stream) w->stream = desc.gpu_stream;
    w->kind = desc.kind;

    const md_grid_t& dgrid = *desc.grid;
    const md_grid_t  fgrid = surface_field_grid(desc.kind, dgrid);

    if (desc.source_hash != vol->source_hash || !vol->values || !grid_same(vol->grid, fgrid)) {
        // What is under way is of the old source; the texture keeps its values until new ones come
        work_cancel(w);
        field_volume_reset(vol, fgrid);
        vol->source_hash = desc.source_hash;
        vol->band_hash = 0;
        w->gpu_failed = false;      // that was of the old source (point multipoles, say)
    }
    if (source_failed(w->source, desc.source_hash)) {
        vol->band_hash = desc.band_hash;   // nothing to do for it: not asked again
        return false;
    }
    if (desc.band_hash == vol->band_hash) {
        return true;
    }

    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };

    // All of it: no band, no surfaces
    w->full = desc.density == nullptr;
    if (w->full) {
        md_memset(w->want, 1, vol->num_voxels);
        w->num_samples = 0;
        count_left(vol, w);
        vol->band_hash = desc.band_hash;
        if (w->num_left > 0) source_request(&w->source, desc);
        surface_field_poll(vol);
        field_publish(vol, w);
        return true;
    }

    // The band on the density grid, which the surfaces are drawn from, and the voxels of the field grid
    // it needs
    const size_t num_dvox = md_grid_num_points(&dgrid);
    uint8_t* dmask = (uint8_t*)md_temp_alloc(temp, num_dvox);
    band_mask(dmask, desc.density, dgrid.dim, desc.iso_values, desc.num_iso);
    const bool same_dim = vol->grid.dim[0] == dgrid.dim[0] && vol->grid.dim[1] == dgrid.dim[1] && vol->grid.dim[2] == dgrid.dim[2];
    if (same_dim) {
        md_memcpy(w->want, dmask, vol->num_voxels);
    } else {
        band_to_field(w->want, dmask, dgrid.dim, vol->grid.dim, temp);
    }
    surface_samples_collect(w, *vol, dgrid.dim, desc.density, dmask, desc.iso_values, desc.num_iso);
    count_left(vol, w);
    vol->band_hash = desc.band_hash;

    if (w->num_left > 0) source_request(&w->source, desc);
    surface_field_poll(vol);    // starts what can be at once
    field_publish(vol, w);      // the span over the new band, of what values there are
    return true;
}

void surface_field_invalidate(SurfaceFieldVolume* vol) {
    MD_ASSERT(vol);
    vol->source_hash = 0;
    vol->band_hash = 0;
    if (vol->work) {
        work_cancel(vol->work);
        source_free(&vol->work->source, vol->work->stream);
    }
}

ColorScaleSpan surface_field_span(const SurfaceFieldVolume& vol) {
    ColorScaleSpan span;
    if (vol.num_surface_samples == 0) return span;
    span.valid = true;
    span.min = vol.surface_min;
    span.max = vol.surface_max;
    span.lo  = vol.surface_lo;
    span.hi  = vol.surface_hi;
    span.mean = vol.surface_mean;
    span.has_mean = true;
    return span;
}

uint32_t surface_field_colormap_texture(SurfaceFieldVolume* vol, int colormap) {
    MD_ASSERT(vol);
    if (vol->colormap_tex && vol->colormap == colormap) {
        return vol->colormap_tex;
    }
    const int res = 256;
    uint32_t pixels[256];
    for (int i = 0; i < res; ++i) {
        ImVec4 col = ImPlot::SampleColormap((float)i / (float)(res - 1), colormap);
        col.w = 1.0f;
        pixels[i] = ImGui::ColorConvertFloat4ToU32(col);
    }
    if (!vol->colormap_tex) {
        gl::init_texture_2D(&vol->colormap_tex, res, 1, GL_RGBA8);
    }
    gl::set_texture_2D_data(vol->colormap_tex, 0, pixels, GL_RGBA8);
    vol->colormap = colormap;
    return vol->colormap_tex;
}

void surface_field_free(SurfaceFieldVolume* vol) {
    MD_ASSERT(vol);
    md_allocator_i* heap = md_get_heap_allocator();
    work_destroy(vol->work);
    if (vol->values) md_free(heap, vol->values, sizeof(float) * vol->num_voxels);
    if (vol->done)   md_free(heap, vol->done, sizeof(uint64_t) * ((vol->num_voxels + 63) / 64));
    if (vol->tex_id)       gl::free_texture(&vol->tex_id);
    if (vol->colormap_tex) gl::free_texture(&vol->colormap_tex);
    *vol = SurfaceFieldVolume{};
}

// ---------------------------------------------------------------------------
// Field at points
// ---------------------------------------------------------------------------
struct SurfaceFieldPointsWork {
    md_gpu_stream_t  stream = nullptr;
    SurfaceFieldKind kind = SurfaceFieldKind::EmbeddingPotential;
    FieldSource      source;
    uint64_t         source_hash = 0;   // what the evaluation under way is of

    enum Stage { None, Charges, Gpu, Readback, Cpu, Done, Failed } stage = None;
    md_tick_t t0 = 0;
    float*    xyz = nullptr;            // the points on the host, packed float3, when given there
    size_t    count = 0;
    float*    values = nullptr;         // [count] once done
#if MD_ENABLE_GPU
    md_gpu_mem_t gpu_xyz = {};          // the points on the device, when given there
    uint32_t     gpu_stride = 0;
    md_gpu_mem_t gpu_out = {};
    md_gpu_mem_t rb = {};
    md_gpu_sync_t rb_sync = {};
    task_system::Job job;               // the evaluation on the device, listed in the overlay while it runs
    bool         ratio = false;         // gpu_out and rb hold both fields of an orbital ratio
#endif
    task_system::Job cpu_task;
    double*   cpu_out = nullptr;
    bool      on_gpu = false;
};

// Stops the evaluation under way and drops the points
static void points_cancel(SurfaceFieldPointsWork* w) {
#if MD_ENABLE_GPU
    w->job.cancel();
    // stream ordered: after whatever reads or writes them
    if (w->rb.gpu)      md_gpu_free(w->stream, w->rb.gpu);
    if (w->gpu_out.gpu) md_gpu_free(w->stream, w->gpu_out.gpu);
    if (w->gpu_xyz.gpu) md_gpu_free(w->stream, w->gpu_xyz.gpu);
    w->rb = {};
    w->gpu_out = {};
    w->gpu_xyz = {};
    w->ratio = false;
#endif
    w->cpu_task.cancel_and_wait();
    free(w->cpu_out);
    w->cpu_out = nullptr;
    free(w->xyz);
    w->xyz = nullptr;
    w->stage = SurfaceFieldPointsWork::None;
}

static bool points_start_cpu(SurfaceFieldPointsWork* w) {
    if (!w->xyz) return false;
    w->cpu_out = (double*)malloc(sizeof(double) * w->count);
    if (!w->cpu_out) return false;
    const FieldData d = w->source.data;
    const uint64_t work = field_data_work_per_point(d);
    const uint32_t grain = (uint32_t)MD_CLAMP(1000000 / MD_MAX(work, (uint64_t)1), (uint64_t)8, (uint64_t)1024);
    w->cpu_task.start_for(md_str_from_cstr(surface_field_kind_info(w->kind).label), (uint32_t)w->count, grain, [w, d](uint32_t beg, uint32_t end) {
        evaluate_points_range(w->cpu_out, w->xyz, beg, end, d);
    });
    w->stage = SurfaceFieldPointsWork::Cpu;
    w->on_gpu = false;
    return true;
}

#if MD_ENABLE_GPU
static bool points_start_gpu(SurfaceFieldPointsWork* w) {
    const bool ratio = w->source.data.ratio != nullptr;
    md_gto_int_gpu_charges_t gq  = ratio ? nullptr : source_gpu(&w->source, w->stream);
    md_gto_iso_gpu_set_t*    set = ratio ? source_ratio_gpu(&w->source, w->stream) : nullptr;
    if (!gq && !set) return false;
    md_gpu_addr_t xyz = w->gpu_xyz.gpu;
    uint32_t stride = w->gpu_stride;
    if (!xyz) {
        if (!w->xyz) return false;
        // not on the device: up they go
        const size_t bytes = sizeof(float) * 3 * w->count;
        w->gpu_xyz = md_gpu_malloc(w->stream, MD_GPU_MEM_DEVICE, bytes);
        void* dst = w->gpu_xyz.gpu ? md_gpu_upload_begin(w->stream, w->gpu_xyz.gpu, bytes) : nullptr;
        if (!dst) return false;
        md_memcpy(dst, w->xyz, bytes);
        md_gpu_upload_end(w->stream);
        xyz = w->gpu_xyz.gpu;
        stride = 0;
    }
    const md_str_t label = md_str_from_cstr(surface_field_kind_info(w->kind).label);
    if (ratio) {
        // where the points are (a mesh's vertices, in a coherent order already), as a job; read back with the count of
        // failures once it is done
        if (w->gpu_out.gpu) md_gpu_free(w->stream, w->gpu_out.gpu);
        w->gpu_out = md_gpu_malloc(w->stream, MD_GPU_MEM_DEVICE, ratio_gpu_bytes(w->source.data.ratio, w->count));
        md_gto_iso_gpu_eval_job_t* job = w->gpu_out.gpu ? ratio_gpu_job(w->stream, set, xyz, stride, w->count, w->gpu_out.gpu, w->source.data.ratio) : nullptr;
        if (!job) return false;
        start_gpu_job(&w->job, job, label);
        w->ratio = true;
        w->stage = SurfaceFieldPointsWork::Gpu;
        w->on_gpu = true;
        return true;
    }
    if (!w->gpu_out.gpu) w->gpu_out = md_gpu_malloc(w->stream, MD_GPU_MEM_DEVICE, sizeof(float) * w->count);
    if (!w->gpu_out.gpu) return false;
    md_gto_int_gpu_potential_xyz_desc_t pd = {};
    pd.charges       = gq;
    pd.xyz           = xyz;
    pd.xyz_stride    = stride;
    pd.num_xyz       = (uint32_t)w->count;
    pd.out_potential = w->gpu_out.gpu;
    md_gto_int_gpu_job_t* job = md_gto_int_gpu_potential_xyz_job_begin(w->stream, &pd);
    if (!job) return false;
    start_gpu_job(&w->job, job, label);
    w->stage = SurfaceFieldPointsWork::Gpu;
    w->on_gpu = true;
    return true;
}
#endif

// The distribution is there: on the device where it can be, else on the CPU
static void points_start(SurfaceFieldPointsWork* w) {
#if MD_ENABLE_GPU
    if (w->stream && points_start_gpu(w)) return;
#endif
    if (!points_start_cpu(w)) {
        MD_LOG_ERROR("Surface field: the points cannot be evaluated where they are");
        w->stage = SurfaceFieldPointsWork::Failed;
    }
}

bool surface_field_points_begin(SurfaceFieldPoints* fp, const SurfaceFieldPointSet& points, const SurfaceFieldDesc& desc) {
    MD_ASSERT(fp);
    MD_ASSERT(desc.sys);
    if (!fp->work) fp->work = new SurfaceFieldPointsWork();
    SurfaceFieldPointsWork* w = fp->work;
    if (desc.gpu_stream) w->stream = desc.gpu_stream;
    w->kind = desc.kind;
    points_cancel(w);
    free(w->values);
    w->values = nullptr;
    w->count = points.count;
    w->source_hash = desc.source_hash;
    w->t0 = md_tick_now();
    if (points.count == 0) {
        w->stage = SurfaceFieldPointsWork::Done;
        return true;
    }
    if (source_failed(w->source, desc.source_hash)) return false;

    // The points, copied: the mesh they come from may go before the evaluation is done
    if (points.xyz) {
        w->xyz = (float*)malloc(sizeof(float) * 3 * points.count);
        if (w->xyz) md_memcpy(w->xyz, points.xyz, sizeof(float) * 3 * points.count);
    }
#if MD_ENABLE_GPU
    if (points.gpu_xyz && w->stream) {
        const uint32_t stride = points.gpu_stride ? points.gpu_stride : 12u;
        const size_t bytes = (size_t)stride * points.count;
        w->gpu_xyz = md_gpu_malloc(w->stream, MD_GPU_MEM_DEVICE, bytes);
        if (w->gpu_xyz.gpu && md_gpu_copy(w->stream, w->gpu_xyz.gpu, points.gpu_xyz, bytes)) {
            w->gpu_stride = stride;
        } else if (w->gpu_xyz.gpu) {
            md_gpu_free(w->stream, w->gpu_xyz.gpu);
            w->gpu_xyz = {};
        }
    }
    const bool have = w->xyz || w->gpu_xyz.gpu;
#else
    const bool have = w->xyz != nullptr;
#endif
    if (!have) return false;

    source_request(&w->source, desc);
    w->stage = SurfaceFieldPointsWork::Charges;
    return surface_field_points_poll(fp, nullptr, nullptr) != SurfaceFieldPointsStatus::Failed;   // starts what can be at once
}

SurfaceFieldPointsStatus surface_field_points_poll(SurfaceFieldPoints* fp, const float** values, size_t* count) {
    MD_ASSERT(fp);
    SurfaceFieldPointsWork* w = fp->work;
    if (!w) return SurfaceFieldPointsStatus::None;
    const char* name = surface_field_kind_info(w->kind).label;
    source_poll(&w->source, w->source_hash, w->stream, name);

    switch (w->stage) {
    case SurfaceFieldPointsWork::Charges:
        if (source_failed(w->source, w->source_hash)) {
            w->stage = SurfaceFieldPointsWork::Failed;
        } else if (source_ready(w->source, w->source_hash)) {
            points_start(w);
        } else if (!source_building(w->source)) {
            w->stage = SurfaceFieldPointsWork::Failed;   // nothing will come
        }
        break;
#if MD_ENABLE_GPU
    case SurfaceFieldPointsWork::Gpu: {
        // advanced once a frame with every step job (task_system::poll)
        const task_system::Status st = w->job.status();
        if (st == task_system::Status::Running) break;
        if (st == task_system::Status::Cancelled) {      // from the overlay: no values
            w->stage = SurfaceFieldPointsWork::Failed;
            break;
        }
        bool ok = st == task_system::Status::Completed;
        if (ok) {
            const size_t bytes = w->ratio ? ratio_gpu_bytes(w->source.data.ratio, w->count) : sizeof(float) * w->count;
            w->rb = md_gpu_malloc(w->stream, MD_GPU_MEM_HOST_READ, bytes);
            ok = w->rb.cpu && md_gpu_copy(w->stream, w->rb.gpu, w->gpu_out.gpu, bytes);
            if (!ok && w->rb.gpu) {
                md_gpu_free(w->stream, w->rb.gpu);
                w->rb = {};
            }
        }
        if (ok) {
            w->rb_sync = md_gpu_stream_record(w->stream);
            w->stage = SurfaceFieldPointsWork::Readback;
        } else {
            MD_LOG_ERROR("Surface field '%s': the evaluation at the points failed on the GPU, the CPU takes over", name);
            w->ratio = false;
            if (!points_start_cpu(w)) w->stage = SurfaceFieldPointsWork::Failed;
        }
        break;
    }
    case SurfaceFieldPointsWork::Readback:
        if (!md_gpu_sync_is_complete(w->rb_sync)) break;
        w->values = (float*)malloc(sizeof(float) * MD_MAX(w->count, (size_t)1));
        if (w->values) {
            if (w->ratio) ratio_gpu_values(w->values, w->rb.cpu, w->count, w->source.data.ratio);
            else         md_memcpy(w->values, w->rb.cpu, sizeof(float) * w->count);
        }
        md_gpu_free(w->stream, w->rb.gpu);
        w->rb = {};
        w->stage = w->values ? SurfaceFieldPointsWork::Done : SurfaceFieldPointsWork::Failed;
        break;
#endif
    case SurfaceFieldPointsWork::Cpu:
        if (w->cpu_task.running()) break;
        // stopped part of the way (a load): what it holds is not the field's
        if (w->cpu_task.status() == task_system::Status::Completed) {
            w->values = (float*)malloc(sizeof(float) * MD_MAX(w->count, (size_t)1));
            if (w->values) for (size_t i = 0; i < w->count; ++i) w->values[i] = (float)w->cpu_out[i];
        }
        free(w->cpu_out);
        w->cpu_out = nullptr;
        w->stage = w->values ? SurfaceFieldPointsWork::Done : SurfaceFieldPointsWork::Failed;
        break;
    default:
        break;
    }

    if (w->stage == SurfaceFieldPointsWork::Done) {
        // delivered once
        fp->on_gpu  = w->on_gpu;
        fp->seconds = md_tick_to_seconds(md_tick_now() - w->t0);
        if (values) *values = w->values;
        if (count)  *count = w->values ? w->count : 0;
        if (values || count) {
            w->stage = SurfaceFieldPointsWork::None;
#if MD_ENABLE_GPU
            // the points and the output on the device have done their part
            if (w->gpu_out.gpu) md_gpu_free(w->stream, w->gpu_out.gpu);
            if (w->gpu_xyz.gpu) md_gpu_free(w->stream, w->gpu_xyz.gpu);
            w->gpu_out = {};
            w->gpu_xyz = {};
#endif
            free(w->xyz);
            w->xyz = nullptr;
        }
        return SurfaceFieldPointsStatus::Done;
    }
    if (w->stage == SurfaceFieldPointsWork::Failed) {
        w->stage = SurfaceFieldPointsWork::None;
        return SurfaceFieldPointsStatus::Failed;
    }
    return w->stage == SurfaceFieldPointsWork::None ? SurfaceFieldPointsStatus::None : SurfaceFieldPointsStatus::Running;
}

void surface_field_points_free(SurfaceFieldPoints* fp) {
    MD_ASSERT(fp);
    if (SurfaceFieldPointsWork* w = fp->work) {
        points_cancel(w);
        source_free(&w->source, w->stream);
        free(w->values);
        delete w;
    }
    *fp = SurfaceFieldPoints{};
}

ColorScaleSpan surface_field_span_of(const float* values, size_t count) {
    ColorScaleSpan span;
    if (!values || count == 0) return span;
    md_temp_scope_t temp = md_temp_begin();
    MD_DEFER { md_temp_end(temp); };
    float* v = (float*)md_temp_alloc(temp, sizeof(float) * count);
    md_memcpy(v, values, sizeof(float) * count);
    const size_t lo_idx = (size_t)(0.01 * (double)(count - 1));
    const size_t hi_idx = (size_t)(0.99 * (double)(count - 1));
    span.valid = true;
    span.min = *std::min_element(v, v + count);
    span.max = *std::max_element(v, v + count);
    double sum = 0.0;
    for (size_t i = 0; i < count; ++i) sum += v[i];
    span.mean = (float)(sum / (double)count);
    span.has_mean = true;
    std::nth_element(v, v + lo_idx, v + count);
    span.lo = v[lo_idx];
    std::nth_element(v, v + hi_idx, v + count);
    span.hi = v[hi_idx];
    return span;
}
