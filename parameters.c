/*
 * Tunable parameters: the numeric options of the solver without a
 * command-line option of their own, by name, so that main.py (--set) and
 * the GUI (advanced tab) can change any of them.  See jardin.h.
 *
 * The tables of the options structs private to direct_methods.c (direct
 * methods, superposition, normalization, Patterson) are defined there; the
 * public ones here.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "jardin.h"

#define PARAM_MAX_SET 512

/* ---- the tables of the public options structs ---- */

#define F_D(s, f, lo, hi, h) {#f, PARAM_DOUBLE, offsetof(s, f), lo, hi, h}
#define F_S(s, f, lo, hi, h) {#f, PARAM_SIZE, offsetof(s, f), lo, hi, h}
#define F_I(s, f, lo, hi, h) {#f, PARAM_INT, offsetof(s, f), lo, hi, h}

static void init_dual_space(void *o) { dual_space_options_init((DualSpaceOptions *)o); }
static void init_charge_flipping(void *o) { charge_flipping_options_init((ChargeFlippingOptions *)o); }
static void init_symmetry(void *o) { symmetry_recovery_options_init((SymmetryRecoveryOptions *)o); }
static void init_atoms(void *o) { atom_assignment_options_init((AtomAssignmentOptions *)o); }
static void init_refinement(void *o) { refinement_options_init((RefinementOptions *)o); }
static void init_chemistry(void *o) { chemistry_check_options_init((ChemistryCheckOptions *)o); }

static const ParamField DUAL_SPACE_FIELDS[] = {
    F_S(DualSpaceOptions, mask_peaks, 0, 100000,
        "peaks in the mask (0: the expected number of atoms in the cell)"),
    F_D(DualSpaceOptions, min_distance, 0.0, 5.0,
        "mask peaks closer than this (A) to a higher peak are skipped"),
    F_D(DualSpaceOptions, free_lunch_factor, 1.0, 3.0,
        "automatic free-lunch limit: d_min / this factor"),
};

static const ParamField CHARGE_FLIPPING_FIELDS[] = {
    F_I(ChargeFlippingOptions, keep_f000, 0, 1,
        "1: F(000) left unconstrained in the magnitude projection; 0: set "
        "to 0"),
    F_S(ChargeFlippingOptions, convergence_window, 1, 1000,
        "convergence: R averaged over windows of this many cycles"),
    F_D(ChargeFlippingOptions, convergence_drop, 0.0, 0.9,
        "convergence: mean R of a window below (1 - this) x the highest "
        "window mean so far"),
    F_S(ChargeFlippingOptions, min_cycles, 0, 100000,
        "start-up cycles left out of the convergence reference"),
    F_S(ChargeFlippingOptions, extra_cycles, 0, 100000,
        "cycles run after convergence before the trial ends"),
    F_D(ChargeFlippingOptions, free_lunch_factor, 1.0, 3.0,
        "free lunch (when on): default extension limit d_min / this"),
};

static const ParamField SYMMETRY_FIELDS[] = {
    F_D(SymmetryRecoveryOptions, peak_separation, 0.0, 5.0,
        "peaks closer than this (A, symmetry included) are merged"),
    F_D(SymmetryRecoveryOptions, min_distance, 0.0, 5.0,
        "a peak within this distance (A) of a higher chosen peak is skipped"),
    F_D(SymmetryRecoveryOptions, sphere_radius, 0.1, 3.0,
        "radius (A) of the sphere the Q-peak densities are integrated in"),
    F_D(SymmetryRecoveryOptions, convergence, 0.0, 90.0,
        "density modification stops when the mean phase change (deg) is "
        "below this"),
    F_I(SymmetryRecoveryOptions, extend_phases, 0, 1,
        "1: the density modification also phases the weak reflections"),
};

static const ParamField ATOMS_FIELDS[] = {
    F_D(AtomAssignmentOptions, min_separation, 0.0, 5.0,
        "of peaks closer than this (A) only the stronger one is used"),
    F_D(AtomAssignmentOptions, carbon_min, 0.5, 3.0,
        "C-C bond range, lower limit (A)"),
    F_D(AtomAssignmentOptions, carbon_max, 0.5, 3.0,
        "C-C bond range, upper limit (A)"),
    F_S(AtomAssignmentOptions, carbon_group, 1, 1000,
        "minimum connected similar peaks for a carbon network"),
    F_D(AtomAssignmentOptions, boron_min, 0.5, 3.0,
        "B-B bond range, lower limit (A)"),
    F_D(AtomAssignmentOptions, boron_max, 0.5, 3.0,
        "B-B bond range, upper limit (A)"),
    F_S(AtomAssignmentOptions, boron_group, 1, 1000,
        "minimum connected similar peaks for a boron cage"),
    F_D(AtomAssignmentOptions, oxyanion_min, 0.5, 3.0,
        "X-O bond range of oxyanions, lower limit (A)"),
    F_D(AtomAssignmentOptions, oxyanion_max, 0.5, 3.0,
        "X-O bond range of oxyanions, upper limit (A)"),
    F_S(AtomAssignmentOptions, oxyanion_oxygens, 1, 12,
        "minimum oxygens around an oxyanion centre"),
    F_D(AtomAssignmentOptions, oxygen_separation, 0.5, 5.0,
        "oxygens of one anion are farther apart than this (A)"),
    F_D(AtomAssignmentOptions, exponent_min, 0.5, 3.0,
        "integral = k Z^p: lowest p tried"),
    F_D(AtomAssignmentOptions, exponent_max, 0.5, 3.0,
        "integral = k Z^p: highest p tried"),
    F_D(AtomAssignmentOptions, heavy_min_z, 1.0, 100.0,
        "heavy-atom rule applies from this estimated Z"),
    F_D(AtomAssignmentOptions, heavy_ratio, 1.0, 10.0,
        "a heavy peak this many times smaller gets a strictly lighter element"),
    F_D(AtomAssignmentOptions, unlisted_penalty, 0.0, 100.0,
        "cost per atom of an element not in SFAC"),
    F_D(AtomAssignmentOptions, unit_penalty, 0.0, 100.0,
        "cost per heavy atom beyond the UNIT formula"),
};

static const ParamField REFINEMENT_FIELDS[] = {
    F_S(RefinementOptions, max_rounds, 1, REFINEMENT_MAX_ROUNDS,
        "most rounds while the model still changes"),
    F_D(RefinementOptions, converged_change, 0.0, 1.0,
        "more rounds while wR2 drops by more than this fraction"),
    F_D(RefinementOptions, u_start, 0.0, 0.5, "starting Uiso (A^2)"),
    F_D(RefinementOptions, u_min, -0.1, 0.5, "lowest Uiso (A^2)"),
    F_D(RefinementOptions, u_max, 0.01, 2.0, "highest Uiso (A^2)"),
    F_D(RefinementOptions, max_shift, 0.01, 2.0,
        "largest position shift per cycle (A)"),
    F_D(RefinementOptions, wght_a, 0.0, 1.0,
        "weighting scheme w = 1/[s^2(Fo^2) + (a P)^2]: a"),
    F_D(RefinementOptions, damping, 0.0, 10.0,
        "Marquardt damping factor on the diagonal"),
    F_S(RefinementOptions, full_matrix_limit, 1, 100000,
        "full-matrix refinement up to this many parameters"),
    F_D(RefinementOptions, bond_tolerance, 0.0, 2.0,
        "bonded: d <= r_cov + r_cov + this (A)"),
    F_D(RefinementOptions, heavier_ratio, 0.0, 1.0,
        "Uiso below this times the neighbours': make heavier"),
    F_D(RefinementOptions, lighter_ratio, 1.0, 10.0,
        "Uiso above this times the neighbours': make lighter"),
    F_D(RefinementOptions, terminal_factor, 0.5, 5.0,
        "terminal atom reference: parent Uiso times this"),
    F_D(RefinementOptions, outlier_factor, 1.0, 100.0,
        "neighbours with Uiso above this times the median are ignored"),
    F_D(RefinementOptions, min_difference, 0.0, 0.5,
        "element changes need |U - U_ref| of at least this (A^2)"),
    F_D(RefinementOptions, heavy_min_z, 1.0, 100.0,
        "heavy-atom rule applies from this Z"),
    F_D(RefinementOptions, heavy_ratio, 1.0, 10.0,
        "heavy-atom rule ratio of estimated Z"),
    F_S(RefinementOptions, test_cycles, 1, 100,
        "cycles of the trial refinement of each proposed change"),
    F_D(RefinementOptions, worse_tolerance, 0.0, 0.5,
        "a change is kept when wR2 drops by more than this fraction"),
    F_D(RefinementOptions, min_distance, 0.1, 5.0,
        "atoms closer than this (A) are never both kept"),
    F_D(RefinementOptions, short_factor, 0.1, 1.5,
        "too short: below this times the sum of covalent radii"),
    F_D(RefinementOptions, isolation, 0.0, 10.0,
        "isolated: no atom within r_cov + r_cov + this (A)"),
    F_D(RefinementOptions, vanish_u, 0.01, 2.0,
        "atoms reaching this Uiso (A^2, and 4x the median) are killed"),
    F_D(RefinementOptions, killed_radius, 0.0, 5.0,
        "difference-map peaks this close (A) to a killed atom are not added"),
    F_D(RefinementOptions, min_electrons, 0.0, 100.0,
        "difference-map peaks need more electrons than this"),
    F_D(RefinementOptions, sphere_radius, 0.1, 3.0,
        "difference-map integration sphere radius (A)"),
    F_D(RefinementOptions, missing_factor, 0.5, 10.0,
        "electrons of a missing atom times this give its Z"),
    F_S(RefinementOptions, max_new, 0, 64,
        "atoms added from the difference map per round, at most"),
    F_S(RefinementOptions, max_residual, 0, 64,
        "residual Q-peaks listed, at most"),
};

static const ParamField CHEMISTRY_FIELDS[] = {
    F_I(ChemistryCheckOptions, enabled, 0, 1,
        "1: check geometry and element types after structure building "
        "(as --check-chemistry)"),
    F_I(ChemistryCheckOptions, apply, 0, 1,
        "1: make the element changes the check finds (to SFAC elements); "
        "0: only suggest them"),
    F_D(ChemistryCheckOptions, bond_tolerance, 0.0, 1.5,
        "bonded: distance <= sum of the covalent radii + this (A)"),
    F_D(ChemistryCheckOptions, min_bond, 0.0, 2.0,
        "shorter distances (A) are not counted as bonds"),
    F_D(ChemistryCheckOptions, chem_min, 0.5, 3.0,
        "CHEM: shortest distance (A) of the bonds whose angles count"),
    F_D(ChemistryCheckOptions, chem_max, 0.5, 3.0,
        "CHEM: longest distance (A) of the bonds whose angles count"),
    F_D(ChemistryCheckOptions, angle_min, 0.0, 180.0,
        "CHEM: smallest good angle (deg)"),
    F_D(ChemistryCheckOptions, angle_max, 0.0, 180.0,
        "CHEM: largest good angle (deg)"),
    F_D(ChemistryCheckOptions, acute_angle, 0.0, 180.0,
        "warn about angles below this (deg) at a non-metal (not 3-rings)"),
    F_D(ChemistryCheckOptions, short_factor, 0.0, 1.0,
        "warn about contacts below this x the sum of the covalent radii"),
    F_D(ChemistryCheckOptions, triple_bond, 0.5, 2.0,
        "a terminal C closer than this (A) to a C or N becomes O or N"),
};

#define TABLE(name, group, title, fields, type, init)                      \
    const ParamTable name = {group, title, fields,                          \
                             sizeof(fields) / sizeof(fields[0]),            \
                             sizeof(type), init}

TABLE(PARAMS_DUAL_SPACE, "dual_space", "Intrinsic phasing (internal)",
      DUAL_SPACE_FIELDS, DualSpaceOptions, init_dual_space);
TABLE(PARAMS_CHARGE_FLIPPING, "charge_flipping", "Charge flipping (internal)",
      CHARGE_FLIPPING_FIELDS, ChargeFlippingOptions, init_charge_flipping);
TABLE(PARAMS_SYMMETRY, "symmetry", "Symmetry recovery and density modification",
      SYMMETRY_FIELDS, SymmetryRecoveryOptions, init_symmetry);
TABLE(PARAMS_ATOMS, "atoms", "Atom identification", ATOMS_FIELDS,
      AtomAssignmentOptions, init_atoms);
TABLE(PARAMS_REFINEMENT, "refinement", "Least-squares refinement",
      REFINEMENT_FIELDS, RefinementOptions, init_refinement);
TABLE(PARAMS_CHEMISTRY, "chemistry", "Chemistry check (after structure building)",
      CHEMISTRY_FIELDS, ChemistryCheckOptions, init_chemistry);

/* ---- the registry ---- */

static const ParamTable *const TABLES[] = {
    &PARAMS_NORMALIZATION, &PARAMS_PATTERSON, &PARAMS_SUPERPOSITION,
    &PARAMS_DIRECT, &PARAMS_DUAL_SPACE, &PARAMS_CHARGE_FLIPPING,
    &PARAMS_SYMMETRY, &PARAMS_ATOMS, &PARAMS_REFINEMENT,
    &PARAMS_CHEMISTRY,
};
#define N_TABLES (sizeof(TABLES) / sizeof(TABLES[0]))

static struct {
    const ParamTable *table;
    size_t field;
    double value;
} set_values[PARAM_MAX_SET];
static size_t n_set;
static int suspended; /* reading the defaults */

static void param_write(const ParamField *f, void *options, double v)
{
    char *p = (char *)options + f->offset;

    switch (f->type) {
    case PARAM_SIZE:
        *(size_t *)p = (size_t)v;
        break;
    case PARAM_INT:
        *(int *)p = (int)v;
        break;
    default:
        *(double *)p = v;
    }
}

static double param_read(const ParamField *f, const void *options)
{
    const char *p = (const char *)options + f->offset;

    switch (f->type) {
    case PARAM_SIZE:
        return (double)*(const size_t *)p;
    case PARAM_INT:
        return (double)*(const int *)p;
    default:
        return *(const double *)p;
    }
}

void parameters_apply(const ParamTable *table, void *options)
{
    size_t i;

    if (suspended || options == NULL)
        return;
    for (i = 0; i < n_set; ++i)
        if (set_values[i].table == table)
            param_write(&table->fields[set_values[i].field], options,
                        set_values[i].value);
}

int jardin_parameter_set(const char *key, double value)
{
    const char *dot = key != NULL ? strchr(key, '.') : NULL;
    size_t t, f, i;

    if (dot == NULL)
        return 1;
    for (t = 0; t < N_TABLES; ++t) {
        const ParamTable *table = TABLES[t];

        if (strlen(table->group) != (size_t)(dot - key) ||
            strncmp(table->group, key, (size_t)(dot - key)) != 0)
            continue;
        for (f = 0; f < table->count; ++f) {
            const ParamField *field = &table->fields[f];

            if (strcmp(field->name, dot + 1) != 0)
                continue;
            if (!(value >= field->min && value <= field->max) ||
                (field->type != PARAM_DOUBLE && value != floor(value)))
                return 2;
            for (i = 0; i < n_set; ++i)
                if (set_values[i].table == table && set_values[i].field == f) {
                    set_values[i].value = value;
                    return 0;
                }
            if (n_set == PARAM_MAX_SET)
                return 3;
            set_values[n_set].table = table;
            set_values[n_set].field = f;
            set_values[n_set].value = value;
            ++n_set;
            return 0;
        }
    }
    return 1;
}

void jardin_parameter_reset(void)
{
    n_set = 0;
}

size_t jardin_parameter_count(void)
{
    size_t t, n = 0;

    for (t = 0; t < N_TABLES; ++t)
        n += TABLES[t]->count;
    return n;
}

int jardin_parameter_info(size_t index, char *key_out, size_t key_capacity,
                          const char **title, int *type, double *def,
                          double *min, double *max, const char **help)
{
    size_t t;

    for (t = 0; t < N_TABLES; ++t) {
        const ParamTable *table = TABLES[t];
        const ParamField *field;

        if (index >= table->count) {
            index -= table->count;
            continue;
        }
        field = &table->fields[index];
        if (key_out != NULL && key_capacity > 0) {
            size_t g = strlen(table->group), n = strlen(field->name);

            if (g + 1 + n + 1 > key_capacity)
                return 1;
            memcpy(key_out, table->group, g);
            key_out[g] = '.';
            memcpy(key_out + g + 1, field->name, n + 1);
        }
        if (title != NULL)
            *title = table->title;
        if (type != NULL)
            *type = (int)field->type;
        if (min != NULL)
            *min = field->min;
        if (max != NULL)
            *max = field->max;
        if (help != NULL)
            *help = field->help;
        if (def != NULL) {
            void *options = calloc(1, table->size);

            if (options == NULL)
                return 1;
            suspended = 1;
            table->init(options);
            suspended = 0;
            *def = param_read(field, options);
            free(options);
        }
        return 0;
    }
    return 1;
}

/* ---- the library's printed output ----
   Through the C runtime the library itself uses (a program around it may
   carry a different copy of the runtime, whose stdout is another buffer). */

void jardin_output_unbuffered(void)
{
    setvbuf(stdout, NULL, _IONBF, 0);
}

void jardin_output_flush(void)
{
    fflush(stdout);
}
