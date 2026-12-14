/*
 * jardin.h - shared types and helpers of the JardIN structure-solution
 * library (direct_methods.c, symmetry_recovery.c).
 */
#ifndef JARDIN_H
#define JARDIN_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

/* ------------------------------------------------------------------------
 * Crystal data
 * ------------------------------------------------------------------------ */

typedef enum {
    SOLUTION_STATUS_OK = 0,
    SOLUTION_STATUS_INVALID_ARGUMENT,
    SOLUTION_STATUS_OUT_OF_MEMORY,
    SOLUTION_STATUS_NO_REFLECTIONS,
    SOLUTION_STATUS_NOT_IMPLEMENTED
} SolutionStatus;

typedef enum {
    SOLUTION_METHOD_DIRECT = 0,
    SOLUTION_METHOD_INTRINSIC_PHASING,
    SOLUTION_METHOD_CHARGE_FLIPPING
} SolutionMethod;

typedef struct {
    double value;
    char *raw_value;
    int present;
} HklValue;

typedef struct {
    int h;
    int k;
    int l;
    HklValue *values;
    size_t value_count;
} Reflection;

typedef struct {
    Reflection *reflections;
    size_t reflection_count;
    size_t reflection_capacity;
    char **columns;
    size_t column_count;
    size_t column_capacity;
    char *source_path;
} HklData;

typedef struct {
    double a;
    double b;
    double c;
    double alpha;
    double beta;
    double gamma;
    double wavelength;
    int has_cell;
} UnitCell;

typedef struct {
    char *label;
    char *element;
    double x;
    double y;
    double z;
    double occupancy;
    double u_iso;
} StructureAtom;

typedef struct {
    UnitCell cell;
    char *space_group;
    char **symmetry_operations;
    size_t symmetry_operation_count;
    size_t symmetry_operation_capacity;
    StructureAtom *atoms;
    size_t atom_count;
    size_t atom_capacity;
    char **sfac;          /* SHELX SFAC element symbols (validated) */
    double *unit;         /* UNIT values, one per SFAC entry */
    size_t sfac_count;
    size_t sfac_capacity;
    int has_unit;         /* unit[] holds the input UNIT values */
    char *source_path;
} StructureData;

typedef struct {
    StructureData structure;
    HklData hkl;
} CrystalData;

typedef struct {
    SolutionStatus status;
    char message[192];
} SolutionResult;

/* ------------------------------------------------------------------------
 * Symmetry, maps and peaks
 * ------------------------------------------------------------------------ */

typedef struct {
    int m[3][3];
} RotationMatrix;

/* x' = R x + t; a reflection h (row vector) is equivalent to h R */
typedef struct {
    RotationMatrix rotation;
    double translation[3];
} SymmetryOperation;

typedef struct {
    size_t grid[3];  /* points along u, v, w */
    double *values;  /* grid[0]*grid[1]*grid[2] values, u fastest */
    UnitCell cell;   /* copy of the cell (has_cell = 0 if unknown) */
    double volume;   /* cell volume in A^3 (1 if no cell) */
    double d_min;    /* resolution of the data in A (0 if no cell) */
    double minimum;
    double maximum;
    double rms;      /* about the mean */
    double origin;   /* value at (0,0,0) */
    size_t reflection_count; /* reflections in the synthesis */
} PattersonMap;

typedef struct {
    double u;
    double v;
    double w;          /* fractional coordinates, in [0,1) */
    double height;     /* map value */
    double relative;   /* height relative to a reference (= 999) */
    double length;     /* vector length in A (0 if no cell) */
} PattersonPeak;

typedef struct {
    double re;
    double im;
} Complex;

/* (h,k,l) -> position index, |h|,|k|,|l| <= 511 */
typedef struct {
    size_t size;
    uint32_t *keys;  /* packed index + 1; 0 = empty */
    size_t *values;
} HklIndex;

/* ------------------------------------------------------------------------
 * Shared helpers (direct_methods.c)
 * ------------------------------------------------------------------------ */

/* Standard SHELXL weighting scheme written to every .res file:
   w = 1 / [sigma^2(Fo^2) + (a P)^2 + b P], P = (Fo^2 + 2 Fc^2) / 3 */
#define JARDIN_WGHT_A 0.1
#define JARDIN_WGHT_B 0.0

char *copy_string(const char *text);
int reserve_array(void **array, size_t *capacity, size_t needed,
                  size_t element_size);
void set_message(char *message, size_t capacity, const char *text);
/* `keyword text` as SHELX instruction lines of at most 80 characters,
   split at spaces (the continuation lines as REM) */
void write_shelx_text(FILE *file, const char *keyword, const char *text);
/* <stem of hkl_source, else structure_source, else "reflections"><suffix> */
char *derive_output_path(const char *hkl_source, const char *structure_source,
                         const char *suffix);
const char *element_symbol_canonical(const char *text);
int element_atomic_number(const char *symbol);      /* 0 if not an element */
const char *element_symbol_from_number(int z);      /* NULL outside 1..118 */

int parse_symop(const char *text, RotationMatrix *rotation,
                double translation[3]);
void apply_rotation(const RotationMatrix *r, int h, int k, int l,
                    int out[3]);
int compare_hkl(const int a[3], const int b[3]);

int reciprocal_metric(const UnitCell *cell, double g_star[3][3],
                      double *volume);
double vector_length(const UnitCell *cell, double u, double v, double w);
double reflection_s2(double g_star[3][3], int h, int k, int l);
double fractional_distance(const UnitCell *cell, const double a[3],
                           const double b[3]);

size_t next_fft_size(size_t n);
/* fft.c: in-place 3-D DFT, sum_j data_j exp(sign 2 pi i j.k / N), u
   fastest */
int fft_3d(Complex *data, const size_t grid[3], int sign);
/* Real map -> half spectrum out[k0 + (n0/2+1) (k1 + n1 k2)], k0 <= n0/2
   (the rest is F(-h) = conj F(h)); same values as fft_3d. */
int fft_3d_r2c(const double *in, Complex *out, const size_t grid[3],
               int sign);
/* Hermitian half spectrum (that layout) -> real map; `in` is overwritten. */
int fft_3d_c2r(Complex *in, double *out, const size_t grid[3], int sign);
/* The same with buffers and twiddle tables kept in `ws` between calls (for
   many transforms of one size, e.g. on one thread); results are identical.
   Start with {NULL}; fft_workspace_free releases it. */
typedef struct {
    void *opaque;
} FftWorkspace;
int fft_3d_r2c_ws(const double *in, Complex *out, const size_t grid[3],
                  int sign, FftWorkspace *ws);
int fft_3d_c2r_ws(Complex *in, double *out, const size_t grid[3], int sign,
                  FftWorkspace *ws);
void fft_workspace_free(FftWorkspace *ws);
double map_value(const PattersonMap *map, long iu, long iv, long iw);
void patterson_map_free(PattersonMap *map);
/* qsort comparator: descending on the first double of each element */
int compare_peak_candidates(const void *a, const void *b);
size_t find_map_peaks(const PattersonMap *map, PattersonPeak *peaks,
                      size_t max_peaks, int centrosymmetric,
                      double reference_height, double min_height);
/* SHELX .res with Q-peaks: CELL, the given LATT and SYMM cards, SFAC/UNIT
   from `structure` (C and ceil(peaks/2) without), REM `remarks`
   (NULL-terminated, may be NULL). */
SolutionStatus write_peaks_res(const char *path, const UnitCell *cell,
                               const StructureData *structure,
                               const PattersonPeak *peaks, size_t peak_count,
                               int latt, const char *const *symm,
                               size_t symm_count, const char *title,
                               const char *const *remarks);

int hkl_pack(int h, int k, int l, uint32_t *key);
int hkl_index_init(HklIndex *index, size_t count);
void hkl_index_free(HklIndex *index);
void hkl_index_put(HklIndex *index, uint32_t key, size_t value);
int hkl_index_get(const HklIndex *index, int h, int k, int l, size_t *value);

/* CCP4/MRC-2014 map file (mode 2, P1, whole cell) with a label */
SolutionStatus map_write_ccp4(const PattersonMap *map, const char *path,
                              const char *label);

/* ------------------------------------------------------------------------
 * Parallel loops (parallel.c)
 * ------------------------------------------------------------------------ */

/* one iteration: `worker` (0..threads-1) identifies the thread */
typedef void (*ParallelTask)(void *context, size_t index, size_t worker);
/* Runs task for index 0..count-1 on up to `threads` threads (this one
   included) and returns when all are done; 0 if threads cannot be made. */
int parallel_for(size_t count, size_t threads, ParallelTask task,
                 void *context);
size_t parallel_cpu_count(void);
double parallel_wall_time(void); /* seconds, for timing */

/* ------------------------------------------------------------------------
 * Educational step recording (educational.c)
 * ------------------------------------------------------------------------ */

typedef struct {
    char *directory;  /* where the maps and steps.jsonl are written */
    FILE *log;        /* steps.jsonl: one JSON object per step */
    int count;        /* steps written */
} StepWriter;

/* Opens <directory>/steps.jsonl; returns 0 (writer stays closed) on
   failure or with no directory.  All step_* calls are no-ops on a NULL or
   closed writer. */
int step_writer_open(StepWriter *writer, const char *directory);
void step_writer_close(StepWriter *writer);
/* a step without a map or peaks (numbers in extra_json, a JSON object) */
void step_info(StepWriter *writer, const char *name, const char *title,
               const char *description, const char *extra_json);
/* a step with a 3-D map (written as <NN>_<name>.ccp4) and optional peaks */
void step_map(StepWriter *writer, const char *name, const char *title,
              const char *description, const char *frame,
              const PattersonMap *map, const PattersonPeak *peaks,
              size_t peak_count, const char *extra_json);
/* a step with peaks or atoms (elements may be NULL) */
void step_peaks(StepWriter *writer, const char *name, const char *title,
                const char *description, const char *frame,
                const PattersonPeak *peaks, size_t count,
                const char *const *elements, const char *extra_json);

/* ------------------------------------------------------------------------
 * Symmetry recovery from P1 phases (symmetry_recovery.c)
 * ------------------------------------------------------------------------ */

typedef struct {
    double atom_count;        /* atoms in the cell; <= 0: V / 18 A^3 */
    double peak_separation;   /* A; peaks closer (by symmetry) are merged */
    double min_distance;      /* A; peaks are chosen by height, and one
                                 within this distance of a higher chosen
                                 peak (symmetry included) is skipped (1.1) */
    double sphere_radius;     /* A; Q-peak value = density integrated in a
                                 sphere of this radius (0.7) */
    size_t density_cycles;    /* extra density-modification cycles: modified
                                 density -> new phases -> symmetry average ->
                                 density (0: a single pass) */
    double convergence;       /* stop the cycles once the mean phase change
                                 is below this, in degrees (1.0) */
    int extend_phases;        /* in the cycles, give phases from the modified
                                 density to every reflection with an
                                 amplitude, the unphased (weak) ones too, and
                                 use them from then on (1) */
    StepWriter *steps;        /* educational recording (NULL: none) */
    int verbose;              /* print the origin search and op scores */
    const char *res_path;     /* .res in the space group (NULL: not written) */
    const char *title;        /* TITL of the .res (NULL: default) */
} SymmetryRecoveryOptions;

typedef struct {
    size_t operation_count;   /* symmetry operations of the structure */
    double *operation_score;  /* per operation: 1 obeyed, about 0 not */
    double score;             /* weighted mean over the non-trivial ops */
    double origin[3];         /* phi(h) -> sign phi(h) + 2 pi h.origin */
    int inverted;             /* sign = -1: the P1 hand was inverted */
    double *phases;           /* symmetry-averaged phases, per reflection
                                 (space-group origin) */
    double *weights;          /* their consistency (0..1), per reflection */
    double negative_fraction; /* map points set to 0 (negative density) */
    size_t density_cycles;    /* extra density-modification cycles run */
    double phase_change;      /* mean phase change of the last one (deg) */
    size_t phased_start;      /* reflections phased on input */
    size_t phased_end;        /* reflections phased at the end (weak ones
                                 added by the density modification) */
    PattersonPeak *peaks;     /* peaks in the asymmetric unit, strongest
                                 first: height = density at the peak,
                                 relative = density integrated within
                                 sphere_radius (the Q-peak value) */
    size_t peak_count;
    size_t cell_atoms;        /* copies of these peaks in the cell: peaks
                                 are taken until this reaches atom_count
                                 (atoms on symmetry elements count once
                                 per distinct copy) */
    int latt;                 /* SHELX LATT for the operations */
    size_t symm_count;        /* SYMM cards needed besides LATT */
} SymmetryRecoveryResult;

void symmetry_recovery_options_init(SymmetryRecoveryOptions *options);
void symmetry_recovery_result_free(SymmetryRecoveryResult *result);
/*
 * Places a P1 phase solution (any origin, either hand) in the space group of
 * `structure`:
 *   1. finds the origin shift and hand that best satisfy every symmetry
 *      operation and scores each operation;
 *   2. density modification, in the P1 frame of the solution: the phases
 *      are averaged over the symmetry-equivalent reflections, the density
 *      of this model is computed, negative density is set to 0, peaks are
 *      searched and each is given the density integrated within a sphere
 *      of options->sphere_radius (0.7 A);
 *   3. the origin shift (and hand) is applied to the peaks, which are
 *      reduced to the asymmetric unit, and (with options->res_path) written
 *      as Q-peaks, valued by their integrated density, to a SHELX .res file
 *      with the space-group LATT and SYMM cards.
 * The reflections (hkl, amplitude |E| or |F|, phase in radians, known flag)
 * should cover P1 with Friedel mates.
 */
SolutionStatus symmetry_recover(const StructureData *structure,
                                const int *hkl, const double *amplitude,
                                const double *phase,
                                const unsigned char *known, size_t count,
                                const SymmetryRecoveryOptions *options,
                                SymmetryRecoveryResult *result,
                                char *message, size_t message_capacity);

/* SHELX LATT and SYMM cards (pointers into structure->symmetry_operations;
   `symm` must hold symmetry_operation_count entries) for the operations of
   `structure`.  Returns the number of SYMM cards. */
size_t structure_shelx_symmetry(const StructureData *structure, int *latt,
                                const char **symm);

/* ------------------------------------------------------------------------
 * Atom identification from integrated peaks (atom_assignment.c)
 * ------------------------------------------------------------------------ */

#define ATOM_SCALE_NONE 0
#define ATOM_SCALE_CARBON 1    /* bonded network of similar peaks -> C */
#define ATOM_SCALE_BORON 2     /* boron cage of similar peaks -> B */
#define ATOM_SCALE_OXYANION 3  /* oxygens of oxyanions -> O */
#define ATOM_SCALE_HEAVIEST 4  /* highest peak -> heaviest SFAC element */

typedef struct {
    double min_separation;    /* A; of peaks closer than this (symmetry
                                 copies included) only the one with the
                                 higher integral is used (1.1) */
    double similarity;        /* peaks are similar when their integrals
                                 differ by at most this fraction of the
                                 larger one (0.20) */
    double carbon_min;        /* C-C distance range, A (1.25 - 1.65) */
    double carbon_max;
    size_t carbon_group;      /* minimum connected C atoms (3) */
    double boron_min;         /* B-B distance range, A (1.65 - 1.80) */
    double boron_max;
    size_t boron_group;       /* minimum connected B atoms (4) */
    double oxyanion_min;      /* X-O distance range, A (1.20 - 1.70) */
    double oxyanion_max;
    size_t oxyanion_oxygens;  /* minimum O around a centre (3) */
    double oxygen_separation; /* O atoms of one anion are not bonded:
                                 farther apart than this, A (1.90) */
    /* proportionality: integral = k Z^p, p fitted in [exponent_min,
       exponent_max] (1.0 - 1.6; equal values fix p) */
    double exponent_min;
    double exponent_max;
    /* heavy atoms (estimated Z >= heavy_min_z, 10.5): a peak with a smaller
       integral never gets a heavier element, and one whose estimated Z is
       at least heavy_ratio (1.6) times smaller gets a strictly lighter
       element */
    double heavy_min_z;
    double heavy_ratio;
    /* priority of the user's elements: an element not in the SFAC list
       costs unlisted_penalty (1.0, in (ln Z ratio)^2 units) per atom; with
       UNIT, heavy atoms (Z > 10) in the cell beyond the formula (peaks
       counted with their site multiplicity) cost unit_penalty (0.5) per
       asymmetric-unit atom - less than an unlisted element, so that a
       rough UNIT card never forces an element the user did not list */
    double unlisted_penalty;
    double unit_penalty;
    int verbose;              /* print the scale and the assignment */
} AtomAssignmentOptions;

typedef struct {
    int method;               /* ATOM_SCALE_* that set the scale */
    double scale;             /* atomic number per unit integrated density
                                 (the linear equivalent, exact for p = 1) */
    double exponent;          /* p of integral = k Z^p */
    double k;                 /* k of integral = k Z^p */
    int reference_z;          /* element of the reference peaks */
    size_t options_tried;     /* (reference element, p) combinations */
    size_t unlisted_count;    /* atoms given an element not in SFAC */
    size_t heavy_count;       /* peaks under the heavy-atom rule */
    size_t reference_count;   /* peaks that set the scale */
    size_t count;             /* peaks */
    const char **element;     /* per peak: element symbol, NULL unassigned */
    double *z_estimate;       /* per peak: scale x integral */
    unsigned char *reference; /* per peak: used to set the scale */
    unsigned char *dropped;   /* per peak: within min_separation of a
                                 stronger peak, left out (stays a Q-peak) */
    size_t dropped_count;
    /* set by refine_atoms (NULL before): per peak, refined Uiso (A^2) and
       site occupancy (1 / site-symmetry order) of the assigned atoms */
    double *u_iso;
    double *occupancy;
    unsigned char *killed;    /* per peak: removed by the refinement at an
                                 impossible distance (not written out) */
} AtomAssignmentResult;

void atom_assignment_options_init(AtomAssignmentOptions *options);
void atom_assignment_result_free(AtomAssignmentResult *result);
const char *atom_assignment_method_name(int method);
/*
 * Identifies the atoms among peaks (asymmetric unit, integrated density in
 * the `relative` field) of a structure with the cell, symmetry operations
 * and SFAC list of `structure`.  Of peaks closer than min_separation (1.1 A,
 * symmetry copies included) only the one with the higher integral takes
 * part; the others are dropped (left as Q-peaks).  The scale (atomic number
 * per unit of integrated density) is set by the first of these that
 * succeeds:
 *   1. a bonded network (carbon_min..carbon_max A) of similar peaks: C (6);
 *   2. if B is in SFAC, a cage (boron_min..boron_max A) of similar peaks:
 *      B (5);
 *   3. oxyanions: a centre with >= oxyanion_oxygens similar, mutually
 *      non-bonded neighbours at oxyanion_min..oxyanion_max A: O (8);
 *   4. the highest peak: each SFAC element is tried as its identity.
 * The integrals are modelled as k Z^p (p fitted, see the options), anchored
 * on the reference peaks.  For each option (reference element, p) the
 * peaks get elements: light ones (estimated Z below heavy_min_z) the
 * nearest SFAC element; heavy ones the best combination that obeys the
 * heavy-atom rule (no heavier element for a smaller integral; a strictly
 * lighter one for an estimated Z heavy_ratio times smaller), SFAC elements
 * first - another element only at unlisted_penalty.  The option with the
 * lowest cost (sum of (ln Z/Z_est)^2, penalties, UNIT excess) wins.  Peaks
 * below half of the lightest candidate stay unassigned.  Without an SFAC
 * list every element (never H) is a candidate.  With an SFAC list, steps
 * 1 and 3 need C or O in it.
 */
SolutionStatus assign_atoms(const StructureData *structure,
                            const PattersonPeak *peaks, size_t count,
                            const AtomAssignmentOptions *options,
                            AtomAssignmentResult *result, char *message,
                            size_t message_capacity);
/*
 * SHELX .res with the assigned atoms (labels C1, C2, O1, ...) and the
 * unassigned peaks as Q-peaks, the space-group LATT/SYMM, SFAC (the input
 * list, or the assigned elements) and UNIT (the input values, or the
 * assigned atoms in the cell), and the standard weighting scheme.
 */
SolutionStatus write_atoms_res(const char *path,
                               const StructureData *structure,
                               const PattersonPeak *peaks,
                               const AtomAssignmentResult *atoms,
                               const char *title, const char *const *remarks);

/* ------------------------------------------------------------------------
 * Least-squares refinement and Uiso-based element check (refinement.c)
 * ------------------------------------------------------------------------ */

#define REFINEMENT_MAX_ROUNDS 16

typedef struct {
    size_t rounds;            /* minimum rounds of refinement + element
                                 check (4) */
    size_t max_rounds;        /* more rounds while the model still
                                 changes or wR2 still drops by more than
                                 converged_change (0.005) of itself (10, at
                                 most REFINEMENT_MAX_ROUNDS) */
    double converged_change;
    size_t cycles;            /* least-squares cycles per round (4) */
    double u_start;           /* starting Uiso, A^2 (0.04) */
    double u_min;             /* Uiso bounds, A^2 (-0.02 .. 0.5) */
    double u_max;
    double max_shift;         /* largest position shift per cycle, A (0.25) */
    double wght_a;            /* w = 1/[s^2(Fo^2) + (a P)^2] (0.1) */
    double damping;           /* Marquardt factor on the diagonal (0.001) */
    int full_matrix;          /* 0 (default): gradient refinement - each
                                 step is the gradient scaled by the 4 x 4
                                 curvature block of each atom (and of the
                                 scale), with Marquardt damping; no full
                                 normal matrix, cost linear in the atoms.
                                 1: full-matrix least squares, all
                                 parameter correlations, up to
                                 full_matrix_limit parameters */
    size_t full_matrix_limit; /* full normal matrix up to this many
                                 parameters, else blocks per atom (600) */
    /* element check: an atom is compared with its bonded neighbours
       (d <= r_cov + r_cov + bond_tolerance; none: all atoms) through the
       median Uiso of those, U_ref */
    double bond_tolerance;    /* A (0.45) */
    double heavier_ratio;     /* U < heavier_ratio U_ref: heavier (0.6) */
    double lighter_ratio;     /* U > lighter_ratio U_ref: lighter (1.6) */
    /* a terminal atom (one bonded neighbour) is compared with its
       siblings (the other terminal atoms on the same parent), else with
       the parent's Uiso times terminal_factor (1.4) */
    double terminal_factor;
    /* neighbours with Uiso above outlier_factor (3) times the median of
       the structure (likely spurious atoms) are left out of U_ref */
    double outlier_factor;
    double min_difference;    /* and |U - U_ref| >= this, A^2 (0.008) */
    /* heavy-atom rule kept (atom_assignment): of two atoms with estimated
       Z >= heavy_min_z, one heavy_ratio times smaller stays strictly
       lighter */
    double heavy_min_z;       /* 10.5 */
    double heavy_ratio;       /* 1.6 */
    /* each proposed change is tested: test_cycles (3) cycles with it alone
       against as many without any change; it is kept when its wR2 is below
       (1 - worse_tolerance) times that of the control (0.002), else the
       atom keeps its element for good */
    size_t test_cycles;
    double worse_tolerance;
    /* atoms at impossible distances are killed: of two atoms (symmetry
       copies included) closer than short_factor (0.7) times the sum of
       their covalent radii, never below min_distance (1.0 A), the one with
       the larger Uiso; and an atom with no other within r_cov + r_cov +
       isolation (2.0 A) */
    double min_distance;
    double short_factor;
    double isolation;
    /* an atom whose Uiso reaches vanish_u (0.2 A^2) and 4 times the median
       has spread out of existence (no density holds it) and is killed;
       an isolated atom is killed only when its Uiso is also above
       lighter_ratio times the median */
    double vanish_u;
    /* a difference-map peak within killed_radius (0.5 A, symmetry
       included) of an atom killed earlier is not added again (no add/kill
       loop on the same site) */
    double killed_radius;
    /* difference maps (Fo - Fc, model phases, absolute scale): peaks with
       more than min_electrons (1.0) electrons within sphere_radius
       (0.7 A) are new-atom candidates at a bonding-compatible place, as
       the listed element nearest missing_factor (2: a missing atom shows
       at about half weight) times their electrons; at most max_new (5)
       per round, each kept only if it lowers wR2 like an element change.
       The final map's peaks above min_electrons are listed as Q-peaks (at
       most max_residual, 20) */
    double min_electrons;
    double sphere_radius;
    double missing_factor;
    size_t max_new;
    size_t max_residual;
    /* the reflection loops run on this many threads (1); the results do not
       depend on it */
    size_t threads;
    int verbose;
} RefinementOptions;

typedef struct {
    size_t rounds;            /* rounds run */
    size_t cycles;            /* least-squares cycles run in all */
    size_t atoms;             /* atoms refined */
    size_t reflections;       /* reflections used */
    size_t parameters;        /* scale + 4 per atom */
    int full_matrix;          /* 1 full normal matrix, 0 blocks per atom */
    double scale;             /* Fo^2 = scale Fc^2 */
    double r1;                /* R1 (Fo > 4 sigma) after the last cycle */
    double wr2;
    double gof;
    size_t heavier;           /* element changes kept, in all */
    size_t lighter;
    size_t tests;             /* changes proposed and tested */
    size_t rejected;          /* ... rejected: the fit did not improve */
    size_t removed;           /* atoms killed (impossible distances) */
    size_t added_atoms;       /* atoms added from difference maps */
    double seconds;           /* wall time of the refinement */
    size_t residual_peaks;    /* final difference-map peaks > min_electrons */
    double residual_max;      /* final difference map extremes, e/A^3 */
    double residual_min;
    /* per round: after its refinement, before its element changes */
    double round_r1[REFINEMENT_MAX_ROUNDS];
    double round_wr2[REFINEMENT_MAX_ROUNDS];
    size_t round_changes[REFINEMENT_MAX_ROUNDS];
    size_t round_killed[REFINEMENT_MAX_ROUNDS];
    size_t round_added[REFINEMENT_MAX_ROUNDS];
    size_t round_atoms[REFINEMENT_MAX_ROUNDS];
    size_t count;             /* peaks (= atoms->count) */
    const char **initial_element; /* per peak: element before refinement */
    double *u_ref;            /* per peak: neighbours' median Uiso (last
                                 check) */
    unsigned char *changed;   /* per peak: element changed (element NULL:
                                 killed) */
    unsigned char *added;     /* per peak: 1 atom added from a difference
                                 map, 2 residual Q-peak (value: electrons) */
} RefinementResult;

void refinement_options_init(RefinementOptions *options);
void refinement_result_free(RefinementResult *result);
/*
 * Least-squares refinement of the assigned atoms against Fo^2 (unique
 * reflections hkl, fo2, sigma; sigma <= 0 is replaced by an estimate):
 * scale, x y z and Uiso per atom, IT92 scattering factors, every symmetry
 * operation of `structure`, atoms on special positions at their site
 * occupancy.  Each round runs options->cycles cycles and then compares the
 * Uiso of each atom with its bonded neighbours: a much smaller Uiso (too few
 * electrons in the model) makes the atom one listed element heavier, a much
 * larger one lighter (the user's SFAC elements, plus any element already
 * assigned; without SFAC, Z +- 1).  Each round also kills atoms at
 * impossible distances and adds atoms from the difference map (see the
 * options); every element change and new atom must lower wR2.  At least
 * options->rounds rounds run, more (to max_rounds, 10) while the model
 * changes or the fit improves.  The peaks get the refined positions;
 * new atoms and the residual difference-map peaks are appended to
 * *peaks (reallocated, *peak_count and atoms->count updated), and
 * atoms->element, u_iso, occupancy and killed hold the result.  Unassigned
 * peaks are not part of the model.
 */
SolutionStatus refine_atoms(const StructureData *structure,
                            PattersonPeak **peaks, size_t *peak_count,
                            AtomAssignmentResult *atoms, const int *hkl,
                            const double *fo2, const double *sigma,
                            size_t count, const RefinementOptions *options,
                            RefinementResult *result, char *message,
                            size_t message_capacity);

/* ------------------------------------------------------------------------
 * Chemistry check after structure building (chemistry_check.c), after
 * SHELXT: CHEM figure of merit, bonds and element types
 * ------------------------------------------------------------------------ */

#define CHEMISTRY_FLAG_CHANGED 1    /* element changed by the check */
#define CHEMISTRY_FLAG_SUGGESTED 2  /* change suggested, not made */
#define CHEMISTRY_FLAG_VALENCE 4    /* unusual bonding, left as it is */
#define CHEMISTRY_FLAG_SHORT 8      /* contact far shorter than a bond */
#define CHEMISTRY_FLAG_ANGLE 16     /* acute angle, not a 3-ring */

typedef struct {
    int enabled;              /* run the check (0; --check-chemistry) */
    int apply;                /* make the element changes (1), or only
                                 suggest them (0); changes only to SFAC
                                 elements when there is an SFAC list */
    double bond_tolerance;    /* bonded: d <= r_cov + r_cov + this (0.40) */
    double min_bond;          /* ... and d >= this, A (0.80) */
    double chem_min;          /* CHEM: both distances in chem_min..chem_max */
    double chem_max;          /* (1.1 - 1.8 A) */
    double angle_min;         /* ... angles counted good in angle_min.. */
    double angle_max;         /* angle_max (95 - 135 deg) */
    double acute_angle;       /* warn below this at a non-metal, 3-ring
                                 angles of 50-70 deg excepted (80 deg) */
    double short_factor;      /* warn below this x (r_cov + r_cov) (0.80) */
    double triple_bond;       /* a terminal "C" closer than this to C or N
                                 is O or N (1.17 A, below any C-C bond) */
    int verbose;              /* print the findings (1) */
} ChemistryCheckOptions;

typedef struct {
    size_t count;             /* peaks */
    size_t atoms;             /* assigned atoms checked */
    size_t bonds;             /* bonds (symmetry copies included) */
    double chem;              /* CHEM (-1: no angle) */
    size_t chem_angles;       /* angles with both distances in range */
    size_t chem_good;         /* ... of them within the angle range */
    size_t changed;           /* element changes made */
    size_t suggested;         /* element changes suggested only */
    size_t warnings;          /* findings without a change */
    const char **initial_element; /* per peak: element before the check */
    unsigned char *flags;     /* per peak: CHEMISTRY_FLAG_* */
} ChemistryCheckResult;

void chemistry_check_options_init(ChemistryCheckOptions *options);
void chemistry_check_result_free(ChemistryCheckResult *result);
/*
 * Checks the assigned atoms of a built structure (peaks: placed positions;
 * atoms->element per peak, NULL for Q-peaks) as SHELXT does: the CHEM
 * figure of merit (fraction of the angles between bonds of chem_min..
 * chem_max A that lie within angle_min..angle_max), bonds from covalent
 * radii (symmetry copies included), and the element types: O bonded to
 * three or more non-metals becomes N or C, F to two or more O/N/C, a
 * halogen bonded to two or more atoms other than O, halogens and metals the
 * chalcogen before it, an isolated B or C a water O (with options->apply,
 * and only to an SFAC element; otherwise suggested).  Warnings: an isolated
 * N, over-coordinated C/N/S/P, short contacts and acute angles (other than
 * the 50-70 deg angles of three-membered rings).  atoms->element is
 * changed in place.
 */
SolutionStatus chemistry_check(const StructureData *structure,
                               const PattersonPeak *peaks, size_t count,
                               AtomAssignmentResult *atoms,
                               const ChemistryCheckOptions *options,
                               ChemistryCheckResult *result, char *message,
                               size_t message_capacity);

/* ------------------------------------------------------------------------
 * Iterative structure building (structure_building.c)
 * ------------------------------------------------------------------------ */

typedef struct {
    size_t count;           /* atoms */
    double *positions;      /* 3 count: fractional, moved to their images */
    size_t built;           /* atoms placed (= count when it completes) */
    size_t *order;          /* atoms in the order they were placed */
    size_t *parent;         /* the built atom each one was joined to
                               ((size_t)-1 for the first) */
    double *link_distance;  /* that distance, A */
} StructureBuildResult;

void structure_build_result_free(StructureBuildResult *result);
/*
 * Iterative structure building: (a) shortest-distance matrix between all
 * atoms over every symmetry image (operations and lattice translations),
 * every atom flagged -1; (b) the first atom flagged +1; (c) the shortest
 * distance between a +1 and a -1 atom (flag product -1), stopping when
 * none is left; (d) that atom moved to its image closest to the +1 atom and
 * flagged +1; (e) repeat from (c).  `positions` are fractional, 3 per atom.
 */
SolutionStatus build_structure(const StructureData *structure,
                               const double *positions, size_t count,
                               StructureBuildResult *result, char *message,
                               size_t message_capacity);
/* The symmetry image of x closest to any of the built atoms. */
SolutionStatus structure_place_near(const StructureData *structure,
                                    const double *built, size_t built_count,
                                    const double x[3], double out[3],
                                    double *distance);

/* The standard origin of a solution (structure_standard_origin). */
typedef struct {
    RotationMatrix rotation;  /* the change: x' = R x + translation, R the */
    double translation[3];    /* rotation of a symmetry operation */
    double origin_shift[3];   /* its permissible origin shift: the density
                                 of the new frame is the old one moved by
                                 this (the rest is symmetry) */
    int image_of_identity;    /* 1: R x + s is the identity image */
    double centroid_before[3]; /* Z-weighted centre of mass, fractional */
    double centroid_after[3];
    double distance;          /* A from that centre to (1/2, 1/2, 1/2) */
    size_t permissible;       /* permissible origin shifts per cell on a
                                 1/24 grid (polar directions: every grid
                                 point) */
    int free_directions;      /* 1: polar group, the origin floats along
                                 some direction */
    size_t main_candidates;   /* structure_standard_placement: fragments
                                 tied for the main molecule (Z' > 1), each
                                 tried */
} StandardOrigin;
/*
 * The standard placement of a structure, the same for every solution of it:
 * of the origins International Tables permits for the space group - the
 * shifts T with (R - I) T a lattice (or centring) vector for every
 * operation R, continuous along polar directions - combined with every
 * symmetry image of the asymmetric unit (x' = R x + s, the inversions of a
 * centrosymmetric group included), the one (with a whole-cell translation)
 * that puts the Z-weighted centre of mass of the built atoms (`positions`,
 * 3 per atom; `weights` per atom, NULL: equal) nearest the cell centre.
 * Ties (the cell centre is often a symmetry element) go to the smallest
 * centre of mass, then the smallest position of a heaviest atom, compared
 * coordinate by coordinate, so the result does not depend on how the
 * solution came.  Apply x' = R x + translation to every atom and peak.
 */
SolutionStatus structure_standard_origin(const StructureData *structure,
                                         const double *positions,
                                         const double *weights, size_t count,
                                         StandardOrigin *out, char *message,
                                         size_t message_capacity);
/*
 * The standard placement of a solution, the same however it came: the
 * atoms (as built) split into bonded fragments; the main fragment (most
 * electrons, then most atoms; fragments still tied - Z' > 1 - are each
 * tried, and the placement whose main molecule ends nearest the cell
 * centre, then with the smallest centre of mass and heaviest-atom position,
 * is kept) placed by structure_standard_origin and that change applied
 * to all; every other fragment (ions, solvent) then moved to its symmetry
 * image whose centre of mass is nearest the main fragment's (ties: the
 * smallest centre, coordinate by coordinate).  positions (3 per atom) are
 * changed in place, z holds the atomic numbers; `out` is the change of
 * step 2 (for peaks and maps), *fragments the number of fragments.
 */
SolutionStatus structure_standard_placement(const StructureData *structure,
                                            double *positions, const int *z,
                                            size_t count, StandardOrigin *out,
                                            size_t *fragments, char *message,
                                            size_t message_capacity);
/* covalent radius of element z, A (refinement.c; 1.5 when unknown) */
double element_covalent_radius(int z);

/* ------------------------------------------------------------------------
 * Intrinsic phasing: dual-space recycling (intrinsic_phasing.c)
 * ------------------------------------------------------------------------ */

typedef struct {
    size_t cycles;            /* recycling cycles (30) */
    double m;                 /* new coefficients m G0 - (m-1) Gc (3) */
    size_t mask_interval;     /* the peak mask every this many cycles (1:
                                 every cycle); always in the last cycle */
    size_t delete_interval;   /* every this many cycles (3) the mask leaves
                                 out delete_fraction of its peaks; never in
                                 the last cycle (0: never) */
    double delete_fraction;   /* peaks randomly left out of those masks
                                 (0.10) */
    double mask_sigma;        /* A; width of the unit-volume Gaussians (0.5) */
    size_t mask_peaks;        /* peaks in the mask (0: atoms_in_cell) */
    double min_distance;      /* A; mask peaks are taken by height and one
                                 closer than this to a higher peak already
                                 taken is skipped, as in the peak search of
                                 direct methods (1.1; <= 0: 1.1) */
    double atoms_in_cell;     /* expected atoms in the P1 cell */
    /* free lunch: reflections beyond the resolution of the data, out to
       free_lunch_d, take amplitudes and phases from the current density
       (Gc, scaled to the rms G0 of the outer observed shell, times
       free_lunch_weight) and join the synthesis of every cycle; they never
       enter the CC or the phases returned */
    int free_lunch;           /* 1: on (default), 0: off */
    double free_lunch_d;      /* A; <= 0: d_min / free_lunch_factor */
    double free_lunch_factor; /* auto extension of 1/d (1.25) */
    double free_lunch_weight; /* (0.5) */
    /* early stop: at cycle stop_cycle (0: never) the trial ends when its CC
       is below stop_ratio x stop_reference (the best CC earlier trials had
       at that cycle; <= 0: no reference yet, never stop) */
    size_t stop_cycle;        /* 5 */
    double stop_ratio;        /* 0.8 */
    double stop_reference;
    uint64_t seed;            /* random deletion (any value) */
    int verbose;              /* print the CC of every mask cycle */
    StepWriter *steps;        /* educational recording (NULL: none) */
    const char *step_key;     /* step names dual_space_<key>_... */
    const char *step_label;   /* the start, for step titles */
} DualSpaceOptions;

typedef struct {
    double cc;                /* CC(G0, Gc) of the final density */
    double stop_cc;           /* CC at the start of cycle stop_cycle (0 if
                                 the trial did not get there) */
    int stopped;              /* ended early at stop_cycle */
    size_t cycles_run;
    size_t free_lunch_count;  /* reflections added by the free lunch */
    double free_lunch_d;      /* A; their resolution limit (0: none) */
} DualSpaceOutcome;

void dual_space_options_init(DualSpaceOptions *options);
/*
 * The free lunch: one reflection of each Friedel pair (h > 0, or h = 0 and
 * (k, l) > 0) with s2_lo < s^2 <= s2_hi, i.e. beyond the data, as hkl
 * triples in *out (malloc'd).  Returns the count, or (size_t)-1 when out of
 * memory; max_index gets the largest |index| per axis.
 */
size_t free_lunch_reflections(const UnitCell *cell, double g_star[3][3],
                              double s2_lo, double s2_hi, int **out,
                              int max_index[3]);
/*
 * Dual-space recycling of a P1 phase set.  `hkl` (3 per reflection) lists
 * one reflection of each Friedel pair, g0 its amplitude G0 = E^q |F|^(1-q).
 * On input phase/known hold the starting phases; the start density is the
 * synthesis of G0 exp(i phase) over the known reflections.  Each cycle:
 *   1. Gc and phi_c from the current density (scaled to G0 by least
 *      squares);
 *   2. coefficients m G0 - (m-1) Gc with the phases phi_c (reflections
 *      the model gives no Gc stay out);
 *   3. the density of these coefficients;
 *   4.-6. every mask_interval cycles (default every cycle): a mask of
 *      unit-volume Gaussians on the mask_peaks highest maxima of the
 *      density, and the density multiplied by the mask; every
 *      delete_interval cycles delete_fraction of the peaks are randomly
 *      left out of the mask;
 *   7. in the last cycle the mask keeps every peak (the product is still
 *      taken).
 * With stop_cycle and a stop_reference, a trial whose CC at the start of
 * cycle stop_cycle is below stop_ratio x stop_reference ends there.
 * On output phase/known are those of the final density (known: Gc > 0) and
 * `outcome` (may be NULL) holds the correlation of G0 with Gc over the
 * reflections, the CC at stop_cycle and whether the trial stopped early.
 * `grid` is the map grid (> 2 |h|max on each axis); with the free lunch it
 * is enlarged as needed for the extended reflections.
 */
SolutionStatus dual_space_recycle(const UnitCell *cell, const int *hkl,
                                  const double *g0, size_t count,
                                  const size_t grid[3],
                                  const DualSpaceOptions *options,
                                  double *phase, unsigned char *known,
                                  DualSpaceOutcome *outcome, char *message,
                                  size_t message_capacity);

/* ------------------------------------------------------------------------
 * Charge flipping (charge_flipping.c)
 * ------------------------------------------------------------------------ */

#define CF_DELTA_STATIC 0  /* delta = k_delta sigma(rho), the same each cycle */
#define CF_DELTA_DYNAMIC 1 /* delta set each cycle: flip_fraction flipped */

/* The iteration (Palatinus 2013, Acta Cryst. B69, 1-16; R_X = 2 P_X - I) */
#define CF_ALGORITHM_CFA 0 /* rho' = P_M R_D rho (eq. 13), charge flipping */
#define CF_ALGORITHM_AAR 1 /* rho' = 1/2 (R_M R_D + I) rho (eq. 22),
                              averaged alternating reflections */

typedef struct {
    size_t cycles;            /* most cycles per trial (500) */
    int algorithm;            /* CF_ALGORITHM_CFA (default) or _AAR */
    int delta_mode;           /* CF_DELTA_STATIC (default) or _DYNAMIC */
    double k_delta;           /* static: delta = k_delta sigma(rho) (1.1);
                                 sigma(rho)^2 = sum_{h != 0} |Fo|^2 */
    double flip_fraction;     /* dynamic: fraction of the grid points below
                                 delta, i.e. flipped, in every cycle (0.85) */
    int keep_f000;            /* 1: F(000) left unconstrained (eq. 6 of
                                 Palatinus 2013, default); 0: set to 0 */
    /* convergence: the mean R of the last convergence_window cycles below
       (1 - convergence_drop) times the highest such window mean after the
       first min_cycles (the start-up, left out of that reference); then
       extra_cycles more and the trial ends */
    size_t convergence_window; /* 10 */
    double convergence_drop;   /* 0.05 */
    size_t min_cycles;         /* 10 */
    size_t extra_cycles;       /* 30 */
    /* free lunch (off by default): reflections beyond the resolution of the
       data, out to free_lunch_d, are not set to 0 by the magnitude
       projection but keep the phases of G and its amplitude distribution,
       scaled to free_lunch_weight times the rms |Fo| of the outer data
       shell (s > 0.85 s_max).  They sharpen every density; they never enter
       R, CC or the phases returned. */
    int free_lunch;           /* 1: on, 0: off (default) */
    double free_lunch_d;      /* A; <= 0: d_min / free_lunch_factor */
    double free_lunch_factor; /* auto extension of 1/d (1.25) */
    double free_lunch_weight; /* (0.5) */
    uint64_t seed;            /* random phases when none are given */
    int verbose;              /* print R every 25 cycles */
    StepWriter *steps;        /* educational recording (NULL: none) */
    const char *step_key;     /* step names cf_<key>_... */
    const char *step_label;   /* the start, for step titles */
} ChargeFlippingOptions;

typedef struct {
    double r;                 /* R(|Fo|, |G|) of the last cycle */
    double cc;                /* CC(|Fo|, |G|) of the last cycle */
    double delta;             /* delta of the last cycle */
    double sigma;             /* sigma(rho) of the magnitude constraint */
    double flipped_fraction;  /* grid points flipped in the last cycle */
    size_t cycles_run;
    int converged;
    size_t converged_cycle;   /* 0: never */
    size_t best_cycle;        /* AAR: the cycle whose phases are returned
                                 (highest CC after min_cycles); 0: the last.
                                 AAR's convergence is judged on 1 - CC
                                 instead of R, and r/cc are of that cycle */
    size_t free_lunch_count;  /* reflections added by the free lunch */
    double free_lunch_d;      /* A; their resolution limit (0: none) */
} ChargeFlippingOutcome;

void charge_flipping_options_init(ChargeFlippingOptions *options);
const char *charge_flipping_delta_name(int mode); /* "static", "dynamic" */
const char *charge_flipping_algorithm_name(int algorithm); /* "CFA", "AAR" */
/* Grid for charge flipping: > 2 |h|max per axis, spacing about d_min/2.5 */
void charge_flipping_grid(const UnitCell *cell, const int *hkl, size_t count,
                          size_t grid[3]);
/*
 * The free lunch charge_flipping_run would use with these options (none
 * unless options->free_lunch): n_ext extension reflections out to d_ext A
 * on the grid grid_out (may be NULL).  Returns 0 when out of memory.
 */
int charge_flipping_free_lunch(const UnitCell *cell, const int *hkl,
                               const double *amplitude, size_t count,
                               const size_t grid[3],
                               const ChargeFlippingOptions *options,
                               size_t *n_ext, double *d_ext,
                               size_t grid_out[3]);
/*
 * The charge-flipping algorithm (Oszlanyi & Suto 2004) in P1.  `hkl` (3 per
 * reflection) lists one reflection of each Friedel pair, `amplitude` its
 * observed amplitude (E values recommended).  On input phase/known hold the
 * starting phases (none known: random phases for all); the start density
 * is the synthesis of amplitude exp(i phase) over the known ones.  Each
 * cycle: the density below delta has its sign flipped (static or dynamic
 * delta, see the options), its transform G gives the new phases, and the
 * observed amplitudes with those phases (F(000) kept, everything else 0,
 * or, with the free lunch, the extended reflections from G) give the new
 * density.  `grid` is enlarged as needed for the free lunch.  Runs until convergence (+ extra_cycles) or
 * `cycles`.  On output phase/known are those of the final density and
 * `outcome` (may be NULL) holds R, CC and the convergence.
 */
SolutionStatus charge_flipping_run(const UnitCell *cell, const int *hkl,
                                   const double *amplitude, size_t count,
                                   const size_t grid[3],
                                   const ChargeFlippingOptions *options,
                                   double *phase, unsigned char *known,
                                   ChargeFlippingOutcome *outcome,
                                   char *message, size_t message_capacity);

/* ------------------------------------------------------------------------
 * Tunable parameters (parameters.c)
 *
 * Every numeric option of the solver that main.py has no command-line
 * option for is listed in a table (group "refinement", name
 * "killed_radius", ...).  A value set by jardin_parameter_set replaces the
 * default each time the options are initialised (*_options_init calls
 * parameters_apply), until jardin_parameter_reset.
 * ------------------------------------------------------------------------ */

typedef enum { PARAM_DOUBLE = 0, PARAM_SIZE = 1, PARAM_INT = 2 } ParamType;

typedef struct {
    const char *name;
    ParamType type;
    size_t offset;            /* offsetof the field in the options */
    double min, max;          /* accepted range */
    const char *help;
} ParamField;

typedef struct {
    const char *group;        /* key prefix: <group>.<name> */
    const char *title;        /* for listings and the GUI */
    const ParamField *fields;
    size_t count;
    size_t size;              /* sizeof the options struct */
    void (*init)(void *options); /* its *_options_init */
} ParamTable;

extern const ParamTable PARAMS_DIRECT;
extern const ParamTable PARAMS_DUAL_SPACE;
extern const ParamTable PARAMS_CHARGE_FLIPPING;
extern const ParamTable PARAMS_SUPERPOSITION;
extern const ParamTable PARAMS_NORMALIZATION;
extern const ParamTable PARAMS_PATTERSON;
extern const ParamTable PARAMS_SYMMETRY;
extern const ParamTable PARAMS_ATOMS;
extern const ParamTable PARAMS_REFINEMENT;
extern const ParamTable PARAMS_CHEMISTRY;

/* the values set for `table` written into `options` (no-op if none) */
void parameters_apply(const ParamTable *table, void *options);
/* "<group>.<name>" = value: 0 set, 1 unknown name, 2 out of range or not
   a whole number, 3 too many values set */
int jardin_parameter_set(const char *key, double value);
void jardin_parameter_reset(void);
size_t jardin_parameter_count(void);
/* parameter `index` (0..count-1): key (into key_out), table title, type,
   default, range and description; 0 on success */
int jardin_parameter_info(size_t index, char *key_out, size_t key_capacity,
                          const char **title, int *type, double *def,
                          double *min, double *max, const char **help);
/* stdout of the library's C runtime: unbuffered (output that streams
   through a pipe) / written out now */
void jardin_output_unbuffered(void);
void jardin_output_flush(void);

#endif /* JARDIN_H */
