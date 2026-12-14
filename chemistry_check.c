/*
 * chemistry_check.c - optional check of the geometry and the element types
 * of a solved, built structure, after SHELXT (Sheldrick 2015, Acta Cryst.
 * A71, 3-8): "some rudimentary checks are made to ensure that the element
 * assignments are chemically reasonable", with the chemical figure of merit
 * CHEM of Langs & Hauptman (2011).
 *
 *   CHEM: every angle X-A-Y whose two distances A-X and A-Y lie in
 *         chem_min..chem_max (1.1-1.8 A); CHEM is the fraction of them
 *         between angle_min and angle_max (95-135 deg).  It only reports:
 *         a good organic solution is near 1, a wrong one near random.
 *   Bonds: distances within the sum of the covalent radii + bond_tolerance
 *         (symmetry copies included), never below min_bond.
 *   Element types (light non-metals; bonds to metals are not counted, as
 *         a metal can bind to any ligand atom):
 *     O bonded to 3 non-metals -> N, to 4 or more -> C;
 *     F bonded to 2 non-metals -> O, 3 -> N, 4 or more -> C;
 *     Cl / Br / I bonded to 2 or more atoms that are neither O, halogen nor
 *         metal -> S / Se / Te (halogen anions and terminal halogens bind
 *         once; a perchlorate Cl binds O, a polyhalide binds halogens);
 *     an isolated B or C (no bond at all) -> O (a water molecule);
 *   each a neighbour lighter or heavier by about one electron, so the
 *   integrated density cannot tell them apart.  The change is made only
 *   with `apply` and only to an element of the SFAC list (if there is one);
 *   otherwise it is suggested.
 *   Warnings only: an isolated N (water or ammonium?), C or N with five or
 *   more bonds to non-metals (a spurious or disordered neighbour), S or P
 *   with more than six, contacts shorter than short_factor x the sum of the
 *   covalent radii, and angles below acute_angle at a non-metal atom
 *   (other than the 50-70 deg angles of a three-membered ring).
 * The rules use the elements as they were before the check, so one change
 * never triggers another.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "jardin.h"

#define CC_PI 3.14159265358979323846

void chemistry_check_options_init(ChemistryCheckOptions *options)
{
    options->enabled = 0;
    options->apply = 1;
    options->bond_tolerance = 0.40;
    options->min_bond = 0.80;
    options->chem_min = 1.1;
    options->chem_max = 1.8;
    options->angle_min = 95.0;
    options->angle_max = 135.0;
    options->acute_angle = 80.0;
    options->short_factor = 0.80;
    options->triple_bond = 1.17;
    options->verbose = 1;
    parameters_apply(&PARAMS_CHEMISTRY, options);
}

void chemistry_check_result_free(ChemistryCheckResult *result)
{
    if (result == NULL)
        return;
    free((void *)result->initial_element);
    free(result->flags);
    memset(result, 0, sizeof(*result));
}

/* ---- helpers ---- */

typedef struct {
    size_t j;      /* atom (index into the atom list) */
    double f[3];   /* fractional vector from the centre atom */
    double d;      /* length, A */
} CcNeighbour;

typedef struct {
    CcNeighbour *list;
    size_t n;
    size_t capacity;
} CcNeighbours;

static int cc_direct_metric(const UnitCell *cell, double g[3][3])
{
    double ca, cb, cg;

    if (!cell->has_cell || cell->a <= 0.0 || cell->b <= 0.0 || cell->c <= 0.0)
        return 0;
    ca = cos(cell->alpha * CC_PI / 180.0);
    cb = cos(cell->beta * CC_PI / 180.0);
    cg = cos(cell->gamma * CC_PI / 180.0);
    g[0][0] = cell->a * cell->a;
    g[1][1] = cell->b * cell->b;
    g[2][2] = cell->c * cell->c;
    g[0][1] = g[1][0] = cell->a * cell->b * cg;
    g[0][2] = g[2][0] = cell->a * cell->c * cb;
    g[1][2] = g[2][1] = cell->b * cell->c * ca;
    return 1;
}

static double cc_dot(const double g[3][3], const double a[3], const double b[3])
{
    size_t i, k;
    double s = 0.0;

    for (i = 0; i < 3; ++i)
        for (k = 0; k < 3; ++k)
            s += a[i] * g[i][k] * b[k];
    return s;
}

static int cc_push(CcNeighbours *list, size_t j, const double f[3], double d)
{
    if (list->n == list->capacity) {
        size_t capacity = list->capacity ? 2 * list->capacity : 8;
        CcNeighbour *grown = (CcNeighbour *)realloc(
            list->list, capacity * sizeof(CcNeighbour));

        if (grown == NULL)
            return 0;
        list->list = grown;
        list->capacity = capacity;
    }
    list->list[list->n].j = j;
    memcpy(list->list[list->n].f, f, sizeof(list->list[list->n].f));
    list->list[list->n].d = d;
    ++list->n;
    return 1;
}

/* metals bind to anything: their bonds are left out of the valence rules */
static int cc_nonmetal(int z)
{
    return z == 1 || z == 2 || (z >= 5 && z <= 10) || (z >= 14 && z <= 18) ||
           (z >= 32 && z <= 36) || (z >= 52 && z <= 54);
}

static int cc_halogen(int z)
{
    return z == 9 || z == 17 || z == 35 || z == 53;
}

static int cc_listed(const StructureData *structure, int z)
{
    size_t i;

    if (structure->sfac_count == 0)
        return 1; /* no list: every element is allowed */
    for (i = 0; i < structure->sfac_count; ++i)
        if (element_atomic_number(structure->sfac[i]) == z)
            return 1;
    return 0;
}

static SymmetryOperation *cc_operations(const StructureData *structure,
                                        size_t *count)
{
    size_t n = structure->symmetry_operation_count;
    SymmetryOperation *ops =
        (SymmetryOperation *)calloc(n + 1, sizeof(SymmetryOperation));
    size_t i;

    *count = 0;
    if (ops == NULL)
        return NULL;
    for (i = 0; i < n; ++i)
        if (!parse_symop(structure->symmetry_operations[i], &ops[i].rotation,
                         ops[i].translation)) {
            free(ops);
            return NULL;
        }
    ops[n].rotation.m[0][0] = ops[n].rotation.m[1][1] =
        ops[n].rotation.m[2][2] = 1; /* the identity, harmless if listed */
    *count = n + 1;
    return ops;
}

/* a contact i -> neighbour counted from one end only: the higher atom
   index, or for a symmetry copy of the atom itself the image whose vector
   is lexically positive */
static int cc_once(size_t i, const CcNeighbour *nb)
{
    if (nb->j != i)
        return nb->j > i;
    if (fabs(nb->f[0]) > 1e-6)
        return nb->f[0] > 0.0;
    if (fabs(nb->f[1]) > 1e-6)
        return nb->f[1] > 0.0;
    return nb->f[2] > 0.0;
}

/* the angle at the centre between two neighbours, degrees */
static double cc_angle(const double g[3][3], const CcNeighbour *a,
                       const CcNeighbour *b)
{
    double c = cc_dot(g, a->f, b->f) / (a->d * b->d);

    if (c > 1.0)
        c = 1.0;
    if (c < -1.0)
        c = -1.0;
    return acos(c) * 180.0 / CC_PI;
}

/* the distance between two neighbours of the same centre, A */
static double cc_between(const double g[3][3], const CcNeighbour *a,
                         const CcNeighbour *b)
{
    double f[3];

    f[0] = b->f[0] - a->f[0];
    f[1] = b->f[1] - a->f[1];
    f[2] = b->f[2] - a->f[2];
    return sqrt(cc_dot(g, f, f));
}

/* bonded: within the covalent radii + tolerance, not below min_bond */
static int cc_bonded(const ChemistryCheckOptions *o, int za,
                     const CcNeighbour *nb, int zb)
{
    return nb->d >= o->min_bond &&
           nb->d <= element_covalent_radius(za) + element_covalent_radius(zb) +
                        o->bond_tolerance;
}

/* atom i's one bond goes to a C or N closer than triple_bond: *which is
   that neighbour */
static int cc_short_terminal(const ChemistryCheckOptions *o, size_t i,
                             const CcNeighbours *near, const int *z,
                             size_t *which)
{
    size_t a;

    for (a = 0; a < near[i].n; ++a) {
        const CcNeighbour *na = &near[i].list[a];

        if (!cc_bonded(o, z[i], na, z[na->j]))
            continue;
        /* not below 1.0 A: no C=O or C-=N is that short (a spurious peak) */
        if ((z[na->j] == 6 || z[na->j] == 7) && na->d < o->triple_bond &&
            na->d >= 1.0) {
            *which = a;
            return 1;
        }
        return 0;
    }
    return 0;
}

/* the first candidate in the SFAC list (by_density: the listed one nearest
   the estimated Z); none listed: the first, *listed = 0 */
static int cc_pick(const StructureData *structure, const int candidates[3],
                   int by_density, double z_estimate, int *listed)
{
    int best = 0;
    size_t k;

    for (k = 0; k < 3 && candidates[k] != 0; ++k) {
        if (!cc_listed(structure, candidates[k]))
            continue;
        if (best == 0)
            best = candidates[k];
        else if (by_density && z_estimate > 0.0 &&
                 fabs(candidates[k] - z_estimate) < fabs(best - z_estimate))
            best = candidates[k];
        if (!by_density)
            break;
    }
    *listed = best != 0;
    return best != 0 ? best : candidates[0];
}

SolutionStatus chemistry_check(const StructureData *structure,
                               const PattersonPeak *peaks, size_t count,
                               AtomAssignmentResult *atoms,
                               const ChemistryCheckOptions *options,
                               ChemistryCheckResult *result, char *message,
                               size_t message_capacity)
{
    double g[3][3];
    SymmetryOperation *ops = NULL;
    size_t op_count = 0;
    size_t *peak_of = NULL;   /* atom -> peak */
    int *z = NULL;            /* atom -> Z (as assigned before the check) */
    double *x = NULL;         /* atom -> fractional position */
    int *proposal = NULL;     /* atom -> new Z (0: none) */
    size_t *bonds = NULL;     /* atom -> bonds */
    size_t *nonmetal = NULL;  /* atom -> bonds to non-metals */
    size_t *other = NULL;     /* ... that are neither O nor halogen */
    size_t *ligand_of = NULL; /* atom -> 1 + the XY6 centre it belongs to */
    CcNeighbours *near = NULL;
    size_t n = 0;
    size_t i, j, a, b, s;
    double max_radius = 0.0;
    double reach;
    SolutionStatus status = SOLUTION_STATUS_OUT_OF_MEMORY;

    memset(result, 0, sizeof(*result));
    result->chem = -1.0;
    if (structure == NULL || peaks == NULL || atoms == NULL ||
        options == NULL || atoms->count != count) {
        set_message(message, message_capacity,
                    "Chemistry check: invalid arguments.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    if (!cc_direct_metric(&structure->cell, g)) {
        set_message(message, message_capacity,
                    "Chemistry check: no unit cell.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    result->count = count;
    result->initial_element =
        (const char **)calloc(count + 1, sizeof(const char *));
    result->flags = (unsigned char *)calloc(count + 1, 1);
    peak_of = (size_t *)malloc((count + 1) * sizeof(size_t));
    z = (int *)malloc((count + 1) * sizeof(int));
    x = (double *)malloc(3 * (count + 1) * sizeof(double));
    proposal = (int *)calloc(count + 1, sizeof(int));
    bonds = (size_t *)calloc(count + 1, sizeof(size_t));
    nonmetal = (size_t *)calloc(count + 1, sizeof(size_t));
    other = (size_t *)calloc(count + 1, sizeof(size_t));
    ligand_of = (size_t *)calloc(count + 1, sizeof(size_t));
    near = (CcNeighbours *)calloc(count + 1, sizeof(CcNeighbours));
    ops = cc_operations(structure, &op_count);
    if (result->initial_element == NULL || result->flags == NULL ||
        peak_of == NULL || z == NULL || x == NULL || proposal == NULL ||
        bonds == NULL || nonmetal == NULL || other == NULL ||
        ligand_of == NULL || near == NULL || ops == NULL)
        goto done;
    for (i = 0; i < count; ++i) {
        int zi;

        result->initial_element[i] = atoms->element[i];
        if (atoms->element[i] == NULL ||
            (atoms->killed != NULL && atoms->killed[i]))
            continue;
        zi = element_atomic_number(atoms->element[i]);
        if (zi <= 0)
            continue;
        peak_of[n] = i;
        z[n] = zi;
        x[3 * n] = peaks[i].u;
        x[3 * n + 1] = peaks[i].v;
        x[3 * n + 2] = peaks[i].w;
        if (element_covalent_radius(zi) > max_radius)
            max_radius = element_covalent_radius(zi);
        ++n;
    }
    result->atoms = n;
    reach = 2.0 * max_radius + options->bond_tolerance;
    if (reach < options->chem_max)
        reach = options->chem_max;

    /* every image of every atom within reach of each atom */
    for (i = 0; i < n; ++i)
        for (j = 0; j < n; ++j)
            for (s = 0; s < op_count; ++s) {
                const RotationMatrix *r = &ops[s].rotation;
                double y[3], f[3];
                int t0, t1, t2, k;

                for (k = 0; k < 3; ++k) {
                    y[k] = r->m[k][0] * x[3 * j] + r->m[k][1] * x[3 * j + 1] +
                           r->m[k][2] * x[3 * j + 2] + ops[s].translation[k];
                    f[k] = y[k] - x[3 * i + k];
                    f[k] -= floor(f[k] + 0.5);
                }
                for (t0 = -1; t0 <= 1; ++t0)
                    for (t1 = -1; t1 <= 1; ++t1)
                        for (t2 = -1; t2 <= 1; ++t2) {
                            double v[3];
                            double d;
                            size_t m;
                            int duplicate = 0;

                            v[0] = f[0] + t0;
                            v[1] = f[1] + t1;
                            v[2] = f[2] + t2;
                            d = sqrt(cc_dot(g, v, v));
                            if (d > reach || d < 0.05)
                                continue; /* far, or the atom itself */
                            /* special positions: one image once */
                            for (m = 0; m < near[i].n && !duplicate; ++m) {
                                const CcNeighbour *o = &near[i].list[m];
                                double w[3];

                                if (o->j != j)
                                    continue;
                                w[0] = o->f[0] - v[0];
                                w[1] = o->f[1] - v[1];
                                w[2] = o->f[2] - v[2];
                                duplicate = cc_dot(g, w, w) < 0.02 * 0.02;
                            }
                            if (!duplicate && !cc_push(&near[i], j, v, d))
                                goto done;
                        }
            }

    if (options->verbose)
        printf("Chemistry check (geometry and element types, after SHELXT)\n");

    /* CHEM: angles with both distances in chem_min..chem_max */
    for (i = 0; i < n; ++i)
        for (a = 0; a < near[i].n; ++a) {
            const CcNeighbour *na = &near[i].list[a];

            if (na->d < options->chem_min || na->d > options->chem_max)
                continue;
            for (b = a + 1; b < near[i].n; ++b) {
                const CcNeighbour *nb = &near[i].list[b];
                double angle;

                if (nb->d < options->chem_min || nb->d > options->chem_max)
                    continue;
                angle = cc_angle(g, na, nb);
                ++result->chem_angles;
                if (angle >= options->angle_min && angle <= options->angle_max)
                    ++result->chem_good;
            }
        }
    if (result->chem_angles > 0)
        result->chem = (double)result->chem_good / (double)result->chem_angles;

    /* pass 1: bonds per atom; short contacts and acute angles */
    for (i = 0; i < n; ++i) {
        int zi = z[i];
        size_t p = peak_of[i];
        double worst_angle = 180.0;
        size_t worst_a = 0, worst_b = 0;
        const char *symbol = atoms->element[p];

        for (a = 0; a < near[i].n; ++a) {
            const CcNeighbour *na = &near[i].list[a];
            int zj = z[na->j];

            if (!cc_bonded(options, zi, na, zj))
                continue;
            ++bonds[i];
            if (cc_once(i, na))
                ++result->bonds;
            if (cc_nonmetal(zj)) {
                ++nonmetal[i];
                if (zj != 8 && !cc_halogen(zj))
                    ++other[i];
            }
        }
        /* acute angles at a non-metal, other than those of a three-membered
           ring (cyclopropane, epoxide, boron cage: near 60 deg) */
        if (cc_nonmetal(zi))
            for (a = 0; a < near[i].n; ++a) {
                const CcNeighbour *na = &near[i].list[a];

                if (!cc_bonded(options, zi, na, z[na->j]))
                    continue;
                for (b = a + 1; b < near[i].n; ++b) {
                    const CcNeighbour *nb = &near[i].list[b];
                    double ring = element_covalent_radius(z[na->j]) +
                                  element_covalent_radius(z[nb->j]) +
                                  options->bond_tolerance;
                    double angle;

                    if (!cc_bonded(options, zi, nb, z[nb->j]))
                        continue;
                    angle = cc_angle(g, na, nb);
                    if (cc_between(g, na, nb) <= ring && angle >= 50.0 &&
                        angle <= 70.0)
                        continue;
                    if (angle < worst_angle) {
                        worst_angle = angle;
                        worst_a = a;
                        worst_b = b;
                    }
                }
            }
        if (worst_angle < options->acute_angle) {
            if (options->verbose)
                printf("    peak %3lu %-2s  : angle %.1f deg to peaks %lu %s "
                       "and %lu %s\n",
                       (unsigned long)(p + 1), symbol, worst_angle,
                       (unsigned long)(peak_of[near[i].list[worst_a].j] + 1),
                       atoms->element[peak_of[near[i].list[worst_a].j]],
                       (unsigned long)(peak_of[near[i].list[worst_b].j] + 1),
                       atoms->element[peak_of[near[i].list[worst_b].j]]);
            result->flags[p] |= CHEMISTRY_FLAG_ANGLE;
            ++result->warnings;
        }
    }

    /* pass 2: XY6 anions (PF6-, AsF6-, SbF6-, SiF6 2-): a P, As, Sb or Si
       with six terminal light ligands - they are F */
    for (i = 0; i < n; ++i) {
        size_t terminal = 0;

        if (z[i] != 15 && z[i] != 33 && z[i] != 51 && z[i] != 14)
            continue;
        for (a = 0; a < near[i].n; ++a) {
            const CcNeighbour *na = &near[i].list[a];

            if (!cc_bonded(options, z[i], na, z[na->j]))
                continue;
            if (z[na->j] < 6 || z[na->j] > 9 || bonds[na->j] != 1)
                break; /* a bond to anything else: not an XY6 anion */
            ++terminal;
        }
        if (a == near[i].n && terminal == 6)
            for (a = 0; a < near[i].n; ++a) {
                const CcNeighbour *na = &near[i].list[a];

                if (cc_bonded(options, z[i], na, z[na->j]))
                    ligand_of[na->j] = i + 1;
            }
    }

    /* pass 3: the element types, from the elements before the check */
    for (i = 0; i < n; ++i) {
        int zi = z[i];
        size_t p = peak_of[i];
        const char *symbol = atoms->element[p];
        int candidates[3] = {0, 0, 0};
        int by_density = 0;   /* choose among listed candidates by Z_est */
        int listed = 0;
        char reason[160];

        reason[0] = '\0';
        if (zi == 8 && nonmetal[i] >= 3) {
            candidates[0] = nonmetal[i] == 3 ? 7 : 6;
            candidates[1] = nonmetal[i] == 3 ? 6 : 7;
            snprintf(reason, sizeof(reason),
                     "%lu bonds to non-metals (O takes 2)",
                     (unsigned long)nonmetal[i]);
        } else if (zi == 9 && nonmetal[i] >= 2) {
            candidates[0] = nonmetal[i] == 2 ? 8 : nonmetal[i] == 3 ? 7 : 6;
            candidates[1] = nonmetal[i] == 2 ? 7 : 6;
            snprintf(reason, sizeof(reason),
                     "%lu bonds to non-metals (F takes 1)",
                     (unsigned long)nonmetal[i]);
        } else if ((zi == 17 || zi == 35 || zi == 53) && other[i] >= 2) {
            /* the element of the same row with that many bonds: two the
               chalcogen (S), three the pnictogen (P), four P (phosphonium)
               or the tetrel (Si) */
            int row = zi == 17 ? 0 : zi == 35 ? 1 : 2;
            static const int chalcogen[3] = {16, 34, 52};
            static const int pnictogen[3] = {15, 33, 51};
            static const int tetrel[3] = {14, 32, 50};

            if (other[i] == 2) {
                candidates[0] = chalcogen[row];
                candidates[1] = pnictogen[row];
            } else if (other[i] == 3) {
                candidates[0] = pnictogen[row];
                candidates[1] = chalcogen[row];
            } else {
                candidates[0] = pnictogen[row];
                candidates[1] = tetrel[row];
            }
            snprintf(reason, sizeof(reason),
                     "bonded to %lu atoms that are neither O, halogen nor "
                     "metal (a halogen takes 1)", (unsigned long)other[i]);
        } else if (zi == 6 && bonds[i] == 1 && nonmetal[i] == 1 &&
                   cc_short_terminal(options, i, near, z, &a)) {
            /* C=O / C-=N, not C-C: shorter than any C-C triple bond */
            candidates[0] = 8;
            candidates[1] = 7;
            by_density = 1;
            snprintf(reason, sizeof(reason),
                     "terminal, %.3f A from peak %lu %s (shorter than any "
                     "C-C bond): C=O or C-=N",
                     near[i].list[a].d,
                     (unsigned long)(peak_of[near[i].list[a].j] + 1),
                     atoms->element[peak_of[near[i].list[a].j]]);
        } else if ((zi == 5 || zi == 6) && bonds[i] == 0) {
            candidates[0] = 8;
            snprintf(reason, sizeof(reason),
                     "no bond to any atom: a water oxygen?");
        } else if (ligand_of[i] != 0 && zi != 9) {
            candidates[0] = 9;
            snprintf(reason, sizeof(reason),
                     "one of six terminal ligands of peak %lu %s (as in "
                     "%sF6-)", (unsigned long)(peak_of[ligand_of[i] - 1] + 1),
                     atoms->element[peak_of[ligand_of[i] - 1]],
                     atoms->element[peak_of[ligand_of[i] - 1]]);
        } else if (zi == 7 && bonds[i] == 0) {
            snprintf(reason, sizeof(reason),
                     "no bond to any atom (water O or ammonium N?)");
        } else if ((zi == 6 || zi == 7) && nonmetal[i] >= 5) {
            snprintf(reason, sizeof(reason),
                     "%lu bonds to non-metals: a spurious or disordered "
                     "neighbour?", (unsigned long)nonmetal[i]);
        } else if ((zi == 15 || zi == 16) && nonmetal[i] > 6) {
            snprintf(reason, sizeof(reason), "%lu bonds to non-metals",
                     (unsigned long)nonmetal[i]);
        }
        if (reason[0] == '\0')
            continue;
        if (candidates[0] != 0)
            proposal[i] = cc_pick(structure, candidates, by_density,
                                  atoms->z_estimate != NULL
                                      ? atoms->z_estimate[p]
                                      : 0.0,
                                  &listed);
        if (proposal[i] == 0) {
            if (options->verbose)
                printf("    peak %3lu %-2s  : %s\n", (unsigned long)(p + 1),
                       symbol, reason);
            result->flags[p] |= CHEMISTRY_FLAG_VALENCE;
            ++result->warnings;
        } else if (options->apply && listed) {
            if (options->verbose)
                printf("    peak %3lu %-2s -> %-2s: %s\n",
                       (unsigned long)(p + 1), symbol,
                       element_symbol_from_number(proposal[i]), reason);
            result->flags[p] |= CHEMISTRY_FLAG_CHANGED;
            ++result->changed;
        } else {
            if (options->verbose)
                printf("    peak %3lu %-2s  : %s; %s suggested%s\n",
                       (unsigned long)(p + 1), symbol, reason,
                       element_symbol_from_number(proposal[i]),
                       listed ? "" : " (not in SFAC)");
            result->flags[p] |= CHEMISTRY_FLAG_SUGGESTED;
            ++result->suggested;
            proposal[i] = 0;
        }
    }
    /* the changes, after all rules have seen the old elements */
    for (i = 0; i < n; ++i)
        if (proposal[i] != 0) {
            z[i] = proposal[i];
            atoms->element[peak_of[i]] = element_symbol_from_number(z[i]);
        }

    /* pass 4: contacts far shorter than a bond between the final elements,
       reported from one end */
    for (i = 0; i < n; ++i)
        for (a = 0; a < near[i].n; ++a) {
            const CcNeighbour *na = &near[i].list[a];
            size_t p = peak_of[i];
            double sum = element_covalent_radius(z[i]) +
                         element_covalent_radius(z[na->j]);

            if (na->d >= options->short_factor * sum || !cc_once(i, na))
                continue;
            if (options->verbose)
                printf("    peak %3lu %-2s  : %.3f A from peak %lu %s "
                       "(below %.2f x the covalent radii, %.2f A)\n",
                       (unsigned long)(p + 1), atoms->element[p], na->d,
                       (unsigned long)(peak_of[na->j] + 1),
                       atoms->element[peak_of[na->j]], options->short_factor,
                       options->short_factor * sum);
            result->flags[p] |= CHEMISTRY_FLAG_SHORT;
            result->flags[peak_of[na->j]] |= CHEMISTRY_FLAG_SHORT;
            ++result->warnings;
        }

    if (options->verbose) {
        if (result->chem_angles > 0)
            printf("  CHEM                  : %.3f (%lu of %lu angles between "
                   "%.0f and %.0f deg, bonds %.1f-%.1f A)\n",
                   result->chem, (unsigned long)result->chem_good,
                   (unsigned long)result->chem_angles, options->angle_min,
                   options->angle_max, options->chem_min, options->chem_max);
        else
            printf("  CHEM                  : no angle with both bonds "
                   "%.1f-%.1f A\n", options->chem_min, options->chem_max);
        printf("  Element types         : %lu changed, %lu suggested; %lu "
               "warning%s (%lu atoms)\n",
               (unsigned long)result->changed,
               (unsigned long)result->suggested,
               (unsigned long)result->warnings,
               result->warnings == 1 ? "" : "s", (unsigned long)n);
        fflush(stdout);
    }
    status = SOLUTION_STATUS_OK;

done:
    if (near != NULL)
        for (i = 0; i < count; ++i)
            free(near[i].list);
    free(near);
    free(ops);
    free(peak_of);
    free(z);
    free(x);
    free(proposal);
    free(bonds);
    free(nonmetal);
    free(other);
    free(ligand_of);
    if (status != SOLUTION_STATUS_OK) {
        chemistry_check_result_free(result);
        set_message(message, message_capacity,
                    "Out of memory in the chemistry check.");
    }
    return status;
}
