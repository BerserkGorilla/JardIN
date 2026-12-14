/*
 * structure_building.c - assemble the asymmetric unit into connected
 * molecules by symmetry.
 *
 * Atoms found in a map are spread over symmetry-equivalent positions.  The
 * iterative build moves each one to the symmetry image that joins it to the
 * part already built:
 *   (a) shortest-distance matrix SDM(i,j): the shortest distance from atom i
 *       to any image of atom j (every symmetry operation combined with every
 *       lattice translation); every atom is flagged -1;
 *   (b) the first atom is flagged +1;
 *   (c) the shortest SDM(i,j) with flag(i) x flag(j) = -1 (i built, j not)
 *       is found; the build ends when there is none;
 *   (d) atom j is replaced by its image closest to atom i (as it now lies)
 *       and flagged +1;
 *   (e) back to (c).
 * The SDM does not change when an atom moves to an equivalent position,
 * because the set of images of every atom stays the same.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "jardin.h"

void structure_build_result_free(StructureBuildResult *result)
{
    if (result == NULL)
        return;
    free(result->positions);
    free(result->order);
    free(result->parent);
    free(result->link_distance);
    memset(result, 0, sizeof(*result));
}

/* the operations of the structure, with the identity if it is missing */
static SymmetryOperation *build_operations(const StructureData *structure,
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
    /* the identity (harmless if it is already listed) */
    ops[n].rotation.m[0][0] = ops[n].rotation.m[1][1] =
        ops[n].rotation.m[2][2] = 1;
    *count = n + 1;
    return ops;
}

/*
 * The image R x + s + L of x (over every operation and lattice translation
 * L) closest to `reference`; returns that distance in A and the image.
 */
static double closest_image(const UnitCell *cell, const SymmetryOperation *ops,
                            size_t n_ops, const double x[3],
                            const double reference[3], double image[3])
{
    double best = HUGE_VAL;
    size_t o;

    for (o = 0; o < n_ops; ++o) {
        double y[3];
        double base[3];
        int a;
        int d0;
        int d1;
        int d2;

        for (a = 0; a < 3; ++a) {
            y[a] = ops[o].rotation.m[a][0] * x[0] +
                   ops[o].rotation.m[a][1] * x[1] +
                   ops[o].rotation.m[a][2] * x[2] + ops[o].translation[a];
            base[a] = -floor(y[a] - reference[a] + 0.5);
        }
        /* the nearest lattice translation, +-1 for oblique cells */
        for (d0 = -1; d0 <= 1; ++d0)
            for (d1 = -1; d1 <= 1; ++d1)
                for (d2 = -1; d2 <= 1; ++d2) {
                    double z[3];
                    double r;

                    z[0] = y[0] + base[0] + d0;
                    z[1] = y[1] + base[1] + d1;
                    z[2] = y[2] + base[2] + d2;
                    r = vector_length(cell, z[0] - reference[0],
                                      z[1] - reference[1],
                                      z[2] - reference[2]);
                    if (r < best) {
                        best = r;
                        memcpy(image, z, sizeof(z));
                    }
                }
    }
    return best;
}

SolutionStatus build_structure(const StructureData *structure,
                               const double *positions, size_t count,
                               StructureBuildResult *result, char *message,
                               size_t message_capacity)
{
    SymmetryOperation *ops;
    size_t n_ops;
    double *sdm = NULL;
    int *flag = NULL;
    size_t i;
    size_t j;
    char text[200];

    if (structure == NULL || positions == NULL || result == NULL ||
        count == 0 || !structure->cell.has_cell) {
        set_message(message, message_capacity,
                    "Structure building needs atoms and a unit cell.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(result, 0, sizeof(*result));
    ops = build_operations(structure, &n_ops);
    if (ops == NULL) {
        set_message(message, message_capacity,
                    "Cannot read the symmetry operations.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    result->count = count;
    result->positions = (double *)malloc(3 * count * sizeof(double));
    result->order = (size_t *)malloc(count * sizeof(size_t));
    result->parent = (size_t *)malloc(count * sizeof(size_t));
    result->link_distance = (double *)calloc(count, sizeof(double));
    sdm = (double *)malloc(count * count * sizeof(double));
    flag = (int *)malloc(count * sizeof(int));
    if (result->positions == NULL || result->order == NULL ||
        result->parent == NULL || result->link_distance == NULL ||
        sdm == NULL || flag == NULL) {
        free(ops);
        free(sdm);
        free(flag);
        structure_build_result_free(result);
        set_message(message, message_capacity,
                    "Out of memory while building the structure.");
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    memcpy(result->positions, positions, 3 * count * sizeof(double));

    /* (a) shortest-distance matrix; every atom flagged -1 */
    for (i = 0; i < count; ++i) {
        flag[i] = -1;
        result->parent[i] = (size_t)-1;
        for (j = 0; j < count; ++j) {
            double image[3];

            sdm[i * count + j] =
                i == j ? 0.0
                       : closest_image(&structure->cell, ops, n_ops,
                                       &positions[3 * j], &positions[3 * i],
                                       image);
        }
    }

    /* (b) the first atom */
    flag[0] = 1;
    result->order[0] = 0;
    result->built = 1;

    for (;;) {
        size_t best_i = 0;
        size_t best_j = 0;
        double best = HUGE_VAL;
        double image[3];

        /* (c) the shortest distance between a built (+1) and an unbuilt
           (-1) atom: flag product -1 */
        for (i = 0; i < count; ++i)
            for (j = 0; j < count; ++j)
                if (flag[i] * flag[j] == -1 && flag[i] == 1 &&
                    sdm[i * count + j] < best) {
                    best = sdm[i * count + j];
                    best_i = i;
                    best_j = j;
                }
        if (best == HUGE_VAL)
            break; /* no product -1 left: everything is built */

        /* (d) atom j moved to its image closest to atom i */
        closest_image(&structure->cell, ops, n_ops, &positions[3 * best_j],
                      &result->positions[3 * best_i], image);
        memcpy(&result->positions[3 * best_j], image, sizeof(image));
        flag[best_j] = 1;
        result->order[result->built++] = best_j;
        result->parent[best_j] = best_i;
        result->link_distance[best_j] = best;
        /* (e) repeat */
    }

    snprintf(text, sizeof(text),
             "Structure built: %lu atoms joined by their shortest "
             "symmetry contacts.",
             (unsigned long)result->built);
    set_message(message, message_capacity, text);
    free(ops);
    free(sdm);
    free(flag);
    return SOLUTION_STATUS_OK;
}

SolutionStatus structure_place_near(const StructureData *structure,
                                    const double *built, size_t built_count,
                                    const double x[3], double out[3],
                                    double *distance)
{
    SymmetryOperation *ops;
    size_t n_ops;
    double best = HUGE_VAL;
    size_t i;

    if (structure == NULL || built == NULL || built_count == 0 ||
        !structure->cell.has_cell)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    ops = build_operations(structure, &n_ops);
    if (ops == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    memcpy(out, x, 3 * sizeof(double));
    for (i = 0; i < built_count; ++i) {
        double image[3];
        double r = closest_image(&structure->cell, ops, n_ops, x,
                                 &built[3 * i], image);

        if (r < best) {
            best = r;
            memcpy(out, image, 3 * sizeof(double));
        }
    }
    if (distance != NULL)
        *distance = best;
    free(ops);
    return SOLUTION_STATUS_OK;
}

/* ------------------------------------------------------------------------
 * Standard origin
 * ------------------------------------------------------------------------ */

#define SO_GRID 24      /* permissible shifts searched on k/24 per axis */
#define SO_EPS 1e-6

/* is v an integer vector plus one of the centring translations? */
static int so_in_lattice(const double v[3], double centring[][3],
                         size_t n_centring)
{
    size_t c;
    int a;

    for (c = 0; c < n_centring; ++c) {
        int ok = 1;

        for (a = 0; a < 3 && ok; ++a) {
            double d = v[a] - centring[c][a];

            ok = fabs(d - floor(d + 0.5)) < SO_EPS;
        }
        if (ok)
            return 1;
    }
    return 0;
}

static int so_rotation_is(const RotationMatrix *r, int diagonal)
{
    int i, j;

    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j)
            if (r->m[i][j] != (i == j ? diagonal : 0))
                return 0;
    return 1;
}

/* length (A) of a fractional vector */
static double so_length(const double g[3][3], const double d[3])
{
    double s = 0.0;
    int a, b;

    for (a = 0; a < 3; ++a)
        for (b = 0; b < 3; ++b)
            s += d[a] * g[a][b] * d[b];
    return s > 0.0 ? sqrt(s) : 0.0;
}

/* a < b coordinate by coordinate (equal within 1e-6) */
static int so_lexi_less(const double a[3], const double b[3])
{
    int i;

    for (i = 0; i < 3; ++i) {
        if (a[i] < b[i] - 1e-6)
            return 1;
        if (a[i] > b[i] + 1e-6)
            return 0;
    }
    return 0;
}

static int so_lexi_equal(const double a[3], const double b[3])
{
    return !so_lexi_less(a, b) && !so_lexi_less(b, a);
}

/* the smallest (coordinate by coordinate) position of a heaviest atom
   after x' = R x + t */
static void so_heaviest(const double *positions, const double *weights,
                        size_t count, const RotationMatrix *r,
                        const double t[3], double out[3])
{
    double heaviest = -HUGE_VAL;
    size_t i;
    int a;

    for (i = 0; i < count; ++i) {
        double w = weights != NULL ? weights[i] : 1.0;

        if (w > heaviest)
            heaviest = w;
    }
    out[0] = out[1] = out[2] = HUGE_VAL;
    for (i = 0; i < count; ++i) {
        double y[3];

        if ((weights != NULL ? weights[i] : 1.0) < heaviest)
            continue;
        for (a = 0; a < 3; ++a)
            y[a] = r->m[a][0] * positions[3 * i] +
                   r->m[a][1] * positions[3 * i + 1] +
                   r->m[a][2] * positions[3 * i + 2] + t[a];
        if (so_lexi_less(y, out))
            memcpy(out, y, sizeof(y));
    }
}

SolutionStatus structure_standard_origin(const StructureData *structure,
                                         const double *positions,
                                         const double *weights, size_t count,
                                         StandardOrigin *out, char *message,
                                         size_t message_capacity)
{
    SymmetryOperation *ops;
    size_t n_ops = 0;
    double centring[192][3];
    size_t n_centring = 0;
    double (*shifts)[3] = NULL; /* the permissible origin shifts */
    size_t n_shifts = 0;
    double proj[3][3];   /* mean rotation: projector on free directions */
    size_t n_rotations = 0;
    double g[3][3];
    double centroid[3] = {0.0, 0.0, 0.0};
    double weight = 0.0;
    double best = HUGE_VAL;
    int best_identity = 0;
    size_t best_op = 0;
    double best_shift[3] = {0.0, 0.0, 0.0};   /* origin shift, map frame */
    double best_trans[3] = {0.0, 0.0, 0.0};   /* full translation */
    double best_centre[3] = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
    double best_heavy[3] = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
    size_t i, o, k;
    int a, c, ia, ib, ic;

    if (structure == NULL || positions == NULL || out == NULL || count == 0 ||
        !structure->cell.has_cell) {
        set_message(message, message_capacity,
                    "The standard origin needs a cell and atoms.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(out, 0, sizeof(*out));
    ops = build_operations(structure, &n_ops);
    shifts = (double (*)[3])malloc(SO_GRID * SO_GRID * SO_GRID *
                                   sizeof(*shifts));
    if (ops == NULL || shifts == NULL) {
        free(ops);
        free(shifts);
        set_message(message, message_capacity,
                    "Cannot parse the symmetry operations.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    {
        const UnitCell *cl = &structure->cell;
        const double deg = 3.14159265358979323846 / 180.0;

        g[0][0] = cl->a * cl->a;
        g[1][1] = cl->b * cl->b;
        g[2][2] = cl->c * cl->c;
        g[0][1] = g[1][0] = cl->a * cl->b * cos(cl->gamma * deg);
        g[0][2] = g[2][0] = cl->a * cl->c * cos(cl->beta * deg);
        g[1][2] = g[2][1] = cl->b * cl->c * cos(cl->alpha * deg);
    }

    /* centring translations (R = I) and the projector on the directions
       every rotation leaves alone (polar directions): the mean of the
       distinct rotations */
    for (a = 0; a < 3; ++a)
        for (c = 0; c < 3; ++c)
            proj[a][c] = 0.0;
    centring[0][0] = centring[0][1] = centring[0][2] = 0.0;
    n_centring = 1;
    for (o = 0; o < n_ops; ++o) {
        const SymmetryOperation *op = &ops[o];
        size_t q;
        int seen = 0;

        if (so_rotation_is(&op->rotation, 1) && n_centring < 192) {
            for (a = 0; a < 3; ++a)
                centring[n_centring][a] =
                    op->translation[a] - floor(op->translation[a]);
            ++n_centring;
        }
        for (q = 0; q < o && !seen; ++q)
            seen = memcmp(&ops[q].rotation, &op->rotation,
                          sizeof(RotationMatrix)) == 0;
        if (!seen) {
            for (a = 0; a < 3; ++a)
                for (c = 0; c < 3; ++c)
                    proj[a][c] += op->rotation.m[a][c];
            ++n_rotations;
        }
    }
    for (a = 0; a < 3; ++a)
        for (c = 0; c < 3; ++c) {
            proj[a][c] /= (double)(n_rotations ? n_rotations : 1);
            if (fabs(proj[a][c]) > SO_EPS)
                out->free_directions = 1;
        }

    /* the permissible origin shifts T: (R - I) T a lattice (or centring)
       vector for every operation (International Tables' permissible
       origins of the space group) */
    for (ia = 0; ia < SO_GRID; ++ia)
        for (ib = 0; ib < SO_GRID; ++ib)
            for (ic = 0; ic < SO_GRID; ++ic) {
                double t[3];
                int ok = 1;

                t[0] = (double)ia / SO_GRID;
                t[1] = (double)ib / SO_GRID;
                t[2] = (double)ic / SO_GRID;
                for (o = 0; o < n_ops && ok; ++o) {
                    double v[3];

                    for (a = 0; a < 3; ++a)
                        v[a] = ops[o].rotation.m[a][0] * t[0] +
                               ops[o].rotation.m[a][1] * t[1] +
                               ops[o].rotation.m[a][2] * t[2] - t[a];
                    ok = so_in_lattice(v, centring, n_centring);
                }
                if (ok)
                    memcpy(shifts[n_shifts++], t, sizeof(t));
            }
    out->permissible = n_shifts;

    /* the Z-weighted centre of mass of the atoms as built */
    for (i = 0; i < count; ++i) {
        double wi = weights != NULL && weights[i] > 0.0 ? weights[i] : 1.0;

        for (a = 0; a < 3; ++a)
            centroid[a] += wi * positions[3 * i + a];
        weight += wi;
    }
    for (a = 0; a < 3; ++a)
        centroid[a] /= weight;
    memcpy(out->centroid_before, centroid, sizeof(centroid));

    /* every image of the structure under the group (x' = R x + s) with
       every permissible origin shift: the one whose centre of mass comes
       nearest the cell centre (whole-cell translations free; along polar
       directions put exactly on it) */
    for (o = 0; o < n_ops; ++o) {
        const SymmetryOperation *op = &ops[o];
        int identity = so_rotation_is(&op->rotation, 1) &&
                       fabs(op->translation[0] - floor(op->translation[0] +
                                                       0.5)) < SO_EPS &&
                       fabs(op->translation[1] - floor(op->translation[1] +
                                                       0.5)) < SO_EPS &&
                       fabs(op->translation[2] - floor(op->translation[2] +
                                                       0.5)) < SO_EPS;
        double image[3];

        for (a = 0; a < 3; ++a)
            image[a] = op->rotation.m[a][0] * centroid[0] +
                       op->rotation.m[a][1] * centroid[1] +
                       op->rotation.m[a][2] * centroid[2] +
                       op->translation[a];
        for (k = 0; k < n_shifts; ++k) {
            const double *t = shifts[k];
            double moved[3], slide[3], d[3], trans[3], origin_shift[3];
            double dist;

            for (a = 0; a < 3; ++a)
                moved[a] = image[a] + t[a];
            /* polar directions: slide onto the centre */
            for (a = 0; a < 3; ++a) {
                slide[a] = 0.0;
                for (c = 0; c < 3; ++c)
                    slide[a] += proj[a][c] * (0.5 - moved[c]);
            }
            for (a = 0; a < 3; ++a) {
                double m = moved[a] + slide[a] - 0.5;
                double whole = floor(m + 0.5);

                d[a] = m - whole;
                origin_shift[a] = t[a] + slide[a];
                trans[a] = op->translation[a] + t[a] + slide[a] - whole;
            }
            dist = so_length(g, d);
            /* ties (the cell centre is often a symmetry element, so mirror
               placements are equally close) are broken by the result alone,
               whatever presentation the solution came in: the smallest
               centre of mass, then the smallest position of a heaviest
               atom, compared coordinate by coordinate */
            {
                double centre_new[3], heavy_new[3];
                int better = dist < best - 1e-6;

                if (!better && dist < best + 1e-6) {
                    for (a = 0; a < 3; ++a)
                        centre_new[a] = 0.5 + d[a];
                    so_heaviest(positions, weights, count, &op->rotation,
                                trans, heavy_new);
                    better = so_lexi_less(centre_new, best_centre) ||
                             (so_lexi_equal(centre_new, best_centre) &&
                              so_lexi_less(heavy_new, best_heavy));
                }
                if (better) {
                    best = dist;
                    best_identity = identity;
                    best_op = o;
                    memcpy(best_shift, origin_shift, sizeof(origin_shift));
                    memcpy(best_trans, trans, sizeof(trans));
                    for (a = 0; a < 3; ++a)
                        best_centre[a] = 0.5 + d[a];
                    so_heaviest(positions, weights, count, &op->rotation,
                                trans, best_heavy);
                }
            }
        }
    }
    out->rotation = ops[best_op].rotation;
    memcpy(out->translation, best_trans, sizeof(best_trans));
    memcpy(out->origin_shift, best_shift, sizeof(best_shift));
    out->distance = best;
    out->image_of_identity = best_identity;
    for (a = 0; a < 3; ++a)
        out->centroid_after[a] =
            out->rotation.m[a][0] * centroid[0] +
            out->rotation.m[a][1] * centroid[1] +
            out->rotation.m[a][2] * centroid[2] + out->translation[a];
    free(shifts);
    free(ops);
    return SOLUTION_STATUS_OK;
}

/*
 * Fragments: atoms joined (directly, as built) by bonds - shorter than the
 * sum of the covalent radii + 0.45 A.  fragment[i] gets 0..count-1; returns
 * the number of fragments.
 */
static size_t so_fragments(const UnitCell *cell, const double *positions,
                           const int *z, size_t n, size_t *fragment)
{
    size_t *stack = (size_t *)malloc((n + 1) * sizeof(size_t));
    size_t count = 0;
    size_t i, j;

    for (i = 0; i < n; ++i)
        fragment[i] = (size_t)-1;
    if (stack == NULL) {
        for (i = 0; i < n; ++i)
            fragment[i] = 0;
        return 1;
    }
    for (i = 0; i < n; ++i) {
        size_t top = 0;

        if (fragment[i] != (size_t)-1)
            continue;
        fragment[i] = count;
        stack[top++] = i;
        while (top > 0) {
            size_t a = stack[--top];

            for (j = 0; j < n; ++j) {
                const double *p = &positions[3 * a];
                const double *q = &positions[3 * j];

                if (fragment[j] != (size_t)-1)
                    continue;
                if (vector_length(cell, q[0] - p[0], q[1] - p[1],
                                  q[2] - p[2]) <=
                    element_covalent_radius(z[a]) +
                        element_covalent_radius(z[j]) + 0.45) {
                    fragment[j] = count;
                    stack[top++] = j;
                }
            }
        }
        ++count;
    }
    free(stack);
    return count;
}

/*
 * Steps 2-3 of the standard placement with fragment `main` as the main
 * molecule: positions changed in place, `out` the change of step 2.
 */
static SolutionStatus so_place_with_main(const StructureData *structure,
                                         double *positions, const int *z,
                                         size_t count, const size_t *fragment,
                                         size_t n_frag, size_t main,
                                         const SymmetryOperation *ops,
                                         size_t n_ops, StandardOrigin *out,
                                         char *message,
                                         size_t message_capacity)
{
    double *main_pos = (double *)malloc(3 * count * sizeof(double));
    double *main_w = (double *)malloc(count * sizeof(double));
    double main_centre[3];
    size_t n_main = 0;
    size_t i, f, o;
    int a;
    SolutionStatus status;

    if (main_pos == NULL || main_w == NULL) {
        free(main_pos);
        free(main_w);
        set_message(message, message_capacity,
                    "Out of memory placing the structure.");
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    /* the standard origin of the main fragment, applied to all */
    for (i = 0; i < count; ++i)
        if (fragment[i] == main) {
            memcpy(&main_pos[3 * n_main], &positions[3 * i], 3 * sizeof(double));
            main_w[n_main++] = z[i] > 0 ? z[i] : 1;
        }
    status = structure_standard_origin(structure, main_pos, main_w, n_main,
                                       out, message, message_capacity);
    free(main_pos);
    free(main_w);
    if (status != SOLUTION_STATUS_OK)
        return status;
    for (i = 0; i < count; ++i) {
        double x[3], y[3];

        memcpy(x, &positions[3 * i], sizeof(x));
        for (a = 0; a < 3; ++a)
            y[a] = out->rotation.m[a][0] * x[0] +
                   out->rotation.m[a][1] * x[1] +
                   out->rotation.m[a][2] * x[2] + out->translation[a];
        memcpy(&positions[3 * i], y, sizeof(y));
    }
    memcpy(main_centre, out->centroid_after, sizeof(main_centre));

    /* the other fragments next to the main one */
    for (f = 0; f < n_frag; ++f) {
        double centre[3] = {0.0, 0.0, 0.0};
        double weight = 0.0;
        double best = HUGE_VAL;
        double best_centre[3] = {HUGE_VAL, HUGE_VAL, HUGE_VAL};
        size_t best_op = 0;
        double best_lattice[3] = {0.0, 0.0, 0.0};

        if (f == main)
            continue;
        for (i = 0; i < count; ++i)
            if (fragment[i] == f) {
                double w = z[i] > 0 ? z[i] : 1;

                for (a = 0; a < 3; ++a)
                    centre[a] += w * positions[3 * i + a];
                weight += w;
            }
        for (a = 0; a < 3; ++a)
            centre[a] /= weight;
        for (o = 0; o < n_ops; ++o) {
            double y[3], base[3];
            int d0, d1, d2;

            for (a = 0; a < 3; ++a) {
                y[a] = ops[o].rotation.m[a][0] * centre[0] +
                       ops[o].rotation.m[a][1] * centre[1] +
                       ops[o].rotation.m[a][2] * centre[2] +
                       ops[o].translation[a];
                base[a] = -floor(y[a] - main_centre[a] + 0.5);
            }
            for (d0 = -1; d0 <= 1; ++d0)
                for (d1 = -1; d1 <= 1; ++d1)
                    for (d2 = -1; d2 <= 1; ++d2) {
                        double c[3], r;

                        c[0] = y[0] + base[0] + d0;
                        c[1] = y[1] + base[1] + d1;
                        c[2] = y[2] + base[2] + d2;
                        r = vector_length(&structure->cell,
                                          c[0] - main_centre[0],
                                          c[1] - main_centre[1],
                                          c[2] - main_centre[2]);
                        if (r < best - 1e-6 ||
                            (r < best + 1e-6 && so_lexi_less(c, best_centre))) {
                            best = r;
                            memcpy(best_centre, c, sizeof(c));
                            best_op = o;
                            best_lattice[0] = base[0] + d0;
                            best_lattice[1] = base[1] + d1;
                            best_lattice[2] = base[2] + d2;
                        }
                    }
        }
        for (i = 0; i < count; ++i)
            if (fragment[i] == f) {
                double x[3], y[3];

                memcpy(x, &positions[3 * i], sizeof(x));
                for (a = 0; a < 3; ++a)
                    y[a] = ops[best_op].rotation.m[a][0] * x[0] +
                           ops[best_op].rotation.m[a][1] * x[1] +
                           ops[best_op].rotation.m[a][2] * x[2] +
                           ops[best_op].translation[a] + best_lattice[a];
                memcpy(&positions[3 * i], y, sizeof(y));
            }
    }
    return SOLUTION_STATUS_OK;
}

/*
 * The standard placement of a solution, the same however it came:
 *   1. the atoms (as built: molecules connected) split into fragments;
 *   2. the main fragment - the most electrons, then the most atoms - placed
 *      by structure_standard_origin (of the permissible origins and its
 *      symmetry images, centre of mass nearest the cell centre); when
 *      several fragments tie (Z' > 1: identical molecules), each is tried
 *      and the placement kept is the one whose main molecule ends nearest
 *      the cell centre, then with the smallest centre of mass, then the
 *      smallest heaviest-atom position (coordinate by coordinate) - a
 *      choice made on the result alone, not on the order of the atoms;
 *   3. every other fragment (ions, solvent, the other molecules) moved to
 *      its symmetry image whose centre of mass is nearest that of the main
 *      fragment; ties: the smallest centre, coordinate by coordinate.
 * positions (3 per atom) are changed in place; z the atomic numbers.
 * `out` describes step 2 (apply it first to anything else, e.g. peaks).
 */
SolutionStatus structure_standard_placement(const StructureData *structure,
                                            double *positions, const int *z,
                                            size_t count, StandardOrigin *out,
                                            size_t *fragments, char *message,
                                            size_t message_capacity)
{
    size_t *fragment = NULL;
    double *mass = NULL;
    size_t *atoms_in = NULL;
    double *trial = NULL;
    double *best_positions = NULL;
    double *weights = NULL;
    SymmetryOperation *ops = NULL;
    size_t n_ops = 0;
    size_t n_frag, top = 0, f, i;
    size_t tied = 0;
    int have = 0;
    double best_key[7];
    StandardOrigin best_out;
    SolutionStatus status = SOLUTION_STATUS_OUT_OF_MEMORY;

    if (structure == NULL || positions == NULL || z == NULL || count == 0 ||
        out == NULL || !structure->cell.has_cell) {
        set_message(message, message_capacity,
                    "The standard placement needs a cell and atoms.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(&best_out, 0, sizeof(best_out));
    fragment = (size_t *)malloc(count * sizeof(size_t));
    mass = (double *)calloc(count, sizeof(double));
    atoms_in = (size_t *)calloc(count, sizeof(size_t));
    trial = (double *)malloc(3 * count * sizeof(double));
    best_positions = (double *)malloc(3 * count * sizeof(double));
    weights = (double *)malloc(count * sizeof(double));
    ops = build_operations(structure, &n_ops);
    if (fragment == NULL || mass == NULL || atoms_in == NULL ||
        trial == NULL || best_positions == NULL || weights == NULL ||
        ops == NULL)
        goto done;
    for (i = 0; i < count; ++i)
        weights[i] = z[i] > 0 ? z[i] : 1;

    /* 1. fragments; the candidates for the main one */
    n_frag = so_fragments(&structure->cell, positions, z, count, fragment);
    for (i = 0; i < count; ++i) {
        mass[fragment[i]] += weights[i];
        ++atoms_in[fragment[i]];
    }
    for (f = 1; f < n_frag; ++f)
        if (mass[f] > mass[top] + 1e-9 ||
            (fabs(mass[f] - mass[top]) <= 1e-9 && atoms_in[f] > atoms_in[top]))
            top = f;
    if (fragments != NULL)
        *fragments = n_frag;

    /* 2-3. every tied candidate as the main molecule; the best result */
    for (f = 0; f < n_frag; ++f) {
        double key[7];
        double heavy[3];
        int a;
        int better;

        if (fabs(mass[f] - mass[top]) > 1e-9 || atoms_in[f] != atoms_in[top])
            continue;
        ++tied;
        memcpy(trial, positions, 3 * count * sizeof(double));
        status = so_place_with_main(structure, trial, z, count, fragment,
                                    n_frag, f, ops, n_ops, out, message,
                                    message_capacity);
        if (status != SOLUTION_STATUS_OK)
            goto done;
        /* the key: distance to the cell centre, the centre of mass, the
           smallest heaviest-atom position of the main molecule */
        {
            static const RotationMatrix identity = {
                {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
            static const double zero[3] = {0.0, 0.0, 0.0};
            double *main_pos = NULL;
            double *main_w = NULL;
            size_t n_main = 0;

            main_pos = (double *)malloc(3 * atoms_in[f] * sizeof(double));
            main_w = (double *)malloc(atoms_in[f] * sizeof(double));
            if (main_pos == NULL || main_w == NULL) {
                free(main_pos);
                free(main_w);
                status = SOLUTION_STATUS_OUT_OF_MEMORY;
                goto done;
            }
            for (i = 0; i < count; ++i)
                if (fragment[i] == f) {
                    memcpy(&main_pos[3 * n_main], &trial[3 * i],
                           3 * sizeof(double));
                    main_w[n_main++] = weights[i];
                }
            so_heaviest(main_pos, main_w, n_main, &identity, zero, heavy);
            free(main_pos);
            free(main_w);
        }
        key[0] = out->distance;
        for (a = 0; a < 3; ++a) {
            key[1 + a] = out->centroid_after[a];
            key[4 + a] = heavy[a];
        }
        better = !have || key[0] < best_key[0] - 1e-6;
        if (!better && key[0] < best_key[0] + 1e-6)
            better = so_lexi_less(&key[1], &best_key[1]) ||
                     (so_lexi_equal(&key[1], &best_key[1]) &&
                      so_lexi_less(&key[4], &best_key[4]));
        if (better) {
            have = 1;
            memcpy(best_key, key, sizeof(key));
            best_out = *out;
            memcpy(best_positions, trial, 3 * count * sizeof(double));
        }
    }
    memcpy(positions, best_positions, 3 * count * sizeof(double));
    *out = best_out;
    out->main_candidates = tied;
    status = SOLUTION_STATUS_OK;
done:
    free(ops);
    free(fragment);
    free(mass);
    free(atoms_in);
    free(trial);
    free(best_positions);
    free(weights);
    if (status == SOLUTION_STATUS_OUT_OF_MEMORY)
        set_message(message, message_capacity,
                    "Out of memory placing the structure.");
    return status;
}
