/*
 * symmetry_recovery.c - place a P1 phase solution in its space group.
 *
 * Structure-solution methods (direct methods, dual-space, charge flipping)
 * work most easily in P1, where the origin is free.  Their phases phi(h) then
 * describe the structure at an arbitrary origin, and possibly inverted.
 * For a symmetry operation x' = R x + s the phases of the structure at the
 * space-group origin obey
 *
 *     phi(h) = phi(h R) + 2 pi h.s
 *
 * so the origin shift t and hand sign (+1 or -1) are found by maximizing the
 * agreement of the shifted phases phi'(h) = sign phi(h) + 2 pi h.t with all
 * operations:
 *
 *   S(t) = sum_ops sum_h |A_h A_hR| cos(D(h) + 2 pi (h - hR).t),
 *   D(h) = sign (phi(h) - phi(hR)) - 2 pi h.s.
 *
 * S(t) is a Fourier sum over k = h - hR, so one FFT gives it for every t.
 * Then every operation is scored (1 obeyed, about 0 not), the phases are
 * averaged over the symmetry equivalents, an E-map is computed and its
 * peaks are kept in the asymmetric unit (symmetry-equivalent peaks merged),
 * and a SHELX .res is written with the space-group LATT/SYMM cards.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "jardin.h"

#define SR_TWO_PI 6.283185307179586476925
#define SR_MAX_GRID 512
#define SR_MAX_CENTRING 8
#define SR_MAX_ORBIT 192 /* largest number of operations of a space group */

void symmetry_recovery_options_init(SymmetryRecoveryOptions *options)
{
    if (options == NULL)
        return;
    memset(options, 0, sizeof(*options));
    options->peak_separation = 0.5;
    options->min_distance = 1.1;
    options->sphere_radius = 0.7;
    options->density_cycles = 0;
    options->convergence = 1.0;
    options->extend_phases = 1;
    parameters_apply(&PARAMS_SYMMETRY, options);
}

void symmetry_recovery_result_free(SymmetryRecoveryResult *result)
{
    if (result == NULL)
        return;
    free(result->operation_score);
    free(result->phases);
    free(result->weights);
    free(result->peaks);
    memset(result, 0, sizeof(*result));
}

static double wrap_unit(double x)
{
    x -= floor(x);
    return x > 1.0 - 1e-9 ? 0.0 : x;
}

static int translation_equal(const double a[3], const double b[3])
{
    int i;

    for (i = 0; i < 3; ++i) {
        double d = a[i] - b[i];
        if (fabs(d - floor(d + 0.5)) > 1e-3)
            return 0;
    }
    return 1;
}

static int rotation_is(const RotationMatrix *r, int diagonal)
{
    int i;
    int j;

    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j)
            if (r->m[i][j] != (i == j ? diagonal : 0))
                return 0;
    return 1;
}

static int rotation_equal(const RotationMatrix *a, const RotationMatrix *b,
                          int sign)
{
    int i;
    int j;

    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j)
            if (a->m[i][j] != sign * b->m[i][j])
                return 0;
    return 1;
}

static int is_identity(const SymmetryOperation *op)
{
    static const double zero[3] = {0.0, 0.0, 0.0};

    return rotation_is(&op->rotation, 1) &&
           translation_equal(op->translation, zero);
}

/* ------------------------------------------------------------------------
 * SHELX LATT / SYMM from a full list of operations
 * ------------------------------------------------------------------------ */

static int in_set(const double t[3], double set[][3], size_t n)
{
    size_t i;

    for (i = 0; i < n; ++i)
        if (translation_equal(t, set[i]))
            return 1;
    return 0;
}

/* SHELX lattice type 1..7 (P I R F A B C) of the centring set, 0 unknown */
static int lattice_type(double centring[][3], size_t n)
{
    static const double sets[7][3][3] = {
        {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}},
        {{0.5, 0.5, 0.5}, {0, 0, 0}, {0, 0, 0}},
        {{2.0 / 3, 1.0 / 3, 1.0 / 3}, {1.0 / 3, 2.0 / 3, 2.0 / 3}, {0, 0, 0}},
        {{0, 0.5, 0.5}, {0.5, 0, 0.5}, {0.5, 0.5, 0}},
        {{0, 0.5, 0.5}, {0, 0, 0}, {0, 0, 0}},
        {{0.5, 0, 0.5}, {0, 0, 0}, {0, 0, 0}},
        {{0.5, 0.5, 0}, {0, 0, 0}, {0, 0, 0}}};
    static const size_t sizes[7] = {0, 1, 2, 3, 1, 1, 1};
    int type;

    /* centring[0] is the zero translation */
    for (type = 0; type < 7; ++type) {
        size_t i;
        int match = sizes[type] + 1 == n;

        for (i = 0; i < sizes[type] && match; ++i)
            match = in_set(sets[type][i], centring, n);
        if (match)
            return type + 1;
    }
    return 0;
}

/*
 * LATT and the SYMM cards (pointers into `texts`) for the operations:
 * centring translations become the lattice type, an inversion at the origin
 * (or at a centring vector) the sign of LATT, and of the remaining
 * operations one representative per coset is listed.
 */
static size_t shelx_symmetry(const SymmetryOperation *ops,
                             const char *const *texts, size_t n, int *latt,
                             const char **symm)
{
    double centring[SR_MAX_CENTRING][3];
    size_t n_centring = 1;
    unsigned char *covered;
    size_t count = 0;
    size_t i;
    size_t j;
    size_t c;
    int type;
    int centro = 0;

    centring[0][0] = centring[0][1] = centring[0][2] = 0.0;
    for (i = 0; i < n; ++i)
        if (rotation_is(&ops[i].rotation, 1) &&
            !in_set(ops[i].translation, centring, n_centring) &&
            n_centring < SR_MAX_CENTRING) {
            memcpy(centring[n_centring], ops[i].translation, sizeof(double) * 3);
            ++n_centring;
        }
    type = lattice_type(centring, n_centring);
    if (type == 0) {
        type = 1; /* unusual centring: list the translations as SYMM */
        n_centring = 1;
    }
    for (i = 0; i < n; ++i)
        if (rotation_is(&ops[i].rotation, -1) &&
            in_set(ops[i].translation, centring, n_centring))
            centro = 1;

    covered = (unsigned char *)calloc(n != 0 ? n : 1, 1);
    if (covered == NULL) {
        *latt = centro ? type : -type;
        return 0;
    }
    for (i = 0; i < n; ++i) {
        if (rotation_is(&ops[i].rotation, 1) &&
            in_set(ops[i].translation, centring, n_centring))
            covered[i] = 1;
        if (centro && rotation_is(&ops[i].rotation, -1) &&
            in_set(ops[i].translation, centring, n_centring))
            covered[i] = 1;
    }
    for (i = 0; i < n; ++i) {
        if (covered[i])
            continue;
        symm[count++] = texts[i];
        for (j = 0; j < n; ++j) {
            for (c = 0; c < n_centring && !covered[j]; ++c) {
                double t[3];
                int a;

                for (a = 0; a < 3; ++a)
                    t[a] = ops[i].translation[a] + centring[c][a];
                if (rotation_equal(&ops[j].rotation, &ops[i].rotation, 1) &&
                    translation_equal(ops[j].translation, t))
                    covered[j] = 1;
                for (a = 0; a < 3; ++a)
                    t[a] = -ops[i].translation[a] + centring[c][a];
                if (centro &&
                    rotation_equal(&ops[j].rotation, &ops[i].rotation, -1) &&
                    translation_equal(ops[j].translation, t))
                    covered[j] = 1;
            }
        }
    }
    free(covered);
    *latt = centro ? type : -type;
    return count;
}

size_t structure_shelx_symmetry(const StructureData *structure, int *latt,
                                const char **symm)
{
    SymmetryOperation *ops;
    size_t n;
    size_t i;
    size_t count;

    *latt = -1;
    if (structure == NULL || structure->symmetry_operation_count == 0)
        return 0;
    n = structure->symmetry_operation_count;
    ops = (SymmetryOperation *)calloc(n, sizeof(*ops));
    if (ops == NULL)
        return 0;
    for (i = 0; i < n; ++i)
        if (!parse_symop(structure->symmetry_operations[i], &ops[i].rotation,
                         ops[i].translation)) {
            free(ops);
            return 0;
        }
    count = shelx_symmetry(ops,
                           (const char *const *)structure->symmetry_operations,
                           n, latt, symm);
    free(ops);
    return count;
}

/* ------------------------------------------------------------------------
 * Origin and hand
 * ------------------------------------------------------------------------ */

typedef struct {
    const int *hkl;
    const double *amplitude;
    const double *phase;
    const unsigned char *known;
    size_t count;
    const SymmetryOperation *ops;
    size_t n_ops;
    HklIndex index;
} SrData;

static double dot_h(const int *h, const double t[3])
{
    return h[0] * t[0] + h[1] * t[1] + h[2] * t[2];
}

/* partner j of reflection i under operation o (h R), if known */
static int sr_partner(const SrData *d, size_t i, size_t o, size_t *j,
                      int k[3])
{
    const int *h = &d->hkl[3 * i];
    int image[3];

    apply_rotation(&d->ops[o].rotation, h[0], h[1], h[2], image);
    if (!hkl_index_get(&d->index, image[0], image[1], image[2], j) ||
        !d->known[*j])
        return 0;
    k[0] = h[0] - image[0];
    k[1] = h[1] - image[1];
    k[2] = h[2] - image[2];
    return 1;
}

/* parabolic sub-grid refinement of a maximum along each axis */
static void refine_maximum(const double *values, const size_t grid[3],
                           size_t index, double t[3])
{
    size_t p[3];
    int a;

    p[0] = index % grid[0];
    p[1] = (index / grid[0]) % grid[1];
    p[2] = index / (grid[0] * grid[1]);
    for (a = 0; a < 3; ++a) {
        double offset = 0.0;

        if (grid[a] >= 3) {
            size_t lo[3];
            size_t hi[3];
            double m;
            double c = values[index];
            double pl;
            double curvature;

            memcpy(lo, p, sizeof(p));
            memcpy(hi, p, sizeof(p));
            lo[a] = (p[a] + grid[a] - 1) % grid[a];
            hi[a] = (p[a] + 1) % grid[a];
            m = values[lo[0] + grid[0] * (lo[1] + grid[1] * lo[2])];
            pl = values[hi[0] + grid[0] * (hi[1] + grid[1] * hi[2])];
            curvature = m - 2.0 * c + pl;
            if (curvature < 0.0)
                offset = 0.5 * (m - pl) / curvature;
        }
        t[a] = wrap_unit(((double)p[a] + offset) / (double)grid[a]);
    }
}

/* S(t)/sum w maximized over t, for one hand; returns the score */
static double sr_origin_search(const SrData *d, int sign,
                               const size_t grid[3], double t[3])
{
    size_t total = grid[0] * grid[1] * grid[2];
    Complex *map = (Complex *)calloc(total, sizeof(Complex));
    double *values;
    double norm = 0.0;
    size_t best = 0;
    size_t i;
    size_t o;

    t[0] = t[1] = t[2] = 0.0;
    if (map == NULL)
        return -1.0;
    for (o = 0; o < d->n_ops; ++o) {
        if (is_identity(&d->ops[o]))
            continue;
        for (i = 0; i < d->count; ++i) {
            const int *h = &d->hkl[3 * i];
            size_t j;
            int k[3];
            size_t idx[3];
            double w;
            double delta;
            int a;

            if (!d->known[i] || !sr_partner(d, i, o, &j, k))
                continue;
            w = d->amplitude[i] * d->amplitude[j];
            delta = sign * (d->phase[i] - d->phase[j]) -
                    SR_TWO_PI * dot_h(h, d->ops[o].translation);
            for (a = 0; a < 3; ++a) {
                long n = (long)grid[a];
                idx[a] = (size_t)(((k[a] % n) + n) % n);
            }
            map[idx[0] + grid[0] * (idx[1] + grid[1] * idx[2])].re +=
                w * cos(delta);
            map[idx[0] + grid[0] * (idx[1] + grid[1] * idx[2])].im +=
                w * sin(delta);
            norm += w;
        }
    }
    if (!(norm > 0.0)) {
        free(map);
        return 1.0; /* no constraints (P1) */
    }
    if (!fft_3d(map, grid, +1)) {
        free(map);
        return -1.0;
    }
    values = (double *)malloc(total * sizeof(double));
    if (values == NULL) {
        free(map);
        return -1.0;
    }
    for (i = 0; i < total; ++i) {
        values[i] = map[i].re;
        if (values[i] > values[best])
            best = i;
    }
    refine_maximum(values, grid, best, t);
    free(values);
    free(map);
    return 0.0; /* the caller scores the refined origin */
}

/* agreement of every operation with the phases at (sign, t) */
static double sr_score(const SrData *d, int sign, const double t[3],
                       double *per_op)
{
    double total = 0.0;
    double norm = 0.0;
    size_t o;
    size_t i;

    for (o = 0; o < d->n_ops; ++o) {
        double sum = 0.0;
        double weight = 0.0;

        for (i = 0; i < d->count && !is_identity(&d->ops[o]); ++i) {
            const int *h = &d->hkl[3 * i];
            size_t j;
            int k[3];
            double w;
            double delta;

            if (!d->known[i] || !sr_partner(d, i, o, &j, k))
                continue;
            w = d->amplitude[i] * d->amplitude[j];
            delta = sign * (d->phase[i] - d->phase[j]) -
                    SR_TWO_PI * dot_h(h, d->ops[o].translation) +
                    SR_TWO_PI * dot_h(k, t);
            sum += w * cos(delta);
            weight += w;
        }
        if (per_op != NULL)
            per_op[o] = is_identity(&d->ops[o]) ? 1.0
                        : weight > 0.0         ? sum / weight
                                               : 0.0;
        total += sum;
        norm += weight;
    }
    return norm > 0.0 ? total / norm : 1.0;
}

/* Refines t by parabolic line searches on the exact score along each axis,
   starting from the grid maximum (step = one grid interval). */
static void sr_refine_origin(const SrData *d, int sign, const size_t grid[3],
                             double t[3])
{
    double step[3];
    int cycle;
    int a;

    for (a = 0; a < 3; ++a)
        step[a] = 1.0 / (double)grid[a];
    for (cycle = 0; cycle < 6; ++cycle) {
        for (a = 0; a < 3; ++a) {
            double centre = sr_score(d, sign, t, NULL);
            double plus;
            double minus;
            double curvature;
            double saved = t[a];

            t[a] = saved + step[a];
            plus = sr_score(d, sign, t, NULL);
            t[a] = saved - step[a];
            minus = sr_score(d, sign, t, NULL);
            t[a] = saved;
            curvature = plus - 2.0 * centre + minus;
            if (curvature < 0.0) {
                double offset = 0.5 * (minus - plus) / curvature;
                if (offset > 1.0)
                    offset = 1.0;
                if (offset < -1.0)
                    offset = -1.0;
                t[a] = saved + offset * step[a];
                if (sr_score(d, sign, t, NULL) < centre)
                    t[a] = saved;
            }
            t[a] = wrap_unit(t[a]);
            step[a] *= 0.5;
        }
    }
}

/* ------------------------------------------------------------------------
 * Driver
 * ------------------------------------------------------------------------ */

static void sr_grid(const SrData *d, const UnitCell *cell, double d_min,
                    int for_origin, size_t grid[3])
{
    double lengths[3];
    int max_index[3] = {0, 0, 0};
    size_t i;
    int a;

    lengths[0] = cell->a;
    lengths[1] = cell->b;
    lengths[2] = cell->c;
    for (i = 0; i < d->count; ++i)
        for (a = 0; a < 3; ++a)
            /* the origin search uses the phased reflections; the density
               every reflection with an amplitude (weak ones too) */
            if ((for_origin ? d->known[i] != 0 : d->amplitude[i] > 0.0) &&
                abs(d->hkl[3 * i + a]) > max_index[a])
                max_index[a] = abs(d->hkl[3 * i + a]);
    for (a = 0; a < 3; ++a) {
        size_t needed;

        if (for_origin) {
            /* |h - hR| <= 2 |h|max; sampled finely for the origin */
            needed = 4 * (size_t)max_index[a] + 2;
        } else {
            size_t sampled =
                d_min > 0.0 ? (size_t)ceil(3.0 * lengths[a] / d_min) : 0;
            needed = 2 * (size_t)max_index[a] + 1;
            if (sampled > needed)
                needed = sampled;
        }
        grid[a] = next_fft_size(needed);
        if (grid[a] > SR_MAX_GRID)
            grid[a] = SR_MAX_GRID;
    }
}

/*
 * Integral of the map (density per A^3) over a sphere of `radius` A around
 * the fractional point `centre`: sum of the grid values within the sphere
 * times the volume per grid point.
 */
static double sphere_integral(const PattersonMap *map, double g_star[3][3],
                              const double centre[3], double radius)
{
    double voxel = map->volume / (double)(map->grid[0] * map->grid[1] *
                                          map->grid[2]);
    double position[3];
    long base[3];
    long half[3];
    long i0;
    long i1;
    long i2;
    double sum = 0.0;
    int a;

    for (a = 0; a < 3; ++a) {
        /* the sphere spans radius |a*| along fractional axis a */
        position[a] = centre[a] * (double)map->grid[a];
        base[a] = (long)floor(position[a]);
        half[a] = (long)ceil(radius * sqrt(g_star[a][a]) *
                             (double)map->grid[a]) + 1;
    }
    for (i2 = base[2] - half[2]; i2 <= base[2] + half[2]; ++i2)
        for (i1 = base[1] - half[1]; i1 <= base[1] + half[1]; ++i1)
            for (i0 = base[0] - half[0]; i0 <= base[0] + half[0]; ++i0) {
                double d0 = ((double)i0 - position[0]) / map->grid[0];
                double d1 = ((double)i1 - position[1]) / map->grid[1];
                double d2 = ((double)i2 - position[2]) / map->grid[2];

                if (vector_length(&map->cell, d0, d1, d2) <= radius)
                    sum += map_value(map, i0, i1, i2);
            }
    return sum * voxel;
}

/* qsort: peaks by integrated density (the `relative` field), descending */
static int compare_peak_integrals(const void *a, const void *b)
{
    double x = ((const PattersonPeak *)a)->relative;
    double y = ((const PattersonPeak *)b)->relative;

    return x > y ? -1 : (x < y);
}

static void sr_apply_operation(const SymmetryOperation *op, const double x[3],
                               double out[3])
{
    int i;

    for (i = 0; i < 3; ++i)
        out[i] = op->rotation.m[i][0] * x[0] + op->rotation.m[i][1] * x[1] +
                 op->rotation.m[i][2] * x[2] + op->translation[i];
}

/*
 * Averages the phases (P1 frame of the solution, phase_p1) over the
 * symmetry-equivalent reflections at origin t and hand `sign`:
 *   phi'(h) = sign phi(h) + 2 pi h.t, then for every operation
 *   phi'(h) ~ phi'(hR) + 2 pi h.s.
 * Gives the averaged phases at the space-group origin and the consistency
 * of each average (|mean unit vector|, 0..1).
 */
static void sr_average_phases(const SrData *d, int sign, const double t[3],
                              const double *phase_p1, double *phases_sg,
                              double *weights)
{
    size_t i;
    size_t o;

    for (i = 0; i < d->count; ++i) {
        const int *h = &d->hkl[3 * i];
        double shifted;
        double re;
        double im;
        size_t terms = 1;

        if (!d->known[i])
            continue;
        shifted = sign * phase_p1[i] + SR_TWO_PI * dot_h(h, t);
        re = cos(shifted);
        im = sin(shifted);
        for (o = 0; o < d->n_ops; ++o) {
            size_t j;
            int k[3];
            double estimate;

            if (is_identity(&d->ops[o]) || !sr_partner(d, i, o, &j, k))
                continue;
            estimate = sign * phase_p1[j] +
                       SR_TWO_PI * dot_h(&d->hkl[3 * j], t) +
                       SR_TWO_PI * dot_h(h, d->ops[o].translation);
            re += cos(estimate);
            im += sin(estimate);
            ++terms;
        }
        phases_sg[i] = atan2(im, re);
        weights[i] = sqrt(re * re + im * im) / (double)terms;
    }
}

/*
 * Density of the model in the P1 frame of the solution, with negative
 * density set to 0: the averaged phases are taken back to that frame,
 * phi_P1(h) = sign (phi_avg(h) - 2 pi h.t), and
 *   rho(x) = (1/V) sum_h c_h cos(phi_P1(h) - 2 pi h.x),
 * with c_h = |A_h| times the consistency of the average.  Returns 0 when
 * out of memory.
 */
static int sr_density(const SrData *d, int sign, const double t[3],
                      const double *phases_sg, const double *weights,
                      const UnitCell *cell, double volume, double d_min,
                      const size_t grid[3], PattersonMap *map,
                      double *negative_fraction)
{
    size_t total = grid[0] * grid[1] * grid[2];
    Complex *data = (Complex *)calloc(total, sizeof(Complex));
    size_t negative = 0;
    double sum = 0.0;
    double sum2 = 0.0;
    size_t i;

    memset(map, 0, sizeof(*map));
    if (data == NULL)
        return 0;
    for (i = 0; i < d->count; ++i) {
        const int *h = &d->hkl[3 * i];
        size_t idx[3];
        double c;
        double phase_p1;
        int a;

        if (!d->known[i])
            continue;
        for (a = 0; a < 3; ++a) {
            long n = (long)grid[a];
            idx[a] = (size_t)(((h[a] % n) + n) % n);
        }
        c = d->amplitude[i] * weights[i];
        phase_p1 = sign * (phases_sg[i] - SR_TWO_PI * dot_h(h, t));
        data[idx[0] + grid[0] * (idx[1] + grid[1] * idx[2])].re +=
            c * cos(phase_p1);
        data[idx[0] + grid[0] * (idx[1] + grid[1] * idx[2])].im +=
            c * sin(phase_p1);
    }
    if (!fft_3d(data, grid, -1)) {
        free(data);
        return 0;
    }
    map->values = (double *)malloc(total * sizeof(double));
    if (map->values == NULL) {
        free(data);
        return 0;
    }
    memcpy(map->grid, grid, sizeof(map->grid));
    map->cell = *cell;
    map->volume = volume;
    map->d_min = d_min;
    for (i = 0; i < total; ++i) {
        double value = data[i].re / volume;

        if (value < 0.0) {
            value = 0.0; /* no negative density */
            ++negative;
        }
        map->values[i] = value;
        if (value > map->maximum)
            map->maximum = value;
        sum += value;
        sum2 += value * value;
    }
    sum /= (double)total;
    sum2 = sum2 / (double)total - sum * sum;
    map->rms = sum2 > 0.0 ? sqrt(sum2) : 0.0;
    map->origin = map->values[0];
    *negative_fraction = (double)negative / (double)total;
    free(data);
    return 1;
}

/*
 * New phases (P1 frame) from a modified density: the inverse of the
 * synthesis in sr_density, F(h) ~ sum_x rho(x) exp(+2 pi i h.x).
 * Reflections whose F vanishes keep their phase.  Returns 0 when out of
 * memory.
 */
static int sr_back_transform(const SrData *d, const PattersonMap *map,
                             int extend, double *phase_p1)
{
    size_t total = map->grid[0] * map->grid[1] * map->grid[2];
    Complex *data = (Complex *)calloc(total, sizeof(Complex));
    size_t i;

    if (data == NULL)
        return 0;
    for (i = 0; i < total; ++i)
        data[i].re = map->values[i];
    if (!fft_3d(data, map->grid, +1)) {
        free(data);
        return 0;
    }
    for (i = 0; i < d->count; ++i) {
        const int *h = &d->hkl[3 * i];
        size_t idx[3];
        const Complex *f;
        int a;

        /* phased reflections, and with `extend` every one with an
           amplitude (the unphased, weak ones too) */
        if (!d->known[i] && !(extend && d->amplitude[i] > 0.0))
            continue;
        for (a = 0; a < 3; ++a) {
            long n = (long)map->grid[a];
            idx[a] = (size_t)(((h[a] % n) + n) % n);
        }
        f = &data[idx[0] + map->grid[0] * (idx[1] + map->grid[1] * idx[2])];
        if (f->re != 0.0 || f->im != 0.0)
            phase_p1[i] = atan2(f->im, f->re);
    }
    free(data);
    return 1;
}

SolutionStatus symmetry_recover(const StructureData *structure,
                                const int *hkl, const double *amplitude,
                                const double *phase,
                                const unsigned char *known, size_t count,
                                const SymmetryRecoveryOptions *options,
                                SymmetryRecoveryResult *result,
                                char *message, size_t message_capacity)
{
    SymmetryRecoveryOptions defaults;
    SrData d;
    SymmetryOperation *ops = NULL;
    const char **symm = NULL;
    size_t grid[3];
    double g_star[3][3];
    double volume;
    double d_min = 0.0;
    double t_plus[3];
    double t_minus[3];
    double score_plus;
    double score_minus;
    int sign;
    size_t i;
    size_t o;
    size_t n_group;
    int has_identity = 0;
    PattersonMap map;
    PattersonPeak *candidates = NULL;
    double *work = NULL;   /* P1 phases of the current density cycle */
    double *next = NULL;   /* P1 phases from the modified density */
    unsigned char *active = NULL; /* reflections phased in the cycles */
    double d_min_all = 0.0;       /* resolution of all reflections */
    size_t n_candidates;
    size_t target;
    size_t cell_target = 1;
    char text[256];

    memset(&d, 0, sizeof(d));
    memset(&map, 0, sizeof(map));
    if (structure == NULL || hkl == NULL || amplitude == NULL ||
        phase == NULL || known == NULL || result == NULL || count == 0) {
        set_message(message, message_capacity,
                    "Symmetry recovery needs reflections with phases.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(result, 0, sizeof(*result));
    if (options == NULL) {
        symmetry_recovery_options_init(&defaults);
        options = &defaults;
    }
    if (!structure->cell.has_cell ||
        !reciprocal_metric(&structure->cell, g_star, &volume)) {
        set_message(message, message_capacity,
                    "Symmetry recovery needs a valid unit cell.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }

    /* the symmetry operations */
    d.n_ops = structure->symmetry_operation_count;
    ops = (SymmetryOperation *)calloc(d.n_ops + 1, sizeof(*ops));
    symm = (const char **)calloc(d.n_ops + 1, sizeof(*symm));
    result->operation_score = (double *)calloc(d.n_ops + 1, sizeof(double));
    result->phases = (double *)calloc(count, sizeof(double));
    result->weights = (double *)calloc(count, sizeof(double));
    if (ops == NULL || symm == NULL || result->operation_score == NULL ||
        result->phases == NULL || result->weights == NULL ||
        !hkl_index_init(&d.index, count))
        goto out_of_memory;
    for (o = 0; o < d.n_ops; ++o) {
        if (!parse_symop(structure->symmetry_operations[o],
                         &ops[o].rotation, ops[o].translation)) {
            snprintf(text, sizeof(text),
                     "Cannot parse symmetry operation '%s'.",
                     structure->symmetry_operations[o]);
            set_message(message, message_capacity, text);
            goto fail;
        }
        has_identity |= is_identity(&ops[o]);
    }
    result->operation_count = d.n_ops;
    n_group = d.n_ops + (has_identity ? 0 : 1);
    d.ops = ops;
    d.hkl = hkl;
    d.amplitude = amplitude;
    d.phase = phase;
    d.known = known;
    d.count = count;
    for (i = 0; i < count; ++i) {
        uint32_t key;
        double s2;

        if (!hkl_pack(hkl[3 * i], hkl[3 * i + 1], hkl[3 * i + 2], &key)) {
            set_message(message, message_capacity,
                        "Miller indices beyond +-511 are not supported.");
            goto fail;
        }
        hkl_index_put(&d.index, key, i);
        s2 = reflection_s2(g_star, hkl[3 * i], hkl[3 * i + 1],
                           hkl[3 * i + 2]);
        if (known[i] && s2 > 0.0 && (d_min == 0.0 || 1.0 / sqrt(s2) < d_min))
            d_min = 1.0 / sqrt(s2);
        if (amplitude[i] > 0.0 && s2 > 0.0 &&
            (d_min_all == 0.0 || 1.0 / sqrt(s2) < d_min_all))
            d_min_all = 1.0 / sqrt(s2);
        if (known[i])
            ++result->phased_start;
    }
    result->phased_end = result->phased_start;

    /* origin and hand */
    sr_grid(&d, &structure->cell, d_min, 1, grid);
    if (sr_origin_search(&d, +1, grid, t_plus) < 0.0 ||
        sr_origin_search(&d, -1, grid, t_minus) < 0.0)
        goto out_of_memory;
    sr_refine_origin(&d, +1, grid, t_plus);
    sr_refine_origin(&d, -1, grid, t_minus);
    score_plus = sr_score(&d, +1, t_plus, NULL);
    score_minus = sr_score(&d, -1, t_minus, NULL);
    sign = score_minus > score_plus + 1e-9 ? -1 : 1;
    result->inverted = sign < 0;
    memcpy(result->origin, sign > 0 ? t_plus : t_minus, sizeof(result->origin));
    result->score =
        sr_score(&d, sign, result->origin, result->operation_score);
    if (options->steps != NULL) {
        size_t size = 256 + 80 * (d.n_ops + 1);
        char *extra = (char *)malloc(size);

        if (extra != NULL) {
            size_t used = (size_t)snprintf(
                extra, size,
                "{\"origin_shift\": [%.6g, %.6g, %.6g], \"inverted\": %s, "
                "\"consistency\": %.6g, \"operations\": [",
                result->origin[0], result->origin[1], result->origin[2],
                result->inverted ? "true" : "false", result->score);

            for (o = 0; o < d.n_ops && used < size; ++o)
                used += (size_t)snprintf(
                    extra + used, size - used, "%s{\"op\": \"%s\", \"score\": %.6g}",
                    o ? ", " : "", structure->symmetry_operations[o],
                    result->operation_score[o]);
            if (used < size)
                snprintf(extra + used, size - used, "]}");
            step_info(options->steps, "symmetry",
                      "Space-group symmetry recovered",
                      "The P1 phases are tested against every symmetry "
                      "operation: the origin shift t (and hand) that makes "
                      "phi(h) = phi(hR) + 2 pi h.s hold best is found with "
                      "one FFT. Score 1 = the operation is obeyed. Maps "
                      "before this step are in the P1 frame; positions "
                      "after it are x' = sign x + t.",
                      extra);
            free(extra);
        }
    }

    /* ---- density modification, in the P1 frame of the solution ----
     * Cycle 0: the phases are averaged over the symmetry equivalents, the
     * density of this model is computed and negative density set to 0.
     * With options->density_cycles > 0 the modified density is transformed
     * back to new phases (observed amplitudes kept) and the cycle repeats,
     * until the mean phase change falls below options->convergence.  With
     * options->extend_phases the back-transform also phases every
     * unphased reflection that has an amplitude (the weak ones), which
     * then take part in the averaging and the density.  The phased set is
     * tracked in `active`; the origin search above used `known` only. */
    sr_grid(&d, &structure->cell, d_min_all, 0, grid);
    work = (double *)malloc(count * sizeof(double));
    next = (double *)malloc(count * sizeof(double));
    active = (unsigned char *)malloc(count);
    if (work == NULL || next == NULL || active == NULL)
        goto out_of_memory;
    memcpy(work, phase, count * sizeof(double));
    memcpy(next, phase, count * sizeof(double));
    memcpy(active, known, count);
    d.known = active;
    {
        size_t cycles = options->density_cycles;
        double limit = options->convergence > 0.0 ? options->convergence : 1.0;
        size_t cycle;

        for (cycle = 0;; ++cycle) {
            double change = 0.0;
            double norm = 0.0;
            size_t added = 0;

            sr_average_phases(&d, sign, result->origin, work, result->phases,
                              result->weights);
            if (!sr_density(&d, sign, result->origin, result->phases,
                            result->weights, &structure->cell, volume,
                            d_min_all, grid, &map,
                            &result->negative_fraction))
                goto out_of_memory;
            if (options->steps != NULL) {
                char name[48];
                char title[96];
                char extra[200];
                size_t phased = 0;

                for (i = 0; i < count; ++i)
                    phased += d.known[i] != 0;
                snprintf(name, sizeof(name), "density_cycle_%lu",
                         (unsigned long)cycle);
                snprintf(title, sizeof(title),
                         cycle == 0 ? "Density with symmetry-averaged phases"
                                    : "Density modification, cycle %lu",
                         (unsigned long)cycle);
                snprintf(extra, sizeof(extra),
                         "{\"cycle\": %lu, \"negative_fraction\": %.6g, "
                         "\"phased_reflections\": %lu, \"origin_shift\": "
                         "[%.6g, %.6g, %.6g], \"inverted\": %s}",
                         (unsigned long)cycle, result->negative_fraction,
                         (unsigned long)phased, result->origin[0],
                         result->origin[1], result->origin[2],
                         sign < 0 ? "true" : "false");
                step_map(options->steps, name, title,
                         cycle == 0
                             ? "The phases are averaged over the symmetry-"
                               "equivalent reflections and the density is "
                               "computed; negative density, which cannot "
                               "exist, is set to 0."
                             : "The modified density is transformed back to "
                               "new phases (the weak reflections get phases "
                               "too), they are averaged over the symmetry "
                               "again and the density is recomputed with "
                               "negative values set to 0.",
                         "P1 solution", &map, NULL, 0, extra);
            }
            if (cycle >= cycles)
                break;

            /* new phases from the modified density */
            if (!sr_back_transform(&d, &map, options->extend_phases, next))
                goto out_of_memory;
            for (i = 0; i < count; ++i) {
                double delta;

                if (!active[i]) {
                    /* a weak reflection phased for the first time */
                    if (options->extend_phases && amplitude[i] > 0.0) {
                        active[i] = 1;
                        ++added;
                    }
                    continue;
                }
                delta = next[i] - work[i];
                delta -= SR_TWO_PI * floor(delta / SR_TWO_PI + 0.5);
                change += amplitude[i] * fabs(delta);
                norm += amplitude[i];
            }
            change = norm > 0.0 ? change / norm * 180.0 / 3.14159265358979 : 0.0;
            memcpy(work, next, count * sizeof(double));
            result->density_cycles = cycle + 1;
            result->phase_change = change;
            result->phased_end += added;
            if (options->verbose)
                printf("  Density cycle %3lu    : mean phase change %6.2f deg, "
                       "%.1f %% of the map negative, %lu reflections "
                       "phased%s\n",
                       (unsigned long)(cycle + 1), change,
                       100.0 * result->negative_fraction,
                       (unsigned long)result->phased_end,
                       added != 0 ? " (weak ones added)" : "");
            if (added != 0)
                cycles = cycles > cycle + 1 ? cycles : cycle + 2;
            patterson_map_free(&map);
            if (change < limit)
                cycles = cycle + 1; /* converged: one last density */
        }
    }
    d.known = known;
    free(work);
    free(next);
    free(active);
    active = NULL;
    work = NULL;
    next = NULL;

    /* ---- peaks of the modified density, valued by the density integrated
     * within a sphere; then the origin shift and the asymmetric unit ---- */
    {
        double atoms = options->atom_count > 0.0 ? options->atom_count
                                                 : volume / 18.0;
        double separation =
            options->peak_separation > 0.0 ? options->peak_separation : 0.5;
        double radius =
            options->sphere_radius > 0.0 ? options->sphere_radius : 0.7;

        /* atoms to find in the cell; peaks are taken until the copies they
           make in the cell (fewer for atoms on symmetry elements) add up to
           this.  `target` (for the report) is the general-position count. */
        cell_target = (size_t)floor(atoms + 0.5);
        if (cell_target < 1)
            cell_target = 1;
        target = (size_t)floor(atoms / (double)n_group + 0.5);
        if (target < 1)
            target = 1;
        n_candidates = 3 * cell_target + 20;
        if (n_candidates > 5000)
            n_candidates = 5000;
        candidates = (PattersonPeak *)malloc(n_candidates * sizeof(*candidates));
        result->peaks =
            (PattersonPeak *)malloc(n_candidates * sizeof(PattersonPeak));
        if (candidates == NULL || result->peaks == NULL)
            goto out_of_memory;
        n_candidates = find_map_peaks(&map, candidates, n_candidates, 0,
                                      map.maximum, 0.0);
        for (i = 0; i < n_candidates; ++i) {
            double centre[3];
            double shifted[3];
            int a;

            centre[0] = candidates[i].u;
            centre[1] = candidates[i].v;
            centre[2] = candidates[i].w;
            /* Q-peak value: integral of the density in the sphere (P1) */
            candidates[i].relative =
                sphere_integral(&map, g_star, centre, radius);
            /* origin shift and hand: x' = sign x + t */
            for (a = 0; a < 3; ++a)
                shifted[a] = wrap_unit(sign * centre[a] + result->origin[a]);
            candidates[i].u = shifted[0];
            candidates[i].v = shifted[1];
            candidates[i].w = shifted[2];
            candidates[i].length = vector_length(
                &structure->cell, shifted[0] - floor(shifted[0] + 0.5),
                shifted[1] - floor(shifted[1] + 0.5),
                shifted[2] - floor(shifted[2] + 0.5));
        }
        /*
         * Selection by peak height (find_map_peaks returns the candidates
         * highest first).  The integrals are not used here: a ripple next
         * to a heavy atom has a large integral (its sphere overlaps the
         * heavy atom) and would be chosen before real light atoms.  A
         * candidate is skipped when it lies within min_distance of a higher
         * peak already chosen (symmetry copies included; closer than
         * peak_separation it is the same peak), or 0.3 A..min_distance from
         * its own symmetry copy (only an atom on the symmetry element can
         * be that close to its image).
         */
        {
            double exclusion = options->min_distance > separation
                                   ? options->min_distance
                                   : separation;

            size_t cell_count = 0; /* copies in the cell of the peaks taken */

            for (i = 0; i < n_candidates && cell_count < cell_target; ++i) {
                double q[3];
                double images[SR_MAX_ORBIT][3];
                size_t n_images = 1;
                size_t p;
                int skip = 0;

                q[0] = candidates[i].u;
                q[1] = candidates[i].v;
                q[2] = candidates[i].w;
                memcpy(images[0], q, sizeof(q));
                for (o = 0; o < d.n_ops && !skip; ++o) {
                    double image[3];
                    double r;
                    size_t m;
                    int known_image = 0;

                    if (is_identity(&ops[o]))
                        continue;
                    sr_apply_operation(&ops[o], q, image);
                    r = fractional_distance(&structure->cell, q, image);
                    if (r > 0.3 && r < exclusion)
                        skip = 1; /* too close to its own image */
                    /* distinct copies in the cell (site multiplicity) */
                    for (m = 0; m < n_images && !known_image; ++m)
                        known_image = fractional_distance(&structure->cell,
                                                          image,
                                                          images[m]) < 0.3;
                    if (!known_image && n_images < SR_MAX_ORBIT)
                        memcpy(images[n_images++], image, sizeof(image));
                }
                for (p = 0; p < result->peak_count && !skip; ++p) {
                    double accepted[3];

                    accepted[0] = result->peaks[p].u;
                    accepted[1] = result->peaks[p].v;
                    accepted[2] = result->peaks[p].w;
                    if (fractional_distance(&structure->cell, q, accepted) <
                        exclusion)
                        skip = 1;
                    for (o = 0; o < d.n_ops && !skip; ++o) {
                        double image[3];

                        sr_apply_operation(&ops[o], q, image);
                        if (fractional_distance(&structure->cell, image,
                                                accepted) < exclusion)
                            skip = 1;
                    }
                }
                if (!skip) {
                    result->peaks[result->peak_count++] = candidates[i];
                    cell_count += n_images;
                }
            }
            result->cell_atoms = cell_count;
        }
        /* listed by integrated density (the Q-peak value), largest first */
        qsort(result->peaks, result->peak_count, sizeof(*result->peaks),
              compare_peak_integrals);
        if (options->steps != NULL) {
            char extra[160];

            snprintf(extra, sizeof(extra),
                     "{\"sphere_radius\": %.6g, \"atoms_in_cell\": %lu, "
                     "\"min_distance\": %.6g}",
                     radius, (unsigned long)result->cell_atoms,
                     options->min_distance > 0.0 ? options->min_distance
                                                 : 1.1);
            step_peaks(options->steps, "asu_peaks",
                       "Peaks in the asymmetric unit",
                       "The peaks of the final density are moved to the "
                       "space-group origin and taken by height until their "
                       "copies fill the cell; symmetry copies and peaks too "
                       "close to a higher one are skipped. Value = density "
                       "integrated in a sphere around the peak.",
                       "space group", result->peaks, result->peak_count,
                       NULL, extra);
        }
        free(candidates);
        candidates = NULL;
    }
    patterson_map_free(&map);

    /* SHELX symmetry and the .res */
    result->symm_count = shelx_symmetry(
        ops, (const char *const *)structure->symmetry_operations, d.n_ops,
        &result->latt, symm);
    if (options->res_path != NULL) {
        char remark[160];
        char remark_peaks[160];
        const char *remarks[5];

        snprintf(remark, sizeof(remark),
                 "Origin shift %.4f %.4f %.4f, %s hand; symmetry consistency "
                 "%.3f.",
                 result->origin[0], result->origin[1], result->origin[2],
                 result->inverted ? "inverted" : "original", result->score);
        snprintf(remark_peaks, sizeof(remark_peaks),
                 "Q-peak values: density integrated within %.2f A "
                 "(phases symmetry-averaged, negative density set to 0).",
                 options->sphere_radius > 0.0 ? options->sphere_radius : 0.7);
        remarks[0] = "Written by JardIN (symmetry recovered from P1 phases)";
        remarks[1] = remark;
        remarks[2] = "Peaks of the modified density in the asymmetric unit.";
        remarks[3] = remark_peaks;
        remarks[4] = NULL;
        if (write_peaks_res(options->res_path, &structure->cell, structure,
                            result->peaks, result->peak_count, result->latt,
                            symm, result->symm_count,
                            options->title != NULL
                                ? options->title
                                : "Solution in the space group",
                            remarks) != SOLUTION_STATUS_OK) {
            snprintf(text, sizeof(text), "Cannot write '%s'.",
                     options->res_path);
            set_message(message, message_capacity, text);
            goto fail;
        }
    }

    if (options->verbose) {
        printf("Symmetry recovery\n");
        printf("  Operations            : %lu (LATT %d, %lu SYMM)\n",
               (unsigned long)d.n_ops, result->latt,
               (unsigned long)result->symm_count);
        printf("  Hand                  : %s (consistency %.3f original, "
               "%.3f inverted)\n",
               result->inverted ? "inverted" : "original", score_plus,
               score_minus);
        printf("  Origin shift          : %.4f %.4f %.4f\n", result->origin[0],
               result->origin[1], result->origin[2]);
        printf("  Symmetry consistency  : %.3f (1 = perfect, ~0 = random)\n",
               result->score);
        for (o = 0; o < d.n_ops; ++o)
            printf("    %-28s %6.3f%s\n", structure->symmetry_operations[o],
                   result->operation_score[o],
                   is_identity(&ops[o]) ? "  (identity)"
                   : result->operation_score[o] < 0.5 ? "  <- not obeyed"
                                                      : "");
        printf("  Density modification  : phases averaged over the symmetry "
               "equivalents; %.1f %% of the map negative, set to 0\n",
               100.0 * result->negative_fraction);
        if (options->density_cycles != 0)
            printf("  Density cycles        : %lu of %lu run, last mean phase "
                   "change %.2f deg%s\n",
                   (unsigned long)result->density_cycles,
                   (unsigned long)options->density_cycles,
                   result->phase_change,
                   result->phase_change <
                           (options->convergence > 0.0 ? options->convergence
                                                       : 1.0)
                       ? " (converged)"
                       : "");
        printf("  Asymmetric unit       : %lu peaks = %lu atoms in the cell "
               "(of %lu; %lu peaks if all were on general positions), "
               "valued by the density within %.2f A\n",
               (unsigned long)result->peak_count,
               (unsigned long)result->cell_atoms, (unsigned long)cell_target,
               (unsigned long)target,
               options->sphere_radius > 0.0 ? options->sphere_radius : 0.7);
        if (result->peak_count != 0)
            printf("    strongest %.3f, weakest %.3f (integrated density)\n",
                   result->peaks[0].relative,
                   result->peaks[result->peak_count - 1].relative);
        if (options->res_path != NULL)
            printf("  Written               : %s\n", options->res_path);
        fflush(stdout);
    }

    snprintf(text, sizeof(text),
             "Symmetry recovered: origin %.4f %.4f %.4f (%s hand), "
             "consistency %.3f, %lu peaks in the asymmetric unit.",
             result->origin[0], result->origin[1], result->origin[2],
             result->inverted ? "inverted" : "original", result->score,
             (unsigned long)result->peak_count);
    set_message(message, message_capacity, text);
    free(ops);
    free((void *)symm);
    hkl_index_free(&d.index);
    return SOLUTION_STATUS_OK;

out_of_memory:
    set_message(message, message_capacity,
                "Out of memory during symmetry recovery.");
    free(ops);
    free((void *)symm);
    free(candidates);
    free(work);
    free(next);
    free(active);
    patterson_map_free(&map);
    hkl_index_free(&d.index);
    symmetry_recovery_result_free(result);
    return SOLUTION_STATUS_OUT_OF_MEMORY;

fail:
    free(ops);
    free((void *)symm);
    free(candidates);
    free(work);
    free(next);
    free(active);
    patterson_map_free(&map);
    hkl_index_free(&d.index);
    symmetry_recovery_result_free(result);
    return SOLUTION_STATUS_INVALID_ARGUMENT;
}
