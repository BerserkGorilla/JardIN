/*
 * Charge flipping: the charge-flipping algorithm (CFA) of Oszlanyi & Suto
 * (2004), as reviewed by Palatinus (2013), Acta Cryst. B69, 1-16, section 3.
 *
 * Iteration scheme (Palatinus eq. 13), rho(n+1) = P_M R_D rho(n):
 *
 *   1. tau     = R_D rho: the charge-flipping operation (eq. 25)
 *                  tau_i =  rho_i   if rho_i >= delta
 *                  tau_i = -rho_i   if rho_i <  delta
 *   2. G       = Fourier transform of tau;
 *   3. P_M: the magnitude projection of the original CFA (eq. 6)
 *                  F_new(h) = |Fo(h)| G(h) / |G(h)|   h observed
 *                  F_new(0) = G(0)                    (left unconstrained)
 *                  F_new(h) = 0                       otherwise
 *   4. rho     = inverse transform of F_new.
 *
 * delta, the single free parameter, is chosen either
 *   - static (Oszlanyi & Suto 2008, eq. 26): delta = k sigma(rho), with
 *     sigma(rho) the standard deviation of a density that obeys the
 *     magnitude constraint.  By Parseval that is fixed by the observed
 *     amplitudes alone, sigma^2 = sum_{h != 0} |Fo(h)|^2, so delta is the
 *     same in every cycle (k between 0.9 and 1.3 is usually best);
 *   - dynamic (Wu, Spence et al. 2004): delta is set anew in every cycle so
 *     that a constant fraction of the grid points is flipped.
 *
 * The amplitudes are meant to be normalized (E values: much sharper maps
 * and far fewer cycles than |F|, section 3).  The figure of merit is the
 * R value between |Fo| and |G| (the transform of the flipped density,
 * scaled by least squares): it drops abruptly when the iteration finds the
 * structure and then stays low, which is how convergence is detected.
 */
#include "jardin.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CF_PI 3.14159265358979323846
#define CF_NONE ((size_t)-1)
#define CF_MAX_GRID 256 /* per axis */

void charge_flipping_options_init(ChargeFlippingOptions *options)
{
    if (options == NULL)
        return;
    memset(options, 0, sizeof(*options));
    options->cycles = 500;
    options->algorithm = CF_ALGORITHM_CFA;
    options->delta_mode = CF_DELTA_STATIC;
    options->k_delta = 1.1;
    options->flip_fraction = 0.85;
    options->keep_f000 = 1;
    options->convergence_window = 10;
    options->convergence_drop = 0.05;
    options->min_cycles = 10;
    options->extra_cycles = 30;
    options->free_lunch = 0;
    options->free_lunch_d = 0.0;
    options->free_lunch_factor = 1.25;
    options->free_lunch_weight = 0.5;
    options->seed = 1;
    parameters_apply(&PARAMS_CHARGE_FLIPPING, options);
}

const char *charge_flipping_delta_name(int mode)
{
    return mode == CF_DELTA_DYNAMIC ? "dynamic" : "static";
}

const char *charge_flipping_algorithm_name(int algorithm)
{
    return algorithm == CF_ALGORITHM_AAR ? "AAR" : "CFA";
}

/* splitmix64 */
static uint64_t cf_next(uint64_t *state)
{
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);

    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

typedef struct {
    size_t grid[3];
    size_t total;      /* grid points */
    size_t half_total; /* (n0/2 + 1) n1 n2: the half spectrum */
    size_t *at;        /* per reflection: half-spectrum position of h,
                          CF_NONE when h is in the other half */
    size_t *mate;      /* the same for -h */
    Complex *half;     /* half spectrum */
    double *density;   /* total */
    double *sorted;    /* total: scratch for the dynamic delta */
    double *low;       /* total, AAR only: rho where rho < delta, else 0 */
    double *amp;       /* per reflection: coefficient amplitude */
    double *phase;     /* per reflection: coefficient phase */
    double *g;         /* per reflection: |G| */
    double *phig;      /* per reflection: phase of G */
    double volume;
    FftWorkspace fft;
} CfWork;

static void cf_free(CfWork *w)
{
    free(w->at);
    free(w->mate);
    free(w->half);
    free(w->density);
    free(w->sorted);
    free(w->low);
    free(w->amp);
    free(w->phase);
    free(w->g);
    free(w->phig);
    fft_workspace_free(&w->fft);
    memset(w, 0, sizeof(*w));
}

/* Position of h in the half spectrum (k0 <= n0/2), or CF_NONE. */
static size_t cf_position(const size_t grid[3], int h, int k, int l)
{
    long n0 = (long)grid[0], n1 = (long)grid[1], n2 = (long)grid[2];
    size_t a = (size_t)(((h % n0) + n0) % n0);
    size_t b = (size_t)(((k % n1) + n1) % n1);
    size_t c = (size_t)(((l % n2) + n2) % n2);
    size_t h0 = grid[0] / 2 + 1;

    if (a >= h0)
        return CF_NONE;
    return a + h0 * (b + grid[1] * c);
}

/* density = F(000) + sum over h and -h of amp exp(i phase) exp(-2 pi i
   h.x), all points unnormalized (the transform below is its inverse up to
   the factor total). */
static int cf_synthesis(CfWork *w, size_t count, Complex f000)
{
    size_t i;

    memset(w->half, 0, w->half_total * sizeof(*w->half));
    w->half[0] = f000;
    for (i = 0; i < count; ++i) {
        double re, im;

        if (w->amp[i] == 0.0)
            continue;
        re = w->amp[i] * cos(w->phase[i]);
        im = w->amp[i] * sin(w->phase[i]);
        if (w->at[i] != CF_NONE) {
            w->half[w->at[i]].re += re;
            w->half[w->at[i]].im += im;
        }
        if (w->mate[i] != CF_NONE && w->mate[i] != w->at[i]) {
            w->half[w->mate[i]].re += re;
            w->half[w->mate[i]].im -= im;
        }
    }
    return fft_3d_c2r_ws(w->half, w->density, w->grid, -1, &w->fft);
}

/* G(h) = (1/total) sum_x tau(x) exp(2 pi i h.x) of the (flipped) density:
   |G| and its phase per reflection, and G(000).  Returns 0 on failure. */
static int cf_transform(CfWork *w, size_t count, Complex *f000)
{
    double inv = 1.0 / (double)w->total;
    size_t i;

    if (!fft_3d_r2c_ws(w->density, w->half, w->grid, 1, &w->fft))
        return 0;
    f000->re = w->half[0].re * inv;
    f000->im = 0.0; /* real density: G(000) is real */
    for (i = 0; i < count; ++i) {
        Complex f;

        if (w->at[i] != CF_NONE) {
            f = w->half[w->at[i]];
        } else { /* F(h) = conj F(-h) */
            f = w->half[w->mate[i]];
            f.im = -f.im;
        }
        f.re *= inv;
        f.im *= inv;
        w->g[i] = sqrt(f.re * f.re + f.im * f.im);
        w->phig[i] = atan2(f.im, f.re);
    }
    return 1;
}

/* R = sum | |Fo| - s|G| | / sum |Fo| (s by least squares) and the
   correlation coefficient of |Fo| with |G|. */
static void cf_agreement(const CfWork *w, const double *fo, size_t count,
                         double *r, double *cc)
{
    double sxy = 0.0, syy = 0.0, sx = 0.0, scale, diff = 0.0;
    double mx = 0.0, my = 0.0, cxx = 0.0, cyy = 0.0, cxy = 0.0;
    size_t i;

    for (i = 0; i < count; ++i) {
        sxy += fo[i] * w->g[i];
        syy += w->g[i] * w->g[i];
        sx += fo[i];
        mx += fo[i];
        my += w->g[i];
    }
    scale = syy > 0.0 ? sxy / syy : 0.0;
    for (i = 0; i < count; ++i)
        diff += fabs(fo[i] - scale * w->g[i]);
    *r = sx > 0.0 ? diff / sx : 1.0;
    mx /= (double)count;
    my /= (double)count;
    for (i = 0; i < count; ++i) {
        double dx = fo[i] - mx, dy = w->g[i] - my;

        cxx += dx * dx;
        cyy += dy * dy;
        cxy += dx * dy;
    }
    *cc = cxx > 0.0 && cyy > 0.0 ? cxy / sqrt(cxx * cyy) : 0.0;
}

/* k-th smallest of a[0..n) (a is reordered), Hoare's selection. */
static double cf_select(double *a, long n, long k)
{
    long lo = 0, hi = n - 1;

    while (hi > lo) {
        double pivot = a[lo + (hi - lo) / 2];
        long i = lo, j = hi;

        while (i <= j) {
            while (a[i] < pivot)
                ++i;
            while (a[j] > pivot)
                --j;
            if (i <= j) {
                double t = a[i];

                a[i] = a[j];
                a[j] = t;
                ++i;
                --j;
            }
        }
        if (k <= j)
            hi = j;
        else if (k >= i)
            lo = i;
        else
            break; /* a[j+1 .. i-1] all equal the pivot */
    }
    return a[k];
}

/* delta of the dynamic mode: the value below which `fraction` of the grid
   points lie. */
static double cf_dynamic_delta(CfWork *w, double fraction)
{
    long n = (long)w->total;
    long k = (long)floor(fraction * (double)n);

    if (k >= n)
        k = n - 1;
    memcpy(w->sorted, w->density, w->total * sizeof(double));
    return cf_select(w->sorted, n, k);
}

/* The charge-flipping operation R_D (eq. 25); returns the points flipped.
   With w->low (AAR) the density before the flip is kept there for the
   flipped points (0 elsewhere). */
static size_t cf_flip(CfWork *w, double delta)
{
    size_t flipped = 0;
    size_t i;

    for (i = 0; i < w->total; ++i)
        if (w->density[i] < delta) {
            if (w->low != NULL)
                w->low[i] = w->density[i];
            w->density[i] = -w->density[i];
            ++flipped;
        } else if (w->low != NULL) {
            w->low[i] = 0.0;
        }
    return flipped;
}

static void cf_map(const CfWork *w, const UnitCell *cell, PattersonMap *map)
{
    double sum = 0.0, sum2 = 0.0;
    size_t i;

    memset(map, 0, sizeof(*map));
    memcpy(map->grid, w->grid, sizeof(map->grid));
    map->values = w->density;
    map->cell = *cell;
    map->volume = w->volume;
    map->minimum = map->maximum = w->density[0];
    for (i = 0; i < w->total; ++i) {
        double v = w->density[i];

        if (v < map->minimum)
            map->minimum = v;
        if (v > map->maximum)
            map->maximum = v;
        sum += v;
        sum2 += v * v;
    }
    sum /= (double)w->total;
    sum2 = sum2 / (double)w->total - sum * sum;
    map->rms = sum2 > 0.0 ? sqrt(sum2) : 0.0;
    map->origin = w->density[0];
}

static void cf_record_map(CfWork *w, const UnitCell *cell,
                          const ChargeFlippingOptions *o, const char *what,
                          const char *title, const char *text,
                          const char *extra)
{
    PattersonMap map;
    PattersonPeak peaks[40];
    size_t n_peaks;
    char name[96];
    char full_title[200];

    if (o->steps == NULL)
        return;
    cf_map(w, cell, &map);
    n_peaks = find_map_peaks(&map, peaks, 40, 0, map.maximum, 0.0);
    snprintf(name, sizeof(name), "cf_%s_%s",
             o->step_key != NULL ? o->step_key : "trial", what);
    snprintf(full_title, sizeof(full_title), "%s%s%s%s", title,
             o->step_label != NULL ? " (" : "",
             o->step_label != NULL ? o->step_label : "",
             o->step_label != NULL ? ")" : "");
    step_map(o->steps, name, full_title, text, "P1 solution", &map, peaks,
             n_peaks, extra);
}

/* The history of the run (R, CC, delta, fraction flipped per cycle). */
static void cf_record_history(const ChargeFlippingOptions *o,
                              const ChargeFlippingOutcome *out,
                              const double *r_hist, const double *cc_hist,
                              const double *delta_hist,
                              const double *flip_hist, size_t n,
                              double sigma)
{
    size_t size = 512 + 64 * n;
    size_t used;
    size_t i;
    int series;
    char *extra;
    char name[96];
    char title[200];
    static const char *const keys[4] = {"r", "cc", "delta", "flipped"};

    if (o->steps == NULL || n == 0)
        return;
    extra = (char *)malloc(size);
    if (extra == NULL)
        return;
    used = (size_t)snprintf(
        extra, size,
        "{\"algorithm\": \"%s\", \"delta_mode\": \"%s\", \"k_delta\": %.6g, "
        "\"flip_fraction\": "
        "%.6g, \"sigma\": %.6g, \"cycles_run\": %lu, \"converged\": %s, "
        "\"converged_cycle\": %lu, \"r\": %.6g, \"cc\": %.6g, "
        "\"keep_f000\": %s",
        charge_flipping_algorithm_name(o->algorithm),
        charge_flipping_delta_name(o->delta_mode), o->k_delta,
        o->flip_fraction, sigma, (unsigned long)out->cycles_run,
        out->converged ? "true" : "false",
        (unsigned long)out->converged_cycle, out->r, out->cc,
        o->keep_f000 ? "true" : "false");
    for (series = 0; series < 4 && used < size; ++series) {
        const double *v = series == 0   ? r_hist
                          : series == 1 ? cc_hist
                          : series == 2 ? delta_hist
                                        : flip_hist;

        used += (size_t)snprintf(extra + used, size - used,
                                 ", \"%s_history\": [", keys[series]);
        for (i = 0; i < n && used < size; ++i)
            used += (size_t)snprintf(extra + used, size - used, "%s%.5g",
                                     i ? ", " : "", v[i]);
        if (used < size)
            used += (size_t)snprintf(extra + used, size - used, "]");
    }
    if (used < size)
        snprintf(extra + used, size - used, "}");
    snprintf(name, sizeof(name), "cf_%s_history",
             o->step_key != NULL ? o->step_key : "trial");
    snprintf(title, sizeof(title), "Charge flipping: R value by cycle%s%s%s",
             o->step_label != NULL ? " (" : "",
             o->step_label != NULL ? o->step_label : "",
             o->step_label != NULL ? ")" : "");
    step_info(o->steps, name, title,
              "R value between the observed amplitudes and those of the "
              "flipped density, cycle by cycle. While the iteration searches "
              "it stays on a high plateau; when the structure is found it "
              "drops abruptly and stays low (convergence). delta is the "
              "flipping threshold (fixed for static delta, chosen anew "
              "each cycle for dynamic delta) and 'flipped' the fraction of "
              "grid points below it.",
              extra);
    free(extra);
}

void charge_flipping_grid(const UnitCell *cell, const int *hkl, size_t count,
                          size_t grid[3])
{
    double g_star[3][3];
    double volume;
    double s2_max = 0.0;
    double lengths[3];
    int max_index[3] = {0, 0, 0};
    size_t i;
    int a;

    reciprocal_metric(cell, g_star, &volume);
    for (i = 0; i < count; ++i) {
        double s2 = reflection_s2(g_star, hkl[3 * i], hkl[3 * i + 1],
                                  hkl[3 * i + 2]);

        if (s2 > s2_max)
            s2_max = s2;
        for (a = 0; a < 3; ++a)
            if (abs(hkl[3 * i + a]) > max_index[a])
                max_index[a] = abs(hkl[3 * i + a]);
    }
    lengths[0] = cell->a;
    lengths[1] = cell->b;
    lengths[2] = cell->c;
    for (a = 0; a < 3; ++a) {
        /* > 2 |h|max (no aliasing) and a spacing of about d_min / 2.5 */
        size_t needed = 2 * (size_t)max_index[a] + 1;
        size_t sampled = s2_max > 0.0
                             ? (size_t)ceil(2.5 * lengths[a] * sqrt(s2_max))
                             : needed;

        grid[a] = next_fft_size(sampled > needed ? sampled : needed);
        if (grid[a] > CF_MAX_GRID)
            grid[a] = CF_MAX_GRID;
    }
}

/*
 * Convergence.  The R value falls quickly in the first few cycles (the
 * start-up: the starting density only has some of the reflections), then
 * stays on a noisy plateau while the iteration searches, and drops by
 * roughly 8-20 % over some ten cycles when the structure is found.  So:
 * the mean R of the last `window` cycles is compared with the highest
 * such window mean seen since the start-up (`settle` cycles, not part of
 * the reference); converged when it is below (1 - drop) times that.
 * *reference is the running maximum (0 before the first full window).
 */
static int cf_converged(const double *r_hist, size_t n, size_t window,
                        size_t settle, double drop, double *reference)
{
    double now = 0.0;
    size_t i;

    if (window == 0 || n < settle + window)
        return 0;
    for (i = n - window; i < n; ++i)
        now += r_hist[i];
    now /= (double)window;
    if (now > *reference)
        *reference = now;
    return now < (1.0 - drop) * *reference;
}

/*
 * Free lunch plan: the extension reflections (one per Friedel pair, from
 * the data limit out to d_ext = free_lunch_d, or d_min / free_lunch_factor)
 * in *ext (malloc'd, n_ext triples), the grid enlarged for them in
 * grid_out (from grid_in), and the rms amplitude given to them:
 * free_lunch_weight x the rms observed amplitude of the outer shell
 * (s >= 0.85 s_max).  n_ext = 0 when there is no room or the grid would
 * exceed CF_MAX_GRID.  Returns 0 when out of memory.
 */
static int cf_free_lunch_plan(const UnitCell *cell, double g_star[3][3],
                              const int *hkl, const double *amplitude,
                              size_t count, const ChargeFlippingOptions *o,
                              const size_t grid_in[3], size_t grid_out[3],
                              int **ext, size_t *n_ext, double *d_ext,
                              double *target)
{
    double s2_max = 0.0, s2_hi, outer_sum = 0.0;
    size_t outer_n = 0;
    int max_index[3];
    size_t i;

    *ext = NULL;
    *n_ext = 0;
    *target = 0.0;
    memcpy(grid_out, grid_in, 3 * sizeof(size_t));
    for (i = 0; i < count; ++i) {
        double s2 = reflection_s2(g_star, hkl[3 * i], hkl[3 * i + 1],
                                  hkl[3 * i + 2]);
        if (s2 > s2_max)
            s2_max = s2;
    }
    *d_ext = o->free_lunch_d > 0.0
                 ? o->free_lunch_d
                 : (s2_max > 0.0
                        ? 1.0 / (sqrt(s2_max) * (o->free_lunch_factor > 1.0
                                                     ? o->free_lunch_factor
                                                     : 1.25))
                        : 0.0);
    s2_hi = *d_ext > 0.0 ? 1.0 / (*d_ext * *d_ext) : 0.0;
    if (!(s2_max > 0.0 && s2_hi > s2_max))
        return 1;
    *n_ext = free_lunch_reflections(cell, g_star, s2_max, s2_hi, ext,
                                    max_index);
    if (*n_ext == (size_t)-1) {
        *ext = NULL;
        *n_ext = 0;
        return 0;
    }
    if (*n_ext > 0) {
        double lengths[3];
        int a;

        lengths[0] = cell->a;
        lengths[1] = cell->b;
        lengths[2] = cell->c;
        for (a = 0; a < 3; ++a) {
            size_t needed = 2 * (size_t)max_index[a] + 1;
            size_t sampled = (size_t)ceil(2.5 * lengths[a] / *d_ext);
            size_t n = next_fft_size(needed > sampled ? needed : sampled);

            if (n > CF_MAX_GRID)
                n = next_fft_size(needed) <= CF_MAX_GRID ? CF_MAX_GRID : 0;
            if (n == 0) /* too fine */
                break;
            if (n > grid_out[a])
                grid_out[a] = n;
        }
        if (a < 3)
            *n_ext = 0;
    }
    if (*n_ext > 0) {
        for (i = 0; i < count; ++i) {
            double s2 = reflection_s2(g_star, hkl[3 * i], hkl[3 * i + 1],
                                      hkl[3 * i + 2]);
            if (s2 >= 0.7225 * s2_max) { /* s >= 0.85 s_max */
                outer_sum += amplitude[i] * amplitude[i];
                ++outer_n;
            }
        }
        *target = o->free_lunch_weight *
                  (outer_n ? sqrt(outer_sum / (double)outer_n) : 0.0);
        if (!(*target > 0.0))
            *n_ext = 0;
    }
    if (*n_ext == 0) {
        free(*ext);
        *ext = NULL;
        memcpy(grid_out, grid_in, 3 * sizeof(size_t));
    }
    return 1;
}

int charge_flipping_free_lunch(const UnitCell *cell, const int *hkl,
                               const double *amplitude, size_t count,
                               const size_t grid[3],
                               const ChargeFlippingOptions *options,
                               size_t *n_ext, double *d_ext,
                               size_t grid_out[3])
{
    double g_star[3][3], volume, target;
    int *ext = NULL;
    size_t dummy[3];

    *n_ext = 0;
    *d_ext = 0.0;
    if (grid_out == NULL)
        grid_out = dummy;
    memcpy(grid_out, grid, 3 * sizeof(size_t));
    if (options == NULL || !options->free_lunch || cell == NULL ||
        hkl == NULL || amplitude == NULL || count == 0 ||
        !reciprocal_metric(cell, g_star, &volume))
        return 1;
    if (!cf_free_lunch_plan(cell, g_star, hkl, amplitude, count, options,
                            grid, grid_out, &ext, n_ext, d_ext, &target))
        return 0;
    free(ext);
    if (*n_ext == 0)
        *d_ext = 0.0;
    return 1;
}

SolutionStatus charge_flipping_run(const UnitCell *cell, const int *hkl,
                                   const double *amplitude, size_t count,
                                   const size_t grid[3],
                                   const ChargeFlippingOptions *options,
                                   double *phase, unsigned char *known,
                                   ChargeFlippingOutcome *outcome,
                                   char *message, size_t message_capacity)
{
    ChargeFlippingOutcome result;
    ChargeFlippingOptions defaults;
    const ChargeFlippingOptions *o = options;
    CfWork w;
    double g_star[3][3];
    double sigma = 0.0;   /* sigma(rho) of the magnitude constraint */
    double delta = 0.0;
    double r_reference = 0.0; /* highest window mean R since the start-up */
    double *r_hist = NULL, *cc_hist = NULL, *delta_hist = NULL,
           *flip_hist = NULL;
    /* AAR wanders away from a solution (Palatinus 2013, section 3): the
       phases of its highest-CC cycle after the start-up are kept */
    double *best_phase = NULL;
    unsigned char *best_known = NULL;
    double best_r = 0.0, best_cc = -HUGE_VAL;
    double *signal = NULL; /* the convergence series: R (CFA), 1 - CC (AAR,
                              whose R does not drop at a solution) */
    size_t best_cycle = 0;
    Complex f000 = {0.0, 0.0};
    size_t stop_at;
    size_t cycle;
    size_t i;
    size_t n_known = 0;
    int *ext = NULL;          /* free-lunch hkl triples */
    size_t n_ext = 0;
    size_t n_all;             /* count + n_ext */
    double d_ext = 0.0;
    double ext_target = 0.0;  /* rms amplitude of the free-lunch terms */
    uint64_t rng;

    memset(&result, 0, sizeof(result));
    if (o == NULL) {
        charge_flipping_options_init(&defaults);
        o = &defaults;
    }
    if (cell == NULL || hkl == NULL || amplitude == NULL || phase == NULL ||
        known == NULL || count == 0 || grid == NULL || o->cycles == 0 ||
        (o->delta_mode == CF_DELTA_STATIC && !(o->k_delta > 0.0)) ||
        (o->delta_mode == CF_DELTA_DYNAMIC &&
         !(o->flip_fraction > 0.0 && o->flip_fraction < 1.0)) ||
        (o->delta_mode != CF_DELTA_STATIC &&
         o->delta_mode != CF_DELTA_DYNAMIC) ||
        (o->algorithm != CF_ALGORITHM_CFA &&
         o->algorithm != CF_ALGORITHM_AAR)) {
        set_message(message, message_capacity,
                    "Invalid charge-flipping input.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(&w, 0, sizeof(w));
    if (!reciprocal_metric(cell, g_star, &w.volume)) {
        set_message(message, message_capacity,
                    "Charge flipping needs a valid cell.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memcpy(w.grid, grid, sizeof(w.grid));

    /* free lunch: the reflections between the data limit and d_ext, with
       amplitudes and phases taken from the flipped density each cycle */
    if (o->free_lunch) {
        if (!cf_free_lunch_plan(cell, g_star, hkl, amplitude, count, o,
                                grid, w.grid, &ext, &n_ext, &d_ext,
                                &ext_target)) {
            set_message(message, message_capacity,
                        "Out of memory in charge flipping.");
            return SOLUTION_STATUS_OUT_OF_MEMORY;
        }
        if (n_ext == 0 && o->verbose)
            printf("      free lunch skipped (no room beyond the data or "
                   "the grid would be too large)\n");
        result.free_lunch_count = n_ext;
        result.free_lunch_d = n_ext > 0 ? d_ext : 0.0;
    }
    n_all = count + n_ext;

    w.total = w.grid[0] * w.grid[1] * w.grid[2];
    w.half_total = (w.grid[0] / 2 + 1) * w.grid[1] * w.grid[2];
    w.at = (size_t *)malloc(n_all * sizeof(size_t));
    w.mate = (size_t *)malloc(n_all * sizeof(size_t));
    w.half = (Complex *)malloc(w.half_total * sizeof(Complex));
    w.density = (double *)malloc(w.total * sizeof(double));
    w.sorted = o->delta_mode == CF_DELTA_DYNAMIC
                   ? (double *)malloc(w.total * sizeof(double))
                   : NULL;
    w.low = o->algorithm == CF_ALGORITHM_AAR
                ? (double *)malloc(w.total * sizeof(double))
                : NULL;
    w.amp = (double *)malloc(n_all * sizeof(double));
    w.phase = (double *)malloc(n_all * sizeof(double));
    w.g = (double *)malloc(n_all * sizeof(double));
    w.phig = (double *)malloc(n_all * sizeof(double));
    r_hist = (double *)malloc(o->cycles * sizeof(double));
    cc_hist = (double *)malloc(o->cycles * sizeof(double));
    delta_hist = (double *)malloc(o->cycles * sizeof(double));
    flip_hist = (double *)malloc(o->cycles * sizeof(double));
    if (o->algorithm == CF_ALGORITHM_AAR) {
        signal = (double *)malloc(o->cycles * sizeof(double));
        best_phase = (double *)malloc(count * sizeof(double));
        best_known = (unsigned char *)malloc(count);
    }
    if (w.at == NULL || w.mate == NULL || w.half == NULL ||
        w.density == NULL ||
        (o->delta_mode == CF_DELTA_DYNAMIC && w.sorted == NULL) ||
        (o->algorithm == CF_ALGORITHM_AAR && w.low == NULL) ||
        w.amp == NULL || w.phase == NULL || w.g == NULL || w.phig == NULL ||
        r_hist == NULL || cc_hist == NULL || delta_hist == NULL ||
        flip_hist == NULL ||
        (o->algorithm == CF_ALGORITHM_AAR &&
         (signal == NULL || best_phase == NULL || best_known == NULL)))
        goto out_of_memory;
    for (i = 0; i < count; ++i) {
        const int *h = &hkl[3 * i];

        w.at[i] = cf_position(w.grid, h[0], h[1], h[2]);
        w.mate[i] = cf_position(w.grid, -h[0], -h[1], -h[2]);
        if (w.at[i] == CF_NONE && w.mate[i] == CF_NONE) {
            cf_free(&w);
            set_message(message, message_capacity,
                        "Charge-flipping grid too coarse for the "
                        "reflections.");
            free(r_hist);
            free(cc_hist);
            free(delta_hist);
            free(flip_hist);
            free(ext);
            free(best_phase);
            free(best_known);
            free(signal);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
        /* sigma^2(rho) = sum over h and -h of |Fo|^2 (Parseval) */
        sigma += 2.0 * amplitude[i] * amplitude[i];
        n_known += known[i] != 0;
    }
    for (i = 0; i < n_ext; ++i) {
        const int *h = &ext[3 * i];

        w.at[count + i] = cf_position(w.grid, h[0], h[1], h[2]);
        w.mate[count + i] = cf_position(w.grid, -h[0], -h[1], -h[2]);
        w.amp[count + i] = 0.0;
        w.phase[count + i] = 0.0;
    }
    /* the free-lunch terms add their (expected) power to sigma(rho) */
    sigma += 2.0 * (double)n_ext * ext_target * ext_target;
    sigma = sqrt(sigma);
    if (o->delta_mode == CF_DELTA_STATIC)
        delta = o->k_delta * sigma;

    /* start: the known phases with the observed amplitudes; with none
       known, random phases for every reflection */
    rng = o->seed != 0 ? o->seed : 0x2545F4914F6CDD1DULL;
    for (i = 0; i < count; ++i) {
        if (n_known == 0) {
            w.amp[i] = amplitude[i];
            w.phase[i] = 2.0 * CF_PI *
                         ((double)(cf_next(&rng) >> 11) / 9007199254740992.0);
        } else {
            w.amp[i] = known[i] ? amplitude[i] : 0.0;
            w.phase[i] = known[i] ? phase[i] : 0.0;
        }
    }
    if (!cf_synthesis(&w, n_all, f000))
        goto out_of_memory;
    if (o->verbose && n_ext > 0)
        printf("      free lunch: %lu reflections to %.3f A (rms amplitude "
               "%.4g), grid %lu x %lu x %lu\n",
               (unsigned long)n_ext, d_ext, ext_target,
               (unsigned long)w.grid[0], (unsigned long)w.grid[1],
               (unsigned long)w.grid[2]);
    if (o->steps != NULL) {
        char extra[400];

        snprintf(extra, sizeof(extra),
                 "{\"phased\": %lu, \"reflections\": %lu, \"grid\": [%lu, "
                 "%lu, %lu], \"algorithm\": \"%s\", "
                 "\"delta_mode\": \"%s\", \"k_delta\": %.6g, "
                 "\"flip_fraction\": %.6g, \"sigma\": %.6g, \"cycles\": %lu, "
                 "\"free_lunch\": %lu, \"free_lunch_d\": %.6g}",
                 (unsigned long)(n_known ? n_known : count),
                 (unsigned long)count, (unsigned long)w.grid[0],
                 (unsigned long)w.grid[1], (unsigned long)w.grid[2],
                 charge_flipping_algorithm_name(o->algorithm),
                 charge_flipping_delta_name(o->delta_mode), o->k_delta,
                 o->flip_fraction, sigma, (unsigned long)o->cycles,
                 (unsigned long)n_ext, d_ext);
        cf_record_map(&w, cell, o, "start", "Charge flipping: start",
                      n_known ? "The density of the starting phases with "
                                "the observed amplitudes (E values), the "
                                "other reflections left out. Charge "
                                "flipping starts from it."
                              : "The density of random phases with the "
                                "observed amplitudes (E values). Charge "
                                "flipping starts from it.",
                      extra);
    }

    stop_at = o->cycles;
    for (cycle = 1; cycle <= stop_at; ++cycle) {
        size_t flipped;
        double r, cc;

        /* 1. the charge-flipping operation */
        if (o->delta_mode == CF_DELTA_DYNAMIC)
            delta = cf_dynamic_delta(&w, o->flip_fraction);
        flipped = cf_flip(&w, delta);
        /* 2. G of the flipped density, the figures of merit */
        if (!cf_transform(&w, n_all, &f000))
            goto out_of_memory;
        cf_agreement(&w, amplitude, count, &r, &cc);
        r_hist[cycle - 1] = r;
        cc_hist[cycle - 1] = cc;
        delta_hist[cycle - 1] = sigma > 0.0 ? delta / sigma : 0.0;
        flip_hist[cycle - 1] = (double)flipped / (double)w.total;
        result.cycles_run = cycle;
        result.r = r;
        result.cc = cc;
        result.delta = delta;
        result.flipped_fraction = flip_hist[cycle - 1];
        if (signal != NULL)
            signal[cycle - 1] = 1.0 - cc;
        if (best_phase != NULL && cycle > o->min_cycles && cc > best_cc) {
            best_r = r;
            best_cc = cc;
            best_cycle = cycle;
            for (i = 0; i < count; ++i) {
                best_known[i] = w.g[i] > 0.0;
                best_phase[i] = w.phig[i];
            }
        }
        if (o->verbose && (cycle % 25 == 0 || cycle == 1))
            printf("      cycle %4lu  R %.4f  CC %.4f  delta %.4g "
                   "(%.3f sigma)  flipped %.3f\n",
                   (unsigned long)cycle, r, cc, delta,
                   delta_hist[cycle - 1], flip_hist[cycle - 1]);
        /* convergence: then a few more cycles to settle */
        if (!result.converged &&
            cf_converged(signal != NULL ? signal : r_hist, cycle,
                         o->convergence_window, o->min_cycles,
                         o->convergence_drop, &r_reference)) {
            result.converged = 1;
            result.converged_cycle = cycle;
            if (cycle + o->extra_cycles < stop_at)
                stop_at = cycle + o->extra_cycles;
            if (o->verbose)
                printf("      converged at cycle %lu (R %.4f); %lu more "
                       "cycles\n",
                       (unsigned long)cycle, r,
                       (unsigned long)(stop_at - cycle));
            if (o->steps != NULL) {
                char extra[200];

                /* the density before this cycle's flip is gone: show the
                   flipped one, whose transform gave the drop */
                snprintf(extra, sizeof(extra),
                         "{\"cycle\": %lu, \"r\": %.6g, \"cc\": %.6g, "
                         "\"delta\": %.6g, \"flipped\": %.6g}",
                         (unsigned long)cycle, r, cc, delta,
                         flip_hist[cycle - 1]);
                cf_record_map(&w, cell, o, "converged",
                              "Charge flipping: convergence",
                              "The flipped density in the cycle where the R "
                              "value dropped: the structure has appeared. "
                              "Flipping keeps the atoms (high density) "
                              "unchanged and turns the rest, the noise "
                              "around zero, into its own negative.",
                              extra);
            }
        }
        /* 3. the magnitude projection (eq. 6): observed amplitudes, the
              phases of G; F(000) unconstrained (or 0); the rest 0 */
        for (i = 0; i < count; ++i) {
            w.amp[i] = w.g[i] > 0.0 ? amplitude[i] : 0.0;
            w.phase[i] = w.phig[i];
        }
        /* free lunch: the extrapolated terms keep the |G| distribution and
           phases of the flipped density, scaled to ext_target rms */
        if (n_ext > 0) {
            double sum = 0.0, scale;

            for (i = count; i < n_all; ++i)
                sum += w.g[i] * w.g[i];
            scale = sum > 0.0 ? ext_target / sqrt(sum / (double)n_ext) : 0.0;
            for (i = count; i < n_all; ++i) {
                w.amp[i] = scale * w.g[i];
                w.phase[i] = w.phig[i];
            }
        }
        if (!o->keep_f000)
            f000.re = f000.im = 0.0;
        /* 4. the new density: CFA rho' = P_M R_D rho.  AAR (eq. 22):
              rho' = 1/2 (R_M R_D + I) rho = P_M R_D rho + (rho - R_D rho)/2,
              and rho - R_D rho is 2 rho where rho was flipped, 0 elsewhere:
              the old low density is added back.  Not in the last cycle,
              whose density, P_M R_D rho, is the solution. */
        if (!cf_synthesis(&w, n_all, f000))
            goto out_of_memory;
        if (w.low != NULL && cycle < stop_at) {
            size_t p;

            for (p = 0; p < w.total; ++p)
                w.density[p] += w.low[p];
        }
    }

    /* the result: the phases of G of the last cycle (those of the final
       density); AAR: those of its highest-CC cycle, whose density (observed
       amplitudes, those phases) becomes the final one */
    if (best_cycle > 0) {
        for (i = 0; i < count; ++i) {
            known[i] = best_known[i];
            phase[i] = known[i] ? best_phase[i] : 0.0;
            w.amp[i] = known[i] ? amplitude[i] : 0.0;
            w.phase[i] = phase[i];
        }
        for (i = count; i < n_all; ++i)
            w.amp[i] = 0.0;
        if (!cf_synthesis(&w, n_all, f000))
            goto out_of_memory;
        result.r = best_r;
        result.cc = best_cc;
        result.best_cycle = best_cycle;
    } else {
        for (i = 0; i < count; ++i) {
            known[i] = w.g[i] > 0.0;
            phase[i] = known[i] ? w.phig[i] : 0.0;
        }
    }
    if (o->steps != NULL) {
        char extra[200];

        snprintf(extra, sizeof(extra),
                 "{\"cycles_run\": %lu, \"r\": %.6g, \"cc\": %.6g, "
                 "\"converged\": %s, \"converged_cycle\": %lu, "
                 "\"algorithm\": \"%s\", \"best_cycle\": %lu}",
                 (unsigned long)result.cycles_run, result.r, result.cc,
                 result.converged ? "true" : "false",
                 (unsigned long)result.converged_cycle,
                 charge_flipping_algorithm_name(o->algorithm),
                 (unsigned long)best_cycle);
        cf_record_map(&w, cell, o, "final", "Charge flipping: final density",
                      best_cycle > 0
                          ? "The density of the observed amplitudes with the "
                            "phases of the cycle with the highest CC (AAR "
                            "drifts away from a solution, so the best cycle "
                            "is kept). Its peaks are atom candidates; the "
                            "origin is arbitrary because the phases were "
                            "found in P1."
                          : "The density of the observed amplitudes with the "
                            "phases of the last cycle. Its peaks are atom "
                            "candidates; the origin is arbitrary because the "
                            "phases were found in P1.",
                      extra);
        cf_record_history(o, &result, r_hist, cc_hist, delta_hist, flip_hist,
                          result.cycles_run, sigma);
    }
    result.sigma = sigma;
    if (outcome != NULL)
        *outcome = result;
    cf_free(&w);
    free(r_hist);
    free(cc_hist);
    free(delta_hist);
    free(flip_hist);
    free(ext);
    free(best_phase);
    free(best_known);
    free(signal);
    return SOLUTION_STATUS_OK;

out_of_memory:
    cf_free(&w);
    free(r_hist);
    free(cc_hist);
    free(delta_hist);
    free(flip_hist);
    free(ext);
    free(best_phase);
    free(best_known);
    free(signal);
    set_message(message, message_capacity,
                "Out of memory in charge flipping.");
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}
