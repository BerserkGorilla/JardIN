/*
 * Intrinsic phasing: dual-space recycling of a P1 phase set.
 *
 * Starting from the phases of a starting set (Patterson superposition or
 * random, as for the tangent formula), the density and the reflections are
 * alternated:
 *
 *   1. Gc, phi_c   = Fourier transform of the current density (model);
 *   2. coefficients  m G0 - (m-1) Gc, with the phases phi_c;
 *   3. density     = synthesis of those coefficients;
 *   4. every mask_interval cycles (default every cycle): a mask of Gaussian
 *      peaks of unit volume centred on the maxima of the density, taken by
 *      height with peaks closer than min_distance (1.1 A) to a higher one
 *      skipped,
 *   5. every delete_interval cycles (default 3) with delete_fraction of the
 *      peaks randomly left out,
 *   6. and the density multiplied by the mask;
 *   7. in the last cycle every peak is kept, the product is still taken.
 *
 * G0 = E^q |F|^(1-q) are the observed amplitudes.  The figure of merit is
 * the correlation coefficient CC between G0 and Gc.
 */
#include "jardin.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DS_PI 3.14159265358979323846
#define DS_MAX_PEAKS 2000
#define DS_MAX_GRID 512 /* per axis, with the free-lunch extension */

void dual_space_options_init(DualSpaceOptions *options)
{
    if (options == NULL)
        return;
    memset(options, 0, sizeof(*options));
    options->cycles = 30;
    options->m = 3.0;
    options->mask_interval = 1;
    options->delete_interval = 3;
    options->delete_fraction = 0.10;
    options->mask_sigma = 0.5;
    options->min_distance = 1.1;
    options->free_lunch = 1;
    options->free_lunch_d = 0.0;
    options->free_lunch_factor = 1.25;
    options->free_lunch_weight = 0.5;
    options->stop_cycle = 5;
    options->stop_ratio = 0.8;
    options->seed = 1;
    parameters_apply(&PARAMS_DUAL_SPACE, options);
}

/* splitmix64 */
static uint64_t ds_next(uint64_t *state)
{
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);

    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

typedef struct {
    size_t grid[3];
    size_t total;
    size_t half_total; /* (n0/2 + 1) n1 n2: the half spectrum */
    size_t *at;        /* per reflection: half-spectrum position of h,
                          DS_NONE when h is in the other half */
    size_t *mate;      /* the same for -h */
    Complex *half;     /* half spectrum */
    double *density;  /* total */
    double *mask;     /* total */
    double *gc;       /* per reflection */
    double *phic;     /* per reflection */
    double *amp;      /* per reflection: coefficient amplitude */
    double *phase;    /* per reflection: coefficient phase */
    PattersonPeak *peaks;     /* the mask peaks */
    PattersonPeak *candidates; /* all maxima, highest first */
    size_t n_candidates;      /* capacity of candidates */
    double metric[3][3];      /* direct metric tensor G (A^2) */
    double g_star[3][3];
    double volume;
    FftWorkspace fft;         /* FFT buffers and plans, kept for the run */
} DsWork;

#define DS_NONE ((size_t)-1)

static void ds_free(DsWork *w)
{
    free(w->at);
    free(w->mate);
    free(w->half);
    free(w->density);
    free(w->mask);
    free(w->gc);
    free(w->phic);
    free(w->amp);
    free(w->phase);
    free(w->peaks);
    free(w->candidates);
    fft_workspace_free(&w->fft);
    memset(w, 0, sizeof(*w));
}

/* Position of h in the half spectrum (k0 <= n0/2), or DS_NONE. */
static size_t ds_position(const size_t grid[3], int h, int k, int l)
{
    long n0 = (long)grid[0], n1 = (long)grid[1], n2 = (long)grid[2];
    size_t a = (size_t)(((h % n0) + n0) % n0);
    size_t b = (size_t)(((k % n1) + n1) % n1);
    size_t c = (size_t)(((l % n2) + n2) % n2);
    size_t h0 = grid[0] / 2 + 1;

    if (a >= h0)
        return DS_NONE;
    return a + h0 * (b + grid[1] * c);
}

/* density = sum over h and -h of amp exp(i phase), exp(-2 pi i h.x) */
static int ds_synthesis(DsWork *w, size_t count)
{
    size_t i;

    memset(w->half, 0, w->half_total * sizeof(*w->half));
    for (i = 0; i < count; ++i) {
        double re, im;

        if (w->amp[i] == 0.0)
            continue;
        re = w->amp[i] * cos(w->phase[i]);
        im = w->amp[i] * sin(w->phase[i]);
        if (w->at[i] != DS_NONE) {
            w->half[w->at[i]].re += re;
            w->half[w->at[i]].im += im;
        }
        if (w->mate[i] != DS_NONE && w->mate[i] != w->at[i]) {
            w->half[w->mate[i]].re += re;
            w->half[w->mate[i]].im -= im;
        }
    }
    return fft_3d_c2r_ws(w->half, w->density, w->grid, -1, &w->fft);
}

/* Gc and phi_c of the current density for all `total` reflections, Gc
   scaled to G0 (least squares over the `count` observed ones, which come
   first); returns the CC of G0 with Gc, or -2 on failure. */
static double ds_structure_factors(DsWork *w, const double *g0, size_t count,
                                   size_t total)
{
    double sxy = 0.0, syy = 0.0, scale;
    double mx = 0.0, my = 0.0, cxx = 0.0, cyy = 0.0, cxy = 0.0;
    size_t i;

    if (!fft_3d_r2c_ws(w->density, w->half, w->grid, 1, &w->fft))
        return -2.0;
    for (i = 0; i < total; ++i) {
        Complex f;

        if (w->at[i] != DS_NONE) {
            f = w->half[w->at[i]];
        } else { /* F(h) = conj F(-h) */
            f = w->half[w->mate[i]];
            f.im = -f.im;
        }
        w->gc[i] = sqrt(f.re * f.re + f.im * f.im);
        w->phic[i] = atan2(f.im, f.re);
        if (i < count) {
            sxy += g0[i] * w->gc[i];
            syy += w->gc[i] * w->gc[i];
        }
    }
    scale = syy > 0.0 ? sxy / syy : 0.0;
    for (i = 0; i < total; ++i)
        w->gc[i] *= scale;
    for (i = 0; i < count; ++i) {
        mx += g0[i];
        my += w->gc[i];
    }
    mx /= (double)count;
    my /= (double)count;
    for (i = 0; i < count; ++i) {
        double dx = g0[i] - mx, dy = w->gc[i] - my;

        cxx += dx * dx;
        cyy += dy * dy;
        cxy += dx * dy;
    }
    return cxx > 0.0 && cyy > 0.0 ? cxy / sqrt(cxx * cyy) : 0.0;
}
static void ds_map(const DsWork *w, const UnitCell *cell, PattersonMap *map)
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

/* Adds a unit-volume Gaussian at fractional x to the mask. */
/* adds a unit-volume Gaussian at x (fractional) to the mask, out to
   3 sigma.  The distance is vector_length's own formula, term for term, with
   the cosines of the cell angles computed once instead of at every grid
   point: the same values, bit for bit. */
static void ds_add_gaussian(DsWork *w, const UnitCell *cell, const double x[3],
                            double sigma)
{
    const double deg = 3.14159265358979323846 / 180.0;
    const double cos_gamma = cos(cell->gamma * deg);
    const double cos_beta = cos(cell->beta * deg);
    const double cos_alpha = cos(cell->alpha * deg);
    double norm = pow(2.0 * DS_PI * sigma * sigma, -1.5);
    double reach = 3.0 * sigma;
    long lo[3], hi[3];
    long i, j, k;
    int a;

    for (a = 0; a < 3; ++a) {
        /* fractional reach along axis a: 3 sigma times |a*| */
        double half = reach * sqrt(w->g_star[a][a]) * (double)w->grid[a];
        long centre = (long)floor(x[a] * (double)w->grid[a] + 0.5);
        long width = (long)ceil(half);

        if (2 * width + 1 > (long)w->grid[a])
            width = ((long)w->grid[a] - 1) / 2;
        lo[a] = centre - width;
        hi[a] = centre + width;
    }
    for (k = lo[2]; k <= hi[2]; ++k)
        for (j = lo[1]; j <= hi[1]; ++j)
            for (i = lo[0]; i <= hi[0]; ++i) {
                double du = (double)i / (double)w->grid[0] - x[0];
                double dv = (double)j / (double)w->grid[1] - x[1];
                double dw = (double)k / (double)w->grid[2] - x[2];
                /* vector_length(cell, du, dv, dw) */
                double xa = du * cell->a;
                double yb = dv * cell->b;
                double zc = dw * cell->c;
                double length2 = xa * xa + yb * yb + zc * zc +
                                 2.0 * xa * yb * cos_gamma +
                                 2.0 * xa * zc * cos_beta +
                                 2.0 * yb * zc * cos_alpha;
                double r = length2 > 0.0 ? sqrt(length2) : 0.0;
                long n0 = (long)w->grid[0], n1 = (long)w->grid[1],
                     n2 = (long)w->grid[2];
                size_t at;

                if (r > reach)
                    continue;
                at = (size_t)((i % n0 + n0) % n0) +
                     w->grid[0] * ((size_t)((j % n1 + n1) % n1) +
                                   w->grid[1] * (size_t)((k % n2 + n2) % n2));
                w->mask[at] += norm * exp(-0.5 * r * r / (sigma * sigma));
            }
}

/*
 * Steps 4-6: peaks of the density, a random fraction deleted (none when
 * keep_all), the mask of Gaussians on the others and density *= mask.
 * peaks[0..*kept) are the kept peaks, peaks[*kept..*found) the deleted ones.
 */
static int ds_apply_mask(DsWork *w, const UnitCell *cell,
                         const DualSpaceOptions *o, size_t n_peaks,
                         int keep_all, uint64_t *rng, size_t *found,
                         size_t *kept)
{
    PattersonMap map;
    size_t n;
    size_t n_delete;
    size_t i;

    ds_map(w, cell, &map);
    /* peaks by height; one closer than min_distance to a higher peak
       already taken (lattice translations included) is skipped, as in the
       peak search of direct methods */
    {
        double limit = o->min_distance > 0.0 ? o->min_distance : 1.1;
        double limit2 = limit * limit;
        size_t n_found = find_map_peaks(&map, w->candidates, w->n_candidates,
                                        0, map.maximum, 0.0);
        size_t c;

        n = 0;
        for (c = 0; c < n_found && n < n_peaks; ++c) {
            const PattersonPeak *q = &w->candidates[c];
            size_t p;
            int skip = 0;

            for (p = 0; p < n && !skip; ++p) {
                double d[3];
                double r2 = 0.0;
                int a, b;

                d[0] = q->u - w->peaks[p].u;
                d[1] = q->v - w->peaks[p].v;
                d[2] = q->w - w->peaks[p].w;
                for (a = 0; a < 3; ++a)
                    d[a] -= floor(d[a] + 0.5);
                for (a = 0; a < 3; ++a)
                    for (b = 0; b < 3; ++b)
                        r2 += d[a] * w->metric[a][b] * d[b];
                skip = r2 < limit2;
            }
            if (!skip)
                w->peaks[n++] = *q;
        }
    }
    n_delete = keep_all ? 0
                        : (size_t)floor(o->delete_fraction * (double)n + 0.5);
    if (n_delete > n)
        n_delete = n;
    /* random deletion: move n_delete random peaks to the end */
    for (i = 0; i < n_delete; ++i) {
        size_t last = n - 1 - i;
        size_t pick = (size_t)(ds_next(rng) % (uint64_t)(last + 1));
        PattersonPeak swap = w->peaks[pick];

        w->peaks[pick] = w->peaks[last];
        w->peaks[last] = swap;
    }
    *found = n;
    *kept = n - n_delete;
    /* keep the kept ones in height order for the records */
    {
        size_t a, b;
        for (a = 1; a < *kept; ++a) {
            PattersonPeak p = w->peaks[a];
            for (b = a; b > 0 && w->peaks[b - 1].height < p.height; --b)
                w->peaks[b] = w->peaks[b - 1];
            w->peaks[b] = p;
        }
    }
    memset(w->mask, 0, w->total * sizeof(*w->mask));
    for (i = 0; i < *kept; ++i) {
        double x[3];

        x[0] = w->peaks[i].u;
        x[1] = w->peaks[i].v;
        x[2] = w->peaks[i].w;
        ds_add_gaussian(w, cell, x, o->mask_sigma);
    }
    for (i = 0; i < w->total; ++i)
        w->density[i] *= w->mask[i];
    return 1;
}

static void ds_record(DsWork *w, const UnitCell *cell,
                      const DualSpaceOptions *o, size_t cycle, double cc,
                      size_t found, size_t kept, int last)
{
    PattersonMap map;
    char name[96];
    char title[160];
    char *extra;
    size_t size = 400 + 64 * (found - kept);
    size_t used;
    size_t i;

    if (o->steps == NULL)
        return;
    ds_map(w, cell, &map);
    snprintf(name, sizeof(name), "dual_space_%s_cycle_%lu",
             o->step_key != NULL ? o->step_key : "trial",
             (unsigned long)cycle);
    snprintf(title, sizeof(title), "Dual-space cycle %lu%s%s%s",
             (unsigned long)cycle, o->step_label != NULL ? " (" : "",
             o->step_label != NULL ? o->step_label : "",
             o->step_label != NULL ? ")" : "");
    extra = (char *)malloc(size);
    if (extra == NULL)
        return;
    used = (size_t)snprintf(
        extra, size,
        "{\"cycle\": %lu, \"cc\": %.6g, \"m\": %.6g, \"mask_sigma\": %.6g, "
        "\"min_distance\": %.6g, "
        "\"peaks_found\": %lu, \"peaks_kept\": %lu, \"deleted\": %lu, "
        "\"last\": %s, \"deleted_peaks\": [",
        (unsigned long)cycle, cc, o->m, o->mask_sigma,
        o->min_distance > 0.0 ? o->min_distance : 1.1, (unsigned long)found,
        (unsigned long)kept, (unsigned long)(found - kept),
        last ? "true" : "false");
    for (i = kept; i < found && used < size; ++i)
        used += (size_t)snprintf(extra + used, size - used,
                                 "%s[%.5f, %.5f, %.5f]", i > kept ? ", " : "",
                                 w->peaks[i].u, w->peaks[i].v, w->peaks[i].w);
    if (used < size)
        snprintf(extra + used, size - used, "]}");
    step_map(o->steps, name, title,
             last ? "Last cycle: the new density from m G0 - (m-1) Gc with "
                    "the model phases, multiplied by a mask of unit-volume "
                    "Gaussians on all its highest peaks (none deleted). Its "
                    "phases are the result of this trial."
                  : found > kept
                        ? "The density from m G0 - (m-1) Gc with the phases "
                          "of the current model, multiplied by a mask of "
                          "unit-volume Gaussians on its highest peaks. In "
                          "this cycle a random fraction of the peaks is left "
                          "out of the mask, so that wrong peaks can disappear "
                          "and the true ones come back."
                        : "The density from m G0 - (m-1) Gc with the phases "
                          "of the current model, multiplied by a mask of "
                          "unit-volume Gaussians on its highest peaks (all "
                          "kept in this cycle; peaks are deleted at random "
                          "only every few cycles).",
             "P1 solution", &map, w->peaks, kept, extra);
    free(extra);
}

/*
 * Free lunch: one reflection of each Friedel pair with s2_lo < s^2 <= s2_hi
 * (beyond the data), as hkl triples in *out (malloc'd); returns the count,
 * or (size_t)-1 when out of memory.  max_index gets the largest |index|
 * per axis.
 */
size_t free_lunch_reflections(const UnitCell *cell, double g_star[3][3],
                              double s2_lo, double s2_hi, int **out,
                              int max_index[3])
{
    double s_hi = sqrt(s2_hi);
    int limit[3];
    size_t n = 0;
    size_t cap = 0;
    int *list = NULL;
    int h, k, l;

    limit[0] = (int)ceil(s_hi * cell->a);
    limit[1] = (int)ceil(s_hi * cell->b);
    limit[2] = (int)ceil(s_hi * cell->c);
    max_index[0] = max_index[1] = max_index[2] = 0;
    for (h = 0; h <= limit[0]; ++h)
        for (k = -limit[1]; k <= limit[1]; ++k)
            for (l = -limit[2]; l <= limit[2]; ++l) {
                double s2;

                if (h == 0 && (k < 0 || (k == 0 && l <= 0)))
                    continue; /* the Friedel mate is listed */
                s2 = reflection_s2(g_star, h, k, l);
                if (s2 <= s2_lo || s2 > s2_hi)
                    continue;
                if (n == cap) {
                    size_t grown = cap ? 2 * cap : 1024;
                    int *bigger =
                        (int *)realloc(list, 3 * grown * sizeof(int));

                    if (bigger == NULL) {
                        free(list);
                        return (size_t)-1;
                    }
                    list = bigger;
                    cap = grown;
                }
                list[3 * n] = h;
                list[3 * n + 1] = k;
                list[3 * n + 2] = l;
                if (h > max_index[0])
                    max_index[0] = h;
                if (abs(k) > max_index[1])
                    max_index[1] = abs(k);
                if (abs(l) > max_index[2])
                    max_index[2] = abs(l);
                ++n;
            }
    *out = list;
    return n;
}

#define DS_FL_SHELLS 12 /* resolution shells of the data in the record */

/*
 * Educational record of the free lunch, made in the last cycle once its
 * coefficients (w->amp/phase: observed 0..count-1, extended count..total-1)
 * are set and before its synthesis:
 *   free_lunch_extension       mean amplitude by resolution shell (data
 *                              G0, then the extended amplitudes) and, per
 *                              cycle, the high-resolution content of the
 *                              model before rescaling (rms Gc of the
 *                              extension / rms G0 of the outer data shell);
 *   free_lunch_data_only       the density of the observed coefficients;
 *   free_lunch_extension_only  the density of the extended ones;
 *   free_lunch_with_extension  both (the density the mask then works on).
 * w->amp is restored; w->density is left to the caller's synthesis.
 */
static void ds_record_free_lunch(DsWork *w, const UnitCell *cell,
                                 const DualSpaceOptions *o, size_t count,
                                 size_t total, const double *g0,
                                 const double *sval, double s_max,
                                 double d_ext, double outer_rms,
                                 const double *power, size_t n_power,
                                 size_t cycle)
{
    double width = s_max / DS_FL_SHELLS;
    double s_ext = 1.0 / d_ext;
    size_t n_ext_bins = (size_t)ceil((s_ext - s_max) / width - 1e-9);
    size_t n_bins;
    double sum[2 * DS_FL_SHELLS + 2];
    size_t n[2 * DS_FL_SHELLS + 2];
    double *saved;
    char *extra;
    size_t size;
    size_t used;
    size_t i;
    char name[64];
    char title[160];
    const char *label = o->step_label;
    static const struct {
        const char *name;
        const char *title;
        const char *text;
        int observed;
        int extended;
    } parts[3] = {
        {"free_lunch_data_only", "Free lunch: the measured data only",
         "The density of the last cycle from the measured reflections "
         "alone, with the model phases: what the map looks like without the "
         "free lunch. Series termination at the resolution of the data "
         "broadens the peaks and puts ripples around them.",
         1, 0},
        {"free_lunch_extension_only",
         "Free lunch: the extended reflections only",
         "The density of the reflections beyond the data alone, with the "
         "amplitudes and phases computed from the model. High-resolution "
         "terms only: they make sharp detail at the atoms and nothing "
         "between them.",
         0, 1},
        {"free_lunch_with_extension",
         "Free lunch: data and extension together",
         "The measured and the extended reflections together: the density "
         "the peak mask works on in this cycle. Compare it with the data "
         "alone: the atomic peaks should be sharper and better separated; "
         "the sharp cut-off of the extension adds ripples of its own "
         "around strong peaks.",
         1, 1},
    };
    int p;

    if (o->steps == NULL || n_power == 0)
        return;
    if (n_ext_bins < 1)
        n_ext_bins = 1;
    if (n_ext_bins > DS_FL_SHELLS + 2)
        n_ext_bins = DS_FL_SHELLS + 2;
    n_bins = DS_FL_SHELLS + n_ext_bins;
    memset(sum, 0, sizeof(sum));
    memset(n, 0, sizeof(n));
    for (i = 0; i < total; ++i) {
        size_t b;

        if (i < count) {
            b = (size_t)floor(sval[i] / width);
            if (b >= DS_FL_SHELLS)
                b = DS_FL_SHELLS - 1;
            sum[b] += g0[i];
        } else {
            b = (size_t)floor((sval[i] - s_max) / width);
            if (b >= n_ext_bins)
                b = n_ext_bins - 1;
            b += DS_FL_SHELLS;
            sum[b] += fabs(w->amp[i]);
        }
        ++n[b];
    }

    /* the summary step */
    size = 600 + 90 * n_bins + 16 * n_power;
    extra = (char *)malloc(size);
    if (extra == NULL)
        return;
    used = (size_t)snprintf(
        extra, size,
        "{\"free_lunch\": %lu, \"free_lunch_d\": %.6g, \"d_min\": %.6g, "
        "\"free_lunch_weight\": %.6g, \"outer_rms\": %.6g, \"cycle\": %lu, "
        "\"model_ratio\": [",
        (unsigned long)(total - count), d_ext, 1.0 / s_max,
        o->free_lunch_weight, outer_rms, (unsigned long)cycle);
    for (i = 0; i < n_power && used < size; ++i)
        used += (size_t)snprintf(extra + used, size - used, "%s%.5g",
                                 i ? ", " : "", power[i]);
    if (used < size)
        used += (size_t)snprintf(extra + used, size - used, "], \"shells\": [");
    for (i = 0; i < n_bins && used < size; ++i) {
        double lo = i < DS_FL_SHELLS ? (double)i * width
                                     : s_max + (double)(i - DS_FL_SHELLS) * width;
        double hi = lo + width;

        if (i >= DS_FL_SHELLS && (hi > s_ext || i + 1 == n_bins))
            hi = s_ext; /* the last extension shell ends at the limit */
        if (n[i] == 0)
            continue;
        used += (size_t)snprintf(
            extra + used, size - used,
            "%s{\"s\": %.5g, \"d\": %.4g, \"mean\": %.5g, \"n\": %lu, "
            "\"extended\": %s}",
            used > 0 && extra[used - 1] != '[' ? ", " : "", 0.5 * (lo + hi),
            2.0 / (lo + hi), sum[i] / (double)n[i], (unsigned long)n[i],
            i >= DS_FL_SHELLS ? "true" : "false");
    }
    if (used < size)
        snprintf(extra + used, size - used, "]}");
    snprintf(title, sizeof(title), "Free lunch: the extension%s%s%s",
             label != NULL ? " (" : "", label != NULL ? label : "",
             label != NULL ? ")" : "");
    step_info(o->steps, "free_lunch_extension", title,
              "Reflections beyond the resolution of the data take the "
              "amplitudes and phases of the current model (its structure "
              "factors Gc), scaled so that their rms is the weight times the "
              "rms G0 of the outer data shell, and are added to every "
              "density. They never enter the CC, and are dropped at the end: "
              "only the phases of the measured reflections are kept. The "
              "chart shows the mean amplitude by resolution: measured data "
              "up to the data limit, the extension beyond it.",
              extra);
    free(extra);

    /* the three densities */
    saved = (double *)malloc(total * sizeof(double));
    if (saved == NULL)
        return;
    memcpy(saved, w->amp, total * sizeof(double));
    for (p = 0; p < 3; ++p) {
        PattersonMap map;
        char part_extra[160];

        for (i = 0; i < total; ++i)
            w->amp[i] = (i < count ? parts[p].observed : parts[p].extended)
                            ? saved[i]
                            : 0.0;
        if (!ds_synthesis(w, total))
            break;
        ds_map(w, cell, &map);
        snprintf(name, sizeof(name), "%s", parts[p].name);
        snprintf(title, sizeof(title), "%s%s%s%s", parts[p].title,
                 label != NULL ? " (" : "", label != NULL ? label : "",
                 label != NULL ? ")" : "");
        snprintf(part_extra, sizeof(part_extra),
                 "{\"part\": \"%s\", \"cycle\": %lu, \"free_lunch\": %lu, "
                 "\"free_lunch_d\": %.6g, \"d_min\": %.6g}",
                 parts[p].name + strlen("free_lunch_"), (unsigned long)cycle,
                 (unsigned long)(total - count), d_ext, 1.0 / s_max);
        step_map(o->steps, name, title, parts[p].text, "P1 solution", &map,
                 NULL, 0, part_extra);
    }
    memcpy(w->amp, saved, total * sizeof(double));
    free(saved);
}

SolutionStatus dual_space_recycle(const UnitCell *cell, const int *hkl,
                                  const double *g0, size_t count,
                                  const size_t grid[3],
                                  const DualSpaceOptions *options,
                                  double *phase, unsigned char *known,
                                  DualSpaceOutcome *outcome, char *message,
                                  size_t message_capacity)
{
    DualSpaceOutcome result;
    DualSpaceOptions defaults;
    const DualSpaceOptions *o = options;
    DsWork w;
    uint64_t rng;
    size_t n_peaks;
    size_t cycle;
    size_t i;
    double value = 0.0;
    int *ext = NULL;       /* free-lunch reflections */
    size_t n_ext = 0;
    size_t total;          /* count + n_ext */
    double outer_rms = 0.0; /* rms G0 of the outer observed shell */
    double data_s_max = 0.0; /* 1/d_min of the observed reflections */
    double *sval = NULL;    /* educational record: 1/d per reflection */
    double *power = NULL;   /* ... share of the power from the extension */
    size_t n_power = 0;

    memset(&result, 0, sizeof(result));

    if (o == NULL) {
        dual_space_options_init(&defaults);
        o = &defaults;
    }
    if (cell == NULL || hkl == NULL || g0 == NULL || phase == NULL ||
        known == NULL || count == 0 || grid == NULL || o->cycles == 0 ||
        !(o->mask_sigma > 0.0) || !(o->delete_fraction >= 0.0) ||
        o->delete_fraction >= 1.0) {
        set_message(message, message_capacity,
                    "Invalid dual-space recycling input.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(&w, 0, sizeof(w));
    if (!reciprocal_metric(cell, w.g_star, &w.volume)) {
        set_message(message, message_capacity,
                    "Dual-space recycling needs a valid cell.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memcpy(w.grid, grid, sizeof(w.grid));
    /* free lunch: the extension shell and a grid fine enough for it */
    if (o->free_lunch) {
        double s2_max = 0.0;
        double s2_hi;
        double d_ext;
        int max_index[3];
        double outer_sum = 0.0;
        size_t outer_n = 0;

        for (i = 0; i < count; ++i) {
            double s2 = reflection_s2(w.g_star, hkl[3 * i], hkl[3 * i + 1],
                                      hkl[3 * i + 2]);
            if (s2 > s2_max)
                s2_max = s2;
        }
        d_ext = o->free_lunch_d > 0.0
                    ? o->free_lunch_d
                    : 1.0 / (sqrt(s2_max) * (o->free_lunch_factor > 1.0
                                                 ? o->free_lunch_factor
                                                 : 1.25));
        s2_hi = 1.0 / (d_ext * d_ext);
        if (s2_max > 0.0 && s2_hi > s2_max) {
            n_ext = free_lunch_reflections(cell, w.g_star, s2_max, s2_hi, &ext,
                                           max_index);
            if (n_ext == (size_t)-1) {
                set_message(message, message_capacity,
                            "Out of memory in dual-space recycling.");
                return SOLUTION_STATUS_OUT_OF_MEMORY;
            }
        }
        if (n_ext > 0) {
            double lengths[3];
            int a;

            lengths[0] = cell->a;
            lengths[1] = cell->b;
            lengths[2] = cell->c;
            for (a = 0; a < 3; ++a) {
                size_t needed = 2 * (size_t)max_index[a] + 1;
                size_t sampled = (size_t)ceil(lengths[a] / (d_ext / 3.0));
                size_t n = next_fft_size(needed > sampled ? needed : sampled);

                if (n > DS_MAX_GRID)
                    n = next_fft_size(needed) <= DS_MAX_GRID
                            ? DS_MAX_GRID
                            : 0;
                if (n == 0) { /* too fine: no free lunch */
                    free(ext);
                    ext = NULL;
                    n_ext = 0;
                    memcpy(w.grid, grid, sizeof(w.grid));
                    break;
                }
                if (n > w.grid[a])
                    w.grid[a] = n;
            }
        }
        if (n_ext > 0) {
            /* outer shell: s > 0.85 s_max of the data */
            for (i = 0; i < count; ++i) {
                double s2 = reflection_s2(w.g_star, hkl[3 * i],
                                          hkl[3 * i + 1], hkl[3 * i + 2]);
                if (s2 >= 0.7225 * s2_max) {
                    outer_sum += g0[i] * g0[i];
                    ++outer_n;
                }
            }
            outer_rms = outer_n ? sqrt(outer_sum / (double)outer_n) : 0.0;
            data_s_max = sqrt(s2_max);
            result.free_lunch_count = n_ext;
            result.free_lunch_d = d_ext;
        }
    }
    total = count + n_ext;
    w.total = w.grid[0] * w.grid[1] * w.grid[2];
    n_peaks = o->mask_peaks != 0
                  ? o->mask_peaks
                  : (size_t)floor((o->atoms_in_cell > 1.0 ? o->atoms_in_cell
                                                          : 1.0) +
                                  0.5);
    if (n_peaks > DS_MAX_PEAKS)
        n_peaks = DS_MAX_PEAKS;
    w.at = (size_t *)malloc(total * sizeof(size_t));
    w.mate = (size_t *)malloc(total * sizeof(size_t));
    w.half_total = (w.grid[0] / 2 + 1) * w.grid[1] * w.grid[2];
    w.half = (Complex *)malloc(w.half_total * sizeof(Complex));
    w.density = (double *)malloc(w.total * sizeof(double));
    w.mask = (double *)malloc(w.total * sizeof(double));
    w.gc = (double *)malloc(total * sizeof(double));
    w.phic = (double *)malloc(total * sizeof(double));
    w.amp = (double *)malloc(total * sizeof(double));
    w.phase = (double *)malloc(total * sizeof(double));
    w.peaks = (PattersonPeak *)malloc(n_peaks * sizeof(PattersonPeak));
    /* more maxima than mask peaks: some are skipped as too close */
    w.n_candidates = 3 * n_peaks + 20;
    w.candidates =
        (PattersonPeak *)malloc(w.n_candidates * sizeof(PattersonPeak));
    {
        const double deg = DS_PI / 180.0;
        double len[3];
        double cosines[3];
        int a;

        len[0] = cell->a;
        len[1] = cell->b;
        len[2] = cell->c;
        cosines[0] = cos(cell->alpha * deg); /* b.c */
        cosines[1] = cos(cell->beta * deg);  /* a.c */
        cosines[2] = cos(cell->gamma * deg); /* a.b */
        for (a = 0; a < 3; ++a)
            w.metric[a][a] = len[a] * len[a];
        w.metric[0][1] = w.metric[1][0] = len[0] * len[1] * cosines[2];
        w.metric[0][2] = w.metric[2][0] = len[0] * len[2] * cosines[1];
        w.metric[1][2] = w.metric[2][1] = len[1] * len[2] * cosines[0];
    }
    if (w.at == NULL || w.mate == NULL || w.half == NULL ||
        w.density == NULL || w.mask == NULL || w.gc == NULL ||
        w.phic == NULL || w.amp == NULL || w.phase == NULL ||
        w.peaks == NULL || w.candidates == NULL) {
        ds_free(&w);
        free(ext);
        set_message(message, message_capacity,
                    "Out of memory in dual-space recycling.");
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    for (i = 0; i < total; ++i) {
        const int *h = i < count ? &hkl[3 * i] : &ext[3 * (i - count)];

        w.at[i] = ds_position(w.grid, h[0], h[1], h[2]);
        w.mate[i] = ds_position(w.grid, -h[0], -h[1], -h[2]);
    }
    if (o->steps != NULL && n_ext > 0) {
        /* educational record of the free lunch (ds_record_free_lunch) */
        sval = (double *)malloc(total * sizeof(double));
        power = (double *)malloc(o->cycles * sizeof(double));
        if (sval != NULL && power != NULL) {
            for (i = 0; i < total; ++i) {
                const int *h = i < count ? &hkl[3 * i] : &ext[3 * (i - count)];

                sval[i] = sqrt(reflection_s2(w.g_star, h[0], h[1], h[2]));
            }
        } else {
            free(sval);
            free(power);
            sval = NULL;
            power = NULL;
        }
    }
    free(ext);
    ext = NULL;
    rng = o->seed != 0 ? o->seed : 0x2545F4914F6CDD1DULL;

    /* start: the known phases with the observed amplitudes (the free-lunch
       reflections join from the first model on) */
    for (i = 0; i < total; ++i) {
        w.amp[i] = i < count && known[i] ? g0[i] : 0.0;
        w.phase[i] = i < count && known[i] ? phase[i] : 0.0;
    }
    if (!ds_synthesis(&w, total))
        goto out_of_memory;
    if (o->steps != NULL) {
        PattersonMap map;
        char name[96];
        char title[160];
        char extra[384];
        size_t n_known = 0;

        for (i = 0; i < count; ++i)
            n_known += known[i] != 0;
        ds_map(&w, cell, &map);
        snprintf(name, sizeof(name), "dual_space_%s_start",
                 o->step_key != NULL ? o->step_key : "trial");
        snprintf(title, sizeof(title), "Dual-space start%s%s%s",
                 o->step_label != NULL ? " (" : "",
                 o->step_label != NULL ? o->step_label : "",
                 o->step_label != NULL ? ")" : "");
        snprintf(extra, sizeof(extra),
                 "{\"phased\": %lu, \"reflections\": %lu, \"cycles\": %lu, "
                 "\"mask_interval\": %lu, \"delete_interval\": %lu, "
                 "\"delete_fraction\": %.6g, \"min_distance\": %.6g, "
                 "\"free_lunch\": %lu, \"free_lunch_d\": %.6g, "
                 "\"free_lunch_weight\": %.6g}",
                 (unsigned long)n_known, (unsigned long)count,
                 (unsigned long)o->cycles, (unsigned long)o->mask_interval,
                 (unsigned long)o->delete_interval, o->delete_fraction,
                 o->min_distance > 0.0 ? o->min_distance : 1.1,
                 (unsigned long)n_ext, result.free_lunch_d,
                 o->free_lunch_weight);
        step_map(o->steps, name, title,
                 n_ext > 0
                     ? "The density of the starting set: the observed "
                       "amplitudes G0 = E^q F^(1-q) with the starting "
                       "phases, the other reflections left out. This is the "
                       "first model of the recycling. Free lunch: from the "
                       "first cycle on, reflections beyond the resolution of "
                       "the data take their amplitudes and phases from the "
                       "current model and are added to every density, which "
                       "sharpens the peaks; they never enter the CC."
                     : "The density of the starting set: the observed "
                       "amplitudes G0 = E^q F^(1-q) with the starting "
                       "phases, the other reflections left out. This is the "
                       "first model of the recycling.",
                 "P1 solution", &map, NULL, 0, extra);
    }

    for (cycle = 1; cycle <= o->cycles; ++cycle) {
        int last = cycle == o->cycles;
        int masked = last || (o->mask_interval != 0 &&
                              cycle % o->mask_interval == 0);
        int deleting = !last && o->delete_interval != 0 &&
                       cycle % o->delete_interval == 0;
        double gc_max = 0.0;

        /* 1. Gc and phi_c of the current model */
        value = ds_structure_factors(&w, g0, count, total);
        if (value < -1.5)
            goto out_of_memory;
        /* early stop: a trial well behind the earlier ones at this cycle */
        if (cycle == o->stop_cycle) {
            result.stop_cc = value;
            if (o->stop_reference > 0.0 &&
                value < o->stop_ratio * o->stop_reference) {
                result.stopped = 1;
                if (o->verbose)
                    printf("      stopped at cycle %lu: CC %.4f < %.2f x "
                           "%.4f (best earlier trial at this cycle)\n",
                           (unsigned long)cycle, value, o->stop_ratio,
                           o->stop_reference);
                break;
            }
        }
        result.cycles_run = cycle;
        for (i = 0; i < count; ++i)
            if (w.gc[i] > gc_max)
                gc_max = w.gc[i];
        /* 2. m G0 - (m-1) Gc with the model phases; reflections the model
              does not reach (Gc = 0) have no phase and stay out */
        for (i = 0; i < count; ++i) {
            if (!(w.gc[i] > 1e-9 * gc_max)) {
                w.amp[i] = 0.0;
                continue;
            }
            w.amp[i] = o->m * g0[i] - (o->m - 1.0) * w.gc[i];
            w.phase[i] = w.phic[i];
        }
        /* free lunch: the extension reflections with the amplitudes and
           phases of the model, scaled to the rms G0 of the outer data shell
           (the model's own fall-off would let them fade out) */
        if (n_ext > 0) {
            double sum = 0.0;
            double factor;

            for (i = count; i < total; ++i)
                sum += w.gc[i] * w.gc[i];
            factor = sum > 0.0 ? o->free_lunch_weight * outer_rms /
                                     sqrt(sum / (double)n_ext)
                               : 0.0;
            for (i = count; i < total; ++i) {
                w.amp[i] = factor * w.gc[i];
                w.phase[i] = w.phic[i];
            }
            if (power != NULL) {
                /* high-resolution content of the model itself, before the
                   rescaling: rms Gc (scaled to G0) of the extension over
                   the rms G0 of the outer data shell */
                power[n_power++] = outer_rms > 0.0
                                       ? sqrt(sum / (double)n_ext) / outer_rms
                                       : 0.0;
                if (last)
                    ds_record_free_lunch(&w, cell, o, count, total, g0, sval,
                                         data_s_max, result.free_lunch_d,
                                         outer_rms, power, n_power, cycle);
            }
        }
        /* 3. the new density */
        if (!ds_synthesis(&w, total))
            goto out_of_memory;
        /* 4.-7. the peak mask */
        if (masked) {
            size_t found = 0;
            size_t kept = 0;

            ds_apply_mask(&w, cell, o, n_peaks, !deleting, &rng, &found,
                          &kept);
            if (o->verbose)
                printf("      cycle %3lu  CC %.4f  mask %lu of %lu peaks%s\n",
                       (unsigned long)cycle, value, (unsigned long)kept,
                       (unsigned long)found,
                       last ? " (all, last cycle)"
                            : deleting ? " (random deletion)" : "");
            ds_record(&w, cell, o, cycle, value, found, kept, last);
        }
    }

    /* the result: phases of the final model */
    value = ds_structure_factors(&w, g0, count, total);
    if (value < -1.5)
        goto out_of_memory;
    {
        double gc_max = 0.0;

        for (i = 0; i < count; ++i)
            if (w.gc[i] > gc_max)
                gc_max = w.gc[i];
        for (i = 0; i < count; ++i) {
            known[i] = w.gc[i] > 1e-9 * gc_max;
            phase[i] = known[i] ? w.phic[i] : 0.0;
        }
    }
    result.cc = value;
    if (outcome != NULL)
        *outcome = result;
    ds_free(&w);
    free(sval);
    free(power);
    return SOLUTION_STATUS_OK;

out_of_memory:
    ds_free(&w);
    free(sval);
    free(power);
    set_message(message, message_capacity,
                "Out of memory in dual-space recycling (FFT).");
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}
