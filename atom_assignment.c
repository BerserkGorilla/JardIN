/*
 * atom_assignment.c - identify atoms among integrated density peaks.
 *
 * The peaks (asymmetric unit) carry the density integrated in a sphere
 * around them, which is roughly proportional to the atomic number Z.  The
 * proportionality constant is fixed from a group of peaks whose element is
 * recognised from the geometry, tried in this order:
 *   1. carbon: a bonded network (1.25-1.65 A) of peaks with similar
 *      integrals -> mean Z = 6;
 *   2. boron (only if B is expected): a cage (1.65-1.80 A) of similar
 *      peaks -> mean Z = 5;
 *   3. oxyanions: a centre with three or more similar, mutually non-bonded
 *      neighbours (the O atoms of ClO4-, SO4 2-, PO4 3-, NO3-, ...) -> 8;
 *   4. the highest peak -> tried as each element of the input list.
 * The integrals are modelled as k Z^p.  p is fitted (1.0-1.6) only with a
 * light reference (1-3) and heavy peaks to compare it with, chosen by the
 * heavy peaks alone; with the highest peak as the reference p = 1.
 * Light peaks (estimated Z < 10.5) get the nearest listed element.  The
 * heavy ones are assigned jointly (depth-first search): a peak with a
 * smaller integral never gets a heavier element, and one whose estimated Z
 * is at least 1.6 times smaller ("about half") never gets the same one.
 * Among the combinations that obey this the best fit wins, the user's
 * SFAC elements first: an unlisted element costs a penalty, and heavy
 * atoms beyond the UNIT card (with site multiplicities) a smaller one.
 * Distances include the symmetry operations, so bonds to symmetry copies
 * count.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "jardin.h"

void atom_assignment_options_init(AtomAssignmentOptions *options)
{
    if (options == NULL)
        return;
    memset(options, 0, sizeof(*options));
    options->min_separation = 1.1;
    options->similarity = 0.20;
    options->carbon_min = 1.25;
    options->carbon_max = 1.65;
    options->carbon_group = 3;
    options->boron_min = 1.65;
    options->boron_max = 1.80;
    options->boron_group = 4;
    options->oxyanion_min = 1.20;
    options->oxyanion_max = 1.70;
    options->oxyanion_oxygens = 3;
    options->oxygen_separation = 1.90;
    options->exponent_min = 1.0;
    options->exponent_max = 1.6;
    options->heavy_min_z = 10.5;
    options->heavy_ratio = 1.6;
    options->unlisted_penalty = 1.0;
    options->unit_penalty = 0.5; /* below unlisted_penalty: a rough UNIT
                                    card never forces an unlisted element */
    parameters_apply(&PARAMS_ATOMS, options);
}

void atom_assignment_result_free(AtomAssignmentResult *result)
{
    if (result == NULL)
        return;
    free((void *)result->element);
    free(result->z_estimate);
    free(result->reference);
    free(result->dropped);
    free(result->u_iso);
    free(result->occupancy);
    free(result->killed);
    memset(result, 0, sizeof(*result));
}

const char *atom_assignment_method_name(int method)
{
    switch (method) {
    case ATOM_SCALE_CARBON:
        return "carbon network";
    case ATOM_SCALE_BORON:
        return "boron cage";
    case ATOM_SCALE_OXYANION:
        return "oxyanion oxygens";
    case ATOM_SCALE_HEAVIEST:
        return "highest peak = heaviest element";
    default:
        return "none";
    }
}

typedef struct {
    size_t n;
    const double *value;  /* integrated density per peak */
    double *distance;     /* n x n shortest distances (symmetry included) */
    double similarity;
    const unsigned char *active; /* peaks taking part (not dropped) */
} AaData;

static int similar(const AaData *d, double a, double b)
{
    double larger = fabs(a) > fabs(b) ? fabs(a) : fabs(b);

    return fabs(a - b) <= d->similarity * larger;
}

static int compare_doubles(const void *a, const void *b)
{
    double x = *(const double *)a;
    double y = *(const double *)b;

    return x < y ? -1 : (x > y);
}

static double median_of(const AaData *d, const unsigned char *member)
{
    double *values = (double *)malloc(d->n * sizeof(double));
    double median = 0.0;
    size_t count = 0;
    size_t i;

    if (values == NULL)
        return 0.0;
    for (i = 0; i < d->n; ++i)
        if (member[i])
            values[count++] = d->value[i];
    if (count != 0) {
        qsort(values, count, sizeof(double), compare_doubles);
        median = count % 2 ? values[count / 2]
                           : 0.5 * (values[count / 2 - 1] + values[count / 2]);
    }
    free(values);
    return median;
}

/* connected component of `start` among `allowed` peaks, via bonds in
   [lo, hi] between similar peaks; marks it in `component`, returns size */
static size_t component_of(const AaData *d, size_t start, double lo,
                           double hi, const unsigned char *allowed,
                           unsigned char *component, size_t *stack)
{
    size_t top = 0;
    size_t size = 0;

    component[start] = 1;
    stack[top++] = start;
    while (top != 0) {
        size_t i = stack[--top];
        size_t j;

        ++size;
        for (j = 0; j < d->n; ++j) {
            double r = d->distance[i * d->n + j];

            if (component[j] || !allowed[j] || !d->active[j] || r < lo ||
                r > hi || !similar(d, d->value[i], d->value[j]))
                continue;
            component[j] = 1;
            stack[top++] = j;
        }
    }
    return size;
}

/*
 * Networks of similar peaks bonded at [lo, hi]: every connected component
 * of at least `min_size` peaks, trimmed to the peaks within the similarity
 * of its median and reconnected, is a candidate; the largest one and all
 * others with a similar median are returned in `members`.  Returns the
 * number of member peaks.
 */
static size_t find_network(const AaData *d, double lo, double hi,
                           size_t min_size, unsigned char *members)
{
    unsigned char *seen = (unsigned char *)calloc(d->n, 1);
    unsigned char *component = (unsigned char *)calloc(d->n, 1);
    unsigned char *trimmed = (unsigned char *)calloc(d->n, 1);
    unsigned char *part = (unsigned char *)calloc(d->n, 1);
    unsigned char *all = (unsigned char *)malloc(d->n);
    size_t *stack = (size_t *)malloc(d->n * sizeof(size_t));
    double *medians = (double *)malloc(d->n * sizeof(double));
    unsigned char *groups = (unsigned char *)calloc(d->n * d->n, 1);
    size_t n_groups = 0;
    size_t best = 0;
    size_t best_size = 0;
    size_t total = 0;
    size_t i;
    size_t g;

    memset(members, 0, d->n);
    if (seen == NULL || component == NULL || trimmed == NULL ||
        part == NULL || all == NULL || stack == NULL || medians == NULL ||
        groups == NULL)
        goto done;
    memset(all, 1, d->n);
    for (i = 0; i < d->n; ++i) {
        size_t j;
        double median;

        if (seen[i] || !d->active[i])
            continue;
        memset(component, 0, d->n);
        component_of(d, i, lo, hi, all, component, stack);
        for (j = 0; j < d->n; ++j)
            seen[j] |= component[j];
        /* trim to the similarity of the median, then reconnect */
        median = median_of(d, component);
        for (j = 0; j < d->n; ++j)
            trimmed[j] = component[j] && similar(d, d->value[j], median);
        for (j = 0; j < d->n; ++j) {
            size_t size;
            size_t k;

            if (!trimmed[j])
                continue;
            memset(part, 0, d->n);
            size = component_of(d, j, lo, hi, trimmed, part, stack);
            for (k = 0; k < d->n; ++k)
                if (part[k])
                    trimmed[k] = 0;
            if (size < min_size)
                continue;
            memcpy(&groups[n_groups * d->n], part, d->n);
            medians[n_groups] = median_of(d, part);
            if (size > best_size) {
                best_size = size;
                best = n_groups;
            }
            ++n_groups;
        }
    }
    for (g = 0; g < n_groups; ++g) {
        if (!similar(d, medians[g], medians[best]))
            continue;
        for (i = 0; i < d->n; ++i)
            if (groups[g * d->n + i] && !members[i]) {
                members[i] = 1;
                ++total;
            }
    }

done:
    free(seen);
    free(component);
    free(trimmed);
    free(part);
    free(all);
    free(stack);
    free(medians);
    free(groups);
    return total;
}

/* oxygens of oxyanions: a centre with >= min_oxygens similar neighbours at
   [lo, hi], farther than `separation` from each other */
static size_t find_oxyanions(const AaData *d, double lo, double hi,
                             size_t min_oxygens, double separation,
                             unsigned char *oxygens)
{
    unsigned char *neighbour = (unsigned char *)malloc(d->n);
    size_t total = 0;
    size_t c;

    memset(oxygens, 0, d->n);
    if (neighbour == NULL)
        return 0;
    for (c = 0; c < d->n; ++c) {
        size_t count = 0;
        size_t i;
        size_t j;
        double median;
        int bonded = 0;

        if (!d->active[c])
            continue;
        for (i = 0; i < d->n; ++i) {
            double r = d->distance[c * d->n + i];
            neighbour[i] = i != c && d->active[i] && r >= lo && r <= hi;
        }
        median = median_of(d, neighbour);
        for (i = 0; i < d->n; ++i) {
            if (neighbour[i] && !similar(d, d->value[i], median))
                neighbour[i] = 0;
            count += neighbour[i];
        }
        if (count < min_oxygens)
            continue;
        for (i = 0; i < d->n && !bonded; ++i)
            for (j = i + 1; j < d->n && !bonded; ++j)
                if (neighbour[i] && neighbour[j] &&
                    d->distance[i * d->n + j] < separation)
                    bonded = 1;
        if (bonded)
            continue;
        for (i = 0; i < d->n; ++i)
            if (neighbour[i] && !oxygens[i]) {
                oxygens[i] = 1;
                ++total;
            }
    }
    free(neighbour);
    return total;
}

/* does the SFAC list (if any) contain the element? */
static int expected(const StructureData *structure, int z)
{
    size_t i;

    if (structure->sfac_count == 0)
        return 1;
    for (i = 0; i < structure->sfac_count; ++i)
        if (element_atomic_number(structure->sfac[i]) == z)
            return 1;
    return 0;
}

/* ---- the assignment for one option (reference element, exponent p) ---- */

#define AA_MAX_HEAVY 12  /* heavy peaks searched jointly; the rest: nearest */
#define AA_MAX_OPTIONS 24 /* elements tried per heavy peak */

typedef struct {
    size_t n;
    const double *v;              /* integrals */
    const unsigned char *active;  /* not dropped */
    const unsigned char *ref;     /* reference peaks (fixed element) */
    int ref_z;
    double k, p;                  /* integral = k Z^p */
    const int *listed;            /* candidate elements, Z > 1 */
    size_t n_listed;
    int restricted;               /* 1: an SFAC list (others are unlisted) */
    int lightest;
    double heavy_min, heavy_ratio, unlisted_penalty, unit_penalty;
    const double *unit_cell;      /* per Z 0..92: atoms in the cell the
                                     UNIT card gives (< 0: no limit) */
    const double *multiplicity;   /* per peak: copies in the cell */
    double n_group;               /* symmetry operations (cell / asu) */
    const unsigned char *heavy;   /* per peak: heavy, decided once per
                                     option at p = 1 so that the choice of
                                     p cannot move peaks out of the rule */
} AaFit;

typedef struct {
    double cost;
    double heavy_cost;            /* the part of the heavy chain (with the
                                     penalties): what p is chosen by */
    int *z;                       /* per peak: element, 0 = Q-peak */
    double *z_est;
    size_t heavy_count;
    size_t unlisted_count;
} AaSolution;

static int aa_noble(int z)
{
    return z == 2 || z == 10 || z == 18 || z == 36 || z == 54 || z == 86;
}

static int aa_is_listed(const AaFit *f, int z)
{
    size_t i;

    if (!f->restricted)
        return 1;
    for (i = 0; i < f->n_listed; ++i)
        if (f->listed[i] == z)
            return 1;
    return 0;
}

static double aa_term(int z, double estimate)
{
    double r = log((double)z / estimate);

    return r * r;
}

static int aa_nearest_listed(const AaFit *f, double estimate)
{
    int best = f->listed[0];
    size_t i;

    for (i = 1; i < f->n_listed; ++i)
        if (fabs(f->listed[i] - estimate) < fabs(best - estimate))
            best = f->listed[i];
    return best;
}

/* heavy atoms in the cell (peaks times their site multiplicity) beyond
   the UNIT card, per asymmetric unit, times the penalty */
static double aa_unit_cost(const AaFit *f, const int *z)
{
    double count[93];
    double cost = 0.0;
    size_t i;
    int e;

    if (f->unit_cell == NULL)
        return 0.0;
    memset(count, 0, sizeof(count));
    for (i = 0; i < f->n; ++i)
        if (z[i] > 0 && z[i] <= 92)
            count[z[i]] += f->multiplicity[i];
    for (e = 11; e <= 92; ++e)
        if (f->unit_cell[e] >= 0.0 && count[e] > f->unit_cell[e] + 1e-6)
            cost += f->unit_penalty * (count[e] - f->unit_cell[e]) /
                    f->n_group;
    return cost;
}

typedef struct {
    const AaFit *f;
    size_t m;                     /* heavy chain length */
    size_t chain[AA_MAX_HEAVY + 1];
    int fixed[AA_MAX_HEAVY + 1];  /* 0 = to choose, else the element */
    double est[AA_MAX_HEAVY + 1];
    int options[AA_MAX_HEAVY + 1][AA_MAX_OPTIONS];
    size_t n_options[AA_MAX_HEAVY + 1];
    int pick[AA_MAX_HEAVY + 1];
    int *z;                       /* working assignment of all peaks */
    double base;                  /* cost of the light peaks */
    double best;
    int best_pick[AA_MAX_HEAVY + 1];
    int found;
} AaSearch;

/* depth-first search over the heavy chain (decreasing integral) */
static void aa_search(AaSearch *s, size_t t, double partial)
{
    const AaFit *f = s->f;
    size_t o;

    if (partial >= s->best)
        return;
    if (t == s->m) {
        double total;
        size_t i;

        for (i = 0; i < s->m; ++i)
            s->z[s->chain[i]] = s->pick[i];
        total = partial + aa_unit_cost(f, s->z);
        if (total < s->best) {
            s->best = total;
            memcpy(s->best_pick, s->pick, sizeof(s->pick));
            s->found = 1;
        }
        return;
    }
    for (o = 0; o < s->n_options[t]; ++o) {
        int z = s->options[t][o];
        double cost;
        size_t q;
        int ok = 1;

        /* the heavy-atom rule against every stronger peak of the chain */
        for (q = 0; q < t && ok; ++q) {
            if (z > s->pick[q])
                ok = 0; /* heavier element for a smaller integral */
            else if (z == s->pick[q] &&
                     s->est[q] >= f->heavy_ratio * s->est[t])
                ok = 0; /* about double the Z: not the same element */
        }
        if (!ok)
            continue;
        cost = s->fixed[t] ? 0.0 : aa_term(z, s->est[t]);
        if (!aa_is_listed(f, z))
            cost += f->unlisted_penalty;
        s->pick[t] = z;
        aa_search(s, t + 1, partial + cost);
    }
}

static int compare_by_value_desc(const void *a, const void *b)
{
    const double *x = (const double *)a;
    const double *y = (const double *)b;

    return x[0] > y[0] ? -1 : (x[0] < y[0]);
}

/*
 * Assigns every peak for the option in f; returns 0 when no assignment
 * obeys the heavy-atom rule (out of options) or out of memory.
 */
static int aa_assign(const AaFit *f, AaSolution *out)
{
    AaSearch s;
    double *order = (double *)malloc(2 * f->n * sizeof(double));
    size_t n_order = 0;
    size_t i;
    size_t t;

    if (order == NULL)
        return 0;
    memset(&s, 0, sizeof(s));
    s.f = f;
    s.z = out->z;
    out->cost = 0.0;
    out->heavy_count = 0;
    out->unlisted_count = 0;
    for (i = 0; i < f->n; ++i) {
        double estimate = pow(f->v[i] / f->k, 1.0 / f->p);

        out->z_est[i] = estimate;
        out->z[i] = 0;
        if (!f->active[i] || !(f->v[i] > 0.0))
            continue;
        if (f->ref[i]) {
            out->z[i] = f->ref_z;
            if (f->ref_z >= f->heavy_min) {
                order[2 * n_order] = f->v[i];
                order[2 * n_order + 1] = (double)i;
                ++n_order;
            }
            continue;
        }
        if (f->heavy != NULL ? f->heavy[i] != 0 : estimate >= f->heavy_min) {
            order[2 * n_order] = f->v[i];
            order[2 * n_order + 1] = (double)i;
            ++n_order;
            continue;
        }
        /* light: the nearest listed element; too weak: a Q-peak, costed as
           the lightest element so that no option gains by losing atoms */
        if (estimate < 0.5 * f->lightest) {
            s.base += aa_term(f->lightest, estimate);
            continue;
        }
        out->z[i] = aa_nearest_listed(f, estimate);
        s.base += aa_term(out->z[i], estimate);
    }
    qsort(order, n_order, 2 * sizeof(double), compare_by_value_desc);
    /* the heavy chain: the AA_MAX_HEAVY strongest heavy peaks */
    s.m = n_order < AA_MAX_HEAVY ? n_order : AA_MAX_HEAVY;
    for (t = 0; t < s.m; ++t) {
        size_t p = (size_t)order[2 * t + 1];
        double est = out->z_est[p];
        size_t c;

        s.chain[t] = p;
        s.est[t] = est;
        if (f->ref[p]) {
            s.fixed[t] = f->ref_z;
            s.options[t][0] = f->ref_z;
            s.n_options[t] = 1;
            continue;
        }
        /* every listed element (the search and the rule pick among them) */
        for (c = 0; c < f->n_listed && s.n_options[t] < AA_MAX_OPTIONS - 2;
             ++c) {
            if (!f->restricted && fabs(f->listed[c] - est) > 3.0)
                continue; /* no SFAC list: the nearest elements only */
            s.options[t][s.n_options[t]++] = f->listed[c];
        }
        if (f->restricted) {
            /* elements the user did not list: the two nearest to the
               estimate (never H or a noble gas), at a penalty */
            int lo = (int)floor(est);
            int hi = lo + 1;
            int k;

            for (k = 0; k < 2; ++k) {
                int z = k == 0 ? lo : hi;

                while (z > 2 && (aa_noble(z) || aa_is_listed(f, z)))
                    z += k == 0 ? -1 : 1;
                if (z >= 3 && z <= 92 && !aa_noble(z) && !aa_is_listed(f, z))
                    s.options[t][s.n_options[t]++] = z;
            }
        }
        if (s.n_options[t] == 0)
            s.options[t][s.n_options[t]++] = aa_nearest_listed(f, est);
        /* sort the options heaviest first (search order) */
        for (c = 1; c < s.n_options[t]; ++c) {
            int z = s.options[t][c];
            size_t d = c;

            while (d > 0 && s.options[t][d - 1] < z) {
                s.options[t][d] = s.options[t][d - 1];
                --d;
            }
            s.options[t][d] = z;
        }
    }
    /* heavy peaks beyond the chain: the nearest listed element */
    for (t = s.m; t < n_order; ++t) {
        size_t p = (size_t)order[2 * t + 1];

        if (f->ref[p])
            continue;
        out->z[p] = aa_nearest_listed(f, out->z_est[p]);
        s.base += aa_term(out->z[p], out->z_est[p]);
    }
    free(order);
    s.best = HUGE_VAL;
    aa_search(&s, 0, s.base);
    if (!s.found)
        return 0;
    for (t = 0; t < s.m; ++t) {
        out->z[s.chain[t]] = s.best_pick[t];
        if (!f->ref[s.chain[t]])
            ++out->heavy_count;
        if (!aa_is_listed(f, s.best_pick[t]))
            ++out->unlisted_count;
    }
    out->cost = s.best;
    out->heavy_cost = s.best - s.base;
    return 1;
}

SolutionStatus assign_atoms(const StructureData *structure,
                            const PattersonPeak *peaks, size_t count,
                            const AtomAssignmentOptions *options,
                            AtomAssignmentResult *result, char *message,
                            size_t message_capacity)
{
    AtomAssignmentOptions defaults;
    AaData d;
    SymmetryOperation *ops = NULL;
    size_t n_ops = 0;
    double *values = NULL;
    unsigned char *group = NULL;
    int candidates[120];
    size_t n_candidates = 0;
    int reference_z = 0;
    size_t i;
    size_t j;
    size_t o;
    char text[256];

    memset(&d, 0, sizeof(d));
    if (structure == NULL || peaks == NULL || result == NULL || count == 0) {
        set_message(message, message_capacity,
                    "Atom assignment needs peaks with integrated density.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(result, 0, sizeof(*result));
    if (options == NULL) {
        atom_assignment_options_init(&defaults);
        options = &defaults;
    }
    if (!structure->cell.has_cell) {
        set_message(message, message_capacity,
                    "Atom assignment needs a unit cell.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }

    /* candidate elements: the SFAC list without H, else every element */
    if (structure->sfac_count != 0) {
        for (i = 0; i < structure->sfac_count; ++i) {
            int z = element_atomic_number(structure->sfac[i]);
            int seen = 0;

            for (j = 0; j < n_candidates; ++j)
                seen |= candidates[j] == z;
            if (z > 1 && !seen && n_candidates < 120)
                candidates[n_candidates++] = z;
        }
    }
    if (n_candidates == 0)
        for (i = 2; i <= 92; ++i)
            candidates[n_candidates++] = (int)i;

    result->count = count;
    result->element = (const char **)calloc(count, sizeof(char *));
    result->z_estimate = (double *)calloc(count, sizeof(double));
    result->reference = (unsigned char *)calloc(count, 1);
    result->dropped = (unsigned char *)calloc(count, 1);
    values = (double *)malloc(count * sizeof(double));
    group = (unsigned char *)calloc(count, 1);
    d.distance = (double *)malloc(count * count * sizeof(double));
    n_ops = structure->symmetry_operation_count;
    ops = (SymmetryOperation *)calloc(n_ops + 1, sizeof(*ops));
    if (result->element == NULL || result->z_estimate == NULL ||
        result->reference == NULL || result->dropped == NULL ||
        values == NULL || group == NULL || d.distance == NULL || ops == NULL)
        goto out_of_memory;
    for (o = 0; o < n_ops; ++o)
        if (!parse_symop(structure->symmetry_operations[o], &ops[o].rotation,
                         ops[o].translation)) {
            snprintf(text, sizeof(text),
                     "Cannot parse symmetry operation '%s'.",
                     structure->symmetry_operations[o]);
            set_message(message, message_capacity, text);
            free(values);
            free(group);
            free(d.distance);
            free(ops);
            atom_assignment_result_free(result);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
    /* the identity, in case the list lacks it */
    ops[n_ops].rotation.m[0][0] = ops[n_ops].rotation.m[1][1] =
        ops[n_ops].rotation.m[2][2] = 1;
    for (i = 0; i < count; ++i)
        values[i] = peaks[i].relative;

    /* shortest distances, symmetry copies included */
    for (i = 0; i < count; ++i)
        for (j = 0; j < count; ++j) {
            const double a[3] = {peaks[i].u, peaks[i].v, peaks[i].w};
            const double b[3] = {peaks[j].u, peaks[j].v, peaks[j].w};
            double best = HUGE_VAL;

            for (o = 0; o <= n_ops; ++o) {
                double image[3];
                double r;
                int k;

                for (k = 0; k < 3; ++k)
                    image[k] = ops[o].rotation.m[k][0] * b[0] +
                               ops[o].rotation.m[k][1] * b[1] +
                               ops[o].rotation.m[k][2] * b[2] +
                               ops[o].translation[k];
                r = fractional_distance(&structure->cell, a, image);
                if (r > 1e-6 && r < best)
                    best = r;
            }
            /* for i == j: the distance to the nearest symmetry copy */
            d.distance[i * count + j] = best;
        }
    d.n = count;
    d.value = values;
    d.similarity = options->similarity > 0.0 ? options->similarity : 0.20;

    /* peaks closer than min_separation: only the higher integral counts.
       Taken by decreasing integral, a peak is dropped when a peak already
       kept lies within min_separation (symmetry copies included). */
    {
        double separation =
            options->min_separation > 0.0 ? options->min_separation : 1.1;
        double *order = (double *)malloc(2 * count * sizeof(double));
        unsigned char *active = (unsigned char *)calloc(count, 1);
        size_t a;
        size_t b;

        if (order == NULL || active == NULL) {
            free(order);
            free(active);
            goto out_of_memory;
        }
        for (i = 0; i < count; ++i) {
            order[2 * i] = values[i];
            order[2 * i + 1] = (double)i;
        }
        qsort(order, count, 2 * sizeof(double), compare_peak_candidates);
        for (a = 0; a < count; ++a) {
            size_t p = (size_t)order[2 * a + 1];
            int close = 0;

            for (b = 0; b < a && !close; ++b) {
                size_t kept = (size_t)order[2 * b + 1];
                close = active[kept] &&
                        d.distance[p * count + kept] < separation;
            }
            active[p] = !close;
            result->dropped[p] = (unsigned char)close;
            result->dropped_count += (size_t)close;
        }
        free(order);
        d.active = active;
    }

    /* the scale, from the first identification that succeeds */
    if (expected(structure, 6) &&
        (result->reference_count =
             find_network(&d, options->carbon_min, options->carbon_max,
                          options->carbon_group, group)) != 0) {
        result->method = ATOM_SCALE_CARBON;
        reference_z = 6;
    } else if (structure->sfac_count != 0 && expected(structure, 5) &&
               (result->reference_count = find_network(
                    &d, options->boron_min, options->boron_max,
                    options->boron_group, group)) != 0) {
        result->method = ATOM_SCALE_BORON;
        reference_z = 5;
    } else if (expected(structure, 8) &&
               (result->reference_count = find_oxyanions(
                    &d, options->oxyanion_min, options->oxyanion_max,
                    options->oxyanion_oxygens, options->oxygen_separation,
                    group)) >= options->oxyanion_oxygens) {
        result->method = ATOM_SCALE_OXYANION;
        reference_z = 8;
    } else {
        size_t highest = 0;

        for (i = 1; i < count; ++i)
            if (d.active[i] &&
                (!d.active[highest] || values[i] > values[highest]))
                highest = i;
        memset(group, 0, count);
        group[highest] = 1;
        result->reference_count = 1;
        result->method = ATOM_SCALE_HEAVIEST;
        reference_z = 0; /* each listed element is tried (below) */
    }

    /* ---- the options: reference element x exponent p; the best wins ---- */
    {
        AaFit f;
        AaSolution trial;
        AaSolution best;
        double unit_cell[93];
        double *multiplicity = (double *)malloc(count * sizeof(double));
        int hypotheses[120];
        size_t n_hyp = 0;
        double p_min = options->exponent_min > 0.0 ? options->exponent_min
                                                   : 1.0;
        double p_max = options->exponent_max >= p_min ? options->exponent_max
                                                      : p_min;
        int n_p = (int)floor((p_max - p_min) / 0.05 + 0.5) + 1;
        double log_ref_sum = 0.0;
        double best_p = 1.0;
        double best_k = 1.0;
        int best_ref = 0;
        size_t h;
        int lightest = candidates[0];
        size_t n_group = n_ops;
        int has_identity = 0;
        double option_cost[120];
        unsigned char *heavy = NULL;

        for (o = 0; o < n_ops; ++o)
            has_identity |= ops[o].rotation.m[0][0] == 1 &&
                            ops[o].rotation.m[1][1] == 1 &&
                            ops[o].rotation.m[2][2] == 1 &&
                            ops[o].rotation.m[0][1] == 0 &&
                            ops[o].rotation.m[0][2] == 0 &&
                            ops[o].rotation.m[1][0] == 0 &&
                            ops[o].rotation.m[1][2] == 0 &&
                            ops[o].rotation.m[2][0] == 0 &&
                            ops[o].rotation.m[2][1] == 0 &&
                            fabs(ops[o].translation[0] -
                                 floor(ops[o].translation[0])) < 1e-6 &&
                            fabs(ops[o].translation[1] -
                                 floor(ops[o].translation[1])) < 1e-6 &&
                            fabs(ops[o].translation[2] -
                                 floor(ops[o].translation[2])) < 1e-6;
        if (!has_identity)
            ++n_group;
        for (i = 1; i < n_candidates; ++i)
            if (candidates[i] < lightest)
                lightest = candidates[i];
        /* UNIT: atoms of each element in the cell; each peak counts with
           its site multiplicity (n_group / site-symmetry order, the copies
           of a peak on a special position coincide) */
        for (i = 0; i <= 92; ++i)
            unit_cell[i] = -1.0;
        if (structure->has_unit && structure->unit != NULL)
            for (i = 0; i < structure->sfac_count; ++i) {
                int z = element_atomic_number(structure->sfac[i]);

                if (z > 0 && z <= 92)
                    unit_cell[z] = structure->unit[i];
            }
        for (i = 0; i < count; ++i) {
            const double a[3] = {peaks[i].u, peaks[i].v, peaks[i].w};
            size_t order = 0;

            for (o = 0; o <= n_ops; ++o) {
                double image[3];
                int c;

                if (o == n_ops && has_identity)
                    continue; /* the appended identity is in the list */
                for (c = 0; c < 3; ++c)
                    image[c] = ops[o].rotation.m[c][0] * a[0] +
                               ops[o].rotation.m[c][1] * a[1] +
                               ops[o].rotation.m[c][2] * a[2] +
                               ops[o].translation[c];
                if (fractional_distance(&structure->cell, a, image) < 0.3)
                    ++order;
            }
            multiplicity[i] = (double)n_group / (double)(order ? order : 1);
        }
        if (n_p < 1)
            n_p = 1;
        if (result->method == ATOM_SCALE_HEAVIEST) {
            if (structure->sfac_count == 0)
                hypotheses[n_hyp++] = 6; /* no element list: assume C */
            else
                for (i = 0; i < n_candidates; ++i)
                    hypotheses[n_hyp++] = candidates[i];
        } else {
            hypotheses[n_hyp++] = reference_z;
        }
        for (h = 1; h < n_hyp; ++h) { /* heaviest first (tie-break order) */
            int z = hypotheses[h];
            size_t q = h;

            while (q > 0 && hypotheses[q - 1] < z) {
                hypotheses[q] = hypotheses[q - 1];
                --q;
            }
            hypotheses[q] = z;
        }
        for (i = 0; i < count; ++i)
            if (group[i])
                log_ref_sum += log(values[i]);
        memset(&f, 0, sizeof(f));
        f.n = count;
        f.v = values;
        f.active = d.active;
        f.ref = group;
        f.listed = candidates;
        f.n_listed = n_candidates;
        f.restricted = structure->sfac_count != 0;
        f.lightest = lightest;
        f.heavy_min = options->heavy_min_z > 0.0 ? options->heavy_min_z : 10.5;
        f.heavy_ratio = options->heavy_ratio > 1.0 ? options->heavy_ratio : 1.6;
        f.unlisted_penalty = options->unlisted_penalty >= 0.0
                                 ? options->unlisted_penalty
                                 : 1.0;
        f.unit_penalty = options->unit_penalty >= 0.0 ? options->unit_penalty
                                                      : 0.5;
        f.unit_cell = structure->has_unit ? unit_cell : NULL;
        f.multiplicity = multiplicity;
        f.n_group = (double)n_group;
        trial.z = (int *)malloc(count * sizeof(int));
        trial.z_est = (double *)malloc(count * sizeof(double));
        best.z = (int *)malloc(count * sizeof(int));
        best.z_est = (double *)malloc(count * sizeof(double));
        heavy = (unsigned char *)calloc(count, 1);
        best.cost = HUGE_VAL;
        best.heavy_count = best.unlisted_count = 0;
        if (trial.z == NULL || trial.z_est == NULL || best.z == NULL ||
            best.z_est == NULL || heavy == NULL || multiplicity == NULL) {
            free(trial.z);
            free(trial.z_est);
            free(best.z);
            free(best.z_est);
            free(heavy);
            free(multiplicity);
            goto out_of_memory;
        }
        /*
         * The exponent p is identifiable only with a light reference (a
         * carbon network, boron cage or oxyanion oxygens) and heavy peaks
         * to compare it with; it is then chosen by the fit of the heavy
         * peaks alone, so that the light ones cannot bend it.  With the
         * highest peak as the reference (one anchor) p stays 1.
         */
        for (h = 0; h < n_hyp; ++h) {
            double key_best = HUGE_VAL;
            double hyp_cost = HUGE_VAL;
            int fit_p;
            int k;

            f.ref_z = hypotheses[h];
            f.p = 1.0;
            f.k = exp(log_ref_sum / (double)result->reference_count) /
                  (double)f.ref_z;
            /* the heavy peaks of this option, from the linear estimate */
            {
                int any_heavy = 0;

                for (i = 0; i < count; ++i) {
                    heavy[i] = d.active[i] && !group[i] &&
                               values[i] / f.k >= f.heavy_min;
                    any_heavy |= heavy[i];
                }
                f.heavy = heavy;
                fit_p = result->method != ATOM_SCALE_HEAVIEST && any_heavy;
            }
            /* the best p of this option, kept in `chosen` */
            {
                AaSolution chosen;
                double chosen_p = 1.0;
                double chosen_k = f.k;

                chosen.z = (int *)malloc(count * sizeof(int));
                chosen.z_est = (double *)malloc(count * sizeof(double));
                if (chosen.z == NULL || chosen.z_est == NULL) {
                    free(chosen.z);
                    free(chosen.z_est);
                    free(heavy);
                    free(multiplicity);
                    free(trial.z);
                    free(trial.z_est);
                    free(best.z);
                    free(best.z_est);
                    goto out_of_memory;
                }
                for (k = 0; k < (fit_p ? n_p : 1); ++k) {
                    double key;

                    f.p = fit_p ? p_min + 0.05 * k : 1.0;
                    f.k = exp(log_ref_sum / (double)result->reference_count -
                              f.p * log((double)f.ref_z));
                    ++result->options_tried;
                    if (!aa_assign(&f, &trial))
                        continue;
                    /* p by the heavy peaks; ties: the p nearest to 1 */
                    key = trial.heavy_cost + 1e-3 * (f.p - 1.0);
                    if (key < key_best) {
                        int *zt = chosen.z;
                        double *et = chosen.z_est;

                        key_best = key;
                        chosen.z = trial.z;
                        chosen.z_est = trial.z_est;
                        trial.z = zt;
                        trial.z_est = et;
                        chosen.cost = trial.cost;
                        chosen.heavy_count = trial.heavy_count;
                        chosen.unlisted_count = trial.unlisted_count;
                        chosen_p = f.p;
                        chosen_k = f.k;
                    }
                }
                /* options compared by the total cost; the heaviest
                   element first when they tie */
                if (key_best < HUGE_VAL)
                    hyp_cost = chosen.cost + 1e-3 * (double)h;
                if (hyp_cost < best.cost) {
                    int *zt = best.z;
                    double *et = best.z_est;

                    best.z = chosen.z;
                    best.z_est = chosen.z_est;
                    chosen.z = zt;
                    chosen.z_est = et;
                    best.cost = hyp_cost;
                    best.heavy_count = chosen.heavy_count;
                    best.unlisted_count = chosen.unlisted_count;
                    best_p = chosen_p;
                    best_k = chosen_k;
                    best_ref = f.ref_z;
                }
                free(chosen.z);
                free(chosen.z_est);
            }
            if (h < 120)
                option_cost[h] = hyp_cost;
        }
        if (best.cost == HUGE_VAL) {
            /* nothing obeys the rule (cannot happen with unlisted
               elements allowed): plain nearest element, p = 1 */
            best_ref = hypotheses[0];
            best_p = 1.0;
            best_k = exp(log_ref_sum / (double)result->reference_count) /
                     (double)best_ref;
            for (i = 0; i < count; ++i) {
                best.z_est[i] = values[i] / best_k;
                best.z[i] = group[i] ? best_ref
                            : d.active[i] && best.z_est[i] >= 0.5 * lightest
                                ? aa_nearest_listed(&f, best.z_est[i])
                                : 0;
            }
        }
        reference_z = best_ref;
        result->reference_z = best_ref;
        result->exponent = best_p;
        result->k = best_k;
        result->scale = best_k > 0.0 ? 1.0 / best_k : 0.0;
        result->heavy_count = best.heavy_count;
        result->unlisted_count = best.unlisted_count;
        for (i = 0; i < count; ++i) {
            result->z_estimate[i] = best.z_est[i];
            result->reference[i] = group[i];
            if (result->dropped[i] || best.z[i] <= 0)
                continue; /* too close to a stronger peak, or too weak */
            result->element[i] = element_symbol_from_number(best.z[i]);
        }
        if (options->verbose && n_hyp > 1) {
            printf("Atom identification options (highest peak as each "
                   "listed element)\n");
            for (h = 0; h < n_hyp && h < 120; ++h)
                if (option_cost[h] < HUGE_VAL)
                    printf("    %-2s cost %8.3f%s\n",
                           element_symbol_from_number(hypotheses[h]),
                           option_cost[h],
                           hypotheses[h] == best_ref ? "  <- chosen" : "");
        }
        free(trial.z);
        free(trial.z_est);
        free(best.z);
        free(best.z_est);
        free(heavy);
        free(multiplicity);
    }

    if (options->verbose) {
        printf("Atom identification\n");
        printf("  Scale from            : %s (%lu peaks, Z = %d), "
               "similarity %.0f %%\n",
               atom_assignment_method_name(result->method),
               (unsigned long)result->reference_count, reference_z,
               100.0 * d.similarity);
        printf("  Proportionality       : integral = %.4g x Z^%.2f "
               "(%lu options tried)\n",
               result->k, result->exponent,
               (unsigned long)result->options_tried);
        printf("  Heavy atoms           : %lu peaks under the rule (Z ratio "
               ">= %.2f -> different elements)\n",
               (unsigned long)result->heavy_count,
               options->heavy_ratio > 1.0 ? options->heavy_ratio : 1.6);
        if (result->unlisted_count)
            printf("  Not in SFAC           : %lu atoms given an element "
                   "the input does not list\n",
                   (unsigned long)result->unlisted_count);
        printf("  Close peaks           : %lu dropped (within %.2f A of a "
               "stronger peak)\n",
               (unsigned long)result->dropped_count,
               options->min_separation > 0.0 ? options->min_separation : 1.1);
        printf("    %4s %8s %8s %9s %7s\n", "peak", "integral", "Z(est)",
               "element", "");
        for (i = 0; i < count; ++i)
            printf("    %4lu %8.4f %8.2f %9s %s\n", (unsigned long)(i + 1),
                   values[i], result->z_estimate[i],
                   result->element[i] != NULL ? result->element[i] : "Q",
                   result->dropped[i]     ? "(dropped: too close to a "
                                            "stronger peak)"
                   : result->reference[i] ? "(scale)"
                                          : "");
        fflush(stdout);
    }
    snprintf(text, sizeof(text),
             "Atoms identified: scale from %s (%lu peaks), integral = %.4g "
             "x Z^%.2f.",
             atom_assignment_method_name(result->method),
             (unsigned long)result->reference_count, result->k,
             result->exponent);
    set_message(message, message_capacity, text);
    free(values);
    free(group);
    free(d.distance);
    free((void *)d.active);
    free(ops);
    return SOLUTION_STATUS_OK;

out_of_memory:
    free(values);
    free(group);
    free(d.distance);
    free((void *)d.active);
    free(ops);
    atom_assignment_result_free(result);
    set_message(message, message_capacity,
                "Out of memory during atom identification.");
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}

SolutionStatus write_atoms_res(const char *path,
                               const StructureData *structure,
                               const PattersonPeak *peaks,
                               const AtomAssignmentResult *atoms,
                               const char *title, const char *const *remarks)
{
    const char **symm = NULL;
    const char *sfac[120];
    double unit[120];
    size_t n_sfac = 0;
    size_t symm_count;
    size_t n_group;
    size_t z_formula;
    double in_asu[120];
    size_t counter[120];
    int latt;
    size_t i;
    size_t s;
    size_t q = 0;
    FILE *file;
    const UnitCell *cell;

    if (path == NULL || structure == NULL || peaks == NULL || atoms == NULL ||
        !structure->cell.has_cell)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    cell = &structure->cell;
    symm = (const char **)calloc(structure->symmetry_operation_count + 1,
                                 sizeof(char *));
    if (symm == NULL)
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    symm_count = structure_shelx_symmetry(structure, &latt, symm);
    n_group = structure->symmetry_operation_count != 0
                  ? structure->symmetry_operation_count
                  : 1;

    /* SFAC: the input list (then any element the assignment had to add
       outside it), else the assigned elements (C first, then Z) */
    if (structure->sfac_count != 0) {
        for (i = 0; i < structure->sfac_count && n_sfac < 120; ++i)
            sfac[n_sfac++] = element_symbol_canonical(structure->sfac[i]);
        for (i = 0; i < atoms->count && n_sfac < 120; ++i) {
            size_t t;
            int present = 0;

            if (atoms->element[i] == NULL)
                continue;
            for (t = 0; t < n_sfac && !present; ++t)
                present = strcmp(atoms->element[i], sfac[t]) == 0;
            if (!present)
                sfac[n_sfac++] = atoms->element[i];
        }
    } else {
        int order[119];
        int n_order = 0;
        int z;
        int k;

        order[n_order++] = 6; /* C first, then by atomic number */
        for (z = 1; z <= 118; ++z)
            if (z != 6)
                order[n_order++] = z;
        for (k = 0; k < n_order; ++k) {
            for (i = 0; i < atoms->count; ++i)
                if (atoms->element[i] != NULL &&
                    element_atomic_number(atoms->element[i]) == order[k]) {
                    sfac[n_sfac++] = element_symbol_from_number(order[k]);
                    break;
                }
        }
        if (n_sfac == 0)
            sfac[n_sfac++] = "C";
    }
    for (s = 0; s < n_sfac; ++s) {
        counter[s] = 0;
        unit[s] = 0.0;
        in_asu[s] = 0.0;
    }
    /* atoms of each element in the asymmetric unit, each at its site
       occupancy (an atom on a mirror counts 1/2), and in the cell */
    for (i = 0; i < atoms->count; ++i)
        for (s = 0; s < n_sfac; ++s)
            if (atoms->element[i] != NULL &&
                strcmp(atoms->element[i], sfac[s]) == 0) {
                double occupancy = atoms->occupancy != NULL &&
                                           atoms->occupancy[i] > 0.0
                                       ? atoms->occupancy[i]
                                       : 1.0;

                in_asu[s] += occupancy;
                unit[s] += occupancy * (double)n_group;
            }
    /* Z: the cell holds n_group asymmetric units; the formula unit is the
       smallest multiple k of the asymmetric unit with whole numbers of
       atoms (Mo 1/2 C 4 O 5/2 -> k = 2: Mo C8 O5), Z = n_group / k */
    z_formula = n_group;
    {
        size_t k;

        for (k = 1; k <= n_group; ++k) {
            int whole = n_group % k == 0;

            for (s = 0; s < n_sfac && whole; ++s)
                whole = fabs(k * in_asu[s] - floor(k * in_asu[s] + 0.5)) <
                        0.02;
            if (whole) {
                z_formula = n_group / k;
                break;
            }
        }
    }
    if (structure->sfac_count != 0 && structure->has_unit)
        for (s = 0; s < structure->sfac_count && s < n_sfac; ++s)
            unit[s] = structure->unit[s];

    file = fopen(path, "w");
    if (file == NULL) {
        free((void *)symm);
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    write_shelx_text(file, "TITL",
                     title != NULL ? title : "JardIN solution");
    for (i = 0; remarks != NULL && remarks[i] != NULL; ++i)
        write_shelx_text(file, "REM", remarks[i]);
    fprintf(file, "CELL %.5f %.4f %.4f %.4f %.3f %.3f %.3f\n",
            cell->wavelength > 0.0 ? cell->wavelength : 0.71073, cell->a,
            cell->b, cell->c, cell->alpha, cell->beta, cell->gamma);
    fprintf(file, "ZERR %lu 0 0 0 0 0 0\n", (unsigned long)z_formula);
    fprintf(file, "LATT %d\n", latt);
    for (i = 0; i < symm_count; ++i)
        fprintf(file, "SYMM %s\n", symm[i]);
    fprintf(file, "SFAC");
    for (s = 0; s < n_sfac; ++s)
        fprintf(file, " %s", sfac[s]);
    fprintf(file, "\nUNIT");
    for (s = 0; s < n_sfac; ++s)
        fprintf(file, " %g", unit[s] > 0.0 ? unit[s] : 1.0);
    fprintf(file, "\n\nL.S. 0\nFMAP 2\nPLAN 20\n");
    if (JARDIN_WGHT_B != 0.0)
        fprintf(file, "WGHT %10.6f %10.6f\n", JARDIN_WGHT_A, JARDIN_WGHT_B);
    else
        fprintf(file, "WGHT %10.6f\n", JARDIN_WGHT_A);
    fprintf(file, "FVAR 1.00000\n\n");
    for (i = 0; i < atoms->count; ++i) {
        char label[16];

        if (atoms->element[i] == NULL)
            continue;
        for (s = 0; s < n_sfac; ++s)
            if (strcmp(atoms->element[i], sfac[s]) == 0)
                break;
        if (s == n_sfac)
            continue; /* not in SFAC: written as a Q-peak below */
        snprintf(label, sizeof(label), "%s%lu", sfac[s],
                 (unsigned long)++counter[s]);
        fprintf(file, "%-6s %2lu %9.5f %9.5f %9.5f %10.5f %7.5f\n", label,
                (unsigned long)(s + 1), peaks[i].u, peaks[i].v, peaks[i].w,
                atoms->occupancy != NULL && atoms->occupancy[i] > 0.0
                    ? 10.0 + atoms->occupancy[i]
                    : 11.0,
                atoms->u_iso != NULL ? atoms->u_iso[i] : 0.05);
    }
    /* the unassigned peaks after END, as SHELXL lists them: shown by
       Olex2 and the like, not part of the model a refinement reads */
    fprintf(file, "\nHKLF 4\n\nEND\n\n");
    for (i = 0; i < atoms->count; ++i) {
        int listed = 0;

        if (atoms->killed != NULL && atoms->killed[i])
            continue; /* killed by the refinement */
        if (atoms->element[i] != NULL)
            for (s = 0; s < n_sfac && !listed; ++s)
                listed = strcmp(atoms->element[i], sfac[s]) == 0;
        if (listed)
            continue;
        fprintf(file, "Q%-5lu  1 %9.5f %9.5f %9.5f %10.5f %7.5f %10.4f\n",
                (unsigned long)++q, peaks[i].u, peaks[i].v, peaks[i].w, 11.0,
                0.05, peaks[i].relative);
    }
    free((void *)symm);
    return fclose(file) == 0 ? SOLUTION_STATUS_OK
                             : SOLUTION_STATUS_INVALID_ARGUMENT;
}
