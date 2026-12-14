/*
 * Fast Fourier transforms of the maps.
 *
 * Self-sorting (Stockham) mixed-radix FFT with precomputed twiddle factors
 * and explicit radix-2, 3, 4 and 5 butterflies (any other prime factor
 * goes through a generic butterfly).  The same code transforms many lines
 * at once: a batch of B transforms stored interleaved, x[b + B j], is done
 * by starting the stride at B, so the innermost loop always runs over
 * contiguous memory:
 *   axis u: one line at a time (contiguous);
 *   axis v: each w-plane is n_u interleaved lines;
 *   axis w: the whole map is n_u n_v interleaved lines.
 *
 * fft_3d_r2c / fft_3d_c2r transform real maps.  Two real lines go through
 * one complex FFT along u, and only the half spectrum k_u = 0..n_u/2 is
 * transformed along v and w (the rest follows from F(-h) = conj F(h)), so
 * they need about half the work of fft_3d.
 */
#include "jardin.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define FFT_PI 3.14159265358979323846
#define FFT_MAX_STAGES 64

typedef struct {
    size_t n;
    size_t stages;
    size_t radix[FFT_MAX_STAGES];
    size_t offset[FFT_MAX_STAGES]; /* stage twiddles in `twiddle` */
    size_t roots[FFT_MAX_STAGES];  /* generic stages: their p roots of unity
                                      in `twiddle` (else unused) */
    Complex *twiddle;
} FftPlan;

static void plan_free(FftPlan *plan)
{
    free(plan->twiddle);
    memset(plan, 0, sizeof(*plan));
}

static int plan_init(FftPlan *plan, size_t n, int sign);

/* FftWorkspace.opaque: what repeated transforms of one size reuse */
#define FFT_CACHED_PLANS 8
typedef struct {
    Complex *work;
    size_t work_size;
    Complex *line;
    size_t line_size;
    FftPlan plan[FFT_CACHED_PLANS];
    int sign[FFT_CACHED_PLANS];
    size_t n_plans;
    size_t next;              /* the slot replaced when all are taken */
} FftCache;

static FftCache *cache_of(FftWorkspace *ws)
{
    if (ws->opaque == NULL)
        ws->opaque = calloc(1, sizeof(FftCache));
    return (FftCache *)ws->opaque;
}

void fft_workspace_free(FftWorkspace *ws)
{
    FftCache *c;
    size_t i;

    if (ws == NULL || ws->opaque == NULL)
        return;
    c = (FftCache *)ws->opaque;
    for (i = 0; i < c->n_plans; ++i)
        plan_free(&c->plan[i]);
    free(c->work);
    free(c->line);
    free(c);
    ws->opaque = NULL;
}

/* buffers of at least `size` entries, kept for the next call */
static Complex *cache_buffer(Complex **buffer, size_t *have, size_t size)
{
    if (size == 0)
        size = 1;
    if (*have < size) {
        Complex *grown = (Complex *)realloc(*buffer, size * sizeof(Complex));

        if (grown == NULL)
            return NULL;
        *buffer = grown;
        *have = size;
    }
    return *buffer;
}

/* the plan of length n and sign, built once */
static const FftPlan *cache_plan(FftCache *c, size_t n, int sign)
{
    size_t i;
    FftPlan fresh;

    for (i = 0; i < c->n_plans; ++i)
        if (c->plan[i].n == n && c->sign[i] == sign)
            return &c->plan[i];
    if (!plan_init(&fresh, n, sign))
        return NULL;
    if (c->n_plans < FFT_CACHED_PLANS) {
        i = c->n_plans++;
    } else {
        i = c->next;
        c->next = (c->next + 1) % FFT_CACHED_PLANS;
        plan_free(&c->plan[i]);
    }
    c->plan[i] = fresh;
    c->sign[i] = sign;
    return &c->plan[i];
}

static Complex unit(int sign, size_t k, size_t n)
{
    Complex c;
    double angle = sign * 2.0 * FFT_PI * (double)k / (double)n;

    c.re = cos(angle);
    c.im = sin(angle);
    return c;
}

/* Factors n (4s first, then 2, 3, 5, other primes) and stores the
   twiddles w^(i t) of every stage (w = exp(sign 2 pi i / length)). */
static int plan_init(FftPlan *plan, size_t n, int sign)
{
    size_t rest = n;
    size_t total = 0;
    size_t length;
    size_t s;

    memset(plan, 0, sizeof(*plan));
    plan->n = n;
    while (rest > 1) {
        size_t p;

        if (plan->stages == FFT_MAX_STAGES)
            return 0;
        if (rest % 4 == 0)
            p = 4;
        else if (rest % 2 == 0)
            p = 2;
        else if (rest % 3 == 0)
            p = 3;
        else if (rest % 5 == 0)
            p = 5;
        else {
            for (p = 7; p * p <= rest && rest % p != 0; p += 2)
                ;
            if (p * p > rest)
                p = rest;
        }
        plan->radix[plan->stages++] = p;
        rest /= p;
    }
    length = n;
    for (s = 0; s < plan->stages; ++s) {
        plan->offset[s] = total;
        total += length; /* m * p twiddles */
        if (plan->radix[s] > 5) {
            plan->roots[s] = total;
            total += plan->radix[s];
        }
        length /= plan->radix[s];
    }
    plan->twiddle = (Complex *)malloc((total ? total : 1) * sizeof(Complex));
    if (plan->twiddle == NULL)
        return 0;
    length = n;
    for (s = 0; s < plan->stages; ++s) {
        size_t p = plan->radix[s];
        size_t m = length / p;
        size_t i, t;
        Complex *tw = plan->twiddle + plan->offset[s];

        for (i = 0; i < m; ++i)
            for (t = 0; t < p; ++t)
                tw[i * p + t] = unit(sign, (i * t) % length, length);
        if (p > 5)
            for (t = 0; t < p; ++t)
                plan->twiddle[plan->roots[s] + t] = unit(sign, t, p);
        length = m;
    }
    return 1;
}

static inline Complex cmul(Complex a, Complex b)
{
    Complex c;

    c.re = a.re * b.re - a.im * b.im;
    c.im = a.re * b.im + a.im * b.re;
    return c;
}

/*
 * One Stockham stage, decimation in frequency: sequences of length
 * `length` = m p, stride s.  For i < m, q < s:
 *   a_r = x[q + s (i + r m)],  b_t = sum_r a_r omega_p^(r t),
 *   y[q + s (p i + t)] = b_t w^(i t).
 */
static void stage(const FftPlan *plan, size_t k, int sign, size_t m,
                  size_t s, const Complex *x, Complex *y)
{
    size_t p = plan->radix[k];
    const Complex *tw = plan->twiddle + plan->offset[k];
    size_t i, q;

    if (p == 2) {
        for (i = 0; i < m; ++i) {
            const Complex w1 = tw[i * 2 + 1];
            const Complex *x0 = x + s * i, *x1 = x + s * (i + m);
            Complex *y0 = y + s * (2 * i), *y1 = y + s * (2 * i + 1);

            for (q = 0; q < s; ++q) {
                Complex a0 = x0[q], a1 = x1[q], d;

                y0[q].re = a0.re + a1.re;
                y0[q].im = a0.im + a1.im;
                d.re = a0.re - a1.re;
                d.im = a0.im - a1.im;
                y1[q] = cmul(d, w1);
            }
        }
    } else if (p == 4) {
        for (i = 0; i < m; ++i) {
            const Complex w1 = tw[i * 4 + 1], w2 = tw[i * 4 + 2],
                          w3 = tw[i * 4 + 3];
            const Complex *x0 = x + s * i, *x1 = x + s * (i + m),
                          *x2 = x + s * (i + 2 * m), *x3 = x + s * (i + 3 * m);
            Complex *y0 = y + s * (4 * i), *y1 = y + s * (4 * i + 1),
                    *y2 = y + s * (4 * i + 2), *y3 = y + s * (4 * i + 3);

            for (q = 0; q < s; ++q) {
                Complex a0 = x0[q], a1 = x1[q], a2 = x2[q], a3 = x3[q];
                Complex s02, d02, s13, d13, r, b;

                s02.re = a0.re + a2.re; s02.im = a0.im + a2.im;
                d02.re = a0.re - a2.re; d02.im = a0.im - a2.im;
                s13.re = a1.re + a3.re; s13.im = a1.im + a3.im;
                d13.re = a1.re - a3.re; d13.im = a1.im - a3.im;
                /* r = omega_4 d13 = sign i d13 */
                r.re = -sign * d13.im;
                r.im = sign * d13.re;
                y0[q].re = s02.re + s13.re;
                y0[q].im = s02.im + s13.im;
                b.re = d02.re + r.re; b.im = d02.im + r.im;
                y1[q] = cmul(b, w1);
                b.re = s02.re - s13.re; b.im = s02.im - s13.im;
                y2[q] = cmul(b, w2);
                b.re = d02.re - r.re; b.im = d02.im - r.im;
                y3[q] = cmul(b, w3);
            }
        }
    } else if (p == 3) {
        const double h = sign * 0.86602540378443864676; /* sign sqrt(3)/2 */

        for (i = 0; i < m; ++i) {
            const Complex w1 = tw[i * 3 + 1], w2 = tw[i * 3 + 2];
            const Complex *x0 = x + s * i, *x1 = x + s * (i + m),
                          *x2 = x + s * (i + 2 * m);
            Complex *y0 = y + s * (3 * i), *y1 = y + s * (3 * i + 1),
                    *y2 = y + s * (3 * i + 2);

            for (q = 0; q < s; ++q) {
                Complex a0 = x0[q], a1 = x1[q], a2 = x2[q];
                Complex t1, t2, t3, b;

                t1.re = a1.re + a2.re; t1.im = a1.im + a2.im;
                t2.re = a0.re - 0.5 * t1.re; t2.im = a0.im - 0.5 * t1.im;
                /* t3 = i sign sqrt(3)/2 (a1 - a2) */
                t3.re = -h * (a1.im - a2.im);
                t3.im = h * (a1.re - a2.re);
                y0[q].re = a0.re + t1.re;
                y0[q].im = a0.im + t1.im;
                b.re = t2.re + t3.re; b.im = t2.im + t3.im;
                y1[q] = cmul(b, w1);
                b.re = t2.re - t3.re; b.im = t2.im - t3.im;
                y2[q] = cmul(b, w2);
            }
        }
    } else if (p == 5) {
        const double c1 = 0.30901699437494742410;  /* cos(2 pi/5) */
        const double c2 = -0.80901699437494742410; /* cos(4 pi/5) */
        const double s1 = sign * 0.95105651629515357212; /* sin(2 pi/5) */
        const double s2 = sign * 0.58778525229247312917; /* sin(4 pi/5) */

        for (i = 0; i < m; ++i) {
            const Complex w1 = tw[i * 5 + 1], w2 = tw[i * 5 + 2],
                          w3 = tw[i * 5 + 3], w4 = tw[i * 5 + 4];
            const Complex *x0 = x + s * i, *x1 = x + s * (i + m),
                          *x2 = x + s * (i + 2 * m), *x3 = x + s * (i + 3 * m),
                          *x4 = x + s * (i + 4 * m);
            Complex *y0 = y + s * (5 * i), *y1 = y + s * (5 * i + 1),
                    *y2 = y + s * (5 * i + 2), *y3 = y + s * (5 * i + 3),
                    *y4 = y + s * (5 * i + 4);

            for (q = 0; q < s; ++q) {
                Complex a0 = x0[q], a1 = x1[q], a2 = x2[q], a3 = x3[q],
                        a4 = x4[q];
                Complex t1, t2, t3, t4, r1, r2, i1, i2, b;

                t1.re = a1.re + a4.re; t1.im = a1.im + a4.im;
                t2.re = a2.re + a3.re; t2.im = a2.im + a3.im;
                t3.re = a1.re - a4.re; t3.im = a1.im - a4.im;
                t4.re = a2.re - a3.re; t4.im = a2.im - a3.im;
                r1.re = a0.re + c1 * t1.re + c2 * t2.re;
                r1.im = a0.im + c1 * t1.im + c2 * t2.im;
                r2.re = a0.re + c2 * t1.re + c1 * t2.re;
                r2.im = a0.im + c2 * t1.im + c1 * t2.im;
                /* i1 = i (s1 t3 + s2 t4), i2 = i (s2 t3 - s1 t4) */
                i1.re = -(s1 * t3.im + s2 * t4.im);
                i1.im = s1 * t3.re + s2 * t4.re;
                i2.re = -(s2 * t3.im - s1 * t4.im);
                i2.im = s2 * t3.re - s1 * t4.re;
                y0[q].re = a0.re + t1.re + t2.re;
                y0[q].im = a0.im + t1.im + t2.im;
                b.re = r1.re + i1.re; b.im = r1.im + i1.im;
                y1[q] = cmul(b, w1);
                b.re = r2.re + i2.re; b.im = r2.im + i2.im;
                y2[q] = cmul(b, w2);
                b.re = r2.re - i2.re; b.im = r2.im - i2.im;
                y3[q] = cmul(b, w3);
                b.re = r1.re - i1.re; b.im = r1.im - i1.im;
                y4[q] = cmul(b, w4);
            }
        }
    } else {
        /* generic prime radix */
        const Complex *root = plan->twiddle + plan->roots[k];
        size_t r, t;

        for (i = 0; i < m; ++i)
            for (q = 0; q < s; ++q)
                for (t = 0; t < p; ++t) {
                    Complex sum = {0.0, 0.0};

                    for (r = 0; r < p; ++r) {
                        Complex v = cmul(x[q + s * (i + r * m)],
                                         root[(r * t) % p]);
                        sum.re += v.re;
                        sum.im += v.im;
                    }
                    y[q + s * (p * i + t)] = cmul(sum, tw[i * p + t]);
                }
    }
}

/*
 * `batch` interleaved transforms of length plan->n: data[b + batch j].
 * work holds the same number of entries; the result ends in data.
 */
static void fft_batch(const FftPlan *plan, int sign, Complex *data,
                      Complex *work, size_t batch)
{
    Complex *x = data;
    Complex *y = work;
    size_t length = plan->n;
    size_t s = batch;
    size_t k;

    for (k = 0; k < plan->stages; ++k) {
        size_t m = length / plan->radix[k];
        Complex *swap;

        stage(plan, k, sign, m, s, x, y);
        swap = x;
        x = y;
        y = swap;
        s *= plan->radix[k];
        length = m;
    }
    if (x != data)
        memcpy(data, x, plan->n * batch * sizeof(Complex));
}

/* Transforms along v (per w-plane) and w of an array whose u extent is nu
   (n0 for fft_3d, the half spectrum n0/2+1 for the real transforms). */
static int fft_axes_vw(Complex *data, size_t nu, size_t nv, size_t nw,
                       int sign, Complex *work, FftCache *c)
{
    size_t plane = nu * nv;
    size_t z;

    if (nv > 1) {
        const FftPlan *plan = cache_plan(c, nv, sign);

        if (plan == NULL)
            return 0;
        for (z = 0; z < nw; ++z)
            fft_batch(plan, sign, data + plane * z, work, nu);
    }
    if (nw > 1) {
        const FftPlan *plan = cache_plan(c, nw, sign);

        if (plan == NULL)
            return 0;
        fft_batch(plan, sign, data, work, plane);
    }
    return 1;
}

/* In-place 3-D DFT with exponent sign*2*pi*i; data is u-fastest. */
int fft_3d(Complex *data, const size_t grid[3], int sign)
{
    FftWorkspace ws = {NULL};
    FftCache *c = cache_of(&ws);
    size_t total = grid[0] * grid[1] * grid[2];
    Complex *work;
    int ok = 1;

    if (c == NULL)
        return 0;
    work = cache_buffer(&c->work, &c->work_size, total);
    if (work == NULL) {
        fft_workspace_free(&ws);
        return 0;
    }
    if (grid[0] > 1) {
        const FftPlan *plan = cache_plan(c, grid[0], sign);
        size_t line;

        ok = plan != NULL;
        for (line = 0; ok && line < grid[1] * grid[2]; ++line)
            fft_batch(plan, sign, data + grid[0] * line, work, 1);
    }
    if (ok)
        ok = fft_axes_vw(data, grid[0], grid[1], grid[2], sign, work, c);
    fft_workspace_free(&ws);
    return ok;
}

/*
 * Real map -> half spectrum: out[k + h0 (k1 + n1 k2)], k = 0..n0/2,
 * h0 = n0/2 + 1, equal to fft_3d of the map (as complex) at those points.
 */
int fft_3d_r2c(const double *in, Complex *out, const size_t grid[3],
               int sign)
{
    FftWorkspace ws = {NULL};
    int ok = fft_3d_r2c_ws(in, out, grid, sign, &ws);

    fft_workspace_free(&ws);
    return ok;
}

int fft_3d_r2c_ws(const double *in, Complex *out, const size_t grid[3],
                  int sign, FftWorkspace *ws)
{
    size_t n0 = grid[0], n1 = grid[1], n2 = grid[2];
    size_t h0 = n0 / 2 + 1;
    size_t lines = n1 * n2;
    size_t half_total = h0 * lines;
    FftCache *c = cache_of(ws);
    Complex *line;
    Complex *work;
    const FftPlan *plan;
    size_t l, k;

    if (c == NULL)
        return 0;
    line = cache_buffer(&c->line, &c->line_size, 2 * n0);
    work = cache_buffer(&c->work, &c->work_size, half_total);
    plan = cache_plan(c, n0, sign);
    if (line == NULL || work == NULL || plan == NULL)
        return 0;
    /* along u: two real lines a, b as z = a + i b */
    for (l = 0; l < lines; l += 2) {
        const double *a = in + n0 * l;
        const double *b = l + 1 < lines ? in + n0 * (l + 1) : NULL;
        Complex *oa = out + h0 * l;
        Complex *ob = b != NULL ? out + h0 * (l + 1) : NULL;

        for (k = 0; k < n0; ++k) {
            line[k].re = a[k];
            line[k].im = b != NULL ? b[k] : 0.0;
        }
        fft_batch(plan, sign, line, line + n0, 1);
        for (k = 0; k < h0; ++k) {
            Complex z = line[k];
            Complex c = line[(n0 - k) % n0]; /* its conjugate partner */

            /* A = (Z_k + conj Z_-k)/2, B = (Z_k - conj Z_-k)/(2i) */
            oa[k].re = 0.5 * (z.re + c.re);
            oa[k].im = 0.5 * (z.im - c.im);
            if (ob != NULL) {
                ob[k].re = 0.5 * (z.im + c.im);
                ob[k].im = -0.5 * (z.re - c.re);
            }
        }
    }
    return fft_axes_vw(out, h0, n1, n2, sign, work, c);
}

/*
 * Half spectrum (layout of fft_3d_r2c, Hermitian: F(-h) = conj F(h)) ->
 * real map: the real part of fft_3d of the full spectrum.  `in` is used as
 * work space and changed.
 */
int fft_3d_c2r(Complex *in, double *out, const size_t grid[3], int sign)
{
    FftWorkspace ws = {NULL};
    int ok = fft_3d_c2r_ws(in, out, grid, sign, &ws);

    fft_workspace_free(&ws);
    return ok;
}

int fft_3d_c2r_ws(Complex *in, double *out, const size_t grid[3], int sign,
                  FftWorkspace *ws)
{
    size_t n0 = grid[0], n1 = grid[1], n2 = grid[2];
    size_t h0 = n0 / 2 + 1;
    size_t lines = n1 * n2;
    FftCache *c = cache_of(ws);
    Complex *line;
    Complex *work;
    const FftPlan *plan;
    size_t l, k;

    if (c == NULL)
        return 0;
    line = cache_buffer(&c->line, &c->line_size, 2 * n0);
    work = cache_buffer(&c->work, &c->work_size, h0 * lines);
    if (line == NULL || work == NULL ||
        !fft_axes_vw(in, h0, n1, n2, sign, work, c))
        return 0;
    plan = cache_plan(c, n0, sign);
    if (plan == NULL)
        return 0;
    /* along u: each line is Hermitian, so its transform is real; two lines
       go through one FFT as Z = A + i B (real parts a, imaginary parts b) */
    for (l = 0; l < lines; l += 2) {
        const Complex *a = in + h0 * l;
        const Complex *b = l + 1 < lines ? in + h0 * (l + 1) : NULL;

        for (k = 0; k < n0; ++k) {
            Complex ak, bk = {0.0, 0.0};

            if (k < h0) {
                ak = a[k];
                if (b != NULL)
                    bk = b[k];
            } else {
                ak.re = a[n0 - k].re;
                ak.im = -a[n0 - k].im;
                if (b != NULL) {
                    bk.re = b[n0 - k].re;
                    bk.im = -b[n0 - k].im;
                }
            }
            line[k].re = ak.re - bk.im;
            line[k].im = ak.im + bk.re;
        }
        fft_batch(plan, sign, line, line + n0, 1);
        for (k = 0; k < n0; ++k) {
            out[n0 * l + k] = line[k].re;
            if (b != NULL)
                out[n0 * (l + 1) + k] = line[k].im;
        }
    }
    return 1;
}
