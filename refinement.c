/*
 * refinement.c - least-squares refinement of the identified atoms and a
 * check of their elements through the refined displacement parameters.
 *
 * Model: Fo^2 = k |Fc|^2, Fc(h) = sum_j occ_j f_j(s) exp(-8 pi^2 U_j s^2)
 * sum_ops exp(2 pi i h.(R x_j + t)), s = sin(theta)/lambda, with the IT92
 * four-Gaussian scattering factors f_j.  Parameters: the scale k and, per
 * atom, x y z and Uiso.  Minimised: sum w (Fo^2 - k Fc^2)^2 with the SHELXL
 * weight w = 1/[sigma^2(Fo^2) + (a P)^2], P = (max(Fo^2,0) + 2 k Fc^2)/3,
 * by Gauss-Newton cycles on the normal equations (full matrix, or 4 x 4
 * blocks per atom beyond full_matrix_limit parameters) with a small
 * Marquardt damping and a limit on the position shifts.  Atoms on special
 * positions are kept on them and given their site occupancy.
 *
 * Element check: the displacement parameter soaks up a wrong number of
 * electrons.  An atom modelled with too few electrons sharpens (Uiso much
 * smaller than that of its bonded neighbours) and one with too many
 * spreads (Uiso much larger).  After each round of cycles the atoms whose
 * Uiso departs most from the median of their neighbours are moved one
 * element up or down the list of the user's elements, the most extreme
 * first, never two bonded atoms in the same round and never back in the
 * other direction; of two heavy atoms whose integrated densities differ by
 * the heavy-atom ratio of atom_assignment.c the lighter one stays lighter.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "jardin.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* IT92 (International Tables C, Table 6.1.1.4) four-Gaussian scattering
   factors a1..a4, b1..b4, c and covalent radii (A), Z = 1..98 */
static const double RF_SF[99][10] = {
    {0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
    {0.493002, 0.322912, 0.140191, 0.04081, 10.5109, 26.1257, 3.14236, 57.7997, 0.003038, 0.31}, /* H */
    {0.8734, 0.6309, 0.3112, 0.178, 9.1037, 3.3568, 22.9276, 0.9821, 0.0064, 0.28}, /* He */
    {1.1282, 0.7508, 0.6175, 0.4653, 3.9546, 1.0524, 85.3905, 168.261, 0.0377, 1.28}, /* Li */
    {1.5919, 1.1278, 0.5391, 0.7029, 43.6427, 1.8623, 103.483, 0.542, 0.0385, 0.96}, /* Be */
    {2.0545, 1.3326, 1.0979, 0.7068, 23.2185, 1.021, 60.3498, 0.1403, -0.1932, 0.84}, /* B */
    {2.31, 1.02, 1.5886, 0.865, 20.8439, 10.2075, 0.5687, 51.6512, 0.2156, 0.73}, /* C */
    {12.2126, 3.1322, 2.0125, 1.1663, 0.0057, 9.8933, 28.9975, 0.5826, -11.529, 0.71}, /* N */
    {3.0485, 2.2868, 1.5463, 0.867, 13.2771, 5.7011, 0.3239, 32.9089, 0.2508, 0.66}, /* O */
    {3.5392, 2.6412, 1.517, 1.0243, 10.2825, 4.2944, 0.2615, 26.1476, 0.2776, 0.57}, /* F */
    {3.9553, 3.1125, 1.4546, 1.1251, 8.4042, 3.4262, 0.2306, 21.7184, 0.3515, 0.58}, /* Ne */
    {4.7626, 3.1736, 1.2674, 1.1128, 3.285, 8.8422, 0.3136, 129.424, 0.676, 1.66}, /* Na */
    {5.4204, 2.1735, 1.2269, 2.3073, 2.8275, 79.2611, 0.3808, 7.1937, 0.8584, 1.41}, /* Mg */
    {6.4202, 1.9002, 1.5936, 1.9646, 3.0387, 0.7426, 31.5472, 85.0886, 1.1151, 1.21}, /* Al */
    {6.2915, 3.0353, 1.9891, 1.541, 2.4386, 32.3337, 0.6785, 81.6937, 1.1407, 1.11}, /* Si */
    {6.4345, 4.1791, 1.78, 1.4908, 1.9067, 27.157, 0.526, 68.1645, 1.1149, 1.07}, /* P */
    {6.9053, 5.2034, 1.4379, 1.5863, 1.4679, 22.2151, 0.2536, 56.172, 0.8669, 1.05}, /* S */
    {11.4604, 7.1964, 6.2556, 1.6455, 0.0104, 1.1662, 18.5194, 47.7784, -9.5574, 1.02}, /* Cl */
    {7.4845, 6.7723, 0.6539, 1.6442, 0.9072, 14.8407, 43.8983, 33.3929, 1.4445, 1.06}, /* Ar */
    {8.2186, 7.4398, 1.0519, 0.8659, 12.7949, 0.7748, 213.187, 41.6841, 1.4228, 2.03}, /* K */
    {8.6266, 7.3873, 1.5899, 1.0211, 10.4421, 0.6599, 85.7484, 178.437, 1.3751, 1.76}, /* Ca */
    {9.189, 7.3679, 1.6409, 1.468, 9.0213, 0.5729, 136.108, 51.3531, 1.3329, 1.7}, /* Sc */
    {9.7595, 7.3558, 1.6991, 1.9021, 7.8508, 0.5, 35.6338, 116.105, 1.2807, 1.6}, /* Ti */
    {10.2971, 7.3511, 2.0703, 2.0571, 6.8657, 0.4385, 26.8938, 102.478, 1.2199, 1.53}, /* V */
    {10.6406, 7.3537, 3.324, 1.4922, 6.1038, 0.392, 20.2626, 98.7399, 1.1832, 1.39}, /* Cr */
    {11.2819, 7.3573, 3.0193, 2.2441, 5.3409, 0.3432, 17.8674, 83.7543, 1.0896, 1.39}, /* Mn */
    {11.7695, 7.3573, 3.5222, 2.3045, 4.7611, 0.3072, 15.3535, 76.8805, 1.0369, 1.32}, /* Fe */
    {12.2841, 7.3409, 4.0034, 2.3488, 4.2791, 0.2784, 13.5359, 71.1692, 1.0118, 1.26}, /* Co */
    {12.8376, 7.292, 4.4438, 2.38, 3.8785, 0.2565, 12.1763, 66.3421, 1.0341, 1.24}, /* Ni */
    {13.338, 7.1676, 5.6158, 1.6735, 3.5828, 0.247, 11.3966, 64.8126, 1.191, 1.32}, /* Cu */
    {14.0743, 7.0318, 5.1652, 2.41, 3.2655, 0.2333, 10.3163, 58.7097, 1.3041, 1.22}, /* Zn */
    {15.2354, 6.7006, 4.3591, 2.9623, 3.0669, 0.2412, 10.7805, 61.4135, 1.7189, 1.22}, /* Ga */
    {16.0816, 6.3747, 3.7068, 3.683, 2.8509, 0.2516, 11.4468, 54.7625, 2.1313, 1.2}, /* Ge */
    {16.6723, 6.0701, 3.4313, 4.2779, 2.6345, 0.2647, 12.9479, 47.7972, 2.531, 1.19}, /* As */
    {17.0006, 5.8196, 3.9731, 4.3543, 2.4098, 0.2726, 15.2372, 43.8163, 2.8409, 1.2}, /* Se */
    {17.1789, 5.2358, 5.6377, 3.9851, 2.1723, 16.5796, 0.2609, 41.4328, 2.9557, 1.2}, /* Br */
    {17.3555, 6.7286, 5.5493, 3.5375, 1.9384, 16.5623, 0.2261, 39.3972, 2.825, 1.16}, /* Kr */
    {17.1784, 9.6435, 5.1399, 1.5292, 1.7888, 17.3151, 0.2748, 164.934, 3.4873, 2.2}, /* Rb */
    {17.5663, 9.8184, 5.422, 2.6694, 1.5564, 14.0988, 0.1664, 132.376, 2.5064, 1.95}, /* Sr */
    {17.776, 10.2946, 5.72629, 3.26588, 1.4029, 12.8006, 0.125599, 104.354, 1.91213, 1.9}, /* Y */
    {17.8765, 10.948, 5.41732, 3.65721, 1.27618, 11.916, 0.117622, 87.6627, 2.06929, 1.75}, /* Zr */
    {17.6142, 12.0144, 4.04183, 3.53346, 1.18865, 11.766, 0.204785, 69.7957, 3.75591, 1.64}, /* Nb */
    {3.7025, 17.2356, 12.8876, 3.7429, 0.2772, 1.0958, 11.004, 61.6584, 4.3875, 1.54}, /* Mo */
    {19.1301, 11.0948, 4.64901, 2.71263, 0.864132, 8.14487, 21.5707, 86.8472, 5.40428, 1.47}, /* Tc */
    {19.2674, 12.9182, 4.86337, 1.56756, 0.80852, 8.43467, 24.7997, 94.2928, 5.37874, 1.46}, /* Ru */
    {19.2957, 14.3501, 4.73425, 1.28918, 0.751536, 8.21758, 25.8749, 98.6062, 5.328, 1.42}, /* Rh */
    {19.3319, 15.5017, 5.29537, 0.605844, 0.698655, 7.98929, 25.2052, 76.8986, 5.26593, 1.39}, /* Pd */
    {19.2808, 16.6885, 4.8045, 1.0463, 0.6446, 7.4726, 24.6605, 99.8156, 5.179, 1.45}, /* Ag */
    {19.2214, 17.6444, 4.461, 1.6029, 0.5946, 6.9089, 24.7008, 87.4825, 5.0694, 1.44}, /* Cd */
    {19.1624, 18.5596, 4.2948, 2.0396, 0.5476, 6.3776, 25.8499, 92.8029, 4.9391, 1.42}, /* In */
    {19.1889, 19.1005, 4.4585, 2.4663, 5.8303, 0.5031, 26.8909, 83.9571, 4.7821, 1.39}, /* Sn */
    {19.6418, 19.0455, 5.0371, 2.6827, 5.3034, 0.4607, 27.9074, 75.2825, 4.5909, 1.39}, /* Sb */
    {19.9644, 19.0138, 6.14487, 2.5239, 4.81742, 0.420885, 28.5284, 70.8403, 4.352, 1.38}, /* Te */
    {20.1472, 18.9949, 7.5138, 2.2735, 4.347, 0.3814, 27.766, 66.8776, 4.0712, 1.39}, /* I */
    {20.2933, 19.0298, 8.9767, 1.99, 3.9282, 0.344, 26.4659, 64.2658, 3.7118, 1.4}, /* Xe */
    {20.3892, 19.1062, 10.662, 1.4953, 3.569, 0.3107, 24.3879, 213.904, 3.3352, 2.44}, /* Cs */
    {20.3361, 19.297, 10.888, 2.6959, 3.216, 0.2756, 20.2073, 167.202, 2.7731, 2.15}, /* Ba */
    {20.578, 19.599, 11.3727, 3.28719, 2.94817, 0.244475, 18.7726, 133.124, 2.14678, 2.07}, /* La */
    {21.1671, 19.7695, 11.8513, 3.33049, 2.81219, 0.226836, 17.6083, 127.113, 1.86264, 2.04}, /* Ce */
    {22.044, 19.6697, 12.3856, 2.82428, 2.77393, 0.222087, 16.7669, 143.644, 2.0583, 2.03}, /* Pr */
    {22.6845, 19.6847, 12.774, 2.85137, 2.66248, 0.210628, 15.885, 137.903, 1.98486, 2.01}, /* Nd */
    {23.3405, 19.6095, 13.1235, 2.87516, 2.5627, 0.202088, 15.1009, 132.721, 2.02876, 1.99}, /* Pm */
    {24.0042, 19.4258, 13.4396, 2.89604, 2.47274, 0.196451, 14.3996, 128.007, 2.20963, 1.98}, /* Sm */
    {24.6274, 19.0886, 13.7603, 2.9227, 2.3879, 0.1942, 13.7546, 123.174, 2.5745, 1.98}, /* Eu */
    {25.0709, 19.0798, 13.8518, 3.54545, 2.25341, 0.181951, 12.9331, 101.398, 2.4196, 1.96}, /* Gd */
    {25.8976, 18.2185, 14.3167, 2.95354, 2.24256, 0.196143, 12.6648, 115.362, 3.58324, 1.94}, /* Tb */
    {26.507, 17.6383, 14.5596, 2.96577, 2.1802, 0.202172, 12.1899, 111.874, 4.29728, 1.92}, /* Dy */
    {26.9049, 17.294, 14.5583, 3.63837, 2.07051, 0.19794, 11.4407, 92.6566, 4.56796, 1.92}, /* Ho */
    {27.6563, 16.4285, 14.9779, 2.98233, 2.07356, 0.223545, 11.3604, 105.703, 5.92046, 1.89}, /* Er */
    {28.1819, 15.8851, 15.1542, 2.98706, 2.02859, 0.238849, 10.9975, 102.961, 6.75621, 1.9}, /* Tm */
    {28.6641, 15.4345, 15.3087, 2.98963, 1.9889, 0.257119, 10.6647, 100.417, 7.56672, 1.87}, /* Yb */
    {28.9476, 15.2208, 15.1, 3.71601, 1.90182, 9.98519, 0.261033, 84.3298, 7.97628, 1.75}, /* Lu */
    {29.144, 15.1726, 14.7586, 4.30013, 1.83262, 9.5999, 0.275116, 72.029, 8.58154, 1.87}, /* Hf */
    {29.2024, 15.2293, 14.5135, 4.76492, 1.77333, 9.37046, 0.295977, 63.3644, 9.24354, 1.7}, /* Ta */
    {29.0818, 15.43, 14.4327, 5.11982, 1.72029, 9.2259, 0.321703, 57.056, 9.8875, 1.62}, /* W */
    {28.7621, 15.7189, 14.5564, 5.44174, 1.67191, 9.09227, 0.3505, 52.0861, 10.472, 1.51}, /* Re */
    {28.1894, 16.155, 14.9305, 5.67589, 1.62903, 8.97948, 0.382661, 48.1647, 11.0005, 1.44}, /* Os */
    {27.3049, 16.7296, 15.6115, 5.83377, 1.59279, 8.86553, 0.417916, 45.0011, 11.4722, 1.41}, /* Ir */
    {27.0059, 17.7639, 15.7131, 5.7837, 1.51293, 8.81174, 0.424593, 38.6103, 11.6883, 1.36}, /* Pt */
    {16.8819, 18.5913, 25.5582, 5.86, 0.4611, 8.6216, 1.4826, 36.3956, 12.0658, 1.36}, /* Au */
    {20.6809, 19.0417, 21.6575, 5.9676, 0.545, 8.4484, 1.5729, 38.3246, 12.6089, 1.32}, /* Hg */
    {27.5446, 19.1584, 15.538, 5.52593, 0.65515, 8.70751, 1.96347, 45.8149, 13.1746, 1.45}, /* Tl */
    {31.0617, 13.0637, 18.442, 5.9696, 0.6902, 2.3576, 8.618, 47.2579, 13.4118, 1.46}, /* Pb */
    {33.3689, 12.951, 16.5877, 6.4692, 0.704, 2.9238, 8.7937, 48.0093, 13.5782, 1.48}, /* Bi */
    {34.6726, 15.4733, 13.1138, 7.02588, 0.700999, 3.55078, 9.55642, 47.0045, 13.677, 1.4}, /* Po */
    {35.3163, 19.0211, 9.49887, 7.42518, 0.68587, 3.97458, 11.3824, 45.4715, 13.7108, 1.5}, /* At */
    {35.5631, 21.2816, 8.0037, 7.4433, 0.6631, 4.0691, 14.0422, 44.2473, 13.6905, 1.5}, /* Rn */
    {35.9299, 23.0547, 12.1439, 2.11253, 0.646453, 4.17619, 23.1052, 150.645, 13.7247, 2.6}, /* Fr */
    {35.763, 22.9064, 12.4739, 3.21097, 0.616341, 3.87135, 19.9887, 142.325, 13.6211, 2.21}, /* Ra */
    {35.6597, 23.1032, 12.5977, 4.08655, 0.589092, 3.65155, 18.599, 117.02, 13.5266, 2.15}, /* Ac */
    {35.5645, 23.4219, 12.7473, 4.80703, 0.563359, 3.46204, 17.8309, 99.1722, 13.4314, 2.06}, /* Th */
    {35.8847, 23.2948, 14.1891, 4.17287, 0.547751, 3.41519, 16.9235, 105.251, 13.4287, 2}, /* Pa */
    {36.0228, 23.4128, 14.9491, 4.188, 0.5293, 3.3253, 16.0927, 100.613, 13.3966, 1.96}, /* U */
    {36.1874, 23.5964, 15.6402, 4.1855, 0.511929, 3.25396, 15.3622, 97.4908, 13.3573, 1.9}, /* Np */
    {36.5254, 23.8083, 16.7707, 3.47947, 0.499384, 3.26371, 14.9455, 105.98, 13.3812, 1.87}, /* Pu */
    {36.6706, 24.0992, 17.3415, 3.49331, 0.483629, 3.20647, 14.3136, 102.273, 13.3592, 1.8}, /* Am */
    {36.6488, 24.4096, 17.399, 4.21665, 0.465154, 3.08997, 13.4346, 88.4834, 13.2887, 1.69}, /* Cm */
    {36.7881, 24.7736, 17.8919, 4.23284, 0.451018, 3.04619, 12.8946, 86.003, 13.2754, 1.68}, /* Bk */
    {36.9185, 25.1995, 18.3317, 4.24391, 0.437533, 3.00775, 12.4044, 83.7881, 13.2674, 1.68}, /* Cf */
};

void refinement_options_init(RefinementOptions *options)
{
    if (options == NULL)
        return;
    memset(options, 0, sizeof(*options));
    options->rounds = 4;
    options->max_rounds = 10;
    options->cycles = 4;
    options->u_start = 0.04;
    options->u_min = -0.02;
    options->u_max = 0.5;
    options->max_shift = 0.25;
    options->wght_a = JARDIN_WGHT_A;
    options->damping = 0.001;
    options->full_matrix = 0;
    options->full_matrix_limit = 600;
    options->bond_tolerance = 0.45;
    options->heavier_ratio = 0.6;
    options->lighter_ratio = 1.6;
    options->terminal_factor = 1.4;
    options->outlier_factor = 3.0;
    options->min_difference = 0.008;
    options->heavy_min_z = 10.5;
    options->heavy_ratio = 1.6;
    options->worse_tolerance = 0.002;
    options->test_cycles = 3;
    options->converged_change = 0.005;
    options->min_distance = 1.0;
    options->short_factor = 0.7;
    options->isolation = 2.0;
    options->vanish_u = 0.2;
    options->killed_radius = 0.5;
    options->min_electrons = 1.0;
    options->sphere_radius = 0.7;
    options->missing_factor = 2.0;
    options->max_new = 5;
    options->max_residual = 20;
    options->threads = 1;
    parameters_apply(&PARAMS_REFINEMENT, options);
}

void refinement_result_free(RefinementResult *result)
{
    if (result == NULL)
        return;
    free((void *)result->initial_element);
    free(result->u_ref);
    free(result->changed);
    free(result->added);
    memset(result, 0, sizeof(*result));
}

static double rf_f0(int z, double stol2)
{
    const double *c;

    if (z < 1 || z > 98)
        return 6.0;
    c = RF_SF[z];
    return c[0] * exp(-c[4] * stol2) + c[1] * exp(-c[5] * stol2) +
           c[2] * exp(-c[6] * stol2) + c[3] * exp(-c[7] * stol2) + c[8];
}

static double rf_radius(int z)
{
    return z >= 1 && z <= 98 ? RF_SF[z][9] : 1.5;
}

double element_covalent_radius(int z)
{
    return rf_radius(z);
}

static int rf_noble(int z)
{
    return z == 2 || z == 10 || z == 18 || z == 36 || z == 54 || z == 86;
}

#define RF_CHUNKS 8 /* reflection chunks of the parallel loops */

typedef struct {
    const RefinementOptions *o;
    double metric[3][3];          /* direct-space metric tensor */
    size_t n_ops;
    SymmetryOperation *ops;
    /* atoms */
    size_t n;
    size_t *peak_of;
    double *x;                    /* 3 n, fractional */
    double *u;
    double *occ;
    int *z;
    unsigned char **site_ops;     /* per atom: ops of the site group */
    /* reflections */
    size_t m;
    const double *fo2;
    double *sig;
    double *stol2;
    double *hr;                   /* m n_ops 3: 2 pi (h R) */
    double *ht;                   /* m n_ops: 2 pi h.t */
    /* distinct elements and their f per reflection (refreshed when the
       elements change) */
    int zs[120];
    size_t n_zs;
    int *z_slot;                  /* per atom: index in zs */
    double *f;                    /* m n_zs */
    /* least squares */
    size_t np;
    int full;
    double k;
    double *mat;                  /* np np (upper triangle used) */
    double *mat0;                 /* ... as built, for a retry */
    double *rhs0;
    double lambda;                /* Marquardt damping of the next cycle */
    double *keep_x;               /* parameters before a cycle's step */
    double *keep_u;
    double keep_k;
    double *rhs;
    double *d;                    /* np: derivatives of one reflection */
    double *atom_t;               /* 9 n, per reflection */
    double r1, wr2, gof;
    /* projector on the free origin directions (mean of the rotations) */
    double free_origin[3][3];
    int polar;
    /* room and bookkeeping for atoms added from difference maps */
    size_t cap;
    int *locked;                  /* per atom: +1/-1 moved that way, 2 frozen */
    const UnitCell *cell;
    double volume;
    double g_star[3][3];
    /* P1 reflections (equivalents and Friedel mates) for the maps */
    int *p1_hkl;
    size_t *p1_of;                /* their unique reflection */
    size_t p1_n;
    double unit_atoms;            /* non-H atoms in the cell by UNIT (0:
                                     unknown) */
    /* the parallel reflection loops (rf_run) */
    size_t threads;
    int task;                     /* RF_TASK_* being run */
    int force_block;              /* test refinements: blocks per atom */
    int failed;                   /* out of memory in a cycle */
    size_t np_cap;                /* parameters at the atom capacity */
    double *c_mat;                /* RF_CHUNKS normal matrices */
    size_t c_mat_size;            /* ... doubles each */
    double *c_rhs;                /* RF_CHUNKS np_cap */
    double *c_d;                  /* RF_CHUNKS np_cap */
    double *c_atom_t;             /* RF_CHUNKS 9 cap */
    double c_sum[RF_CHUNKS][4];
    double *fc2_0;                /* m: |Fc|^2 with Uiso 0 (start) */
    double *p1_a;                 /* p1_n: Fc of the P1 reflections */
    double *p1_b;
    double *dead;                 /* 3 per site: atoms killed so far (never
                                     added again from the difference map) */
    size_t n_dead;
    size_t dead_cap;
} RfModel;

static double rf_length2(const RfModel *r, const double d[3])
{
    double s = 0.0;
    int a;
    int b;

    for (a = 0; a < 3; ++a)
        for (b = 0; b < 3; ++b)
            s += d[a] * r->metric[a][b] * d[b];
    return s;
}

/* R x + t of op o, moved by whole cells as close as possible to `near` */
static void rf_image(const RfModel *r, size_t o, const double x[3],
                     const double near[3], double out[3])
{
    const SymmetryOperation *op = &r->ops[o];
    int a;

    for (a = 0; a < 3; ++a) {
        out[a] = op->rotation.m[a][0] * x[0] + op->rotation.m[a][1] * x[1] +
                 op->rotation.m[a][2] * x[2] + op->translation[a];
        out[a] -= floor(out[a] - near[a] + 0.5);
    }
}

/* shortest distance (A) between x and any copy of y; `skip_self` ignores
   copies closer than 0.1 A (the atom itself) */
static double rf_distance(const RfModel *r, const double x[3],
                          const double y[3], int skip_self)
{
    double best = HUGE_VAL;
    size_t o;

    for (o = 0; o < r->n_ops; ++o) {
        double img[3];
        int i, j, k;

        rf_image(r, o, y, x, img);
        for (i = -1; i <= 1; ++i)
            for (j = -1; j <= 1; ++j)
                for (k = -1; k <= 1; ++k) {
                    double d[3];
                    double l;

                    d[0] = img[0] + i - x[0];
                    d[1] = img[1] + j - x[1];
                    d[2] = img[2] + k - x[2];
                    l = rf_length2(r, d);
                    if (skip_self && l < 0.01)
                        continue;
                    if (l < best)
                        best = l;
                }
    }
    return sqrt(best);
}

/* site group (ops mapping the atom onto itself within 0.3 A) and the site
   occupancy */
static void rf_site(RfModel *r, size_t j)
{
    size_t o;
    size_t order = 0;
    double *x = &r->x[3 * j];

    for (o = 0; o < r->n_ops; ++o) {
        double img[3];
        double d[3];

        rf_image(r, o, x, x, img);
        d[0] = img[0] - x[0];
        d[1] = img[1] - x[1];
        d[2] = img[2] - x[2];
        r->site_ops[j][o] = rf_length2(r, d) < 0.09;
        order += r->site_ops[j][o];
    }
    r->occ[j] = 1.0 / (double)(order ? order : 1);
}

/* put the atom exactly on its special position: the mean of its
   site-group images */
static void rf_snap(RfModel *r, size_t j)
{
    double sum[3] = {0.0, 0.0, 0.0};
    double x[3];
    size_t o;
    size_t order = 0;

    memcpy(x, &r->x[3 * j], sizeof(x));
    for (o = 0; o < r->n_ops; ++o) {
        double img[3];

        if (!r->site_ops[j][o])
            continue;
        rf_image(r, o, x, x, img);
        sum[0] += img[0];
        sum[1] += img[1];
        sum[2] += img[2];
        ++order;
    }
    if (order > 1) {
        r->x[3 * j] = sum[0] / order;
        r->x[3 * j + 1] = sum[1] / order;
        r->x[3 * j + 2] = sum[2] / order;
    }
}

static int rf_refresh_elements(RfModel *r)
{
    size_t j;
    size_t i;
    size_t s;

    r->n_zs = 0;
    for (j = 0; j < r->n; ++j) {
        for (s = 0; s < r->n_zs && r->zs[s] != r->z[j]; ++s)
            ;
        if (s == r->n_zs) {
            if (r->n_zs == 120)
                return 0;
            r->zs[r->n_zs++] = r->z[j];
        }
        r->z_slot[j] = (int)s;
    }
    free(r->f);
    r->f = (double *)malloc(r->m * r->n_zs * sizeof(double));
    if (r->f == NULL)
        return 0;
    for (i = 0; i < r->m; ++i)
        for (s = 0; s < r->n_zs; ++s)
            r->f[i * r->n_zs + s] = rf_f0(r->zs[s], r->stol2[i]);
    return 1;
}

static void rf_fc_any(const RfModel *r, const int h[3], double stol2,
                      double *a_out, double *b_out);

/* |Fc|^2 of reflection i and, with d != NULL, its derivatives with
   respect to the atom parameters (d[1..]; d[0] is left alone); atom_t is
   scratch (9 per atom) of the calling chunk */
static double rf_reflection(const RfModel *r, size_t i, double *d,
                            double *atom_t)
{
    const double *hr = &r->hr[i * r->n_ops * 3];
    const double *ht = &r->ht[i * r->n_ops];
    const double tfac = -8.0 * M_PI * M_PI * r->stol2[i];
    double a_sum = 0.0;
    double b_sum = 0.0;
    size_t j;
    size_t o;

    for (j = 0; j < r->n; ++j) {
        const double *x = &r->x[3 * j];
        double *t = &atom_t[9 * j];
        double g = r->occ[j] * r->f[i * r->n_zs + (size_t)r->z_slot[j]] *
                   exp(tfac * r->u[j]);
        double aj = 0.0, bj = 0.0;
        double da[3] = {0.0, 0.0, 0.0};
        double db[3] = {0.0, 0.0, 0.0};

        for (o = 0; o < r->n_ops; ++o) {
            const double *h = &hr[3 * o];
            double arg = h[0] * x[0] + h[1] * x[1] + h[2] * x[2] + ht[o];
            double c = cos(arg);
            double sn = sin(arg);

            aj += c;
            bj += sn;
            if (d != NULL) {
                da[0] -= h[0] * sn;
                da[1] -= h[1] * sn;
                da[2] -= h[2] * sn;
                db[0] += h[0] * c;
                db[1] += h[1] * c;
                db[2] += h[2] * c;
            }
        }
        a_sum += g * aj;
        b_sum += g * bj;
        t[0] = g;
        t[1] = aj;
        t[2] = bj;
        memcpy(&t[3], da, sizeof(da));
        memcpy(&t[6], db, sizeof(db));
    }
    if (d != NULL)
        for (j = 0; j < r->n; ++j) {
            const double *t = &atom_t[9 * j];
            double *dj = &d[1 + 4 * j];
            int c;

            for (c = 0; c < 3; ++c)
                dj[c] = 2.0 * t[0] * (a_sum * t[3 + c] + b_sum * t[6 + c]);
            dj[3] = 2.0 * t[0] * (a_sum * t[1] + b_sum * t[2]) * tfac;
        }
    return a_sum * a_sum + b_sum * b_sum;
}

static double rf_weight(const RfModel *r, size_t i, double kfc2)
{
    double p = ((r->fo2[i] > 0.0 ? r->fo2[i] : 0.0) + 2.0 * kfc2) / 3.0;
    double ap = r->o->wght_a * p;

    return 1.0 / (r->sig[i] * r->sig[i] + ap * ap);
}

/* ------------------------------------------------------------------------
 * The reflection loops, in RF_CHUNKS fixed chunks run on up to
 * options->threads threads; the chunks' sums are added in chunk order, so
 * the results do not depend on the number of threads.
 * ------------------------------------------------------------------------ */

enum { RF_TASK_STATS, RF_TASK_SCALE, RF_TASK_NORMAL, RF_TASK_FC2,
       RF_TASK_P1FC };

static void rf_task(void *context, size_t c, size_t worker)
{
    RfModel *r = (RfModel *)context;
    size_t total = r->task == RF_TASK_P1FC ? r->p1_n : r->m;
    size_t i0 = total * c / RF_CHUNKS;
    size_t i1 = total * (c + 1) / RF_CHUNKS;
    double *t = r->c_atom_t + c * 9 * r->cap;
    double *s = r->c_sum[c];
    size_t i, a, b, j;

    (void)worker;
    s[0] = s[1] = s[2] = s[3] = 0.0;
    switch (r->task) {
    case RF_TASK_STATS:
        for (i = i0; i < i1; ++i) {
            double kfc2 = r->k * rf_reflection(r, i, NULL, t);
            double w = rf_weight(r, i, kfc2);
            double res = r->fo2[i] - kfc2;

            s[0] += w * res * res;
            s[1] += w * r->fo2[i] * r->fo2[i];
            /* sigma(Fo) = sigma(Fo^2) / (2 Fo) */
            if (r->fo2[i] > 0.0 && 2.0 * r->fo2[i] > 4.0 * r->sig[i]) {
                double fo = sqrt(r->fo2[i]);

                s[2] += fabs(fo - sqrt(kfc2));
                s[3] += fo;
            }
        }
        break;
    case RF_TASK_SCALE:
        for (i = i0; i < i1; ++i) {
            double fc2 = rf_reflection(r, i, NULL, t);
            double w = 1.0 / (r->sig[i] * r->sig[i]);

            s[0] += w * r->fo2[i] * fc2;
            s[1] += w * fc2 * fc2;
        }
        break;
    case RF_TASK_FC2:
        for (i = i0; i < i1; ++i)
            r->fc2_0[i] = rf_reflection(r, i, NULL, t);
        break;
    case RF_TASK_P1FC:
        for (i = i0; i < i1; ++i)
            rf_fc_any(r, &r->p1_hkl[3 * i], r->stol2[r->p1_of[i]],
                      &r->p1_a[i], &r->p1_b[i]);
        break;
    case RF_TASK_NORMAL: {
        size_t np = r->np;
        double *mat = r->c_mat + c * r->c_mat_size;
        double *rhs = r->c_rhs + c * r->np_cap;
        double *d = r->c_d + c * r->np_cap;

        memset(rhs, 0, np * sizeof(double));
        memset(mat, 0,
               (r->full ? np * np : 1 + 16 * r->n) * sizeof(double));
        for (i = i0; i < i1; ++i) {
            double fc2 = rf_reflection(r, i, d, t);
            double kfc2 = r->k * fc2;
            double w = rf_weight(r, i, kfc2);
            double res = r->fo2[i] - kfc2;

            s[0] += w * res * res;
            s[1] += w * r->fo2[i] * r->fo2[i];
            d[0] = fc2;
            for (a = 1; a < np; ++a)
                d[a] *= r->k;
            for (a = 0; a < np; ++a)
                rhs[a] += w * res * d[a];
            if (r->full) {
                for (a = 0; a < np; ++a) {
                    double wa = w * d[a];
                    double *row = &mat[a * np];

                    if (wa == 0.0)
                        continue;
                    for (b = a; b < np; ++b)
                        row[b] += wa * d[b];
                }
            } else {
                /* compact blocks: the scale, then 4 x 4 per atom */
                mat[0] += w * d[0] * d[0];
                for (j = 0; j < r->n; ++j) {
                    const double *dj = &d[1 + 4 * j];
                    double *block = &mat[1 + 16 * j];

                    for (a = 0; a < 4; ++a)
                        for (b = a; b < 4; ++b)
                            block[4 * a + b] += w * dj[a] * dj[b];
                }
            }
        }
        break;
    }
    }
}

/* runs `task` over all chunks; 0 when out of memory (never for now) */
static void rf_run(RfModel *r, int task)
{
    size_t c;

    r->task = task;
    if (r->threads > 1 &&
        parallel_for(RF_CHUNKS, r->threads, rf_task, (void *)r))
        return;
    for (c = 0; c < RF_CHUNKS; ++c)
        rf_task(r, c, 0);
}

/* R1 (Fo > 4 sigma(Fo)), wR2 and GooF of the current model */
static void rf_statistics(RfModel *r)
{
    double wn = 0.0, wd = 0.0, r1n = 0.0, r1d = 0.0;
    size_t c;

    rf_run(r, RF_TASK_STATS);
    for (c = 0; c < RF_CHUNKS; ++c) {
        wn += r->c_sum[c][0];
        wd += r->c_sum[c][1];
        r1n += r->c_sum[c][2];
        r1d += r->c_sum[c][3];
    }
    r->r1 = r1d > 0.0 ? r1n / r1d : 0.0;
    r->wr2 = wd > 0.0 ? sqrt(wn / wd) : 0.0;
    r->gof = r->m > r->np ? sqrt(wn / (double)(r->m - r->np)) : 0.0;
}

/* the scale by linear least squares on the current Fc */
static void rf_fit_scale(RfModel *r)
{
    double num = 0.0, den = 0.0;
    size_t c;

    rf_run(r, RF_TASK_SCALE);
    for (c = 0; c < RF_CHUNKS; ++c) {
        num += r->c_sum[c][0];
        den += r->c_sum[c][1];
    }
    if (num > 0.0 && den > 0.0)
        r->k = num / den;
}

/* Cholesky solution of a x = b, a symmetric positive definite (n x n, the
   upper triangle given, row stride `stride`, overwritten); 0 if a is not
   positive definite */
static int rf_cholesky(double *a, size_t n, size_t stride, double *b)
{
    size_t i, j, k;

    for (j = 0; j < n; ++j) {
        double s = a[j * stride + j];

        for (k = 0; k < j; ++k)
            s -= a[k * stride + j] * a[k * stride + j];
        if (s <= 0.0)
            return 0;
        s = sqrt(s);
        a[j * stride + j] = s;
        for (i = j + 1; i < n; ++i) {
            double t = a[j * stride + i];

            for (k = 0; k < j; ++k)
                t -= a[k * stride + j] * a[k * stride + i];
            a[j * stride + i] = t / s;
        }
    }
    /* a = U^T U: U^T y = b, then U x = y */
    for (i = 0; i < n; ++i) {
        double t = b[i];

        for (k = 0; k < i; ++k)
            t -= a[k * stride + i] * b[k];
        b[i] = t / a[i * stride + i];
    }
    for (i = n; i-- > 0;) {
        double t = b[i];

        for (k = i + 1; k < n; ++k)
            t -= a[i * stride + k] * b[k];
        b[i] = t / a[i * stride + i];
    }
    return 1;
}

/* solves the diagonal block [start, start + size) of the normal matrix,
   scaled to a unit diagonal and damped by r->lambda; the shifts replace
   rhs */
static void rf_solve_block(RfModel *r, size_t start, size_t size)
{
    size_t np = r->np;
    double *a = r->mat;
    double *scale = r->d; /* reused for the diagonal scale */
    size_t i, j;

    for (i = start; i < start + size; ++i) {
        double di = a[i * np + i];

        scale[i] = di > 0.0 ? 1.0 / sqrt(di) : 0.0;
    }
    for (i = start; i < start + size; ++i) {
        for (j = i; j < start + size; ++j)
            a[i * np + j] *= scale[i] * scale[j];
        if (scale[i] == 0.0)
            a[i * np + i] = 1.0; /* no information: no shift */
        else
            a[i * np + i] += r->lambda;
        r->rhs[i] *= scale[i];
    }
    if (!rf_cholesky(&a[start * np + start], size, np, &r->rhs[start]))
        for (i = start; i < start + size; ++i)
            r->rhs[i] = 0.0;
    for (i = start; i < start + size; ++i)
        r->rhs[i] *= scale[i];
}

/* the shifts in rhs: the floating origin of polar space groups removed,
   then applied with the shift limits */
static void rf_apply(RfModel *r)
{
    size_t j;

    /* polar space groups: the origin floats along the directions every
       rotation leaves alone; the Z-weighted mean shift along them is
       removed (the centre of the electrons stays put) */
    if (r->polar) {
        double mean[3] = {0.0, 0.0, 0.0};
        double weight = 0.0;
        int c, e;

        for (j = 0; j < r->n; ++j) {
            double wj = r->z[j] * r->occ[j];

            for (c = 0; c < 3; ++c)
                mean[c] += wj * r->rhs[1 + 4 * j + c];
            weight += wj;
        }
        if (weight > 0.0)
            for (j = 0; j < r->n; ++j)
                for (c = 0; c < 3; ++c) {
                    double drift = 0.0;

                    for (e = 0; e < 3; ++e)
                        drift += r->free_origin[c][e] * mean[e] / weight;
                    r->rhs[1 + 4 * j + c] -= drift;
                }
    }

    if (r->k + r->rhs[0] > 0.0)
        r->k += r->rhs[0];
    for (j = 0; j < r->n; ++j) {
        double *dx = &r->rhs[1 + 4 * j];
        double length = sqrt(rf_length2(r, dx));
        double du = dx[3];
        double f = length > r->o->max_shift ? r->o->max_shift / length : 1.0;

        r->x[3 * j] += f * dx[0];
        r->x[3 * j + 1] += f * dx[1];
        r->x[3 * j + 2] += f * dx[2];
        if (du > 0.05)
            du = 0.05;
        if (du < -0.05)
            du = -0.05;
        r->u[j] += du;
        if (r->u[j] < r->o->u_min)
            r->u[j] = r->o->u_min;
        if (r->u[j] > r->o->u_max)
            r->u[j] = r->o->u_max;
        rf_snap(r, j);
    }
}

/* One Levenberg-Marquardt cycle: the normal equations at the current
   parameters (full matrix, or 4 x 4 blocks per atom beyond
   full_matrix_limit parameters and in the tests of proposed changes), then
   shifts with the damping r->lambda; a step that makes wR2 worse is undone
   and tried again with ten times the damping (at most 6 tries), a good one
   lowers the damping for the next cycle. */
static void rf_cycle(RfModel *r)
{
    size_t np = r->np;
    size_t a, b, j, c;
    double s_num = 0.0;
    double s_den = 0.0;
    double wr2_start;
    size_t need;
    int attempt;

    r->full = r->o->full_matrix && !r->force_block &&
              r->np <= r->o->full_matrix_limit;
    /* per-chunk normal matrices: full np x np, or compact blocks */
    need = r->full ? np * np : 1 + 16 * r->n;
    if (need > r->c_mat_size) {
        double *grown = (double *)realloc(r->c_mat,
                                          RF_CHUNKS * need * sizeof(double));

        if (grown == NULL) {
            r->failed = 1;
            return;
        }
        r->c_mat = grown;
    }
    r->c_mat_size = need;
    rf_run(r, RF_TASK_NORMAL);

    /* the chunks added in order */
    memset(r->rhs, 0, np * sizeof(double));
    memset(r->mat, 0, np * np * sizeof(double));
    for (c = 0; c < RF_CHUNKS; ++c) {
        const double *mat = r->c_mat + c * r->c_mat_size;
        const double *rhs = r->c_rhs + c * r->np_cap;

        s_num += r->c_sum[c][0];
        s_den += r->c_sum[c][1];
        for (a = 0; a < np; ++a)
            r->rhs[a] += rhs[a];
        if (r->full) {
            for (a = 0; a < np; ++a)
                for (b = a; b < np; ++b)
                    r->mat[a * np + b] += mat[a * np + b];
        } else {
            r->mat[0] += mat[0];
            for (j = 0; j < r->n; ++j) {
                size_t s = 1 + 4 * j;

                for (a = 0; a < 4; ++a)
                    for (b = a; b < 4; ++b)
                        r->mat[(s + a) * np + s + b] +=
                            mat[1 + 16 * j + 4 * a + b];
            }
        }
    }
    wr2_start = s_den > 0.0 ? sqrt(s_num / s_den) : 0.0;
    memcpy(r->mat0, r->mat, np * np * sizeof(double));
    memcpy(r->rhs0, r->rhs, np * sizeof(double));
    memcpy(r->keep_x, r->x, 3 * r->n * sizeof(double));
    memcpy(r->keep_u, r->u, r->n * sizeof(double));
    r->keep_k = r->k;

    for (attempt = 0; attempt < 6; ++attempt) {
        if (attempt != 0) {
            memcpy(r->mat, r->mat0, np * np * sizeof(double));
            memcpy(r->rhs, r->rhs0, np * sizeof(double));
        }
        if (r->full) {
            rf_solve_block(r, 0, np);
        } else {
            rf_solve_block(r, 0, 1);
            for (j = 0; j < r->n; ++j)
                rf_solve_block(r, 1 + 4 * j, 4);
        }
        rf_apply(r);
        rf_statistics(r);
        if (r->wr2 <= wr2_start * (1.0 + 1e-9)) {
            r->lambda /= 3.0;
            if (r->lambda < r->o->damping)
                r->lambda = r->o->damping;
            return;
        }
        /* worse: back, and more damping */
        memcpy(r->x, r->keep_x, 3 * r->n * sizeof(double));
        memcpy(r->u, r->keep_u, r->n * sizeof(double));
        r->k = r->keep_k;
        r->lambda *= 10.0;
    }
    rf_statistics(r);
}

/* the starting Uiso of all atoms: the one of 0, 0.005, ..., 0.08 A^2
   (with its scale) that fits best.  With one Uiso for all atoms
   |Fc(U)|^2 = exp(-16 pi^2 U s^2) |Fc(0)|^2, so the structure factors are
   computed once. */
static void rf_start_u(RfModel *r)
{
    double best_wr2 = HUGE_VAL;
    double best_u = r->o->u_start;
    double best_k = r->k;
    int step;
    size_t i, j;

    for (j = 0; j < r->n; ++j)
        r->u[j] = 0.0;
    rf_run(r, RF_TASK_FC2);
    for (step = 0; step <= 16; ++step) {
        double u = 0.005 * step;
        double num = 0.0, den = 0.0, wn = 0.0, wd = 0.0, k;

        for (i = 0; i < r->m; ++i) {
            double fc2 = r->fc2_0[i] *
                         exp(-16.0 * M_PI * M_PI * r->stol2[i] * u);
            double w = 1.0 / (r->sig[i] * r->sig[i]);

            num += w * r->fo2[i] * fc2;
            den += w * fc2 * fc2;
        }
        k = num > 0.0 && den > 0.0 ? num / den : r->k;
        for (i = 0; i < r->m; ++i) {
            double kfc2 = k * r->fc2_0[i] *
                          exp(-16.0 * M_PI * M_PI * r->stol2[i] * u);
            double w = rf_weight(r, i, kfc2);
            double res = r->fo2[i] - kfc2;

            wn += w * res * res;
            wd += w * r->fo2[i] * r->fo2[i];
        }
        if (wd > 0.0 && sqrt(wn / wd) < best_wr2) {
            best_wr2 = sqrt(wn / wd);
            best_u = u;
            best_k = k;
        }
    }
    for (j = 0; j < r->n; ++j)
        r->u[j] = best_u;
    r->k = best_k;
    rf_statistics(r);
}

static int compare_ints(const void *a, const void *b)
{
    int x = *(const int *)a;
    int y = *(const int *)b;

    return (x > y) - (x < y);
}

static int compare_doubles_asc(const void *a, const void *b)
{
    double x = *(const double *)a;
    double y = *(const double *)b;

    return (x > y) - (x < y);
}

static double rf_median(double *values, size_t n)
{
    qsort(values, n, sizeof(double), compare_doubles_asc);
    return n % 2 ? values[n / 2] : 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

typedef struct {
    size_t atom;
    double strength;   /* |U - U_ref| / U_ref */
    int direction;     /* +1 heavier, -1 lighter */
    int z_new;
    double u_ref;
    double wr2;        /* after the test refinement */
} RfChange;

static int compare_changes(const void *a, const void *b)
{
    const RfChange *x = (const RfChange *)a;
    const RfChange *y = (const RfChange *)b;

    if (x->strength != y->strength)
        return x->strength < y->strength ? 1 : -1;
    return (x->atom > y->atom) - (x->atom < y->atom);
}

/* The Uiso check after a round: the atoms whose Uiso departs from the
   median of their bonded neighbours (all atoms if none), the most extreme
   first, never two bonded atoms, with the next element up or down the
   ladder (the heavy-atom rule kept).  Returns the number of proposals in
   `out` (room for r->n). */
static size_t rf_propose(RfModel *r, const AtomAssignmentResult *atoms,
                         const int *ladder, size_t n_ladder,
                         const int *locked, RefinementResult *result,
                         RfChange *out)
{
    const RefinementOptions *o = r->o;
    unsigned char *bonded = NULL;  /* n n */
    unsigned char *touched = NULL; /* per atom: proposed or bonded to one */
    double *buffer = NULL;
    RfChange *changes = NULL;
    size_t *n_bonds = NULL;        /* per atom: bonded reliable neighbours */
    unsigned char *reliable = NULL; /* Uiso <= outlier_factor x median */
    size_t n_changes = 0;
    size_t n_out = 0;
    double global;
    size_t i, j;

    bonded = (unsigned char *)calloc(r->n * r->n, 1);
    touched = (unsigned char *)calloc(r->n, 1);
    buffer = (double *)malloc((r->n + 1) * sizeof(double));
    changes = (RfChange *)malloc(r->n * sizeof(RfChange));
    n_bonds = (size_t *)malloc((r->n + 1) * sizeof(size_t));
    reliable = (unsigned char *)malloc(r->n + 1);
    if (bonded == NULL || touched == NULL || buffer == NULL ||
        changes == NULL || n_bonds == NULL || reliable == NULL)
        goto done;

    for (i = 0; i < r->n; ++i)
        buffer[i] = r->u[i];
    global = rf_median(buffer, r->n);

    /* bonds: within the sum of the covalent radii + the tolerance,
       symmetry copies included */
    for (i = 0; i < r->n; ++i)
        for (j = i; j < r->n; ++j) {
            double limit = rf_radius(r->z[i]) + rf_radius(r->z[j]) +
                           o->bond_tolerance;
            double dist = rf_distance(r, &r->x[3 * i], &r->x[3 * j], i == j);

            if (dist >= 0.5 && dist <= limit)
                bonded[i * r->n + j] = bonded[j * r->n + i] = 1;
        }
    for (i = 0; i < r->n; ++i)
        reliable[i] = r->u[i] <= o->outlier_factor *
                                     (global > 0.005 ? global : 0.005);
    for (i = 0; i < r->n; ++i) {
        n_bonds[i] = 0;
        for (j = 0; j < r->n; ++j)
            n_bonds[i] += j != i && bonded[i * r->n + j] && reliable[j];
    }

    for (i = 0; i < r->n; ++i) {
        size_t nb = 0;
        double ref;
        double floor_ref;
        double u = r->u[i];
        int direction = 0;

        size_t parent = r->n;

        /* the neighbours with a believable Uiso (an atom far more diffuse
           than the structure is likely spurious); all of them if none */
        for (j = 0; j < r->n; ++j)
            if (j != i && bonded[i * r->n + j] && reliable[j]) {
                buffer[nb++] = r->u[j];
                parent = j;
            }
        if (nb == 0)
            for (j = 0; j < r->n; ++j)
                if (j != i && bonded[i * r->n + j]) {
                    buffer[nb++] = r->u[j];
                    parent = j;
                }
        if (nb == 1) {
            /* a terminal atom moves more than the atom it hangs on: it is
               compared with its siblings (the other terminal atoms on the
               same parent, as the F of a CF3), else with the parent's Uiso
               times terminal_factor */
            size_t ns = 0;

            for (j = 0; j < r->n; ++j)
                if (j != i && bonded[parent * r->n + j] &&
                    n_bonds[j] == 1 && reliable[j])
                    buffer[ns++] = r->u[j];
            ref = ns != 0 ? rf_median(buffer, ns)
                          : r->u[parent] * o->terminal_factor;
        } else {
            ref = nb != 0 ? rf_median(buffer, nb) : global;
        }
        result->u_ref[r->peak_of[i]] = ref;
        /* the ratios on a floor of 0.005 A^2 (very sharp data), the
           difference on the values themselves */
        floor_ref = ref > 0.005 ? ref : 0.005;
        if (u < o->heavier_ratio * floor_ref && ref - u >= o->min_difference)
            direction = 1;
        else if (u > o->lighter_ratio * floor_ref &&
                 u - ref >= o->min_difference)
            direction = -1;
        /* never back the other way; frozen (2) after a rejected change */
        if (direction == 0 || locked[i] == -direction || locked[i] == 2)
            continue;
        changes[n_changes].atom = i;
        changes[n_changes].direction = direction;
        changes[n_changes].strength = fabs(u - ref) / floor_ref;
        changes[n_changes].u_ref = ref;
        changes[n_changes].z_new = 0;
        changes[n_changes].wr2 = 0.0;
        ++n_changes;
    }
    qsort(changes, n_changes, sizeof(RfChange), compare_changes);

    for (i = 0; i < n_changes; ++i) {
        size_t a = changes[i].atom;
        size_t p = r->peak_of[a];
        int dir = changes[i].direction;
        int z_new = 0;
        size_t t;
        int allowed = 1;

        if (touched[a])
            continue;
        /* the next element up or down the ladder */
        if (dir > 0) {
            for (t = 0; t < n_ladder && z_new == 0; ++t)
                if (ladder[t] > r->z[a])
                    z_new = ladder[t];
        } else {
            for (t = n_ladder; t-- > 0 && z_new == 0;)
                if (ladder[t] < r->z[a])
                    z_new = ladder[t];
        }
        if (z_new == 0)
            continue;
        /* the heavy-atom rule of the integrated densities stays */
        if (atoms->z_estimate != NULL &&
            atoms->z_estimate[p] >= o->heavy_min_z)
            for (j = 0; j < r->n && allowed; ++j) {
                double ea = atoms->z_estimate[p];
                double ej = atoms->z_estimate[r->peak_of[j]];

                if (j == a || ej < o->heavy_min_z)
                    continue;
                if (ej >= o->heavy_ratio * ea && z_new >= r->z[j])
                    allowed = 0;
                if (ea >= o->heavy_ratio * ej && z_new <= r->z[j])
                    allowed = 0;
            }
        if (!allowed)
            continue;
        out[n_out] = changes[i];
        out[n_out].z_new = z_new;
        ++n_out;
        touched[a] = 1;
        for (j = 0; j < r->n; ++j)
            if (bonded[a * r->n + j])
                touched[j] = 1;
    }
done:
    free(bonded);
    free(touched);
    free(buffer);
    free(changes);
    free(n_bonds);
    free(reliable);
    return n_out;
}

/* a refined state (positions, Uiso, elements, scale) */
typedef struct {
    double *x;
    double *u;
    int *z;
    double k;
} RfState;

static void rf_save(const RfModel *r, RfState *s)
{
    memcpy(s->x, r->x, 3 * r->n * sizeof(double));
    memcpy(s->u, r->u, r->n * sizeof(double));
    memcpy(s->z, r->z, r->n * sizeof(int));
    s->k = r->k;
}

static void rf_load(RfModel *r, const RfState *s)
{
    memcpy(r->x, s->x, 3 * r->n * sizeof(double));
    memcpy(r->u, s->u, r->n * sizeof(double));
    memcpy(r->z, s->z, r->n * sizeof(int));
    r->k = s->k;
}

/* test_cycles cycles from the current state; returns wR2 */
static double rf_trial(RfModel *r)
{
    double lambda = r->lambda;
    size_t c;

    r->lambda = r->o->damping; /* every trial starts alike */
    r->force_block = 1;        /* blocks per atom: the control and every
                                  trial alike, far cheaper than the full
                                  matrix */
    for (c = 0; c < r->o->test_cycles; ++c)
        rf_cycle(r);
    r->force_block = 0;
    rf_statistics(r);
    r->lambda = lambda;
    return r->wr2;
}

/* a Uiso within the bounds */
static double rf_clamp_u(const RfModel *r, double u)
{
    return u < r->o->u_min ? r->o->u_min : u > r->o->u_max ? r->o->u_max : u;
}

/* The proposals are tested one by one: from the refined state, a control
   refinement without any change and one with each change alone, the same
   number of cycles.  A change is kept when its wR2 is below (1 -
   worse_tolerance) times the control's; the kept ones are applied
   together (atoms->element, a fresh Uiso = U_ref), the others frozen.
   Returns the number kept; *failed is set when out of memory. */
static size_t rf_test_changes(RfModel *r, AtomAssignmentResult *atoms,
                              RfChange *changes, size_t n_changes,
                              int *locked, RfState *state,
                              RefinementResult *result, int *failed)
{
    const RefinementOptions *o = r->o;
    double control;
    size_t kept = 0;
    size_t i;

    *failed = 0;
    rf_save(r, state);
    control = rf_trial(r);
    rf_load(r, state);
    result->tests += n_changes;
    for (i = 0; i < n_changes; ++i) {
        RfChange *c = &changes[i];

        r->z[c->atom] = c->z_new;
        r->u[c->atom] = rf_clamp_u(r, c->u_ref);
        if (!rf_refresh_elements(r)) {
            *failed = 1;
            return 0;
        }
        c->wr2 = rf_trial(r);
        rf_load(r, state);
    }
    for (i = 0; i < n_changes; ++i) {
        RfChange *c = &changes[i];
        size_t p = r->peak_of[c->atom];
        int keep = c->wr2 < control * (1.0 - o->worse_tolerance);

        if (o->verbose)
            printf("    peak %-4lu %-2s -> %-2s  Uiso %7.4f, neighbours "
                   "%7.4f (%s): wR2 %.6f vs %.6f, %s\n",
                   (unsigned long)(p + 1),
                   element_symbol_from_number(r->z[c->atom]),
                   element_symbol_from_number(c->z_new), r->u[c->atom],
                   c->u_ref, c->direction > 0 ? "too sharp" : "too diffuse",
                   c->wr2, control, keep ? "kept" : "rejected");
        if (!keep) {
            locked[c->atom] = 2;
            ++result->rejected;
            continue;
        }
        r->z[c->atom] = c->z_new;
        r->u[c->atom] = rf_clamp_u(r, c->u_ref);
        atoms->element[p] = element_symbol_from_number(c->z_new);
        result->changed[p] =
            element_atomic_number(atoms->element[p]) !=
            element_atomic_number(result->initial_element[p]);
        locked[c->atom] = c->direction;
        if (c->direction > 0)
            ++result->heavier;
        else
            ++result->lighter;
        ++kept;
    }
    if (!rf_refresh_elements(r))
        *failed = 1;
    return kept;
}

/* ------------------------------------------------------------------------
 * Growing the peak list (atoms found in the difference map, residual
 * Q-peaks) and killing atoms
 * ------------------------------------------------------------------------ */

typedef struct {
    PattersonPeak **peaks;
    size_t *peak_count;
    AtomAssignmentResult *atoms;
    RefinementResult *result;
} RfOut;

#define RF_GROW(ptr, type, n)                                                \
    do {                                                                      \
        type *grown_ = (type *)realloc((void *)(ptr), (n) * sizeof(type));   \
        if (grown_ == NULL)                                                   \
            return (size_t)-1;                                                \
        (ptr) = grown_;                                                       \
    } while (0)

/* one more peak at x (difference-map height and electrons; kind 1 = atom,
   2 = residual Q-peak); returns its index, (size_t)-1 when out of memory */
static size_t rf_new_peak(RfOut *out, const double x[3], double height,
                          double electrons, double z_estimate, int kind)
{
    AtomAssignmentResult *a = out->atoms;
    RefinementResult *res = out->result;
    size_t p = *out->peak_count;
    size_t n = p + 2;
    PattersonPeak *peak;

    RF_GROW(*out->peaks, PattersonPeak, n);
    RF_GROW(a->element, const char *, n);
    RF_GROW(a->z_estimate, double, n);
    RF_GROW(a->reference, unsigned char, n);
    RF_GROW(a->dropped, unsigned char, n);
    RF_GROW(a->u_iso, double, n);
    RF_GROW(a->occupancy, double, n);
    RF_GROW(a->killed, unsigned char, n);
    RF_GROW(res->initial_element, const char *, n);
    RF_GROW(res->u_ref, double, n);
    RF_GROW(res->changed, unsigned char, n);
    RF_GROW(res->added, unsigned char, n);
    peak = &(*out->peaks)[p];
    memset(peak, 0, sizeof(*peak));
    peak->u = x[0] - floor(x[0]);
    peak->v = x[1] - floor(x[1]);
    peak->w = x[2] - floor(x[2]);
    peak->height = height;
    peak->relative = electrons;
    a->element[p] = NULL;
    a->z_estimate[p] = z_estimate;
    a->reference[p] = 0;
    a->dropped[p] = 0;
    a->u_iso[p] = 0.0;
    a->occupancy[p] = 0.0;
    a->killed[p] = 0;
    res->initial_element[p] = NULL;
    res->u_ref[p] = 0.0;
    res->changed[p] = 0;
    res->added[p] = (unsigned char)kind;
    a->count = p + 1;
    res->count = p + 1;
    *out->peak_count = p + 1;
    return p;
}

/* the site of atom j remembered as killed (a difference-map peak there is
   not added again: no add/kill loop on a site no density holds) */
static void rf_remember_killed(RfModel *r, size_t j)
{
    if (r->n_dead == r->dead_cap) {
        size_t cap = r->dead_cap ? 2 * r->dead_cap : 16;
        double *grown = (double *)realloc(r->dead, 3 * cap * sizeof(double));

        if (grown == NULL)
            return; /* only a guard against loops: not fatal */
        r->dead = grown;
        r->dead_cap = cap;
    }
    memcpy(&r->dead[3 * r->n_dead], &r->x[3 * j], 3 * sizeof(double));
    ++r->n_dead;
}

/* the killed site nearest x (symmetry included), within `limit` A; returns
   its index, or (size_t)-1 */
static size_t rf_near_killed(const RfModel *r, const double x[3],
                             double limit, double *distance)
{
    size_t k, found = (size_t)-1;
    double best = limit;

    for (k = 0; k < r->n_dead; ++k) {
        double d = rf_distance(r, x, &r->dead[3 * k], 0);

        if (d <= best) {
            best = d;
            found = k;
        }
    }
    if (distance != NULL)
        *distance = best;
    return found;
}

/* atom j leaves the model (its peak is killed: not written out) */
static void rf_drop_atom(RfModel *r, size_t drop)
{
    size_t t;

    free(r->site_ops[drop]);
    for (t = drop; t + 1 < r->n; ++t) {
        memcpy(&r->x[3 * t], &r->x[3 * (t + 1)], 3 * sizeof(double));
        r->u[t] = r->u[t + 1];
        r->occ[t] = r->occ[t + 1];
        r->z[t] = r->z[t + 1];
        r->z_slot[t] = r->z_slot[t + 1];
        r->site_ops[t] = r->site_ops[t + 1];
        r->peak_of[t] = r->peak_of[t + 1];
        r->locked[t] = r->locked[t + 1];
    }
    --r->n;
    r->site_ops[r->n] = NULL;
    r->np = 1 + 4 * r->n;
}

/* a new atom at x (z, Uiso u) for peak p; 0 at capacity or out of
   memory */
static int rf_push_atom(RfModel *r, const double x[3], int z, double u,
                        size_t p)
{
    size_t j = r->n;

    if (j >= r->cap)
        return 0;
    r->site_ops[j] = (unsigned char *)calloc(r->n_ops, 1);
    if (r->site_ops[j] == NULL)
        return 0;
    memcpy(&r->x[3 * j], x, 3 * sizeof(double));
    r->u[j] = u;
    r->z[j] = z;
    r->peak_of[j] = p;
    r->locked[j] = 0;
    rf_site(r, j);
    rf_snap(r, j);
    ++r->n;
    r->np = 1 + 4 * r->n;
    return 1;
}

/* shortest acceptable distance between two atoms (A): a fraction of the
   sum of their covalent radii, never below min_distance */
static double rf_too_short(const RfModel *r, int za, int zb)
{
    double limit = r->o->short_factor * (rf_radius(za) + rf_radius(zb));

    return limit > r->o->min_distance ? limit : r->o->min_distance;
}

/*
 * Atoms at distances no structure has are killed: of two atoms closer than
 * rf_too_short (symmetry copies included) the one with the larger Uiso,
 * and an atom with no other atom within r_cov + r_cov + isolation A
 * (adrift in empty space).  Returns how many.
 */
static size_t rf_kill_unreasonable(RfModel *r, RfOut *out)
{
    const RefinementOptions *o = r->o;
    size_t killed = 0;
    size_t i, j;
    int again = 1;
    double median_u;

    while (again && r->n > 1) {
        size_t drop = r->n;
        size_t other = r->n;
        double worst = 0.0;
        double dist_worst = 0.0;

        again = 0;
        for (i = 0; i < r->n; ++i)
            for (j = i; j < r->n; ++j) {
                double d = rf_distance(r, &r->x[3 * i], &r->x[3 * j], i == j);
                double limit = rf_too_short(r, r->z[i], r->z[j]);

                /* the most severe overlap first */
                if (d < limit && limit - d > worst) {
                    worst = limit - d;
                    dist_worst = d;
                    if (i == j) {
                        drop = i; /* too close to its own symmetry copy */
                        other = i;
                    } else {
                        drop = r->u[j] >= r->u[i] ? j : i;
                        other = drop == i ? j : i;
                    }
                }
            }
        if (drop < r->n) {
            size_t p = r->peak_of[drop];

            if (o->verbose)
                printf("    peak %-4lu %-2s killed: %.2f A from %s%lu "
                       "(below %.2f A), Uiso %.4f\n",
                       (unsigned long)(p + 1),
                       element_symbol_from_number(r->z[drop]), dist_worst,
                       other == drop ? "its own copy, peak " : "peak ",
                       (unsigned long)(r->peak_of[other] + 1),
                       rf_too_short(r, r->z[drop], r->z[other]), r->u[drop]);
            out->atoms->element[p] = NULL;
            out->atoms->killed[p] = 1;
            out->result->changed[p] = 1;
            ++out->result->removed;
            rf_remember_killed(r, drop);
            rf_drop_atom(r, drop);
            ++killed;
            again = 1;
        }
    }
    /* isolated atoms that are also far more diffuse than the structure
       (an isolated atom with a normal Uiso may be an ion, or the start of
       a partial model) */
    {
        double *buffer = (double *)malloc((r->n + 1) * sizeof(double));

        if (buffer == NULL)
            return killed;
        memcpy(buffer, r->u, r->n * sizeof(double));
        median_u = rf_median(buffer, r->n);
        free(buffer);
    }
    for (i = 0; r->n > 2 && i < r->n;) {
        int vanished;
        int near = r->u[i] <= o->lighter_ratio * (median_u > 0.005
                                                      ? median_u
                                                      : 0.005) ||
                   r->u[i] - median_u < o->min_difference;

        for (j = 0; j < r->n && !near; ++j) {
            double d = rf_distance(r, &r->x[3 * i], &r->x[3 * j], i == j);

            near = d <= rf_radius(r->z[i]) + rf_radius(r->z[j]) + o->isolation;
        }
        /* an atom spread out of existence: no density holds it */
        vanished = r->u[i] >= o->vanish_u &&
                   r->u[i] > 4.0 * (median_u > 0.005 ? median_u : 0.005);
        if (near && !vanished) {
            ++i;
            continue;
        }
        {
            size_t p = r->peak_of[i];

            if (o->verbose && vanished)
                printf("    peak %-4lu %-2s killed: Uiso %.4f (median %.4f), "
                       "no density holds it\n",
                       (unsigned long)(p + 1),
                       element_symbol_from_number(r->z[i]), r->u[i],
                       median_u);
            else if (o->verbose)
                printf("    peak %-4lu %-2s killed: no atom within %.1f A "
                       "of it, Uiso %.4f\n",
                       (unsigned long)(p + 1),
                       element_symbol_from_number(r->z[i]),
                       2.0 * rf_radius(r->z[i]) + o->isolation, r->u[i]);
            out->atoms->element[p] = NULL;
            out->atoms->killed[p] = 1;
            out->result->changed[p] = 1;
            ++out->result->removed;
            rf_remember_killed(r, i);
            rf_drop_atom(r, i);
            ++killed;
        }
    }
    return killed;
}

/* ------------------------------------------------------------------------
 * Difference map: (|Fo| - |Fc|) exp(i phi_c) on the absolute scale of Fc
 * ------------------------------------------------------------------------ */

/* Fc (A + iB, electrons) of any reflection h with sin(theta)/lambda
   squared stol2 */
static void rf_fc_any(const RfModel *r, const int h[3], double stol2,
                      double *a_out, double *b_out)
{
    const double tfac = -8.0 * M_PI * M_PI * stol2;
    double a_sum = 0.0;
    double b_sum = 0.0;
    double f_cache[120];
    size_t s;
    size_t j, o;

    for (s = 0; s < r->n_zs; ++s)
        f_cache[s] = rf_f0(r->zs[s], stol2);
    for (j = 0; j < r->n; ++j) {
        const double *x = &r->x[3 * j];
        double g = r->occ[j] * f_cache[r->z_slot[j]] * exp(tfac * r->u[j]);

        for (o = 0; o < r->n_ops; ++o) {
            const SymmetryOperation *op = &r->ops[o];
            double arg = 0.0;
            int c;

            for (c = 0; c < 3; ++c)
                arg += h[c] * (op->rotation.m[c][0] * x[0] +
                               op->rotation.m[c][1] * x[1] +
                               op->rotation.m[c][2] * x[2] +
                               op->translation[c]);
            arg *= 2.0 * M_PI;
            a_sum += g * cos(arg);
            b_sum += g * sin(arg);
        }
    }
    *a_out = a_sum;
    *b_out = b_sum;
}

/* the P1 reflections (every equivalent h R of the unique ones and their
   Friedel mates) with their unique parent; 0 when out of memory */
static int rf_expand_p1(RfModel *r, const int *hkl)
{
    HklIndex index;
    size_t capacity = 2 * r->m * r->n_ops + 1;
    size_t i, o;
    int s;

    r->p1_hkl = (int *)malloc(3 * capacity * sizeof(int));
    r->p1_of = (size_t *)malloc(capacity * sizeof(size_t));
    if (r->p1_hkl == NULL || r->p1_of == NULL ||
        !hkl_index_init(&index, capacity))
        return 0;
    r->p1_n = 0;
    for (i = 0; i < r->m; ++i)
        for (o = 0; o < r->n_ops; ++o)
            for (s = 1; s >= -1; s -= 2) {
                const int *h = &hkl[3 * i];
                const RotationMatrix *m = &r->ops[o].rotation;
                int g[3];
                uint32_t key;
                size_t found;
                int c;

                for (c = 0; c < 3; ++c)
                    g[c] = s * (h[0] * m->m[0][c] + h[1] * m->m[1][c] +
                                h[2] * m->m[2][c]);
                if (!hkl_pack(g[0], g[1], g[2], &key) ||
                    hkl_index_get(&index, g[0], g[1], g[2], &found))
                    continue;
                hkl_index_put(&index, key, r->p1_n);
                memcpy(&r->p1_hkl[3 * r->p1_n], g, sizeof(g));
                r->p1_of[r->p1_n] = i;
                ++r->p1_n;
            }
    hkl_index_free(&index);
    return 1;
}

/* the difference density, e/A^3; 0 when out of memory */
static int rf_difference_map(RfModel *r, PattersonMap *map)
{
    size_t grid[3];
    int hmax[3] = {0, 0, 0};
    double lengths[3];
    size_t total;
    Complex *data;
    double sum = 0.0, sum2 = 0.0;
    size_t i;
    int a;

    memset(map, 0, sizeof(*map));
    lengths[0] = sqrt(r->metric[0][0]);
    lengths[1] = sqrt(r->metric[1][1]);
    lengths[2] = sqrt(r->metric[2][2]);
    for (i = 0; i < r->p1_n; ++i)
        for (a = 0; a < 3; ++a)
            if (abs(r->p1_hkl[3 * i + a]) > hmax[a])
                hmax[a] = abs(r->p1_hkl[3 * i + a]);
    for (a = 0; a < 3; ++a) {
        size_t need = (size_t)(2 * hmax[a] + 1);
        size_t fine = (size_t)ceil(lengths[a] / 0.3);

        grid[a] = next_fft_size(need > fine ? need : fine);
    }
    total = grid[0] * grid[1] * grid[2];
    data = (Complex *)calloc(total, sizeof(Complex));
    if (data == NULL)
        return 0;
    rf_run(r, RF_TASK_P1FC);
    for (i = 0; i < r->p1_n; ++i) {
        const int *h = &r->p1_hkl[3 * i];
        size_t u = r->p1_of[i];
        double fo2 = r->fo2[u] > 0.0 ? r->fo2[u] / r->k : 0.0;
        double fa = r->p1_a[i], fb = r->p1_b[i], fc, delta;
        size_t idx[3];

        fc = sqrt(fa * fa + fb * fb);
        if (fc <= 0.0)
            continue;
        delta = (sqrt(fo2) - fc) / fc; /* times (A + iB) */
        for (a = 0; a < 3; ++a) {
            long n = (long)grid[a];

            idx[a] = (size_t)(((h[a] % n) + n) % n);
        }
        data[idx[0] + grid[0] * (idx[1] + grid[1] * idx[2])].re += delta * fa;
        data[idx[0] + grid[0] * (idx[1] + grid[1] * idx[2])].im += delta * fb;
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
    map->cell = *r->cell;
    map->volume = r->volume;
    map->maximum = -HUGE_VAL;
    map->minimum = HUGE_VAL;
    for (i = 0; i < total; ++i) {
        double v = data[i].re / r->volume;

        map->values[i] = v;
        if (v > map->maximum)
            map->maximum = v;
        if (v < map->minimum)
            map->minimum = v;
        sum += v;
        sum2 += v * v;
    }
    sum /= (double)total;
    sum2 = sum2 / (double)total - sum * sum;
    map->rms = sum2 > 0.0 ? sqrt(sum2) : 0.0;
    map->origin = map->values[0];
    free(data);
    return 1;
}

/* electrons of the map within `radius` A of the fractional point c */
static double rf_sphere_integral(const RfModel *r, const PattersonMap *map,
                                 const double c[3], double radius)
{
    double voxel = map->volume / (double)(map->grid[0] * map->grid[1] *
                                          map->grid[2]);
    double position[3];
    long base[3], half[3];
    long i0, i1, i2;
    double sum = 0.0;
    int a;

    for (a = 0; a < 3; ++a) {
        position[a] = c[a] * (double)map->grid[a];
        base[a] = (long)floor(position[a]);
        half[a] = (long)ceil(radius * sqrt(r->g_star[a][a]) *
                             (double)map->grid[a]) + 1;
    }
    for (i2 = base[2] - half[2]; i2 <= base[2] + half[2]; ++i2)
        for (i1 = base[1] - half[1]; i1 <= base[1] + half[1]; ++i1)
            for (i0 = base[0] - half[0]; i0 <= base[0] + half[0]; ++i0) {
                double d[3];

                d[0] = ((double)i0 - position[0]) / map->grid[0];
                d[1] = ((double)i1 - position[1]) / map->grid[1];
                d[2] = ((double)i2 - position[2]) / map->grid[2];
                if (rf_length2(r, d) <= radius * radius)
                    sum += map_value(map, i0, i1, i2);
            }
    return sum * voxel;
}

typedef struct {
    double x[3];
    double height;
    double electrons;
    double nearest;      /* A, to the nearest atom */
    size_t nearest_atom; /* model index */
    int z;               /* element tried */
    double wr2;
} RfCandidate;

static int compare_candidates(const void *a, const void *b)
{
    double x = ((const RfCandidate *)a)->electrons;
    double y = ((const RfCandidate *)b)->electrons;

    return x > y ? -1 : (x < y);
}

/* the element nearest (in ln Z) to an estimated atomic number */
static int rf_nearest_element(const int *ladder, size_t n_ladder, double z)
{
    double best = HUGE_VAL;
    int pick = 6;
    size_t t;

    if (z < 1.0)
        z = 1.0;
    for (t = 0; t < n_ladder; ++t) {
        double d = fabs(log((double)ladder[t] / z));

        if (d < best) {
            best = d;
            pick = ladder[t];
        }
    }
    return pick;
}

/*
 * Peaks of the difference map holding more than min_electrons electrons
 * (integrated within sphere_radius), each a different site (symmetry
 * included, min_distance apart), strongest first.  With `as_atoms` only
 * peaks at a bonding-compatible place are kept: no atom closer than
 * rf_too_short for the element they would get, and some atom within
 * r_cov + r_cov + isolation.  Returns how many (at most `room`).
 */
static size_t rf_difference_peaks(RfModel *r, const PattersonMap *map,
                                  const int *ladder, size_t n_ladder,
                                  int as_atoms, RfCandidate *out,
                                  size_t room)
{
    const RefinementOptions *o = r->o;
    size_t max_peaks = 4 * r->n + 50;
    PattersonPeak *found;
    RfCandidate *all;
    size_t n_found, n_all = 0, n_out = 0;
    size_t i, j;

    found = (PattersonPeak *)malloc(max_peaks * sizeof(PattersonPeak));
    all = (RfCandidate *)malloc(max_peaks * sizeof(RfCandidate));
    if (found == NULL || all == NULL) {
        free(found);
        free(all);
        return 0;
    }
    n_found = find_map_peaks(map, found, max_peaks, 0, map->maximum,
                             3.0 * map->rms);
    for (i = 0; i < n_found; ++i) {
        RfCandidate *c = &all[n_all];

        c->x[0] = found[i].u;
        c->x[1] = found[i].v;
        c->x[2] = found[i].w;
        c->height = found[i].height;
        c->electrons = rf_sphere_integral(r, map, c->x, o->sphere_radius);
        if (c->electrons <= o->min_electrons)
            continue;
        c->z = rf_nearest_element(ladder, n_ladder,
                                  o->missing_factor * c->electrons);
        c->nearest = HUGE_VAL;
        c->nearest_atom = 0;
        for (j = 0; j < r->n; ++j) {
            double d = rf_distance(r, c->x, &r->x[3 * j], 0);

            if (d < c->nearest) {
                c->nearest = d;
                c->nearest_atom = j;
            }
        }
        if (c->nearest < 0.5)
            continue; /* on an atom: a shape effect, not a new site */
        c->wr2 = 0.0;
        ++n_all;
    }
    qsort(all, n_all, sizeof(RfCandidate), compare_candidates);
    for (i = 0; i < n_all && n_out < room; ++i) {
        RfCandidate *c = &all[i];
        int ok = 1;

        for (j = 0; j < n_out && ok; ++j)
            ok = rf_distance(r, c->x, out[j].x, 0) >= o->min_distance;
        if (!ok)
            continue;
        if (as_atoms) {
            int bonded = 0;

            for (j = 0; j < r->n && ok; ++j) {
                double d = rf_distance(r, c->x, &r->x[3 * j], 0);

                if (d < rf_too_short(r, c->z, r->z[j]))
                    ok = 0;
                if (d <= rf_radius(c->z) + rf_radius(r->z[j]) + o->isolation)
                    bonded = 1;
            }
            /* not too close to its own symmetry copies */
            if (ok && rf_distance(r, c->x, c->x, 1) <
                          rf_too_short(r, c->z, c->z))
                ok = 0;
            if (!ok || !bonded)
                continue;
        }
        out[n_out++] = *c;
    }
    free(found);
    free(all);
    return n_out;
}

/*
 * Atoms from the difference map: the candidates (strongest first, at most
 * max_new) are tested one by one like element changes - test_cycles cycles
 * with the new atom against as many without - and kept when wR2 drops
 * below (1 - worse_tolerance) times the control's.  Returns the number
 * added; *failed on out of memory.
 */
static size_t rf_add_from_difference(RfModel *r, RfOut *out,
                                     const int *ladder, size_t n_ladder,
                                     RfState *state, int *failed)
{
    const RefinementOptions *o = r->o;
    PattersonMap map;
    RfCandidate cands[64];
    size_t room = o->max_new < 64 ? o->max_new : 64;
    size_t n_c, i;
    size_t n0 = r->n;
    size_t added = 0;
    double control, u_new;

    *failed = 0;
    if (room == 0 || r->n + 1 > r->cap)
        return 0;
    if (!rf_difference_map(r, &map)) {
        *failed = 1;
        return 0;
    }
    /* no more atoms than the UNIT card allows (25 % over, in the cell) */
    if (r->unit_atoms > 0.0) {
        double in_cell = 0.0;
        double allowed;

        for (i = 0; i < r->n; ++i)
            in_cell += r->occ[i] * (double)r->n_ops;
        allowed = (1.25 * r->unit_atoms + 0.5 - in_cell) / (double)r->n_ops;
        if (allowed < 1.0) {
            patterson_map_free(&map);
            return 0;
        }
        if ((double)room > allowed)
            room = (size_t)allowed;
    }
    /* a few spare candidates: those on killed sites are passed over */
    n_c = rf_difference_peaks(r, &map, ladder, n_ladder, 1, cands,
                              room + r->n_dead < 64 ? room + r->n_dead : 64);
    patterson_map_free(&map);
    {
        size_t w = 0;

        for (i = 0; i < n_c; ++i) {
            double d;

            if (rf_near_killed(r, cands[i].x, o->killed_radius, &d) !=
                (size_t)-1) {
                if (o->verbose)
                    printf("    Q %.4f %.4f %.4f: %5.2f e, %.2f A from a "
                           "site killed before -> not tried again\n",
                           cands[i].x[0], cands[i].x[1], cands[i].x[2],
                           cands[i].electrons, d);
                continue;
            }
            if (w < room)
                cands[w++] = cands[i];
        }
        n_c = w;
    }
    if (n_c == 0)
        return 0;
    {
        double *buffer = (double *)malloc(r->n * sizeof(double));

        if (buffer == NULL) {
            *failed = 1;
            return 0;
        }
        memcpy(buffer, r->u, r->n * sizeof(double));
        u_new = rf_clamp_u(r, rf_median(buffer, r->n));
        free(buffer);
    }

    rf_save(r, state);
    control = rf_trial(r);
    rf_load(r, state);
    out->result->tests += n_c;
    for (i = 0; i < n_c; ++i) {
        RfCandidate *c = &cands[i];

        if (!rf_push_atom(r, c->x, c->z, u_new, (size_t)-1)) {
            c->wr2 = HUGE_VAL;
            continue;
        }
        if (!rf_refresh_elements(r)) {
            *failed = 1;
            return 0;
        }
        c->wr2 = rf_trial(r);
        rf_drop_atom(r, n0);
        rf_load(r, state);
    }
    if (!rf_refresh_elements(r)) {
        *failed = 1;
        return 0;
    }
    for (i = 0; i < n_c; ++i) {
        RfCandidate *c = &cands[i];
        int keep = c->wr2 < control * (1.0 - o->worse_tolerance);

        if (o->verbose)
            printf("    Q %.4f %.4f %.4f: %5.2f e, %.2f A from %s -> %-2s "
                   "wR2 %.6f vs %.6f, %s\n",
                   c->x[0], c->x[1], c->x[2], c->electrons, c->nearest,
                   element_symbol_from_number(r->z[c->nearest_atom]),
                   element_symbol_from_number(c->z), c->wr2, control,
                   keep ? "added" : "rejected");
        if (!keep) {
            ++out->result->rejected;
            continue;
        }
        {
            size_t p = rf_new_peak(out, c->x, c->height, c->electrons,
                                   o->missing_factor * c->electrons, 1);

            if (p == (size_t)-1 || !rf_push_atom(r, c->x, c->z, u_new, p)) {
                *failed = p == (size_t)-1;
                break;
            }
            out->atoms->element[p] = element_symbol_from_number(c->z);
            out->result->changed[p] = 1;
            ++out->result->added_atoms;
            ++added;
        }
    }
    if (added != 0 && !rf_refresh_elements(r))
        *failed = 1;
    return added;
}

/* the residual peaks of the final difference map above min_electrons,
   listed as Q-peaks; returns how many */
static size_t rf_residual_peaks(RfModel *r, RfOut *out, const int *ladder,
                                size_t n_ladder, int *failed)
{
    const RefinementOptions *o = r->o;
    PattersonMap map;
    RfCandidate cands[64];
    size_t room = o->max_residual < 64 ? o->max_residual : 64;
    size_t n_c, i;

    *failed = 0;
    if (room == 0)
        return 0;
    if (!rf_difference_map(r, &map)) {
        *failed = 1;
        return 0;
    }
    n_c = rf_difference_peaks(r, &map, ladder, n_ladder, 0, cands, room);
    out->result->residual_max = map.maximum;
    out->result->residual_min = map.minimum;
    patterson_map_free(&map);
    if (o->verbose)
        printf("  Difference map  : %+.2f / %+.2f e/A^3; %lu peaks above "
               "%.1f e listed as Q-peaks\n",
               out->result->residual_max, out->result->residual_min,
               (unsigned long)n_c,
               o->min_electrons);
    for (i = 0; i < n_c; ++i) {
        const RfCandidate *c = &cands[i];
        size_t p = rf_new_peak(out, c->x, c->height, c->electrons,
                               o->missing_factor * c->electrons, 2);

        if (p == (size_t)-1) {
            *failed = 1;
            return i;
        }
        if (o->verbose)
            printf("    Q%-3lu %.4f %.4f %.4f  %5.2f e (%.2f e/A^3), "
                   "%.2f A from %s (peak %lu)\n",
                   (unsigned long)(i + 1), c->x[0], c->x[1], c->x[2],
                   c->electrons, c->height, c->nearest,
                   element_symbol_from_number(r->z[c->nearest_atom]),
                   (unsigned long)(r->peak_of[c->nearest_atom] + 1));
    }
    out->result->residual_peaks = n_c;
    return n_c;
}

static void rf_free(RfModel *r)
{
    size_t j;

    if (r->site_ops != NULL)
        for (j = 0; j < r->cap; ++j)
            free(r->site_ops[j]);
    free(r->site_ops);
    free(r->ops);
    free(r->peak_of);
    free(r->x);
    free(r->u);
    free(r->occ);
    free(r->z);
    free(r->locked);
    free(r->sig);
    free(r->stol2);
    free(r->hr);
    free(r->ht);
    free(r->z_slot);
    free(r->f);
    free(r->mat);
    free(r->mat0);
    free(r->rhs0);
    free(r->keep_x);
    free(r->keep_u);
    free(r->rhs);
    free(r->d);
    free(r->atom_t);
    free(r->p1_hkl);
    free(r->p1_of);
    free(r->c_mat);
    free(r->c_rhs);
    free(r->c_d);
    free(r->c_atom_t);
    free(r->fc2_0);
    free(r->p1_a);
    free(r->p1_b);
    free(r->dead);
}

static void rf_cycles(RfModel *r, RefinementResult *result)
{
    size_t c;

    for (c = 0; c < r->o->cycles; ++c)
        rf_cycle(r);
    result->cycles += r->o->cycles;
    rf_statistics(r);
}

SolutionStatus refine_atoms(const StructureData *structure,
                            PattersonPeak **peaks_io, size_t *peak_count,
                            AtomAssignmentResult *atoms, const int *hkl,
                            const double *fo2, const double *sigma,
                            size_t count, const RefinementOptions *options,
                            RefinementResult *result, char *message,
                            size_t message_capacity)
{
    RefinementOptions defaults;
    double start_time = parallel_wall_time();
    RfModel r;
    RfOut out;
    double g_star[3][3];
    double volume;
    double mean_fo2 = 0.0;
    int ladder[240];
    size_t n_ladder = 0;
    size_t i, j, o;
    size_t round;
    size_t last_changes = 0;
    size_t max_rounds;
    size_t n0;
    RfState state;
    RfChange *proposals = NULL;
    PattersonPeak *peaks;
    char text[256];
    int failed = 0;

    memset(&r, 0, sizeof(r));
    memset(&state, 0, sizeof(state));
    if (result == NULL || structure == NULL || peaks_io == NULL ||
        *peaks_io == NULL || peak_count == NULL || atoms == NULL ||
        atoms->element == NULL || hkl == NULL || fo2 == NULL || count == 0) {
        set_message(message, message_capacity,
                    "Refinement needs atoms and reflections.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    peaks = *peaks_io;
    memset(result, 0, sizeof(*result));
    if (options == NULL) {
        refinement_options_init(&defaults);
        options = &defaults;
    }
    if (!structure->cell.has_cell ||
        !reciprocal_metric(&structure->cell, g_star, &volume)) {
        set_message(message, message_capacity, "Refinement needs a cell.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    r.o = options;
    r.cell = &structure->cell;
    r.volume = volume;
    memcpy(r.g_star, g_star, sizeof(g_star));
    {
        const UnitCell *c = &structure->cell;
        double ca = cos(c->alpha * M_PI / 180.0);
        double cb = cos(c->beta * M_PI / 180.0);
        double cg = cos(c->gamma * M_PI / 180.0);

        r.metric[0][0] = c->a * c->a;
        r.metric[1][1] = c->b * c->b;
        r.metric[2][2] = c->c * c->c;
        r.metric[0][1] = r.metric[1][0] = c->a * c->b * cg;
        r.metric[0][2] = r.metric[2][0] = c->a * c->c * cb;
        r.metric[1][2] = r.metric[2][1] = c->b * c->c * ca;
    }

    /* symmetry operations (the identity if none) */
    r.ops = (SymmetryOperation *)calloc(
        structure->symmetry_operation_count + 1, sizeof(SymmetryOperation));
    if (r.ops == NULL)
        goto out_of_memory;
    for (o = 0; o < structure->symmetry_operation_count; ++o)
        if (parse_symop(structure->symmetry_operations[o],
                        &r.ops[r.n_ops].rotation, r.ops[r.n_ops].translation))
            ++r.n_ops;
    if (r.n_ops == 0) {
        r.ops[0].rotation.m[0][0] = r.ops[0].rotation.m[1][1] =
            r.ops[0].rotation.m[2][2] = 1;
        r.n_ops = 1;
    }
    /* free origin directions: the mean of the rotation matrices projects
       on the vectors that all of them leave alone (0 with an inversion) */
    {
        int a, b;

        for (a = 0; a < 3; ++a)
            for (b = 0; b < 3; ++b) {
                double sum = 0.0;

                for (o = 0; o < r.n_ops; ++o)
                    sum += r.ops[o].rotation.m[a][b];
                r.free_origin[a][b] = sum / (double)r.n_ops;
                if (fabs(r.free_origin[a][b]) > 1e-9)
                    r.polar = 1;
            }
    }

    /* the atoms: the assigned peaks; per-peak results */
    result->count = atoms->count;
    result->initial_element =
        (const char **)calloc(atoms->count + 1, sizeof(char *));
    result->u_ref = (double *)calloc(atoms->count + 1, sizeof(double));
    result->changed = (unsigned char *)calloc(atoms->count + 1, 1);
    result->added = (unsigned char *)calloc(atoms->count + 1, 1);
    free(atoms->u_iso);
    free(atoms->occupancy);
    free(atoms->killed);
    atoms->u_iso = (double *)calloc(atoms->count + 1, sizeof(double));
    atoms->occupancy = (double *)calloc(atoms->count + 1, sizeof(double));
    atoms->killed = (unsigned char *)calloc(atoms->count + 1, 1);
    if (result->initial_element == NULL || result->u_ref == NULL ||
        result->changed == NULL || result->added == NULL ||
        atoms->u_iso == NULL || atoms->occupancy == NULL ||
        atoms->killed == NULL)
        goto out_of_memory;
    for (i = 0; i < atoms->count; ++i) {
        result->initial_element[i] = atoms->element[i];
        if (atoms->element[i] != NULL &&
            element_atomic_number(atoms->element[i]) > 0)
            ++r.n;
    }
    if (r.n == 0) {
        rf_free(&r);
        set_message(message, message_capacity, "No atoms to refine.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    n0 = r.n;
    /* room for the atoms the difference maps may add */
    r.cap = 2 * r.n + 20;
    r.np = 1 + 4 * r.n;
    {
        size_t np_cap = 1 + 4 * r.cap;

        r.np_cap = np_cap;
        r.threads = options->threads > 0 ? options->threads : 1;
        r.c_rhs = (double *)malloc(RF_CHUNKS * np_cap * sizeof(double));
        r.c_d = (double *)malloc(RF_CHUNKS * np_cap * sizeof(double));
        r.c_atom_t = (double *)malloc(RF_CHUNKS * 9 * r.cap * sizeof(double));

        r.peak_of = (size_t *)malloc(r.cap * sizeof(size_t));
        r.x = (double *)malloc(3 * r.cap * sizeof(double));
        r.u = (double *)malloc(r.cap * sizeof(double));
        r.occ = (double *)malloc(r.cap * sizeof(double));
        r.z = (int *)malloc(r.cap * sizeof(int));
        r.z_slot = (int *)malloc(r.cap * sizeof(int));
        r.locked = (int *)calloc(r.cap, sizeof(int));
        r.site_ops = (unsigned char **)calloc(r.cap, sizeof(unsigned char *));
        r.atom_t = (double *)malloc(9 * r.cap * sizeof(double));
        r.mat = (double *)malloc(np_cap * np_cap * sizeof(double));
        r.mat0 = (double *)malloc(np_cap * np_cap * sizeof(double));
        r.rhs = (double *)malloc(np_cap * sizeof(double));
        r.rhs0 = (double *)malloc(np_cap * sizeof(double));
        r.d = (double *)malloc(np_cap * sizeof(double));
        r.keep_x = (double *)malloc(3 * r.cap * sizeof(double));
        r.keep_u = (double *)malloc(r.cap * sizeof(double));
        state.x = (double *)malloc(3 * r.cap * sizeof(double));
        state.u = (double *)malloc(r.cap * sizeof(double));
        state.z = (int *)malloc(r.cap * sizeof(int));
        proposals = (RfChange *)malloc(r.cap * sizeof(RfChange));
    }
    r.lambda = options->damping;
    if (r.peak_of == NULL || r.x == NULL || r.u == NULL || r.occ == NULL ||
        r.z == NULL || r.z_slot == NULL || r.site_ops == NULL ||
        r.locked == NULL || r.atom_t == NULL || r.mat == NULL ||
        r.rhs == NULL || r.d == NULL || r.mat0 == NULL || r.rhs0 == NULL ||
        r.keep_x == NULL || r.keep_u == NULL || state.x == NULL ||
        state.u == NULL || state.z == NULL || proposals == NULL ||
        r.c_rhs == NULL || r.c_d == NULL || r.c_atom_t == NULL)
        goto out_of_memory;
    for (i = 0, j = 0; i < atoms->count; ++i) {
        if (atoms->element[i] == NULL ||
            element_atomic_number(atoms->element[i]) <= 0)
            continue;
        r.peak_of[j] = i;
        r.x[3 * j] = peaks[i].u;
        r.x[3 * j + 1] = peaks[i].v;
        r.x[3 * j + 2] = peaks[i].w;
        r.u[j] = options->u_start;
        r.z[j] = element_atomic_number(atoms->element[i]);
        r.site_ops[j] = (unsigned char *)calloc(r.n_ops, 1);
        if (r.site_ops[j] == NULL)
            goto out_of_memory;
        rf_site(&r, j);
        rf_snap(&r, j);
        ++j;
    }

    /* the reflections */
    r.m = count;
    r.fo2 = fo2;
    r.sig = (double *)malloc(r.m * sizeof(double));
    r.stol2 = (double *)malloc(r.m * sizeof(double));
    r.hr = (double *)malloc(r.m * r.n_ops * 3 * sizeof(double));
    r.ht = (double *)malloc(r.m * r.n_ops * sizeof(double));
    if (r.sig == NULL || r.stol2 == NULL || r.hr == NULL || r.ht == NULL)
        goto out_of_memory;
    for (i = 0; i < r.m; ++i)
        mean_fo2 += fabs(fo2[i]);
    mean_fo2 /= (double)r.m;
    for (i = 0; i < r.m; ++i) {
        const int *h = &hkl[3 * i];

        r.sig[i] = sigma != NULL && sigma[i] > 0.0
                       ? sigma[i]
                       : 0.05 * fabs(fo2[i]) + 0.01 * mean_fo2 + 1e-6;
        r.stol2[i] = 0.25 * reflection_s2(g_star, h[0], h[1], h[2]);
        for (o = 0; o < r.n_ops; ++o) {
            const SymmetryOperation *op = &r.ops[o];
            double *hr = &r.hr[(i * r.n_ops + o) * 3];
            int c;

            /* h.(R x + t) = (h R).x + h.t */
            for (c = 0; c < 3; ++c)
                hr[c] = 2.0 * M_PI *
                        (h[0] * op->rotation.m[0][c] +
                         h[1] * op->rotation.m[1][c] +
                         h[2] * op->rotation.m[2][c]);
            r.ht[i * r.n_ops + o] =
                2.0 * M_PI * (h[0] * op->translation[0] +
                              h[1] * op->translation[1] +
                              h[2] * op->translation[2]);
        }
    }
    if (structure->has_unit)
        for (i = 0; i < structure->sfac_count; ++i)
            if (element_atomic_number(structure->sfac[i]) > 1)
                r.unit_atoms += structure->unit[i];
    if (!rf_expand_p1(&r, hkl))
        goto out_of_memory;
    r.fc2_0 = (double *)malloc((r.m + 1) * sizeof(double));
    r.p1_a = (double *)malloc((r.p1_n + 1) * sizeof(double));
    r.p1_b = (double *)malloc((r.p1_n + 1) * sizeof(double));
    if (r.fc2_0 == NULL || r.p1_a == NULL || r.p1_b == NULL)
        goto out_of_memory;

    /* the element ladder: the user's elements (never H) and those
       assigned; without SFAC every element but H and the noble gases */
    if (structure->sfac_count != 0) {
        for (i = 0; i < structure->sfac_count && n_ladder < 120; ++i)
            ladder[n_ladder++] = element_atomic_number(structure->sfac[i]);
        for (j = 0; j < r.n && n_ladder < 240; ++j)
            ladder[n_ladder++] = r.z[j];
    } else {
        int z;

        for (z = 3; z <= 98; ++z)
            if (!rf_noble(z))
                ladder[n_ladder++] = z;
    }
    qsort(ladder, n_ladder, sizeof(int), compare_ints);
    {
        size_t w = 0;

        for (i = 0; i < n_ladder; ++i)
            if (ladder[i] > 1 && (w == 0 || ladder[w - 1] != ladder[i]))
                ladder[w++] = ladder[i];
        n_ladder = w;
    }

    if (!rf_refresh_elements(&r))
        goto out_of_memory;
    r.k = 1.0;
    rf_fit_scale(&r);
    rf_start_u(&r); /* the best common Uiso to start from */

    out.peaks = peaks_io;
    out.peak_count = peak_count;
    out.atoms = atoms;
    out.result = result;

    result->reflections = r.m;
    result->full_matrix =
        options->full_matrix && r.np <= options->full_matrix_limit;
    if (options->verbose) {
        printf("\n  Least-squares refinement: %lu atoms, %lu reflections, "
               "%lu parameters (%s)\n",
               (unsigned long)r.n, (unsigned long)r.m, (unsigned long)r.np,
               result->full_matrix ? "full matrix"
                                   : "gradient, blocks per atom");
        printf("  Start   : R1 %.4f, wR2 %.4f (common Uiso %.3f)\n", r.r1,
               r.wr2, r.u[0]);
    }

    max_rounds = options->max_rounds > options->rounds ? options->max_rounds
                                                       : options->rounds;
    if (max_rounds > REFINEMENT_MAX_ROUNDS)
        max_rounds = REFINEMENT_MAX_ROUNDS;
    for (round = 0;; ++round) {
        /* round == max_rounds: only the refinement of the last changes */
        int final = round == max_rounds;
        size_t n_proposals;
        size_t killed, changed, added = 0;

        rf_cycles(&r, result);
        if (options->verbose) {
            if (final)
                printf("  Final   : ");
            else
                printf("  Round %-2lu: ", (unsigned long)(round + 1));
            printf("R1 %.4f, wR2 %.4f, GooF %.2f (%lu atoms)\n", r.r1, r.wr2,
                   r.gof, (unsigned long)r.n);
        }
        /* atoms at impossible distances are killed */
        killed = rf_kill_unreasonable(&r, &out);
        if (killed != 0) {
            if (!rf_refresh_elements(&r))
                goto out_of_memory;
            rf_cycles(&r, result);
            if (options->verbose)
                printf("  Without : R1 %.4f, wR2 %.4f, GooF %.2f\n", r.r1,
                       r.wr2, r.gof);
        }
        if (final)
            break;
        result->round_r1[round] = r.r1;
        result->round_wr2[round] = r.wr2;
        result->round_atoms[round] = r.n;
        result->rounds = round + 1;
        /* the elements, by Uiso */
        n_proposals = rf_propose(&r, atoms, ladder, n_ladder, r.locked,
                                 result, proposals);
        changed = n_proposals != 0
                      ? rf_test_changes(&r, atoms, proposals, n_proposals,
                                        r.locked, &state, result, &failed)
                      : 0;
        if (failed)
            goto out_of_memory;
        /* new atoms from the difference map */
        if (options->max_new != 0) {
            added = rf_add_from_difference(&r, &out, ladder, n_ladder,
                                           &state, &failed);
            if (failed)
                goto out_of_memory;
        }
        result->round_changes[round] = changed;
        result->round_killed[round] = killed;
        result->round_added[round] = added;
        last_changes = changed + added;
        /* past the minimum, more rounds while the model changes or the
           fit still improves (wR2 down by more than converged_change) */
        if (last_changes + killed == 0 &&
            ((round + 1 >= options->rounds &&
              (round == 0 ||
               result->round_wr2[round - 1] - result->round_wr2[round] <=
                   options->converged_change *
                       result->round_wr2[round - 1])) ||
             round + 1 >= max_rounds))
            break;
        if (last_changes == 0 && round + 1 >= max_rounds)
            break;
    }
    if (r.failed)
        goto out_of_memory;
    /* the statistics of the final model, then its residual peaks */
    rf_statistics(&r);
    result->scale = r.k;
    result->r1 = r.r1;
    result->wr2 = r.wr2;
    result->gof = r.gof;
    result->atoms = r.n;
    result->parameters = r.np;
    rf_residual_peaks(&r, &out, ladder, n_ladder, &failed);
    if (failed)
        goto out_of_memory;
    peaks = *peaks_io;

    /* back to the peaks */
    for (j = 0; j < r.n; ++j) {
        size_t p = r.peak_of[j];

        peaks[p].u = r.x[3 * j] - floor(r.x[3 * j]);
        peaks[p].v = r.x[3 * j + 1] - floor(r.x[3 * j + 1]);
        peaks[p].w = r.x[3 * j + 2] - floor(r.x[3 * j + 2]);
        atoms->u_iso[p] = r.u[j];
        atoms->occupancy[p] = r.occ[j];
    }
    if (structure->sfac_count != 0) {
        atoms->unlisted_count = 0;
        for (i = 0; i < atoms->count; ++i) {
            int listed = 0;

            if (atoms->element[i] == NULL)
                continue;
            for (o = 0; o < structure->sfac_count && !listed; ++o)
                listed = element_atomic_number(structure->sfac[o]) ==
                         element_atomic_number(atoms->element[i]);
            atoms->unlisted_count += !listed;
        }
    }
    if (options->verbose)
        printf("  Model changes   : %lu heavier, %lu lighter, %lu atoms "
               "added, %lu killed, %lu rejected (%lu -> %lu atoms, %lu "
               "rounds, %lu cycles)\n",
               (unsigned long)result->heavier, (unsigned long)result->lighter,
               (unsigned long)result->added_atoms,
               (unsigned long)result->removed,
               (unsigned long)result->rejected, (unsigned long)n0,
               (unsigned long)r.n, (unsigned long)result->rounds,
               (unsigned long)result->cycles);
    result->seconds = parallel_wall_time() - start_time;
    if (options->verbose)
        printf("  Refinement time : %.2f s\n", result->seconds);
    snprintf(text, sizeof(text),
             "Refined %lu atoms: R1 %.4f, wR2 %.4f; %lu element changes, "
             "%lu added, %lu killed.",
             (unsigned long)r.n, r.r1, r.wr2,
             (unsigned long)(result->heavier + result->lighter),
             (unsigned long)result->added_atoms,
             (unsigned long)result->removed);
    set_message(message, message_capacity, text);
    free(state.x);
    free(state.u);
    free(state.z);
    free(proposals);
    rf_free(&r);
    return SOLUTION_STATUS_OK;

out_of_memory:
    free(state.x);
    free(state.u);
    free(state.z);
    free(proposals);
    rf_free(&r);
    refinement_result_free(result);
    set_message(message, message_capacity,
                "Out of memory during the refinement.");
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}
