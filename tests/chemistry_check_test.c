/*
 * Unit test of chemistry_check.c on hand-made geometry (cartesian A in a
 * 30 A cubic cell).  Build and run from the project folder:
 *
 *   gcc -std=c99 -O2 -I. tests/chemistry_check_test.c direct_methods.c \
 *       symmetry_recovery.c atom_assignment.c structure_building.c \
 *       educational.c intrinsic_phasing.c charge_flipping.c fft.c \
 *       parallel.c refinement.c parameters.c chemistry_check.c \
 *       -o chemistry_check_test -lm && ./chemistry_check_test
 */
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "jardin.h"

#define CELL 30.0
#define MAX_ATOMS 64

static int failures;

static void expect(int ok, const char *what)
{
    printf("%s  %s\n", ok ? "ok  " : "FAIL", what);
    if (!ok)
        ++failures;
}

typedef struct {
    PattersonPeak peaks[MAX_ATOMS];
    const char *element[MAX_ATOMS];
    size_t n;
} Model;

static size_t add(Model *m, const char *element, double x, double y,
                  double z)
{
    PattersonPeak *p = &m->peaks[m->n];

    memset(p, 0, sizeof(*p));
    p->u = x / CELL;
    p->v = y / CELL;
    p->w = z / CELL;
    m->element[m->n] = element;
    return m->n++;
}

static void run(Model *m, char **sfac, size_t sfac_count, char **ops,
                size_t op_count, ChemistryCheckResult *result)
{
    StructureData s;
    AtomAssignmentResult atoms;
    ChemistryCheckOptions o;
    char message[200];

    memset(&s, 0, sizeof(s));
    s.cell.a = s.cell.b = s.cell.c = CELL;
    s.cell.alpha = s.cell.beta = s.cell.gamma = 90.0;
    s.cell.has_cell = 1;
    s.sfac = sfac;
    s.sfac_count = sfac_count;
    s.symmetry_operations = ops;
    s.symmetry_operation_count = op_count;
    memset(&atoms, 0, sizeof(atoms));
    atoms.count = m->n;
    atoms.element = m->element;
    chemistry_check_options_init(&o);
    expect(chemistry_check(&s, m->peaks, m->n, &atoms, &o, result, message,
                           sizeof(message)) == SOLUTION_STATUS_OK,
           "chemistry_check runs");
}

int main(void)
{
    static char *sfac_cnos[] = {"C", "N", "O", "S", "Cl"};
    static char *sfac_cnocl[] = {"C", "N", "O", "Cl"};
    static char *p_1[] = {"x,y,z", "-x,-y,-z"};
    ChemistryCheckResult r;
    Model m;
    size_t o3, iso, cl, acute, ring[3];
    double c60 = cos(60.0 * 3.14159265358979 / 180.0);
    double s60 = sin(60.0 * 3.14159265358979 / 180.0);
    double c75 = cos(75.0 * 3.14159265358979 / 180.0);
    double s75 = sin(75.0 * 3.14159265358979 / 180.0);
    int k;

    /* 1. "O" with three C at 1.47 A, trigonal planar -> N */
    memset(&m, 0, sizeof(m));
    o3 = add(&m, "O", 5, 5, 5);
    add(&m, "C", 5 + 1.47, 5, 5);
    add(&m, "C", 5 - 1.47 * c60, 5 + 1.47 * s60, 5);
    add(&m, "C", 5 - 1.47 * c60, 5 - 1.47 * s60, 5);
    /* 2. an isolated "C" -> O (water) */
    iso = add(&m, "C", 25, 25, 25);
    /* 3. "Cl" bonded to two C at 1.80 A, 120 deg -> S */
    cl = add(&m, "Cl", 15, 5, 5);
    add(&m, "C", 15 + 1.80, 5, 5);
    add(&m, "C", 15 - 1.80 * c60, 5 + 1.80 * s60, 5);
    /* 4. N with two C at 75 deg: acute (the C are 1.79 A apart, but 75
       deg is no three-membered ring angle) */
    acute = add(&m, "N", 5, 20, 5);
    add(&m, "C", 5 + 1.47, 20, 5);
    add(&m, "C", 5 + 1.47 * c75, 20 + 1.47 * s75, 5);
    /* 5. cyclopropane: 60 deg angles are fine */
    ring[0] = add(&m, "C", 20, 15, 15);
    ring[1] = add(&m, "C", 20 + 1.51, 15, 15);
    ring[2] = add(&m, "C", 20 + 1.51 * c60, 15 + 1.51 * s60, 15);

    printf("== P1, SFAC C N O S Cl\n");
    run(&m, sfac_cnos, 5, NULL, 0, &r);
    expect(strcmp(m.element[o3], "N") == 0, "O with 3 C -> N");
    expect(strcmp(m.element[iso], "O") == 0, "isolated C -> O");
    expect(strcmp(m.element[cl], "S") == 0, "Cl with 2 C -> S");
    expect((r.flags[acute] & CHEMISTRY_FLAG_ANGLE) != 0,
           "75 deg at N flagged");
    for (k = 0; k < 3; ++k)
        expect((r.flags[ring[k]] & CHEMISTRY_FLAG_ANGLE) == 0,
               "cyclopropane angle not flagged");
    expect(r.changed == 3, "3 changes");
    /* CHEM counts distances only: O3 3 x 120 good; N 1 x 75 and its two C
       (1.79 A apart) 2 more, bad; ring 3 x 60 bad; Cl at 1.80 A is just
       outside 1.1-1.8 */
    expect(r.chem_angles == 9 && r.chem_good == 3, "CHEM 3 of 9 angles");
    expect(strcmp(r.initial_element[o3], "O") == 0, "initial element kept");
    chemistry_check_result_free(&r);

    printf("== P1, SFAC without S: the Cl change is only suggested\n");
    m.element[o3] = "O";
    m.element[iso] = "C";
    m.element[cl] = "Cl";
    run(&m, sfac_cnocl, 4, NULL, 0, &r);
    expect(strcmp(m.element[cl], "Cl") == 0, "Cl kept");
    expect((r.flags[cl] & CHEMISTRY_FLAG_SUGGESTED) != 0, "S suggested");
    expect(r.changed == 2 && r.suggested == 1, "2 changed, 1 suggested");
    chemistry_check_result_free(&r);

    printf("== P-1: an O bonded to its own inversion image and two C -> N\n");
    memset(&m, 0, sizeof(m));
    o3 = add(&m, "O", 0.735, 0, 0); /* its image at -0.735: 1.47 A */
    add(&m, "C", 0.735 + 0.5, 1.3, 0);
    add(&m, "C", 0.735 + 0.5, -1.3, 0);
    run(&m, sfac_cnos, 5, p_1, 2, &r);
    expect(strcmp(m.element[o3], "N") == 0, "O-O'(-x,-y,-z) + 2 C -> N");
    chemistry_check_result_free(&r);

    printf("== short contact\n");
    memset(&m, 0, sizeof(m));
    add(&m, "C", 10, 10, 10);
    add(&m, "C", 10.9, 10, 10); /* 0.9 A < 0.8 x 1.52 */
    add(&m, "O", 10, 11.43, 10);
    run(&m, sfac_cnos, 5, NULL, 0, &r);
    expect((r.flags[0] & CHEMISTRY_FLAG_SHORT) &&
               (r.flags[1] & CHEMISTRY_FLAG_SHORT),
           "0.9 A C-C flagged on both atoms");
    expect(r.changed == 0, "a 0.9 A contact is not taken for C=O");
    chemistry_check_result_free(&r);

    printf("== terminal C 1.14 A from C -> O; phosphine 'Cl' -> P\n");
    {
        static char *sfac[] = {"C", "N", "O", "F", "P", "Cl"};
        size_t co, mid, pcl;

        memset(&m, 0, sizeof(m));
        add(&m, "C", 5, 5, 5);
        mid = add(&m, "C", 6.45, 5, 5);
        co = add(&m, "C", 7.59, 5, 5);
        pcl = add(&m, "Cl", 15, 15, 15);
        add(&m, "C", 16.84, 15, 15);
        add(&m, "C", 15 - 1.84 * c60, 15 + 1.84 * s60, 15);
        add(&m, "N", 15 - 1.70 * c60, 15 - 1.70 * s60, 15.3);
        run(&m, sfac, 6, NULL, 0, &r);
        expect(strcmp(m.element[co], "O") == 0, "terminal C at 1.14 -> O");
        expect(strcmp(m.element[mid], "C") == 0, "its partner stays C");
        expect(strcmp(m.element[pcl], "P") == 0, "Cl with 3 bonds -> P");
        chemistry_check_result_free(&r);
    }

    printf("== PF6-: six terminal ligands of P -> F\n");
    {
        static char *sfac[] = {"C", "N", "O", "F", "P"};
        static const char *lig[6] = {"O", "O", "O", "N", "F", "F"};
        static const double dir[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0},
                                         {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
        size_t first;

        memset(&m, 0, sizeof(m));
        add(&m, "P", 15, 15, 15);
        first = m.n;
        for (k = 0; k < 6; ++k)
            add(&m, lig[k], 15 + 1.6 * dir[k][0], 15 + 1.6 * dir[k][1],
                15 + 1.6 * dir[k][2]);
        run(&m, sfac, 5, NULL, 0, &r);
        for (k = 0; k < 6; ++k)
            expect(strcmp(m.element[first + k], "F") == 0, "ligand -> F");
        expect(r.changed == 4, "4 changes");
        chemistry_check_result_free(&r);
    }

    printf(failures ? "\n%d FAILED\n" : "\nall passed\n", failures);
    return failures != 0;
}
