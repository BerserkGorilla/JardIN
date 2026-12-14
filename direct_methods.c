#include <ctype.h>
#include <math.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "jardin.h"

char *copy_string(const char *text)
{
    size_t length;
    char *copy;

    if (text == NULL)
        return NULL;
    length = strlen(text) + 1;
    copy = (char *)malloc(length);
    if (copy != NULL)
        memcpy(copy, text, length);
    return copy;
}

int reserve_array(void **array, size_t *capacity, size_t needed,
                         size_t element_size)
{
    size_t new_capacity;
    void *new_array;

    if (needed <= *capacity)
        return 1;
    new_capacity = *capacity == 0 ? 8 : *capacity;
    while (new_capacity < needed) {
        if (new_capacity > SIZE_MAX / 2)
            return 0;
        new_capacity *= 2;
    }
    if (element_size != 0 && new_capacity > SIZE_MAX / element_size)
        return 0;
    new_array = realloc(*array, new_capacity * element_size);
    if (new_array == NULL)
        return 0;
    *array = new_array;
    *capacity = new_capacity;
    return 1;
}

void crystal_data_init(CrystalData *data)
{
    if (data != NULL)
        memset(data, 0, sizeof(*data));
}

CrystalData *crystal_data_create(void)
{
    CrystalData *data = (CrystalData *)malloc(sizeof(*data));
    if (data != NULL)
        crystal_data_init(data);
    return data;
}

void hkl_data_free(HklData *hkl)
{
    size_t i;
    size_t j;

    if (hkl == NULL)
        return;
    for (i = 0; i < hkl->reflection_count; ++i) {
        for (j = 0; j < hkl->reflections[i].value_count; ++j)
            free(hkl->reflections[i].values[j].raw_value);
        free(hkl->reflections[i].values);
    }
    free(hkl->reflections);
    for (i = 0; i < hkl->column_count; ++i)
        free(hkl->columns[i]);
    free(hkl->columns);
    free(hkl->source_path);
    memset(hkl, 0, sizeof(*hkl));
}

void crystal_data_free(CrystalData *data)
{
    size_t i;

    if (data == NULL)
        return;

    hkl_data_free(&data->hkl);

    for (i = 0; i < data->structure.symmetry_operation_count; ++i)
        free(data->structure.symmetry_operations[i]);
    free(data->structure.symmetry_operations);
    for (i = 0; i < data->structure.atom_count; ++i) {
        free(data->structure.atoms[i].label);
        free(data->structure.atoms[i].element);
    }
    free(data->structure.atoms);
    for (i = 0; i < data->structure.sfac_count; ++i)
        free(data->structure.sfac[i]);
    free(data->structure.sfac);
    free(data->structure.unit);
    free(data->structure.space_group);
    free(data->structure.source_path);
    crystal_data_init(data);
}

void crystal_data_destroy(CrystalData *data)
{
    if (data != NULL) {
        crystal_data_free(data);
        free(data);
    }
}

SolutionStatus crystal_data_set_source_paths(CrystalData *data,
                                             const char *structure_path,
                                             const char *hkl_path)
{
    char *structure_copy;
    char *hkl_copy;

    if (data == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    structure_copy = copy_string(structure_path);
    hkl_copy = copy_string(hkl_path);
    if ((structure_path != NULL && structure_copy == NULL) ||
        (hkl_path != NULL && hkl_copy == NULL)) {
        free(structure_copy);
        free(hkl_copy);
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    free(data->structure.source_path);
    free(data->hkl.source_path);
    data->structure.source_path = structure_copy;
    data->hkl.source_path = hkl_copy;
    return SOLUTION_STATUS_OK;
}

SolutionStatus crystal_data_set_cell(CrystalData *data, double a, double b,
                                     double c, double alpha, double beta,
                                     double gamma, double wavelength)
{
    if (data == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    data->structure.cell.a = a;
    data->structure.cell.b = b;
    data->structure.cell.c = c;
    data->structure.cell.alpha = alpha;
    data->structure.cell.beta = beta;
    data->structure.cell.gamma = gamma;
    data->structure.cell.wavelength = wavelength;
    data->structure.cell.has_cell = 1;
    return SOLUTION_STATUS_OK;
}

SolutionStatus crystal_data_set_space_group(CrystalData *data,
                                            const char *space_group)
{
    char *copy;

    if (data == NULL || space_group == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    copy = copy_string(space_group);
    if (copy == NULL)
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    free(data->structure.space_group);
    data->structure.space_group = copy;
    return SOLUTION_STATUS_OK;
}

SolutionStatus crystal_data_add_symmetry_operation(CrystalData *data,
                                                   const char *operation)
{
    char *copy;

    if (data == NULL || operation == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    copy = copy_string(operation);
    if (copy == NULL)
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    if (!reserve_array((void **)&data->structure.symmetry_operations,
                       &data->structure.symmetry_operation_capacity,
                       data->structure.symmetry_operation_count + 1,
                       sizeof(*data->structure.symmetry_operations))) {
        free(copy);
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    data->structure.symmetry_operations[
        data->structure.symmetry_operation_count++] = copy;
    return SOLUTION_STATUS_OK;
}

SolutionStatus crystal_data_add_atom(CrystalData *data, const char *label,
                                     const char *element, double x, double y,
                                     double z, double occupancy, double u_iso)
{
    StructureAtom atom;

    if (data == NULL || label == NULL || element == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    memset(&atom, 0, sizeof(atom));
    atom.label = copy_string(label);
    atom.element = copy_string(element);
    if (atom.label == NULL || atom.element == NULL) {
        free(atom.label);
        free(atom.element);
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    atom.x = x;
    atom.y = y;
    atom.z = z;
    atom.occupancy = occupancy;
    atom.u_iso = u_iso;
    if (!reserve_array((void **)&data->structure.atoms,
                       &data->structure.atom_capacity,
                       data->structure.atom_count + 1,
                       sizeof(*data->structure.atoms))) {
        free(atom.label);
        free(atom.element);
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    data->structure.atoms[data->structure.atom_count++] = atom;
    return SOLUTION_STATUS_OK;
}

static const char *const ELEMENT_SYMBOLS[] = {
    "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg",
    "Al", "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr",
    "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf",
    "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po",
    "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm",
    "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs",
    "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"};

/* Returns the canonical symbol ("Br" for "BR"/"br"), or NULL if `text` is
   not a chemical element symbol. */
const char *element_symbol_canonical(const char *text)
{
    size_t i;

    if (text == NULL)
        return NULL;
    for (i = 0; i < sizeof(ELEMENT_SYMBOLS) / sizeof(ELEMENT_SYMBOLS[0]);
         ++i) {
        const char *a = ELEMENT_SYMBOLS[i];
        const char *b = text;

        while (*a != '\0' && *b != '\0' &&
               tolower((unsigned char)*a) == tolower((unsigned char)*b)) {
            ++a;
            ++b;
        }
        if (*a == '\0' && *b == '\0')
            return ELEMENT_SYMBOLS[i];
    }
    return NULL;
}

/* Atomic number of an element symbol (case-insensitive), 0 if none. */
int element_atomic_number(const char *symbol)
{
    const char *canonical = element_symbol_canonical(symbol);
    size_t i;

    if (canonical == NULL)
        return 0;
    for (i = 0; i < sizeof(ELEMENT_SYMBOLS) / sizeof(ELEMENT_SYMBOLS[0]); ++i)
        if (ELEMENT_SYMBOLS[i] == canonical)
            return (int)i + 1;
    return 0;
}

/* Element symbol of an atomic number (1..118), NULL otherwise. */
const char *element_symbol_from_number(int z)
{
    if (z < 1 || (size_t)z > sizeof(ELEMENT_SYMBOLS) / sizeof(ELEMENT_SYMBOLS[0]))
        return NULL;
    return ELEMENT_SYMBOLS[z - 1];
}

/* Appends a SHELX SFAC entry; rejects anything but an element symbol. */
SolutionStatus crystal_data_add_sfac(CrystalData *data, const char *element)
{
    const char *symbol;
    char *copy;
    StructureData *s;

    if (data == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    symbol = element_symbol_canonical(element);
    if (symbol == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    s = &data->structure;
    copy = copy_string(symbol);
    if (copy == NULL)
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    if (!reserve_array((void **)&s->sfac, &s->sfac_capacity,
                       s->sfac_count + 1, sizeof(*s->sfac))) {
        free(copy);
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    s->sfac[s->sfac_count++] = copy;
    s->has_unit = 0; /* UNIT must be set again for the new SFAC list */
    return SOLUTION_STATUS_OK;
}

/* Sets the UNIT values; there must be exactly one per SFAC entry. */
SolutionStatus crystal_data_set_unit(CrystalData *data, const double *units,
                                     size_t count)
{
    StructureData *s;
    double *copy;
    size_t i;

    if (data == NULL || units == NULL || count == 0)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    s = &data->structure;
    if (count != s->sfac_count)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    for (i = 0; i < count; ++i)
        if (!(units[i] >= 0.0))
            return SOLUTION_STATUS_INVALID_ARGUMENT;
    copy = (double *)malloc(count * sizeof(*copy));
    if (copy == NULL)
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    memcpy(copy, units, count * sizeof(*copy));
    free(s->unit);
    s->unit = copy;
    s->has_unit = 1;
    return SOLUTION_STATUS_OK;
}

SolutionStatus crystal_data_add_hkl_column(CrystalData *data,
                                           const char *column_name)
{
    char *copy;

    if (data == NULL || column_name == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    copy = copy_string(column_name);
    if (copy == NULL)
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    if (!reserve_array((void **)&data->hkl.columns,
                       &data->hkl.column_capacity,
                       data->hkl.column_count + 1,
                       sizeof(*data->hkl.columns))) {
        free(copy);
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    data->hkl.columns[data->hkl.column_count++] = copy;
    return SOLUTION_STATUS_OK;
}

SolutionStatus crystal_data_add_reflection(
    CrystalData *data, int h, int k, int l, const double *values,
    const unsigned char *present, const char *const *raw_values,
    size_t value_count)
{
    Reflection reflection;
    size_t i;

    if (data == NULL ||
        (value_count != 0 && values == NULL && raw_values == NULL))
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    memset(&reflection, 0, sizeof(reflection));
    reflection.h = h;
    reflection.k = k;
    reflection.l = l;
    reflection.value_count = value_count;
    if (value_count != 0) {
        reflection.values = (HklValue *)calloc(value_count,
                                                sizeof(*reflection.values));
        if (reflection.values == NULL)
            return SOLUTION_STATUS_OUT_OF_MEMORY;
        for (i = 0; i < value_count; ++i) {
            reflection.values[i].value = values == NULL ? 0.0 : values[i];
            reflection.values[i].present =
                present == NULL ? values != NULL : present[i] != 0;
            if (raw_values != NULL && raw_values[i] != NULL) {
                reflection.values[i].raw_value = copy_string(raw_values[i]);
                if (reflection.values[i].raw_value == NULL) {
                    while (i != 0)
                        free(reflection.values[--i].raw_value);
                    free(reflection.values);
                    return SOLUTION_STATUS_OUT_OF_MEMORY;
                }
            }
        }
    }
    if (!reserve_array((void **)&data->hkl.reflections,
                       &data->hkl.reflection_capacity,
                       data->hkl.reflection_count + 1,
                       sizeof(*data->hkl.reflections))) {
        for (i = 0; i < value_count; ++i)
            free(reflection.values[i].raw_value);
        free(reflection.values);
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    data->hkl.reflections[data->hkl.reflection_count++] = reflection;
    return SOLUTION_STATUS_OK;
}

/* ------------------------------------------------------------------------
 * Laue-group merging and expansion to P1
 * ------------------------------------------------------------------------
 *
 * The Laue group is built from the rotational parts of the symmetry
 * operations stored in CrystalData (CIF "_symmetry_equiv_pos_as_xyz" or
 * SHELX "SYMM" strings).  Translations (screw axes, glides, centring) do not
 * affect intensity equivalence and are ignored.  The identity and the
 * inversion centre (Friedel's law) are always added and the set is closed
 * under multiplication, so SHELX input that omits x,y,z or relies on LATT
 * for the centre of symmetry still yields the correct Laue group.
 *
 * With real-space operation x' = R x + t, reflection h (row vector) is
 * equivalent to h R.
 */

#define HKL_COLUMN_AUTO (-1)
#define HKL_COLUMN_NONE (-2)
#define MAX_LAUE_OPERATIONS 48

typedef struct {
    int value_column; /* intensity column; HKL_COLUMN_AUTO to detect */
    int sigma_column; /* sigma column; HKL_COLUMN_AUTO or HKL_COLUMN_NONE */
    int verbose;      /* print a summary and write <name>_P1expanded.hkl */
    const char *output_path; /* overrides the derived verbose file name */
    int expand_to_p1; /* 1: all equivalents (default); 0: unique set only */
} HklMergeOptions;

typedef struct {
    size_t input_reflections;    /* records supplied */
    size_t merged_reflections;   /* records that entered the merge */
    size_t unique_reflections;   /* unique reflections in the Laue group */
    size_t expanded_reflections; /* reflections after expansion to P1 */
    size_t laue_order;           /* number of Laue-group operations */
    char laue_class[8];          /* e.g. "2/m", "mmm", "6/mmm" */
    int value_column;            /* resolved intensity column */
    int sigma_column;            /* resolved sigma column or HKL_COLUMN_NONE */
    double r_int;                /* sum|I - <I>| / sum I over multiples */
    double r_sigma;              /* sum sigma(<I>) / sum <I> */
    double output_scale;         /* scale applied in the verbose file */
} HklMergeStats;

typedef struct {
    RotationMatrix ops[MAX_LAUE_OPERATIONS];
    size_t count;
} LaueGroup;

typedef struct {
    int key[3];
    size_t index;
} CanonicalEntry;

/*
 * Adds `count` reflections in one call (ctypes-friendly): hkl holds 3 count
 * indices, values and present value_count entries per reflection (present
 * may be NULL: all present).  Same as crystal_data_add_reflection for each.
 */
SolutionStatus crystal_data_add_reflections(CrystalData *data,
                                            const int *hkl,
                                            const double *values,
                                            const unsigned char *present,
                                            size_t value_count, size_t count)
{
    size_t r;

    if (data == NULL || (count != 0 && hkl == NULL) ||
        (value_count != 0 && count != 0 && values == NULL))
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    if (!reserve_array((void **)&data->hkl.reflections,
                       &data->hkl.reflection_capacity,
                       data->hkl.reflection_count + count,
                       sizeof(*data->hkl.reflections)))
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    for (r = 0; r < count; ++r) {
        SolutionStatus status = crystal_data_add_reflection(
            data, hkl[3 * r], hkl[3 * r + 1], hkl[3 * r + 2],
            value_count != 0 ? &values[r * value_count] : NULL,
            present != NULL ? &present[r * value_count] : NULL, NULL,
            value_count);

        if (status != SOLUTION_STATUS_OK)
            return status;
    }
    return SOLUTION_STATUS_OK;
}

void hkl_merge_options_init(HklMergeOptions *options)
{
    if (options == NULL)
        return;
    options->value_column = HKL_COLUMN_AUTO;
    options->sigma_column = HKL_COLUMN_AUTO;
    options->verbose = 0;
    options->output_path = NULL;
    options->expand_to_p1 = 1;
}

void write_shelx_text(FILE *file, const char *keyword, const char *text)
{
    const char *p = text != NULL ? text : "";
    const char *key = keyword;

    do {
        size_t room = 80 - strlen(key) - 1;
        size_t length = strlen(p);
        size_t cut = length;

        if (length > room) {
            cut = room;
            while (cut > 0 && p[cut] != ' ')
                --cut;
            if (cut == 0)
                cut = room; /* one word longer than a line */
        }
        fprintf(file, "%s %.*s\n", key, (int)cut, p);
        p += cut;
        while (*p == ' ')
            ++p;
        key = "REM";
    } while (*p != '\0');
}

void set_message(char *message, size_t capacity, const char *text)
{
    if (message != NULL && capacity != 0)
        snprintf(message, capacity, "%s", text);
}

static int axis_index(char c)
{
    switch (tolower((unsigned char)c)) {
    case 'x':
        return 0;
    case 'y':
        return 1;
    case 'z':
        return 2;
    default:
        return -1;
    }
}

/* Parses an unsigned decimal or fraction ("2", "0.5", "1/2"). */
static int parse_symop_number(const char **cursor, const char *end,
                              double *number)
{
    const char *p = *cursor;
    double value = 0.0;
    double scale = 0.1;
    double denominator = 0.0;
    int digits = 0;

    while (p < end && isdigit((unsigned char)*p)) {
        value = value * 10.0 + (*p++ - '0');
        ++digits;
    }
    if (p < end && *p == '.') {
        ++p;
        while (p < end && isdigit((unsigned char)*p)) {
            value += (*p++ - '0') * scale;
            scale *= 0.1;
            ++digits;
        }
    }
    if (digits == 0)
        return 0;
    if (p < end && *p == '/') {
        ++p;
        digits = 0;
        while (p < end && isdigit((unsigned char)*p)) {
            denominator = denominator * 10.0 + (*p++ - '0');
            ++digits;
        }
        if (digits == 0 || denominator == 0.0)
            return 0;
        value /= denominator;
    }
    *cursor = p;
    *number = value;
    return 1;
}

/* Parses one component such as "-x+y+1/2" into a row of the rotation and
   its translation. */
static int parse_symop_component(const char *text, const char *end,
                                 int row[3], double *translation)
{
    const char *p = text;
    int found_axis = 0;

    row[0] = row[1] = row[2] = 0;
    *translation = 0.0;
    while (p < end) {
        int sign = 1;
        int has_number = 0;
        int axis;
        double number = 1.0;

        while (p < end &&
               (isspace((unsigned char)*p) || *p == '+' || *p == '-')) {
            if (*p == '-')
                sign = -sign;
            ++p;
        }
        if (p >= end)
            break;
        if (isdigit((unsigned char)*p) || *p == '.') {
            if (!parse_symop_number(&p, end, &number))
                return 0;
            has_number = 1;
            while (p < end && isspace((unsigned char)*p))
                ++p;
            if (p < end && *p == '*') {
                ++p;
                while (p < end && isspace((unsigned char)*p))
                    ++p;
            }
        }
        axis = p < end ? axis_index(*p) : -1;
        if (axis >= 0) {
            double coefficient = sign * number;
            double rounded = floor(coefficient + 0.5);

            if (fabs(coefficient - rounded) > 1e-6)
                return 0;
            row[axis] += (int)rounded;
            found_axis = 1;
            ++p;
        } else if (!has_number) {
            return 0; /* unexpected character */
        } else {
            *translation += sign * number; /* a bare number: translation */
        }
    }
    return found_axis;
}

/* Parses "x,y,z"-style operations into rotation and translation (wrapped
   to [0,1)). */
int parse_symop(const char *text, RotationMatrix *rotation,
                       double translation[3])
{
    const char *start;
    const char *end;
    const char *p;
    int component = 0;

    if (text == NULL)
        return 0;
    start = text;
    end = text + strlen(text);
    while (start < end && (isspace((unsigned char)*start) || *start == '\'' ||
                           *start == '"'))
        ++start;
    while (end > start && (isspace((unsigned char)end[-1]) ||
                           end[-1] == '\'' || end[-1] == '"'))
        --end;

    p = start;
    while (component < 3) {
        const char *comma = p;

        while (comma < end && *comma != ',')
            ++comma;
        if (component < 2 && comma == end)
            return 0;
        if (component == 2 && comma != end)
            return 0;
        if (!parse_symop_component(p, comma, rotation->m[component],
                                   &translation[component]))
            return 0;
        translation[component] -= floor(translation[component]);
        ++component;
        p = comma + 1;
    }
    return 1;
}

static int parse_symop_rotation(const char *text, RotationMatrix *rotation)
{
    double translation[3];

    return parse_symop(text, rotation, translation);
}

static int rotation_determinant(const RotationMatrix *r)
{
    const int (*m)[3] = r->m;

    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
           m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
           m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

static void rotation_multiply(const RotationMatrix *a, const RotationMatrix *b,
                              RotationMatrix *product)
{
    int i;
    int j;
    int k;

    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            product->m[i][j] = 0;
            for (k = 0; k < 3; ++k)
                product->m[i][j] += a->m[i][k] * b->m[k][j];
        }
    }
}

static int laue_group_contains(const LaueGroup *group,
                               const RotationMatrix *rotation)
{
    size_t i;

    for (i = 0; i < group->count; ++i)
        if (memcmp(group->ops[i].m, rotation->m, sizeof(rotation->m)) == 0)
            return 1;
    return 0;
}

/* Returns 0 on success, 1 if the group grows beyond 48 operations. */
static int laue_group_add(LaueGroup *group, const RotationMatrix *rotation)
{
    if (laue_group_contains(group, rotation))
        return 0;
    if (group->count == MAX_LAUE_OPERATIONS)
        return 1;
    group->ops[group->count++] = *rotation;
    return 0;
}

/* Closure of the rotation parts of the symmetry operations (plus the
   identity, and the inversion when `add_inversion` is set). */
static SolutionStatus build_rotation_group(const StructureData *structure,
                                           LaueGroup *group, int add_inversion,
                                           char *message,
                                           size_t message_capacity)
{
    static const RotationMatrix identity = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    static const RotationMatrix inversion = {
        {{-1, 0, 0}, {0, -1, 0}, {0, 0, -1}}};
    size_t i;
    size_t j;
    int changed;
    char text[192];

    group->count = 0;
    laue_group_add(group, &identity);
    if (add_inversion)
        laue_group_add(group, &inversion);
    for (i = 0; i < structure->symmetry_operation_count; ++i) {
        RotationMatrix rotation;
        int determinant;

        if (!parse_symop_rotation(structure->symmetry_operations[i],
                                  &rotation)) {
            snprintf(text, sizeof(text),
                     "Cannot parse symmetry operation '%s'.",
                     structure->symmetry_operations[i]);
            set_message(message, message_capacity, text);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
        determinant = rotation_determinant(&rotation);
        if (determinant != 1 && determinant != -1) {
            snprintf(text, sizeof(text),
                     "Symmetry operation '%s' is not a rotation "
                     "(determinant %d).",
                     structure->symmetry_operations[i], determinant);
            set_message(message, message_capacity, text);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
        if (laue_group_add(group, &rotation))
            goto too_large;
    }

    do {
        changed = 0;
        for (i = 0; i < group->count; ++i) {
            for (j = 0; j < group->count; ++j) {
                RotationMatrix product;

                rotation_multiply(&group->ops[i], &group->ops[j], &product);
                if (!laue_group_contains(group, &product)) {
                    if (laue_group_add(group, &product))
                        goto too_large;
                    changed = 1;
                }
            }
        }
    } while (changed);
    return SOLUTION_STATUS_OK;

too_large:
    set_message(message, message_capacity,
                "The symmetry operations do not form a crystallographic "
                "point group (more than 48 operations).");
    return SOLUTION_STATUS_INVALID_ARGUMENT;
}

/* Order of a proper rotation from its trace: 3->1, -1->2, 0->3, 1->4, 2->6. */
static int proper_rotation_order(const RotationMatrix *r)
{
    switch (r->m[0][0] + r->m[1][1] + r->m[2][2]) {
    case 3:
        return 1;
    case -1:
        return 2;
    case 0:
        return 3;
    case 1:
        return 4;
    case 2:
        return 6;
    default:
        return 0;
    }
}

static const char *laue_class_name(const LaueGroup *group)
{
    size_t i;
    int max_order = 1;

    for (i = 0; i < group->count; ++i) {
        if (rotation_determinant(&group->ops[i]) == 1) {
            int order = proper_rotation_order(&group->ops[i]);
            if (order > max_order)
                max_order = order;
        }
    }
    switch (group->count) {
    case 2:
        return "-1";
    case 4:
        return "2/m";
    case 6:
        return "-3";
    case 8:
        return max_order == 4 ? "4/m" : "mmm";
    case 12:
        return max_order == 6 ? "6/m" : "-3m";
    case 16:
        return "4/mmm";
    case 24:
        return max_order == 6 ? "6/mmm" : "m-3";
    case 48:
        return "m-3m";
    default:
        return "?";
    }
}

void apply_rotation(const RotationMatrix *r, int h, int k, int l,
                           int out[3])
{
    int j;

    for (j = 0; j < 3; ++j)
        out[j] = h * r->m[0][j] + k * r->m[1][j] + l * r->m[2][j];
}

int compare_hkl(const int a[3], const int b[3])
{
    int i;

    for (i = 0; i < 3; ++i) {
        if (a[i] != b[i])
            return a[i] < b[i] ? -1 : 1;
    }
    return 0;
}

/* The representative of an orbit is its lexicographically largest member. */
static void canonical_hkl(const LaueGroup *group, int h, int k, int l,
                          int key[3])
{
    size_t i;
    int candidate[3];

    key[0] = h;
    key[1] = k;
    key[2] = l;
    for (i = 0; i < group->count; ++i) {
        apply_rotation(&group->ops[i], h, k, l, candidate);
        if (compare_hkl(candidate, key) > 0)
            memcpy(key, candidate, sizeof(candidate));
    }
}

static int compare_canonical_entries(const void *a, const void *b)
{
    const CanonicalEntry *x = (const CanonicalEntry *)a;
    const CanonicalEntry *y = (const CanonicalEntry *)b;
    int order = compare_hkl(x->key, y->key);

    if (order != 0)
        return order;
    return x->index < y->index ? -1 : (x->index > y->index);
}

static int compare_reflections(const void *a, const void *b)
{
    const Reflection *x = (const Reflection *)a;
    const Reflection *y = (const Reflection *)b;
    int hx[3];
    int hy[3];

    hx[0] = x->h;
    hx[1] = x->k;
    hx[2] = x->l;
    hy[0] = y->h;
    hy[1] = y->k;
    hy[2] = y->l;
    return compare_hkl(hx, hy);
}

static int contains_ci(const char *text, const char *needle)
{
    size_t n = strlen(needle);

    for (; *text != '\0'; ++text) {
        size_t i = 0;
        while (i < n && text[i] != '\0' &&
               tolower((unsigned char)text[i]) ==
                   tolower((unsigned char)needle[i]))
            ++i;
        if (i == n)
            return 1;
    }
    return 0;
}

static int equals_ci(const char *a, const char *b)
{
    while (*a != '\0' && *b != '\0') {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b))
            return 0;
        ++a;
        ++b;
    }
    return *a == *b;
}

/*
 * Picks the intensity and sigma columns.  Plain SHELX HKL files have no
 * column names: column 0 is I (or F^2) and column 1 is sigma.  For CIF
 * reflection loops the *_meas column and its *_sigma partner are preferred.
 */
static SolutionStatus resolve_merge_columns(const HklData *hkl,
                                            size_t column_count,
                                            const HklMergeOptions *options,
                                            int *value_column,
                                            int *sigma_column, char *message,
                                            size_t message_capacity)
{
    int value = options->value_column;
    int sigma = options->sigma_column;
    size_t i;

    if (value == HKL_COLUMN_AUTO) {
        value = 0;
        if (hkl->column_count != 0) {
            static const char *const preferred[] = {
                "F_squared_meas", "intensity_meas", "F_meas"};
            size_t p;
            int found = -1;

            for (p = 0; p < 3 && found < 0; ++p)
                for (i = 0; i < hkl->column_count && found < 0; ++i)
                    if (contains_ci(hkl->columns[i], preferred[p]))
                        found = (int)i;
            for (i = 0; i < hkl->column_count && found < 0; ++i)
                if (!contains_ci(hkl->columns[i], "sigma"))
                    found = (int)i;
            value = found < 0 ? 0 : found;
        }
    }
    if (value < 0 || (size_t)value >= column_count) {
        set_message(message, message_capacity,
                    "The intensity column is out of range.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }

    if (sigma == HKL_COLUMN_AUTO) {
        sigma = HKL_COLUMN_NONE;
        if (hkl->column_count != 0) {
            const char *name = hkl->columns[value];
            const char *meas = NULL;
            const char *p;

            for (p = name; *p != '\0'; ++p)
                if (contains_ci(p, "meas") && !contains_ci(p + 1, "meas")) {
                    meas = p;
                    break;
                }
            if (meas != NULL) {
                char partner[256];
                size_t prefix = (size_t)(meas - name);

                if (prefix + strlen(meas) + 2 < sizeof(partner)) {
                    memcpy(partner, name, prefix);
                    snprintf(partner + prefix, sizeof(partner) - prefix,
                             "sigma%s", meas + 4);
                    for (i = 0; i < hkl->column_count; ++i)
                        if (equals_ci(hkl->columns[i], partner))
                            sigma = (int)i;
                }
            }
            for (i = 0; i < hkl->column_count && sigma < 0; ++i)
                if ((int)i != value && contains_ci(hkl->columns[i], "sigma"))
                    sigma = (int)i;
        } else if (column_count >= 2 && value != 1) {
            sigma = 1;
        }
    }
    if (sigma != HKL_COLUMN_NONE &&
        (sigma < 0 || (size_t)sigma >= column_count || sigma == value)) {
        set_message(message, message_capacity,
                    "The sigma column is out of range.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    *value_column = value;
    *sigma_column = sigma;
    return SOLUTION_STATUS_OK;
}

/* <stem of hkl_source, else structure_source, else "reflections"><suffix> */
char *derive_output_path(const char *hkl_source,
                                const char *structure_source,
                                const char *suffix)
{
    const char *base = hkl_source != NULL ? hkl_source : structure_source;
    const char *name_start;
    const char *dot;
    const char *p;
    size_t stem_length;
    char *path;

    if (base == NULL || *base == '\0')
        base = "reflections";
    name_start = base;
    for (p = base; *p != '\0'; ++p)
        if (*p == '/' || *p == '\\')
            name_start = p + 1;
    dot = strrchr(name_start, '.');
    stem_length = dot != NULL && dot != name_start ? (size_t)(dot - base)
                                                    : strlen(base);
    path = (char *)malloc(stem_length + strlen(suffix) + 1);
    if (path == NULL)
        return NULL;
    memcpy(path, base, stem_length);
    strcpy(path + stem_length, suffix);
    return path;
}

/* Writes SHELX HKLF 4 format (3I4, 2F8.2) terminated by a 0 0 0 record. */
static int write_hklf4(const char *path, const HklData *hkl, int value_column,
                       int sigma_column, double *scale_out)
{
    FILE *file;
    size_t i;
    double largest = 0.0;
    double most_negative = 0.0;
    double scale = 1.0;

    for (i = 0; i < hkl->reflection_count; ++i) {
        const HklValue *values = hkl->reflections[i].values;
        double intensity = values[value_column].value;
        double sigma =
            sigma_column >= 0 ? values[sigma_column].value : 0.0;

        if (intensity > largest)
            largest = intensity;
        if (sigma > largest)
            largest = sigma;
        if (intensity < most_negative)
            most_negative = intensity;
    }
    while (largest * scale >= 99999.995 || most_negative * scale <= -9999.995)
        scale *= 0.1;

    file = fopen(path, "w");
    if (file == NULL)
        return 0;
    for (i = 0; i < hkl->reflection_count; ++i) {
        const Reflection *r = &hkl->reflections[i];
        double sigma =
            sigma_column >= 0 ? r->values[sigma_column].value : 0.0;

        fprintf(file, "%4d%4d%4d%8.2f%8.2f\n", r->h, r->k, r->l,
                r->values[value_column].value * scale, sigma * scale);
    }
    fprintf(file, "%4d%4d%4d%8.2f%8.2f\n", 0, 0, 0, 0.0, 0.0);
    if (fclose(file) != 0)
        return 0;
    *scale_out = scale;
    return 1;
}

static int append_reflection(HklData *hkl, int h, int k, int l,
                             const HklValue *values, size_t value_count)
{
    Reflection reflection;

    memset(&reflection, 0, sizeof(reflection));
    reflection.h = h;
    reflection.k = k;
    reflection.l = l;
    reflection.value_count = value_count;
    if (value_count != 0) {
        reflection.values =
            (HklValue *)malloc(value_count * sizeof(*reflection.values));
        if (reflection.values == NULL)
            return 0;
        memcpy(reflection.values, values,
               value_count * sizeof(*reflection.values));
    }
    if (!reserve_array((void **)&hkl->reflections, &hkl->reflection_capacity,
                       hkl->reflection_count + 1,
                       sizeof(*hkl->reflections))) {
        free(reflection.values);
        return 0;
    }
    hkl->reflections[hkl->reflection_count++] = reflection;
    return 1;
}

/*
 * Merges the reflections of data->hkl in the Laue group of data->structure
 * and expands the unique set to all symmetry equivalents in P1 (Friedel
 * mates included).
 *
 * Merging of the intensity column: inverse-variance weighted mean when all
 * sigmas in a group are positive, otherwise the plain mean.  The merged sigma
 * is the larger of the propagated sigma and the standard error of the mean
 * from the spread of the equivalents.  Any other numeric columns are
 * averaged.  The (0,0,0) reflection and records with no intensity are
 * skipped.
 *
 * `expanded` receives a newly allocated HklData (release it with
 * hkl_data_free).  `options`, `stats` and `message` may be NULL.  With
 * options->verbose set, a summary is printed and the expanded reflections
 * are written to <hkl-file-stem>_P1expanded.hkl in SHELX HKLF 4 format.
 * options->output_path, when given, sets the file name and causes the file
 * to be written even without verbose.
 */
SolutionStatus hkl_merge_expand_p1(const CrystalData *data,
                                   const HklMergeOptions *options,
                                   HklData *expanded, HklMergeStats *stats,
                                   char *message, size_t message_capacity)
{
    HklMergeOptions default_options;
    HklMergeStats local_stats;
    LaueGroup group;
    CanonicalEntry *entries = NULL;
    HklValue *merged = NULL;
    double *sums = NULL;
    size_t *counts = NULL;
    size_t column_count;
    size_t entry_count = 0;
    size_t i;
    size_t start;
    int value_column;
    int sigma_column;
    double r_int_numerator = 0.0;
    double r_int_denominator = 0.0;
    double sigma_sum = 0.0;
    double intensity_sum = 0.0;
    SolutionStatus status;
    char text[256];

    if (data == NULL || expanded == NULL) {
        set_message(message, message_capacity,
                    "Crystal data and output must not be null.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(expanded, 0, sizeof(*expanded));
    if (options == NULL) {
        hkl_merge_options_init(&default_options);
        options = &default_options;
    }
    if (stats == NULL)
        stats = &local_stats;
    memset(stats, 0, sizeof(*stats));
    stats->input_reflections = data->hkl.reflection_count;
    stats->output_scale = 1.0;

    if (data->hkl.reflection_count == 0) {
        set_message(message, message_capacity,
                    "No HKL reflections were supplied.");
        return SOLUTION_STATUS_NO_REFLECTIONS;
    }
    column_count = data->hkl.column_count != 0
                       ? data->hkl.column_count
                       : data->hkl.reflections[0].value_count;
    for (i = 0; i < data->hkl.reflection_count; ++i) {
        if (data->hkl.reflections[i].value_count != column_count) {
            snprintf(text, sizeof(text),
                     "Reflection %lu has %lu values; expected %lu.",
                     (unsigned long)i,
                     (unsigned long)data->hkl.reflections[i].value_count,
                     (unsigned long)column_count);
            set_message(message, message_capacity, text);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
    }
    if (column_count == 0) {
        set_message(message, message_capacity,
                    "The reflections carry no intensity values.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }

    status = resolve_merge_columns(&data->hkl, column_count, options,
                                   &value_column, &sigma_column, message,
                                   message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;
    stats->value_column = value_column;
    stats->sigma_column = sigma_column;

    status = build_rotation_group(&data->structure, &group, 1, message,
                                  message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;
    stats->laue_order = group.count;
    snprintf(stats->laue_class, sizeof(stats->laue_class), "%s",
             laue_class_name(&group));

    entries = (CanonicalEntry *)malloc(data->hkl.reflection_count *
                                       sizeof(*entries));
    merged = (HklValue *)calloc(column_count, sizeof(*merged));
    sums = (double *)calloc(column_count, sizeof(*sums));
    counts = (size_t *)calloc(column_count, sizeof(*counts));
    if (entries == NULL || merged == NULL || sums == NULL || counts == NULL)
        goto out_of_memory;

    for (i = 0; i < data->hkl.reflection_count; ++i) {
        const Reflection *r = &data->hkl.reflections[i];

        if ((r->h == 0 && r->k == 0 && r->l == 0) ||
            !r->values[value_column].present)
            continue;
        canonical_hkl(&group, r->h, r->k, r->l, entries[entry_count].key);
        entries[entry_count].index = i;
        ++entry_count;
    }
    if (entry_count == 0) {
        free(entries);
        free(merged);
        free(sums);
        free(counts);
        set_message(message, message_capacity,
                    "No reflections with an intensity value were found.");
        return SOLUTION_STATUS_NO_REFLECTIONS;
    }
    stats->merged_reflections = entry_count;
    qsort(entries, entry_count, sizeof(*entries), compare_canonical_entries);

    if (data->hkl.column_count != 0) {
        expanded->columns =
            (char **)calloc(data->hkl.column_count, sizeof(*expanded->columns));
        if (expanded->columns == NULL)
            goto out_of_memory;
        expanded->column_capacity = data->hkl.column_count;
        for (i = 0; i < data->hkl.column_count; ++i) {
            expanded->columns[i] = copy_string(data->hkl.columns[i]);
            if (expanded->columns[i] == NULL)
                goto out_of_memory;
            expanded->column_count = i + 1;
        }
    }
    if (data->hkl.source_path != NULL) {
        expanded->source_path = copy_string(data->hkl.source_path);
        if (expanded->source_path == NULL)
            goto out_of_memory;
    }

    for (start = 0; start < entry_count;) {
        size_t end = start;
        size_t n;
        size_t c;
        size_t g;
        int use_weights = sigma_column >= 0;
        double weight_sum = 0.0;
        double weighted_sum = 0.0;
        double variance_sum = 0.0;
        double mean;
        double sigma_propagated = 0.0;
        double sigma_scatter = 0.0;
        double sigma_merged;
        int orbit[MAX_LAUE_OPERATIONS][3];
        size_t orbit_count = 0;

        while (end < entry_count &&
               compare_hkl(entries[end].key, entries[start].key) == 0)
            ++end;
        n = end - start;

        for (i = start; i < end && use_weights; ++i) {
            const HklValue *s =
                &data->hkl.reflections[entries[i].index].values[sigma_column];
            if (!s->present || !(s->value > 0.0))
                use_weights = 0;
        }
        for (i = start; i < end; ++i) {
            const HklValue *v = data->hkl.reflections[entries[i].index].values;
            double w = 1.0;

            if (use_weights)
                w = 1.0 / (v[sigma_column].value * v[sigma_column].value);
            weighted_sum += w * v[value_column].value;
            weight_sum += w;
            if (sigma_column >= 0 && v[sigma_column].present)
                variance_sum += v[sigma_column].value * v[sigma_column].value;
        }
        mean = weighted_sum / weight_sum;
        if (sigma_column >= 0)
            sigma_propagated = use_weights ? 1.0 / sqrt(weight_sum)
                                           : sqrt(variance_sum) / (double)n;
        if (n > 1) {
            double spread = 0.0;

            for (i = start; i < end; ++i) {
                double d =
                    data->hkl.reflections[entries[i].index]
                        .values[value_column].value - mean;
                spread += d * d;
                r_int_numerator += fabs(d);
                r_int_denominator += data->hkl.reflections[entries[i].index]
                                         .values[value_column].value;
            }
            sigma_scatter = sqrt(spread / ((double)n * (double)(n - 1)));
        }
        sigma_merged = sigma_propagated > sigma_scatter ? sigma_propagated
                                                        : sigma_scatter;
        sigma_sum += sigma_merged;
        intensity_sum += mean;

        for (c = 0; c < column_count; ++c) {
            sums[c] = 0.0;
            counts[c] = 0;
        }
        for (i = start; i < end; ++i) {
            const HklValue *v = data->hkl.reflections[entries[i].index].values;
            for (c = 0; c < column_count; ++c) {
                if (v[c].present) {
                    sums[c] += v[c].value;
                    ++counts[c];
                }
            }
        }
        for (c = 0; c < column_count; ++c) {
            merged[c].raw_value = NULL;
            merged[c].present = counts[c] != 0;
            merged[c].value = counts[c] != 0 ? sums[c] / counts[c] : 0.0;
        }
        merged[value_column].value = mean;
        merged[value_column].present = 1;
        if (sigma_column >= 0) {
            merged[sigma_column].value = sigma_merged;
            merged[sigma_column].present = 1;
        }

        if (!options->expand_to_p1) {
            /* unique set only: the canonical representative */
            if (!append_reflection(expanded, entries[start].key[0],
                                   entries[start].key[1],
                                   entries[start].key[2], merged,
                                   column_count))
                goto out_of_memory;
        }
        for (g = 0; g < group.count && options->expand_to_p1; ++g) {
            int hkl[3];
            size_t o;
            int seen = 0;

            apply_rotation(&group.ops[g], entries[start].key[0],
                           entries[start].key[1], entries[start].key[2], hkl);
            for (o = 0; o < orbit_count && !seen; ++o)
                seen = compare_hkl(orbit[o], hkl) == 0;
            if (!seen) {
                memcpy(orbit[orbit_count++], hkl, sizeof(hkl));
                if (!append_reflection(expanded, hkl[0], hkl[1], hkl[2],
                                       merged, column_count))
                    goto out_of_memory;
            }
        }
        ++stats->unique_reflections;
        start = end;
    }

    qsort(expanded->reflections, expanded->reflection_count,
          sizeof(*expanded->reflections), compare_reflections);
    stats->expanded_reflections = expanded->reflection_count;
    stats->r_int = r_int_denominator > 0.0
                       ? r_int_numerator / r_int_denominator
                       : 0.0;
    stats->r_sigma = intensity_sum > 0.0 ? sigma_sum / intensity_sum : 0.0;

    free(entries);
    free(merged);
    free(sums);
    free(counts);
    entries = NULL;
    merged = NULL;
    sums = NULL;
    counts = NULL;

    if (options->expand_to_p1)
        snprintf(text, sizeof(text),
                 "Merged %lu reflections into %lu unique in Laue class %s "
                 "(%lu operations, Rint %.4f, Rsigma %.4f); expanded to %lu "
                 "reflections in P1.",
                 (unsigned long)stats->merged_reflections,
                 (unsigned long)stats->unique_reflections, stats->laue_class,
                 (unsigned long)stats->laue_order, stats->r_int,
                 stats->r_sigma,
                 (unsigned long)stats->expanded_reflections);
    else
        snprintf(text, sizeof(text),
                 "Merged %lu reflections into %lu unique in Laue class %s "
                 "(%lu operations, Rint %.4f, Rsigma %.4f).",
                 (unsigned long)stats->merged_reflections,
                 (unsigned long)stats->unique_reflections, stats->laue_class,
                 (unsigned long)stats->laue_order, stats->r_int,
                 stats->r_sigma);
    set_message(message, message_capacity, text);

    if (options->verbose) {
        printf("Laue merging and P1 expansion\n");
        printf("  Laue class            : %s (%lu operations)\n",
               stats->laue_class, (unsigned long)stats->laue_order);
        printf("  Intensity / sigma col : %d / %d\n", value_column,
               sigma_column);
        printf("  Input reflections     : %lu (%lu used)\n",
               (unsigned long)stats->input_reflections,
               (unsigned long)stats->merged_reflections);
        printf("  Unique reflections    : %lu\n",
               (unsigned long)stats->unique_reflections);
        printf("  Rint / Rsigma         : %.4f / %.4f\n", stats->r_int,
               stats->r_sigma);
        printf("  P1 reflections        : %lu\n",
               (unsigned long)stats->expanded_reflections);
    }
    if (options->verbose || options->output_path != NULL) {
        char *path = options->output_path != NULL
                         ? copy_string(options->output_path)
                         : derive_output_path(data->hkl.source_path,
                                              data->structure.source_path,
                                              "_P1expanded.hkl");

        if (path == NULL)
            goto out_of_memory;
        if (!write_hklf4(path, expanded, value_column, sigma_column,
                         &stats->output_scale)) {
            snprintf(text, sizeof(text), "Cannot write '%s'.", path);
            set_message(message, message_capacity, text);
            free(path);
            hkl_data_free(expanded);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
        if (options->verbose) {
            printf("  Written               : %s", path);
            if (stats->output_scale != 1.0)
                printf(" (intensities scaled by %g to fit F8.2)",
                       stats->output_scale);
            printf("\n");
        }
        free(path);
    }
    if (options->verbose)
        fflush(stdout);
    return SOLUTION_STATUS_OK;

out_of_memory:
    free(entries);
    free(merged);
    free(sums);
    free(counts);
    hkl_data_free(expanded);
    set_message(message, message_capacity,
                "Out of memory while merging reflections.");
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}

/*
 * ctypes-friendly wrapper: merges data->hkl in its Laue group in place,
 * keeping only the unique reflections (no expansion, no file).  On failure
 * data->hkl is left unchanged.
 */
SolutionStatus crystal_data_merge_hkl(CrystalData *data, char *message,
                                      size_t message_capacity)
{
    HklMergeOptions options;
    HklData merged;
    SolutionStatus status;

    if (data == NULL) {
        set_message(message, message_capacity,
                    "Crystal data must not be null.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    hkl_merge_options_init(&options);
    options.expand_to_p1 = 0;
    status = hkl_merge_expand_p1(data, &options, &merged, NULL, message,
                                 message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;
    hkl_data_free(&data->hkl);
    data->hkl = merged;
    return SOLUTION_STATUS_OK;
}

/*
 * ctypes-friendly wrapper: merges and expands data->hkl in place.  On
 * failure data->hkl is left unchanged.  `output_path` may be NULL; see
 * hkl_merge_expand_p1 for how it interacts with `verbose`.
 */
SolutionStatus crystal_data_expand_hkl_to_p1(CrystalData *data, int verbose,
                                             const char *output_path,
                                             char *message,
                                             size_t message_capacity)
{
    HklMergeOptions options;
    HklData expanded;
    SolutionStatus status;

    if (data == NULL) {
        set_message(message, message_capacity,
                    "Crystal data must not be null.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    hkl_merge_options_init(&options);
    options.verbose = verbose;
    options.output_path = output_path;
    status =hkl_merge_expand_p1(data, &options, &expanded, NULL, message,
                                 message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;
    hkl_data_free(&data->hkl);
    data->hkl = expanded;
    return SOLUTION_STATUS_OK;
}

/* ------------------------------------------------------------------------
 * Patterson synthesis
 * ------------------------------------------------------------------------
 *
 *     P(u,v,w) = (1/V) sum_hkl I(hkl) cos 2pi(hu + kv + lw)
 *
 * computed with a 3-D FFT from reflections that have been expanded to P1
 * (every symmetry equivalent and Friedel mate present, as produced by
 * hkl_merge_expand_p1).  I is the intensity (|F|^2) column.  The F(000)
 * term is unknown and omitted, so the map has zero mean.
 */

#define PATTERSON_MAX_GRID 1024
#define PATTERSON_DEFAULT_PEAKS 20

typedef struct {
    int value_column;    /* intensity column; HKL_COLUMN_AUTO to detect */
    int remove_origin;   /* subtract <I> in resolution shells */
    double grid_spacing; /* target spacing in A; 0 -> d_min / 3 */
    size_t grid[3];      /* explicit grid; 0 entries -> automatic */
    size_t max_peaks;    /* peaks listed in verbose output */
    int verbose;         /* print a summary and write <name>_patterson.ccp4 */
    const char *output_path; /* map file name; also writes without verbose */
} PattersonOptions;

void patterson_options_init(PattersonOptions *options)
{
    if (options == NULL)
        return;
    memset(options, 0, sizeof(*options));
    options->value_column = HKL_COLUMN_AUTO;
    options->max_peaks = PATTERSON_DEFAULT_PEAKS;
    parameters_apply(&PARAMS_PATTERSON, options);
}

static void params_init_patterson(void *o)
{
    patterson_options_init((PattersonOptions *)o);
}

static const ParamField PATTERSON_FIELDS[] = {
    {"grid_spacing", PARAM_DOUBLE, offsetof(PattersonOptions, grid_spacing),
     0.0, 2.0, "target grid spacing of the Patterson map (A; 0: d_min / 3)"},
};

const ParamTable PARAMS_PATTERSON = {
    "patterson", "Patterson map", PATTERSON_FIELDS,
    sizeof(PATTERSON_FIELDS) / sizeof(PATTERSON_FIELDS[0]),
    sizeof(PattersonOptions), params_init_patterson};

void patterson_map_free(PattersonMap *map)
{
    if (map == NULL)
        return;
    free(map->values);
    memset(map, 0, sizeof(*map));
}

/* Reciprocal metric tensor G* and volume; returns 0 for an invalid cell. */
int reciprocal_metric(const UnitCell *cell, double g_star[3][3],
                             double *volume)
{
    const double deg = 3.14159265358979323846 / 180.0;
    double ca = cos(cell->alpha * deg);
    double cb = cos(cell->beta * deg);
    double cg = cos(cell->gamma * deg);
    double g[3][3];
    double det;
    int i;
    int j;

    if (!(cell->a > 0.0 && cell->b > 0.0 && cell->c > 0.0))
        return 0;
    g[0][0] = cell->a * cell->a;
    g[1][1] = cell->b * cell->b;
    g[2][2] = cell->c * cell->c;
    g[0][1] = g[1][0] = cell->a * cell->b * cg;
    g[0][2] = g[2][0] = cell->a * cell->c * cb;
    g[1][2] = g[2][1] = cell->b * cell->c * ca;
    det = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) -
          g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0]) +
          g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]);
    if (!(det > 0.0))
        return 0;
    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            int i1 = (j + 1) % 3, i2 = (j + 2) % 3;
            int j1 = (i + 1) % 3, j2 = (i + 2) % 3;
            g_star[i][j] =
                (g[i1][j1] * g[i2][j2] - g[i1][j2] * g[i2][j1]) / det;
        }
    }
    *volume = sqrt(det);
    return 1;
}

/* Length in A of a fractional vector, using the direct metric. */
double vector_length(const UnitCell *cell, double u, double v,
                            double w)
{
    const double deg = 3.14159265358979323846 / 180.0;
    double x = u * cell->a;
    double y = v * cell->b;
    double z = w * cell->c;
    double length2 = x * x + y * y + z * z +
                     2.0 * x * y * cos(cell->gamma * deg) +
                     2.0 * x * z * cos(cell->beta * deg) +
                     2.0 * y * z * cos(cell->alpha * deg);

    return length2 > 0.0 ? sqrt(length2) : 0.0;
}

double reflection_s2(double g_star[3][3], int h, int k, int l)
{
    double hv[3];
    double s2 = 0.0;
    int i;
    int j;

    hv[0] = h;
    hv[1] = k;
    hv[2] = l;
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j)
            s2 += hv[i] * g_star[i][j] * hv[j];
    return s2;
}

/* Smallest n' >= n whose only prime factors are 2, 3 and 5. */
size_t next_fft_size(size_t n)
{
    if (n < 1)
        n = 1;
    for (;; ++n) {
        size_t m = n;
        while (m % 2 == 0)
            m /= 2;
        while (m % 3 == 0)
            m /= 3;
        while (m % 5 == 0)
            m /= 5;
        if (m == 1)
            return n;
    }
}

static int compare_hkl_triples(const void *a, const void *b)
{
    return compare_hkl((const int *)a, (const int *)b);
}

static int compare_doubles_by_key(const void *a, const void *b)
{
    double x = *(const double *)a;
    double y = *(const double *)b;

    return x < y ? -1 : (x > y);
}

/*
 * Computes the Patterson map of `hkl`, which must be expanded to P1.
 * `cell` may be NULL or lack a cell; the map is then on an arbitrary
 * scale (V = 1) and the grid is chosen from the index range alone.
 * Release the map with patterson_map_free.
 */
SolutionStatus patterson_map_compute(const HklData *hkl,
                                     const UnitCell *cell,
                                     const PattersonOptions *options,
                                     PattersonMap *map, char *message,
                                     size_t message_capacity)
{
    PattersonOptions default_options;
    HklMergeOptions column_options;
    double g_star[3][3];
    int has_cell;
    int value_column;
    int sigma_column;
    int *indices = NULL;
    double *intensities = NULL;
    double *s2 = NULL;
    Complex *grid_data = NULL;
    size_t column_count;
    size_t used = 0;
    size_t i;
    size_t total;
    int max_index[3] = {0, 0, 0};
    double max_s2 = 0.0;
    SolutionStatus status;
    char text[256];

    if (hkl == NULL || map == NULL) {
        set_message(message, message_capacity,
                    "Reflections and output map must not be null.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(map, 0, sizeof(*map));
    if (options == NULL) {
        patterson_options_init(&default_options);
        options = &default_options;
    }
    if (hkl->reflection_count == 0) {
        set_message(message, message_capacity,
                    "No HKL reflections were supplied.");
        return SOLUTION_STATUS_NO_REFLECTIONS;
    }

    column_count = hkl->column_count != 0 ? hkl->column_count
                                          : hkl->reflections[0].value_count;
    for (i = 0; i < hkl->reflection_count; ++i) {
        if (hkl->reflections[i].value_count != column_count) {
            set_message(message, message_capacity,
                        "Reflections have inconsistent numbers of values.");
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
    }
    if (column_count == 0) {
        set_message(message, message_capacity,
                    "The reflections carry no intensity values.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    hkl_merge_options_init(&column_options);
    column_options.value_column = options->value_column;
    column_options.sigma_column = HKL_COLUMN_NONE;
    status = resolve_merge_columns(hkl, column_count, &column_options,
                                   &value_column, &sigma_column, message,
                                   message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;

    has_cell = cell != NULL && cell->has_cell &&
               reciprocal_metric(cell, g_star, &map->volume);
    if (cell != NULL && cell->has_cell && !has_cell) {
        set_message(message, message_capacity,
                    "The unit cell is not valid.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    if (has_cell)
        map->cell = *cell;
    else
        map->volume = 1.0;

    indices = (int *)malloc(hkl->reflection_count * 3 * sizeof(*indices));
    intensities =
        (double *)malloc(hkl->reflection_count * sizeof(*intensities));
    s2 = (double *)malloc(hkl->reflection_count * sizeof(*s2));
    if (indices == NULL || intensities == NULL || s2 == NULL)
        goto out_of_memory;

    for (i = 0; i < hkl->reflection_count; ++i) {
        const Reflection *r = &hkl->reflections[i];
        int a;

        if ((r->h == 0 && r->k == 0 && r->l == 0) ||
            !r->values[value_column].present)
            continue;
        indices[3 * used] = r->h;
        indices[3 * used + 1] = r->k;
        indices[3 * used + 2] = r->l;
        intensities[used] = r->values[value_column].value;
        s2[used] = has_cell ? reflection_s2(g_star, r->h, r->k, r->l) : 0.0;
        if (s2[used] > max_s2)
            max_s2 = s2[used];
        for (a = 0; a < 3; ++a) {
            int magnitude = abs(indices[3 * used + a]);
            if (magnitude > max_index[a])
                max_index[a] = magnitude;
        }
        ++used;
    }
    if (used == 0) {
        free(indices);
        free(intensities);
        free(s2);
        set_message(message, message_capacity,
                    "No reflections with an intensity value were found.");
        return SOLUTION_STATUS_NO_REFLECTIONS;
    }
    map->reflection_count = used;
    map->d_min = max_s2 > 0.0 ? 1.0 / sqrt(max_s2) : 0.0;

    /* The data must be P1-expanded: every Friedel mate present. */
    {
        int *sorted = (int *)malloc(used * 3 * sizeof(*sorted));
        size_t missing = 0;

        if (sorted == NULL)
            goto out_of_memory;
        memcpy(sorted, indices, used * 3 * sizeof(*sorted));
        qsort(sorted, used, 3 * sizeof(*sorted), compare_hkl_triples);
        for (i = 0; i < used; ++i) {
            int mate[3];

            mate[0] = -indices[3 * i];
            mate[1] = -indices[3 * i + 1];
            mate[2] = -indices[3 * i + 2];
            if (bsearch(mate, sorted, used, 3 * sizeof(*sorted),
                        compare_hkl_triples) == NULL)
                ++missing;
        }
        free(sorted);
        if (missing != 0) {
            snprintf(text, sizeof(text),
                     "%lu reflections lack their Friedel mate; expand the "
                     "data to P1 (hkl_merge_expand_p1) first.",
                     (unsigned long)missing);
            set_message(message, message_capacity, text);
            free(indices);
            free(intensities);
            free(s2);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
    }

    /* Origin removal: subtract <I> in equal-count resolution shells. */
    if (options->remove_origin) {
        double *keys = (double *)malloc(used * 2 * sizeof(*keys));
        size_t shells = used / 100;
        size_t shell;

        if (keys == NULL)
            goto out_of_memory;
        if (shells < 1)
            shells = 1;
        if (shells > 20)
            shells = 20;
        for (i = 0; i < used; ++i) {
            keys[2 * i] = s2[i];
            keys[2 * i + 1] = (double)i;
        }
        qsort(keys, used, 2 * sizeof(*keys), compare_doubles_by_key);
        for (shell = 0; shell < shells; ++shell) {
            size_t first = shell * used / shells;
            size_t last = (shell + 1) * used / shells;
            double mean = 0.0;

            for (i = first; i < last; ++i)
                mean += intensities[(size_t)keys[2 * i + 1]];
            mean /= (double)(last - first);
            for (i = first; i < last; ++i)
                intensities[(size_t)keys[2 * i + 1]] -= mean;
        }
        free(keys);
    }

    /* Grid: no aliasing (N > 2|h|max) and spacing <= grid_spacing. */
    {
        double spacing = options->grid_spacing > 0.0 ? options->grid_spacing
                                                     : map->d_min / 3.0;
        double lengths[3];
        int a;

        lengths[0] = has_cell ? cell->a : 0.0;
        lengths[1] = has_cell ? cell->b : 0.0;
        lengths[2] = has_cell ? cell->c : 0.0;
        for (a = 0; a < 3; ++a) {
            size_t needed = 2 * (size_t)max_index[a] + 1;

            if (options->grid[a] != 0) {
                if (options->grid[a] < needed) {
                    snprintf(text, sizeof(text),
                             "Grid %lu along axis %d is too small for "
                             "|index| %d (needs >= %lu).",
                             (unsigned long)options->grid[a], a + 1,
                             max_index[a], (unsigned long)needed);
                    set_message(message, message_capacity, text);
                    free(indices);
                    free(intensities);
                    free(s2);
                    return SOLUTION_STATUS_INVALID_ARGUMENT;
                }
                map->grid[a] = options->grid[a];
            } else {
                size_t sampled = has_cell && spacing > 0.0
                                     ? (size_t)ceil(lengths[a] / spacing)
                                     : 3 * (size_t)max_index[a];
                map->grid[a] =
                    next_fft_size(sampled > needed ? sampled : needed);
            }
            if (map->grid[a] > PATTERSON_MAX_GRID) {
                snprintf(text, sizeof(text),
                         "Grid %lu along axis %d exceeds the limit of %d.",
                         (unsigned long)map->grid[a], a + 1,
                         PATTERSON_MAX_GRID);
                set_message(message, message_capacity, text);
                free(indices);
                free(intensities);
                free(s2);
                return SOLUTION_STATUS_INVALID_ARGUMENT;
            }
        }
    }

    total = map->grid[0] * map->grid[1] * map->grid[2];
    grid_data = (Complex *)calloc(total, sizeof(*grid_data));
    map->values = (double *)malloc(total * sizeof(*map->values));
    if (grid_data == NULL || map->values == NULL)
        goto out_of_memory;
    for (i = 0; i < used; ++i) {
        size_t index[3];
        int a;

        for (a = 0; a < 3; ++a) {
            long n = (long)map->grid[a];
            index[a] = (size_t)(((indices[3 * i + a] % n) + n) % n);
        }
        grid_data[index[0] + map->grid[0] * (index[1] +
                                              map->grid[1] * index[2])]
            .re += intensities[i];
    }
    free(indices);
    free(intensities);
    free(s2);
    indices = NULL;
    intensities = NULL;
    s2 = NULL;

    if (!fft_3d(grid_data, map->grid, -1))
        goto out_of_memory;

    {
        double sum = 0.0;
        double sum2 = 0.0;

        map->minimum = map->maximum = grid_data[0].re / map->volume;
        for (i = 0; i < total; ++i) {
            double value = grid_data[i].re / map->volume;

            map->values[i] = value;
            if (value < map->minimum)
                map->minimum = value;
            if (value > map->maximum)
                map->maximum = value;
            sum += value;
            sum2 += value * value;
        }
        sum /= (double)total;
        sum2 = sum2 / (double)total - sum * sum;
        map->rms = sum2 > 0.0 ? sqrt(sum2) : 0.0;
        map->origin = map->values[0];
    }
    free(grid_data);

    snprintf(text, sizeof(text),
             "Patterson map from %lu reflections on a %lu x %lu x %lu grid "
             "(d_min %.3f A, origin %.4g, rms %.4g).",
             (unsigned long)map->reflection_count,
             (unsigned long)map->grid[0], (unsigned long)map->grid[1],
             (unsigned long)map->grid[2], map->d_min, map->origin, map->rms);
    set_message(message, message_capacity, text);
    return SOLUTION_STATUS_OK;

out_of_memory:
    free(indices);
    free(intensities);
    free(s2);
    free(grid_data);
    patterson_map_free(map);
    set_message(message, message_capacity,
                "Out of memory while computing the Patterson map.");
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}

double map_value(const PattersonMap *map, long iu, long iv, long iw)
{
    long nu = (long)map->grid[0];
    long nv = (long)map->grid[1];
    long nw = (long)map->grid[2];

    iu = ((iu % nu) + nu) % nu;
    iv = ((iv % nv) + nv) % nv;
    iw = ((iw % nw) + nw) % nw;
    return map->values[(size_t)iu +
                       map->grid[0] * ((size_t)iv + map->grid[1] *
                                                        (size_t)iw)];
}

/* Sub-grid offset of a maximum from a parabola through three points. */
static double parabolic_offset(double minus, double centre, double plus)
{
    double curvature = minus - 2.0 * centre + plus;

    if (curvature >= 0.0)
        return 0.0;
    return 0.5 * (minus - plus) / curvature;
}

int compare_peak_candidates(const void *a, const void *b)
{
    double x = ((const double *)a)[0];
    double y = ((const double *)b)[0];

    return x > y ? -1 : (x < y);
}

/*
 * Lists up to max_peaks local maxima of height >= min_height, highest first.
 * With `centrosymmetric`, of each pair u / -u only the first is kept.
 * Relative heights are 999 * height / reference; a reference <= 0 means the
 * origin value, or the highest peak when that is higher.
 */
size_t find_map_peaks(const PattersonMap *map, PattersonPeak *peaks,
                             size_t max_peaks, int centrosymmetric,
                             double reference_height, double min_height)
{
    double *candidates = NULL;
    size_t candidate_count = 0;
    size_t candidate_capacity = 0;
    size_t *accepted = NULL;
    size_t found = 0;
    size_t iu;
    size_t iv;
    size_t iw;
    size_t c;
    double reference;

    if (map == NULL || map->values == NULL || peaks == NULL ||
        max_peaks == 0)
        return 0;
    {
        const size_t n0 = map->grid[0], n1 = map->grid[1], n2 = map->grid[2];
        const double *v = map->values;

        for (iw = 0; iw < n2; ++iw) {
            size_t wl[3] = {(iw + n2 - 1) % n2, iw, (iw + 1) % n2};
            for (iv = 0; iv < n1; ++iv) {
                size_t vl[3] = {(iv + n1 - 1) % n1, iv, (iv + 1) % n1};
                for (iu = 0; iu < n0; ++iu) {
                    size_t ul[3] = {(iu + n0 - 1) % n0, iu, (iu + 1) % n0};
                    double centre = v[iu + n0 * (iv + n1 * iw)];
                    int is_peak = 1;
                    int du, dv, dw;

                    if (centre < min_height)
                        continue;
                    for (dw = 0; dw < 3 && is_peak; ++dw)
                        for (dv = 0; dv < 3 && is_peak; ++dv)
                            for (du = 0; du < 3 && is_peak; ++du) {
                                if (du == 1 && dv == 1 && dw == 1)
                                    continue;
                                if ((du != 1 && n0 == 1) || (dv != 1 && n1 == 1) ||
                                    (dw != 1 && n2 == 1))
                                    continue;
                                if (v[ul[du] + n0 * (vl[dv] + n1 * wl[dw])] >= centre)
                                    is_peak = 0;
                            }
                    if (!is_peak)
                        continue;
                    if (!reserve_array((void **)&candidates, &candidate_capacity,
                                       2 * (candidate_count + 1),
                                       sizeof(*candidates))) {
                        free(candidates);
                        return 0;
                    }
                    candidates[2 * candidate_count] = centre;
                    candidates[2 * candidate_count + 1] =
                        (double)(iu + n0 * (iv + n1 * iw));
                    ++candidate_count;
                }
            }
        }
    }
    qsort(candidates, candidate_count, 2 * sizeof(*candidates),
          compare_peak_candidates);
    /* relative heights: origin = 999, or the highest peak = 999 when the
       origin peak has been removed */
    reference = map->origin;
    if (candidate_count != 0 && candidates[0] > reference)
        reference = candidates[0];
    if (reference_height > 0.0)
        reference = reference_height;

    accepted = (size_t *)malloc(max_peaks * sizeof(*accepted));
    if (accepted == NULL) {
        free(candidates);
        return 0;
    }
    for (c = 0; c < candidate_count && found < max_peaks; ++c) {
        size_t index = (size_t)candidates[2 * c + 1];
        size_t pu = index % map->grid[0];
        size_t pv = (index / map->grid[0]) % map->grid[1];
        size_t pw = index / (map->grid[0] * map->grid[1]);
        size_t inverse = (map->grid[0] - pu) % map->grid[0] +
                         map->grid[0] * ((map->grid[1] - pv) % map->grid[1] +
                                         map->grid[1] * ((map->grid[2] - pw) %
                                                         map->grid[2]));
        double centre = candidates[2 * c];
        double frac[3];
        size_t a;
        int duplicate = 0;
        PattersonPeak *peak;

        for (a = 0; a < found && !duplicate && centrosymmetric; ++a)
            duplicate = accepted[a] == inverse;
        if (duplicate)
            continue;
        accepted[found] = index;
        peak = &peaks[found++];

        frac[0] = (double)pu + parabolic_offset(
                                   map_value(map, (long)pu - 1, (long)pv,
                                             (long)pw),
                                   centre,
                                   map_value(map, (long)pu + 1, (long)pv,
                                             (long)pw));
        frac[1] = (double)pv + parabolic_offset(
                                   map_value(map, (long)pu, (long)pv - 1,
                                             (long)pw),
                                   centre,
                                   map_value(map, (long)pu, (long)pv + 1,
                                             (long)pw));
        frac[2] = (double)pw + parabolic_offset(
                                   map_value(map, (long)pu, (long)pv,
                                             (long)pw - 1),
                                   centre,
                                   map_value(map, (long)pu, (long)pv,
                                             (long)pw + 1));
        for (a = 0; a < 3; ++a) {
            if (map->grid[a] == 1)
                frac[a] = 0.0;
            frac[a] /= (double)map->grid[a];
            frac[a] -= floor(frac[a]);
            if (frac[a] > 1.0 - 1e-9) /* -epsilon wrapped to ~1 */
                frac[a] = 0.0;
        }
        peak->u = frac[0];
        peak->v = frac[1];
        peak->w = frac[2];
        peak->height = centre;
        peak->relative = reference > 0.0 ? 999.0 * centre / reference : 0.0;
        /* length of the shortest lattice-equivalent vector */
        peak->length =
            map->cell.has_cell
                ? vector_length(&map->cell,
                                frac[0] - floor(frac[0] + 0.5),
                                frac[1] - floor(frac[1] + 0.5),
                                frac[2] - floor(frac[2] + 0.5))
                : 0.0;
    }
    free(accepted);
    free(candidates);
    return found;
}

/*
 * Lists up to max_peaks local maxima of the map, highest first, the origin
 * included.  The Patterson is centrosymmetric, so of each pair u / -u only
 * the first is kept.  Relative heights put the origin at 999, or the
 * highest peak when that is higher (origin-removed maps).  Returns the
 * number of peaks stored.
 */
size_t patterson_map_find_peaks(const PattersonMap *map,
                                PattersonPeak *peaks, size_t max_peaks)
{
    return find_map_peaks(map, peaks, max_peaks, 1, 0.0, -HUGE_VAL);
}

static void put_word_i32(unsigned char *header, int word, int32_t value)
{
    memcpy(header + 4 * (word - 1), &value, 4);
}

static void put_word_f32(unsigned char *header, int word, float value)
{
    memcpy(header + 4 * (word - 1), &value, 4);
}

/* Writes the map in CCP4/MRC-2014 format (mode 2, P1, whole cell). */
SolutionStatus map_write_ccp4(const PattersonMap *map, const char *path,
                              const char *label)
{
    unsigned char header[1024];
    const uint16_t endian_probe = 1;
    FILE *file;
    size_t total;
    size_t i;
    double mean = 0.0;
    int a;

    if (map == NULL || map->values == NULL || path == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    total = map->grid[0] * map->grid[1] * map->grid[2];
    for (i = 0; i < total; ++i)
        mean += map->values[i];
    mean /= (double)total;

    memset(header, 0, sizeof(header));
    for (a = 0; a < 3; ++a) {
        put_word_i32(header, 1 + a, (int32_t)map->grid[a]); /* NC NR NS */
        put_word_i32(header, 5 + a, 0);                      /* starts */
        put_word_i32(header, 8 + a, (int32_t)map->grid[a]); /* NX NY NZ */
        put_word_i32(header, 17 + a, a + 1);                 /* MAPC/R/S */
    }
    put_word_i32(header, 4, 2); /* MODE: 32-bit float */
    if (map->cell.has_cell) {
        put_word_f32(header, 11, (float)map->cell.a);
        put_word_f32(header, 12, (float)map->cell.b);
        put_word_f32(header, 13, (float)map->cell.c);
        put_word_f32(header, 14, (float)map->cell.alpha);
        put_word_f32(header, 15, (float)map->cell.beta);
        put_word_f32(header, 16, (float)map->cell.gamma);
    } else {
        for (a = 0; a < 3; ++a) {
            put_word_f32(header, 11 + a, (float)map->grid[a]);
            put_word_f32(header, 14 + a, 90.0f);
        }
    }
    put_word_f32(header, 20, (float)map->minimum);
    put_word_f32(header, 21, (float)map->maximum);
    put_word_f32(header, 22, (float)mean);
    put_word_i32(header, 23, 1);     /* ISPG: P1 */
    put_word_i32(header, 28, 20140); /* NVERSION */
    memcpy(header + 4 * 52, "MAP ", 4);
    if (*(const unsigned char *)&endian_probe == 1) {
        header[4 * 53] = 0x44; /* little-endian machine stamp */
        header[4 * 53 + 1] = 0x44;
    } else {
        header[4 * 53] = 0x11;
        header[4 * 53 + 1] = 0x11;
    }
    put_word_f32(header, 55, (float)map->rms);
    put_word_i32(header, 56, 1); /* NLABL */
    memcpy(header + 4 * 56, label, strlen(label));

    file = fopen(path, "wb");
    if (file == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    if (fwrite(header, 1, sizeof(header), file) != sizeof(header)) {
        fclose(file);
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    for (i = 0; i < total; ++i) {
        float value = (float)map->values[i];
        if (fwrite(&value, sizeof(value), 1, file) != 1) {
            fclose(file);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
    }
    if (fclose(file) != 0)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    return SOLUTION_STATUS_OK;
}

SolutionStatus patterson_map_write_ccp4(const PattersonMap *map,
                                        const char *path)
{
    return map_write_ccp4(map, path, "JardIN Patterson map");
}

/*
 * Writes peaks as Q-peaks in a SHELX .res file: CELL (and wavelength) from
 * `cell`, the given LATT and no SYMM cards, `remarks` (NULL-terminated) as
 * REM lines, and the relative peak heights in the Q-peak height column.
 *
 * SFAC/UNIT: when `structure` carries an SFAC list (from a SHELX .ins), it
 * is kept, with its UNIT values if they were given (otherwise 1 each).
 * Without one (e.g. CIF input), SFAC is C and UNIT is half the number of
 * peaks, rounded up.  Every SFAC entry must be a chemical element symbol.
 */
SolutionStatus write_peaks_res(const char *path, const UnitCell *cell,
                               const StructureData *structure,
                               const PattersonPeak *peaks, size_t peak_count,
                               int latt, const char *const *symm,
                               size_t symm_count, const char *title,
                               const char *const *remarks)
{
    size_t i;
    FILE *file;

    if (path == NULL || cell == NULL || structure == NULL ||
        !cell->has_cell || (peak_count != 0 && peaks == NULL))
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    for (i = 0; i < structure->sfac_count; ++i)
        if (element_symbol_canonical(structure->sfac[i]) == NULL)
            return SOLUTION_STATUS_INVALID_ARGUMENT;
    if (structure->has_unit && structure->unit == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;

    file = fopen(path, "w");
    if (file == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    write_shelx_text(file, "TITL", title != NULL ? title : "JardIN peaks");
    for (i = 0; remarks != NULL && remarks[i] != NULL; ++i)
        write_shelx_text(file, "REM", remarks[i]);
    fprintf(file, "CELL %.5f %.4f %.4f %.4f %.3f %.3f %.3f\n",
            cell->wavelength > 0.0 ? cell->wavelength : 0.71073, cell->a,
            cell->b, cell->c, cell->alpha, cell->beta, cell->gamma);
    if (!(cell->wavelength > 0.0))
        fprintf(file, "REM No wavelength in the input; 0.71073 A assumed.\n");
    fprintf(file, "ZERR 1 0 0 0 0 0 0\n");
    fprintf(file, "LATT %d\n", latt);
    for (i = 0; i < symm_count && symm != NULL; ++i)
        fprintf(file, "SYMM %s\n", symm[i]);
    if (structure->sfac_count != 0) {
        fprintf(file, "SFAC");
        for (i = 0; i < structure->sfac_count; ++i)
            fprintf(file, " %s", element_symbol_canonical(structure->sfac[i]));
        fprintf(file, "\nUNIT");
        for (i = 0; i < structure->sfac_count; ++i)
            fprintf(file, " %g",
                    structure->has_unit ? structure->unit[i] : 1.0);
        fprintf(file, "\n");
        if (!structure->has_unit)
            fprintf(file, "REM No UNIT in the input; 1 per SFAC entry "
                          "written.\n");
    } else {
        size_t half = (peak_count + 1) / 2;
        fprintf(file, "SFAC C\nUNIT %lu\n",
                (unsigned long)(half != 0 ? half : 1));
    }
    fprintf(file, "\nL.S. 0\nFMAP 2\nPLAN %lu\n", (unsigned long)peak_count);
    /* standard weighting scheme, ready for a subsequent refinement */
    if (JARDIN_WGHT_B != 0.0)
        fprintf(file, "WGHT %10.6f %10.6f\n", JARDIN_WGHT_A, JARDIN_WGHT_B);
    else
        fprintf(file, "WGHT %10.6f\n", JARDIN_WGHT_A);
    fprintf(file, "FVAR 1.00000\n\n");
    for (i = 0; i < peak_count; ++i)
        fprintf(file, "Q%-4lu 1 %9.5f %9.5f %9.5f %10.5f %7.5f %10.4f\n",
                (unsigned long)(i + 1), peaks[i].u, peaks[i].v, peaks[i].w,
                11.0, 0.05, peaks[i].relative);
    fprintf(file, "\nHKLF 4\nEND\n");
    if (fclose(file) != 0)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    return SOLUTION_STATUS_OK;
}

/*
 * Writes Patterson peaks (from patterson_map_find_peaks) as Q-peaks in a
 * SHELX .res file.  The peak list holds one of each u / -u pair, so the
 * file uses LATT 1 (centrosymmetric P) to regenerate the partners; no SYMM
 * cards are written.  SFAC/UNIT as for write_peaks_res.  Q-peak heights are
 * relative to the origin peak (= 999), or to the highest peak for an
 * origin-removed map.
 */
SolutionStatus patterson_map_write_res(const PattersonMap *map,
                                       const StructureData *structure,
                                       const PattersonPeak *peaks,
                                       size_t peak_count, const char *path)
{
    static const char *const remarks[] = {
        "Written by JardIN (Patterson map peaks)",
        "Q-peaks are interatomic vectors; LATT 1 adds the -u partner of",
        "each peak. Q-peak heights are relative (origin, or highest peak",
        "for an origin-removed map, = 999).",
        NULL};

    if (map == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    return write_peaks_res(path, &map->cell, structure, peaks, peak_count, 1,
                           NULL, 0, "Patterson map peaks", remarks);
}

/*
 * Computes the Patterson map of data->hkl with data->structure.cell.
 * data->hkl must already be expanded to P1 (crystal_data_expand_hkl_to_p1).
 * With options->verbose, a summary and peak list are printed and the map is
 * written to <hkl-file-stem>_patterson.ccp4 (or options->output_path, which
 * also causes the map to be written without verbose).  In verbose mode the
 * listed peaks are also written as Q-peaks to a SHELX .res file of the same
 * name (patterson_map_write_res).  `map` may be NULL when only the file and
 * summary are wanted.
 */
SolutionStatus crystal_data_patterson(const CrystalData *data,
                                      const PattersonOptions *options,
                                      PattersonMap *map, char *message,
                                      size_t message_capacity)
{
    PattersonOptions default_options;
    PattersonMap local_map;
    PattersonMap *target = map != NULL ? map : &local_map;
    PattersonPeak *peaks = NULL;
    size_t peak_count = 0;
    SolutionStatus status;
    char text[256];

    if (data == NULL) {
        set_message(message, message_capacity,
                    "Crystal data must not be null.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    if (options == NULL) {
        patterson_options_init(&default_options);
        options = &default_options;
    }
    status = patterson_map_compute(&data->hkl, &data->structure.cell,
                                   options, target, message,
                                   message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;

    if (options->verbose) {
        size_t p;

        printf("Patterson map\n");
        printf("  Reflections           : %lu\n",
               (unsigned long)target->reflection_count);
        if (target->cell.has_cell)
            printf("  Resolution (d_min)    : %.3f A\n", target->d_min);
        else
            printf("  Resolution (d_min)    : unknown (no unit cell; map "
                   "on arbitrary scale)\n");
        printf("  Grid                  : %lu x %lu x %lu\n",
               (unsigned long)target->grid[0],
               (unsigned long)target->grid[1],
               (unsigned long)target->grid[2]);
        printf("  Origin removal        : %s\n",
               options->remove_origin ? "yes" : "no");
        printf("  Min / max / rms       : %.4g / %.4g / %.4g\n",
               target->minimum, target->maximum, target->rms);
        if (options->max_peaks != 0)
            peaks = (PattersonPeak *)malloc(options->max_peaks *
                                            sizeof(*peaks));
        if (peaks != NULL)
            peak_count =
                patterson_map_find_peaks(target, peaks, options->max_peaks);
        if (peak_count != 0) {
            printf("  Peaks (u and -u listed once; %s = 999)\n",
                   peak_count != 0 && peaks[0].u == 0.0 &&
                           peaks[0].v == 0.0 && peaks[0].w == 0.0
                       ? "origin"
                       : "highest peak");
            printf("    %3s %8s %8s %8s %7s %9s\n", "#", "u", "v", "w",
                   "height", "length/A");
            for (p = 0; p < peak_count; ++p)
                printf("    %3lu %8.4f %8.4f %8.4f %7.0f %9.3f\n",
                       (unsigned long)(p + 1), peaks[p].u, peaks[p].v,
                       peaks[p].w, peaks[p].relative, peaks[p].length);
        }
    }

    if (options->verbose || options->output_path != NULL) {
        char *path = options->output_path != NULL
                         ? copy_string(options->output_path)
                         : derive_output_path(data->hkl.source_path,
                                              data->structure.source_path,
                                              "_patterson.ccp4");

        if (path == NULL) {
            free(peaks);
            patterson_map_free(target);
            set_message(message, message_capacity,
                        "Out of memory while writing the Patterson map.");
            return SOLUTION_STATUS_OUT_OF_MEMORY;
        }
        if (patterson_map_write_ccp4(target, path) != SOLUTION_STATUS_OK) {
            snprintf(text, sizeof(text), "Cannot write '%s'.", path);
            set_message(message, message_capacity, text);
            free(path);
            free(peaks);
            patterson_map_free(target);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
        if (options->verbose) {
            printf("  Written               : %s\n", path);
            /* the peak list as Q-peaks in <map name>.res */
            if (!target->cell.has_cell) {
                printf("  No .res file written  : the unit cell is "
                       "unknown\n");
            } else if (peak_count != 0) {
                char *res_path = derive_output_path(path, NULL, ".res");

                if (res_path == NULL ||
                    patterson_map_write_res(target, &data->structure, peaks,
                                            peak_count, res_path) !=
                        SOLUTION_STATUS_OK) {
                    snprintf(text, sizeof(text), "Cannot write '%s'.",
                             res_path != NULL ? res_path : "(.res file)");
                    set_message(message, message_capacity, text);
                    free(res_path);
                    free(path);
                    free(peaks);
                    patterson_map_free(target);
                    return SOLUTION_STATUS_INVALID_ARGUMENT;
                }
                printf("  Written               : %s (%lu Q-peaks, %s)\n",
                       res_path, (unsigned long)peak_count,
                       data->structure.sfac_count != 0
                           ? "SFAC from the input"
                           : "SFAC C");
                free(res_path);
            }
        }
        free(path);
    }
    free(peaks);
    if (options->verbose)
        fflush(stdout);
    if (map == NULL)
        patterson_map_free(&local_map);
    return SOLUTION_STATUS_OK;
}

/* ctypes-friendly wrapper around crystal_data_patterson. */
SolutionStatus crystal_data_compute_patterson(const CrystalData *data,
                                              int verbose,
                                              int remove_origin,
                                              const char *output_path,
                                              char *message,
                                              size_t message_capacity)
{
    PattersonOptions options;

    patterson_options_init(&options);
    options.verbose = verbose;
    options.remove_origin = remove_origin;
    options.output_path = output_path;
    return crystal_data_patterson(data, &options, NULL, message,
                                  message_capacity);
}

/* ------------------------------------------------------------------------
 * Patterson superposition (Buerger image seeking)
 * ------------------------------------------------------------------------
 *
 * If v = x1 - x2 is the vector between atoms 1 and 2, a copy of the
 * Patterson moved by v, P(u - v), has peaks wherever P(u) has peaks at
 * u = x_j - x2 (and at u = x1 - x_j).  Superposing the two maps with the
 * minimum function
 *
 *     M(u) = min(P(u), P(u - v))
 *
 * keeps only the coinciding peaks: an image of the structure seen from
 * atom 2 (origin) together with its inverse through v/2 (atom 1 at v).
 * Choose v as a strong, ideally single-weight, non-origin Patterson peak;
 * a multiple-weight vector (e.g. a Harker peak) superimposes several
 * images.  The shifted map is obtained by trilinear interpolation, so v
 * need not lie on a grid point.
 */

#define SUPERPOSITION_MINIMUM 0 /* min(P(u), P(u - v)) */
#define SUPERPOSITION_SUM 1     /* P(u) + P(u - v) */

typedef struct {
    size_t peak_index;  /* 1 = strongest non-origin Patterson peak */
    int use_vector;     /* use `vector` instead of peak_index */
    double vector[3];   /* explicit shift vector (fractional) */
    int function;       /* SUPERPOSITION_MINIMUM or SUPERPOSITION_SUM */
    double min_relative_height; /* keep peaks >= this fraction of the
                                   height at the shift vector */
    size_t max_peaks;   /* peaks to list */
    int verbose;        /* print a summary and write <name>_superposition.ccp4 */
    const char *output_path; /* map file name; also writes without verbose */
} SuperpositionOptions;

typedef struct {
    PattersonMap map;      /* superposition map (same grid and cell) */
    double shift[3];       /* shift vector v */
    double shift_height;   /* Patterson height at v */
    PattersonPeak *peaks;  /* coinciding peaks, highest first */
    size_t peak_count;
} SuperpositionResult;

void superposition_options_init(SuperpositionOptions *options)
{
    if (options == NULL)
        return;
    memset(options, 0, sizeof(*options));
    options->peak_index = 1;
    options->function = SUPERPOSITION_MINIMUM;
    options->min_relative_height = 0.10;
    options->max_peaks = 100;
    parameters_apply(&PARAMS_SUPERPOSITION, options);
}

static void params_init_superposition(void *o)
{
    superposition_options_init((SuperpositionOptions *)o);
}

static const ParamField SUPERPOSITION_FIELDS[] = {
    {"function", PARAM_INT, offsetof(SuperpositionOptions, function), 0, 1,
     "superposition function: 0 minimum, 1 sum"},
    {"min_relative_height", PARAM_DOUBLE,
     offsetof(SuperpositionOptions, min_relative_height), 0.0, 1.0,
     "peaks kept: at least this fraction of the height at the shift "
     "vector (the Patterson starts; --superposition-cutoff for the map)"},
};

const ParamTable PARAMS_SUPERPOSITION = {
    "superposition", "Patterson superposition", SUPERPOSITION_FIELDS,
    sizeof(SUPERPOSITION_FIELDS) / sizeof(SUPERPOSITION_FIELDS[0]),
    sizeof(SuperpositionOptions), params_init_superposition};

void superposition_result_free(SuperpositionResult *result)
{
    if (result == NULL)
        return;
    patterson_map_free(&result->map);
    free(result->peaks);
    memset(result, 0, sizeof(*result));
}

/* Trilinear interpolation of a periodic map at fractional (u,v,w). */
static double map_interpolate(const PattersonMap *map, double u, double v,
                              double w)
{
    double position[3];
    long base[3];
    double t[3];
    double value = 0.0;
    int a;
    int corner;

    position[0] = u;
    position[1] = v;
    position[2] = w;
    for (a = 0; a < 3; ++a) {
        double x = position[a] * (double)map->grid[a];
        base[a] = (long)floor(x);
        t[a] = x - (double)base[a];
    }
    for (corner = 0; corner < 8; ++corner) {
        double weight = 1.0;
        long index[3];

        for (a = 0; a < 3; ++a) {
            int upper = (corner >> a) & 1;
            weight *= upper ? t[a] : 1.0 - t[a];
            index[a] = base[a] + upper;
        }
        if (weight != 0.0)
            value += weight * map_value(map, index[0], index[1], index[2]);
    }
    return value;
}

static int is_origin_peak(const PattersonMap *map, const PattersonPeak *peak)
{
    double frac[3];
    int a;

    frac[0] = peak->u;
    frac[1] = peak->v;
    frac[2] = peak->w;
    for (a = 0; a < 3; ++a) {
        double d = frac[a] - floor(frac[a] + 0.5);
        if (fabs(d) * (double)map->grid[a] > 1.0)
            return 0;
    }
    return 1;
}

/*
 * Superposes the Patterson map with a copy of itself moved by a strong
 * Patterson vector and lists the coinciding peaks.  Release the result with
 * superposition_result_free.
 */
SolutionStatus patterson_superposition(const PattersonMap *patterson,
                                       const SuperpositionOptions *options,
                                       SuperpositionResult *result,
                                       char *message,
                                       size_t message_capacity)
{
    SuperpositionOptions default_options;
    PattersonMap *map;
    size_t total;
    size_t iu;
    size_t iv;
    size_t iw;
    char text[256];

    if (patterson == NULL || patterson->values == NULL || result == NULL) {
        set_message(message, message_capacity,
                    "The Patterson map and result must not be null.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(result, 0, sizeof(*result));
    if (options == NULL) {
        superposition_options_init(&default_options);
        options = &default_options;
    }
    if (options->function != SUPERPOSITION_MINIMUM &&
        options->function != SUPERPOSITION_SUM) {
        set_message(message, message_capacity,
                    "Unknown superposition function.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }

    /* choose the shift vector */
    if (options->use_vector) {
        int a;
        for (a = 0; a < 3; ++a)
            result->shift[a] =
                options->vector[a] - floor(options->vector[a]);
    } else {
        size_t wanted = options->peak_index;
        size_t search = wanted + 1;
        size_t count;
        size_t p;
        size_t non_origin = 0;
        PattersonPeak *peaks;

        if (wanted == 0) {
            set_message(message, message_capacity,
                        "The peak index starts at 1.");
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
        peaks = (PattersonPeak *)malloc(search * sizeof(*peaks));
        if (peaks == NULL)
            goto out_of_memory;
        count = patterson_map_find_peaks(patterson, peaks, search);
        for (p = 0; p < count; ++p) {
            if (is_origin_peak(patterson, &peaks[p]))
                continue;
            if (++non_origin == wanted) {
                result->shift[0] = peaks[p].u;
                result->shift[1] = peaks[p].v;
                result->shift[2] = peaks[p].w;
                break;
            }
        }
        free(peaks);
        if (non_origin < wanted) {
            snprintf(text, sizeof(text),
                     "The Patterson map has fewer than %lu non-origin "
                     "peaks.",
                     (unsigned long)wanted);
            set_message(message, message_capacity, text);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
    }
    result->shift_height = map_interpolate(patterson, result->shift[0],
                                           result->shift[1],
                                           result->shift[2]);

    /* superpose P(u) and P(u - v) */
    map = &result->map;
    *map = *patterson;
    map->values = NULL;
    total = patterson->grid[0] * patterson->grid[1] * patterson->grid[2];
    map->values = (double *)malloc(total * sizeof(*map->values));
    if (map->values == NULL)
        goto out_of_memory;
    for (iw = 0; iw < map->grid[2]; ++iw) {
        for (iv = 0; iv < map->grid[1]; ++iv) {
            for (iu = 0; iu < map->grid[0]; ++iu) {
                size_t index = iu + map->grid[0] * (iv + map->grid[1] * iw);
                double original = patterson->values[index];
                double moved = map_interpolate(
                    patterson,
                    (double)iu / (double)map->grid[0] - result->shift[0],
                    (double)iv / (double)map->grid[1] - result->shift[1],
                    (double)iw / (double)map->grid[2] - result->shift[2]);

                map->values[index] =
                    options->function == SUPERPOSITION_MINIMUM
                        ? (original < moved ? original : moved)
                        : original + moved;
            }
        }
    }
    {
        double sum = 0.0;
        double sum2 = 0.0;
        size_t i;

        map->minimum = map->maximum = map->values[0];
        for (i = 0; i < total; ++i) {
            double value = map->values[i];
            if (value < map->minimum)
                map->minimum = value;
            if (value > map->maximum)
                map->maximum = value;
            sum += value;
            sum2 += value * value;
        }
        sum /= (double)total;
        sum2 = sum2 / (double)total - sum * sum;
        map->rms = sum2 > 0.0 ? sqrt(sum2) : 0.0;
        map->origin = map->values[0];
    }

    /* coinciding peaks; heights relative to the shift peak (= 999) */
    if (options->max_peaks != 0) {
        double reference = options->function == SUPERPOSITION_MINIMUM
                               ? result->shift_height
                               : 2.0 * result->shift_height;
        double threshold = reference > 0.0
                               ? options->min_relative_height * reference
                               : -HUGE_VAL;

        result->peaks =
            (PattersonPeak *)malloc(options->max_peaks * sizeof(*result->peaks));
        if (result->peaks == NULL)
            goto out_of_memory;
        result->peak_count =
            find_map_peaks(map, result->peaks, options->max_peaks, 0,
                           reference, threshold);
    }

    snprintf(text, sizeof(text),
             "Superposition on vector (%.4f, %.4f, %.4f) of height %.4g: "
             "%lu coinciding peaks.",
             result->shift[0], result->shift[1], result->shift[2],
             result->shift_height, (unsigned long)result->peak_count);
    set_message(message, message_capacity, text);
    return SOLUTION_STATUS_OK;

out_of_memory:
    superposition_result_free(result);
    set_message(message, message_capacity,
                "Out of memory during the Patterson superposition.");
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}

SolutionStatus superposition_map_write_ccp4(const SuperpositionResult *result,
                                            const char *path)
{
    if (result == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    return map_write_ccp4(&result->map, path,
                          "JardIN Patterson superposition map");
}

/*
 * Writes the coinciding superposition peaks as Q-peaks in a SHELX .res file.
 * The unit cell and wavelength come from `structure`.  The peaks form a P1
 * image of the structure (coordinates relative to the atom at the origin of
 * the image, plus the inverted image through v/2), so the file uses
 * LATT -1 and no SYMM cards; the input space-group symmetry would generate
 * spurious copies.
 *
 * SFAC/UNIT: when `structure` carries an SFAC list (from a SHELX .ins), it
 * is kept, with its UNIT values if they were given (otherwise 1 each).
 * Without one (e.g. CIF input), SFAC is C and UNIT is half the number of
 * peaks, rounded up.  Every SFAC entry must be a chemical element symbol.
 * The Q-peak height column holds the relative height (shift peak = 999).
 */
SolutionStatus superposition_write_res(const SuperpositionResult *result,
                                       const StructureData *structure,
                                       const char *path)
{
    char title[128];
    static const char *const remarks[] = {
        "Written by JardIN (minimum-function Patterson superposition)",
        "Q-peaks are the coinciding peaks: a P1 image of the structure seen",
        "from the atom at the origin, plus its inverse through v/2.",
        "Q-peak heights are relative to the shift peak (= 999).",
        NULL};

    if (result == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    snprintf(title, sizeof(title),
             "Patterson superposition on vector %.4f %.4f %.4f",
             result->shift[0], result->shift[1], result->shift[2]);
    return write_peaks_res(path, &result->map.cell, structure, result->peaks,
                           result->peak_count, -1, NULL, 0, title, remarks);
}

/*
 * Computes the Patterson map of data->hkl (already expanded to P1) and its
 * superposition.  With superposition_options->verbose, the summary and the
 * coinciding peaks are printed and the map is written to
 * <hkl-file-stem>_superposition.ccp4 (or superposition_options->output_path,
 * which also causes it to be written without verbose).  In verbose mode the
 * coinciding peaks are also written as Q-peaks to a SHELX .res file of the
 * same name (superposition_write_res).  The Patterson map
 * itself is printed/written according to patterson_options.  `result` may
 * be NULL when only the file and summary are wanted.
 */
SolutionStatus crystal_data_patterson_superposition(
    const CrystalData *data, const PattersonOptions *patterson_options,
    const SuperpositionOptions *superposition_options,
    SuperpositionResult *result, char *message, size_t message_capacity)
{
    SuperpositionOptions default_options;
    SuperpositionResult local_result;
    SuperpositionResult *target = result != NULL ? result : &local_result;
    PattersonMap patterson;
    SolutionStatus status;
    char text[256];

    if (data == NULL) {
        set_message(message, message_capacity,
                    "Crystal data must not be null.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    if (superposition_options == NULL) {
        superposition_options_init(&default_options);
        superposition_options = &default_options;
    }
    status = crystal_data_patterson(data, patterson_options, &patterson,
                                    message, message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;
    status = patterson_superposition(&patterson, superposition_options,
                                     target, message, message_capacity);
    patterson_map_free(&patterson);
    if (status != SOLUTION_STATUS_OK)
        return status;

    if (superposition_options->verbose) {
        size_t p;

        printf("Patterson superposition (%s function)\n",
               superposition_options->function == SUPERPOSITION_MINIMUM
                   ? "minimum"
                   : "sum");
        printf("  Shift vector          : %.4f %.4f %.4f", target->shift[0],
               target->shift[1], target->shift[2]);
        if (target->map.cell.has_cell)
            printf("  (%.3f A)",
                   vector_length(&target->map.cell,
                                 target->shift[0] -
                                     floor(target->shift[0] + 0.5),
                                 target->shift[1] -
                                     floor(target->shift[1] + 0.5),
                                 target->shift[2] -
                                     floor(target->shift[2] + 0.5)));
        printf("\n  Height at shift       : %.4g\n", target->shift_height);
        printf("  Min / max / rms       : %.4g / %.4g / %.4g\n",
               target->map.minimum, target->map.maximum, target->map.rms);
        printf("  Coinciding peaks (>= %.0f%% of the shift peak; shift peak "
               "= 999)\n",
               100.0 * superposition_options->min_relative_height);
        printf("    %3s %8s %8s %8s %7s %9s %9s\n", "#", "u", "v", "w",
               "height", "d(0)/A", "d(v)/A");
        for (p = 0; p < target->peak_count; ++p) {
            const PattersonPeak *peak = &target->peaks[p];
            double du = peak->u - target->shift[0];
            double dv = peak->v - target->shift[1];
            double dw = peak->w - target->shift[2];
            double to_shift =
                target->map.cell.has_cell
                    ? vector_length(&target->map.cell,
                                    du - floor(du + 0.5),
                                    dv - floor(dv + 0.5),
                                    dw - floor(dw + 0.5))
                    : 0.0;

            printf("    %3lu %8.4f %8.4f %8.4f %7.0f %9.3f %9.3f\n",
                   (unsigned long)(p + 1), peak->u, peak->v, peak->w,
                   peak->relative, peak->length, to_shift);
        }
    }
    if (superposition_options->verbose ||
        superposition_options->output_path != NULL) {
        char *path = superposition_options->output_path != NULL
                         ? copy_string(superposition_options->output_path)
                         : derive_output_path(data->hkl.source_path,
                                              data->structure.source_path,
                                              "_superposition.ccp4");

        if (path == NULL) {
            superposition_result_free(target);
            set_message(message, message_capacity,
                        "Out of memory while writing the superposition map.");
            return SOLUTION_STATUS_OUT_OF_MEMORY;
        }
        if (superposition_map_write_ccp4(target, path) !=
            SOLUTION_STATUS_OK) {
            snprintf(text, sizeof(text), "Cannot write '%s'.", path);
            set_message(message, message_capacity, text);
            free(path);
            superposition_result_free(target);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
        if (superposition_options->verbose) {
            printf("  Written               : %s\n", path);
            if (!target->map.cell.has_cell) {
                printf("  No .res file written  : the unit cell is "
                       "unknown\n");
            } else {
                char *res_path = derive_output_path(path, NULL, ".res");

                if (res_path == NULL ||
                    superposition_write_res(target, &data->structure,
                                            res_path) != SOLUTION_STATUS_OK) {
                    snprintf(text, sizeof(text), "Cannot write '%s'.",
                             res_path != NULL ? res_path : "(.res file)");
                    set_message(message, message_capacity, text);
                    free(res_path);
                    free(path);
                    superposition_result_free(target);
                    return SOLUTION_STATUS_INVALID_ARGUMENT;
                }
                printf("  Written               : %s (%lu Q-peaks, %s)\n",
                       res_path, (unsigned long)target->peak_count,
                       data->structure.sfac_count != 0
                           ? "SFAC from the input"
                           : "SFAC C");
                free(res_path);
            }
        }
        free(path);
    }
    if (superposition_options->verbose)
        fflush(stdout);
    if (result == NULL)
        superposition_result_free(&local_result);
    return SOLUTION_STATUS_OK;
}

/* ctypes-friendly wrapper: superposition on the peak_index-th strongest
   non-origin Patterson peak with the minimum function. */
SolutionStatus crystal_data_compute_superposition(
    const CrystalData *data, int verbose, int remove_origin,
    size_t peak_index, double min_relative_height, const char *output_path,
    char *message, size_t message_capacity)
{
    PattersonOptions patterson_options;
    SuperpositionOptions options;

    patterson_options_init(&patterson_options);
    patterson_options.remove_origin = remove_origin;
    superposition_options_init(&options);
    options.verbose = verbose;
    options.peak_index = peak_index;
    if (min_relative_height > 0.0)
        options.min_relative_height = min_relative_height;
    options.output_path = output_path;
    return crystal_data_patterson_superposition(
        data, &patterson_options, &options, NULL, message, message_capacity);
}

/* ------------------------------------------------------------------------
 * Normalized structure factors E
 * ------------------------------------------------------------------------
 *
 *     E^2(h) = I(h) / ( eps(h) * <I/eps>(s^2) )
 *
 * <I/eps>(s^2) is the mean of I/eps in equal-count resolution shells,
 * interpolated between the shell centres (log-linearly in s^2 = 1/d^2) and
 * finally scaled so that <E^2> = 1 overall.  This "K-curve" normalization
 * needs no composition or scattering factors.
 *
 * eps(h) is the number of point-group operations with h R = h; h is centric
 * when some R gives h R = -h.  The point group is the closure of the
 * rotation parts of the symmetry operations, so the operation list must be
 * complete (including the inversion centre for centrosymmetric groups).
 * Reflections that are systematically absent under one of the operations
 * (h R = h and h.t not an integer) are flagged and excluded.
 */

#define NORMALIZATION_MAX_SHELLS 50

typedef struct {
    int value_column;   /* intensity column; HKL_COLUMN_AUTO to detect */
    size_t shell_count; /* resolution shells; 0 -> automatic */
    int verbose;        /* print statistics and write <name>_E.txt */
    const char *output_path; /* E file name; also writes without verbose */
    int merge_for_statistics; /* 1 (default): K-curve, scale and statistics
                                 from the Laue-merged unique set; E is then
                                 given for every input record.  0: all from
                                 the input records as they are. */
} NormalizationOptions;

typedef struct {
    int h;
    int k;
    int l;
    double e;     /* |E| (0 for absent reflections) */
    double e2;    /* E^2 (negative when I < 0) */
    double s2;    /* 1/d^2 */
    double intensity; /* the input intensity I */
    int epsilon;  /* statistical weight eps(h) */
    int centric;  /* phase restricted by symmetry */
    int absent;   /* systematically absent; excluded from statistics */
} NormalizedReflection;

typedef struct {
    double d_max;
    double d_min;
    size_t count;
    double mean_i_eps; /* <I/eps> */
    double mean_e2;    /* <E^2> after normalization */
    double s2_centre;  /* mean 1/d^2 of the shell (interpolation node) */
} NormalizationShell;

/*
 * reflections[] holds one entry per input record (in input order; records
 * without an intensity and 0 0 0 are skipped).  The shells, scale and the
 * E statistics (mean_e ... fraction_e_above) describe the set they were
 * computed from: the unique_count merged reflections when
 * merge_for_statistics is set, otherwise the records themselves.
 */
typedef struct {
    NormalizedReflection *reflections;
    size_t count;             /* reflections stored (absent ones included) */
    NormalizationShell *shells;
    size_t shell_count;
    size_t used;              /* stored non-absent reflections */
    size_t absent;            /* stored absent reflections */
    size_t centric;           /* stored non-absent centric reflections */
    size_t unique_count;      /* non-absent reflections behind the stats */
    double scale;             /* E^2 = I / (eps <I/eps>(s^2) scale) */
    size_t point_group_order;
    int centrosymmetric;      /* point group contains the inversion */
    double d_min;
    double mean_e;            /* <|E|> */
    double mean_e2;           /* <E^2> (1 by construction) */
    double mean_abs_e2_minus_1;          /* all non-absent */
    double mean_abs_e2_minus_1_acentric; /* acentric only (0 if none) */
    double fraction_e_above[3];          /* |E| > 1, 2, 3 */
} NormalizedData;

void normalization_options_init(NormalizationOptions *options)
{
    if (options == NULL)
        return;
    memset(options, 0, sizeof(*options));
    options->value_column = HKL_COLUMN_AUTO;
    options->merge_for_statistics = 1;
    parameters_apply(&PARAMS_NORMALIZATION, options);
}

static void params_init_normalization(void *o)
{
    normalization_options_init((NormalizationOptions *)o);
}

static const ParamField NORMALIZATION_FIELDS[] = {
    {"shell_count", PARAM_SIZE, offsetof(NormalizationOptions, shell_count),
     0, 200, "resolution shells of the K-curve (0: automatic)"},
    {"merge_for_statistics", PARAM_INT,
     offsetof(NormalizationOptions, merge_for_statistics), 0, 1,
     "1: scale and statistics from the Laue-merged unique set"},
};

const ParamTable PARAMS_NORMALIZATION = {
    "normalization", "Normalization (E values)", NORMALIZATION_FIELDS,
    sizeof(NORMALIZATION_FIELDS) / sizeof(NORMALIZATION_FIELDS[0]),
    sizeof(NormalizationOptions), params_init_normalization};

void normalized_data_free(NormalizedData *data)
{
    if (data == NULL)
        return;
    free(data->reflections);
    free(data->shells);
    memset(data, 0, sizeof(*data));
}

/* <I/eps> at s2, interpolated between shell centres. */
static double interpolate_shell_mean(const double *centres,
                                     const double *means, size_t count,
                                     double s2)
{
    size_t i;

    if (count == 1 || s2 <= centres[0])
        return means[0];
    if (s2 >= centres[count - 1])
        return means[count - 1];
    for (i = 1; i < count; ++i) {
        if (s2 <= centres[i]) {
            double width = centres[i] - centres[i - 1];
            double t = width > 0.0 ? (s2 - centres[i - 1]) / width : 0.0;

            if (means[i - 1] > 0.0 && means[i] > 0.0)
                return exp((1.0 - t) * log(means[i - 1]) +
                           t * log(means[i]));
            return (1.0 - t) * means[i - 1] + t * means[i];
        }
    }
    return means[count - 1];
}

/*
 * Normalizes the reflections of `hkl` on their own: K-curve, scale and
 * statistics all from `hkl`, using data->structure.cell and
 * data->structure.symmetry_operations.
 */
static SolutionStatus normalize_core(const CrystalData *data,
                                     const HklData *hkl,
                                     const NormalizationOptions *options,
                                     NormalizedData *out, char *message,
                                     size_t message_capacity)
{
    NormalizationOptions default_options;
    HklMergeOptions column_options;
    LaueGroup point_group;
    SymmetryOperation *operations = NULL;
    double g_star[3][3];
    double volume;
    double *intensity = NULL;
    double *keys = NULL;
    double *centres = NULL;
    double *means = NULL;
    size_t operation_count = 0;
    size_t column_count;
    size_t i;
    size_t shell;
    int value_column;
    int sigma_column;
    SolutionStatus status;
    char text[256];

    if (data == NULL || hkl == NULL || out == NULL) {
        set_message(message, message_capacity,
                    "Crystal data and output must not be null.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(out, 0, sizeof(*out));
    if (options == NULL) {
        normalization_options_init(&default_options);
        options = &default_options;
    }
    if (hkl->reflection_count == 0) {
        set_message(message, message_capacity,
                    "No HKL reflections were supplied.");
        return SOLUTION_STATUS_NO_REFLECTIONS;
    }
    if (!data->structure.cell.has_cell ||
        !reciprocal_metric(&data->structure.cell, g_star, &volume)) {
        set_message(message, message_capacity,
                    "A valid unit cell is needed to normalize the data.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }

    column_count = hkl->column_count != 0
                       ? hkl->column_count
                       : hkl->reflections[0].value_count;
    for (i = 0; i < hkl->reflection_count; ++i) {
        if (hkl->reflections[i].value_count != column_count) {
            set_message(message, message_capacity,
                        "Reflections have inconsistent numbers of values.");
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
    }
    if (column_count == 0) {
        set_message(message, message_capacity,
                    "The reflections carry no intensity values.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    hkl_merge_options_init(&column_options);
    column_options.value_column = options->value_column;
    column_options.sigma_column = HKL_COLUMN_NONE;
    status = resolve_merge_columns(hkl, column_count, &column_options,
                                   &value_column, &sigma_column, message,
                                   message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;

    /* point group (no forced inversion) and the full operations */
    status = build_rotation_group(&data->structure, &point_group, 0, message,
                                  message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;
    out->point_group_order = point_group.count;
    {
        static const RotationMatrix inversion = {
            {{-1, 0, 0}, {0, -1, 0}, {0, 0, -1}}};
        out->centrosymmetric = laue_group_contains(&point_group, &inversion);
    }
    if (data->structure.symmetry_operation_count != 0) {
        operations = (SymmetryOperation *)malloc(
            data->structure.symmetry_operation_count * sizeof(*operations));
        if (operations == NULL)
            goto out_of_memory;
        for (i = 0; i < data->structure.symmetry_operation_count; ++i)
            if (parse_symop(data->structure.symmetry_operations[i],
                            &operations[operation_count].rotation,
                            operations[operation_count].translation))
                ++operation_count;
    }

    out->reflections = (NormalizedReflection *)malloc(
        hkl->reflection_count * sizeof(*out->reflections));
    intensity = (double *)malloc(hkl->reflection_count *
                                 sizeof(*intensity));
    if (out->reflections == NULL || intensity == NULL)
        goto out_of_memory;

    for (i = 0; i < hkl->reflection_count; ++i) {
        const Reflection *r = &hkl->reflections[i];
        NormalizedReflection *n;
        size_t g;
        size_t o;

        if ((r->h == 0 && r->k == 0 && r->l == 0) ||
            !r->values[value_column].present)
            continue;
        n = &out->reflections[out->count];
        memset(n, 0, sizeof(*n));
        n->h = r->h;
        n->k = r->k;
        n->l = r->l;
        n->s2 = reflection_s2(g_star, r->h, r->k, r->l);
        for (g = 0; g < point_group.count; ++g) {
            int image[3];

            apply_rotation(&point_group.ops[g], r->h, r->k, r->l, image);
            if (image[0] == r->h && image[1] == r->k && image[2] == r->l)
                ++n->epsilon;
            else if (image[0] == -r->h && image[1] == -r->k &&
                     image[2] == -r->l)
                n->centric = 1;
        }
        for (o = 0; o < operation_count && !n->absent; ++o) {
            int image[3];

            apply_rotation(&operations[o].rotation, r->h, r->k, r->l, image);
            if (image[0] == r->h && image[1] == r->k && image[2] == r->l) {
                double phase = r->h * operations[o].translation[0] +
                               r->k * operations[o].translation[1] +
                               r->l * operations[o].translation[2];
                if (fabs(phase - floor(phase + 0.5)) > 1e-6)
                    n->absent = 1;
            }
        }
        intensity[out->count] = r->values[value_column].value;
        n->intensity = intensity[out->count];
        if (n->absent)
            ++out->absent;
        else if (n->centric)
            ++out->centric;
        ++out->count;
    }
    out->used = out->count - out->absent;
    out->unique_count = out->used;
    if (out->used == 0) {
        free(operations);
        free(intensity);
        normalized_data_free(out);
        set_message(message, message_capacity,
                    "No reflections left to normalize (all absent or "
                    "without intensity).");
        return SOLUTION_STATUS_NO_REFLECTIONS;
    }

    /* equal-count resolution shells over the non-absent reflections */
    out->shell_count = options->shell_count != 0 ? options->shell_count
                                                 : out->used / 100;
    if (out->shell_count < 1)
        out->shell_count = 1;
    if (out->shell_count > NORMALIZATION_MAX_SHELLS)
        out->shell_count = NORMALIZATION_MAX_SHELLS;
    if (out->shell_count > out->used)
        out->shell_count = out->used;
    keys = (double *)malloc(out->used * 2 * sizeof(*keys));
    out->shells = (NormalizationShell *)calloc(out->shell_count,
                                               sizeof(*out->shells));
    centres = (double *)malloc(out->shell_count * sizeof(*centres));
    means = (double *)malloc(out->shell_count * sizeof(*means));
    if (keys == NULL || out->shells == NULL || centres == NULL ||
        means == NULL)
        goto out_of_memory;
    {
        size_t used = 0;
        for (i = 0; i < out->count; ++i) {
            if (out->reflections[i].absent)
                continue;
            keys[2 * used] = out->reflections[i].s2;
            keys[2 * used + 1] = (double)i;
            ++used;
        }
    }
    qsort(keys, out->used, 2 * sizeof(*keys), compare_doubles_by_key);
    for (shell = 0; shell < out->shell_count; ++shell) {
        size_t first = shell * out->used / out->shell_count;
        size_t last = (shell + 1) * out->used / out->shell_count;
        NormalizationShell *sh = &out->shells[shell];
        double s2_sum = 0.0;
        double sum = 0.0;

        for (i = first; i < last; ++i) {
            size_t index = (size_t)keys[2 * i + 1];
            s2_sum += out->reflections[index].s2;
            sum += intensity[index] / out->reflections[index].epsilon;
        }
        sh->count = last - first;
        sh->mean_i_eps = sum / (double)sh->count;
        sh->d_max = keys[2 * first] > 0.0 ? 1.0 / sqrt(keys[2 * first]) : 0.0;
        sh->d_min = 1.0 / sqrt(keys[2 * (last - 1)]);
        centres[shell] = s2_sum / (double)sh->count;
        sh->s2_centre = centres[shell];
        means[shell] = sh->mean_i_eps;
    }
    out->d_min = out->shells[out->shell_count - 1].d_min;

    /* E^2, then the overall scale so that <E^2> = 1 */
    {
        double sum = 0.0;

        for (i = 0; i < out->count; ++i) {
            NormalizedReflection *n = &out->reflections[i];
            double k;

            if (n->absent)
                continue;
            k = interpolate_shell_mean(centres, means, out->shell_count,
                                       n->s2);
            n->e2 = k > 0.0 ? intensity[i] / (n->epsilon * k) : 0.0;
            sum += n->e2;
        }
        sum /= (double)out->used;
        out->scale = sum > 0.0 ? sum : 1.0;
        for (i = 0; i < out->count; ++i) {
            NormalizedReflection *n = &out->reflections[i];

            if (n->absent)
                continue;
            n->e2 /= out->scale;
            n->e = n->e2 > 0.0 ? sqrt(n->e2) : 0.0;
        }
    }

    /* statistics */
    {
        size_t acentric = 0;
        double acentric_sum = 0.0;

        for (i = 0; i < out->count; ++i) {
            const NormalizedReflection *n = &out->reflections[i];
            double deviation;

            if (n->absent)
                continue;
            deviation = fabs(n->e2 - 1.0);
            out->mean_e += n->e;
            out->mean_e2 += n->e2;
            out->mean_abs_e2_minus_1 += deviation;
            if (!n->centric) {
                acentric_sum += deviation;
                ++acentric;
            }
            if (n->e > 1.0)
                out->fraction_e_above[0] += 1.0;
            if (n->e > 2.0)
                out->fraction_e_above[1] += 1.0;
            if (n->e > 3.0)
                out->fraction_e_above[2] += 1.0;
        }
        out->mean_e /= (double)out->used;
        out->mean_e2 /= (double)out->used;
        out->mean_abs_e2_minus_1 /= (double)out->used;
        out->mean_abs_e2_minus_1_acentric =
            acentric != 0 ? acentric_sum / (double)acentric : 0.0;
        for (i = 0; i < 3; ++i)
            out->fraction_e_above[i] /= (double)out->used;
        for (shell = 0; shell < out->shell_count; ++shell) {
            size_t first = shell * out->used / out->shell_count;
            size_t last = (shell + 1) * out->used / out->shell_count;
            double sum = 0.0;

            for (i = first; i < last; ++i)
                sum += out->reflections[(size_t)keys[2 * i + 1]].e2;
            out->shells[shell].mean_e2 = sum / (double)(last - first);
        }
    }

    free(operations);
    free(intensity);
    free(keys);
    free(centres);
    free(means);

    snprintf(text, sizeof(text),
             "Normalized %lu reflections (%lu absent excluded, %lu centric) "
             "in %lu shells to d = %.3f A; <|E^2-1|> = %.3f.",
             (unsigned long)out->used, (unsigned long)out->absent,
             (unsigned long)out->centric, (unsigned long)out->shell_count,
             out->d_min, out->mean_abs_e2_minus_1);
    set_message(message, message_capacity, text);
    return SOLUTION_STATUS_OK;

out_of_memory:
    free(operations);
    free(intensity);
    free(keys);
    free(centres);
    free(means);
    normalized_data_free(out);
    set_message(message, message_capacity,
                "Out of memory while normalizing the data.");
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}

/*
 * Computes E for every record of data->hkl (in input order; 0 0 0 and
 * records without an intensity are skipped), using data->structure.cell and
 * data->structure.symmetry_operations.
 *
 * With options->merge_for_statistics (the default), the records are first
 * merged in the Laue group; the K-curve <I/eps>(s^2), the overall scale and
 * the E statistics come from that unique set (each independent reflection
 * counted once), and are then applied to every input record, so repeated
 * measurements and symmetry equivalents each get their own E.  Release the
 * result with normalized_data_free.
 */
SolutionStatus normalize_structure_factors(const CrystalData *data,
                                           const NormalizationOptions *options,
                                           NormalizedData *out,
                                           char *message,
                                           size_t message_capacity)
{
    NormalizationOptions default_options;
    HklMergeOptions merge_options;
    HklData merged;
    NormalizedData unique;
    NormalizedData records;
    double *centres = NULL;
    double *means = NULL;
    size_t i;
    SolutionStatus status;
    char text[256];

    if (data == NULL || out == NULL) {
        set_message(message, message_capacity,
                    "Crystal data and output must not be null.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(out, 0, sizeof(*out));
    if (options == NULL) {
        normalization_options_init(&default_options);
        options = &default_options;
    }
    if (!options->merge_for_statistics)
        return normalize_core(data, &data->hkl, options, out, message,
                              message_capacity);

    /* K-curve and statistics from the merged unique set */
    hkl_merge_options_init(&merge_options);
    merge_options.expand_to_p1 = 0;
    merge_options.value_column = options->value_column;
    status = hkl_merge_expand_p1(data, &merge_options, &merged, NULL, message,
                                 message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;
    status = normalize_core(data, &merged, options, &unique, message,
                            message_capacity);
    hkl_data_free(&merged);
    if (status != SOLUTION_STATUS_OK)
        return status;

    /* every input record: classification (s^2, eps, centric, absent) */
    status = normalize_core(data, &data->hkl, options, &records, message,
                            message_capacity);
    if (status != SOLUTION_STATUS_OK) {
        normalized_data_free(&unique);
        return status;
    }

    /* E of every record from the unique K-curve and scale */
    centres = (double *)malloc(unique.shell_count * sizeof(*centres));
    means = (double *)malloc(unique.shell_count * sizeof(*means));
    if (centres == NULL || means == NULL) {
        free(centres);
        free(means);
        normalized_data_free(&unique);
        normalized_data_free(&records);
        set_message(message, message_capacity,
                    "Out of memory while normalizing the data.");
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    for (i = 0; i < unique.shell_count; ++i) {
        centres[i] = unique.shells[i].s2_centre;
        means[i] = unique.shells[i].mean_i_eps;
    }
    for (i = 0; i < records.count; ++i) {
        NormalizedReflection *n = &records.reflections[i];
        double k;

        if (n->absent)
            continue;
        k = interpolate_shell_mean(centres, means, unique.shell_count, n->s2);
        n->e2 = k > 0.0 ? n->intensity / (n->epsilon * k * unique.scale)
                        : 0.0;
        n->e = n->e2 > 0.0 ? sqrt(n->e2) : 0.0;
    }
    free(centres);
    free(means);

    /* records from the input, curve and statistics from the unique set */
    *out = unique;
    out->reflections = records.reflections;
    out->count = records.count;
    out->used = records.used;
    out->absent = records.absent;
    out->centric = records.centric;
    free(unique.reflections);
    free(records.shells);

    snprintf(text, sizeof(text),
             "Normalized %lu input reflections (%lu absent excluded, %lu "
             "centric); K-curve and statistics from %lu unique reflections "
             "in %lu shells to d = %.3f A; <|E^2-1|> = %.3f.",
             (unsigned long)out->used, (unsigned long)out->absent,
             (unsigned long)out->centric, (unsigned long)out->unique_count,
             (unsigned long)out->shell_count, out->d_min,
             out->mean_abs_e2_minus_1);
    set_message(message, message_capacity, text);
    return SOLUTION_STATUS_OK;
}

/* Writes h k l |E| E^2 eps centric absent, one reflection per line. */
SolutionStatus normalized_data_write(const NormalizedData *data,
                                     const char *path)
{
    FILE *file;
    size_t i;

    if (data == NULL || path == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    file = fopen(path, "w");
    if (file == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    fprintf(file, "# Normalized structure factors written by JardIN\n");
    fprintf(file, "#   h   k   l      |E|       E^2 eps centric absent\n");
    for (i = 0; i < data->count; ++i) {
        const NormalizedReflection *n = &data->reflections[i];

        fprintf(file, "%5d%4d%4d %8.4f %9.4f %3d %7d %6d\n", n->h, n->k,
                n->l, n->e, n->e2, n->epsilon, n->centric, n->absent);
    }
    if (fclose(file) != 0)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    return SOLUTION_STATUS_OK;
}

/*
 * normalize_structure_factors plus reporting: with options->verbose the
 * shell table and E statistics are printed and the E values are written to
 * <hkl-file-stem>_E.txt (or options->output_path, which also causes the
 * file to be written without verbose).  `out` may be NULL.
 */
SolutionStatus crystal_data_normalize(const CrystalData *data,
                                      const NormalizationOptions *options,
                                      NormalizedData *out, char *message,
                                      size_t message_capacity)
{
    NormalizationOptions default_options;
    NormalizedData local;
    NormalizedData *target = out != NULL ? out : &local;
    SolutionStatus status;
    char text[256];

    if (options == NULL) {
        normalization_options_init(&default_options);
        options = &default_options;
    }
    status = normalize_structure_factors(data, options, target, message,
                                         message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;

    if (options->verbose) {
        size_t s;

        printf("Normalized structure factors (E)\n");
        printf("  Point group           : order %lu, %s\n",
               (unsigned long)target->point_group_order,
               target->centrosymmetric ? "centrosymmetric"
                                       : "non-centrosymmetric");
        printf("  Input reflections     : %lu with E, %lu systematically "
               "absent (E = 0), %lu centric\n",
               (unsigned long)target->used, (unsigned long)target->absent,
               (unsigned long)target->centric);
        printf("  Statistics from       : %lu %s reflections\n",
               (unsigned long)target->unique_count,
               options->merge_for_statistics ? "merged unique" : "input");
        printf("  Shells                : %lu, d_min %.3f A\n",
               (unsigned long)target->shell_count, target->d_min);
        printf("    %15s %7s %12s %7s\n", "d range / A", "n", "<I/eps>",
               "<E^2>");
        for (s = 0; s < target->shell_count; ++s) {
            const NormalizationShell *sh = &target->shells[s];
            printf("    %6.3f - %6.3f %7lu %12.4g %7.3f\n", sh->d_max,
                   sh->d_min, (unsigned long)sh->count, sh->mean_i_eps,
                   sh->mean_e2);
        }
        printf("  E statistics          :   this data   centric  acentric\n");
        printf("    <|E|>               : %11.3f %9.3f %9.3f\n",
               target->mean_e, 0.798, 0.886);
        printf("    <E^2>               : %11.3f %9.3f %9.3f\n",
               target->mean_e2, 1.000, 1.000);
        printf("    <|E^2-1|>           : %11.3f %9.3f %9.3f\n",
               target->mean_abs_e2_minus_1, 0.968, 0.736);
        if (target->centric != 0 && target->centric != target->used)
            printf("    <|E^2-1|> acentric  : %11.3f %9s %9.3f\n",
                   target->mean_abs_e2_minus_1_acentric, "", 0.736);
        printf("    |E| > 1  (%%)        : %11.2f %9.2f %9.2f\n",
               100.0 * target->fraction_e_above[0], 31.73, 36.79);
        printf("    |E| > 2  (%%)        : %11.2f %9.2f %9.2f\n",
               100.0 * target->fraction_e_above[1], 4.55, 1.83);
        printf("    |E| > 3  (%%)        : %11.2f %9.2f %9.2f\n",
               100.0 * target->fraction_e_above[2], 0.27, 0.01);
    }
    if (options->verbose || options->output_path != NULL) {
        char *path = options->output_path != NULL
                         ? copy_string(options->output_path)
                         : derive_output_path(data->hkl.source_path,
                                              data->structure.source_path,
                                              "_E.txt");

        if (path == NULL) {
            normalized_data_free(target);
            set_message(message, message_capacity,
                        "Out of memory while writing the E values.");
            return SOLUTION_STATUS_OUT_OF_MEMORY;
        }
        if (normalized_data_write(target, path) != SOLUTION_STATUS_OK) {
            snprintf(text, sizeof(text), "Cannot write '%s'.", path);
            set_message(message, message_capacity, text);
            free(path);
            normalized_data_free(target);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
        if (options->verbose)
            printf("  Written               : %s\n", path);
        free(path);
    }
    if (options->verbose)
        fflush(stdout);
    if (out == NULL)
        normalized_data_free(&local);
    return SOLUTION_STATUS_OK;
}

/* ctypes-friendly wrapper around crystal_data_normalize. */
SolutionStatus crystal_data_compute_e_values(const CrystalData *data,
                                             int verbose,
                                             const char *output_path,
                                             char *message,
                                             size_t message_capacity)
{
    NormalizationOptions options;

    normalization_options_init(&options);
    options.verbose = verbose;
    options.output_path = output_path;
    return crystal_data_normalize(data, &options, NULL, message,
                                  message_capacity);
}

/* ------------------------------------------------------------------------
 * Direct methods: tangent formula in P1
 * ------------------------------------------------------------------------
 *
 * 1. The reflections are merged in the Laue group, expanded to P1 and
 *    normalized; the strong reflections |E| > e_min (1.5) are kept, with
 *    their Friedel mates sharing one phase (phi(-h) = -phi(h)).
 * 2. Sigma-2 triplets: for each strong h, pairs (k, h-k) of strong
 *    reflections with kappa = 2 |E_h E_k E_h-k| / sqrt(N); the strongest
 *    max_pairs are kept.  alpha_est(h) = sum kappa I1(kappa)/I0(kappa).
 * 3. Starting set: the start_fraction (20 %) best-connected reflections
 *    (largest alpha_est), the same for both approaches:
 *      - Patterson: phases calculated from the coinciding peaks of a
 *        Patterson superposition (on the 1st, 2nd, ... strongest vector);
 *      - random: random phases (random_trials trials).
 * 4. Tangent formula: phases are extended to the other strong reflections
 *    (most reliable first, starting set fixed) and then all are refined
 *    with the weighted tangent formula.  Trials are ranked by
 *    R_alpha = sum |alpha - alpha_est| / sum alpha_est (lower is better).
 * 5. For the best trial of each approach an E-map is computed, its peaks
 *    are written as Q-peaks to a .res file (P1, origin arbitrary), and the
 *    two solutions are compared by their phase correlation after the best
 *    origin shift and enantiomorph.
 *
 * Working in P1 leaves the origin free, so no origin or enantiomorph
 * fixing is needed, and the superposition image is a valid P1 model.
 */

#define DIRECT_APPROACH_PATTERSON 0       /* both superposition images */
#define DIRECT_APPROACH_RANDOM 1
#define DIRECT_APPROACH_PATTERSON_IMAGE 2 /* one image (inversion resolved) */
#define DIRECT_APPROACHES 3
#define DIRECT_MAX_PEAKS 300
#define DM_NONE ((size_t)-1)
/* how a starting set is turned into a full phase set */
#define PHASING_TANGENT 0    /* direct methods: tangent formula */
#define PHASING_DUAL_SPACE 1 /* intrinsic phasing: dual-space recycling */
#define PHASING_CHARGE_FLIPPING 2 /* charge flipping (charge_flipping.c) */

typedef struct {
    double e_min;             /* strong reflections: |E| > e_min (1.5) */
    double start_fraction;    /* starting-set fraction (0.2) */
    size_t random_trials;     /* random-start trials (50) */
    size_t patterson_starts;  /* superposition vectors tried (3) */
    size_t max_pairs;         /* strongest Sigma-2 pairs per reflection */
    size_t refinement_cycles; /* tangent refinement cycles (10) */
    uint64_t seed;            /* random seed (1) */
    int verbose;              /* print every trial */
    const char *patterson_res_path; /* NULL: <hkl>_direct_patterson.res */
    const char *random_res_path;    /* NULL: <hkl>_direct_random.res */
    const char *image_res_path; /* NULL: <hkl>_direct_patterson_image.res */
    const char *symmetry_res_path; /* best solution in the space group;
                                      NULL: <hkl>_solved.res */
    size_t density_cycles; /* extra density-modification cycles in the
                              symmetry recovery (10; 0: a single pass) */
    double similarity;     /* atom identification: integrals are similar
                              within this fraction (0.20) */
    /* amplitudes A = E^q |F|^(1-q), scaled to an rms of 1:            */
    double e_exponent;     /* q for the tangent formula, G0, the flipped
                              amplitudes, E-maps and phase comparisons
                              (1, i.e. E, for direct methods; 0.5 for
                              intrinsic phasing and charge flipping) */
    double assign_exponent; /* q for the symmetry recovery, density
                               modification and the integrals that set the
                               atom types (0.5) */
    const char *steps_dir;  /* educational mode: every step (maps, peaks,
                               atoms) recorded here (NULL: off) */
    int method;             /* PHASING_TANGENT (direct methods),
                               PHASING_DUAL_SPACE (intrinsic phasing) or
                               PHASING_CHARGE_FLIPPING */
    size_t threads;         /* random-start trials run on this many threads
                               (4); the result does not depend on it */
    DualSpaceOptions dual_space; /* intrinsic phasing: the recycling (its
                                    atoms_in_cell, seed, steps are set per
                                    trial) */
    ChargeFlippingOptions charge_flipping; /* charge flipping: the CFA on
                                    every P1 reflection (seed, steps set per
                                    trial) */
    /* direct methods: free lunch on the best tangent-formula solution
       before symmetry recovery and density modification -
       free_lunch_cycles cycles of dual-space recycling with m = 1 (G0 with
       the model phases), the peak mask every cycle (no random deletion, no
       early stop) and the extension of dual_space (free_lunch_d,
       free_lunch_factor, free_lunch_weight).  Off by default. */
    int direct_free_lunch;
    size_t free_lunch_cycles;    /* 10 */
    /* after atom identification: rounds of least-squares refinement (x y z
       Uiso) each followed by the Uiso check of the elements (refinement.c);
       0: no refinement (4) */
    size_t refine_rounds;
    /* 0 (default): gradient refinement (blocks per atom); 1: full matrix */
    int refine_full_matrix;
    /* least-squares cycles per refinement round; 0: the default of the
       mode, DM_REFINE_CYCLES_GRADIENT or DM_REFINE_CYCLES_FULL */
    size_t refine_cycles;
} DirectMethodsOptions;

#define DM_REFINE_CYCLES_GRADIENT 12 /* cheap cycles that move less */
#define DM_REFINE_CYCLES_FULL 6

typedef struct {
    size_t trials;           /* 0 if the approach could not be run */
    size_t best_trial;       /* 1-based */
    double r_alpha;          /* of the best trial */
    double abs_fom;          /* sum alpha / sum alpha_est */
    size_t phased;           /* independent reflections phased */
    double seconds;
    double shift[3];         /* Patterson: superposition vector used */
    double inversion_correlation; /* single image: centrosymmetry of the
                                     superposition map about v/2 */
    size_t model_peaks;      /* Patterson: peaks in the starting model */
    double *trial_r_alpha;   /* R_alpha of every trial */
    double *phases;          /* per strong reflection (radians) */
    unsigned char *known;    /* per strong reflection */
    PattersonPeak *peaks;    /* E-map peaks, highest first */
    size_t peak_count;
    double cc;               /* intrinsic phasing: CC(G0, Gc) of the best
                                trial */
    double score;            /* the best trial is the lowest: R_alpha
                                (tangent formula) or -CC (dual space) */
    /* intrinsic phasing: start of the best trial, to replay it for the
       educational record (per independent reflection) */
    double *start_phi;
    unsigned char *start_known;
    uint64_t dual_space_seed;
    size_t stopped;          /* intrinsic phasing: trials stopped early */
    size_t free_lunch_count; /* intrinsic phasing: free-lunch reflections */
    double free_lunch_d;     /* ... and their limit, A (0: none) */
    double r_cf;             /* charge flipping: R of the best trial */
    size_t converged;        /* charge flipping: trials that converged */
    size_t converged_cycle;  /* ... the best trial's convergence (0: none) */
    size_t cycles_run;       /* ... the best trial's cycles */
} DirectMethodsApproach;

typedef struct {
    size_t strong_count;      /* strong P1 reflections, Friedel mates incl. */
    size_t independent_count; /* one per Friedel pair */
    size_t start_count;       /* starting set */
    size_t pair_count;        /* Sigma-2 pairs kept */
    double atom_count;        /* N atoms in the cell used for kappa */
    int *hkl;                 /* 3 * strong_count */
    double *e;                /* amplitudes used: E^q |F|^(1-q), q =
                                 e_exponent (|E| for q = 1) */
    DirectMethodsApproach approach[DIRECT_APPROACHES];
    int method;               /* PHASING_TANGENT, PHASING_DUAL_SPACE or
                                 PHASING_CHARGE_FLIPPING */
    /* charge flipping: every independent P1 reflection is flipped */
    size_t cf_count;          /* reflections (one per Friedel pair) */
    size_t cf_grid[3];
    int cf_algorithm;         /* CF_ALGORITHM_* */
    int cf_delta_mode;        /* CF_DELTA_* */
    double cf_k_delta;
    double cf_flip_fraction;
    size_t cf_free_lunch_count; /* 0: no free lunch */
    double cf_free_lunch_d;     /* A */
    size_t cf_free_lunch_grid[3];
    int cf_free_lunch_requested;
    /* direct methods with the free lunch (DirectMethodsOptions) */
    int free_lunch_applied;
    size_t free_lunch_count;  /* extended reflections */
    double free_lunch_d;      /* A */
    double free_lunch_cc;     /* CC(G0, Gc) after the free-lunch cycles */
    double free_lunch_change; /* mean |phase change| of the strong
                                 reflections, degrees (G0-weighted) */
    int best;                 /* DIRECT_APPROACH_* with the lowest score
                                 (R_alpha, or -CC for intrinsic phasing) */
    /* phase correlation (0..1) between the best solutions of each pair of
       approaches: [0] Patterson vs random, [1] single image vs random,
       [2] Patterson vs single image; -1 if a member did not run */
    double agreement[3];
    int agreement_enantiomorph[3];
    double agreement_shift[3][3];
    double e_exponent;        /* q of the amplitudes, tangent formula */
    double assign_exponent;   /* q of the amplitudes, atom assignment */
    /* the best solution placed in the space group (symmetry_recovery.c) */
    int symmetry_recovered;
    SymmetryRecoveryResult symmetry;
    /* atom types of the asymmetric-unit peaks (atom_assignment.c) */
    int atoms_assigned;
    AtomAssignmentResult atoms;
    /* least-squares refinement and the Uiso check (refinement.c) */
    int refined;
    RefinementResult refinement;
} DirectMethodsResult;

void direct_methods_options_init(DirectMethodsOptions *options)
{
    if (options == NULL)
        return;
    memset(options, 0, sizeof(*options));
    options->e_min = 1.5;
    options->start_fraction = 0.2;
    options->random_trials = 50;
    options->patterson_starts = 3;
    options->max_pairs = 100;
    options->refinement_cycles = 10;
    options->seed = 1;
    options->density_cycles = 10; /* weak reflections phased, see
                                     symmetry_recover */
    options->similarity = 0.20;
    options->e_exponent = 1.0;      /* direct methods on E; intrinsic
                                       phasing and charge flipping set 0.5 */
    options->assign_exponent = 0.5; /* E^0.5 F^0.5 for the atom types */
    options->method = PHASING_TANGENT;
    options->threads = 4;
    options->direct_free_lunch = 0;
    options->free_lunch_cycles = 10;
    options->refine_rounds = 4;
    dual_space_options_init(&options->dual_space);
    charge_flipping_options_init(&options->charge_flipping);
    parameters_apply(&PARAMS_DIRECT, options);
}

static void params_init_direct(void *o)
{
    direct_methods_options_init((DirectMethodsOptions *)o);
}

static const ParamField DIRECT_FIELDS[] = {
    {"max_pairs", PARAM_SIZE, offsetof(DirectMethodsOptions, max_pairs), 1,
     100000, "strongest Sigma-2 pairs kept per reflection"},
    {"refinement_cycles", PARAM_SIZE,
     offsetof(DirectMethodsOptions, refinement_cycles), 0, 1000,
     "tangent-formula refinement cycles per trial"},
};

const ParamTable PARAMS_DIRECT = {
    "direct", "Direct methods (internal)", DIRECT_FIELDS,
    sizeof(DIRECT_FIELDS) / sizeof(DIRECT_FIELDS[0]),
    sizeof(DirectMethodsOptions), params_init_direct};

void direct_methods_result_free(DirectMethodsResult *result)
{
    int a;

    if (result == NULL)
        return;
    free(result->hkl);
    free(result->e);
    symmetry_recovery_result_free(&result->symmetry);
    atom_assignment_result_free(&result->atoms);
    refinement_result_free(&result->refinement);
    for (a = 0; a < DIRECT_APPROACHES; ++a) {
        free(result->approach[a].trial_r_alpha);
        free(result->approach[a].phases);
        free(result->approach[a].known);
        free(result->approach[a].peaks);
        free(result->approach[a].start_phi);
        free(result->approach[a].start_known);
    }
    memset(result, 0, sizeof(*result));
}

/* Shortest distance (A) between two fractional points, or the largest
   fractional difference when there is no cell. */
double fractional_distance(const UnitCell *cell, const double a[3],
                                  const double b[3])
{
    double d[3];
    int i;

    for (i = 0; i < 3; ++i)
        d[i] = a[i] - b[i] - floor(a[i] - b[i] + 0.5);
    if (!cell->has_cell) {
        double m = fabs(d[0]);
        if (fabs(d[1]) > m)
            m = fabs(d[1]);
        if (fabs(d[2]) > m)
            m = fabs(d[2]);
        return m;
    }
    return vector_length(cell, d[0], d[1], d[2]);
}

/*
 * sum of P(c - s) over the chosen positions s that discriminate between the
 * images: the always-kept origin, v and v/2 positions are skipped, because
 * every superposition peak c has a large P(c) and P(c - v) by construction.
 */
static double image_consistency(const PattersonMap *patterson,
                                const double *positions,
                                const unsigned char *chosen,
                                const unsigned char *fixed, size_t count,
                                const double c[3], size_t skip_a,
                                size_t skip_b)
{
    double score = 0.0;
    size_t s;

    for (s = 0; s < count; ++s) {
        if (!chosen[s] || fixed[s] || s == skip_a || s == skip_b)
            continue;
        score += map_interpolate(patterson, c[0] - positions[3 * s],
                                 c[1] - positions[3 * s + 1],
                                 c[2] - positions[3 * s + 2]);
    }
    return score;
}

/*
 * Resolves the two images of a minimum-function superposition.  With
 * v = x1 - x2 the map holds image A = {x_j - x2} and B = {x1 - x_j} = v - A,
 * related by inversion through v/2.  The function
 *   1. measures that inversion symmetry: the correlation of M(u) with
 *      M(v - u) over the map (`inversion_correlation`, may be NULL);
 *   2. pairs every peak p with the peak at v - p (within 0.6 A; a missing
 *      partner is placed at v - p with the same height); the origin and v
 *      (atoms 2 and 1, in both images) and peaks on v/2 are always kept;
 *   3. keeps one member of each pair, strongest pairs first: within one
 *      image every difference of two positions is an interatomic vector, so
 *      the member with the larger sum of P(c - s) over the positions already
 *      kept (origin, v and v/2 excluded, see image_consistency) is chosen;
 *      the first pair decides which image is followed.  The other member is
 *      kept too when it scores at least 85 % as well (the images coincide,
 *      e.g. a centrosymmetric structure superposed on an inversion-related
 *      vector).  The choice is then revised until it is stable.
 * `*peaks` is allocated (free() it) and holds the kept peaks.
 */
SolutionStatus superposition_select_image(const PattersonMap *patterson,
                                          const SuperpositionResult *sr,
                                          PattersonPeak **peaks,
                                          size_t *count,
                                          double *inversion_correlation)
{
    const double tolerance = 0.6;
    const UnitCell *cell;
    size_t n;
    size_t slots;
    size_t i;
    size_t j;
    size_t pair_count = 0;
    double *positions = NULL;   /* 3 per slot: peaks then virtual partners */
    double *heights = NULL;
    size_t *partner = NULL;     /* slot of the inverse-related member */
    unsigned char *fixed = NULL;
    unsigned char *chosen = NULL;
    unsigned char *best_chosen = NULL;
    double *order = NULL;
    int pass;

    if (patterson == NULL || sr == NULL || peaks == NULL || count == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    *peaks = NULL;
    *count = 0;
    cell = &sr->map.cell;
    n = sr->peak_count;

    if (inversion_correlation != NULL) {
        size_t total = sr->map.grid[0] * sr->map.grid[1] * sr->map.grid[2];
        double mean = 0.0;
        double sxy = 0.0;
        double sxx = 0.0;
        double syy = 0.0;
        size_t iu;
        size_t iv;
        size_t iw;

        for (i = 0; i < total; ++i)
            mean += sr->map.values[i];
        mean /= (double)total;
        for (iw = 0; iw < sr->map.grid[2]; ++iw)
            for (iv = 0; iv < sr->map.grid[1]; ++iv)
                for (iu = 0; iu < sr->map.grid[0]; ++iu) {
                    double x = sr->map.values[iu + sr->map.grid[0] *
                                              (iv + sr->map.grid[1] * iw)] -
                               mean;
                    double y = map_interpolate(
                                   &sr->map,
                                   sr->shift[0] - (double)iu / sr->map.grid[0],
                                   sr->shift[1] - (double)iv / sr->map.grid[1],
                                   sr->shift[2] -
                                       (double)iw / sr->map.grid[2]) -
                               mean;
                    sxy += x * y;
                    sxx += x * x;
                    syy += y * y;
                }
        *inversion_correlation =
            sxx > 0.0 && syy > 0.0 ? sxy / sqrt(sxx * syy) : 0.0;
    }
    if (n == 0)
        return SOLUTION_STATUS_OK;

    slots = 2 * n;
    positions = (double *)malloc(3 * slots * sizeof(double));
    heights = (double *)malloc(slots * sizeof(double));
    partner = (size_t *)malloc(slots * sizeof(size_t));
    fixed = (unsigned char *)calloc(slots, 1);
    chosen = (unsigned char *)calloc(slots, 1);
    best_chosen = (unsigned char *)calloc(slots, 1);
    order = (double *)malloc(2 * n * sizeof(double));
    if (positions == NULL || heights == NULL || partner == NULL ||
        fixed == NULL || chosen == NULL || best_chosen == NULL ||
        order == NULL)
        goto out_of_memory;
    for (i = 0; i < slots; ++i)
        partner[i] = DM_NONE;
    for (i = 0; i < n; ++i) {
        positions[3 * i] = sr->peaks[i].u;
        positions[3 * i + 1] = sr->peaks[i].v;
        positions[3 * i + 2] = sr->peaks[i].w;
        heights[i] = sr->peaks[i].relative;
    }

    /* pair each peak with the one nearest to v - p */
    for (i = 0; i < n; ++i) {
        double inverse[3];
        size_t best = DM_NONE;
        double best_distance = tolerance;

        if (partner[i] != DM_NONE)
            continue;
        for (j = 0; j < 3; ++j)
            inverse[j] = sr->shift[j] - positions[3 * i + j];
        if (fractional_distance(cell, &positions[3 * i], inverse) <
            tolerance) {
            fixed[i] = 1; /* on the inversion centre v/2 */
            partner[i] = i;
            continue;
        }
        for (j = 0; j < n; ++j) {
            double distance;

            if (j == i || partner[j] != DM_NONE)
                continue;
            distance = fractional_distance(cell, &positions[3 * j], inverse);
            if (distance < best_distance) {
                best_distance = distance;
                best = j;
            }
        }
        if (best == DM_NONE) {
            best = n + i; /* virtual partner at v - p */
            memcpy(&positions[3 * best], inverse, sizeof(inverse));
            heights[best] = heights[i];
        }
        partner[i] = best;
        partner[best] = i;
    }

    /* the origin (atom 2) and v (atom 1) belong to both images */
    {
        static const double origin[3] = {0.0, 0.0, 0.0};
        for (i = 0; i < n; ++i)
            if (fractional_distance(cell, &positions[3 * i], origin) <
                    tolerance ||
                fractional_distance(cell, &positions[3 * i], sr->shift) <
                    tolerance) {
                fixed[i] = 1;
                if (partner[i] != DM_NONE && partner[i] < n)
                    fixed[partner[i]] = 1;
            }
    }
    /* pairs, strongest first */
    for (i = 0; i < n; ++i) {
        size_t p = partner[i];
        double height;

        if (fixed[i] || p == DM_NONE || (p < n && p < i))
            continue; /* each pair once, from its lower real peak */
        height = heights[i] > heights[p] ? heights[i] : heights[p];
        order[2 * pair_count] = height;
        order[2 * pair_count + 1] = (double)i;
        ++pair_count;
    }
    qsort(order, pair_count, 2 * sizeof(double), compare_peak_candidates);

    /* seeded selection: each member of the strongest pairs in turn decides
       the image; the most self-consistent result (mean P(s - t) over the
       kept positions) is used */
    for (i = 0; i < slots; ++i)
        best_chosen[i] = fixed[i];
    {
        size_t seeds = pair_count < 5 ? pair_count : 5;
        size_t seed;
        double best_score = -HUGE_VAL;

        for (seed = 0; seed < 2 * seeds; ++seed) {
            size_t seed_pair = seed / 2;
            size_t sa = (size_t)order[2 * seed_pair + 1];
            size_t first = seed % 2 == 0 ? sa : partner[sa];
            double total = 0.0;
            size_t kept = 0;
            double mean;

            for (i = 0; i < slots; ++i)
                chosen[i] = fixed[i];
            chosen[first] = 1;
            for (pass = 0; pass < 6; ++pass) {
                int changed = 0;

                for (i = 0; i < pair_count; ++i) {
                    size_t a = (size_t)order[2 * i + 1];
                    size_t b = partner[a];
                    double score_a;
                    double score_b;
                    unsigned char keep_a;
                    unsigned char keep_b;

                    if (pass == 0 && i == seed_pair)
                        continue;
                    score_a = image_consistency(patterson, positions, chosen,
                                                fixed, slots,
                                                &positions[3 * a], a, b);
                    score_b = image_consistency(patterson, positions, chosen,
                                                fixed, slots,
                                                &positions[3 * b], a, b);
                    if (score_a >= score_b) {
                        keep_a = 1;
                        keep_b = score_b > 0.0 && score_b >= 0.85 * score_a;
                    } else {
                        keep_b = 1;
                        keep_a = score_a > 0.0 && score_a >= 0.85 * score_b;
                    }
                    if (keep_a != chosen[a] || keep_b != chosen[b]) {
                        if (pass != 0)
                            changed = 1;
                        chosen[a] = keep_a;
                        chosen[b] = keep_b;
                    }
                }
                if (pass != 0 && !changed)
                    break;
            }
            for (i = 0; i < slots; ++i) {
                if (!chosen[i] || fixed[i])
                    continue;
                total += image_consistency(patterson, positions, chosen, fixed,
                                           slots, &positions[3 * i], i, i);
                ++kept;
            }
            mean = kept > 1 ? total / ((double)kept * (double)(kept - 1))
                            : 0.0;
            if (mean > best_score) {
                best_score = mean;
                memcpy(best_chosen, chosen, slots);
            }
        }
    }
    memcpy(chosen, best_chosen, slots);

    {
        size_t kept = 0;
        for (i = 0; i < slots; ++i)
            kept += chosen[i] != 0;
        *peaks = (PattersonPeak *)malloc((kept != 0 ? kept : 1) *
                                         sizeof(PattersonPeak));
        if (*peaks == NULL)
            goto out_of_memory;
        for (i = 0; i < slots; ++i) {
            PattersonPeak *peak;

            if (!chosen[i])
                continue;
            peak = &(*peaks)[(*count)++];
            memset(peak, 0, sizeof(*peak));
            peak->u = positions[3 * i] - floor(positions[3 * i]);
            peak->v = positions[3 * i + 1] - floor(positions[3 * i + 1]);
            peak->w = positions[3 * i + 2] - floor(positions[3 * i + 2]);
            peak->relative = heights[i];
            peak->height = i < n ? sr->peaks[i].height : 0.0;
            peak->length = cell->has_cell
                               ? vector_length(cell,
                                               peak->u - floor(peak->u + 0.5),
                                               peak->v - floor(peak->v + 0.5),
                                               peak->w - floor(peak->w + 0.5))
                               : 0.0;
        }
    }
    free(positions);
    free(heights);
    free(partner);
    free(fixed);
    free(chosen);
    free(best_chosen);
    free(order);
    return SOLUTION_STATUS_OK;

out_of_memory:
    free(positions);
    free(heights);
    free(partner);
    free(fixed);
    free(chosen);
    free(best_chosen);
    free(order);
    *count = 0;
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}

static uint64_t dm_rng_next(uint64_t *state)
{
    uint64_t x = *state;

    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *state = x;
    return x * 2685821657736338717ULL;
}

static double dm_random_unit(uint64_t *state)
{
    return (double)(dm_rng_next(state) >> 11) * (1.0 / 9007199254740992.0);
}

/* I1(x)/I0(x) for x >= 0 (Abramowitz & Stegun 9.8.1-9.8.4). */
static double bessel_i1_over_i0(double x)
{
    if (x < 3.75) {
        double t = (x / 3.75) * (x / 3.75);
        double i0 = 1.0 + t * (3.5156229 + t * (3.0899424 + t * (1.2067492 +
                    t * (0.2659732 + t * (0.0360768 + t * 0.0045813)))));
        double i1 = x * (0.5 + t * (0.87890594 + t * (0.51498869 +
                    t * (0.15084934 + t * (0.02658733 + t * (0.00301532 +
                    t * 0.00032411))))));
        return i1 / i0;
    } else {
        double t = 3.75 / x;
        double p0 = 0.39894228 + t * (0.01328592 + t * (0.00225319 +
                    t * (-0.00157565 + t * (0.00916281 + t * (-0.02057706 +
                    t * (0.02635537 + t * (-0.01647633 + t * 0.00392377)))))));
        double p1 = 0.39894228 + t * (-0.03988024 + t * (-0.00362018 +
                    t * (0.00163801 + t * (-0.01031555 + t * (0.02282967 +
                    t * (-0.02895312 + t * (0.01787654 + t * -0.00420059)))))));
        return p1 / p0;
    }
}

/* Open-addressing index from (h,k,l) to a position, |h|,|k|,|l| <= 511. */
int hkl_pack(int h, int k, int l, uint32_t *key)
{
    if (h < -511 || h > 511 || k < -511 || k > 511 || l < -511 || l > 511)
        return 0;
    *key = (((uint32_t)(h + 512) << 20) | ((uint32_t)(k + 512) << 10) |
            (uint32_t)(l + 512)) + 1u;
    return 1;
}

int hkl_index_init(HklIndex *index, size_t count)
{
    index->size = 16;
    while (index->size < 2 * count)
        index->size *= 2;
    index->keys = (uint32_t *)calloc(index->size, sizeof(*index->keys));
    index->values = (size_t *)malloc(index->size * sizeof(*index->values));
    return index->keys != NULL && index->values != NULL;
}

void hkl_index_free(HklIndex *index)
{
    free(index->keys);
    free(index->values);
    memset(index, 0, sizeof(*index));
}

void hkl_index_put(HklIndex *index, uint32_t key, size_t value)
{
    size_t slot = (size_t)(key * 2654435761u) & (index->size - 1);

    while (index->keys[slot] != 0 && index->keys[slot] != key)
        slot = (slot + 1) & (index->size - 1);
    index->keys[slot] = key;
    index->values[slot] = value;
}

int hkl_index_get(const HklIndex *index, int h, int k, int l,
                         size_t *value)
{
    uint32_t key;
    size_t slot;

    if (!hkl_pack(h, k, l, &key))
        return 0;
    slot = (size_t)(key * 2654435761u) & (index->size - 1);
    while (index->keys[slot] != 0) {
        if (index->keys[slot] == key) {
            *value = index->values[slot];
            return 1;
        }
        slot = (slot + 1) & (index->size - 1);
    }
    return 0;
}

typedef struct {
    size_t n;            /* strong reflections (Friedel mates included) */
    int *hkl;            /* 3 n */
    double *e;           /* E^q |F|^(1-q), q = e_exponent (|E| if q = 1) */
    size_t *indep_of;    /* strong -> independent (DM_NONE: no mate) */
    int *sign;           /* +1 same phase, -1 Friedel mate */
    size_t n_indep;
    size_t *indep;       /* independent -> strong */
    size_t *pair_start;  /* n_indep + 1 */
    size_t *pair_k;      /* strong indices */
    size_t *pair_m;
    double *pair_kappa;
    size_t pair_count;
    double *alpha_est;   /* per independent */
    size_t *start;       /* starting set (independent indices) */
    size_t n_start;
    double atom_count;
    double d_min;
    /* every P1 reflection (strong and weak), for density modification */
    size_t all_n;
    int *all_hkl;        /* 3 all_n */
    double *all_e;       /* E^q |F|^(1-q), q = assign_exponent (0 for
                            systematic absences) */
    size_t *all_of;      /* strong -> position in the full set */
    double *all_g;       /* E^q |F|^(1-q), q = e_exponent, per reflection
                            of the full set (0 for systematic absences) */
    /* intrinsic phasing: per independent reflection */
    int *ind_hkl;        /* 3 n_indep */
    double *ind_g0;      /* G0 = E^q |F|^(1-q), q = e_exponent */
    size_t grid[3];      /* map grid of the recycling */
    /* charge flipping: one reflection of each Friedel pair of the full set
       (weak ones included), amplitudes all_g */
    size_t cf_n;
    int *cf_hkl;         /* 3 cf_n */
    double *cf_amp;      /* cf_n */
    size_t *cf_of_indep; /* independent strong -> cf (same sign) */
    size_t *cf_of_all;   /* full set -> cf (DM_NONE: absent) */
    signed char *cf_sign_all; /* +1 the same reflection, -1 its mate */
    size_t cf_grid[3];
} DmWork;

typedef struct {
    double *phi;          /* per independent */
    unsigned char *known;
    double *weight;
    double *cand;         /* 2 n_indep: (alpha, index) */
    double *cand_phase;   /* n_indep */
    /* cos and sin of phi, per independent reflection (dm_phase_cache) */
    double *cos_phi;
    double *sin_phi;
    /* intrinsic phasing, early stop (kept over all trials of a solution) */
    size_t trials_run;    /* dual-space trials so far */
    double stop_best;     /* their best CC at the stop cycle */
} DmTrialState;

/* the first trials (with the default starts: the 6 Patterson ones) always
   run to the end, to set the reference for the early stop */
#define DM_STOP_WARMUP 6

static void dm_work_free(DmWork *w)
{
    free(w->hkl);
    free(w->e);
    free(w->indep_of);
    free(w->sign);
    free(w->indep);
    free(w->pair_start);
    free(w->pair_k);
    free(w->pair_m);
    free(w->pair_kappa);
    free(w->alpha_est);
    free(w->start);
    free(w->all_hkl);
    free(w->all_e);
    free(w->all_of);
    free(w->all_g);
    free(w->ind_hkl);
    free(w->ind_g0);
    free(w->cf_hkl);
    free(w->cf_amp);
    free(w->cf_of_indep);
    free(w->cf_of_all);
    free(w->cf_sign_all);
    memset(w, 0, sizeof(*w));
}

static void dm_state_free(DmTrialState *t)
{
    free(t->phi);
    free(t->known);
    free(t->weight);
    free(t->cand);
    free(t->cand_phase);
    free(t->cos_phi);
    free(t->sin_phi);
    memset(t, 0, sizeof(*t));
}

static int dm_state_init(DmTrialState *t, size_t n_indep)
{
    memset(t, 0, sizeof(*t));
    t->phi = (double *)calloc(n_indep, sizeof(*t->phi));
    t->known = (unsigned char *)calloc(n_indep, 1);
    t->weight = (double *)calloc(n_indep, sizeof(*t->weight));
    t->cand = (double *)malloc(2 * n_indep * sizeof(*t->cand));
    t->cand_phase = (double *)malloc(n_indep * sizeof(*t->cand_phase));
    t->cos_phi = (double *)malloc((n_indep + 1) * sizeof(double));
    t->sin_phi = (double *)malloc((n_indep + 1) * sizeof(double));
    if (t->phi == NULL || t->known == NULL || t->weight == NULL ||
        t->cand == NULL || t->cand_phase == NULL || t->cos_phi == NULL ||
        t->sin_phi == NULL) {
        dm_state_free(t);
        return 0;
    }
    return 1;
}

static void dm_state_reset(DmTrialState *t, size_t n_indep)
{
    memset(t->phi, 0, n_indep * sizeof(*t->phi));
    memset(t->known, 0, n_indep);
    memset(t->weight, 0, n_indep * sizeof(*t->weight));
}

/* Atoms in the cell: the non-H UNIT total, otherwise V / 18 A^3. */
static double dm_atom_count(const StructureData *structure, double volume)
{
    double count = 0.0;
    size_t i;

    if (structure->sfac_count != 0 && structure->has_unit) {
        for (i = 0; i < structure->sfac_count; ++i) {
            const char *symbol = element_symbol_canonical(structure->sfac[i]);
            if (symbol != NULL && strcmp(symbol, "H") != 0)
                count += structure->unit[i];
        }
    }
    if (!(count >= 1.0))
        count = volume / 18.0;
    return count >= 1.0 ? count : 1.0;
}

/*
 * Expands the data to P1, normalizes it and builds the strong-reflection
 * set, the Sigma-2 pairs, alpha_est and the starting set.
 */
/*
 * Amplitude A = E^q |F|^(1-q) of a reflection, with |F| = sqrt(I) (0 for
 * I <= 0): q = 1 gives E, q = 0 gives |F|.
 */
static double mixed_amplitude(double e, double intensity, double q)
{
    double f = intensity > 0.0 ? sqrt(intensity) : 0.0;

    if (q >= 1.0)
        return e;
    if (q <= 0.0)
        return f;
    if (e <= 0.0 || f <= 0.0)
        return 0.0;
    return pow(e, q) * pow(f, 1.0 - q);
}

static SolutionStatus dm_prepare(const CrystalData *data,
                                 const DirectMethodsOptions *options,
                                 HklData *expanded, DmWork *w, char *message,
                                 size_t message_capacity)
{
    HklMergeOptions merge_options;
    NormalizationOptions norm_options;
    NormalizedData normalized;
    CrystalData p1;
    HklIndex index;
    double g_star[3][3];
    double volume;
    double *cand = NULL;
    double *order = NULL;
    double scale_direct;
    double scale_assign;
    size_t i;
    size_t j;
    size_t capacity;
    SolutionStatus status;
    char text[256];

    memset(w, 0, sizeof(*w));
    memset(expanded, 0, sizeof(*expanded));
    memset(&index, 0, sizeof(index));
    if (!data->structure.cell.has_cell ||
        !reciprocal_metric(&data->structure.cell, g_star, &volume)) {
        set_message(message, message_capacity,
                    "Direct methods need a valid unit cell.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }

    hkl_merge_options_init(&merge_options);
    status = hkl_merge_expand_p1(data, &merge_options, expanded, NULL,
                                 message, message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;
    p1 = *data;
    p1.hkl = *expanded;
    normalization_options_init(&norm_options);
    status = normalize_structure_factors(&p1, &norm_options, &normalized,
                                         message, message_capacity);
    if (status != SOLUTION_STATUS_OK) {
        hkl_data_free(expanded);
        return status;
    }

    /* strong reflections */
    for (i = 0; i < normalized.count; ++i)
        if (!normalized.reflections[i].absent &&
            normalized.reflections[i].e > options->e_min)
            ++w->n;
    if (w->n < 10) {
        snprintf(text, sizeof(text),
                 "Only %lu reflections with |E| > %.2f; at least 10 are "
                 "needed for direct methods.",
                 (unsigned long)w->n, options->e_min);
        set_message(message, message_capacity, text);
        normalized_data_free(&normalized);
        hkl_data_free(expanded);
        return SOLUTION_STATUS_NO_REFLECTIONS;
    }
    w->hkl = (int *)malloc(3 * w->n * sizeof(*w->hkl));
    w->e = (double *)malloc(w->n * sizeof(*w->e));
    w->indep_of = (size_t *)malloc(w->n * sizeof(*w->indep_of));
    w->sign = (int *)malloc(w->n * sizeof(*w->sign));
    w->indep = (size_t *)malloc(w->n * sizeof(*w->indep));
    w->all_n = normalized.count;
    w->all_hkl = (int *)malloc(3 * w->all_n * sizeof(*w->all_hkl));
    w->all_e = (double *)malloc(w->all_n * sizeof(*w->all_e));
    w->all_of = (size_t *)malloc(w->n * sizeof(*w->all_of));
    w->all_g = (double *)malloc(w->all_n * sizeof(*w->all_g));
    if (w->hkl == NULL || w->e == NULL || w->indep_of == NULL ||
        w->sign == NULL || w->indep == NULL || w->all_hkl == NULL ||
        w->all_e == NULL || w->all_of == NULL || w->all_g == NULL ||
        !hkl_index_init(&index, w->n))
        goto out_of_memory;
    /* amplitudes A = E^q |F|^(1-q), each set scaled to an rms of 1 over the
       non-absent reflections (E itself is used unchanged when q = 1) */
    {
        double sum_direct = 0.0;
        double sum_assign = 0.0;
        size_t used = 0;

        for (i = 0; i < normalized.count; ++i) {
            const NormalizedReflection *r = &normalized.reflections[i];
            double a;

            if (r->absent)
                continue;
            a = mixed_amplitude(r->e, r->intensity, options->e_exponent);
            sum_direct += a * a;
            a = mixed_amplitude(r->e, r->intensity, options->assign_exponent);
            sum_assign += a * a;
            ++used;
        }
        scale_direct = options->e_exponent >= 1.0 || !(sum_direct > 0.0)
                           ? 1.0
                           : 1.0 / sqrt(sum_direct / (double)used);
        scale_assign = options->assign_exponent >= 1.0 || !(sum_assign > 0.0)
                           ? 1.0
                           : 1.0 / sqrt(sum_assign / (double)used);
    }
    j = 0;
    for (i = 0; i < normalized.count; ++i) {
        const NormalizedReflection *r = &normalized.reflections[i];
        uint32_t key;
        double s2;

        /* the full set, weak reflections included: amplitudes for the
           density modification and the atom assignment */
        w->all_hkl[3 * i] = r->h;
        w->all_hkl[3 * i + 1] = r->k;
        w->all_hkl[3 * i + 2] = r->l;
        w->all_e[i] = r->absent ? 0.0
                                : scale_assign *
                                      mixed_amplitude(r->e, r->intensity,
                                                      options->assign_exponent);
        w->all_g[i] = r->absent ? 0.0
                                : scale_direct *
                                      mixed_amplitude(r->e, r->intensity,
                                                      options->e_exponent);
        /* strong reflections are chosen by |E| */
        if (r->absent || !(r->e > options->e_min))
            continue;
        w->all_of[j] = i;
        if (!hkl_pack(r->h, r->k, r->l, &key)) {
            set_message(message, message_capacity,
                        "Miller indices beyond +-511 are not supported.");
            normalized_data_free(&normalized);
            hkl_data_free(expanded);
            hkl_index_free(&index);
            dm_work_free(w);
            return SOLUTION_STATUS_INVALID_ARGUMENT;
        }
        w->hkl[3 * j] = r->h;
        w->hkl[3 * j + 1] = r->k;
        w->hkl[3 * j + 2] = r->l;
        /* amplitude for the tangent formula, E-maps and phase comparisons */
        w->e[j] = scale_direct *
                  mixed_amplitude(r->e, r->intensity, options->e_exponent);
        s2 = r->s2;
        if (s2 > 0.0 && (w->d_min == 0.0 || 1.0 / sqrt(s2) < w->d_min))
            w->d_min = 1.0 / sqrt(s2);
        hkl_index_put(&index, key, j);
        ++j;
    }
    normalized_data_free(&normalized);

    /* Friedel pairs: one independent reflection each */
    for (i = 0; i < w->n; ++i) {
        w->indep_of[i] = DM_NONE;
        w->sign[i] = 1;
    }
    for (i = 0; i < w->n; ++i) {
        const int *h = &w->hkl[3 * i];
        int minus[3];
        size_t mate;

        minus[0] = -h[0];
        minus[1] = -h[1];
        minus[2] = -h[2];
        if (compare_hkl(h, minus) <= 0 ||
            !hkl_index_get(&index, minus[0], minus[1], minus[2], &mate))
            continue;
        w->indep[w->n_indep] = i;
        w->indep_of[i] = w->n_indep;
        w->indep_of[mate] = w->n_indep;
        w->sign[mate] = -1;
        ++w->n_indep;
    }
    w->atom_count = dm_atom_count(&data->structure, volume);

    /* Sigma-2 pairs */
    if (options->max_pairs == 0 || w->n_indep == 0) {
        set_message(message, message_capacity,
                    "No independent strong reflections or max_pairs = 0.");
        hkl_index_free(&index);
        hkl_data_free(expanded);
        dm_work_free(w);
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    capacity = w->n_indep * options->max_pairs;
    w->pair_start = (size_t *)malloc((w->n_indep + 1) * sizeof(size_t));
    w->pair_k = (size_t *)malloc(capacity * sizeof(size_t));
    w->pair_m = (size_t *)malloc(capacity * sizeof(size_t));
    w->pair_kappa = (double *)malloc(capacity * sizeof(double));
    w->alpha_est = (double *)calloc(w->n_indep, sizeof(double));
    cand = (double *)malloc(3 * w->n * sizeof(double));
    if (w->pair_start == NULL || w->pair_k == NULL || w->pair_m == NULL ||
        w->pair_kappa == NULL || w->alpha_est == NULL || cand == NULL)
        goto out_of_memory;
    for (i = 0; i < w->n_indep; ++i) {
        size_t a = w->indep[i];
        const int *h = &w->hkl[3 * a];
        size_t n_cand = 0;
        size_t keep;
        size_t c;

        w->pair_start[i] = w->pair_count;
        for (j = 0; j < w->n; ++j) {
            const int *k = &w->hkl[3 * j];
            size_t m;

            if (w->indep_of[j] == DM_NONE || w->indep_of[j] == i)
                continue;
            if (!hkl_index_get(&index, h[0] - k[0], h[1] - k[1],
                               h[2] - k[2], &m))
                continue;
            if (m <= j || w->indep_of[m] == DM_NONE || w->indep_of[m] == i)
                continue; /* each unordered pair once; no self terms */
            cand[3 * n_cand] = 2.0 * w->e[a] * w->e[j] * w->e[m] /
                               sqrt(w->atom_count);
            cand[3 * n_cand + 1] = (double)j;
            cand[3 * n_cand + 2] = (double)m;
            ++n_cand;
        }
        qsort(cand, n_cand, 3 * sizeof(double), compare_peak_candidates);
        keep = n_cand < options->max_pairs ? n_cand : options->max_pairs;
        for (c = 0; c < keep; ++c) {
            double kappa = cand[3 * c];

            w->pair_kappa[w->pair_count] = kappa;
            w->pair_k[w->pair_count] = (size_t)cand[3 * c + 1];
            w->pair_m[w->pair_count] = (size_t)cand[3 * c + 2];
            w->alpha_est[i] += kappa * bessel_i1_over_i0(kappa);
            ++w->pair_count;
        }
    }
    w->pair_start[w->n_indep] = w->pair_count;
    free(cand);
    cand = NULL;
    hkl_index_free(&index);

    /* starting set: the best-connected reflections */
    w->n_start = (size_t)ceil(options->start_fraction * (double)w->n_indep);
    if (w->n_start < 1)
        w->n_start = 1;
    if (w->n_start > w->n_indep)
        w->n_start = w->n_indep;
    w->start = (size_t *)malloc(w->n_start * sizeof(size_t));
    order = (double *)malloc(2 * w->n_indep * sizeof(double));
    if (w->start == NULL || order == NULL)
        goto out_of_memory;
    for (i = 0; i < w->n_indep; ++i) {
        order[2 * i] = w->alpha_est[i];
        order[2 * i + 1] = (double)i;
    }
    qsort(order, w->n_indep, 2 * sizeof(double), compare_peak_candidates);
    for (i = 0; i < w->n_start; ++i)
        w->start[i] = (size_t)order[2 * i + 1];
    free(order);
    return SOLUTION_STATUS_OK;

out_of_memory:
    free(cand);
    free(order);
    hkl_index_free(&index);
    hkl_data_free(expanded);
    dm_work_free(w);
    set_message(message, message_capacity,
                "Out of memory while preparing direct methods.");
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}

/*
 * Sums over the Sigma-2 pairs of h (independent i) with both phases known:
 * (re, im) weighted by w_k w_h-k (for the phase, weighted tangent formula)
 * and the unweighted alpha = |sum kappa exp(i(phi_k + phi_h-k))| (for the
 * reliability and the figures of merit).
 */
/* the cache of cos and sin of the phases that dm_sum reads */
static void dm_phase_cache(const DmWork *w, DmTrialState *t)
{
    size_t i;

    for (i = 0; i < w->n_indep; ++i) {
        t->cos_phi[i] = cos(t->phi[i]);
        t->sin_phi[i] = sin(t->phi[i]);
    }
}

static void dm_set_phase(DmTrialState *t, size_t i, double phi)
{
    t->phi[i] = phi;
    t->cos_phi[i] = cos(phi);
    t->sin_phi[i] = sin(phi);
}

/* The tangent-formula sum of reflection i over its Sigma-2 pairs:
   sum kappa exp(i (s_k phi_k + s_m phi_m)), each term the product of the
   two cached unit vectors (cos phi, s sin phi) - no trigonometry per
   pair.  re/im are weighted, alpha is |unweighted sum|. */
static void dm_sum(const DmWork *w, const DmTrialState *t, size_t i,
                   double *re, double *im, double *alpha)
{
    size_t p;
    double plain_re = 0.0;
    double plain_im = 0.0;

    *re = 0.0;
    *im = 0.0;
    for (p = w->pair_start[i]; p < w->pair_start[i + 1]; ++p) {
        size_t k = w->pair_k[p];
        size_t m = w->pair_m[p];
        size_t ik = w->indep_of[k];
        size_t im_ = w->indep_of[m];
        double ck, sk, cm, sm;
        double c;
        double s;
        double weight;

        if (!t->known[ik] || !t->known[im_])
            continue;
        ck = t->cos_phi[ik];
        sk = w->sign[k] * t->sin_phi[ik];
        cm = t->cos_phi[im_];
        sm = w->sign[m] * t->sin_phi[im_];
        c = w->pair_kappa[p] * (ck * cm - sk * sm);
        s = w->pair_kappa[p] * (ck * sm + sk * cm);
        weight = t->weight[ik] * t->weight[im_];
        plain_re += c;
        plain_im += s;
        *re += weight * c;
        *im += weight * s;
    }
    *alpha = sqrt(plain_re * plain_re + plain_im * plain_im);
}

static double dm_reliability(const DmWork *w, size_t i, double alpha)
{
    if (!(w->alpha_est[i] > 0.0))
        return 1.0;
    return alpha < w->alpha_est[i] ? alpha / w->alpha_est[i] : 1.0;
}

/*
 * From the starting phases in `t`: tangent extension (most reliable first,
 * 10 % of the candidates per cycle), then weighted tangent refinement of
 * all phases, then the figures of merit.
 */
static void dm_figures(const DmWork *w, DmTrialState *t,
                       double *r_alpha, double *abs_fom, size_t *phased);

static void dm_extend_and_refine(const DmWork *w, DmTrialState *t,
                                 size_t cycles, double *r_alpha,
                                 double *abs_fom, size_t *phased)
{
    size_t i;
    size_t c;

    dm_phase_cache(w, t);
    for (;;) {
        size_t n_cand = 0;
        size_t n_accept;

        for (i = 0; i < w->n_indep; ++i) {
            double re;
            double im;
            double alpha;

            if (t->known[i])
                continue;
            dm_sum(w, t, i, &re, &im, &alpha);
            if (!(alpha > 0.0) || (re == 0.0 && im == 0.0))
                continue;
            t->cand[2 * n_cand] = alpha;
            t->cand[2 * n_cand + 1] = (double)i;
            t->cand_phase[i] = atan2(im, re);
            ++n_cand;
        }
        if (n_cand == 0)
            break;
        qsort(t->cand, n_cand, 2 * sizeof(double), compare_peak_candidates);
        n_accept = n_cand / 10;
        if (n_accept < 1)
            n_accept = 1;
        for (c = 0; c < n_accept; ++c) {
            size_t index = (size_t)t->cand[2 * c + 1];

            dm_set_phase(t, index, t->cand_phase[index]);
            t->known[index] = 1;
            t->weight[index] = dm_reliability(w, index, t->cand[2 * c]);
        }
    }

    for (c = 0; c < cycles; ++c) {
        for (i = 0; i < w->n_indep; ++i) {
            double re;
            double im;
            double alpha;

            if (!t->known[i])
                continue;
            dm_sum(w, t, i, &re, &im, &alpha);
            if (!(alpha > 0.0) || (re == 0.0 && im == 0.0))
                continue;
            dm_set_phase(t, i, atan2(im, re));
            t->weight[i] = dm_reliability(w, i, alpha);
        }
    }
    dm_figures(w, t, r_alpha, abs_fom, phased);
}

/* R_alpha, ABSFOM and the number of phased reflections of a phase set. */
static void dm_figures(const DmWork *w, DmTrialState *t,
                       double *r_alpha, double *abs_fom, size_t *phased)
{
    double numerator = 0.0;
    double denominator = 0.0;
    double alpha_sum = 0.0;
    size_t i;

    *phased = 0;
    dm_phase_cache(w, t);
    for (i = 0; i < w->n_indep; ++i) {
        double alpha = 0.0;

        if (t->known[i]) {
            double re;
            double im;

            dm_sum(w, t, i, &re, &im, &alpha);
            alpha_sum += alpha;
            ++*phased;
        }
        numerator += fabs(alpha - w->alpha_est[i]);
        denominator += w->alpha_est[i];
    }
    *r_alpha = denominator > 0.0 ? numerator / denominator : 1.0;
    *abs_fom = denominator > 0.0 ? alpha_sum / denominator : 0.0;
}

/* Grid for maps of the strong reflections: N > 2|h|max, spacing d_min/3. */
static void dm_grid(const DmWork *w, const UnitCell *cell, size_t grid[3])
{
    double lengths[3];
    double spacing = w->d_min / 3.0;
    int max_index[3] = {0, 0, 0};
    size_t i;
    int a;

    lengths[0] = cell->a;
    lengths[1] = cell->b;
    lengths[2] = cell->c;
    for (i = 0; i < w->n; ++i)
        for (a = 0; a < 3; ++a)
            if (abs(w->hkl[3 * i + a]) > max_index[a])
                max_index[a] = abs(w->hkl[3 * i + a]);
    for (a = 0; a < 3; ++a) {
        size_t needed = 2 * (size_t)max_index[a] + 1;
        size_t sampled = spacing > 0.0
                             ? (size_t)ceil(lengths[a] / spacing)
                             : 3 * (size_t)max_index[a];
        grid[a] = next_fft_size(sampled > needed ? sampled : needed);
        if (grid[a] > PATTERSON_MAX_GRID)
            grid[a] = PATTERSON_MAX_GRID;
    }
}

/* Fourier synthesis sum_s c_s exp(-2 pi i h.x) of complex coefficients. */
static int dm_synthesis(const DmWork *w, const double *re, const double *im,
                        const size_t grid[3], PattersonMap *map)
{
    size_t total = grid[0] * grid[1] * grid[2];
    Complex *data = (Complex *)calloc(total, sizeof(*data));
    size_t i;
    double sum = 0.0;
    double sum2 = 0.0;

    if (data == NULL)
        return 0;
    for (i = 0; i < w->n; ++i) {
        size_t index[3];
        int a;

        if (re[i] == 0.0 && im[i] == 0.0)
            continue;
        for (a = 0; a < 3; ++a) {
            long n = (long)grid[a];
            index[a] = (size_t)(((w->hkl[3 * i + a] % n) + n) % n);
        }
        data[index[0] + grid[0] * (index[1] + grid[1] * index[2])].re += re[i];
        data[index[0] + grid[0] * (index[1] + grid[1] * index[2])].im += im[i];
    }
    if (!fft_3d(data, grid, -1)) {
        free(data);
        return 0;
    }
    map->values = (double *)malloc(total * sizeof(*map->values));
    if (map->values == NULL) {
        free(data);
        return 0;
    }
    memcpy(map->grid, grid, sizeof(map->grid));
    map->minimum = map->maximum = data[0].re;
    for (i = 0; i < total; ++i) {
        double value = data[i].re;
        map->values[i] = value;
        if (value < map->minimum)
            map->minimum = value;
        if (value > map->maximum)
            map->maximum = value;
        sum += value;
        sum2 += value * value;
    }
    sum /= (double)total;
    sum2 = sum2 / (double)total - sum * sum;
    map->rms = sum2 > 0.0 ? sqrt(sum2) : 0.0;
    map->origin = map->values[0];
    free(data);
    return 1;
}

/*
 * Correlation of two phase sets over the strong reflections, maximized over
 * origin shifts t and the enantiomorph:
 *   C = max_t sum E^2 cos(phiA - (+-phiB) - 2 pi h.t) / sum E^2.
 */
static double dm_phase_agreement(const DmWork *w, const double *phi_a,
                                 const unsigned char *known_a,
                                 const double *phi_b,
                                 const unsigned char *known_b, double shift[3],
                                 int *enantiomorph)
{
    size_t grid[3];
    double *re = (double *)calloc(w->n, sizeof(double));
    double *im = (double *)calloc(w->n, sizeof(double));
    double best = -1.0;
    int mode;
    int max_index[3] = {0, 0, 0};
    size_t i;
    int a;

    shift[0] = shift[1] = shift[2] = 0.0;
    *enantiomorph = 0;
    if (re == NULL || im == NULL) {
        free(re);
        free(im);
        return 0.0;
    }
    for (i = 0; i < w->n; ++i)
        for (a = 0; a < 3; ++a)
            if (abs(w->hkl[3 * i + a]) > max_index[a])
                max_index[a] = abs(w->hkl[3 * i + a]);
    for (a = 0; a < 3; ++a)
        grid[a] = next_fft_size(3 * (size_t)max_index[a] + 2);
    for (mode = 0; mode < 2; ++mode) {
        PattersonMap map;
        double norm = 0.0;
        size_t total;
        size_t best_index = 0;

        for (i = 0; i < w->n; ++i) {
            double e2 = w->e[i] * w->e[i];
            double delta;

            re[i] = im[i] = 0.0;
            if (!known_a[i] || !known_b[i])
                continue;
            delta = phi_a[i] - (mode == 0 ? phi_b[i] : -phi_b[i]);
            re[i] = e2 * cos(delta);
            im[i] = e2 * sin(delta);
            norm += e2;
        }
        if (!(norm > 0.0))
            break;
        memset(&map, 0, sizeof(map));
        if (!dm_synthesis(w, re, im, grid, &map))
            break;
        total = grid[0] * grid[1] * grid[2];
        for (i = 1; i < total; ++i)
            if (map.values[i] > map.values[best_index])
                best_index = i;
        if (map.values[best_index] / norm > best) {
            best = map.values[best_index] / norm;
            *enantiomorph = mode;
            shift[0] = (double)(best_index % grid[0]) / (double)grid[0];
            shift[1] = (double)((best_index / grid[0]) % grid[1]) /
                       (double)grid[1];
            shift[2] = (double)(best_index / (grid[0] * grid[1])) /
                       (double)grid[2];
        }
        free(map.values);
    }
    free(re);
    free(im);
    return best > 0.0 ? best : 0.0;
}

/* Copies independent phases of a trial into per-strong arrays. */
static void dm_store_phases(const DmWork *w, const DmTrialState *t,
                            double *phases, unsigned char *known)
{
    size_t s;

    for (s = 0; s < w->n; ++s) {
        size_t i = w->indep_of[s];

        known[s] = i != DM_NONE && t->known[i];
        phases[s] = known[s] ? w->sign[s] * t->phi[i] : 0.0;
    }
}

/*
 * Records a finished trial in `approach`, keeping the best (lowest score:
 * R_alpha for the tangent formula, -CC for dual-space recycling).  Returns
 * 1 when this trial is the new best.
 */
static int dm_record_trial(const DmWork *w, const DmTrialState *t,
                           DirectMethodsApproach *approach, size_t trial,
                           double r_alpha, double abs_fom, size_t phased,
                           double cc, double score, const double shift[3])
{
    approach->trial_r_alpha[trial] = r_alpha;
    ++approach->trials;
    if (approach->best_trial == 0 || score < approach->score) {
        approach->best_trial = trial + 1;
        approach->r_alpha = r_alpha;
        approach->abs_fom = abs_fom;
        approach->phased = phased;
        approach->cc = cc;
        approach->score = score;
        if (shift != NULL)
            memcpy(approach->shift, shift, 3 * sizeof(double));
        dm_store_phases(w, t, approach->phases, approach->known);
        return 1;
    }
    return 0;
}

/* "CC 0.1234  " for intrinsic phasing (verbose trial lines), "R 0.2345 CC
   0.9123 (converged at cycle 87)  " for charge flipping, else "".  Called
   from one thread only. */
static const char *dm_cc_text(const DirectMethodsOptions *options, double cc,
                              int stopped, double r_cf,
                              size_t converged_cycle)
{
    static char text[96];

    if (options->method == PHASING_CHARGE_FLIPPING) {
        if (converged_cycle > 0)
            snprintf(text, sizeof(text),
                     "R_CF %.4f  CC %.4f (converged at cycle %lu)  ", r_cf,
                     cc, (unsigned long)converged_cycle);
        else
            snprintf(text, sizeof(text),
                     "R_CF %.4f  CC %.4f (not converged)  ", r_cf, cc);
        return text;
    }
    if (options->method != PHASING_DUAL_SPACE)
        return "";
    if (stopped)
        snprintf(text, sizeof(text), "CC %.4f (stopped at cycle %lu)  ", cc,
                 (unsigned long)options->dual_space.stop_cycle);
    else
        snprintf(text, sizeof(text), "CC %.4f  ", cc);
    return text;
}

/* Seed of the random mask deletions of a dual-space trial. */
static uint64_t dm_dual_space_seed(uint64_t seed, int approach, size_t trial)
{
    return seed * 0x9E3779B97F4A7C15ULL + (trial + 1) * 0xD1B54A32D192ED03ULL +
           (uint64_t)(approach + 1) * 0x632BE59BD9B4E019ULL;
}

/* One trial's outcome, computed (possibly on another thread) before it is
   recorded in trial order. */
typedef struct {
    double *phi;              /* final phases per independent reflection */
    unsigned char *known;     /* (NULL: they stay in the worker's state) */
    double *start_phi;        /* intrinsic phasing: the starting phases */
    unsigned char *start_known;
    double r_alpha;
    double abs_fom;
    size_t phased;
    double cc;
    double stop_cc;           /* CC at the early-stop cycle */
    int stopped;
    size_t free_lunch_count;
    double free_lunch_d;
    uint64_t seed;            /* random mask deletions */
    double r_cf;              /* charge flipping: R of the last cycle */
    size_t converged_cycle;   /* ... cycle of convergence (0: none) */
    size_t cycles_run;
    int failed;
} DmTrialResult;

/*
 * Turns the starting set in `s` (phi/known) into a full phase set - tangent
 * formula or dual-space recycling (options->method) - leaving the phases in
 * `s` (and in res->phi/known when given).  Thread-safe: only `s` and `res`
 * are written.  stop_reference: see DualSpaceOptions (0: no early stop).
 */
static void dm_compute_trial(const DmWork *w, DmTrialState *s,
                             const DirectMethodsOptions *options,
                             const UnitCell *cell, int approach, size_t trial,
                             double stop_reference, DmTrialResult *res)
{
    res->failed = 0;
    res->cc = 0.0;
    res->stop_cc = 0.0;
    res->stopped = 0;
    if (options->method == PHASING_DUAL_SPACE) {
        DualSpaceOptions ds = options->dual_space;
        DualSpaceOutcome outcome;
        char message[200];

        memcpy(res->start_phi, s->phi, w->n_indep * sizeof(double));
        memcpy(res->start_known, s->known, w->n_indep);
        ds.atoms_in_cell = w->atom_count;
        ds.seed = dm_dual_space_seed(options->seed, approach, trial);
        ds.steps = NULL;
        ds.verbose = 0;
        ds.stop_reference = stop_reference;
        res->seed = ds.seed;
        if (dual_space_recycle(cell, w->ind_hkl, w->ind_g0, w->n_indep,
                               w->grid, &ds, s->phi, s->known, &outcome,
                               message, sizeof(message)) !=
            SOLUTION_STATUS_OK) {
            res->failed = 1;
            return;
        }
        res->cc = outcome.cc;
        res->stop_cc = outcome.stop_cc;
        res->stopped = outcome.stopped;
        res->free_lunch_count = outcome.free_lunch_count;
        res->free_lunch_d = outcome.free_lunch_d;
        dm_figures(w, s, &res->r_alpha, &res->abs_fom, &res->phased);
    } else if (options->method == PHASING_CHARGE_FLIPPING) {
        ChargeFlippingOptions co = options->charge_flipping;
        ChargeFlippingOutcome outcome;
        char message[200];
        double *phi = (double *)malloc(w->cf_n * sizeof(double));
        unsigned char *known = (unsigned char *)malloc(w->cf_n);
        size_t i;

        if (phi == NULL || known == NULL) {
            free(phi);
            free(known);
            res->failed = 1;
            return;
        }
        memcpy(res->start_phi, s->phi, w->n_indep * sizeof(double));
        memcpy(res->start_known, s->known, w->n_indep);
        /* the starting set (strong reflections) starts the flipping on
           the full set; the other reflections are phased from cycle 1 */
        memset(known, 0, w->cf_n);
        memset(phi, 0, w->cf_n * sizeof(double));
        for (i = 0; i < w->n_indep; ++i)
            if (s->known[i]) {
                phi[w->cf_of_indep[i]] = s->phi[i];
                known[w->cf_of_indep[i]] = 1;
            }
        co.seed = dm_dual_space_seed(options->seed, approach, trial);
        co.steps = NULL;
        co.verbose = 0;
        res->seed = co.seed;
        if (charge_flipping_run(cell, w->cf_hkl, w->cf_amp, w->cf_n,
                                w->cf_grid, &co, phi, known, &outcome,
                                message, sizeof(message)) !=
            SOLUTION_STATUS_OK) {
            free(phi);
            free(known);
            res->failed = 1;
            return;
        }
        for (i = 0; i < w->n_indep; ++i) {
            s->known[i] = known[w->cf_of_indep[i]];
            s->phi[i] = s->known[i] ? phi[w->cf_of_indep[i]] : 0.0;
            s->weight[i] = s->known[i] ? 1.0 : 0.0;
        }
        free(phi);
        free(known);
        res->cc = outcome.cc;
        res->r_cf = outcome.r;
        res->converged_cycle =
            outcome.converged ? outcome.converged_cycle : 0;
        res->cycles_run = outcome.cycles_run;
        dm_figures(w, s, &res->r_alpha, &res->abs_fom, &res->phased);
    } else {
        dm_extend_and_refine(w, s, options->refinement_cycles, &res->r_alpha,
                             &res->abs_fom, &res->phased);
    }
    if (res->phi != NULL) {
        memcpy(res->phi, s->phi, w->n_indep * sizeof(double));
        memcpy(res->known, s->known, w->n_indep);
    }
}

/* The early-stop reference for the next trial: the best CC at the stop
   cycle of the warm-up trials (0 during the warm-up).  It does not depend
   on the order in which later trials finish, so parallel runs give the
   same result as serial ones. */
static double dm_stop_reference(const DmTrialState *t)
{
    return t->trials_run >= DM_STOP_WARMUP ? t->stop_best : 0.0;
}

/*
 * Records a computed trial (its final phases in t->phi/known) in trial
 * order.  Returns 1 if it became the best of the approach.
 */
static int dm_record_result(const DmWork *w, DmTrialState *t,
                            const DirectMethodsOptions *options,
                            DirectMethodsApproach *a, size_t trial,
                            const DmTrialResult *res, const double shift[3])
{
    int best;

    if (options->method == PHASING_CHARGE_FLIPPING) {
        /* the best trial has the lowest R (AAR: the highest CC, its R does
           not fall at a solution); a converged trial always beats one that
           did not converge */
        double score =
            (options->charge_flipping.algorithm == CF_ALGORITHM_AAR
                 ? 1.0 - res->cc
                 : res->r_cf) +
            (res->converged_cycle > 0 ? 0.0 : 10.0);

        if (res->converged_cycle > 0)
            ++a->converged;
        best = dm_record_trial(w, t, a, trial, res->r_alpha, res->abs_fom,
                               res->phased, res->cc, score, shift);
        if (best) {
            a->r_cf = res->r_cf;
            a->converged_cycle = res->converged_cycle;
            a->cycles_run = res->cycles_run;
            memcpy(a->start_phi, res->start_phi, w->n_indep * sizeof(double));
            memcpy(a->start_known, res->start_known, w->n_indep);
            a->dual_space_seed = res->seed;
        }
        return best;
    }
    if (options->method != PHASING_DUAL_SPACE)
        return dm_record_trial(w, t, a, trial, res->r_alpha, res->abs_fom,
                               res->phased, 0.0, res->r_alpha, shift);
    if (t->trials_run < DM_STOP_WARMUP && res->stop_cc > t->stop_best)
        t->stop_best = res->stop_cc;
    ++t->trials_run;
    if (res->stopped)
        ++a->stopped;
    a->free_lunch_count = res->free_lunch_count;
    a->free_lunch_d = res->free_lunch_d;
    best = dm_record_trial(w, t, a, trial, res->r_alpha, res->abs_fom,
                           res->phased, res->cc, -res->cc, shift);
    if (best) {
        memcpy(a->start_phi, res->start_phi, w->n_indep * sizeof(double));
        memcpy(a->start_known, res->start_known, w->n_indep);
        a->dual_space_seed = res->seed;
    }
    return best;
}

static void dm_model_start(const DmWork *w, DmTrialState *t,
                           const PattersonPeak *peaks, size_t count);

/* A Patterson-start trial, run in parallel with the others. */
typedef struct {
    const PattersonPeak *peaks;   /* the starting model */
    size_t count;
    int approach;                 /* DIRECT_APPROACH_PATTERSON(_IMAGE) */
    size_t trial;                 /* superposition vector, 0-based */
    DmTrialResult res;
    double seconds;
} DmModelTask;

typedef struct {
    const DmWork *w;
    const DirectMethodsOptions *options;
    const UnitCell *cell;
    DmTrialState *states;         /* one per worker */
    DmModelTask *tasks;
    double stop_reference;
} DmModelWave;

static void dm_model_trial_task(void *context, size_t index, size_t worker)
{
    DmModelWave *wave = (DmModelWave *)context;
    DmModelTask *task = &wave->tasks[index];
    DmTrialState *s = &wave->states[worker];
    double start = parallel_wall_time();

    dm_state_reset(s, wave->w->n_indep);
    dm_model_start(wave->w, s, task->peaks, task->count);
    dm_compute_trial(wave->w, s, wave->options, wave->cell, task->approach,
                     task->trial, wave->stop_reference, &task->res);
    task->seconds = parallel_wall_time() - start;
}

/*
 * The Patterson starts: for each of the strongest vectors the superposition
 * (both images) and its single image are made one after the other (their
 * educational steps keep their order), then all their trials run in
 * parallel and are recorded in the serial order.  Returns 0 if out of
 * memory.
 */
static int dm_patterson_trials(const DmWork *w, DmTrialState *t,
                               const DirectMethodsOptions *options,
                               const UnitCell *cell,
                               DirectMethodsResult *result,
                               PattersonMap *patterson, StepWriter *steps)
{
    size_t n = options->patterson_starts;
    SuperpositionResult *sr = (SuperpositionResult *)calloc(n, sizeof(*sr));
    PattersonPeak **image = (PattersonPeak **)calloc(n, sizeof(*image));
    size_t *image_count = (size_t *)calloc(n, sizeof(size_t));
    double *inversion = (double *)calloc(n, sizeof(double));
    DmModelTask *tasks = (DmModelTask *)calloc(2 * n, sizeof(*tasks));
    DmTrialState *states = NULL;
    size_t threads = options->threads > 0 ? options->threads : 1;
    size_t made = 0;
    size_t n_tasks = 0;
    size_t i;
    int ok = sr != NULL && image != NULL && image_count != NULL &&
             inversion != NULL && tasks != NULL;
    char pmessage[256];

    /* 1. the superpositions and single images, in order */
    for (made = 0; ok && made < n; ++made) {
        SuperpositionOptions so;
        size_t trial = made;

        superposition_options_init(&so);
        so.peak_index = trial + 1;
        so.max_peaks = 2 * (size_t)ceil(w->atom_count);
        if (so.max_peaks > DIRECT_MAX_PEAKS)
            so.max_peaks = DIRECT_MAX_PEAKS;
        if (patterson_superposition(patterson, &so, &sr[trial], pmessage,
                                    sizeof(pmessage)) != SOLUTION_STATUS_OK)
            break;
        if (steps != NULL) {
            char name[48];
            char title[96];
            char extra[200];

            snprintf(name, sizeof(name), "superposition_%lu",
                     (unsigned long)(trial + 1));
            snprintf(title, sizeof(title),
                     "Patterson superposition on vector %lu",
                     (unsigned long)(trial + 1));
            snprintf(extra, sizeof(extra),
                     "{\"vector\": [%.6g, %.6g, %.6g], "
                     "\"vector_height\": %.6g}",
                     sr[trial].shift[0], sr[trial].shift[1],
                     sr[trial].shift[2], sr[trial].shift_height);
            step_map(steps, name, title,
                     "The Patterson map and a copy moved by a strong "
                     "vector v = x1 - x2, combined with the minimum "
                     "function: only peaks present in both survive. "
                     "They form an image of the structure seen from "
                     "atom 2, plus its inverse through v/2.",
                     "P1 image (origin at an atom)", &sr[trial].map,
                     sr[trial].peaks, sr[trial].peak_count, extra);
        }
        tasks[n_tasks].peaks = sr[trial].peaks;
        tasks[n_tasks].count = sr[trial].peak_count;
        tasks[n_tasks].approach = DIRECT_APPROACH_PATTERSON;
        tasks[n_tasks].trial = trial;
        ++n_tasks;
        /* one image: inversion symmetry about v/2 resolved */
        if (superposition_select_image(patterson, &sr[trial], &image[trial],
                                       &image_count[trial],
                                       &inversion[trial]) ==
                SOLUTION_STATUS_OK &&
            image_count[trial] != 0) {
            if (steps != NULL) {
                char name[48];
                char title[96];
                char extra[120];

                snprintf(name, sizeof(name), "single_image_%lu",
                         (unsigned long)(trial + 1));
                snprintf(title, sizeof(title),
                         "One image of superposition %lu",
                         (unsigned long)(trial + 1));
                snprintf(extra, sizeof(extra),
                         "{\"inversion_correlation\": %.6g}",
                         inversion[trial]);
                step_peaks(steps, name, title,
                           "The superposition is centrosymmetric "
                           "about v/2. Of each pair of peaks related "
                           "by that inversion one is kept: the one "
                           "whose differences to the peaks already "
                           "kept fall on Patterson peaks.",
                           "P1 image (origin at an atom)", image[trial],
                           image_count[trial], NULL, extra);
            }
            tasks[n_tasks].peaks = image[trial];
            tasks[n_tasks].count = image_count[trial];
            tasks[n_tasks].approach = DIRECT_APPROACH_PATTERSON_IMAGE;
            tasks[n_tasks].trial = trial;
            ++n_tasks;
        }
    }

    /* 2. their trials, in parallel */
    if (ok && n_tasks != 0) {
        DmModelWave wave;
        double start;
        double wall;
        double busy[DIRECT_APPROACHES] = {0.0, 0.0, 0.0};
        double busy_total = 0.0;

        if (threads > n_tasks)
            threads = n_tasks;
        states = (DmTrialState *)calloc(threads, sizeof(DmTrialState));
        ok = states != NULL;
        for (i = 0; ok && i < threads; ++i)
            ok = dm_state_init(&states[i], w->n_indep);
        for (i = 0; ok && i < n_tasks; ++i) {
            DmTrialResult *res = &tasks[i].res;

            res->phi = (double *)malloc(w->n_indep * sizeof(double));
            res->known = (unsigned char *)malloc(w->n_indep);
            res->start_phi = (double *)malloc(w->n_indep * sizeof(double));
            res->start_known = (unsigned char *)malloc(w->n_indep);
            ok = res->phi != NULL && res->known != NULL &&
                 res->start_phi != NULL && res->start_known != NULL;
        }
        wave.w = w;
        wave.options = options;
        wave.cell = cell;
        wave.states = states;
        wave.tasks = tasks;
        wave.stop_reference = dm_stop_reference(t);
        start = parallel_wall_time();
        if (ok)
            ok = parallel_for(n_tasks, threads, dm_model_trial_task, &wave);
        wall = parallel_wall_time() - start;
        for (i = 0; ok && i < n_tasks; ++i) {
            busy[tasks[i].approach] += tasks[i].seconds;
            busy_total += tasks[i].seconds;
        }
        /* each approach is charged its share of the elapsed time */
        for (i = 0; ok && i < DIRECT_APPROACHES; ++i)
            if (busy_total > 0.0)
                result->approach[i].seconds += wall * busy[i] / busy_total;

        /* 3. recorded in the serial order */
        for (i = 0; ok && i < n_tasks; ++i) {
            DmModelTask *task = &tasks[i];
            DirectMethodsApproach *a = &result->approach[task->approach];
            size_t trial = task->trial;
            int became;

            if (task->res.failed) {
                ok = 0;
                break;
            }
            memcpy(t->phi, task->res.phi, w->n_indep * sizeof(double));
            memcpy(t->known, task->res.known, w->n_indep);
            became = dm_record_result(w, t, options, a, trial, &task->res,
                                      sr[trial].shift);
            if (became) {
                a->model_peaks = task->count;
                if (task->approach == DIRECT_APPROACH_PATTERSON_IMAGE)
                    a->inversion_correlation = inversion[trial];
            }
            if (!options->verbose)
                continue;
            if (task->approach == DIRECT_APPROACH_PATTERSON)
                printf("  Patterson start %2lu  vector %.4f %.4f %.4f  "
                       "2 images %3lu peaks  %sR_alpha %.4f  "
                       "ABSFOM %.3f  phased %lu/%lu\n",
                       (unsigned long)(trial + 1), sr[trial].shift[0],
                       sr[trial].shift[1], sr[trial].shift[2],
                       (unsigned long)task->count,
                       dm_cc_text(options, task->res.cc, task->res.stopped,
                                  task->res.r_cf,
                                  task->res.converged_cycle),
                       task->res.r_alpha, task->res.abs_fom,
                       (unsigned long)task->res.phased,
                       (unsigned long)w->n_indep);
            else
                printf("  Patterson start %2lu  inversion corr. %.3f  "
                       "1 image  %3lu peaks  %sR_alpha %.4f  ABSFOM "
                       "%.3f  phased %lu/%lu\n",
                       (unsigned long)(trial + 1), inversion[trial],
                       (unsigned long)task->count,
                       dm_cc_text(options, task->res.cc, task->res.stopped,
                                  task->res.r_cf,
                                  task->res.converged_cycle),
                       task->res.r_alpha, task->res.abs_fom,
                       (unsigned long)task->res.phased,
                       (unsigned long)w->n_indep);
        }
    }

    if (states != NULL)
        for (i = 0; i < threads; ++i)
            dm_state_free(&states[i]);
    free(states);
    for (i = 0; tasks != NULL && i < n_tasks; ++i) {
        free(tasks[i].res.phi);
        free(tasks[i].res.known);
        free(tasks[i].res.start_phi);
        free(tasks[i].res.start_known);
    }
    for (i = 0; i < made && sr != NULL; ++i) {
        free(image[i]);
        superposition_result_free(&sr[i]);
    }
    free(sr);
    free(image);
    free(image_count);
    free(inversion);
    free(tasks);
    return ok;
}
/* The random-start trials of one wave, run in parallel. */
typedef struct {
    const DmWork *w;
    const DirectMethodsOptions *options;
    const UnitCell *cell;
    DmTrialState *states;     /* one per worker */
    DmTrialResult *results;   /* one per trial of the wave */
    size_t first;             /* trial number of results[0] */
    double stop_reference;
} DmRandomWave;

static void dm_random_trial_task(void *context, size_t index, size_t worker)
{
    DmRandomWave *wave = (DmRandomWave *)context;
    const DmWork *w = wave->w;
    DmTrialState *s = &wave->states[worker];
    size_t trial = wave->first + index;
    uint64_t state = wave->options->seed * 0x9E3779B97F4A7C15ULL +
                     (trial + 1) * 0xD1B54A32D192ED03ULL;
    size_t i;

    if (state == 0)
        state = 0x2545F4914F6CDD1DULL;
    dm_state_reset(s, w->n_indep);
    for (i = 0; i < w->n_start; ++i) {
        s->phi[w->start[i]] =
            2.0 * 3.14159265358979323846 * dm_random_unit(&state);
        s->known[w->start[i]] = 1;
        s->weight[w->start[i]] = 1.0;
    }
    dm_compute_trial(w, s, wave->options, wave->cell, DIRECT_APPROACH_RANDOM,
                     trial, wave->stop_reference, &wave->results[index]);
}

static void dm_wave_free(DmTrialResult *results, size_t count)
{
    size_t i;

    if (results == NULL)
        return;
    for (i = 0; i < count; ++i) {
        free(results[i].phi);
        free(results[i].known);
        free(results[i].start_phi);
        free(results[i].start_known);
    }
    free(results);
}

/*
 * The random starts: trials computed in parallel on options->threads
 * threads, then recorded in trial order (so the result does not depend on
 * the number of threads).  With intrinsic phasing, trials still needed for
 * the early-stop warm-up run as a first wave without a reference.
 * Returns 0 if out of memory.
 */
static int dm_random_trials(const DmWork *w, DmTrialState *t,
                            const DirectMethodsOptions *options,
                            const UnitCell *cell, DirectMethodsApproach *a)
{
    size_t threads = options->threads > 0 ? options->threads : 1;
    size_t first = 0;
    DmTrialState *states;
    size_t k;
    int ok = 1;

    if (threads > options->random_trials)
        threads = options->random_trials > 0 ? options->random_trials : 1;
    states = (DmTrialState *)calloc(threads, sizeof(DmTrialState));
    if (states == NULL)
        return 0;
    for (k = 0; k < threads; ++k)
        if (!dm_state_init(&states[k], w->n_indep))
            ok = 0;
    while (ok && first < options->random_trials) {
        size_t end = options->random_trials;
        size_t count;
        DmTrialResult *results;
        DmRandomWave wave;
        size_t i;

        if (options->method == PHASING_DUAL_SPACE &&
            t->trials_run < DM_STOP_WARMUP &&
            first + (DM_STOP_WARMUP - t->trials_run) < end)
            end = first + (DM_STOP_WARMUP - t->trials_run);
        count = end - first;
        results = (DmTrialResult *)calloc(count, sizeof(DmTrialResult));
        if (results == NULL) {
            ok = 0;
            break;
        }
        for (i = 0; i < count && ok; ++i) {
            results[i].phi = (double *)malloc(w->n_indep * sizeof(double));
            results[i].known = (unsigned char *)malloc(w->n_indep);
            results[i].start_phi = (double *)malloc(w->n_indep * sizeof(double));
            results[i].start_known = (unsigned char *)malloc(w->n_indep);
            if (results[i].phi == NULL || results[i].known == NULL ||
                results[i].start_phi == NULL || results[i].start_known == NULL)
                ok = 0;
        }
        wave.w = w;
        wave.options = options;
        wave.cell = cell;
        wave.states = states;
        wave.results = results;
        wave.first = first;
        wave.stop_reference = dm_stop_reference(t);
        if (ok)
            ok = parallel_for(count, threads, dm_random_trial_task, &wave);
        for (i = 0; ok && i < count; ++i) {
            const DmTrialResult *res = &results[i];

            if (res->failed) {
                ok = 0;
                break;
            }
            memcpy(t->phi, res->phi, w->n_indep * sizeof(double));
            memcpy(t->known, res->known, w->n_indep);
            dm_record_result(w, t, options, a, first + i, res, NULL);
            if (options->verbose)
                printf("  Random start %3lu  %sR_alpha %.4f  ABSFOM %.3f  "
                       "phased %lu/%lu\n",
                       (unsigned long)(first + i + 1),
                       dm_cc_text(options, res->cc, res->stopped, res->r_cf,
                                  res->converged_cycle),
                       res->r_alpha, res->abs_fom,
                       (unsigned long)res->phased, (unsigned long)w->n_indep);
        }
        dm_wave_free(results, count);
        first = end;
    }
    for (k = 0; k < threads; ++k)
        dm_state_free(&states[k]);
    free(states);
    return ok;
}
/* E-map of the best trial, its peaks, and the .res file. */
static SolutionStatus dm_finish_approach(const DmWork *w,
                                         const CrystalData *data,
                                         DirectMethodsApproach *approach,
                                         const char *path, const char *name,
                                         const char *key, StepWriter *steps,
                                         int method)
{
    int dual = method == PHASING_DUAL_SPACE;
    int cf = method == PHASING_CHARGE_FLIPPING;
    PattersonMap map;
    size_t grid[3];
    double *re;
    double *im;
    double g_star[3][3];
    size_t s;
    size_t n_peaks;
    char title[160];
    char remark[160];
    const char *remarks[4];
    SolutionStatus status = SOLUTION_STATUS_OK;

    memset(&map, 0, sizeof(map));
    re = (double *)calloc(w->n, sizeof(double));
    im = (double *)calloc(w->n, sizeof(double));
    if (re == NULL || im == NULL) {
        free(re);
        free(im);
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    for (s = 0; s < w->n; ++s) {
        if (!approach->known[s])
            continue;
        re[s] = w->e[s] * cos(approach->phases[s]);
        im[s] = w->e[s] * sin(approach->phases[s]);
    }
    dm_grid(w, &data->structure.cell, grid);
    if (!dm_synthesis(w, re, im, grid, &map)) {
        free(re);
        free(im);
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    free(re);
    free(im);
    map.cell = data->structure.cell;
    reciprocal_metric(&map.cell, g_star, &map.volume);

    n_peaks = (size_t)floor(w->atom_count + 0.5);
    if (n_peaks < 5)
        n_peaks = 5;
    if (n_peaks > DIRECT_MAX_PEAKS)
        n_peaks = DIRECT_MAX_PEAKS;
    approach->peaks = (PattersonPeak *)malloc(n_peaks * sizeof(PattersonPeak));
    if (approach->peaks == NULL) {
        patterson_map_free(&map);
        return SOLUTION_STATUS_OUT_OF_MEMORY;
    }
    approach->peak_count = find_map_peaks(&map, approach->peaks, n_peaks, 0,
                                          map.maximum, -HUGE_VAL);
    if (steps != NULL) {
        char step_name[48];
        char step_title[120];
        char extra[240];

        snprintf(step_name, sizeof(step_name), "emap_%s", key);
        snprintf(step_title, sizeof(step_title),
                 "E-map of the best %s trial", name);
        if (cf)
            snprintf(extra, sizeof(extra),
                     "{\"r_cf\": %.6g, \"cc\": %.6g, \"r_alpha\": %.6g, "
                     "\"abs_fom\": %.6g, \"phased\": %lu, \"trials\": %lu, "
                     "\"best_trial\": %lu, \"converged\": %lu, "
                     "\"converged_cycle\": %lu}",
                     approach->r_cf, approach->cc, approach->r_alpha,
                     approach->abs_fom, (unsigned long)approach->phased,
                     (unsigned long)approach->trials,
                     (unsigned long)approach->best_trial,
                     (unsigned long)approach->converged,
                     (unsigned long)approach->converged_cycle);
        else if (dual)
            snprintf(extra, sizeof(extra),
                     "{\"cc\": %.6g, \"r_alpha\": %.6g, \"abs_fom\": %.6g, "
                     "\"phased\": %lu, \"trials\": %lu, \"best_trial\": %lu, "
                     "\"stopped_early\": %lu}",
                     approach->cc, approach->r_alpha, approach->abs_fom,
                     (unsigned long)approach->phased,
                     (unsigned long)approach->trials,
                     (unsigned long)approach->best_trial,
                     (unsigned long)approach->stopped);
        else
            snprintf(extra, sizeof(extra),
                     "{\"r_alpha\": %.6g, \"abs_fom\": %.6g, \"phased\": %lu, "
                     "\"trials\": %lu, \"best_trial\": %lu}",
                     approach->r_alpha, approach->abs_fom,
                     (unsigned long)approach->phased,
                     (unsigned long)approach->trials,
                     (unsigned long)approach->best_trial);
        step_map(steps, step_name, step_title,
                 cf ? "Fourier synthesis with the strong reflections: "
                      "amplitudes E^q F^(1-q) and the phases of the best "
                      "charge-flipping trial (lowest R; every reflection was "
                      "flipped, only the strong ones are shown here). Peaks "
                      "are atom candidates; the origin is arbitrary because "
                      "the phases were found in P1."
                 : dual ? "Fourier synthesis with the strong reflections: "
                        "amplitudes G0 = E^q F^(1-q) and the phases of the "
                        "best trial (dual-space recycling, highest CC). Peaks "
                        "are atom candidates; the origin is arbitrary because "
                        "the phases were found in P1."
                      : "Fourier synthesis with the strong reflections: "
                        "amplitudes E^q F^(1-q) and the phases of the best "
                        "trial (tangent formula). Peaks are atom candidates; "
                        "the origin is arbitrary because the phases were "
                        "found in P1.",
                 "P1 solution", &map, approach->peaks, approach->peak_count,
                 extra);
    }
    patterson_map_free(&map);

    if (path != NULL) {
        snprintf(title, sizeof(title), "%s E-map (%s start)",
                 cf     ? "Charge flipping"
                 : dual ? "Intrinsic phasing"
                        : "Direct methods",
                 name);
        if (cf)
            snprintf(remark, sizeof(remark),
                     "Best of %lu trials (%lu converged): R %.4f, CC %.4f "
                     "(R_alpha %.4f), %lu/%lu phased.",
                     (unsigned long)approach->trials,
                     (unsigned long)approach->converged, approach->r_cf,
                     approach->cc, approach->r_alpha,
                     (unsigned long)approach->phased,
                     (unsigned long)w->n_indep);
        else if (dual)
            snprintf(remark, sizeof(remark),
                     "Best of %lu trials: CC %.4f (R_alpha %.4f, ABSFOM "
                     "%.3f), %lu/%lu phased.",
                     (unsigned long)approach->trials, approach->cc,
                     approach->r_alpha, approach->abs_fom,
                     (unsigned long)approach->phased,
                     (unsigned long)w->n_indep);
        else
            snprintf(remark, sizeof(remark),
                     "Best of %lu trials: R_alpha %.4f, ABSFOM %.3f, %lu/%lu "
                     "phased.",
                     (unsigned long)approach->trials, approach->r_alpha,
                     approach->abs_fom, (unsigned long)approach->phased,
                     (unsigned long)w->n_indep);
        remarks[0] = cf     ? "Written by JardIN (charge flipping in P1)"
                     : dual ? "Written by JardIN (intrinsic phasing: "
                              "dual-space recycling in P1)"
                            : "Written by JardIN (tangent-formula direct "
                              "methods in P1)";
        remarks[1] = remark;
        remarks[2] = "E-map peaks in P1; origin arbitrary; heights relative "
                     "(highest = 999).";
        remarks[3] = NULL;
        status = write_peaks_res(path, &data->structure.cell,
                                 &data->structure, approach->peaks,
                                 approach->peak_count, -1, NULL, 0, title,
                                 remarks);
    }
    return status;
}

/*
 * Copies the .res written by the symmetry recovery (Q-peaks valued by their
 * integrated density, before any atom assignment) to <name>_peaks.res,
 * e.g. mol_solved.res -> mol_solved_peaks.res.
 */
static void dm_keep_peaks_res(const char *res_path)
{
    char *peaks_path = derive_output_path(res_path, NULL, "_peaks.res");
    FILE *in;
    FILE *out;
    char buffer[4096];
    size_t n;
    int ok = 1;

    if (peaks_path == NULL)
        return;
    in = fopen(res_path, "rb");
    out = in != NULL ? fopen(peaks_path, "wb") : NULL;
    if (in == NULL || out == NULL)
        ok = 0;
    while (ok && (n = fread(buffer, 1, sizeof(buffer), in)) != 0)
        ok = fwrite(buffer, 1, n, out) == n;
    if (in != NULL)
        fclose(in);
    if (out != NULL && fclose(out) != 0)
        ok = 0;
    if (ok)
        printf("  Written               : %s (peaks before atom "
               "assignment)\n",
               peaks_path);
    else
        printf("  Cannot write          : %s\n", peaks_path);
    free(peaks_path);
}

/* growing text buffer for a step's JSON */
typedef struct {
    char *text;
    size_t length;
    size_t capacity;
    int failed;
} DmText;

static void dm_text_add(DmText *t, const char *format, ...)
{
    va_list args;
    int n;

    if (t->failed)
        return;
    for (;;) {
        size_t room = t->capacity - t->length;

        va_start(args, format);
        n = t->text != NULL ? vsnprintf(t->text + t->length, room, format,
                                        args)
                            : -1;
        va_end(args);
        if (n >= 0 && (size_t)n < room) {
            t->length += (size_t)n;
            return;
        }
        {
            size_t capacity = t->capacity ? 2 * t->capacity : 4096;
            char *grown;

            while (n >= 0 && capacity < t->length + (size_t)n + 1)
                capacity *= 2;
            grown = (char *)realloc(t->text, capacity);
            if (grown == NULL) {
                t->failed = 1;
                return;
            }
            t->text = grown;
            t->capacity = capacity;
        }
    }
}

/*
 * The least-squares refinement that ends the atom identification: the
 * unique reflections (merged in the Laue group, Fo^2 and sigma), then
 * refine_atoms on the assigned peaks (moved and relabelled in place).
 */
static int dm_refine_atoms(const CrystalData *data,
                           const DirectMethodsOptions *options,
                           PattersonPeak **peaks, size_t *peak_count,
                           AtomAssignmentResult *atoms,
                           RefinementResult *refinement, StepWriter *steps)
{
    HklMergeOptions merge;
    HklMergeStats stats;
    HklData unique;
    RefinementOptions ro;
    int *hkl = NULL;
    double *fo2 = NULL;
    double *sigma = NULL;
    size_t n = 0;
    size_t i;
    char message[256];
    int ok = 0;

    hkl_merge_options_init(&merge);
    merge.expand_to_p1 = 0;
    if (hkl_merge_expand_p1(data, &merge, &unique, &stats, message,
                            sizeof(message)) != SOLUTION_STATUS_OK) {
        printf("  Refinement skipped: %s\n", message);
        return 0;
    }
    hkl = (int *)malloc(3 * (unique.reflection_count + 1) * sizeof(int));
    fo2 = (double *)malloc((unique.reflection_count + 1) * sizeof(double));
    sigma = (double *)malloc((unique.reflection_count + 1) * sizeof(double));
    if (hkl == NULL || fo2 == NULL || sigma == NULL)
        goto done;
    for (i = 0; i < unique.reflection_count; ++i) {
        const Reflection *r = &unique.reflections[i];

        if (r->h == 0 && r->k == 0 && r->l == 0)
            continue;
        if (stats.value_column < 0 ||
            (size_t)stats.value_column >= r->value_count ||
            !r->values[stats.value_column].present)
            continue;
        hkl[3 * n] = r->h;
        hkl[3 * n + 1] = r->k;
        hkl[3 * n + 2] = r->l;
        fo2[n] = r->values[stats.value_column].value;
        sigma[n] = stats.sigma_column >= 0 &&
                           (size_t)stats.sigma_column < r->value_count &&
                           r->values[stats.sigma_column].present
                       ? r->values[stats.sigma_column].value
                       : 0.0;
        ++n;
    }
    refinement_options_init(&ro);
    ro.threads = options->threads;
    ro.full_matrix = options->refine_full_matrix;
    /* cycles per round: the user's, else the mode's default (gradient
       cycles are cheap but move less than full-matrix ones) */
    ro.cycles = options->refine_cycles != 0 ? options->refine_cycles
                : ro.full_matrix          ? DM_REFINE_CYCLES_FULL
                                          : DM_REFINE_CYCLES_GRADIENT;
    ro.rounds = options->refine_rounds;
    if (ro.max_rounds < ro.rounds)
        ro.max_rounds = ro.rounds;
    ro.verbose = 1;
    if (n < 10 ||
        refine_atoms(&data->structure, peaks, peak_count, atoms, hkl, fo2,
                     sigma, n, &ro, refinement, message,
                     sizeof(message)) != SOLUTION_STATUS_OK) {
        printf("  Refinement failed: %s\n",
               n < 10 ? "too few reflections" : message);
        goto done;
    }
    ok = 1;

    if (steps != NULL && steps->log != NULL) {
        DmText t;
        size_t r;

        memset(&t, 0, sizeof(t));
        dm_text_add(&t,
                    "{\"rounds\": %lu, \"min_rounds\": %lu, \"cycles\": %lu, "
                    "\"atoms\": %lu, \"reflections\": %lu, "
                    "\"parameters\": %lu, \"full_matrix\": %s, "
                    "\"r1\": %.5f, \"wr2\": %.5f, \"gof\": %.4f, "
                    "\"heavier\": %lu, \"lighter\": %lu, \"tests\": %lu, "
                    "\"rejected\": %lu, \"removed\": %lu, \"added\": %lu, "
                    "\"residual_peaks\": %lu, \"residual_max\": %.4f, "
                    "\"residual_min\": %.4f, \"min_electrons\": %.4g, "
                    "\"max_rounds\": %lu, "
                    "\"heavier_ratio\": %.4g, \"lighter_ratio\": %.4g, "
                    "\"min_difference\": %.4g, \"round_r1\": [",
                    (unsigned long)refinement->rounds,
                    (unsigned long)ro.rounds,
                    (unsigned long)refinement->cycles,
                    (unsigned long)refinement->atoms,
                    (unsigned long)refinement->reflections,
                    (unsigned long)refinement->parameters,
                    refinement->full_matrix ? "true" : "false",
                    refinement->r1, refinement->wr2, refinement->gof,
                    (unsigned long)refinement->heavier,
                    (unsigned long)refinement->lighter,
                    (unsigned long)refinement->tests,
                    (unsigned long)refinement->rejected,
                    (unsigned long)refinement->removed,
                    (unsigned long)refinement->added_atoms,
                    (unsigned long)refinement->residual_peaks,
                    refinement->residual_max, refinement->residual_min,
                    ro.min_electrons, (unsigned long)ro.max_rounds,
                    ro.heavier_ratio,
                    ro.lighter_ratio, ro.min_difference);
        for (r = 0; r < refinement->rounds; ++r)
            dm_text_add(&t, "%s%.5f", r ? ", " : "", refinement->round_r1[r]);
        dm_text_add(&t, "], \"round_wr2\": [");
        for (r = 0; r < refinement->rounds; ++r)
            dm_text_add(&t, "%s%.5f", r ? ", " : "",
                        refinement->round_wr2[r]);
        dm_text_add(&t, "], \"round_changes\": [");
        for (r = 0; r < refinement->rounds; ++r)
            dm_text_add(&t, "%s%lu", r ? ", " : "",
                        (unsigned long)refinement->round_changes[r]);
        dm_text_add(&t, "], \"round_killed\": [");
        for (r = 0; r < refinement->rounds; ++r)
            dm_text_add(&t, "%s%lu", r ? ", " : "",
                        (unsigned long)refinement->round_killed[r]);
        dm_text_add(&t, "], \"round_added\": [");
        for (r = 0; r < refinement->rounds; ++r)
            dm_text_add(&t, "%s%lu", r ? ", " : "",
                        (unsigned long)refinement->round_added[r]);
        dm_text_add(&t, "], \"round_atoms\": [");
        for (r = 0; r < refinement->rounds; ++r)
            dm_text_add(&t, "%s%lu", r ? ", " : "",
                        (unsigned long)refinement->round_atoms[r]);
        dm_text_add(&t, "], \"added_peak\": [");
        for (i = 0; i < atoms->count; ++i)
            dm_text_add(&t, "%s%d", i ? ", " : "", (int)refinement->added[i]);
        dm_text_add(&t, "], \"killed\": [");
        for (i = 0; i < atoms->count; ++i)
            dm_text_add(&t, "%s%d", i ? ", " : "", (int)atoms->killed[i]);
        dm_text_add(&t, "], \"u_iso\": [");
        for (i = 0; i < atoms->count; ++i)
            if (atoms->element[i] != NULL)
                dm_text_add(&t, "%s%.5f", i ? ", " : "", atoms->u_iso[i]);
            else
                dm_text_add(&t, "%snull", i ? ", " : "");
        dm_text_add(&t, "], \"u_ref\": [");
        for (i = 0; i < atoms->count; ++i)
            if (atoms->element[i] != NULL)
                dm_text_add(&t, "%s%.5f", i ? ", " : "",
                            refinement->u_ref[i]);
            else
                dm_text_add(&t, "%snull", i ? ", " : "");
        dm_text_add(&t, "], \"occupancy\": [");
        for (i = 0; i < atoms->count; ++i)
            dm_text_add(&t, "%s%.4g", i ? ", " : "", atoms->occupancy[i]);
        dm_text_add(&t, "], \"initial_element\": [");
        for (i = 0; i < atoms->count; ++i)
            if (refinement->initial_element[i] != NULL)
                dm_text_add(&t, "%s\"%s\"", i ? ", " : "",
                            refinement->initial_element[i]);
            else
                dm_text_add(&t, "%snull", i ? ", " : "");
        dm_text_add(&t, "]}");
        if (!t.failed)
            step_peaks(steps, "refinement",
                       "Least-squares refinement and Uiso check",
                       "The identified atoms are refined against Fo^2 (x, y, "
                       "z and Uiso per atom, IT92 scattering factors, "
                       "full-matrix least squares).  After each round the "
                       "Uiso of every atom is compared with the median of "
                       "its bonded neighbours: much smaller means too few "
                       "electrons in the model (the atom is made one listed "
                       "element heavier), much larger too many (one lighter); "
                       "each change is kept only if it lowers wR2 against a "
                       "refinement without it.  Atoms at impossible distances "
                       "are killed, and peaks of the difference map with more "
                       "than 1 electron are tried as new atoms (kept only if "
                       "wR2 drops).  At least four rounds, at most ten; more "
                       "while the model changes or the fit still improves. "
                       "Value = integrated density (difference-map peaks: "
                       "electrons); element null = Q-peak.",
                       "space group", *peaks, atoms->count, atoms->element,
                       t.text);
        free(t.text);
    }
done:
    free(hkl);
    free(fo2);
    free(sigma);
    hkl_data_free(&unique);
    return ok;
}

/*
 * Iterative structure building on the identified atoms (in peak order, so
 * the first atom is the one with the largest integral); the unassigned
 * peaks are then put at their images nearest to the built atoms.  Returns a
 * copy of the peaks with the new positions (free() it), or NULL.
 */
static PattersonPeak *dm_build_structure(const StructureData *structure,
                                         const PattersonPeak *peaks,
                                         size_t count,
                                         const AtomAssignmentResult *atoms,
                                         StepWriter *steps,
                                         int *standard_origin)
{
    PattersonPeak *placed = (PattersonPeak *)malloc(count * sizeof(*placed));
    size_t *index = (size_t *)malloc(count * sizeof(size_t));
    double *positions = (double *)malloc(3 * count * sizeof(double));
    StructureBuildResult built;
    StandardOrigin origin;
    int have_origin = 0;
    char message[200];
    size_t n = 0;
    size_t i;
    size_t k;

    if (placed == NULL || index == NULL || positions == NULL)
        goto fail;
    memcpy(placed, peaks, count * sizeof(*placed));
    for (i = 0; i < count; ++i)
        if (atoms->element[i] != NULL) {
            index[n] = i;
            positions[3 * n] = peaks[i].u;
            positions[3 * n + 1] = peaks[i].v;
            positions[3 * n + 2] = peaks[i].w;
            ++n;
        }
    if (n == 0 || build_structure(structure, positions, n, &built, message,
                                  sizeof(message)) != SOLUTION_STATUS_OK)
        goto fail;
    for (k = 0; k < n; ++k) {
        placed[index[k]].u = built.positions[3 * k];
        placed[index[k]].v = built.positions[3 * k + 1];
        placed[index[k]].w = built.positions[3 * k + 2];
    }
    printf("Structure building\n");
    printf("  Atoms joined          : %lu, starting from peak %lu (%s)\n",
           (unsigned long)built.built, (unsigned long)(index[0] + 1),
           atoms->element[index[0]]);
    for (k = 1; k < built.built; ++k) {
        size_t atom = built.order[k];
        size_t parent = built.parent[atom];

        printf("    peak %3lu %-2s -> peak %3lu %-2s  %.3f A\n",
               (unsigned long)(index[atom] + 1),
               atoms->element[index[atom]],
               (unsigned long)(index[parent] + 1),
               atoms->element[index[parent]], built.link_distance[atom]);
    }
    /* the unassigned peaks next to the built atoms */
    for (i = 0; i < count; ++i) {
        double x[3];
        double out[3];

        if (atoms->element[i] != NULL)
            continue;
        x[0] = peaks[i].u;
        x[1] = peaks[i].v;
        x[2] = peaks[i].w;
        if (structure_place_near(structure, built.positions, n, x, out,
                                 NULL) == SOLUTION_STATUS_OK) {
            placed[i].u = out[0];
            placed[i].v = out[1];
            placed[i].w = out[2];
        }
    }
    /* the standard placement: of the origins the space group permits (and
       its symmetry images), the one that puts the centre of mass of the
       main molecule nearest the cell centre, the other fragments (ions,
       solvent) next to it - every solution of a structure ends up placed
       alike */
    {
        int *zs = (int *)malloc(n * sizeof(int));
        double *built_now = (double *)malloc(3 * n * sizeof(double));
        size_t fragments = 0;

        have_origin = 0;
        if (zs != NULL && built_now != NULL) {
            for (k = 0; k < n; ++k) {
                zs[k] = element_atomic_number(atoms->element[index[k]]);
                built_now[3 * k] = placed[index[k]].u;
                built_now[3 * k + 1] = placed[index[k]].v;
                built_now[3 * k + 2] = placed[index[k]].w;
            }
            have_origin = structure_standard_placement(
                              structure, built_now, zs, n, &origin,
                              &fragments, message,
                              sizeof(message)) == SOLUTION_STATUS_OK;
        }
        if (have_origin) {
            const RotationMatrix *r = &origin.rotation;

            for (k = 0; k < n; ++k) {
                placed[index[k]].u = built_now[3 * k];
                placed[index[k]].v = built_now[3 * k + 1];
                placed[index[k]].w = built_now[3 * k + 2];
            }
            /* the unassigned peaks: moved alike, then next to the atoms */
            for (i = 0; i < count; ++i) {
                double x[3], y[3], near[3];
                int a;

                if (atoms->element[i] != NULL)
                    continue;
                x[0] = placed[i].u;
                x[1] = placed[i].v;
                x[2] = placed[i].w;
                for (a = 0; a < 3; ++a)
                    y[a] = r->m[a][0] * x[0] + r->m[a][1] * x[1] +
                           r->m[a][2] * x[2] + origin.translation[a];
                if (structure_place_near(structure, built_now, n, y, near,
                                         NULL) != SOLUTION_STATUS_OK)
                    memcpy(near, y, sizeof(near));
                placed[i].u = near[0];
                placed[i].v = near[1];
                placed[i].w = near[2];
            }
            printf("  Standard origin       : origin moved by (%.4f, %.4f, "
                   "%.4f)%s; centre of mass of the main molecule (%.3f, "
                   "%.3f, %.3f) -> (%.3f, %.3f, %.3f), %.2f A from the cell "
                   "centre\n",
                   origin.origin_shift[0], origin.origin_shift[1],
                   origin.origin_shift[2],
                   origin.image_of_identity ? ""
                                            : ", symmetry-equivalent image",
                   origin.centroid_before[0], origin.centroid_before[1],
                   origin.centroid_before[2], origin.centroid_after[0],
                   origin.centroid_after[1], origin.centroid_after[2],
                   origin.distance);
            if (origin.free_directions)
                printf("  Permissible origins   : continuous along the polar "
                       "direction(s), centred there; %lu fragment%s\n",
                       (unsigned long)fragments, fragments == 1 ? "" : "s");
            else
                printf("  Permissible origins   : %lu per cell; %lu "
                       "fragment%s\n",
                       (unsigned long)origin.permissible,
                       (unsigned long)fragments, fragments == 1 ? "" : "s");
            if (origin.main_candidates > 1)
                printf("  Main molecule         : %lu identical molecules "
                       "(Z' > 1), each tried; the one placed nearest the "
                       "cell centre kept\n",
                       (unsigned long)origin.main_candidates);
        } else {
            printf("  Standard origin       : not applied (%s)\n", message);
        }
        free(zs);
        free(built_now);
    }
    if (steps != NULL) {
        /* links: [peak, joined to peak, distance], peaks numbered from 1 */
        size_t size = 400 + 48 * n;
        char *extra = (char *)malloc(size);

        if (extra != NULL) {
            size_t used = (size_t)snprintf(extra, size, "{\"links\": [");

            for (k = 1; k < built.built && used < size; ++k) {
                size_t atom = built.order[k];
                used += (size_t)snprintf(
                    extra + used, size - used, "%s[%lu, %lu, %.4f]",
                    k > 1 ? ", " : "", (unsigned long)(index[atom] + 1),
                    (unsigned long)(index[built.parent[atom]] + 1),
                    built.link_distance[atom]);
            }
            if (used < size && have_origin)
                used += (size_t)snprintf(
                    extra + used, size - used,
                    "], \"origin_change\": {\"sign\": 1, \"shift\": "
                    "[%.6f, %.6f, %.6f]}, \"symmetry_image\": %s, "
                    "\"centroid_before\": [%.4f, "
                    "%.4f, %.4f], \"centroid_after\": [%.4f, %.4f, %.4f], "
                    "\"centre_distance\": %.4f, \"permissible\": %lu, "
                    "\"polar\": %s}",
                    origin.origin_shift[0], origin.origin_shift[1],
                    origin.origin_shift[2],
                    origin.image_of_identity ? "false" : "true",
                    origin.centroid_before[0],
                    origin.centroid_before[1], origin.centroid_before[2],
                    origin.centroid_after[0], origin.centroid_after[1],
                    origin.centroid_after[2], origin.distance,
                    (unsigned long)origin.permissible,
                    origin.free_directions ? "true" : "false");
            else if (used < size)
                snprintf(extra + used, size - used, "]}");
            step_peaks(steps, "structure", "Structure building",
                       "Starting from the first atom, the atom with the "
                       "shortest symmetry contact to an atom already placed "
                       "is moved to that symmetry image, until all are "
                       "placed: the asymmetric unit becomes connected "
                       "molecules. Then the standard placement: of the "
                       "origins the space group permits (International "
                       "Tables) and its symmetry images, the one that puts "
                       "the centre of mass of the main molecule nearest the "
                       "cell centre, with ions and solvent next to it, so "
                       "every solution of a structure is placed alike. "
                       "Links: [peak, joined to peak, distance in A].",
                       have_origin ? "space group (standard origin)"
                                   : "space group",
                       placed, count, atoms->element, extra);
            free(extra);
        }
    }
    fflush(stdout);
    if (standard_origin != NULL)
        *standard_origin = have_origin;
    structure_build_result_free(&built);
    free(index);
    free(positions);
    return placed;

fail:
    free(placed);
    free(index);
    free(positions);
    return NULL;
}

/*
 * The optional chemistry check (chemistry_check.c) of the built structure,
 * when chemistry.enabled is set (--check-chemistry): CHEM, bonds and the
 * element types, as SHELXT checks them.  Changes atoms->element in place;
 * fills `remark` (a .res REM line) and returns 1 when it ran.
 */
static int dm_check_chemistry(const StructureData *structure,
                              const PattersonPeak *peaks, size_t count,
                              AtomAssignmentResult *atoms, int refined,
                              StepWriter *steps, const char *frame,
                              char *remark, size_t remark_capacity)
{
    ChemistryCheckOptions co;
    ChemistryCheckResult cr;
    char message[200];
    char chem[64];

    chemistry_check_options_init(&co);
    if (!co.enabled || peaks == NULL)
        return 0;
    if (chemistry_check(structure, peaks, count, atoms, &co, &cr, message,
                        sizeof(message)) != SOLUTION_STATUS_OK) {
        printf("  Chemistry check failed: %s\n", message);
        return 0;
    }
    if (cr.chem >= 0.0)
        snprintf(chem, sizeof(chem), "CHEM %.3f (%lu angles)", cr.chem,
                 (unsigned long)cr.chem_angles);
    else
        snprintf(chem, sizeof(chem), "CHEM n/a");
    snprintf(remark, remark_capacity,
             "Chemistry check: %s, %lu bonds; elements %lu changed%s, %lu "
             "suggested; %lu warnings.",
             chem, (unsigned long)cr.bonds, (unsigned long)cr.changed,
             cr.changed > 0 && refined ? " (after the refinement)" : "",
             (unsigned long)cr.suggested, (unsigned long)cr.warnings);
    if (steps != NULL) {
        size_t size = 600 + 80 * count;
        char *extra = (char *)malloc(size);

        if (extra != NULL) {
            size_t used = (size_t)snprintf(
                extra, size,
                "{\"chem\": %.4f, \"chem_angles\": %lu, \"chem_good\": %lu, "
                "\"bonds\": %lu, \"changed\": %lu, \"suggested\": %lu, "
                "\"warnings\": %lu, \"findings\": [",
                cr.chem, (unsigned long)cr.chem_angles,
                (unsigned long)cr.chem_good, (unsigned long)cr.bonds,
                (unsigned long)cr.changed, (unsigned long)cr.suggested,
                (unsigned long)cr.warnings);
            size_t i;
            int first = 1;

            /* findings: [peak, element before, element after, flags] */
            for (i = 0; i < count && used < size; ++i) {
                if (cr.flags[i] == 0)
                    continue;
                used += (size_t)snprintf(
                    extra + used, size - used, "%s[%lu, \"%s\", \"%s\", %u]",
                    first ? "" : ", ", (unsigned long)(i + 1),
                    cr.initial_element[i] ? cr.initial_element[i] : "",
                    atoms->element[i] ? atoms->element[i] : "",
                    (unsigned)cr.flags[i]);
                first = 0;
            }
            if (used < size)
                snprintf(extra + used, size - used, "]}");
            step_peaks(steps, "structure_check", "Chemistry check",
                       "After SHELXT: CHEM is the fraction of the angles "
                       "between bonds of 1.1-1.8 A that lie between 95 and "
                       "135 deg (near 1 for a correct organic structure). "
                       "Bonds come from covalent radii; an O with three or "
                       "more bonds to non-metals becomes N or C, an F with "
                       "two or more O, N or C, a halogen bonded to two "
                       "atoms other than O or halogens the chalcogen before "
                       "it, an isolated B or C a water O (only to SFAC "
                       "elements). Short contacts and acute angles are "
                       "reported. Findings: [peak, element before, after, "
                       "flags: 1 changed, 2 suggested, 4 bonding, 8 short "
                       "contact, 16 acute angle].",
                       frame, peaks, count, atoms->element, extra);
            free(extra);
        }
    }
    chemistry_check_result_free(&cr);
    return 1;
}

static const char *const DM_NAMES[DIRECT_APPROACHES] = {
    "Patterson (2 images)", "Random starts", "Patterson (1 image)"};
/* pairs compared in DirectMethodsResult.agreement */
static const int DM_PAIRS[3][2] = {{DIRECT_APPROACH_PATTERSON,
                                    DIRECT_APPROACH_RANDOM},
                                   {DIRECT_APPROACH_PATTERSON_IMAGE,
                                    DIRECT_APPROACH_RANDOM},
                                   {DIRECT_APPROACH_PATTERSON,
                                    DIRECT_APPROACH_PATTERSON_IMAGE}};

/*
 * Direct methods with the free lunch: the phases of the best solution
 * (best->phases on the strong reflections) are improved, before symmetry
 * recovery and its density modification, by free_lunch_cycles cycles of
 * dual-space recycling with m = 1: the density of G0 with the current
 * phases plus the reflections beyond the data (amplitudes and phases from
 * the model, as in intrinsic phasing), multiplied by the peak mask (all
 * peaks kept, 1.1 A rule).  The extended reflections are dropped at the end;
 * phases/known (w->n) receive the new phases of the strong reflections.
 * Returns 0 when out of memory or the recycling fails (phases untouched).
 */
static int dm_direct_free_lunch(const DmWork *w,
                                const DirectMethodsOptions *options,
                                const UnitCell *cell,
                                const DirectMethodsApproach *best,
                                StepWriter *steps, DirectMethodsResult *result,
                                double *phases, unsigned char *known)
{
    DualSpaceOptions ds = options->dual_space;
    DualSpaceOutcome outcome;
    double *phi = (double *)malloc(w->n_indep * sizeof(double));
    double *before = (double *)malloc(w->n_indep * sizeof(double));
    unsigned char *k = (unsigned char *)malloc(w->n_indep);
    char message[200];
    double change = 0.0;
    double norm = 0.0;
    size_t i;
    size_t s;

    if (phi == NULL || before == NULL || k == NULL) {
        free(phi);
        free(before);
        free(k);
        return 0;
    }
    for (i = 0; i < w->n_indep; ++i) { /* indep: sign +1 */
        k[i] = best->known[w->indep[i]];
        phi[i] = k[i] ? best->phases[w->indep[i]] : 0.0;
        before[i] = phi[i];
    }
    ds.cycles = options->free_lunch_cycles > 0 ? options->free_lunch_cycles
                                               : 10;
    ds.m = 1.0;
    ds.mask_interval = 1;
    ds.delete_interval = 0;
    ds.delete_fraction = 0.0;
    ds.stop_cycle = 0;
    ds.stop_reference = 0.0;
    ds.free_lunch = 1;
    ds.atoms_in_cell = w->atom_count;
    ds.seed = 1;
    ds.steps = steps;
    ds.step_key = "free_lunch";
    ds.step_label = "free lunch";
    ds.verbose = options->verbose;
    if (dual_space_recycle(cell, w->ind_hkl, w->ind_g0, w->n_indep, w->grid,
                           &ds, phi, k, &outcome, message,
                           sizeof(message)) != SOLUTION_STATUS_OK) {
        printf("  Free lunch failed     : %s\n", message);
        free(phi);
        free(before);
        free(k);
        return 0;
    }
    for (i = 0; i < w->n_indep; ++i) {
        double delta;

        if (!k[i] || !best->known[w->indep[i]])
            continue;
        delta = phi[i] - before[i];
        delta -= 2.0 * 3.14159265358979323846 *
                 floor(delta / (2.0 * 3.14159265358979323846) + 0.5);
        change += w->ind_g0[i] * fabs(delta);
        norm += w->ind_g0[i];
    }
    for (s = 0; s < w->n; ++s) {
        i = w->indep_of[s];
        known[s] = i != DM_NONE && k[i];
        phases[s] = known[s] ? w->sign[s] * phi[i] : 0.0;
    }
    result->free_lunch_applied = 1;
    result->free_lunch_count = outcome.free_lunch_count;
    result->free_lunch_d = outcome.free_lunch_d;
    result->free_lunch_cc = outcome.cc;
    result->free_lunch_change =
        norm > 0.0 ? change / norm * 180.0 / 3.14159265358979323846 : 0.0;
    if (outcome.free_lunch_count > 0)
        printf("  Free lunch            : %lu cycles on the best solution "
               "with %lu reflections beyond the data, out to %.3f A; CC "
               "%.4f, mean phase change %.1f deg\n",
               (unsigned long)ds.cycles,
               (unsigned long)outcome.free_lunch_count, outcome.free_lunch_d,
               outcome.cc, result->free_lunch_change);
    else
        printf("  Free lunch            : no reflections to add (grid limit)"
               "; %lu mask cycles only, CC %.4f\n",
               (unsigned long)ds.cycles, outcome.cc);
    free(phi);
    free(before);
    free(k);
    return 1;
}

static void dm_print_summary(const DirectMethodsResult *result,
                             const char *const paths[DIRECT_APPROACHES])
{
    static const int columns[DIRECT_APPROACHES] = {
        DIRECT_APPROACH_PATTERSON, DIRECT_APPROACH_PATTERSON_IMAGE,
        DIRECT_APPROACH_RANDOM};
    const DirectMethodsApproach *a = result->approach;
    int c;
    int p;

    int dual = result->method == PHASING_DUAL_SPACE;
    int cf = result->method == PHASING_CHARGE_FLIPPING;

    printf(cf     ? (result->cf_algorithm == CF_ALGORITHM_AAR
                         ? "Charge flipping (AAR in P1)\n"
                         : "Charge flipping (CFA in P1)\n")
           : dual ? "Intrinsic phasing (dual-space recycling in P1)\n"
                  : "Direct methods (tangent formula in P1)\n");
    printf("  Strong reflections    : %lu with |E| above the limit "
           "(%lu independent), %lu Sigma-2 pairs\n",
           (unsigned long)result->strong_count,
           (unsigned long)result->independent_count,
           (unsigned long)result->pair_count);
    printf("  Starting set          : %lu reflections (best connected), "
           "N(atoms) = %.0f\n",
           (unsigned long)result->start_count, result->atom_count);
    printf("  Amplitudes            : E^%.2f F^%.2f (%s); "
           "E^%.2f F^%.2f (density modification, atom types)\n",
           result->e_exponent, 1.0 - result->e_exponent,
           cf     ? "charge flipping"
           : dual ? "G0 of the recycling"
                  : "tangent formula",
           result->assign_exponent, 1.0 - result->assign_exponent);
    if (dual) {
        const DirectMethodsApproach *f = NULL;

        for (c = 0; c < DIRECT_APPROACHES && f == NULL; ++c)
            if (a[c].trials != 0)
                f = &a[c];
        if (f != NULL && f->free_lunch_count > 0)
            printf("  Free lunch            : %lu reflections beyond the "
                   "data, out to %.3f A, phased from the model\n",
                   (unsigned long)f->free_lunch_count, f->free_lunch_d);
        else
            printf("  Free lunch            : off\n");
    }
    if (cf) {
        printf("  Flipped reflections   : %lu (every P1 reflection, one per "
               "Friedel pair), grid %lu x %lu x %lu\n",
               (unsigned long)result->cf_count,
               (unsigned long)result->cf_grid[0],
               (unsigned long)result->cf_grid[1],
               (unsigned long)result->cf_grid[2]);
        printf("  Iteration             : %s\n",
               result->cf_algorithm == CF_ALGORITHM_AAR
                   ? "AAR, rho' = 1/2 (R_M R_D + I) rho (averaged "
                     "alternating reflections)"
                   : "CFA, rho' = P_M R_D rho (charge flipping)");
        if (result->cf_delta_mode == CF_DELTA_DYNAMIC)
            printf("  delta                 : dynamic, %.0f%% of the grid "
                   "flipped every cycle\n",
                   100.0 * result->cf_flip_fraction);
        else
            printf("  delta                 : static, %.3g sigma(rho)\n",
                   result->cf_k_delta);
        if (result->cf_free_lunch_count > 0)
            printf("  Free lunch            : %lu reflections beyond the "
                   "data, out to %.3f A, from the flipped density "
                   "(grid %lu x %lu x %lu)\n",
                   (unsigned long)result->cf_free_lunch_count,
                   result->cf_free_lunch_d,
                   (unsigned long)result->cf_free_lunch_grid[0],
                   (unsigned long)result->cf_free_lunch_grid[1],
                   (unsigned long)result->cf_free_lunch_grid[2]);
        else if (result->cf_free_lunch_requested)
            printf("  Free lunch            : off (no reflections between "
                   "the data limit and the requested resolution, or the "
                   "grid would be too large)\n");
        else
            printf("  Free lunch            : off\n");
    }
    printf("    %-22s", "");
    for (c = 0; c < DIRECT_APPROACHES; ++c)
        printf(" %22s", DM_NAMES[columns[c]]);
    printf("\n    %-22s", "Trials");
    for (c = 0; c < DIRECT_APPROACHES; ++c)
        printf(" %22lu", (unsigned long)a[columns[c]].trials);
    if (dual) {
        printf("\n    %-22s", "Stopped early");
        for (c = 0; c < DIRECT_APPROACHES; ++c)
            printf(" %22lu", (unsigned long)a[columns[c]].stopped);
    }
    if (cf) {
        printf("\n    %-22s", "Converged");
        for (c = 0; c < DIRECT_APPROACHES; ++c)
            printf(" %22lu", (unsigned long)a[columns[c]].converged);
    }
    printf("\n    %-22s", "Best trial");
    for (c = 0; c < DIRECT_APPROACHES; ++c)
        printf(" %22lu", (unsigned long)a[columns[c]].best_trial);
    printf("\n    %-22s", "Model peaks");
    for (c = 0; c < DIRECT_APPROACHES; ++c)
        if (columns[c] != DIRECT_APPROACH_RANDOM &&
            a[columns[c]].trials != 0)
            printf(" %22lu", (unsigned long)a[columns[c]].model_peaks);
        else
            printf(" %22s", "-");
    if (cf) {
        int aar = result->cf_algorithm == CF_ALGORITHM_AAR;

        printf("\n    %-22s", aar ? "R_CF" : "R_CF (lower better)");
        for (c = 0; c < DIRECT_APPROACHES; ++c)
            if (a[columns[c]].trials != 0)
                printf(" %22.4f", a[columns[c]].r_cf);
            else
                printf(" %22s", "-");
        printf("\n    %-22s", "Converged at cycle");
        for (c = 0; c < DIRECT_APPROACHES; ++c)
            if (a[columns[c]].trials != 0 && a[columns[c]].converged_cycle)
                printf(" %22lu", (unsigned long)a[columns[c]].converged_cycle);
            else
                printf(" %22s", "-");
        printf("\n    %-22s",
               aar ? "CC(|E|,|G|) (higher)" : "CC(|E|, |G|)");
        for (c = 0; c < DIRECT_APPROACHES; ++c)
            if (a[columns[c]].trials != 0)
                printf(" %22.4f", a[columns[c]].cc);
            else
                printf(" %22s", "-");
    }
    if (dual) {
        printf("\n    %-22s", "CC (higher better)");
        for (c = 0; c < DIRECT_APPROACHES; ++c)
            if (a[columns[c]].trials != 0)
                printf(" %22.4f", a[columns[c]].cc);
            else
                printf(" %22s", "-");
    }
    printf("\n    %-22s",
           dual || cf ? "R_alpha" : "R_alpha (lower better)");
    for (c = 0; c < DIRECT_APPROACHES; ++c)
        if (a[columns[c]].trials != 0)
            printf(" %22.4f", a[columns[c]].r_alpha);
        else
            printf(" %22s", "-");
    printf("\n    %-22s", "ABSFOM");
    for (c = 0; c < DIRECT_APPROACHES; ++c)
        if (a[columns[c]].trials != 0)
            printf(" %22.3f", a[columns[c]].abs_fom);
        else
            printf(" %22s", "-");
    printf("\n    %-22s", "Phases determined");
    for (c = 0; c < DIRECT_APPROACHES; ++c) {
        char cell[40];
        snprintf(cell, sizeof(cell), "%lu/%lu",
                 (unsigned long)a[columns[c]].phased,
                 (unsigned long)result->independent_count);
        printf(" %22s", a[columns[c]].trials != 0 ? cell : "-");
    }
    printf("\n    %-22s", "E-map peaks");
    for (c = 0; c < DIRECT_APPROACHES; ++c)
        printf(" %22lu", (unsigned long)a[columns[c]].peak_count);
    printf("\n    %-22s", "Time / s");
    for (c = 0; c < DIRECT_APPROACHES; ++c)
        printf(" %22.2f", a[columns[c]].seconds);
    printf("\n");
    if (a[DIRECT_APPROACH_PATTERSON].trials != 0)
        printf("  Superposition vector  : %.4f %.4f %.4f (best 2-image "
               "start)\n",
               a[DIRECT_APPROACH_PATTERSON].shift[0],
               a[DIRECT_APPROACH_PATTERSON].shift[1],
               a[DIRECT_APPROACH_PATTERSON].shift[2]);
    if (a[DIRECT_APPROACH_PATTERSON_IMAGE].trials != 0)
        printf("  Single image          : vector %.4f %.4f %.4f, inversion "
               "symmetry of the superposition about v/2: correlation %.3f\n",
               a[DIRECT_APPROACH_PATTERSON_IMAGE].shift[0],
               a[DIRECT_APPROACH_PATTERSON_IMAGE].shift[1],
               a[DIRECT_APPROACH_PATTERSON_IMAGE].shift[2],
               a[DIRECT_APPROACH_PATTERSON_IMAGE].inversion_correlation);
    for (p = 0; p < 3; ++p)
        if (result->agreement[p] >= 0.0)
            printf("  Agreement             : %s vs %s: phase correlation "
                   "%.3f (%s)\n",
                   DM_NAMES[DM_PAIRS[p][0]], DM_NAMES[DM_PAIRS[p][1]],
                   result->agreement[p],
                   result->agreement_enantiomorph[p] ? "inverted"
                                                     : "same hand");
    printf("  Best solution         : %s (%s)\n", DM_NAMES[result->best],
           cf     ? (result->cf_algorithm == CF_ALGORITHM_AAR
                         ? "highest CC of a converged trial"
                         : "lowest R_CF of a converged trial")
           : dual ? "highest CC"
                  : "lowest R_alpha");
    for (c = 0; c < DIRECT_APPROACHES; ++c)
        if (paths[columns[c]] != NULL && a[columns[c]].trials != 0)
            printf("  Written               : %s\n", paths[columns[c]]);
    fflush(stdout);
}

/*
 * Charge flipping works on every P1 reflection, weak ones included: one of
 * each Friedel pair (h > -h, as the independent strong reflections; an
 * unpaired reflection stands for itself), amplitude all_g (the mean of the
 * pair), F(000) and systematic absences left out.  Fills the cf_* fields of
 * w and the charge-flipping grid.  Returns 0 if out of memory.
 */
static int dm_cf_prepare(DmWork *w, const UnitCell *cell)
{
    HklIndex index;
    size_t i;

    w->cf_n = 0;
    w->cf_hkl = (int *)malloc(3 * w->all_n * sizeof(int));
    w->cf_amp = (double *)malloc(w->all_n * sizeof(double));
    w->cf_of_all = (size_t *)malloc(w->all_n * sizeof(size_t));
    w->cf_sign_all = (signed char *)calloc(w->all_n, 1);
    w->cf_of_indep = (size_t *)malloc(w->n_indep * sizeof(size_t));
    if (w->cf_hkl == NULL || w->cf_amp == NULL || w->cf_of_all == NULL ||
        w->cf_sign_all == NULL || w->cf_of_indep == NULL ||
        !hkl_index_init(&index, w->all_n))
        return 0;
    for (i = 0; i < w->all_n; ++i) {
        const int *h = &w->all_hkl[3 * i];
        uint32_t key;

        w->cf_of_all[i] = DM_NONE;
        if (w->all_g[i] > 0.0 && hkl_pack(h[0], h[1], h[2], &key))
            hkl_index_put(&index, key, i);
    }
    for (i = 0; i < w->all_n; ++i) {
        const int *h = &w->all_hkl[3 * i];
        int minus[3];
        size_t mate;
        int paired;

        if (!(w->all_g[i] > 0.0) || (h[0] == 0 && h[1] == 0 && h[2] == 0))
            continue;
        minus[0] = -h[0];
        minus[1] = -h[1];
        minus[2] = -h[2];
        paired = hkl_index_get(&index, minus[0], minus[1], minus[2], &mate);
        if (compare_hkl(h, minus) < 0 && paired)
            continue; /* listed with its mate */
        memcpy(&w->cf_hkl[3 * w->cf_n], h, 3 * sizeof(int));
        w->cf_amp[w->cf_n] =
            paired ? 0.5 * (w->all_g[i] + w->all_g[mate]) : w->all_g[i];
        w->cf_of_all[i] = w->cf_n;
        w->cf_sign_all[i] = 1;
        if (paired) {
            w->cf_of_all[mate] = w->cf_n;
            w->cf_sign_all[mate] = -1;
        }
        ++w->cf_n;
    }
    hkl_index_free(&index);
    for (i = 0; i < w->n_indep; ++i) {
        size_t all = w->all_of[w->indep[i]];

        /* a strong reflection always has an amplitude; its sign is +1 */
        w->cf_of_indep[i] = w->cf_sign_all[all] == 1 ? w->cf_of_all[all]
                                                     : DM_NONE;
        if (w->cf_of_indep[i] == DM_NONE)
            return 0;
    }
    charge_flipping_grid(cell, w->cf_hkl, w->cf_n, w->cf_grid);
    return 1;
}

/*
 * Charge flipping: the best trial replayed (the same start and seed, so
 * the same phases) to get the phases of every P1 reflection, weak ones
 * included, for the symmetry recovery: phase_all/known_all (full set).
 * With `steps` the replay is recorded.  Returns 0 on failure.
 */
static int dm_cf_full_phases(const DmWork *w,
                             const DirectMethodsOptions *options,
                             const UnitCell *cell,
                             const DirectMethodsApproach *best,
                             const char *key, const char *label,
                             StepWriter *steps, double *phase_all,
                             unsigned char *known_all)
{
    ChargeFlippingOptions co = options->charge_flipping;
    ChargeFlippingOutcome outcome;
    double *phi = (double *)calloc(w->cf_n, sizeof(double));
    unsigned char *known = (unsigned char *)calloc(w->cf_n, 1);
    char message[200];
    size_t i;

    if (phi == NULL || known == NULL) {
        free(phi);
        free(known);
        return 0;
    }
    for (i = 0; i < w->n_indep; ++i)
        if (best->start_known[i]) {
            phi[w->cf_of_indep[i]] = best->start_phi[i];
            known[w->cf_of_indep[i]] = 1;
        }
    co.seed = best->dual_space_seed;
    co.steps = steps;
    co.step_key = key;
    co.step_label = label;
    co.verbose = options->verbose;
    if (options->verbose)
        printf("  Best trial replayed (%s, trial %lu) for the phases of "
               "every reflection:\n",
               label, (unsigned long)best->best_trial);
    if (charge_flipping_run(cell, w->cf_hkl, w->cf_amp, w->cf_n, w->cf_grid,
                            &co, phi, known, &outcome, message,
                            sizeof(message)) != SOLUTION_STATUS_OK) {
        printf("  Charge-flipping replay failed: %s\n", message);
        free(phi);
        free(known);
        return 0;
    }
    for (i = 0; i < w->all_n; ++i) {
        size_t c = w->cf_of_all[i];

        known_all[i] = c != DM_NONE && known[c];
        phase_all[i] = known_all[i] ? w->cf_sign_all[i] * phi[c] : 0.0;
    }
    free(phi);
    free(known);
    return 1;
}

/* Starting phases of the starting set from point scatterers (peaks). */
static void dm_model_start(const DmWork *w, DmTrialState *t,
                           const PattersonPeak *peaks, size_t count)
{
    size_t i;
    size_t p;

    for (i = 0; i < w->n_start; ++i) {
        size_t index = w->start[i];
        const int *h = &w->hkl[3 * w->indep[index]];
        double re = 0.0;
        double im = 0.0;

        for (p = 0; p < count; ++p) {
            double weight =
                peaks[p].relative > 0.0 ? peaks[p].relative / 999.0 : 0.0;
            double angle = 2.0 * 3.14159265358979323846 *
                           (h[0] * peaks[p].u + h[1] * peaks[p].v +
                            h[2] * peaks[p].w);
            re += weight * cos(angle);
            im += weight * sin(angle);
        }
        t->phi[index] = atan2(im, re);
        t->known[index] = 1;
        t->weight[index] = 1.0;
    }
}

/*
 * Runs the direct-methods approaches on data->hkl (any merged or unmerged
 * reflections; a unit cell and the symmetry operations are needed):
 *   - Patterson (2 images): starting phases from all coinciding peaks of a
 *     Patterson superposition;
 *   - Patterson (1 image): the same superposition with its inversion
 *     symmetry about v/2 resolved, keeping one image
 *     (superposition_select_image);
 *   - random starts.
 * The E-map peaks of each approach's best trial are written as a .res file.
 * Release the result with direct_methods_result_free.
 */
SolutionStatus direct_methods_solve(const CrystalData *data,
                                    const DirectMethodsOptions *options,
                                    DirectMethodsResult *result,
                                    char *message, size_t message_capacity)
{
    static const char *const suffixes[DIRECT_APPROACHES] = {
        "_direct_patterson.res", "_direct_random.res",
        "_direct_patterson_image.res"};
    static const char *const keys[DIRECT_APPROACHES] = {
        "patterson", "random", "patterson_image"};
    DirectMethodsOptions defaults;
    HklData expanded;
    DmWork w;
    DmTrialState t;
    StepWriter steps; /* educational recording */
    char *paths[DIRECT_APPROACHES] = {NULL, NULL, NULL};
    const char *given[DIRECT_APPROACHES];
    SolutionStatus status;
    double clock_start;
    size_t i;
    int k;
    char text[320];

    memset(&steps, 0, sizeof(steps));
    if (data == NULL || result == NULL) {
        set_message(message, message_capacity,
                    "Crystal data and result must not be null.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    memset(result, 0, sizeof(*result));
    if (options == NULL) {
        direct_methods_options_init(&defaults);
        options = &defaults;
    }
    if (!(options->e_min >= 0.0) || !(options->start_fraction > 0.0) ||
        options->start_fraction > 1.0) {
        set_message(message, message_capacity,
                    "Invalid E limit or starting-set fraction.");
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }

    status = dm_prepare(data, options, &expanded, &w, message,
                        message_capacity);
    if (status != SOLUTION_STATUS_OK)
        return status;
    result->method = options->method;
    result->strong_count = w.n;
    result->e_exponent = options->e_exponent;
    result->assign_exponent = options->assign_exponent;
    result->independent_count = w.n_indep;
    result->start_count = w.n_start;
    result->pair_count = w.pair_count;
    result->atom_count = w.atom_count;
    result->hkl = (int *)malloc(3 * w.n * sizeof(int));
    result->e = (double *)malloc(w.n * sizeof(double));
    if (result->hkl == NULL || result->e == NULL ||
        !dm_state_init(&t, w.n_indep))
        goto out_of_memory;
    memcpy(result->hkl, w.hkl, 3 * w.n * sizeof(int));
    memcpy(result->e, w.e, w.n * sizeof(double));
    if (options->method == PHASING_DUAL_SPACE || options->direct_free_lunch) {
        /* the recycling (and the free lunch of direct methods) works on
           one reflection of each Friedel pair */
        w.ind_hkl = (int *)malloc(3 * w.n_indep * sizeof(int));
        w.ind_g0 = (double *)malloc(w.n_indep * sizeof(double));
        if (w.ind_hkl == NULL || w.ind_g0 == NULL)
            goto out_of_memory_state;
        for (i = 0; i < w.n_indep; ++i) {
            memcpy(&w.ind_hkl[3 * i], &w.hkl[3 * w.indep[i]], 3 * sizeof(int));
            w.ind_g0[i] = w.e[w.indep[i]];
        }
        dm_grid(&w, &data->structure.cell, w.grid);
    }
    if (options->method == PHASING_CHARGE_FLIPPING) {
        if (!dm_cf_prepare(&w, &data->structure.cell))
            goto out_of_memory_state;
        result->cf_count = w.cf_n;
        memcpy(result->cf_grid, w.cf_grid, sizeof(result->cf_grid));
        result->cf_algorithm = options->charge_flipping.algorithm;
        result->cf_delta_mode = options->charge_flipping.delta_mode;
        result->cf_k_delta = options->charge_flipping.k_delta;
        result->cf_flip_fraction = options->charge_flipping.flip_fraction;
        result->cf_free_lunch_requested = options->charge_flipping.free_lunch;
        if (!charge_flipping_free_lunch(
                &data->structure.cell, w.cf_hkl, w.cf_amp, w.cf_n, w.cf_grid,
                &options->charge_flipping, &result->cf_free_lunch_count,
                &result->cf_free_lunch_d, result->cf_free_lunch_grid))
            goto out_of_memory_state;
    }

    /* educational mode: record every step */
    if (options->steps_dir != NULL &&
        step_writer_open(&steps, options->steps_dir)) {
        char extra[900];
        int used;

        used = snprintf(extra, sizeof(extra),
                 "{\"e_min\": %.6g, \"strong\": %lu, \"independent\": %lu, "
                 "\"sigma2_pairs\": %lu, \"starting_set\": %lu, "
                 "\"atoms_in_cell\": %.6g, \"all_reflections\": %lu, "
                 "\"q_direct\": %.6g, \"q_assign\": %.6g",
                 options->e_min, (unsigned long)w.n,
                 (unsigned long)w.n_indep, (unsigned long)w.pair_count,
                 (unsigned long)w.n_start, w.atom_count,
                 (unsigned long)w.all_n, options->e_exponent,
                 options->assign_exponent);
        if (options->method == PHASING_CHARGE_FLIPPING)
            snprintf(extra + used, sizeof(extra) - (size_t)used,
                     ", \"phasing\": \"charge flipping\", "
                     "\"algorithm\": \"%s\", \"cycles\": %lu, "
                     "\"delta_mode\": \"%s\", \"k_delta\": %.6g, "
                     "\"flip_fraction\": %.6g, \"keep_f000\": %s, "
                     "\"flipped_reflections\": %lu, "
                     "\"grid\": [%lu, %lu, %lu], \"free_lunch\": %s, "
                     "\"free_lunch_reflections\": %lu, "
                     "\"free_lunch_d\": %.6g}",
                     charge_flipping_algorithm_name(
                         options->charge_flipping.algorithm),
                     (unsigned long)options->charge_flipping.cycles,
                     charge_flipping_delta_name(
                         options->charge_flipping.delta_mode),
                     options->charge_flipping.k_delta,
                     options->charge_flipping.flip_fraction,
                     options->charge_flipping.keep_f000 ? "true" : "false",
                     (unsigned long)w.cf_n, (unsigned long)w.cf_grid[0],
                     (unsigned long)w.cf_grid[1], (unsigned long)w.cf_grid[2],
                     result->cf_free_lunch_count ? "true" : "false",
                     (unsigned long)result->cf_free_lunch_count,
                     result->cf_free_lunch_d);
        else if (options->method == PHASING_DUAL_SPACE)
            snprintf(extra + used, sizeof(extra) - (size_t)used,
                     ", \"phasing\": \"dual space\", \"cycles\": %lu, "
                     "\"m\": %.6g, \"mask_interval\": %lu, "
                     "\"delete_interval\": %lu, "
                     "\"delete_fraction\": %.6g, \"mask_sigma\": %.6g, "
                     "\"min_distance\": %.6g, \"free_lunch\": %s, "
                     "\"free_lunch_d\": %.6g, \"free_lunch_factor\": %.6g, "
                     "\"free_lunch_weight\": %.6g, "
                     "\"stop_cycle\": %lu, \"stop_ratio\": %.6g}",
                     (unsigned long)options->dual_space.cycles,
                     options->dual_space.m,
                     (unsigned long)options->dual_space.mask_interval,
                     (unsigned long)options->dual_space.delete_interval,
                     options->dual_space.delete_fraction,
                     options->dual_space.mask_sigma,
                     options->dual_space.min_distance > 0.0
                         ? options->dual_space.min_distance
                         : 1.1,
                     options->dual_space.free_lunch ? "true" : "false",
                     options->dual_space.free_lunch_d,
                     options->dual_space.free_lunch_factor,
                     options->dual_space.free_lunch_weight,
                     (unsigned long)options->dual_space.stop_cycle,
                     options->dual_space.stop_ratio);
        else
            snprintf(extra + used, sizeof(extra) - (size_t)used,
                     ", \"phasing\": \"tangent formula\", "
                     "\"free_lunch\": %s, \"free_lunch_cycles\": %lu, "
                     "\"free_lunch_d\": %.6g, \"free_lunch_factor\": %.6g, "
                     "\"free_lunch_weight\": %.6g}",
                     options->direct_free_lunch ? "true" : "false",
                     (unsigned long)options->free_lunch_cycles,
                     options->dual_space.free_lunch_d,
                     options->dual_space.free_lunch_factor,
                     options->dual_space.free_lunch_weight);
        step_info(&steps, "strong_reflections",
                  "Normalized structure factors and strong reflections",
                  "The data are merged, expanded to P1 and normalized "
                  "(E-values). Reflections with |E| above the limit are "
                  "phased; Sigma-2 triplets h = k + (h-k) "
                  "among them link their phases, and the best-connected ones "
                  "form the starting set.",
                  extra);
    }
    for (k = 0; k < DIRECT_APPROACHES; ++k) {
        size_t trials = k == DIRECT_APPROACH_RANDOM ? options->random_trials
                                                    : options->patterson_starts;
        DirectMethodsApproach *a = &result->approach[k];

        a->trial_r_alpha =
            (double *)calloc(trials != 0 ? trials : 1, sizeof(double));
        a->phases = (double *)calloc(w.n, sizeof(double));
        a->known = (unsigned char *)calloc(w.n, 1);
        a->start_phi = (double *)calloc(w.n_indep, sizeof(double));
        a->start_known = (unsigned char *)calloc(w.n_indep, 1);
        if (a->trial_r_alpha == NULL || a->phases == NULL ||
            a->known == NULL || a->start_phi == NULL ||
            a->start_known == NULL)
            goto out_of_memory_state;
    }

    /* --- Patterson starts: both images, and one image --- */
    if (options->patterson_starts != 0) {
        PattersonMap patterson;
        char pmessage[256];

        if (patterson_map_compute(&expanded, &data->structure.cell, NULL,
                                  &patterson, pmessage, sizeof(pmessage)) ==
            SOLUTION_STATUS_OK) {
            if (steps.log != NULL) {
                PattersonPeak top[20];
                size_t n_top = patterson_map_find_peaks(&patterson, top, 20);

                step_map(&steps, "patterson", "Patterson map",
                         "Fourier synthesis with the intensities and no "
                         "phases. Its peaks are the vectors between atoms; "
                         "the origin peak is every atom with itself, and the "
                         "strong vectors join heavy atoms.",
                         "Patterson (interatomic vectors)", &patterson, top,
                         n_top, NULL);
            }
            if (!dm_patterson_trials(&w, &t, options, &data->structure.cell,
                                     result, &patterson,
                                     steps.log != NULL ? &steps : NULL)) {
                patterson_map_free(&patterson);
                goto out_of_memory_state;
            }
            patterson_map_free(&patterson);
        }
    }

    /* --- random starting phases, in parallel --- */
    clock_start = parallel_wall_time();
    if (!dm_random_trials(&w, &t, options, &data->structure.cell,
                          &result->approach[DIRECT_APPROACH_RANDOM]))
        goto out_of_memory_state;
    result->approach[DIRECT_APPROACH_RANDOM].seconds =
        (parallel_wall_time() - clock_start);
    dm_state_free(&t);

    /* best approach: the lowest R_alpha (tangent formula) or the highest
       CC (dual-space recycling) */
    result->best = -1;
    for (k = 0; k < DIRECT_APPROACHES; ++k)
        if (result->approach[k].trials != 0 &&
            (result->best < 0 ||
             result->approach[k].score <
                 result->approach[result->best].score))
            result->best = k;
    if (result->best < 0) {
        set_message(message, message_capacity,
                    "No direct-methods approach could be run (no Patterson "
                    "superposition and no random trials).");
        hkl_data_free(&expanded);
        dm_work_free(&w);
        step_writer_close(&steps);
        direct_methods_result_free(result);
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    }
    for (k = 0; k < 3; ++k) {
        const DirectMethodsApproach *x = &result->approach[DM_PAIRS[k][0]];
        const DirectMethodsApproach *y = &result->approach[DM_PAIRS[k][1]];

        result->agreement[k] = -1.0;
        if (x->trials != 0 && y->trials != 0)
            result->agreement[k] = dm_phase_agreement(
                &w, x->phases, x->known, y->phases, y->known,
                result->agreement_shift[k], &result->agreement_enantiomorph[k]);
    }

    /* educational mode, intrinsic phasing: the best trial of the best
       approach replayed (same start, same random deletions) with every
       mask cycle recorded */
    if (options->method == PHASING_DUAL_SPACE && steps.log != NULL) {
        const DirectMethodsApproach *b = &result->approach[result->best];
        DualSpaceOptions ds = options->dual_space;
        double *phi = (double *)malloc(w.n_indep * sizeof(double));
        unsigned char *known = (unsigned char *)malloc(w.n_indep);
        char dmessage[200];

        if (phi == NULL || known == NULL) {
            free(phi);
            free(known);
            goto out_of_memory;
        }
        memcpy(phi, b->start_phi, w.n_indep * sizeof(double));
        memcpy(known, b->start_known, w.n_indep);
        ds.atoms_in_cell = w.atom_count;
        ds.seed = b->dual_space_seed;
        ds.steps = &steps;
        ds.step_key = keys[result->best];
        ds.step_label = DM_NAMES[result->best];
        ds.verbose = options->verbose;
        if (options->verbose)
            printf("  Best trial replayed (%s, trial %lu):\n",
                   DM_NAMES[result->best], (unsigned long)b->best_trial);
        dual_space_recycle(&data->structure.cell, w.ind_hkl, w.ind_g0,
                           w.n_indep, w.grid, &ds, phi, known, NULL, dmessage,
                           sizeof(dmessage));
        free(phi);
        free(known);
    }

    /* E-maps, peaks and .res files */
    given[DIRECT_APPROACH_PATTERSON] = options->patterson_res_path;
    given[DIRECT_APPROACH_RANDOM] = options->random_res_path;
    given[DIRECT_APPROACH_PATTERSON_IMAGE] = options->image_res_path;
    for (k = 0; k < DIRECT_APPROACHES; ++k) {
        paths[k] = given[k] != NULL
                       ? copy_string(given[k])
                       : derive_output_path(data->hkl.source_path,
                                            data->structure.source_path,
                                            suffixes[k]);
        if (paths[k] == NULL)
            goto out_of_memory;
    }
    for (k = 0; k < DIRECT_APPROACHES; ++k) {
        if (result->approach[k].trials == 0)
            continue;
        status = dm_finish_approach(&w, data, &result->approach[k], paths[k],
                                    DM_NAMES[k], keys[k],
                                    steps.log != NULL ? &steps : NULL,
                                    options->method);
        if (status != SOLUTION_STATUS_OK) {
            snprintf(text, sizeof(text), "Cannot write '%s'.", paths[k]);
            set_message(message, message_capacity, text);
            for (k = 0; k < DIRECT_APPROACHES; ++k)
                free(paths[k]);
            hkl_data_free(&expanded);
            dm_work_free(&w);
            step_writer_close(&steps);
            direct_methods_result_free(result);
            return status;
        }
    }
    dm_print_summary(result, (const char *const *)paths);
    for (k = 0; k < DIRECT_APPROACHES; ++k)
        free(paths[k]);

    /* the best solution in the space group */
    {
        SymmetryRecoveryOptions so;
        char *res_path = options->symmetry_res_path != NULL
                             ? copy_string(options->symmetry_res_path)
                             : derive_output_path(data->hkl.source_path,
                                                  data->structure.source_path,
                                                  "_solved.res");
        char smessage[256];
        char title[160];

        if (res_path == NULL)
            goto out_of_memory;
        symmetry_recovery_options_init(&so);
        so.atom_count = w.atom_count;
        so.density_cycles = options->density_cycles;
        so.verbose = 1;
        so.res_path = res_path;
        snprintf(title, sizeof(title),
                 "%s solution (%s start) in the space group",
                 options->method == PHASING_CHARGE_FLIPPING
                     ? "Charge flipping"
                 : options->method == PHASING_DUAL_SPACE ? "Intrinsic phasing"
                                                         : "Direct methods",
                 DM_NAMES[result->best]);
        so.title = title;
        so.steps = steps.log != NULL ? &steps : NULL;
        /* the full P1 set: the best phases on the strong reflections, the
           weak ones unphased (density modification can phase them) */
        {
            double *phase_all = (double *)calloc(w.all_n, sizeof(double));
            unsigned char *known_all = (unsigned char *)calloc(w.all_n, 1);
            const DirectMethodsApproach *best = &result->approach[result->best];

            if (phase_all == NULL || known_all == NULL) {
                free(phase_all);
                free(known_all);
                free(res_path);
                goto out_of_memory;
            }
            for (i = 0; i < w.n; ++i) {
                phase_all[w.all_of[i]] = best->phases[i];
                known_all[w.all_of[i]] = best->known[i];
            }
            /* charge flipping phased the weak reflections too: all of its
               phases go to the symmetry recovery */
            if (options->method == PHASING_CHARGE_FLIPPING)
                dm_cf_full_phases(&w, options, &data->structure.cell, best,
                                  keys[result->best], DM_NAMES[result->best],
                                  steps.log != NULL ? &steps : NULL,
                                  phase_all, known_all);
            /* direct methods: the free lunch before the density
               modification of the symmetry recovery */
            if (options->method == PHASING_TANGENT &&
                options->direct_free_lunch && w.ind_hkl != NULL) {
                double *fl_phase = (double *)malloc(w.n * sizeof(double));
                unsigned char *fl_known = (unsigned char *)malloc(w.n);

                if (fl_phase != NULL && fl_known != NULL &&
                    dm_direct_free_lunch(&w, options, &data->structure.cell,
                                         best,
                                         steps.log != NULL ? &steps : NULL,
                                         result, fl_phase, fl_known))
                    for (i = 0; i < w.n; ++i) {
                        phase_all[w.all_of[i]] = fl_phase[i];
                        known_all[w.all_of[i]] = fl_known[i];
                    }
                free(fl_phase);
                free(fl_known);
            }
            result->symmetry_recovered =
                symmetry_recover(&data->structure, w.all_hkl, w.all_e,
                                 phase_all, known_all, w.all_n, &so,
                                 &result->symmetry, smessage,
                                 sizeof(smessage)) == SOLUTION_STATUS_OK;
            free(phase_all);
            free(known_all);
        }
        if (!result->symmetry_recovered)
            printf("  Symmetry recovery failed: %s\n", smessage);

        /* verbose: keep the peaks from before the atom assignment */
        if (result->symmetry_recovered && options->verbose)
            dm_keep_peaks_res(res_path);

        /* atom types, then the solution .res with the labelled atoms */
        if (result->symmetry_recovered && result->symmetry.peak_count != 0) {
            AtomAssignmentOptions ao;

            atom_assignment_options_init(&ao);
            if (options->similarity > 0.0)
                ao.similarity = options->similarity;
            ao.verbose = 1;
            result->atoms_assigned =
                assign_atoms(&data->structure, result->symmetry.peaks,
                             result->symmetry.peak_count, &ao,
                             &result->atoms, smessage, sizeof(smessage)) ==
                SOLUTION_STATUS_OK;
            if (result->atoms_assigned) {
                char remark[200];
                char refined[200];
                char checked[240];
                const char *remarks[6];
                size_t nr;

                if (steps.log != NULL) {
                    char extra[512];

                    snprintf(extra, sizeof(extra),
                             "{\"method\": \"%s\", \"scale\": %.6g, "
                             "\"exponent\": %.4g, \"k\": %.6g, "
                             "\"reference_z\": %d, \"reference_element\": "
                             "\"%s\", \"options_tried\": %lu, "
                             "\"heavy\": %lu, \"unlisted\": %lu, "
                             "\"heavy_ratio\": %.4g, "
                             "\"reference_peaks\": %lu, \"dropped\": %lu, "
                             "\"similarity\": %.6g}",
                             atom_assignment_method_name(result->atoms.method),
                             result->atoms.scale, result->atoms.exponent,
                             result->atoms.k, result->atoms.reference_z,
                             element_symbol_from_number(
                                 result->atoms.reference_z),
                             (unsigned long)result->atoms.options_tried,
                             (unsigned long)result->atoms.heavy_count,
                             (unsigned long)result->atoms.unlisted_count,
                             ao.heavy_ratio,
                             (unsigned long)result->atoms.reference_count,
                             (unsigned long)result->atoms.dropped_count,
                             ao.similarity);
                    step_peaks(&steps, "atoms", "Atom identification",
                               "A group of peaks recognised by its geometry "
                               "(a carbon network, a boron cage, oxyanion "
                               "oxygens; failing those, the highest peak, "
                               "tried as each listed element) anchors the "
                               "proportionality integral = k Z^p, with p "
                               "fitted. Light peaks get the nearest listed "
                               "element; heavy ones the best combination in "
                               "which a smaller integral never gets a heavier "
                               "element and an estimated Z about half as "
                               "large gets a lighter one, the user's "
                               "elements first. Value = integrated density; "
                               "element null = left as a Q-peak.",
                               "space group", result->symmetry.peaks,
                               result->symmetry.peak_count,
                               result->atoms.element, extra);
                }
                /* least-squares refinement and the Uiso check of the
                   elements end the atom identification */
                if (options->refine_rounds > 0)
                    result->refined = dm_refine_atoms(
                        data, options, &result->symmetry.peaks,
                        &result->symmetry.peak_count, &result->atoms,
                        &result->refinement,
                        steps.log != NULL ? &steps : NULL);
                snprintf(remark, sizeof(remark),
                         "Atom types: scale from %s (%lu peaks, %s), "
                         "integral = %.4g x Z^%.2f (0.7 A sphere).",
                         atom_assignment_method_name(result->atoms.method),
                         (unsigned long)result->atoms.reference_count,
                         element_symbol_from_number(
                             result->atoms.reference_z),
                         result->atoms.k, result->atoms.exponent);
                remarks[0] = options->method == PHASING_CHARGE_FLIPPING
                                 ? "Written by JardIN (charge flipping, "
                                   "symmetry recovered, atoms identified, "
                                   "structure built)"
                             : options->method == PHASING_DUAL_SPACE
                                 ? "Written by JardIN (intrinsic phasing, "
                                   "symmetry recovered, atoms identified, "
                                   "structure built)"
                                 : "Written by JardIN (direct methods, "
                                   "symmetry recovered, atoms identified, "
                                   "structure built)";
                remarks[1] = remark;
                nr = 2;
                if (result->refined) {
                    snprintf(refined, sizeof(refined),
                             "Refined (x y z Uiso, %lu rounds, %lu cycles): "
                             "R1 %.4f, wR2 %.4f; Uiso check: %lu heavier, "
                             "%lu lighter.",
                             (unsigned long)result->refinement.rounds,
                             (unsigned long)result->refinement.cycles,
                             result->refinement.r1, result->refinement.wr2,
                             (unsigned long)result->refinement.heavier,
                             (unsigned long)result->refinement.lighter);
                    remarks[nr++] = refined;
                }
                {
                    /* atoms moved to the images that join them up */
                    int standard = 0;
                    PattersonPeak *placed = dm_build_structure(
                        &data->structure, result->symmetry.peaks,
                        result->symmetry.peak_count, &result->atoms,
                        steps.log != NULL ? &steps : NULL, &standard);

                    /* optional: geometry and element types (SHELXT) */
                    if (dm_check_chemistry(
                            &data->structure,
                            placed != NULL ? placed : result->symmetry.peaks,
                            result->symmetry.peak_count, &result->atoms,
                            result->refined,
                            steps.log != NULL ? &steps : NULL,
                            placed != NULL && standard
                                ? "space group (standard origin)"
                                : "space group",
                            checked, sizeof(checked)))
                        remarks[nr++] = checked;
                    remarks[nr++] = "Unassigned peaks follow as Q-peaks.";
                    remarks[nr] = NULL;
                    if (write_atoms_res(res_path, &data->structure,
                                        placed != NULL
                                            ? placed
                                            : result->symmetry.peaks,
                                        &result->atoms, title,
                                        remarks) == SOLUTION_STATUS_OK)
                        printf("  Written               : %s (atoms)\n",
                               res_path);
                    free(placed);
                }
            } else {
                printf("  Atom identification failed: %s\n", smessage);
            }
        }
        free(res_path);
    }

    if (options->method == PHASING_CHARGE_FLIPPING)
        snprintf(text, sizeof(text),
                 "Charge flipping (%s): %lu reflections (%lu strong), "
                 "starting set %lu; best: %s (R %.4f, %s).",
                 charge_flipping_algorithm_name(
                     options->charge_flipping.algorithm),
                 (unsigned long)w.cf_n, (unsigned long)w.n,
                 (unsigned long)w.n_start, DM_NAMES[result->best],
                 result->approach[result->best].r_cf,
                 result->approach[result->best].converged_cycle
                     ? "converged"
                     : "not converged");
    else if (options->method == PHASING_DUAL_SPACE)
        snprintf(text, sizeof(text),
                 "Intrinsic phasing: %lu strong reflections, starting set "
                 "%lu; best: %s (CC %.4f).",
                 (unsigned long)w.n, (unsigned long)w.n_start,
                 DM_NAMES[result->best], result->approach[result->best].cc);
    else
        snprintf(text, sizeof(text),
                 "Direct methods: %lu strong reflections, starting set %lu; "
                 "best: %s (R_alpha %.4f).",
                 (unsigned long)w.n, (unsigned long)w.n_start,
                 DM_NAMES[result->best],
                 result->approach[result->best].r_alpha);
    set_message(message, message_capacity, text);
    step_writer_close(&steps);
    hkl_data_free(&expanded);
    dm_work_free(&w);
    return SOLUTION_STATUS_OK;

out_of_memory_state:
    dm_state_free(&t);
out_of_memory:
    step_writer_close(&steps);
    for (k = 0; k < DIRECT_APPROACHES; ++k)
        free(paths[k]);
    hkl_data_free(&expanded);
    dm_work_free(&w);
    direct_methods_result_free(result);
    set_message(message, message_capacity,
                "Out of memory during direct methods.");
    return SOLUTION_STATUS_OUT_OF_MEMORY;
}

/*
 * Phase correlation (0..1) of an approach's best phases with reference
 * phases given per strong reflection (result->hkl order), maximized over
 * the origin shift and the enantiomorph.  For testing against a known
 * structure.
 */
double direct_methods_agreement(const DirectMethodsResult *result,
                                int approach, const double *reference,
                                double shift[3], int *enantiomorph)
{
    DmWork w;
    unsigned char *all;
    double value;

    if (result == NULL || reference == NULL || approach < 0 ||
        approach >= DIRECT_APPROACHES ||
        result->approach[approach].phases == NULL ||
        result->approach[approach].trials == 0)
        return 0.0;
    memset(&w, 0, sizeof(w));
    w.n = result->strong_count;
    w.hkl = result->hkl;
    w.e = result->e;
    all = (unsigned char *)malloc(w.n);
    if (all == NULL)
        return 0.0;
    memset(all, 1, w.n);
    value = dm_phase_agreement(&w, result->approach[approach].phases,
                               result->approach[approach].known, reference,
                               all, shift, enantiomorph);
    free(all);
    return value;
}

static SolutionStatus dm_run_for_ffi(
    DirectMethodsOptions *o, const CrystalData *data, int verbose,
    double e_min, double start_fraction, size_t random_trials,
    size_t patterson_starts, uint64_t seed, const char *patterson_res_path,
    const char *random_res_path, const char *image_res_path,
    const char *symmetry_res_path, size_t density_cycles, double similarity,
    double q_direct, double q_assign, const char *steps_dir, size_t threads,
    int refine_rounds, int refine_full_matrix, size_t refine_cycles,
    int *best, int *symmetry_recovered, char *message,
    size_t message_capacity);

/*
 * ctypes-friendly wrapper.  `best` (may be NULL) receives the approach with
 * the lowest R_alpha: 0 Patterson (2 images), 1 random starts, 2 Patterson
 * (1 image).  The best solution is then placed in the space group and
 * written to `symmetry_res_path` (NULL: <hkl>_solved.res);
 * `symmetry_recovered` (may be NULL) tells whether that worked.
 * free_lunch != 0 improves the best solution with the free lunch before
 * symmetry recovery: `free_lunch_cycles` (0: 10) cycles, extension to
 * `free_lunch_d` A (<= 0: d_min / 1.25), weight `free_lunch_weight`
 * (<= 0: 0.5); see dm_direct_free_lunch.  `refine_rounds` rounds of
 * least-squares refinement and Uiso element check end the atom
 * identification (< 0: 4; 0: none); refine_full_matrix != 0 refines with
 * the full normal matrix instead of the gradient method (blocks per atom);
 * `refine_cycles` least-squares cycles per round (0: 12 gradient, 6 full
 * matrix).
 */
SolutionStatus crystal_data_direct_methods(
    const CrystalData *data, int verbose, double e_min, double start_fraction,
    size_t random_trials, size_t patterson_starts, uint64_t seed,
    const char *patterson_res_path, const char *random_res_path,
    const char *image_res_path, const char *symmetry_res_path,
    size_t density_cycles, double similarity, double q_direct,
    double q_assign, const char *steps_dir, int free_lunch,
    size_t free_lunch_cycles, double free_lunch_d, double free_lunch_weight,
    size_t threads, int refine_rounds, int refine_full_matrix,
    size_t refine_cycles, int *best, int *symmetry_recovered, char *message,
    size_t message_capacity)
{
    DirectMethodsOptions options;

    direct_methods_options_init(&options);
    options.direct_free_lunch = free_lunch != 0;
    if (free_lunch_cycles > 0)
        options.free_lunch_cycles = free_lunch_cycles;
    options.dual_space.free_lunch_d = free_lunch_d > 0.0 ? free_lunch_d : 0.0;
    if (free_lunch_weight > 0.0)
        options.dual_space.free_lunch_weight = free_lunch_weight;
    return dm_run_for_ffi(&options, data, verbose, e_min, start_fraction,
                          random_trials, patterson_starts, seed,
                          patterson_res_path, random_res_path, image_res_path,
                          symmetry_res_path, density_cycles, similarity,
                          q_direct, q_assign, steps_dir, threads,
                          refine_rounds, refine_full_matrix,
                          refine_cycles, best, symmetry_recovered, message,
                          message_capacity);
}

/*
 * ctypes-friendly intrinsic phasing: the same starts, outputs and settings
 * as crystal_data_direct_methods, the tangent formula replaced by dual-space
 * recycling (see dual_space_recycle): `cycles` cycles of m G0 - (m-1) Gc,
 * a peak mask every `mask_interval` cycles, every `delete_interval` cycles
 * with `delete_fraction` of its peaks randomly deleted (all kept in the
 * last cycle), Gaussians of `mask_sigma` A.  Values <= 0 (fraction < 0)
 * keep the defaults (30, 3, 1, 3, 0.10, 0.5); q_direct outside 0..1 gives
 * G0 = E^0.5 F^0.5 (q = 0.5); delete_interval 0 keeps 3 as
 * well (use delete_fraction 0 to never delete).  A trial stops at cycle
 * `stop_cycle` (0: never) when its CC is below `stop_ratio` (<= 0: 0.8)
 * times the best CC of the earlier trials at that cycle; the first 6
 * trials always run to the end.  free_lunch != 0 adds the reflections
 * beyond the data out to `free_lunch_d` A (<= 0: d_min / 1.25) to every
 * synthesis, with model amplitudes times `free_lunch_weight` (<= 0: 0.5).
 * `best` is the approach with the highest CC.
 */
SolutionStatus crystal_data_intrinsic_phasing(
    const CrystalData *data, int verbose, double e_min, double start_fraction,
    size_t random_trials, size_t patterson_starts, uint64_t seed,
    const char *patterson_res_path, const char *random_res_path,
    const char *image_res_path, const char *symmetry_res_path,
    size_t density_cycles, double similarity, double q_direct,
    double q_assign, const char *steps_dir, size_t cycles, double m,
    size_t mask_interval, size_t delete_interval, double delete_fraction,
    double mask_sigma, size_t stop_cycle, double stop_ratio,
    int free_lunch, double free_lunch_d, double free_lunch_weight,
    size_t threads, int refine_rounds, int refine_full_matrix,
    size_t refine_cycles, int *best, int *symmetry_recovered, char *message,
    size_t message_capacity)
{
    DirectMethodsOptions options;

    direct_methods_options_init(&options);
    options.method = PHASING_DUAL_SPACE;
    options.e_exponent = 0.5; /* G0 = E^0.5 F^0.5 unless q_direct is given */
    if (cycles > 0)
        options.dual_space.cycles = cycles;
    if (m > 0.0)
        options.dual_space.m = m;
    if (mask_interval > 0)
        options.dual_space.mask_interval = mask_interval;
    if (delete_interval > 0)
        options.dual_space.delete_interval = delete_interval;
    if (delete_fraction >= 0.0 && delete_fraction < 1.0)
        options.dual_space.delete_fraction = delete_fraction;
    if (mask_sigma > 0.0)
        options.dual_space.mask_sigma = mask_sigma;
    options.dual_space.stop_cycle = stop_cycle; /* 0: never stop early */
    if (stop_ratio > 0.0)
        options.dual_space.stop_ratio = stop_ratio;
    options.dual_space.free_lunch = free_lunch != 0;
    options.dual_space.free_lunch_d = free_lunch_d > 0.0 ? free_lunch_d : 0.0;
    if (free_lunch_weight > 0.0)
        options.dual_space.free_lunch_weight = free_lunch_weight;
    return dm_run_for_ffi(&options, data, verbose, e_min, start_fraction,
                          random_trials, patterson_starts, seed,
                          patterson_res_path, random_res_path, image_res_path,
                          symmetry_res_path, density_cycles, similarity,
                          q_direct, q_assign, steps_dir, threads,
                          refine_rounds, refine_full_matrix,
                          refine_cycles, best, symmetry_recovered, message,
                          message_capacity);
}

/*
 * ctypes-friendly charge flipping: the same starts, outputs and settings as
 * crystal_data_direct_methods, the tangent formula replaced by the
 * charge-flipping algorithm on every P1 reflection (see
 * charge_flipping_run): at most `cycles` cycles per trial (0: 500), ended
 * a little after convergence.  delta_mode 0 static, delta = k_delta x
 * sigma(rho) (<= 0: 1.1); 1 dynamic, delta chosen every cycle so that
 * `flip_fraction` of the grid is flipped (outside (0, 1): 0.85).  The
 * amplitudes are E^q |F|^(1-q), q = q_direct (outside 0..1: 0.5).
 * algorithm 0: CFA, rho' = P_M R_D rho; 1: AAR, rho' = 1/2 (R_M R_D + I)
 * rho (Palatinus 2013, eq. 22).
 * free_lunch != 0 adds the reflections beyond the data out to free_lunch_d
 * A (<= 0: d_min / 1.25), their amplitudes from the flipped density scaled
 * to free_lunch_weight (<= 0: 0.5) x the rms outer-shell amplitude.
 * `best` is the approach whose best trial converged with the lowest R.
 */
SolutionStatus crystal_data_charge_flipping(
    const CrystalData *data, int verbose, double e_min, double start_fraction,
    size_t random_trials, size_t patterson_starts, uint64_t seed,
    const char *patterson_res_path, const char *random_res_path,
    const char *image_res_path, const char *symmetry_res_path,
    size_t density_cycles, double similarity, double q_direct,
    double q_assign, const char *steps_dir, size_t cycles, int algorithm,
    int delta_mode, double k_delta, double flip_fraction, int free_lunch,
    double free_lunch_d,
    double free_lunch_weight, size_t threads, int refine_rounds,
    int refine_full_matrix, size_t refine_cycles, int *best,
    int *symmetry_recovered, char *message, size_t message_capacity)
{
    DirectMethodsOptions options;

    direct_methods_options_init(&options);
    options.method = PHASING_CHARGE_FLIPPING;
    if (algorithm == CF_ALGORITHM_CFA || algorithm == CF_ALGORITHM_AAR)
        options.charge_flipping.algorithm = algorithm;
    options.charge_flipping.free_lunch = free_lunch != 0;
    if (free_lunch_d > 0.0)
        options.charge_flipping.free_lunch_d = free_lunch_d;
    if (free_lunch_weight > 0.0)
        options.charge_flipping.free_lunch_weight = free_lunch_weight;
    options.e_exponent = 0.5; /* E^0.5 F^0.5 unless q_direct is given */
    if (cycles > 0)
        options.charge_flipping.cycles = cycles;
    if (delta_mode == CF_DELTA_STATIC || delta_mode == CF_DELTA_DYNAMIC)
        options.charge_flipping.delta_mode = delta_mode;
    if (k_delta > 0.0)
        options.charge_flipping.k_delta = k_delta;
    if (flip_fraction > 0.0 && flip_fraction < 1.0)
        options.charge_flipping.flip_fraction = flip_fraction;
    return dm_run_for_ffi(&options, data, verbose, e_min, start_fraction,
                          random_trials, patterson_starts, seed,
                          patterson_res_path, random_res_path, image_res_path,
                          symmetry_res_path, density_cycles, similarity,
                          q_direct, q_assign, steps_dir, threads,
                          refine_rounds, refine_full_matrix,
                          refine_cycles, best, symmetry_recovered, message,
                          message_capacity);
}

/* The settings shared by all ctypes wrappers, then the solution. */
static SolutionStatus dm_run_for_ffi(
    DirectMethodsOptions *o, const CrystalData *data, int verbose,
    double e_min, double start_fraction, size_t random_trials,
    size_t patterson_starts, uint64_t seed, const char *patterson_res_path,
    const char *random_res_path, const char *image_res_path,
    const char *symmetry_res_path, size_t density_cycles, double similarity,
    double q_direct, double q_assign, const char *steps_dir, size_t threads,
    int refine_rounds, int refine_full_matrix, size_t refine_cycles,
    int *best, int *symmetry_recovered, char *message,
    size_t message_capacity)
{
    DirectMethodsOptions options = *o;
    DirectMethodsResult result;
    SolutionStatus status;

    options.verbose = verbose;
    if (e_min > 0.0)
        options.e_min = e_min;
    if (start_fraction > 0.0)
        options.start_fraction = start_fraction;
    options.random_trials = random_trials;
    options.patterson_starts = patterson_starts;
    options.seed = seed;
    options.patterson_res_path = patterson_res_path;
    options.random_res_path = random_res_path;
    options.image_res_path = image_res_path;
    options.symmetry_res_path = symmetry_res_path;
    options.density_cycles = density_cycles;
    options.similarity = similarity;
    if (q_direct >= 0.0 && q_direct <= 1.0)
        options.e_exponent = q_direct;
    if (q_assign >= 0.0 && q_assign <= 1.0)
        options.assign_exponent = q_assign;
    options.steps_dir = steps_dir;
    if (threads > 0)
        options.threads = threads;
    if (refine_rounds >= 0) /* < 0: the default (4) */
        options.refine_rounds = (size_t)refine_rounds;
    options.refine_full_matrix = refine_full_matrix != 0;
    options.refine_cycles = refine_cycles; /* 0: the mode's default */
    status = direct_methods_solve(data, &options, &result, message,
                                  message_capacity);
    if (status == SOLUTION_STATUS_OK && best != NULL)
        *best = result.best;
    if (status == SOLUTION_STATUS_OK && symmetry_recovered != NULL)
        *symmetry_recovered = result.symmetry_recovered;
    if (status == SOLUTION_STATUS_OK)
        direct_methods_result_free(&result);
    return status;
}

static SolutionStatus validate_crystal_data(const CrystalData *data,
                                            SolutionResult *result)
{
    size_t i;

    if (data == NULL || result == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    if (data->hkl.reflection_count == 0) {
        result->status = SOLUTION_STATUS_NO_REFLECTIONS;
        snprintf(result->message, sizeof(result->message),
                 "No HKL reflections were supplied.");
        return result->status;
    }
    for (i = 0; i < data->hkl.reflection_count; ++i) {
        if (data->hkl.reflections[i].value_count != data->hkl.column_count &&
            data->hkl.column_count != 0) {
            result->status = SOLUTION_STATUS_INVALID_ARGUMENT;
            snprintf(result->message, sizeof(result->message),
                     "Reflection %lu does not match the HKL column count.",
                     (unsigned long)i);
            return result->status;
        }
    }
    return SOLUTION_STATUS_OK;
}

/* Direct methods with default options (see direct_methods_solve). */
SolutionStatus direct_method_run(const CrystalData *data,
                                 SolutionResult *result)
{
    DirectMethodsResult solution;
    SolutionStatus status;

    if (result == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    memset(result, 0, sizeof(*result));
    status = validate_crystal_data(data, result);
    if (status != SOLUTION_STATUS_OK)
        return status;
    status = direct_methods_solve(data, NULL, &solution, result->message,
                                  sizeof(result->message));
    if (status == SOLUTION_STATUS_OK)
        direct_methods_result_free(&solution);
    result->status = status;
    return status;
}

/* Intrinsic phasing with default options (dual-space recycling). */
SolutionStatus intrinsic_phasing_run(const CrystalData *data,
                                     SolutionResult *result)
{
    DirectMethodsOptions options;
    DirectMethodsResult solution;
    SolutionStatus status;

    if (result == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    memset(result, 0, sizeof(*result));
    status = validate_crystal_data(data, result);
    if (status != SOLUTION_STATUS_OK)
        return status;
    direct_methods_options_init(&options);
    options.method = PHASING_DUAL_SPACE;
    options.e_exponent = 0.5; /* G0 = E^0.5 F^0.5 */
    status = direct_methods_solve(data, &options, &solution, result->message,
                                  sizeof(result->message));
    if (status == SOLUTION_STATUS_OK)
        direct_methods_result_free(&solution);
    result->status = status;
    return status;
}

/* Charge flipping with default options (static delta). */
SolutionStatus charge_flipping_solution_run(const CrystalData *data,
                                            SolutionResult *result)
{
    DirectMethodsOptions options;
    DirectMethodsResult solution;
    SolutionStatus status;

    if (result == NULL)
        return SOLUTION_STATUS_INVALID_ARGUMENT;
    memset(result, 0, sizeof(*result));
    status = validate_crystal_data(data, result);
    if (status != SOLUTION_STATUS_OK)
        return status;
    direct_methods_options_init(&options);
    options.method = PHASING_CHARGE_FLIPPING;
    status = direct_methods_solve(data, &options, &solution, result->message,
                                  sizeof(result->message));
    if (status == SOLUTION_STATUS_OK)
        direct_methods_result_free(&solution);
    result->status = status;
    return status;
}

SolutionStatus solution_run_charge_flipping(const CrystalData *data,
                                            char *message,
                                            size_t message_capacity)
{
    SolutionResult result;
    SolutionStatus status = charge_flipping_solution_run(data, &result);

    if (message != NULL && message_capacity != 0)
        snprintf(message, message_capacity, "%s", result.message);
    return status;
}

SolutionStatus solution_run_direct(const CrystalData *data, char *message,
                                   size_t message_capacity)
{
    SolutionResult result;
    SolutionStatus status = direct_method_run(data, &result);

    if (message != NULL && message_capacity != 0)
        snprintf(message, message_capacity, "%s", result.message);
    return status;
}

SolutionStatus solution_run_intrinsic_phasing(const CrystalData *data,
                                              char *message,
                                              size_t message_capacity)
{
    SolutionResult result;
    SolutionStatus status = intrinsic_phasing_run(data, &result);

    if (message != NULL && message_capacity != 0)
        snprintf(message, message_capacity, "%s", result.message);
    return status;
}

const char *solution_status_string(SolutionStatus status)
{
    switch (status) {
    case SOLUTION_STATUS_OK:
        return "ok";
    case SOLUTION_STATUS_INVALID_ARGUMENT:
        return "invalid argument";
    case SOLUTION_STATUS_OUT_OF_MEMORY:
        return "out of memory";
    case SOLUTION_STATUS_NO_REFLECTIONS:
        return "no reflections";
    case SOLUTION_STATUS_NOT_IMPLEMENTED:
        return "method not implemented";
    default:
        return "unknown status";
    }
}
