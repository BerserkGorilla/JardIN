/*
 * educational.c - record every step of a structure solution for teaching.
 *
 * With a StepWriter open, each step writes
 *   - its 3-D map, if it has one, as <NN>_<name>.ccp4 (CCP4/MRC, P1, whole
 *     cell) in the steps directory, and
 *   - one JSON line in steps.jsonl: step number, name, title, explanation,
 *     coordinate frame, map file, grid, cell and statistics, peaks or atoms,
 *     and step-specific values.
 * main.py compresses the maps (.ccp4.gz) and turns steps.jsonl into
 * steps.json for the educational GUI.  Every function does nothing when the
 * writer is NULL or not open, so callers can always pass it.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "jardin.h"

int step_writer_open(StepWriter *writer, const char *directory)
{
    char *path;
    size_t n;

    if (writer == NULL)
        return 0;
    memset(writer, 0, sizeof(*writer));
    if (directory == NULL || *directory == '\0')
        return 0;
    writer->directory = copy_string(directory);
    if (writer->directory == NULL)
        return 0;
    n = strlen(directory) + 16;
    path = (char *)malloc(n);
    if (path == NULL) {
        free(writer->directory);
        writer->directory = NULL;
        return 0;
    }
    snprintf(path, n, "%s/steps.jsonl", directory);
    writer->log = fopen(path, "w");
    free(path);
    if (writer->log == NULL) {
        free(writer->directory);
        writer->directory = NULL;
        return 0;
    }
    return 1;
}

void step_writer_close(StepWriter *writer)
{
    if (writer == NULL)
        return;
    if (writer->log != NULL)
        fclose(writer->log);
    free(writer->directory);
    memset(writer, 0, sizeof(*writer));
}

/* JSON string (the texts here are plain; quotes and backslashes escaped) */
static void json_string(FILE *file, const char *text)
{
    fputc('"', file);
    for (; text != NULL && *text != '\0'; ++text) {
        if (*text == '"' || *text == '\\')
            fputc('\\', file);
        if (*text == '\n')
            fputs("\\n", file);
        else
            fputc(*text, file);
    }
    fputc('"', file);
}

static void json_number(FILE *file, double value)
{
    if (isfinite(value))
        fprintf(file, "%.6g", value);
    else
        fputs("null", file);
}

/* common head of a step line; returns the step number */
static int step_head(StepWriter *writer, const char *name, const char *title,
                     const char *description, const char *frame)
{
    FILE *f = writer->log;

    ++writer->count;
    fprintf(f, "{\"step\": %d, \"name\": ", writer->count);
    json_string(f, name);
    fputs(", \"title\": ", f);
    json_string(f, title);
    fputs(", \"description\": ", f);
    json_string(f, description);
    fputs(", \"frame\": ", f);
    json_string(f, frame != NULL ? frame : "");
    return writer->count;
}

static void step_peaks_json(FILE *f, const PattersonPeak *peaks, size_t n,
                            const char *const *elements)
{
    size_t i;

    fputs(", \"peaks\": [", f);
    for (i = 0; i < n; ++i) {
        fputs(i ? ", {\"u\": " : "{\"u\": ", f);
        json_number(f, peaks[i].u);
        fputs(", \"v\": ", f);
        json_number(f, peaks[i].v);
        fputs(", \"w\": ", f);
        json_number(f, peaks[i].w);
        fputs(", \"height\": ", f);
        json_number(f, peaks[i].height);
        fputs(", \"value\": ", f);
        json_number(f, peaks[i].relative);
        if (elements != NULL) {
            fputs(", \"element\": ", f);
            if (elements[i] != NULL)
                json_string(f, elements[i]);
            else
                fputs("null", f);
        }
        fputc('}', f);
    }
    fputc(']', f);
}

static void step_tail(FILE *f, const char *extra_json)
{
    fputs(", \"extra\": ", f);
    fputs(extra_json != NULL && *extra_json != '\0' ? extra_json : "{}", f);
    fputs("}\n", f);
    fflush(f);
}

void step_info(StepWriter *writer, const char *name, const char *title,
               const char *description, const char *extra_json)
{
    if (writer == NULL || writer->log == NULL)
        return;
    step_head(writer, name, title, description, "");
    fputs(", \"map\": null", writer->log);
    step_tail(writer->log, extra_json);
}

void step_map(StepWriter *writer, const char *name, const char *title,
              const char *description, const char *frame,
              const PattersonMap *map, const PattersonPeak *peaks,
              size_t peak_count, const char *extra_json)
{
    char file_name[96];
    char *path;
    size_t n;
    FILE *f;
    int step;

    if (writer == NULL || writer->log == NULL || map == NULL ||
        map->values == NULL)
        return;
    step = step_head(writer, name, title, description, frame);
    f = writer->log;
    snprintf(file_name, sizeof(file_name), "%02d_%s.ccp4", step, name);
    n = strlen(writer->directory) + strlen(file_name) + 2;
    path = (char *)malloc(n);
    if (path != NULL) {
        snprintf(path, n, "%s/%s", writer->directory, file_name);
        if (map_write_ccp4(map, path, title) != SOLUTION_STATUS_OK)
            file_name[0] = '\0';
        free(path);
    } else {
        file_name[0] = '\0';
    }
    fputs(", \"map\": ", f);
    if (file_name[0] != '\0')
        json_string(f, file_name);
    else
        fputs("null", f);
    fprintf(f, ", \"grid\": [%lu, %lu, %lu]", (unsigned long)map->grid[0],
            (unsigned long)map->grid[1], (unsigned long)map->grid[2]);
    fputs(", \"cell\": [", f);
    json_number(f, map->cell.a);
    fputs(", ", f);
    json_number(f, map->cell.b);
    fputs(", ", f);
    json_number(f, map->cell.c);
    fputs(", ", f);
    json_number(f, map->cell.alpha);
    fputs(", ", f);
    json_number(f, map->cell.beta);
    fputs(", ", f);
    json_number(f, map->cell.gamma);
    fputs("], \"minimum\": ", f);
    json_number(f, map->minimum);
    fputs(", \"maximum\": ", f);
    json_number(f, map->maximum);
    fputs(", \"rms\": ", f);
    json_number(f, map->rms);
    if (peaks != NULL)
        step_peaks_json(f, peaks, peak_count, NULL);
    step_tail(f, extra_json);
}

void step_peaks(StepWriter *writer, const char *name, const char *title,
                const char *description, const char *frame,
                const PattersonPeak *peaks, size_t count,
                const char *const *elements, const char *extra_json)
{
    if (writer == NULL || writer->log == NULL)
        return;
    step_head(writer, name, title, description, frame);
    fputs(", \"map\": null", writer->log);
    step_peaks_json(writer->log, peaks, count, elements);
    step_tail(writer->log, extra_json);
}
