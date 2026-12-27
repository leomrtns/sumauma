/* SPDX-License-Identifier: MIT */
#include <sumauma/alignment.h>
#include <curupixa/sequence_io.h>

#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const char usage[] =
  "Usage: sumauma align [options] PAIR.faa\n"
  "       sumauma score [options] QUERY_AND_TARGETS.faa\n"
  "align writes two aligned FASTA records to stdout and score to stderr.\n"
  "score compares the first record to each following target and writes TSV.\n"
  "  --mode MODE      global (default), local or semiglobal (fit first into second)\n"
  "  --matrix FILE    Whitespace-separated alphabet and labelled score rows\n"
  "  --model NAME     Protein model (lg, wag, jtt or dayhoff), requires --distance\n"
  "  --distance T     Positive expected substitutions per residue\n"
  "  --match N        Identity score (default 2)\n"
  "  --mismatch N     Non-identity score (default -1)\n"
  "  --gap-open N     Non-negative cost of the first gap position (default 3)\n"
  "  --gap-extend N   Non-negative cost per subsequent position (default 1)\n"
  "  --3di FILE       Align using paired 3Di states (align only)\n"
  "  --emit-3di       Write aligned states instead of residues (requires --3di)\n";

static int number(const char *s, double *out)
{
  char *end;
  errno = 0;
  *out = strtod(s, &end);
  return !errno && end != s && !*end && isfinite(*out);
}

/* Accept the optional '*' row and column in published matrices. Validate
   their entries but keep stop symbols out of the scoreable alphabet. */
static char symbol(const char *token)
{
  if (!token || token[1]) return 0;
  char c = token[0];
  if (c >= 'a' && c <= 'z') c = (char)(c - 'a' + 'A');
  return (c == '*' || (c >= 'A' && c <= 'Z')) ? c : 0;
}

static int read_matrix(const char *path, char alphabet[27], double values[26 * 26], sumauma_matrix *matrix)
{
  const char *spaces = " \t\r\n";
  char *line = NULL, header[28] = {0};
  size_t capacity = 0, length, columns = 0, size = 0, rows = 0, line_number = 0;
  size_t index[27];
  int seen[27] = {0};
  crpx_file *file = NULL;
  crpx_status status = crpx_file_open(path, "r", CRPX_FILE_AUTO, &file);
  if (!status) {
    while ((status = crpx_file_getline(file, &line, &capacity, &length)) == CRPX_OK) {
      ++line_number;
      if (memchr(line, 0, length)) goto malformed;
      line[strcspn(line, "#")] = '\0';
      char *token = strtok(line, spaces);
      if (!token) continue;
      if (!columns) {
        for (; token; token = strtok(NULL, spaces)) {
          char c = symbol(token);
          if (!c || strchr(header, c)) goto malformed;
          index[columns] = size;
          header[columns++] = c;
          if (c != '*') alphabet[size++] = c;
        }
        if (!size) goto malformed;
        alphabet[size] = '\0';
        continue;
      }

      char label = symbol(token);
      const char *entry = label ? strchr(header, label) : NULL;
      if (!entry || seen[entry - header]) goto malformed;
      seen[entry - header] = 1;
      ++rows;
      for (size_t j = 0; j < columns; ++j) {
        double value;
        token = strtok(NULL, spaces);
        if (!token || !number(token, &value)) goto malformed;
        if (label != '*' && header[j] != '*') values[index[entry - header] * size + index[j]] = value;
      }
      if (strtok(NULL, spaces)) goto malformed;
    }
    crpx_status close_status = crpx_file_close(file);
    if (status == CRPX_ERROR_NOT_FOUND) status = close_status;
  }
  free(line);
  if (status || !columns || rows != columns) {
    fprintf(stderr, "%s: %s\n", path, status ? crpx_status_string(status) : "incomplete substitution matrix");
    return 0;
  }
  *matrix = (sumauma_matrix){alphabet, values, size};
  return 1;
malformed:
  fprintf(stderr, "%s:%zu: malformed substitution matrix\n", path, line_number);
  crpx_file_close(file);
  free(line);
  return 0;
}

typedef struct {
  char *name, *sequence; /* One allocation, starting at name. */
} record;

typedef struct {
  crpx_file *file;
  crpx_sequence_reader *reader;
} fasta;

static crpx_status fasta_open(fasta *input, const char *path)
{
  crpx_status status = crpx_file_open(path, "r", CRPX_FILE_AUTO, &input->file);
  return status ? status : crpx_sequence_reader_new(input->file, &input->reader);
}

static crpx_status fasta_close(fasta *input)
{
  crpx_sequence_reader_free(input->reader);
  return input->file ? crpx_file_close(input->file) : CRPX_OK;
}

/* Keep both borrowed fields in one allocation until their batch completes. */
static crpx_status fasta_next(fasta *input, record *r)
{
  crpx_sequence_record item;
  crpx_status status = crpx_sequence_reader_next(input->reader, &item);
  if (status) return status;
  if (item.quality || strchr(item.name, '\r')) return CRPX_ERROR_PARSE;
  size_t name_bytes = strlen(item.name) + 1;
  if (item.length >= SIZE_MAX - name_bytes) return CRPX_ERROR_OVERFLOW;
  r->name = malloc(name_bytes + item.length + 1);
  if (!r->name) return CRPX_ERROR_ALLOCATION;
  r->sequence = r->name + name_bytes;
  memcpy(r->name, item.name, name_bytes);
  memcpy(r->sequence, item.sequence, item.length + 1);
  return CRPX_OK;
}

static void release(record *records, size_t count)
{
  for (size_t i = 0; i < count; ++i) free(records[i].name);
}

static int read_pair(const char *path, record pair[2])
{
  fasta input = {0};
  crpx_status status = fasta_open(&input, path);
  for (int i = 0; !status && i < 2; ++i) {
    status = fasta_next(&input, &pair[i]);
    if (status == CRPX_ERROR_NOT_FOUND) status = CRPX_ERROR_PARSE;
  }
  if (!status) {
    crpx_sequence_record extra;
    status = crpx_sequence_reader_next(input.reader, &extra);
    if (status == CRPX_ERROR_NOT_FOUND) status = CRPX_OK;
    else if (!status) status = CRPX_ERROR_PARSE;
  }
  crpx_status close_status = fasta_close(&input);
  if (!status) status = close_status;
  if (!status && !strcmp(pair[0].name, pair[1].name)) status = CRPX_ERROR_PARSE;
  if (status) {
    fprintf(stderr, "%s: %s (expected two FASTA records with distinct identifiers)\n",
            path, crpx_status_string(status));
    return 0;
  }
  return 1;
}

static int align_pair(const char *path, const char *states_path, int emit_states,
                      sumauma_workspace *workspace, const sumauma_options *options)
{
  record aa[2] = {0}, states[2] = {0};
  sumauma_sequence inputs[2] = {0};
  sumauma_alignment *result = NULL;
  int code = 1;
  if (!read_pair(path, aa)) goto done;
  if (states_path && !read_pair(states_path, states)) goto done;
  for (int i = 0; i < 2; ++i) {
    inputs[i].residues = aa[i].sequence;
    if (states_path) {
      const record *match = !strcmp(aa[i].name, states[0].name) ? &states[0] : &states[1];
      if (strcmp(aa[i].name, match->name) || strlen(aa[i].sequence) != strlen(match->sequence)) {
        fprintf(stderr, "%s: expected a 3Di record for %s of length %zu\n",
                states_path, aa[i].name, strlen(aa[i].sequence));
        goto done;
      }
      inputs[i].three_di = match->sequence;
    }
  }
  crpx_status status = sumauma_align_with(workspace, &inputs[0], &inputs[1], options, &result);
  if (status) {
    fprintf(stderr, "sumauma: %s (check sequence letters and scoring alphabet)\n", crpx_status_string(status));
    goto done;
  }
  if (printf(">%s\n%s\n>%s\n%s\n", aa[0].name, emit_states ? result->first_3di : result->first,
             aa[1].name, emit_states ? result->second_3di : result->second) < 0 || fflush(stdout)) {
    fputs("sumauma: FASTA write failed\n", stderr);
    goto done;
  }
  fprintf(stderr, "score\t%.17g\n", result->score);
  if (options->mode != SUMAUMA_GLOBAL)
    fprintf(stderr, "first\t%zu\t%zu\nsecond\t%zu\t%zu\n",
            result->first_start, result->first_end, result->second_start, result->second_end);
  code = 0;
done:
  sumauma_alignment_free(result);
  release(aa, 2);
  release(states, 2);
  return code;
}

/* Retain only a bounded number of targets. A later input error may follow
   valid output, so consumers must check the exit status. */
static int score_file(const char *path, sumauma_workspace *workspace, const sumauma_options *options)
{
  enum { BATCH = 256 };
  fasta input = {0};
  record query = {0}, records[BATCH];
  sumauma_sequence targets[BATCH] = {0};
  double scores[BATCH];
  int first = 1;
  crpx_status status = fasta_open(&input, path);
  if (!status) status = fasta_next(&input, &query);
  if (status == CRPX_ERROR_NOT_FOUND) status = CRPX_ERROR_PARSE;
  sumauma_sequence a = {.residues = query.sequence};
  while (!status) {
    size_t n = 0;
    while (n < BATCH) {
      status = fasta_next(&input, &records[n]);
      if (status) break;
      targets[n].residues = records[n].sequence;
      ++n;
    }
    int eof = status == CRPX_ERROR_NOT_FOUND;
    if (eof) status = first && !n ? CRPX_ERROR_PARSE : CRPX_OK;
    if (!status && n) status = sumauma_score_many(workspace, &a, targets, n, options, scores);
    if (!status && first && printf("query\ttarget\tscore\n") < 0) status = CRPX_ERROR_IO;
    for (size_t i = 0; !status && i < n; ++i)
      if (printf("%s\t%s\t%.17g\n", query.name, records[i].name, scores[i]) < 0) status = CRPX_ERROR_IO;
    release(records, n);
    if (eof) break;
    first = 0;
  }
  release(&query, 1);
  crpx_status close_status = fasta_close(&input);
  if (!status) status = close_status;
  if (fflush(stdout)) status = CRPX_ERROR_IO;
  if (status) fprintf(stderr, "%s: %s (expected a FASTA query and targets in the scoring alphabet)\n",
                      path, crpx_status_string(status));
  return status ? 1 : 0;
}

int main(int argc, char **argv)
{
  const char *path = NULL, *states = NULL, *matrix = NULL, *model = NULL;
  int emit_states = 0, custom_identity = 0;
  double distance = 0, values[26 * 26];
  char alphabet[27];
  sumauma_options p = sumauma_options_default();
  if ((argc == 2 && !strcmp(argv[1], "--help")) ||
      (argc == 3 && (!strcmp(argv[1], "align") || !strcmp(argv[1], "score")) && !strcmp(argv[2], "--help"))) {
    fputs(usage, stdout);
    return 0;
  }
  if (argc < 3) goto invalid;
  int score = !strcmp(argv[1], "score");
  if (!score && strcmp(argv[1], "align")) goto invalid;
  for (int i = 2; i < argc; ++i) {
    const char *option = argv[i];
    if (option[0] != '-') {
      if (path) goto invalid;
      path = option;
    } else if (!strcmp(option, "--emit-3di")) emit_states = 1;
    else {
      if (++i == argc) goto invalid;
      const char *value = argv[i];
      if (!strcmp(option, "--3di") && !states) states = value;
      else if (!strcmp(option, "--mode")) {
        if (!strcmp(value, "global")) p.mode = SUMAUMA_GLOBAL;
        else if (!strcmp(value, "local")) p.mode = SUMAUMA_LOCAL;
        else if (!strcmp(value, "semiglobal")) p.mode = SUMAUMA_SEMIGLOBAL;
        else goto invalid;
      } else if (!strcmp(option, "--matrix") && !matrix) matrix = value;
      else if (!strcmp(option, "--model") && !model) model = value;
      else if (!strcmp(option, "--distance")) {
        if (!number(value, &distance) || distance <= 0) goto invalid;
      } else {
        double *field = NULL;
        if (!strcmp(option, "--match")) field = &p.scoring.match;
        if (!strcmp(option, "--mismatch")) field = &p.scoring.mismatch;
        if (field) custom_identity = 1;
        if (!strcmp(option, "--gap-open")) field = &p.scoring.gap_open;
        if (!strcmp(option, "--gap-extend")) field = &p.scoring.gap_extend;
        if (!field || !number(value, field)) goto invalid;
      }
    }
  }
  if (!path || (emit_states && !states) || (score && states) || p.scoring.gap_open < 0 || p.scoring.gap_extend < 0 ||
      (custom_identity && (matrix || model)) || (model && (matrix || states || !distance)) ||
      (!model && distance)) goto invalid;
  if (matrix && !read_matrix(matrix, alphabet, values, &p.matrix)) return 1;
  if (model) {
    if (strcmp(model, "lg") && strcmp(model, "wag") && strcmp(model, "jtt") && strcmp(model, "dayhoff")) goto invalid;
    crpx_status status = sumauma_protein_matrix(model, distance, values);
    if (status) {
      fprintf(stderr, "sumauma: %s model: %s\n", model, crpx_status_string(status));
      return 1;
    }
    p.matrix = (sumauma_matrix){SUMAUMA_PROTEIN_ALPHABET, values, 20};
  }
  sumauma_workspace *workspace = NULL;
  crpx_status status = sumauma_workspace_new(&workspace);
  if (status) {
    fprintf(stderr, "sumauma: %s\n", crpx_status_string(status));
    return 1;
  }
  int code = score ? score_file(path, workspace, &p) : align_pair(path, states, emit_states, workspace, &p);
  sumauma_workspace_free(workspace);
  return code;
invalid:
  fputs(usage, stderr);
  return 2;
}
