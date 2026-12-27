/* SPDX-License-Identifier: MIT */
#include <sumauma/alignment.h>
#include <curupixa/sequence_io.h>

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const char usage[] =
  "Usage: sumauma align [options] PAIR.faa\n"
  "Globally align two ungapped FASTA records. Write FASTA to stdout and score to stderr.\n"
  "  --3di FILE       Score paired 3Di states by identity instead of residues\n"
  "  --emit-3di       Write aligned states instead of residues (requires --3di)\n"
  "  --match N        Identity score (default 2)\n"
  "  --mismatch N     Non-identity score (default -1)\n"
  "  --gap-open N     Non-negative cost of the first gap position (default 3)\n"
  "  --gap-extend N   Non-negative cost per subsequent position (default 1)\n";

typedef struct {
  char *name, *sequence;
} record;

static char *copy_string(const char *s)
{
  size_t bytes = strlen(s) + 1;
  char *copy = malloc(bytes);
  if (copy) memcpy(copy, s, bytes);
  return copy;
}

/* Copy borrowed records before advancing the reader. The caller owns even a
   partially read pair so all failures share one cleanup path. */
static int read_pair(const char *path, record pair[2])
{
  crpx_file *file = NULL;
  crpx_sequence_reader *reader = NULL;
  crpx_status status = crpx_file_open(path, "r", CRPX_FILE_AUTO, &file);
  if (!status) status = crpx_sequence_reader_new(file, &reader);
  for (int i = 0; !status && i <= 2; ++i) {
    crpx_sequence_record input;
    status = crpx_sequence_reader_next(reader, &input);
    if (i == 2) {
      if (status == CRPX_ERROR_NOT_FOUND) status = CRPX_OK;
      else if (!status) status = CRPX_ERROR_PARSE;
      break;
    }
    if (status == CRPX_ERROR_NOT_FOUND || (!status && input.quality)) status = CRPX_ERROR_PARSE;
    if (status) break;
    pair[i].name = copy_string(input.name);
    pair[i].sequence = copy_string(input.sequence);
    if (!pair[i].name || !pair[i].sequence) status = CRPX_ERROR_ALLOCATION;
  }
  crpx_sequence_reader_free(reader);
  if (file) {
    crpx_status close_status = crpx_file_close(file);
    if (!status) status = close_status;
  }
  if (!status && !strcmp(pair[0].name, pair[1].name)) status = CRPX_ERROR_PARSE;
  if (status) {
    fprintf(stderr, "%s: %s (expected two FASTA records with distinct identifiers)\n",
            path, crpx_status_string(status));
    return 0;
  }
  return 1;
}

static int number(const char *s, double *out)
{
  char *end;
  errno = 0;
  *out = strtod(s, &end);
  return !errno && end != s && !*end && isfinite(*out);
}

static int align_pair(const char *path, const char *states_path, int emit_states, sumauma_scoring scoring)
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
  crpx_status status = sumauma_align(&inputs[0], &inputs[1], &scoring, &result);
  if (status) {
    fprintf(stderr, "sumauma: %s (expected ungapped ASCII letters and finite scores)\n",
            crpx_status_string(status));
    goto done;
  }
  if (printf(">%s\n%s\n>%s\n%s\n", aa[0].name, emit_states ? result->first_3di : result->first,
             aa[1].name, emit_states ? result->second_3di : result->second) < 0 || fflush(stdout)) {
    fputs("sumauma: FASTA write failed\n", stderr);
    goto done;
  }
  fprintf(stderr, "score\t%.17g\n", result->score);
  code = 0;
done:
  sumauma_alignment_free(result);
  for (int i = 0; i < 2; ++i) {
    free(aa[i].name);
    free(aa[i].sequence);
    free(states[i].name);
    free(states[i].sequence);
  }
  return code;
}

int main(int argc, char **argv)
{
  const char *path = NULL, *states = NULL;
  int emit_states = 0;
  sumauma_scoring scoring = sumauma_scoring_default();
  if ((argc == 2 && !strcmp(argv[1], "--help")) ||
      (argc == 3 && !strcmp(argv[1], "align") && !strcmp(argv[2], "--help"))) {
    fputs(usage, stdout);
    return 0;
  }
  if (argc < 3 || strcmp(argv[1], "align")) goto invalid;
  for (int i = 2; i < argc; ++i) {
    const char *option = argv[i];
    if (option[0] != '-' && !path) path = option;
    else if (!strcmp(option, "--emit-3di")) emit_states = 1;
    else if (++i == argc) goto invalid;
    else if (!strcmp(option, "--3di") && !states) states = argv[i];
    else {
      double *field = NULL;
      if (!strcmp(option, "--match")) field = &scoring.match;
      if (!strcmp(option, "--mismatch")) field = &scoring.mismatch;
      if (!strcmp(option, "--gap-open")) field = &scoring.gap_open;
      if (!strcmp(option, "--gap-extend")) field = &scoring.gap_extend;
      if (!field || !number(argv[i], field)) goto invalid;
    }
  }
  if (!path || (emit_states && !states) || scoring.gap_open < 0 || scoring.gap_extend < 0) goto invalid;
  return align_pair(path, states, emit_states, scoring);
invalid:
  fputs(usage, stderr);
  return 2;
}
