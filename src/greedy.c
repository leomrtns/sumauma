/* SPDX-License-Identifier: MIT */
#include <sumauma/greedy.h>
#include <curupixa/affine.h>
#include <curupixa/dendrogram.h>
#include <curupixa/numerics.h>
#include "unit.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Node IDs are never reused. A NULL mean marks a retired node. Uncertainty
   affects pair scoring only. Always propagate the unmodified observations. */
typedef struct {
  size_t leaves;
  sumauma_profile summary;
  double *shrunk;
} node;

/* All passes use the same normalised leaves, gap convention and scratch. */
typedef struct {
  const sumauma_sequence *inputs;
  const sumauma_profile_options *options;
  size_t count, width;
  node *leaves;
  crpx_affine_workspace *workspace;
  crpx_affine_options gaps;
} family;

typedef struct {
  size_t left, right;
  double score;
} pair;

typedef struct {
  size_t size;
  pair *items;
} queue;

/* Resolve equal similarities consistently, independently of insertion order. */
static int before(pair a, pair b)
{
  if (a.score != b.score) return a.score > b.score;
  if (a.left != b.left) return a.left < b.left;
  return a.right < b.right;
}

/* Restore heap order after appending one candidate to the reserved array. */
static void push(queue *q, pair item)
{
  size_t i = q->size++;
  while (i && before(item, q->items[(i - 1) / 2])) {
    q->items[i] = q->items[(i - 1) / 2];
    i = (i - 1) / 2;
  }
  q->items[i] = item;
}

/* Pop stale candidates lazily. The newest node has a cached comparison
   with every other live node, so there is always at least one live pair. */
static pair closest(queue *q, const node *nodes)
{
  pair top;
  do {
    top = q->items[0];
    pair last = q->items[--q->size];
    size_t i = 0;
    while (2 * i + 1 < q->size) {
      size_t child = 2 * i + 1;
      if (child + 1 < q->size && before(q->items[child + 1], q->items[child])) ++child;
      if (!before(q->items[child], last)) break;
      q->items[i] = q->items[child];
      i = child;
    }
    q->items[i] = last;
  } while (!nodes[top.left].summary.values || !nodes[top.right].summary.values);
  return top;
}

/* Keep means contiguous for the upstream dot kernel. The two scalar tracks
   follow the whole matrix and share its allocation and lifetime. */
static crpx_status allocate_node(node *p, size_t length, size_t leaves, size_t width)
{
  if (width > SIZE_MAX - 2 || length > SIZE_MAX / sizeof(double) / (width + 2))
    return CRPX_ERROR_OVERFLOW;
  double *values = calloc(length * (width + 2), sizeof *values);
  if (!values) return CRPX_ERROR_ALLOCATION;
  double *occupancy = values + length * width;
  p->leaves = leaves;
  p->summary = (sumauma_profile){values, length, width, occupancy, occupancy + length};
  return CRPX_OK;
}

/* Map ungapped ASCII labels to 26 case-insensitive states. */
static int letter_index(char c)
{
  if (c >= 'a' && c <= 'z') return c - 'a';
  if (c >= 'A' && c <= 'Z') return c - 'A';
  return -1;
}

/* Validate a full track against the first leaf's representation. Normalise
   measurements once, before any proposed tree can change their positions. */
static crpx_status prepare_leaf(const family *f, size_t id)
{
  const sumauma_sequence *s = f->inputs + id;
  const sumauma_embedding e = s->embedding;
  if (!s->residues || !*s->residues || (s->three_di != NULL) != (f->inputs->three_di != NULL) ||
      e.columns != f->inputs->embedding.columns) return CRPX_ERROR_INVALID_ARGUMENT;
  size_t n = strlen(s->residues);
  if (s->three_di && (e.columns || strlen(s->three_di) != n)) return CRPX_ERROR_INVALID_ARGUMENT;
  if (e.columns ? (!e.values || e.rows != n) : (e.values || e.rows)) return CRPX_ERROR_INVALID_ARGUMENT;
  node *p = f->leaves + id;
  crpx_status status = allocate_node(p, n, 1, f->width);
  if (status) return status;
  for (size_t i = 0; i < n; ++i) {
    int code = letter_index(s->residues[i]);
    if (code < 0) return CRPX_ERROR_INVALID_ARGUMENT;
    if (s->three_di) code = letter_index(s->three_di[i]);
    if (code < 0) return CRPX_ERROR_INVALID_ARGUMENT;
    double *v = p->summary.values + i * f->width;
    p->summary.occupancy[i] = 1;
    if (e.columns) {
      status = unit_vector(e.values + i * f->width, f->width, v, 1);
      if (status) return status;
    } else v[code] = 1;
  }
  return CRPX_OK;
}

/* Compute the parent's sufficient statistics in path order. Gaps contribute
   zero but stay in the denominator, preserving the fraction observed. */
static crpx_status form_parent(node *parent, const node *a, const node *b, const crpx_affine_result *path,
                               double uncertainty)
{
  size_t width = a->summary.columns;
  crpx_status status = allocate_node(parent, path->length, a->leaves + b->leaves, width);
  if (status) return status;
  if (uncertainty > 0) {
    parent->shrunk = malloc(path->length * width * sizeof(double));
    if (!parent->shrunk) return CRPX_ERROR_ALLOCATION;
  }
  size_t i = 0, j = 0;
  double total = (double)parent->leaves;
  for (size_t col = 0; col < path->length; ++col) {
    const double *x = path->path[col] == 'I' ? NULL : a->summary.values + i * width;
    const double *y = path->path[col] == 'D' ? NULL : b->summary.values + j * width;
    double nx = x ? a->summary.occupancy[i++] * (double)a->leaves : 0;
    double ny = y ? b->summary.occupancy[j++] * (double)b->leaves : 0;
    double q = (nx + ny) / total;
    double *mean = parent->summary.values + col * width;
    double norm2 = 0;
    for (size_t k = 0; k < width; ++k) {
      double left = x ? x[k] * (double)a->leaves : 0;
      double right = y ? y[k] * (double)b->leaves : 0;
      mean[k] = (left + right) / total;
      norm2 += mean[k] * mean[k];
    }
    /* Every path column has an observation. Among present unit vectors the
       trace variance is 1 - ||conditional mean||^2. Clamp rounding at zero. */
    double variance = fmax(0, 1 - norm2 / (q * q));
    parent->summary.occupancy[col] = q;
    parent->summary.variance[col] = variance;
    if (parent->shrunk) {
      double scale = 1 / sqrt(1 + uncertainty * (1 - q + q * variance));
      for (size_t k = 0; k < width; ++k) parent->shrunk[col * width + k] = scale * mean[k];
    }
  }
  return CRPX_OK;
}

/* Supply raw or discounted means directly, including cancelling zero vectors.
   Curupixá adds an offset to each match, whereas our caller subtracts it. */
static crpx_affine_input comparison(const family *f, const node *a, const node *b)
{
  return (crpx_affine_input){.n = a->summary.rows, .m = b->summary.rows,
                             .metric = CRPX_AFFINE_DOT, .offset = -f->options->alignment.cosine_offset,
                             .width = f->width, .x = a->shrunk ? a->shrunk : a->summary.values,
                             .y = b->shrunk ? b->shrunk : b->summary.values};
}

/* Length is fixed before traceback, so tied optimal paths have equal rank. */
static double similarity(double score, const crpx_affine_input *input)
{
  return score / (double)(input->n > input->m ? input->n : input->m);
}

/* Score one new row in the live triangle. Greedy keeps unchanged pairs
   in a heap. A fixed guide stores dissimilarities of original leaves only. */
static crpx_status score_candidates(const family *f, const node *nodes, size_t id,
                                    queue *q, crpx_distance_matrix_t distances)
{
  if (!id) return CRPX_OK;
  double bound = fmax(0, 1 - f->options->alignment.cosine_offset);
  /* The newest node is the same target throughout. Pack its rows once so
     independent dot products can share a vectorised loop in Curupixá. */
  const node *target = nodes + id;
  const double *data = target->shrunk ? target->shrunk : target->summary.values;
  double *packed = malloc(target->summary.rows * f->width * sizeof *packed);
  if (!packed) return CRPX_ERROR_ALLOCATION;
  crpx_status status = crpx_affine_pack_target(data, target->summary.rows, f->width, packed);
  for (size_t i = 0; !status && i < id; ++i) {
    if (!nodes[i].summary.values) continue;
    crpx_affine_input input = comparison(f, nodes + i, target);
    input.metric = CRPX_AFFINE_PACKED_DOT;
    input.y = packed;
    double score;
    status = crpx_affine_score(&input, &f->gaps, f->workspace, &score);
    if (status) break;
    double value = similarity(score, &input);
    if (q) push(q, (pair){i, id, value});
    else status = crpx_distance_matrix_set(distances, i, id, fmax(0, bound - value));
  }
  free(packed);
  return status;
}

/* Average linkage on original pairs freezes the guide before any profile
   is formed. Subtract from a common upper bound to obtain nonnegative
   dissimilarities, even when an offset exceeds one or scores are negative. */
static crpx_status fixed_guide(const family *f, sumauma_guide_pair *guide)
{
  crpx_distance_matrix_t distances = NULL;
  crpx_dendrogram *tree = NULL;
  crpx_status status = crpx_distance_matrix_new(f->count, &distances);
  if (status) return status;
  for (size_t j = 1; j < f->count; ++j) {
    status = score_candidates(f, f->leaves, j, NULL, distances);
    if (status) goto done;
  }
  status = crpx_dendrogram_new(distances, CRPX_LINKAGE_AVERAGE, false, &tree);
  if (status) goto done;
  /* Both APIs use leaves 0..n-1 followed by internal nodes in merge order.
     Linkage heights have no evolutionary units, so carry only child IDs. */
  const crpx_merge *merges = crpx_dendrogram_merges(tree);
  for (size_t i = 0; i + 1 < f->count; ++i)
    guide[i] = (sumauma_guide_pair){merges[i].first, merges[i].second};
done:
  crpx_dendrogram_free(tree);
  crpx_distance_matrix_free(distances);
  return status;
}

/* Leaves are borrowed. Transfer an internal summary once, on retirement,
   and drop temporary scoring vectors even when retaining the summary. */
static void retire(node *nodes, size_t id, sumauma_greedy_result *r)
{
  node *p = nodes + id;
  if (id >= r->count && p->summary.values) {
    if (r->profiles) r->profiles[id - r->count] = p->summary;
    else free(p->summary.values);
    free(p->shrunk);
  }
  *p = (node){0};
}

/* Trace a chosen pair, materialise its parent and transfer the owned path.
   Checking live IDs here validates fixed guides without a second traversal. */
static crpx_status join(const family *f, node *nodes, size_t id, sumauma_guide_pair selected,
                        sumauma_greedy_result *r)
{
  size_t left = selected.left, right = selected.right;
  if (left >= id || right >= id || left == right ||
      !nodes[left].summary.values || !nodes[right].summary.values) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_affine_input input = comparison(f, nodes + left, nodes + right);
  crpx_affine_result *path = NULL;
  crpx_status status = crpx_affine_align(&input, &f->gaps, f->workspace, &path);
  if (status) return status;
  if (id != 2 * f->count - 2 || r->profiles)
    status = form_parent(nodes + id, nodes + left, nodes + right, path, f->options->uncertainty);
  r->merges[id - f->count] = (sumauma_merge){left, right, similarity(path->score, &input), path->path};
  path->path = NULL;
  crpx_affine_result_free(path);
  retire(nodes, left, r);
  retire(nodes, right, r);
  return status;
}

/* Descending IDs visit parents before children, including in a ladder tree.
   An absent node passes a gap to both children without advancing its path. */
static crpx_status project(sumauma_greedy_result *r, const sumauma_sequence *inputs)
{
  size_t n = r->count, root = 2 * n - 2;
  r->length = strlen(r->merges[n - 2].operations);
  for (size_t i = 0; i < n; ++i) {
    r->rows[i] = calloc(r->length + 1, 1);
    if (!r->rows[i]) return CRPX_ERROR_ALLOCATION;
  }
  size_t *cursor = calloc(root + 1, sizeof *cursor);
  if (!cursor) return CRPX_ERROR_ALLOCATION;
  unsigned char *present = calloc(root + 1, 1);
  if (!present) {
    free(cursor);
    return CRPX_ERROR_ALLOCATION;
  }
  present[root] = 1;
  for (size_t col = 0; col < r->length; ++col) {
    for (size_t j = root; j >= n; --j) {
      const sumauma_merge *m = r->merges + (j - n);
      char op = present[j] ? m->operations[cursor[j]++] : 0;
      present[m->left] = op == 'M' || op == 'D';
      present[m->right] = op == 'M' || op == 'I';
    }
    for (size_t i = 0; i < n; ++i)
      r->rows[i][col] = present[i] ? inputs[i].residues[cursor[i]++] : '-';
  }
  free(present);
  free(cursor);
  return CRPX_OK;
}

/* Internal summaries share one allocation per node, including scalar tracks. */
void sumauma_greedy_free(sumauma_greedy_result *r)
{
  if (!r) return;
  if (r->rows)
    for (size_t i = 0; i < r->count; ++i) free(r->rows[i]);
  if (r->merges)
    for (size_t i = 0; i + 1 < r->count; ++i) free(r->merges[i].operations);
  if (r->profiles)
    for (size_t i = 0; i + 1 < r->count; ++i) free(r->profiles[i].values);
  free(r->profiles);
  free(r->rows);
  free(r->merges);
  free(r);
}

/* Evaluate a completed MSA in a fixed coordinate system. Pairwise projection
   removes double gaps without breaking a gap run. Score leaf observations in
   input order so different trees yielding identical rows get identical sums. */
static crpx_status score_rows(const family *f, const sumauma_greedy_result *r, double *out)
{
  double total = 0;
  for (size_t i = 0; i < r->count; ++i) {
    for (size_t j = i + 1; j < r->count; ++j) {
      const double *x = f->leaves[i].summary.values;
      const double *y = f->leaves[j].summary.values;
      char last = 0;
      for (size_t col = 0; col < r->length; ++col) {
        int a = r->rows[i][col] != '-', b = r->rows[j][col] != '-';
        if (!a && !b) continue;
        if (a && b) {
          double dot = 0;
          for (size_t k = 0; k < f->width; ++k) dot += x[k] * y[k];
          total += dot - f->options->alignment.cosine_offset;
          last = 0;
        } else {
          char gap = a ? 'D' : 'I';
          total -= gap == last ? f->gaps.extend : f->gaps.open;
          last = gap;
        }
        if (a) x += f->width;
        if (b) y += f->width;
      }
    }
  }
  if (!isfinite(total)) return CRPX_ERROR_OVERFLOW;
  *out = total;
  return CRPX_OK;
}

/* One progressive pass. A fixed guide needs no candidate scores or heap.
   Greedy inserts (n-1)^2 candidates in total, including all updates. */
static crpx_status build_tree(const family *f, const sumauma_guide_pair *guide, int evaluate,
                              sumauma_greedy_result **out)
{
  size_t n = f->count, root = 2 * n - 2;
  int retain = f->options->keep_profiles;
  crpx_status status = CRPX_ERROR_ALLOCATION;
  sumauma_greedy_result *r = calloc(1, sizeof *r);
  if (!r) return status;
  r->count = n;
  node *nodes = calloc(root + 1, sizeof *nodes);
  queue q = {0, guide ? NULL : malloc((n - 1) * (n - 1) * sizeof(pair))};
  r->rows = calloc(n, sizeof *r->rows);
  r->merges = calloc(n - 1, sizeof *r->merges);
  if (retain) r->profiles = calloc(n - 1, sizeof *r->profiles);
  if (!nodes || (!guide && !q.items) || !r->rows || !r->merges || (retain && !r->profiles)) goto done;

  /* Inserting leaves first guarantees that every chosen pair is drawn from
     a complete live triangle, even after the first ancestor replaces them. */
  memcpy(nodes, f->leaves, n * sizeof *nodes);
  for (size_t id = 0; id <= root; ++id) {
    if (id >= n) {
      sumauma_guide_pair selected;
      if (guide) selected = guide[id - n];
      else {
        pair best = closest(&q, nodes);
        selected = (sumauma_guide_pair){best.left, best.right};
      }
      status = join(f, nodes, id, selected, r);
      if (status) goto done;
    }
    if (!guide && id != root) {
      status = score_candidates(f, nodes, id, &q, NULL);
      if (status) goto done;
    }
  }
  status = project(r, f->inputs);
  if (!status && evaluate) status = score_rows(f, r, &r->objective_after);
done:
  if (nodes)
    for (size_t id = n; id <= root; ++id) retire(nodes, id, r);
  free(nodes);
  free(q.items);
  if (status) sumauma_greedy_free(r);
  else *out = r;
  return status;
}

/* Move a child immediately before its parent in merge order. The sibling
   may have been created later than the child and must precede the swap. */
static size_t relocated(size_t id, size_t child, size_t parent)
{
  if (id == child) return parent - 1;
  return id > child && id < parent ? id - 1 : id;
}

/* Form a neighbouring rooted tree. Exchange the selected grandchild with
   its uncle, preserving order elsewhere and keeping all leaf IDs fixed. */
static void interchange(const sumauma_greedy_result *r, size_t parent, size_t child,
                         int exchange_right, sumauma_guide_pair *guide)
{
  size_t n = r->count;
  for (size_t id = n; id <= 2 * n - 2; ++id) {
    sumauma_merge m = r->merges[id - n];
    guide[relocated(id, child, parent) - n] = (sumauma_guide_pair){
        relocated(m.left, child, parent), relocated(m.right, child, parent)};
  }
  sumauma_guide_pair *upper = guide + (parent - n), *lower = upper - 1;
  size_t *sibling = upper->left == parent - 1 ? &upper->right : &upper->left;
  size_t *grandchild = exchange_right ? &lower->right : &lower->left;
  size_t old = *grandchild;
  *grandchild = *sibling;
  *sibling = old;
}

/* Examine both alternatives at every internal edge before accepting one
   change. Rebuild complete paths and summaries to keep them consistent with
   the accepted topology. Ties keep the earlier tree, including round-off. */
static crpx_status refine(const family *f, sumauma_greedy_result **current)
{
  size_t n = f->count, proposed = 0, accepted = 0;
  sumauma_guide_pair *guide = malloc((n - 1) * sizeof *guide);
  if (!guide) return CRPX_ERROR_ALLOCATION;
  crpx_status status = CRPX_OK;
  while (accepted < f->options->refinement_rounds) {
    sumauma_greedy_result *best = *current;
    for (size_t parent = n + 1; parent <= 2 * n - 2; ++parent) {
      const sumauma_merge *m = (*current)->merges + (parent - n);
      for (int side = 0; side < 2; ++side) {
        size_t child = side ? m->right : m->left;
        if (child < n) continue;
        for (int right = 0; right < 2; ++right) {
          interchange(*current, parent, child, right, guide);
          sumauma_greedy_result *candidate = NULL;
          status = build_tree(f, guide, 1, &candidate);
          if (status) {
            if (best != *current) sumauma_greedy_free(best);
            free(guide);
            return status;
          }
          ++proposed;
          double score = candidate->objective_after, previous = best->objective_after;
          double scale = fmax(1, fmax(fabs(score), fabs(previous)));
          if (score - previous > 64 * DBL_EPSILON * scale) {
            if (best != *current) sumauma_greedy_free(best);
            best = candidate;
          } else sumauma_greedy_free(candidate);
        }
      }
    }
    if (best == *current) break;
    sumauma_greedy_free(*current);
    *current = best;
    ++accepted;
  }
  (*current)->proposed = proposed;
  (*current)->accepted = accepted;
  free(guide);
  return status;
}

/* Initialise a complete configuration so that callers can change only the
   experimental factor of interest without altering the pairwise defaults. */
void sumauma_profile_options_init(sumauma_profile_options *options)
{
  if (options)
    *options = (sumauma_profile_options){.alignment = sumauma_options_default(), .keep_profiles = 1};
}

/* Validate before allocation. The ordinary greedy entry points omit the
   post-root objective, preserving their original projection cost. */
static crpx_status align_family(const sumauma_sequence *sequences, size_t count,
                                const sumauma_profile_options *options, int evaluate, sumauma_greedy_result **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  const sumauma_options *a = &options->alignment;
  if (!sequences || count < 2 || a->mode != SUMAUMA_GLOBAL || a->matrix.size || a->matrix.alphabet ||
      a->matrix.values || !isfinite(options->uncertainty) || options->uncertainty < 0 ||
      !isfinite(a->scoring.match) || !isfinite(a->scoring.mismatch) || !isfinite(a->cosine_offset) ||
      !isfinite(a->scoring.gap_open) || !isfinite(a->scoring.gap_extend) ||
      a->scoring.gap_open < 0 || a->scoring.gap_extend < 0 ||
      (options->guide && options->average_linkage) || options->guide_count != (options->guide ? count - 1 : 0))
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  /* Bound all linear arrays, the heap and the counter of tested neighbours. */
  if (count > SIZE_MAX / sizeof(node) / 2 ||
      (!options->guide && count - 1 > SIZE_MAX / sizeof(pair) / (count - 1)) ||
      (count > 2 && options->refinement_rounds > SIZE_MAX / 2 / (count - 2)))
    return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);

  family f = {.count = count, .inputs = sequences, .options = options, .width = sequences->embedding.columns};
  if (!f.width) f.width = 26;
  crpx_affine_options_init(&f.gaps);
  f.gaps.mode = CRPX_AFFINE_GLOBAL_SEPARATED;
  f.gaps.open = a->scoring.gap_open;
  f.gaps.extend = a->scoring.gap_extend;
  f.leaves = calloc(count, sizeof *f.leaves);
  if (!f.leaves) return CRPX_REPORT_STATUS(CRPX_ERROR_ALLOCATION);
  crpx_status status = crpx_affine_workspace_new(&f.workspace);
  sumauma_greedy_result *r = NULL;
  for (size_t i = 0; !status && i < count; ++i) status = prepare_leaf(&f, i);
  sumauma_guide_pair *inferred = NULL;
  if (!status && options->average_linkage) {
    inferred = malloc((count - 1) * sizeof *inferred);
    status = inferred ? fixed_guide(&f, inferred) : CRPX_ERROR_ALLOCATION;
  }
  if (!status) status = build_tree(&f, inferred ? inferred : options->guide, evaluate, &r);
  free(inferred);
  if (!status) {
    double initial = r->objective_after;
    if (options->refinement_rounds && count > 2) status = refine(&f, &r);
    r->objective_before = initial;
  }
  for (size_t i = 0; i < count; ++i) free(f.leaves[i].summary.values);
  free(f.leaves);
  crpx_affine_workspace_free(f.workspace);
  if (status) sumauma_greedy_free(r);
  else *out = r;
  return CRPX_REPORT_STATUS(status);
}

/* General progressive alignment with observable leaf-pair objective. */
crpx_status sumauma_align_profiles(const sumauma_sequence *sequences, size_t count,
                                   const sumauma_profile_options *options, sumauma_greedy_result **out)
{
  sumauma_profile_options defaults;
  sumauma_profile_options_init(&defaults);
  return align_family(sequences, count, options ? options : &defaults, 1, out);
}

/* Compact greedy result with only rows, paths and merge scores. */
crpx_status sumauma_greedy(const sumauma_sequence *sequences, size_t count,
                           const sumauma_options *options, sumauma_greedy_result **out)
{
  sumauma_profile_options settings = {.alignment = options ? *options : sumauma_options_default()};
  return align_family(sequences, count, &settings, 0, out);
}

/* Preserve parent means in addition to the compact greedy result. */
crpx_status sumauma_greedy_with_profiles(const sumauma_sequence *sequences, size_t count,
                                         const sumauma_options *options, sumauma_greedy_result **out)
{
  sumauma_profile_options settings = {.alignment = options ? *options : sumauma_options_default(), .keep_profiles = 1};
  return align_family(sequences, count, &settings, 0, out);
}

/* In row-vector notation, y in the right child maps to (y-b)R + a in
   the left frame. Fit only matched columns, never placeholder gap points. */
typedef struct {
  double a[3], b[3], rotation[9];
} rigid_fit;

/* Kabsch rotation from the 3x3 cross-covariance. Complete the first two
   singular directions by cross products on both sides. This enforces a
   proper rotation and also works for coplanar points with a null third axis. */
static crpx_status fit_rotation(const double *covariance, double *rotation)
{
  double u[9], singular[3], vt[9];
  crpx_status status = crpx_svd_decompose_array(covariance, 3, 3, u, singular, vt, NULL, NULL);
  if (status) return status;
  if (singular[1] <= 64 * DBL_EPSILON * singular[0]) return CRPX_ERROR_RANK;
  for (size_t i = 0; i < 3; ++i) {
    size_t j = (i + 1) % 3, k = (i + 2) % 3;
    u[3*i + 2] = u[3*j] * u[3*k + 1] - u[3*k] * u[3*j + 1];
    vt[6 + i] = vt[j] * vt[3 + k] - vt[k] * vt[3 + j];
  }
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j)
      rotation[3*i + j] = u[3*i] * vt[j] + u[3*i + 1] * vt[3 + j] + u[3*i + 2] * vt[6 + j];
  return CRPX_OK;
}

/* Validate the borrowed path before following it a second time. Equal
   weights give each matched pair of column means one vote in the fit. */
static crpx_status superpose(const sumauma_profile *a, const sumauma_profile *b, const char *path, rigid_fit *fit)
{
  size_t i = 0, j = 0, matched = 0;
  for (const char *op = path; *op; ++op) {
    if ((*op != 'M' && *op != 'D' && *op != 'I') ||
        (*op != 'I' && i == a->rows) || (*op != 'D' && j == b->rows)) return CRPX_ERROR_INVALID_ARGUMENT;
    if (*op == 'M') {
      ++matched;
      for (size_t k = 0; k < 3; ++k) {
        fit->a[k] += a->values[3*i + k];
        fit->b[k] += b->values[3*j + k];
      }
    }
    if (*op != 'I') ++i;
    if (*op != 'D') ++j;
  }
  if (i != a->rows || j != b->rows) return CRPX_ERROR_INVALID_ARGUMENT;
  if (matched < 3) return CRPX_ERROR_RANK;
  for (size_t k = 0; k < 3; ++k) {
    fit->a[k] /= (double)matched;
    fit->b[k] /= (double)matched;
  }
  /* Centre first to avoid subtracting two large uncentred cross-products. */
  double covariance[9] = {0};
  i = j = 0;
  for (const char *op = path; *op; ++op) {
    if (*op == 'M') {
      for (size_t k = 0; k < 3; ++k)
        for (size_t l = 0; l < 3; ++l)
          covariance[3*k + l] += (b->values[3*j + k] - fit->b[k]) * (a->values[3*i + l] - fit->a[l]);
    }
    if (*op != 'I') ++i;
    if (*op != 'D') ++j;
  }
  for (size_t k = 0; k < 9; ++k)
    if (!isfinite(covariance[k])) return CRPX_ERROR_OVERFLOW;
  return fit_rotation(covariance, fit->rotation);
}

/* Pool conditional means in the left frame. The trace variance is invariant
   under rotation, so only the between-child dispersion needs transforming. */
static crpx_status coordinate_parent(node *parent, const node *a, const node *b, const char *path)
{
  rigid_fit fit = {0};
  crpx_status status = superpose(&a->summary, &b->summary, path, &fit);
  if (status) return status;
  status = allocate_node(parent, strlen(path), a->leaves + b->leaves, 3);
  if (status) return status;
  size_t i = 0, j = 0;
  for (size_t col = 0; col < parent->summary.rows; ++col) {
    double nx = path[col] == 'I' ? 0 : (double)a->leaves * a->summary.occupancy[i];
    double ny = path[col] == 'D' ? 0 : (double)b->leaves * b->summary.occupancy[j];
    double alpha = nx / (nx + ny), beta = ny / (nx + ny);
    double variance = (nx ? alpha * a->summary.variance[i] : 0) + (ny ? beta * b->summary.variance[j] : 0);
    for (size_t k = 0; k < 3; ++k) {
      double x = nx ? a->summary.values[3*i + k] : 0, y = 0;
      if (ny) {
        y = fit.a[k];
        for (size_t l = 0; l < 3; ++l) y += (b->summary.values[3*j + l] - fit.b[l]) * fit.rotation[3*l + k];
      }
      double mean = alpha * x + beta * y;
      if (nx && ny) variance += alpha * beta * (x - y) * (x - y);
      if (!isfinite(mean) || !isfinite(variance)) return CRPX_ERROR_OVERFLOW;
      parent->summary.values[3*col + k] = mean;
    }
    parent->summary.occupancy[col] = (nx + ny) / (double)parent->leaves;
    parent->summary.variance[col] = variance;
    if (nx) ++i;
    if (ny) ++j;
  }
  return CRPX_OK;
}

/* Release the summaries and their shared scalar tracks, tolerating NULL. */
void sumauma_coordinates_free(sumauma_coordinate_result *r)
{
  if (!r) return;
  for (size_t i = 0; i < r->count; ++i) free(r->profiles[i].values);
  free(r->profiles);
  free(r);
}

/* Follow existing paths without re-estimating correspondence from positions.
   A retired child has zero leaves, preventing reuse in a malformed tree. */
crpx_status sumauma_superpose_profiles(const sumauma_merge *merges, const sumauma_embedding *coordinates,
                                       size_t n, sumauma_coordinate_result **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!merges || !coordinates || n < 2) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof(node) / 2) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  node *nodes = calloc(2 * n - 1, sizeof *nodes);
  if (!nodes) return CRPX_REPORT_STATUS(CRPX_ERROR_ALLOCATION);
  crpx_status status = CRPX_OK;
  for (size_t i = 0; i < n; ++i) {
    sumauma_embedding xyz = coordinates[i];
    if (!xyz.values || xyz.columns != 3 || !xyz.rows) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    status = allocate_node(nodes + i, xyz.rows, 1, 3);
    if (status) goto done;
    for (size_t k = 0; k < 3 * xyz.rows; ++k) {
      if (!isfinite(xyz.values[k])) {
        status = CRPX_ERROR_INVALID_ARGUMENT;
        goto done;
      }
      nodes[i].summary.values[k] = xyz.values[k];
    }
    for (size_t k = 0; k < xyz.rows; ++k) nodes[i].summary.occupancy[k] = 1;
  }
  for (size_t id = n; id <= 2 * n - 2; ++id) {
    const sumauma_merge *m = merges + (id - n);
    if (m->left >= id || m->right >= id || m->left == m->right || !m->operations ||
        !nodes[m->left].leaves || !nodes[m->right].leaves) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    status = coordinate_parent(nodes + id, nodes + m->left, nodes + m->right, m->operations);
    if (status) goto done;
    nodes[m->left].leaves = nodes[m->right].leaves = 0;
  }
  /* Transfer all internal buffers only after every rotation succeeds. */
  sumauma_coordinate_result *r = calloc(1, sizeof *r);
  if (!r || !(r->profiles = calloc(n - 1, sizeof *r->profiles))) {
    free(r);
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  r->count = n - 1;
  for (size_t i = 0; i < n - 1; ++i) r->profiles[i] = nodes[n + i].summary;
  *out = r;
done:
  for (size_t i = 0; i < (status ? 2 * n - 1 : n); ++i) free(nodes[i].summary.values);
  free(nodes);
  return CRPX_REPORT_STATUS(status);
}
