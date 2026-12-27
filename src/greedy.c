/* SPDX-License-Identifier: MIT */
#include <sumauma/greedy.h>
#include "unit.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* A node's ID is never reused. Retiring its vector storage invalidates all
   incident heap entries without touching similarities between other nodes. */
typedef struct {
  size_t length, leaves;
  double *data;
} profile;

typedef struct {
  size_t left, right;
  double score;
} pair;

typedef struct {
  size_t size;
  pair *items;
} queue;

static int before(pair a, pair b)
{
  if (a.score != b.score) return a.score > b.score;
  if (a.left != b.left) return a.left < b.left;
  return a.right < b.right;
}

static void push(queue *q, pair item)
{
  size_t i = q->size++;
  while (i && before(item, q->items[(i - 1) / 2])) {
    q->items[i] = q->items[(i - 1) / 2];
    i = (i - 1) / 2;
  }
  q->items[i] = item;
}

/* The most recently inserted node has a cached pair with every other live
   node, so a valid candidate always exists while two or more remain. */
static pair closest(queue *q, const profile *nodes)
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
  } while (!nodes[top.left].data || !nodes[top.right].data);
  return top;
}

static crpx_status allocate_profile(profile *p, size_t length, size_t leaves, size_t stride)
{
  if (length > SIZE_MAX / sizeof(double) / stride) return CRPX_ERROR_OVERFLOW;
  *p = (profile){length, leaves, calloc(length * stride, sizeof(double))};
  return p->data ? CRPX_OK : CRPX_ERROR_ALLOCATION;
}

static crpx_status leaf(const sumauma_sequence *s, size_t dimension, profile *p)
{
  const sumauma_embedding e = s->embedding;
  if (!s->residues || !*s->residues || s->three_di || e.columns != dimension)
    return CRPX_ERROR_INVALID_ARGUMENT;
  size_t n = strlen(s->residues), stride = (dimension ? dimension : 26) + 2;
  if (dimension ? (!e.values || e.rows != n) : (e.values || e.rows)) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = allocate_profile(p, n, 1, stride);
  if (status) return status;
  for (size_t i = 0; i < n; ++i) {
    char c = s->residues[i];
    int code = c >= 'a' && c <= 'z' ? c - 'a' : c - 'A';
    if (code < 0 || code >= 26) return CRPX_ERROR_INVALID_ARGUMENT;
    double *v = p->data + i * stride;
    if (!dimension) {
      v[code] = 1;
      continue;
    }
    status = unit_vector(e.values + i * dimension, dimension, v, 1);
    if (status) return status;
  }
  return CRPX_OK;
}

/* Mean over all descendants, including absent positions as zeros. Retain the
   magnitude, which encodes both occupancy and directional agreement. */
static crpx_status ancestor(profile *p, profile a, profile b, const sumauma_alignment *path, size_t stride)
{
  crpx_status status = allocate_profile(p, path->length, a.leaves + b.leaves, stride);
  if (status) return status;
  size_t i = 0, j = 0;
  for (size_t col = 0; col < p->length; ++col) {
    char op = path->operations[col];
    const double *x = op == 'I' ? NULL : a.data + i++ * stride;
    const double *y = op == 'D' ? NULL : b.data + j++ * stride;
    double *v = p->data + col * stride;
    double norm2 = 0;
    for (size_t k = 0; k < stride - 2; ++k) {
      double left = x ? x[k] * (double)a.leaves : 0;
      double right = y ? y[k] * (double)b.leaves : 0;
      v[k] = (left + right) / (double)p->leaves;
      norm2 += v[k] * v[k];
    }
    v[stride - 2] = norm2 < 1 ? sqrt(1 - norm2) : 0;
  }
  return CRPX_OK;
}

/* The pairwise kernel normalises its input. Lift each mean into a unit vector
   using an extra coordinate, orthogonal to the other side's extra coordinate.
   The resulting cosine equals the original dot product even for zero means. */
static void swap_axis(profile p, size_t stride)
{
  if (p.leaves == 1) return;
  for (size_t i = 0; i < p.length; ++i) {
    double *last = p.data + i * stride + stride - 2;
    double tmp = last[0];
    last[0] = last[1];
    last[1] = tmp;
  }
}

static sumauma_sequence view(profile p, size_t stride)
{
  return (sumauma_sequence){.embedding = {p.data, p.length, stride}};
}

static crpx_status join(sumauma_workspace *w, const sumauma_options *options, profile *nodes, pair selected,
                        size_t stride, sumauma_merge *record, profile *parent)
{
  profile *a = nodes + selected.left, *b = nodes + selected.right;
  swap_axis(*b, stride);
  sumauma_sequence x = view(*a, stride), y = view(*b, stride);
  sumauma_alignment *path = NULL;
  crpx_status status = sumauma_align_with(w, &x, &y, options, &path);
  if (status) return status;
  if (parent) status = ancestor(parent, *a, *b, path, stride);
  *record = (sumauma_merge){selected.left, selected.right, selected.score, path->operations};
  path->operations = NULL;
  sumauma_alignment_free(path);
  free(a->data);
  free(b->data);
  a->data = b->data = NULL;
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

static crpx_status build_tree(const sumauma_sequence *sequences, size_t count, const sumauma_options *options,
                              int retain, sumauma_greedy_result **out)
{
  if (!out) return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!sequences || count < 2 || (options && options->mode != SUMAUMA_GLOBAL))
    return CRPX_REPORT_STATUS(CRPX_ERROR_INVALID_ARGUMENT);
  /* The initial triangle and all subsequent updates contain (count-1)^2
     scores in total. This bound also keeps the linear array sizes safe. */
  if (count - 1 > SIZE_MAX / sizeof(pair) / (count - 1))
    return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  size_t dimension = sequences[0].embedding.columns;
  if (dimension > SIZE_MAX - 2) return CRPX_REPORT_STATUS(CRPX_ERROR_OVERFLOW);
  size_t stride = (dimension ? dimension : 26) + 2;
  size_t root = 2 * count - 2;
  sumauma_workspace *w = NULL;
  crpx_status status = sumauma_workspace_new(&w);
  if (status) return status;
  sumauma_greedy_result *r = calloc(1, sizeof *r);
  profile *nodes = calloc(root + 1, sizeof *nodes);
  queue q = {0, malloc((count - 1) * (count - 1) * sizeof(pair))};
  sumauma_sequence *targets = malloc(count * sizeof *targets);
  size_t *ids = malloc(count * sizeof *ids);
  double *scores = malloc(count * sizeof *scores);
  if (!r || !nodes || !q.items || !targets || !ids || !scores) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  r->count = count;
  r->rows = calloc(count, sizeof *r->rows);
  r->merges = calloc(count - 1, sizeof *r->merges);
  if (retain) r->profiles = calloc(count - 1, sizeof *r->profiles);
  if (!r->rows || !r->merges || (retain && !r->profiles)) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }

  for (size_t id = 0; id <= root; ++id) {
    if (id < count) status = leaf(sequences + id, dimension, nodes + id);
    else status = join(w, options, nodes, closest(&q, nodes), stride, r->merges + (id - count),
                       id == root && !retain ? NULL : nodes + id);
    if (status) break;
    if (retain && id >= count) {
      /* Preserve this node's original length and omit the two auxiliary
         axes. The live profile already passed the larger allocation check. */
      size_t d = stride - 2, length = nodes[id].length;
      double *values = malloc(length * d * sizeof *values);
      if (!values) {
        status = CRPX_ERROR_ALLOCATION;
        break;
      }
      for (size_t i = 0; i < length; ++i)
        memcpy(values + i * d, nodes[id].data + i * stride, d * sizeof *values);
      r->profiles[id - count] = (sumauma_profile){values, length, d};
    }
    if (id == root) break;
    if (!id) continue;
    /* Add only the new node's row. Global cosine scoring and affine gap
       penalties are symmetric, so use the new node as the shared query. */
    size_t live = 0;
    for (size_t i = 0; i < id; ++i) {
      if (!nodes[i].data) continue;
      ids[live] = i;
      targets[live++] = view(nodes[i], stride);
    }
    swap_axis(nodes[id], stride);
    sumauma_sequence query = view(nodes[id], stride);
    status = sumauma_score_many(w, &query, targets, live, options, scores);
    if (status) break;
    swap_axis(nodes[id], stride);
    for (size_t k = 0; k < live; ++k) {
      size_t m = nodes[ids[k]].length, n = nodes[id].length;
      push(&q, (pair){ids[k], id, scores[k] / (double)(m > n ? m : n)});
    }
  }
  if (!status) status = project(r, sequences);
done:
  if (nodes)
    for (size_t i = 0; i <= root; ++i) free(nodes[i].data);
  free(nodes);
  free(q.items);
  free(targets);
  free(ids);
  free(scores);
  sumauma_workspace_free(w);
  if (status) sumauma_greedy_free(r);
  else *out = r;
  return CRPX_REPORT_STATUS(status);
}

crpx_status sumauma_greedy(const sumauma_sequence *sequences, size_t count,
                           const sumauma_options *options, sumauma_greedy_result **out)
{
  return build_tree(sequences, count, options, 0, out);
}

crpx_status sumauma_greedy_with_profiles(const sumauma_sequence *sequences, size_t count,
                                         const sumauma_options *options, sumauma_greedy_result **out)
{
  return build_tree(sequences, count, options, 1, out);
}
