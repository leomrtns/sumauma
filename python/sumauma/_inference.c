/* SPDX-License-Identifier: MIT */
/* Included by _native.c so matrix conversion and status reporting have one
   implementation. A capsule owns each immutable Gaussian preparation. */
#include <sumauma/inference.h>
#include <curupixa/transforms.h>

static void gaussian_capsule_free(PyObject *capsule)
{
  sumauma_gaussian_inverse_free(PyCapsule_GetPointer(capsule, "sumauma.gaussian"));
}

static PyObject *gaussian_prepare(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *operator, *result = NULL;
  double noise, prior;
  sumauma_embedding view = {0};
  if (!PyArg_ParseTuple(args, "Odd", &operator, &noise, &prior)) return NULL;
  if (matrix(operator, &view)) {
    sumauma_gaussian_inverse *inverse = NULL;
    crpx_status status;
    Py_BEGIN_ALLOW_THREADS
    status = sumauma_gaussian_inverse_new(view, noise, prior, &inverse);
    Py_END_ALLOW_THREADS
    if (status) error(status);
    else {
      PyObject *capsule = PyCapsule_New(inverse, "sumauma.gaussian", gaussian_capsule_free);
      if (!capsule) sumauma_gaussian_inverse_free(inverse);
      else result = Py_BuildValue("(NN)", capsule, rows_tuple(inverse->covariance, inverse->coefficients,
                                                             inverse->coefficients));
    }
  }
  PyMem_Free((void *)view.values);
  return result;
}

/* Observations arrive as a single-column matrix to reuse validated numeric
   buffer conversion. Prediction and joint sampling release the interpreter. */
static PyObject *gaussian_predict(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *capsule, *observations, *result = NULL;
  Py_ssize_t draws;
  unsigned long long seed;
  sumauma_embedding view = {0};
  if (!PyArg_ParseTuple(args, "OOnK", &capsule, &observations, &draws, &seed)) return NULL;
  sumauma_gaussian_inverse *inverse = PyCapsule_GetPointer(capsule, "sumauma.gaussian");
  if (!inverse) return NULL;
  if (draws < 0 || !matrix(observations, &view)) goto done;
  if (view.rows != inverse->observations || view.columns != 1) { error(CRPX_ERROR_INVALID_ARGUMENT); goto done; }
  sumauma_embedding output;
  double *means = allocate(&output, 1, inverse->coefficients), *samples = NULL;
  if (!means) goto done;
  if (draws) {
    samples = allocate(&output, (size_t)draws, inverse->coefficients);
    if (!samples) { PyMem_Free(means); goto done; }
  }
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = sumauma_gaussian_inverse_predict(inverse, view.values, means);
  if (!status && draws) status = sumauma_gaussian_inverse_sample(inverse, means, (size_t)draws, seed, samples);
  Py_END_ALLOW_THREADS
  if (status) error(status);
  else result = rows_tuple(draws ? samples : means, draws ? (size_t)draws : 1, inverse->coefficients);
  PyMem_Free(means);
  PyMem_Free(samples);
done:
  if (draws < 0) error(CRPX_ERROR_INVALID_ARGUMENT);
  PyMem_Free((void *)view.values);
  return result;
}

static PyObject *pair_hmm_posterior(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *pairs, *first, *second, *transitions, *start, *end, *result = NULL;
  if (!PyArg_ParseTuple(args, "OOOOOO", &pairs, &first, &second, &transitions, &start, &end)) return NULL;
  sumauma_embedding values[6] = {{0}};
  PyObject *sources[] = {pairs, first, second, transitions, start, end};
  for (size_t i = 0; i < 6; ++i) if (!matrix(sources[i], values+i)) goto done;
  if (!values[0].values || values[1].rows != values[0].rows || values[2].rows != values[0].columns ||
      values[1].columns != 1 || values[2].columns != 1 || values[3].rows != 3 || values[3].columns != 3 ||
      values[4].rows != 1 || values[4].columns != 3 || values[5].rows != 1 || values[5].columns != 3) {
    error(CRPX_ERROR_INVALID_ARGUMENT); goto done;
  }
  sumauma_pair_hmm model;
  memcpy(model.start, values[4].values, sizeof model.start);
  memcpy(model.end, values[5].values, sizeof model.end);
  memcpy(model.transition, values[3].values, sizeof model.transition);
  sumauma_alignment_posterior *posterior = NULL;
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = sumauma_pair_hmm_posterior(values[0], values[1].values, values[2].values, &model, &posterior);
  Py_END_ALLOW_THREADS
  if (status) error(status);
  else result = Py_BuildValue("(dN)", posterior->log_likelihood,
                              rows_tuple(posterior->matches, posterior->rows, posterior->columns));
  sumauma_alignment_posterior_free(posterior);
done:
  for (size_t i = 0; i < 6; ++i) PyMem_Free((void *)values[i].values);
  return result;
}

/* Raw dot products preserve spectral intensities, unlike cosine peak scoring. */
static PyObject *cross_correlate(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *first, *second, *result = NULL;
  sumauma_embedding x = {0}, y = {0}, output;
  if (!PyArg_ParseTuple(args, "OO", &first, &second)) return NULL;
  if (!matrix(first, &x) || !matrix(second, &y)) goto done;
  if (!x.rows || !y.rows || x.columns != y.columns) { error(CRPX_ERROR_INVALID_ARGUMENT); goto done; }
  if (x.rows > SIZE_MAX - y.rows) { error(CRPX_ERROR_OVERFLOW); goto done; }
  double *sums = allocate(&output, 1, x.rows+y.rows-1);
  if (!sums) goto done;
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = crpx_cross_correlate(x.values, x.rows, y.values, y.rows, x.columns, NULL, sums);
  Py_END_ALLOW_THREADS
  if (status) error(status);
  else result = rows_tuple(sums, 1, output.columns);
  PyMem_Free(sums);
done:
  PyMem_Free((void *)x.values);
  PyMem_Free((void *)y.values);
  return result;
}
#define SUMAUMA_INFERENCE_METHODS \
  {"gaussian_prepare", gaussian_prepare, METH_VARARGS, "Prepare a Gaussian inverse."}, \
  {"gaussian_predict", gaussian_predict, METH_VARARGS, "Apply or sample a Gaussian inverse."}, \
  {"pair_hmm_posterior", pair_hmm_posterior, METH_VARARGS, "Sum over indel paths."}, \
  {"cross_correlate", cross_correlate, METH_VARARGS, "Correlate rows without normalisation."},

#ifdef SUMAUMA_PROTEIN_MODELS
#include <curupixa/tree.h>
#endif
/* Use the public reader to preserve quoted labels and multifurcations.
   Reading labels does not assign biological meaning to the stored root. */
static PyObject *newick_leaves(PyObject *self, PyObject *args)
{
  (void)self;
  const char *text;
  if (!PyArg_ParseTuple(args, "s:newick_leaves", &text)) return NULL;
#ifdef SUMAUMA_PROTEIN_MODELS
  crpx_tree *tree = NULL;
  size_t offset;
  crpx_status status = crpx_tree_new_from_newick(text, &tree, &offset);
  PyObject *labels = NULL;
  if (status) return error(status);
  labels = PyList_New(0);
  for (size_t node = 0; labels && node < crpx_tree_node_count(tree); ++node) {
    if (crpx_tree_first_child(tree, (crpx_node_id)node) != CRPX_NODE_NONE) continue;
    const char *label = crpx_tree_get_label(tree, (crpx_node_id)node);
    if (!label || !*label) {
      Py_CLEAR(labels);
      error(CRPX_ERROR_INVALID_ARGUMENT);
      break;
    }
    PyObject *name = PyUnicode_FromString(label);
    if (!name || PyList_Append(labels, name)) Py_CLEAR(labels);
    Py_XDECREF(name);
  }
  crpx_tree_free(tree);
  return labels;
#else
  return error(CRPX_ERROR_UNSUPPORTED);
#endif
}

#ifdef SUMAUMA_PROTEIN_MODELS
#include <curupixa/sequence_models.h>
#endif
/* Substitutions use Curupixa at fixed t. Indel parameters stay explicit. */
static PyObject *protein_emissions(PyObject *self, PyObject *args)
{
  (void)self;
  const char *name;
  double distance;
  if (!PyArg_ParseTuple(args, "sd:protein_emissions", &name, &distance)) return NULL;
#ifdef SUMAUMA_PROTEIN_MODELS
  if (!isfinite(distance) || distance < 0) return error(CRPX_ERROR_INVALID_ARGUMENT);
  crpx_protein_matrix id;
  if (!strcmp(name, "lg")) id = CRPX_PROTEIN_LG;
  else if (!strcmp(name, "wag")) id = CRPX_PROTEIN_WAG;
  else return error(CRPX_ERROR_INVALID_ARGUMENT);
  crpx_substitution_model *model = NULL;
  crpx_status status;
  double joint[400], pi[20];
  Py_BEGIN_ALLOW_THREADS
  status = crpx_substitution_model_new_protein(id, NULL, &model);
  if (!status) status = crpx_substitution_model_compute_transition_matrix(model, distance, CRPX_BRANCH_FIXED, joint, 400);
  if (!status) {
    memcpy(pi, crpx_substitution_model_frequencies(model), sizeof pi);
    for (size_t i = 0; i < 400; ++i) joint[i] *= pi[i / 20];
  }
  crpx_substitution_model_free(model);
  Py_END_ALLOW_THREADS
  if (status) return error(status);
  return Py_BuildValue("(NN)", rows_tuple(joint,20,20), rows_tuple(pi,1,20));
#else
  return error(CRPX_ERROR_UNSUPPORTED);
#endif
}
