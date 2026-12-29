/* SPDX-License-Identifier: MIT */
/* Included from _native.c to share matrix conversion and status handling. */
#include <curupixa/reduction.h>

/* Each immutable reference retains its training mean and axes. Keep both
   dimensions beside it to validate shapes before passing bare pointers. */
typedef struct {
  crpx_pca_reference *reference;
  size_t width, rank;
} context_basis;

static const char basis_name[] = "sumauma.context_basis";

static void free_basis(PyObject *capsule)
{
  context_basis *basis = PyCapsule_GetPointer(capsule, basis_name);
  crpx_pca_reference_free(basis->reference);
  PyMem_Free(basis);
}

/* Fit once on pooled training windows. The capsule owns the fitted basis
   independently of the input matrix and can be shared across readers. */
static PyObject *fit_basis(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *rows;
  Py_ssize_t rank;
  if (!PyArg_ParseTuple(args, "On:fit_basis", &rows, &rank)) return NULL;
  if (rank <= 0) return error(CRPX_ERROR_INVALID_ARGUMENT);
  context_basis *basis = PyMem_Calloc(1, sizeof *basis);
  if (!basis) return PyErr_NoMemory();
  sumauma_embedding x = {0};
  PyObject *result = NULL;
  if (matrix(rows, &x)) {
    basis->width = x.columns;
    basis->rank = (size_t)rank;
    crpx_status status;
    Py_BEGIN_ALLOW_THREADS
    status = crpx_pca_reference_new(x.values, x.rows, x.columns, basis->rank, &basis->reference);
    Py_END_ALLOW_THREADS
    if (status) error(status);
    else result = PyCapsule_New(basis, basis_name, free_basis);
  }
  PyMem_Free((void *)x.values);
  if (!result) {
    crpx_pca_reference_free(basis->reference);
    PyMem_Free(basis);
  }
  return result;
}

/* Columns of the reconstruction operator are the fitted principal axes.
   Reconstructing zero coefficients recovers the reference mean without
   depending on the internal centring representation. */
static PyObject *basis_parameters(PyObject *self, PyObject *capsule)
{
  (void)self;
  context_basis *basis = PyCapsule_GetPointer(capsule, basis_name);
  if (!basis) return NULL;
  size_t p = basis->width, r = basis->rank;
  double *mean = PyMem_Malloc(p * sizeof *mean);
  double *components = PyMem_Calloc(p * r, sizeof *components);
  PyObject *result = NULL;
  if (!mean || !components) {
    PyErr_NoMemory();
    goto done;
  }
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = crpx_pca_reconstruct(basis->reference, components, 1, mean);
  const double *axes = crpx_pca_axes(basis->reference);
  for (size_t i = 0; i < p; ++i)
    for (size_t j = 0; j < r; ++j) components[i * r + j] = axes[j * p + i];
  Py_END_ALLOW_THREADS
  if (status) error(status);
  else {
    PyObject *row = rows_tuple(mean, 1, p);
    if (row) {
      PyObject *matrix_rows = rows_tuple(components, p, r);
      if (matrix_rows) result = Py_BuildValue("(ON)", PyTuple_GET_ITEM(row, 0), matrix_rows);
      Py_DECREF(row);
    }
  }
done:
  PyMem_Free(mean);
  PyMem_Free(components);
  return result;
}

/* Expand a single unit into ordered windows or apply an existing projection.
   Never expand a concatenation of training units across unit boundaries. */
static PyObject *context_rows(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *rows, *capsule, *result = NULL;
  Py_ssize_t radius;
  if (!PyArg_ParseTuple(args, "OnO:context_rows", &rows, &radius, &capsule)) return NULL;
  context_basis *basis = NULL;
  if (capsule != Py_None) {
    basis = PyCapsule_GetPointer(capsule, basis_name);
    if (!basis) return NULL;
  }
  sumauma_embedding x = {0}, output = {0};
  if (!matrix(rows, &x)) goto done;
  if (!x.columns || radius < 0 || (basis && (x.columns != basis->width || radius))) {
    error(CRPX_ERROR_INVALID_ARGUMENT);
    goto done;
  }
  size_t width = basis ? basis->rank : x.columns;
  if ((size_t)radius > (SIZE_MAX / width - 1) / 2) {
    error(CRPX_ERROR_OVERFLOW);
    goto done;
  }
  width *= 2 * (size_t)radius + 1;
  double *data = allocate(&output, x.rows, width);
  if (!data) goto done;
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = basis ? crpx_pca_transform(basis->reference, x.values, x.rows, data)
                 : sumauma_context_windows(x, (size_t)radius, data);
  Py_END_ALLOW_THREADS
  if (status) error(status);
  else result = rows_tuple(data, x.rows, width);
done:
  PyMem_Free((void *)output.values);
  PyMem_Free((void *)x.values);
  return result;
}

/* Inputs are immutable byte strings of corresponding, ungapped codes. */
static PyObject *pair_scores(PyObject *self, PyObject *args)
{
  (void)self;
  const char *x, *y;
  Py_ssize_t n, m, states;
  double pseudocount;
  if (!PyArg_ParseTuple(args, "y#y#nd:pair_scores", &x, &n, &y, &m, &states, &pseudocount)) return NULL;
  if (n != m || states < 1 || states > 256) return error(CRPX_ERROR_INVALID_ARGUMENT);
  size_t width = (size_t)states;
  double *scores = PyMem_Malloc(width * width * sizeof *scores);
  if (!scores) return PyErr_NoMemory();
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = sumauma_pair_scores(width, (const uint8_t *)x, (const uint8_t *)y, (size_t)n, pseudocount, scores);
  Py_END_ALLOW_THREADS
  PyObject *result = status ? error(status) : rows_tuple(scores, width, width);
  PyMem_Free(scores);
  return result;
}

/* Return positions, preserving repeated words at different locations. */
static PyObject *minimisers(PyObject *self, PyObject *args)
{
  (void)self;
  const char *data;
  Py_ssize_t n, k, width;
  if (!PyArg_ParseTuple(args, "y#nn:minimisers", &data, &n, &k, &width)) return NULL;
  if (!n || k < 1 || width < 1) return error(CRPX_ERROR_INVALID_ARGUMENT);
  if (n < k || n - k + 1 < width) return PyTuple_New(0);
  size_t count, *positions = PyMem_Calloc((size_t)n, sizeof *positions);
  if (!positions) return PyErr_NoMemory();
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = sumauma_minimisers((const uint8_t *)data, (size_t)n, (size_t)k, (size_t)width, positions, &count);
  Py_END_ALLOW_THREADS
  PyObject *result = status ? error(status) : PyTuple_New((Py_ssize_t)count);
  for (size_t i = 0; result && i < count; ++i) {
    PyObject *position = PyLong_FromSize_t(positions[i]);
    if (!position) Py_CLEAR(result);
    else PyTuple_SET_ITEM(result, (Py_ssize_t)i, position);
  }
  PyMem_Free(positions);
  return result;
}

#define SUMAUMA_CONTEXT_METHODS \
  {"basis_parameters", basis_parameters, METH_O, "Return the training mean and reconstruction matrix."}, \
  {"fit_basis", fit_basis, METH_VARARGS, "Fit a shared PCA basis on training windows."}, \
  {"context_rows", context_rows, METH_VARARGS, "Expand windows or project onto a training basis."}, \
  {"pair_scores", pair_scores, METH_VARARGS, "Estimate symmetric log odds from aligned pairs."}, \
  {"minimisers", minimisers, METH_VARARGS, "Return positions of local minimum word hashes."},
