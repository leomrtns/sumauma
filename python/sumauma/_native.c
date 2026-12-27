/* SPDX-License-Identifier: MIT */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <sumauma/alignment.h>
#include <stdint.h>
#include <string.h>

static PyObject *error(crpx_status status)
{
  if (status == CRPX_ERROR_ALLOCATION) return PyErr_NoMemory();
  PyObject *type = PyExc_ValueError;
  if (status == CRPX_ERROR_OVERFLOW) type = PyExc_OverflowError;
  if (status == CRPX_ERROR_UNSUPPORTED) type = PyExc_NotImplementedError;
  PyErr_SetString(type, crpx_status_string(status));
  return NULL;
}

static double *allocate(sumauma_embedding *e, size_t n, size_t d)
{
  if (!n || !d) {
    PyErr_SetString(PyExc_ValueError, "expected a nonempty matrix");
    return NULL;
  }
  if (d > SIZE_MAX / sizeof(double) / n) {
    PyErr_SetString(PyExc_OverflowError, "matrix dimensions too large");
    return NULL;
  }
  double *data = PyMem_Malloc(n * d * sizeof(double));
  if (!data) PyErr_NoMemory();
  *e = (sumauma_embedding){data, n, d};
  return data;
}

/* Copy before releasing the GIL. Contiguous native float arrays avoid
   creating one Python object per coordinate. memcpy also handles unaligned
   buffer exports. The caller frees the copy on every exit path. */
static int matrix(PyObject *source, sumauma_embedding *e)
{
  if (source == Py_None) return 1;
  if (PyObject_CheckBuffer(source)) {
    Py_buffer view;
    if (PyObject_GetBuffer(source, &view, PyBUF_STRIDES | PyBUF_FORMAT) < 0) return 0;
    int f32 = !strcmp(view.format, "f") && view.itemsize == sizeof(float);
    int f64 = !strcmp(view.format, "d") && view.itemsize == sizeof(double);
    if (view.ndim == 2 && (f32 || f64) && PyBuffer_IsContiguous(&view, 'C')) {
      double *data = allocate(e, (size_t)view.shape[0], (size_t)view.shape[1]);
      if (data && f64) memcpy(data, view.buf, e->rows * e->columns * sizeof(double));
      if (data && f32) {
        for (size_t i = 0; i < e->rows * e->columns; ++i) {
          float x;
          memcpy(&x, (const char *)view.buf + i * sizeof x, sizeof x);
          data[i] = x;
        }
      }
      PyBuffer_Release(&view);
      return data != NULL;
    }
    PyBuffer_Release(&view);
  }
  PyObject *rows = PySequence_Tuple(source);
  if (!rows) return 0;
  PyObject *row = NULL;
  size_t n = (size_t)PyTuple_GET_SIZE(rows);
  double *data = NULL;
  if (!n) {
    PyErr_SetString(PyExc_ValueError, "expected a nonempty matrix");
    goto fail;
  }
  for (size_t i = 0; i < n; ++i) {
    row = PySequence_Tuple(PyTuple_GET_ITEM(rows, (Py_ssize_t)i));
    if (!row) goto fail;
    size_t d = (size_t)PyTuple_GET_SIZE(row);
    if (!i) {
      data = allocate(e, n, d);
      if (!data) goto fail;
    } else if (d != e->columns) {
      PyErr_SetString(PyExc_ValueError, "matrix rows must have equal width");
      goto fail;
    }
    for (size_t j = 0; j < d; ++j) {
      data[i * d + j] = PyFloat_AsDouble(PyTuple_GET_ITEM(row, (Py_ssize_t)j));
      if (PyErr_Occurred()) goto fail;
    }
    Py_CLEAR(row);
  }
  Py_DECREF(rows);
  return 1;
fail:
  Py_XDECREF(row);
  Py_DECREF(rows);
  return 0;
}

static int options(PyObject *args, sumauma_options *o)
{
  const char *mode;
  PyObject *table;
  sumauma_scoring *p = &o->scoring;
  if (!PyArg_ParseTuple(args, "sOddddd", &mode, &table, &p->match, &p->mismatch, &p->gap_open,
                        &p->gap_extend, &o->cosine_offset)) return 0;
  if (!strcmp(mode, "global")) o->mode = SUMAUMA_GLOBAL;
  else if (!strcmp(mode, "local")) o->mode = SUMAUMA_LOCAL;
  else if (!strcmp(mode, "semiglobal")) o->mode = SUMAUMA_SEMIGLOBAL;
  else {
    PyErr_SetString(PyExc_ValueError, "mode must be global, local or semiglobal");
    return 0;
  }
  if (table == Py_None) return 1;
  if (!PyTuple_Check(table)) {
    PyErr_SetString(PyExc_TypeError, "matrix must be an (alphabet, rows) tuple");
    return 0;
  }
  PyObject *rows;
  const char *alphabet;
  if (!PyArg_ParseTuple(table, "sO", &alphabet, &rows)) return 0;
  sumauma_embedding e = {0};
  int ok = matrix(rows, &e);
  o->matrix = (sumauma_matrix){alphabet, e.values, e.rows};
  if (!ok) return 0;
  if (!e.rows || e.rows != e.columns || e.rows != strlen(alphabet)) {
    PyErr_SetString(PyExc_ValueError, "expected a square matrix matching the alphabet");
    return 0;
  }
  return 1;
}

static PyObject *align_pair(PyObject *self, PyObject *args)
{
  (void)self;
  sumauma_sequence a = {0}, b = {0};
  sumauma_options o = {0};
  PyObject *x, *y, *settings;
  if (!PyArg_ParseTuple(args, "zzzzOOO!:align", &a.residues, &b.residues, &a.three_di, &b.three_di,
                        &x, &y, &PyTuple_Type, &settings)) return NULL;

  PyObject *result = NULL;
  if (options(settings, &o) && matrix(x, &a.embedding) && matrix(y, &b.embedding)) {
    sumauma_alignment *r = NULL;
    sumauma_workspace *w;
    crpx_status status;
    Py_BEGIN_ALLOW_THREADS
    status = sumauma_workspace_new(&w);
    if (!status) status = sumauma_align_with(w, &a, &b, &o, &r);
    sumauma_workspace_free(w);
    Py_END_ALLOW_THREADS
    if (status) error(status);
    else result = Py_BuildValue("((dzzzz)nnnns)", r->score, r->first, r->second, r->first_3di, r->second_3di,
                               (Py_ssize_t)r->first_start, (Py_ssize_t)r->first_end,
                               (Py_ssize_t)r->second_start, (Py_ssize_t)r->second_end, r->operations);
    sumauma_alignment_free(r);
  }
  PyMem_Free((void *)o.matrix.values);
  PyMem_Free((void *)a.embedding.values);
  PyMem_Free((void *)b.embedding.values);
  return result;
}

static int sequence(PyObject *obj, int vectors, sumauma_sequence *s)
{
  if (vectors) return matrix(obj, &s->embedding);
  if (!PyUnicode_Check(obj)) {
    PyErr_SetString(PyExc_TypeError, "expected a sequence string or vectors=True");
    return 0;
  }
  Py_ssize_t size;
  s->residues = PyUnicode_AsUTF8AndSize(obj, &size);
  if (!s->residues) return 0;
  if (memchr(s->residues, 0, (size_t)size)) {
    PyErr_SetString(PyExc_ValueError, "embedded NUL in sequence");
    return 0;
  }
  return 1;
}

static PyObject *score_many(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *query, *targets, *settings, *result = NULL;
  int vectors;
  if (!PyArg_ParseTuple(args, "OO!pO!:score_many", &query, &PyTuple_Type, &targets, &vectors,
                        &PyTuple_Type, &settings)) return NULL;
  Py_ssize_t n = PyTuple_GET_SIZE(targets);
  sumauma_sequence a = {0}, *b = PyMem_Calloc((size_t)n, sizeof *b);
  double *scores = PyMem_Calloc((size_t)n, sizeof *scores);
  sumauma_options o = {0};
  if (!b || !scores) {
    PyErr_NoMemory();
    goto done;
  }
  if (!options(settings, &o) || !sequence(query, vectors, &a)) goto done;
  for (Py_ssize_t i = 0; i < n; ++i)
    if (!sequence(PyTuple_GET_ITEM(targets, i), vectors, &b[i])) goto done;
  sumauma_workspace *w;
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = sumauma_workspace_new(&w);
  if (!status) status = sumauma_score_many(w, &a, b, (size_t)n, &o, scores);
  sumauma_workspace_free(w);
  Py_END_ALLOW_THREADS
  if (status) {
    error(status);
    goto done;
  }
  result = PyList_New(n);
  for (Py_ssize_t i = 0; result && i < n; ++i) {
    PyObject *score = PyFloat_FromDouble(scores[i]);
    if (!score) Py_CLEAR(result);
    else PyList_SET_ITEM(result, i, score);
  }
done:
  if (b && vectors)
    for (Py_ssize_t i = 0; i < n; ++i) PyMem_Free((void *)b[i].embedding.values);
  PyMem_Free((void *)o.matrix.values);
  PyMem_Free((void *)a.embedding.values);
  PyMem_Free(b);
  PyMem_Free(scores);
  return result;
}

static PyObject *protein_matrix(PyObject *self, PyObject *args)
{
  (void)self;
  const char *model;
  double distance, scores[400];
  if (!PyArg_ParseTuple(args, "sd:protein_matrix", &model, &distance)) return NULL;
  crpx_status status = sumauma_protein_matrix(model, distance, scores);
  if (status) return error(status);
  PyObject *rows = PyTuple_New(20);
  if (!rows) return NULL;
  for (int i = 0; i < 20; ++i) {
    PyObject *row = PyTuple_New(20);
    if (!row) goto fail;
    PyTuple_SET_ITEM(rows, i, row);
    for (int j = 0; j < 20; ++j) {
      PyObject *value = PyFloat_FromDouble(scores[i * 20 + j]);
      if (!value) goto fail;
      PyTuple_SET_ITEM(row, j, value);
    }
  }
  return Py_BuildValue("(sN)", SUMAUMA_PROTEIN_ALPHABET, rows);
fail:
  Py_DECREF(rows);
  return NULL;
}

static PyMethodDef methods[] = {
  {"align", align_pair, METH_VARARGS, "Run the native aligner."},
  {"score_many", score_many, METH_VARARGS, "Score one query against a batch."},
  {"protein_matrix", protein_matrix, METH_VARARGS,
   "protein_matrix(model, distance) returns (alphabet, rows) of natural log odds for lg, wag, jtt or dayhoff."},
  {NULL, NULL, 0, NULL}
};

static struct PyModuleDef module = {
  PyModuleDef_HEAD_INIT, .m_name = "_native", .m_size = -1, .m_methods = methods
};

PyMODINIT_FUNC PyInit__native(void)
{
  return PyModule_Create(&module);
}
