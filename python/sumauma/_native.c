/* SPDX-License-Identifier: MIT */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <sumauma/alignment.h>
#include <sumauma/features.h>
#include <sumauma/greedy.h>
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
  PyObject *x, *y, *settings, *band = Py_None, *codes = Py_None;
  if (!PyArg_ParseTuple(args, "zzzzOOO!|OO:align", &a.residues, &b.residues, &a.three_di, &b.three_di,
                        &x, &y, &PyTuple_Type, &settings, &band, &codes)) return NULL;
  Py_ssize_t lag = 0, radius = 0, m = 0, n = 0;
  const char *first = NULL, *second = NULL;
  if (band != Py_None && !PyArg_ParseTuple(band, "nn", &lag, &radius)) return NULL;
  if (radius < 0 || (band != Py_None && codes != Py_None)) return error(CRPX_ERROR_INVALID_ARGUMENT);
  if (codes != Py_None && !PyArg_ParseTuple(codes, "y#y#", &first, &m, &second, &n)) return NULL;

  PyObject *result = NULL;
  if (options(settings, &o) && matrix(x, &a.embedding) && matrix(y, &b.embedding)) {
    sumauma_alignment *r = NULL;
    sumauma_workspace *w;
    crpx_status status;
    Py_BEGIN_ALLOW_THREADS
    status = sumauma_workspace_new(&w);
    if (!status) {
      if (codes != Py_None)
        status = sumauma_align_codes(w, (const uint8_t *)first, (size_t)m, (const uint8_t *)second, (size_t)n, &o, &r);
      else if (band != Py_None)
        status = sumauma_align_band(w, &a, &b, &o, (ptrdiff_t)lag, (size_t)radius, &r);
      else status = sumauma_align_with(w, &a, &b, &o, &r);
    }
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

/* Construct tuples only after returning to the interpreter. All native
   computation below uses private copies or immutable string/bytes objects. */
static PyObject *rows_tuple(const double *data, size_t n, size_t d);

static PyObject *greedy(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *labels, *vectors, *result = NULL, *rows = NULL, *merges = NULL;
  sumauma_options o = sumauma_options_default();
  int retain;
  PyObject *profiles = NULL;
  if (!PyArg_ParseTuple(args, "O!Odddp:greedy", &PyTuple_Type, &labels, &vectors, &o.scoring.gap_open,
                        &o.scoring.gap_extend, &o.cosine_offset, &retain)) return NULL;
  Py_ssize_t n = PyTuple_GET_SIZE(labels);
  if (vectors != Py_None && (!PyTuple_Check(vectors) || PyTuple_GET_SIZE(vectors) != n))
    return error(CRPX_ERROR_INVALID_ARGUMENT);
  sumauma_sequence *inputs = PyMem_Calloc((size_t)n, sizeof *inputs);
  if (!inputs) return PyErr_NoMemory();
  sumauma_greedy_result *r = NULL;
  for (Py_ssize_t i = 0; i < n; ++i) {
    if (!sequence(PyTuple_GET_ITEM(labels, i), 0, inputs + i)) goto done;
    if (vectors != Py_None) {
      if (!matrix(PyTuple_GET_ITEM(vectors, i), &inputs[i].embedding)) goto done;
      if (!inputs[i].embedding.values) {
        error(CRPX_ERROR_INVALID_ARGUMENT);
        goto done;
      }
    }
  }
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = retain ? sumauma_greedy_with_profiles(inputs, (size_t)n, &o, &r)
                  : sumauma_greedy(inputs, (size_t)n, &o, &r);
  Py_END_ALLOW_THREADS
  if (status) {
    error(status);
    goto done;
  }
  rows = PyTuple_New(n);
  merges = PyTuple_New(n - 1);
  profiles = retain ? PyTuple_New(n - 1) : Py_NewRef(Py_None);
  if (!rows || !merges || !profiles) goto done;
  for (Py_ssize_t i = 0; i < n; ++i) {
    PyObject *row = PyUnicode_FromString(r->rows[i]);
    if (!row) goto done;
    PyTuple_SET_ITEM(rows, i, row);
    if (i == n - 1) break;
    sumauma_merge m = r->merges[i];
    PyObject *merge = Py_BuildValue("(nnds)", (Py_ssize_t)m.left, (Py_ssize_t)m.right, m.score, m.operations);
    if (!merge) goto done;
    PyTuple_SET_ITEM(merges, i, merge);
    if (retain) {
      sumauma_profile p = r->profiles[i];
      PyObject *values = rows_tuple(p.values, p.rows, p.columns);
      if (!values) goto done;
      PyTuple_SET_ITEM(profiles, i, values);
    }
  }
  result = PyTuple_Pack(3, rows, merges, profiles);
done:
  Py_XDECREF(profiles);
  Py_XDECREF(rows);
  Py_XDECREF(merges);
  sumauma_greedy_free(r);
  for (Py_ssize_t i = 0; i < n; ++i) PyMem_Free((void *)inputs[i].embedding.values);
  PyMem_Free(inputs);
  return result;
}

static PyObject *peaks(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *first, *second, *result = NULL;
  Py_ssize_t minimum, separation, limit;
  double offset;
  if (!PyArg_ParseTuple(args, "OOdnnn:peaks", &first, &second, &offset, &minimum, &separation, &limit)) return NULL;
  if (minimum < 1 || separation < 1 || limit < 1) return error(CRPX_ERROR_INVALID_ARGUMENT);
  sumauma_embedding x = {0}, y = {0};
  sumauma_peak *items = NULL;
  if (!matrix(first, &x) || !matrix(second, &y)) goto done;
  size_t count = 0, capacity = (size_t)limit;
  if (capacity > x.rows + y.rows) capacity = x.rows + y.rows;
  items = PyMem_Calloc(capacity, sizeof *items);
  if (!items) {
    PyErr_NoMemory();
    goto done;
  }
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = sumauma_peaks(x, y, offset, (size_t)minimum, (size_t)separation, items, capacity, &count);
  Py_END_ALLOW_THREADS
  if (status) {
    error(status);
    goto done;
  }
  result = PyTuple_New((Py_ssize_t)count);
  for (size_t i = 0; result && i < count; ++i) {
    sumauma_peak p = items[i];
    PyObject *item = Py_BuildValue("(nndd)", (Py_ssize_t)p.lag, (Py_ssize_t)p.overlap, p.cosine_sum, p.score);
    if (!item) Py_CLEAR(result);
    else PyTuple_SET_ITEM(result, (Py_ssize_t)i, item);
  }
done:
  PyMem_Free(items);
  PyMem_Free((void *)x.values);
  PyMem_Free((void *)y.values);
  return result;
}

static PyObject *rows_tuple(const double *data, size_t n, size_t d)
{
  PyObject *rows = PyTuple_New((Py_ssize_t)n);
  if (!rows) return NULL;
  for (size_t i = 0; i < n; ++i) {
    PyObject *row = PyTuple_New((Py_ssize_t)d);
    if (!row) goto fail;
    PyTuple_SET_ITEM(rows, (Py_ssize_t)i, row);
    for (size_t j = 0; j < d; ++j) {
      PyObject *value = PyFloat_FromDouble(data[i * d + j]);
      if (!value) goto fail;
      PyTuple_SET_ITEM(row, (Py_ssize_t)j, value);
    }
  }
  return rows;
fail:
  Py_DECREF(rows);
  return NULL;
}

static PyObject *transform(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *source, *result = NULL;
  Py_ssize_t size, iterations;
  unsigned long long seed;
  int fit;
  if (!PyArg_ParseTuple(args, "OpnnK:transform", &source, &fit, &size, &iterations, &seed)) return NULL;
  if (size <= 0 || iterations <= 0) return error(CRPX_ERROR_INVALID_ARGUMENT);
  sumauma_embedding x = {0}, output;
  if (!matrix(source, &x)) goto done;
  if (fit ? ((size_t)size > x.rows || size > 256) : (size_t)size > x.columns) {
    error(CRPX_ERROR_INVALID_ARGUMENT);
    goto done;
  }
  double *data = allocate(&output, fit ? (size_t)size : x.rows, fit ? x.columns : (size_t)size);
  if (!data) goto done;
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = fit ? sumauma_fit_codebook(x, (size_t)size, (size_t)iterations, data)
               : sumauma_sketch(x, (size_t)size, (uint64_t)seed, data);
  Py_END_ALLOW_THREADS
  if (status) error(status);
  else result = rows_tuple(data, output.rows, output.columns);
  PyMem_Free(data);
done:
  PyMem_Free((void *)x.values);
  return result;
}

static PyObject *quantise(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *source, *book, *result = NULL;
  if (!PyArg_ParseTuple(args, "OO:quantise", &source, &book)) return NULL;
  sumauma_embedding x = {0}, centres = {0};
  if (!matrix(source, &x) || !matrix(book, &centres)) goto done;
  result = PyBytes_FromStringAndSize(NULL, (Py_ssize_t)x.rows);
  if (!result) goto done;
  uint8_t *data = (uint8_t *)PyBytes_AS_STRING(result);
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = sumauma_quantise(x, centres, data);
  Py_END_ALLOW_THREADS
  if (status) {
    Py_CLEAR(result);
    error(status);
  }
done:
  PyMem_Free((void *)x.values);
  PyMem_Free((void *)centres.values);
  return result;
}

static PyObject *kmers(PyObject *self, PyObject *args)
{
  (void)self;
  const char *data;
  Py_ssize_t n, k, limit;
  if (!PyArg_ParseTuple(args, "y#nn:kmers", &data, &n, &k, &limit)) return NULL;
  if (k <= 0 || limit <= 0 || !n) return error(CRPX_ERROR_INVALID_ARGUMENT);
  if (limit > n) limit = n;
  size_t count = 0, *starts = PyMem_Calloc((size_t)limit, sizeof *starts);
  if (!starts) return PyErr_NoMemory();
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = sumauma_kmers((const uint8_t *)data, (size_t)n, (size_t)k, starts, (size_t)limit, &count);
  Py_END_ALLOW_THREADS
  PyObject *result = status ? error(status) : PyTuple_New((Py_ssize_t)count);
  for (size_t i = 0; result && i < count; ++i) {
    PyObject *item = PyBytes_FromStringAndSize(data + starts[i], k);
    if (!item) Py_CLEAR(result);
    else PyTuple_SET_ITEM(result, (Py_ssize_t)i, item);
  }
  PyMem_Free(starts);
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
  PyObject *rows = rows_tuple(scores, 20, 20);
  return rows ? Py_BuildValue("(sN)", SUMAUMA_PROTEIN_ALPHABET, rows) : NULL;
}

static PyMethodDef methods[] = {
  {"greedy", greedy, METH_VARARGS, "Build a greedy profile alignment and rooted merge tree."},
  {"peaks", peaks, METH_VARARGS, "Find ungapped offsets by FFT."},
  {"transform", transform, METH_VARARGS, "Fit a codebook or sketch a matrix."},
  {"quantise", quantise, METH_VARARGS, "Encode vectors using a shared codebook."},
  {"kmers", kmers, METH_VARARGS, "Sample distinct k-mers by rolling hash."},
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
