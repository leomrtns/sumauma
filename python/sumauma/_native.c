/* SPDX-License-Identifier: MIT */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <sumauma/alignment.h>
#include <stdint.h>
#include <string.h>

/* Copy arbitrary numeric rows into a stable C matrix. Keep tuple references
   while conversion may run user code. The caller frees even a partial copy. */
static int matrix(PyObject *source, sumauma_sequence *seq)
{
  if (source == Py_None) return 1;
  PyObject *rows = PySequence_Tuple(source);
  if (!rows) return 0;
  PyObject *row = NULL;
  size_t n = (size_t)PyTuple_GET_SIZE(rows);
  if (!n || n != strlen(seq->residues)) {
    PyErr_SetString(PyExc_ValueError, "expected one embedding row per residue");
    goto fail;
  }
  double *data = NULL;
  for (size_t i = 0; i < n; ++i) {
    row = PySequence_Tuple(PyTuple_GET_ITEM(rows, (Py_ssize_t)i));
    if (!row) goto fail;
    size_t d = (size_t)PyTuple_GET_SIZE(row);
    if (!d || (i && d != seq->embedding.columns)) {
      PyErr_SetString(PyExc_ValueError, "embedding rows must have the same positive width");
      goto fail;
    }
    if (!i) {
      if (d > SIZE_MAX / sizeof(double) / n || !(data = PyMem_Malloc(n * d * sizeof(double)))) {
        PyErr_NoMemory();
        goto fail;
      }
      seq->embedding = (sumauma_embedding){data, n, d};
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

static PyObject *align_pair(PyObject *self, PyObject *args)
{
  (void)self;
  sumauma_sequence a = {0}, b = {0};
  sumauma_scoring p;
  PyObject *x, *y;
  if (!PyArg_ParseTuple(args, "sszzOOdddd:align", &a.residues, &b.residues, &a.three_di, &b.three_di,
                        &x, &y, &p.match, &p.mismatch, &p.gap_open, &p.gap_extend)) return NULL;

  PyObject *result = NULL;
  if (matrix(x, &a) && matrix(y, &b)) {
    sumauma_alignment *r = NULL;
    crpx_status status;
    Py_BEGIN_ALLOW_THREADS
    status = sumauma_align(&a, &b, &p, &r);
    Py_END_ALLOW_THREADS
    if (status == CRPX_ERROR_ALLOCATION) PyErr_NoMemory();
    else if (status == CRPX_ERROR_OVERFLOW) PyErr_SetString(PyExc_OverflowError, crpx_status_string(status));
    else if (status) PyErr_SetString(PyExc_ValueError, crpx_status_string(status));
    else result = Py_BuildValue("(dsszz)", r->score, r->first, r->second, r->first_3di, r->second_3di);
    sumauma_alignment_free(r);
  }
  PyMem_Free((void *)a.embedding.values);
  PyMem_Free((void *)b.embedding.values);
  return result;
}

static PyMethodDef methods[] = {
  {"align", align_pair, METH_VARARGS, "Run the native global aligner."},
  {NULL, NULL, 0, NULL}
};

static struct PyModuleDef module = {
  PyModuleDef_HEAD_INIT, .m_name = "_native", .m_size = -1, .m_methods = methods
};

PyMODINIT_FUNC PyInit__native(void)
{
  return PyModule_Create(&module);
}
