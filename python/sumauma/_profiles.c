/* SPDX-License-Identifier: MIT */
/* Included by _native.c to share validated, copied matrix inputs. */

/* Copy a scalar track before releasing its owner in the C result. */
static PyObject *profile_track(const double *data, size_t length)
{
  PyObject *track = PyTuple_New((Py_ssize_t)length);
  if (!track) return NULL;
  for (size_t i = 0; i < length; ++i) {
    PyObject *item = PyFloat_FromDouble(data[i]);
    if (!item) {
      Py_DECREF(track);
      return NULL;
    }
    PyTuple_SET_ITEM(track, (Py_ssize_t)i, item);
  }
  return track;
}

/* The original greedy API returns just the means. Richer results include
   occupancy and conditional variance in each parent's own coordinates. */
static PyObject *profile_tuple(const sumauma_profile *p, int detailed)
{
  PyObject *means = rows_tuple(p->values, p->rows, p->columns);
  if (!means || !detailed) return means;
  PyObject *occupancy = profile_track(p->occupancy, p->rows);
  PyObject *variance = occupancy ? profile_track(p->variance, p->rows) : NULL;
  PyObject *result = variance ? PyTuple_Pack(3, means, occupancy, variance) : NULL;
  Py_XDECREF(variance);
  Py_XDECREF(occupancy);
  Py_DECREF(means);
  return result;
}

/* Preserve leaf and merge order when moving from C arrays to tuples. */
static PyObject *profile_result(const sumauma_greedy_result *r, int detailed)
{
  Py_ssize_t n = (Py_ssize_t)r->count;
  PyObject *result = NULL;
  PyObject *rows = PyTuple_New(n), *merges = PyTuple_New(n - 1);
  PyObject *profiles = r->profiles ? PyTuple_New(n - 1) : Py_NewRef(Py_None);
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
    if (r->profiles) {
      PyObject *values = profile_tuple(r->profiles + i, detailed);
      if (!values) goto done;
      PyTuple_SET_ITEM(profiles, i, values);
    }
  }
  if (detailed)
    result = Py_BuildValue("(OOOddKK)", rows, merges, profiles, r->objective_before, r->objective_after,
                           (unsigned long long)r->proposed, (unsigned long long)r->accepted);
  else result = PyTuple_Pack(3, rows, merges, profiles);
done:
  Py_XDECREF(profiles);
  Py_XDECREF(rows);
  Py_XDECREF(merges);
  return result;
}

/* Borrow immutable strings from their tuples. Copy vectors and guide IDs so
   neither is mutable by another Python thread during the alignment. */
static PyObject *run_profiles(PyObject *labels, PyObject *vectors, PyObject *states, PyObject *guide,
                              sumauma_profile_options *options, int detailed)
{
  Py_ssize_t n = PyTuple_GET_SIZE(labels);
  if (n < 2 || (vectors != Py_None && (!PyTuple_Check(vectors) || PyTuple_GET_SIZE(vectors) != n)) ||
      (states != Py_None && (!PyTuple_Check(states) || PyTuple_GET_SIZE(states) != n)) ||
      (guide != Py_None && (!PyTuple_Check(guide) || PyTuple_GET_SIZE(guide) != n - 1)))
    return error(CRPX_ERROR_INVALID_ARGUMENT);
  sumauma_sequence *inputs = PyMem_Calloc((size_t)n, sizeof *inputs);
  if (!inputs) return PyErr_NoMemory();
  sumauma_guide_pair *pairs = NULL;
  sumauma_greedy_result *r = NULL;
  PyObject *result = NULL;
  if (guide != Py_None) {
    pairs = PyMem_Calloc((size_t)(n - 1), sizeof *pairs);
    if (!pairs) {
      PyErr_NoMemory();
      goto done;
    }
    for (Py_ssize_t i = 0; i < n - 1; ++i) {
      Py_ssize_t left, right;
      PyObject *pair = PyTuple_GET_ITEM(guide, i);
      if (!PyTuple_Check(pair) || !PyArg_ParseTuple(pair, "nn", &left, &right) || left < 0 || right < 0) {
        if (!PyErr_Occurred()) error(CRPX_ERROR_INVALID_ARGUMENT);
        goto done;
      }
      pairs[i] = (sumauma_guide_pair){(size_t)left, (size_t)right};
    }
    options->guide = pairs;
    options->guide_count = (size_t)(n - 1);
  }
  for (Py_ssize_t i = 0; i < n; ++i) {
    if (!sequence(PyTuple_GET_ITEM(labels, i), 0, inputs + i)) goto done;
    if (states != Py_None) {
      sumauma_sequence track = {0};
      if (!sequence(PyTuple_GET_ITEM(states, i), 0, &track)) goto done;
      inputs[i].three_di = track.residues;
    }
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
  if (detailed) status = sumauma_align_profiles(inputs, (size_t)n, options, &r);
  else if (options->keep_profiles)
    status = sumauma_greedy_with_profiles(inputs, (size_t)n, &options->alignment, &r);
  else status = sumauma_greedy(inputs, (size_t)n, &options->alignment, &r);
  Py_END_ALLOW_THREADS
  result = status ? error(status) : profile_result(r, detailed);
done:
  sumauma_greedy_free(r);
  for (Py_ssize_t i = 0; i < n; ++i) PyMem_Free((void *)inputs[i].embedding.values);
  PyMem_Free(inputs);
  PyMem_Free(pairs);
  return result;
}

/* Original inexpensive call with no all-leaf objective or refinement. */
static PyObject *greedy(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *labels, *vectors;
  sumauma_profile_options o;
  sumauma_profile_options_init(&o);
  sumauma_scoring *s = &o.alignment.scoring;
  if (!PyArg_ParseTuple(args, "O!Odddp:greedy", &PyTuple_Type, &labels, &vectors, &s->gap_open,
                        &s->gap_extend, &o.alignment.cosine_offset, &o.keep_profiles)) return NULL;
  return run_profiles(labels, vectors, Py_None, Py_None, &o, 0);
}

/* Full API including guide, structural states, shrinkage and refinement. */
static PyObject *align_profiles(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *labels, *vectors, *states, *guide;
  Py_ssize_t rounds;
  sumauma_profile_options o;
  sumauma_profile_options_init(&o);
  sumauma_scoring *s = &o.alignment.scoring;
  if (!PyArg_ParseTuple(args, "O!OOOddddnpp:align_profiles", &PyTuple_Type, &labels, &vectors, &states, &guide,
                        &s->gap_open, &s->gap_extend, &o.alignment.cosine_offset, &o.uncertainty,
                        &rounds, &o.keep_profiles, &o.average_linkage)) return NULL;
  if (rounds < 0) return error(CRPX_ERROR_INVALID_ARGUMENT);
  o.refinement_rounds = (size_t)rounds;
  return run_profiles(labels, vectors, states, guide, &o, 1);
}

/* Borrow immutable operation strings and copy XYZ matrices before releasing
   the GIL. The native call validates node IDs, path lengths and rotations. */
static PyObject *superpose_profiles(PyObject *self, PyObject *args)
{
  (void)self;
  PyObject *paths, *matrices, *result = NULL;
  if (!PyArg_ParseTuple(args, "O!O!:superpose_profiles", &PyTuple_Type, &paths, &PyTuple_Type, &matrices))
    return NULL;
  Py_ssize_t n = PyTuple_GET_SIZE(matrices);
  if (n < 2 || PyTuple_GET_SIZE(paths) != n - 1) return error(CRPX_ERROR_INVALID_ARGUMENT);
  sumauma_embedding *xyz = PyMem_Calloc((size_t)n, sizeof *xyz);
  if (!xyz) return PyErr_NoMemory();
  sumauma_coordinate_result *coordinates = NULL;
  sumauma_merge *merges = PyMem_Calloc((size_t)(n - 1), sizeof *merges);
  if (!merges) {
    PyErr_NoMemory();
    goto done;
  }
  for (Py_ssize_t i = 0; i < n; ++i) {
    if (!matrix(PyTuple_GET_ITEM(matrices, i), xyz + i)) goto done;
    if (i == n - 1) break;
    Py_ssize_t left, right;
    PyObject *item = PyTuple_GET_ITEM(paths, i);
    if (!PyTuple_Check(item) || !PyArg_ParseTuple(item, "nns", &left, &right, &merges[i].operations)) {
      if (!PyErr_Occurred()) error(CRPX_ERROR_INVALID_ARGUMENT);
      goto done;
    }
    merges[i].left = (size_t)left;
    merges[i].right = (size_t)right;
  }
  crpx_status status;
  Py_BEGIN_ALLOW_THREADS
  status = sumauma_superpose_profiles(merges, xyz, (size_t)n, &coordinates);
  Py_END_ALLOW_THREADS
  if (status) {
    error(status);
    goto done;
  }
  result = PyTuple_New(n - 1);
  if (!result) goto done;
  for (Py_ssize_t i = 0; i < n - 1; ++i) {
    PyObject *summary = profile_tuple(coordinates->profiles + i, 1);
    if (!summary) {
      Py_CLEAR(result);
      goto done;
    }
    PyTuple_SET_ITEM(result, i, summary);
  }
done:
  sumauma_coordinates_free(coordinates);
  for (Py_ssize_t i = 0; i < n; ++i) PyMem_Free((void *)xyz[i].values);
  PyMem_Free(xyz);
  PyMem_Free(merges);
  return result;
}
