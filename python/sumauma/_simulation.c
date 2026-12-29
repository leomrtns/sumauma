/* SPDX-License-Identifier: MIT */
/* Included from _native.c to share numeric conversion and error reporting. */
#include <curupixa/substitution_model.h>

/* Export the current upstream generator and root frequencies. Generic equal
   rates support arbitrary finite alphabets. No sequence is evolved here. */
static PyObject *simulation_model(PyObject *self, PyObject *args)
{
  (void)self;
  const char *name;
  Py_ssize_t states;
  if (!PyArg_ParseTuple(args, "sn:simulation_model", &name, &states)) return NULL;
  if (states < 1 || states > 256) return error(CRPX_ERROR_INVALID_ARGUMENT);
#ifdef SUMAUMA_PROTEIN_MODELS
  crpx_substitution_model *model = NULL;
  crpx_status status;
  if (!strcmp(name, "equal")) status = crpx_substitution_model_new_poisson((size_t)states, &model);
  else if (!strcmp(name, "lg") && states == 20)
    status = crpx_substitution_model_new_protein(CRPX_PROTEIN_LG, NULL, &model);
  else if (!strcmp(name, "wag") && states == 20)
    status = crpx_substitution_model_new_protein(CRPX_PROTEIN_WAG, NULL, &model);
  else return error(CRPX_ERROR_UNSUPPORTED);
  if (status) return error(status);
  double *rates = PyMem_Malloc((size_t)states * (size_t)states * sizeof *rates);
  PyObject *result = NULL;
  if (!rates) PyErr_NoMemory();
  else {
    status = crpx_substitution_model_copy_rate_matrix(model, rates, (size_t)states * (size_t)states);
    if (status) error(status);
    else result = Py_BuildValue("(NN)", rows_tuple(rates, (size_t)states, (size_t)states),
                                rows_tuple(crpx_substitution_model_frequencies(model), 1, (size_t)states));
  }
  PyMem_Free(rates);
  crpx_substitution_model_free(model);
  return result;
#else
  return error(CRPX_ERROR_UNSUPPORTED);
#endif
}

/* Require declared rooted context, named distinct tips and finite nonnegative
   lengths on every actual edge. Root stems are rejected unless zero. */
static PyObject *simulation_tree(PyObject *self, PyObject *args)
{
  (void)self;
  const char *text;
  if (!PyArg_ParseTuple(args, "s:simulation_tree", &text)) return NULL;
#ifdef SUMAUMA_PROTEIN_MODELS
  crpx_tree *tree = NULL;
  size_t error_offset;
  crpx_status status = crpx_tree_new_from_newick_with_rooting(text, CRPX_TREE_ROOTING_ROOTED, &tree, &error_offset);
  if (!status) status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_NAMED_TIPS | CRPX_TREE_REQUIRE_UNIQUE_TIPS |
                                                 CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS);
  if (status) { crpx_tree_free(tree); return error(status); }
  crpx_node_id root = crpx_tree_root(tree);
  double stem;
  status = crpx_tree_get_branch_length_or(tree, root, 0, &stem);
  if (status || stem != 0) { crpx_tree_free(tree); return error(CRPX_ERROR_INVALID_ARGUMENT); }
  PyObject *nodes = PyTuple_New((Py_ssize_t)crpx_tree_node_count(tree));
  for (size_t i = 0; nodes && i < crpx_tree_node_count(tree); ++i) {
    crpx_node_id parent = crpx_tree_parent(tree, (crpx_node_id)i);
    double length = 0;
    if (i != root) status = crpx_tree_get_branch_length(tree, (crpx_node_id)i, &length);
    PyObject *node = status ? error(status) : Py_BuildValue("(nzd)",
      parent == CRPX_NODE_NONE ? (Py_ssize_t)-1 : (Py_ssize_t)parent,
      crpx_tree_get_label(tree, (crpx_node_id)i), length);
    if (!node) Py_CLEAR(nodes);
    else PyTuple_SET_ITEM(nodes, (Py_ssize_t)i, node);
  }
  crpx_tree_free(tree);
  return nodes;
#else
  return error(CRPX_ERROR_UNSUPPORTED);
#endif
}
