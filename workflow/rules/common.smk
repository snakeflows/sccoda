# SPDX-FileCopyrightText: © 2025 Marcel Schilling <mschilling@ub.edu>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     workflow/rules/common.smk
# Author:   Marcel Schilling <mschilling@ub.edu>
# Created:  2025-03-24
# Modified: 2025-06-24
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Global setup of Snakemake workflow setup (common to all
#           rules) for the scCODA Snakemake workflow.


###########
# License #
###########

# Common Snakefile for scCODA Snakemake workflow.
# Copyright (C) 2025  Marcel Schilling
#
# This file is part of the scCODA Snakemake workflow.
# The scCODA Snakemake workflow is free software: you can redistribute it
# and/or modify it under the terms of the GNU Affero General Public License
# as published by the Free Software Foundation, either version 3 of the
# License, or (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Affero General Public License for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.


#############
# Constants #
#############

# Define directory and file names.
RESULTS_DIR_NAME = "results"
LOGS_DIR_NAME = "logs"
PER_CONTRAST_DIR_NAME = "per_contrast"
PER_REFERENCE_CELL_TYPE_DIR_NAME = "per_reference_cell_type"
PER_EST_FDR_DIR_NAME = "per_est_fdr"
CELL_COMPOSITION_H5AD_SUFFIX = ".cell_composition.h5ad"
SCCODA_RESULTS_H5AD_SUFFIX = ".sccoda_results.h5ad"
SCCODA_MODEL_PKL_SUFFIX = ".sccoda_model.pkl"
SCCODA_CREDIBLE_EFFECTS_TSV_SUFFIX = ".credible_effects.tsv"
SCCODA_CONSENSUS_VOTE_TSV_SUFFIX = ".consensus_vote.tsv"


####################
# Global conda env #
####################

# Ensure we have the Python libraries available that are used in the Snakefiles
# themselves.
# This must be placed above any imports relying on it.
conda: "../envs/global.yaml"


###########
# Imports #
###########

# Enable validation of config against JSON schemas.
from snakemake.utils import validate

# Enable handling of upstream errors with custom messages.
from snakemake.exceptions import WorkflowError

# Enable reading the input H5ad file to verify available observations etc.
from h5py import File as h5file

# Enable reading the input H5ad file element-wise to increase performance.
from anndata.io import read_elem

# Enable regular expression matching.
from re import compile as as_regex

# Enable storing cell types to test as set while preserving the order.
from ordered_set import OrderedSet

# Enable colormap specification by name.
from matplotlib import colormaps

# Enable representing palette colors as strings.
from matplotlib.colors import to_hex as color_to_hex

# Enable verifying the validy of (user definded) colors.
from matplotlib.colors import is_color_like as is_valid_color

# Enable regular expression escaping for wildcard constraints construction.
from re import escape

# Enable OS-agnostic path manipulation.
from pathlib import Path


##########
# Config #
##########

# Validate (general) Snakemake config.
# Note: This also sets default values defined in
# `workflow/schemas/config.schema.yaml`.
validate(config, schema="../schemas/config.schema.yaml")

# (Re-)validate the contrasts definition section of the configuration (to set
# the corresponding default values).
validate(config["contrasts"], schema="../schemas/contrasts.config.schema.yaml")

# In the config we allow to define each contrast's reference and alternative
# value(s) as a list of strings, alternatively (in the case of a single value
# only), as a plain string value, or as a regular expression.
# All these can be accompanied by an explicit name, or an implicit name can be
# implied (for single values, the value itself, otherwise a generic name
# referring to the contrast's property (*i.e.* `reference`/`alternative`).
# Also, single confounding factors can be specified as plain string values, or
# as a list of such.
# These are conveniences to avoid user error for the common simple cases while
# still allowing the more complex scenarios, again allowing a more compact
# config, while still supporting explicit definitions.
# Here, the simple cases are generalized to the more complex one to simplify
# the downstream code by ensuring the values are lists of strings always.
# For an extra level of certainty, a more strict schema is used to verify the
# generalized contrasts config.

# (Higher order) helper function to standardize the config data if (and only
# if) they don't match the target format (defined in a given schema file)
# already.
# The actual standardization is performed with the given function and
# additional keyword arguments are passed down, if needed.
# Finally, a second validation attempt of the target schema must succeed to
# avoid an error.
def _standardize_config(config_dict, schema_file, standardization_fun,
                        **kwargs):
  for second_try in range(2):
    try:
      validate(config_dict, schema=schema_file)
    # Note: `snakemake.utils.validate` catches the underlying
    # `jsonschema.exceptions.ValidationError` and raises a `WorkflowError`
    # instead.
    except WorkflowError as validation_error:
      if second_try: raise validation_error
      standardization_fun(config_dict, **kwargs)

# (Higher order) helper function to standardize the contrasts' values with the
# given standardization function.
def _standardize_contrast_values(contrasts_dict, standardize_value_fun,
                                  **kwargs):
  for contrast, values in contrasts_dict.items():
    for key in [ "reference", "alternative", "confounders" ]:
      standardize_value_fun(values, key, contrast, **kwargs)

# (Higher order) helper function to standardize the contrasts data if (and only
# if) they don't match the target format (defined in a given schema file)
# already.
# The actual standardization is performed with the given function and
# additional keyword arguments are can be down, if needed.
# Finally, a second validation attempt of the target schema must succeed to
# avoid an error.
def _standardize_contrasts(contrasts_dict, schema_file, standardize_value_fun,
                           **kwargs):
  _standardize_config(config_dict=contrasts_dict, schema_file=schema_file,
                      standardization_fun=_standardize_contrast_values,
                      standardize_value_fun=standardize_value_fun, **kwargs)

# Helper function to expand single confounding factor strings into single value
# string lists and single contrast value strings into single value string lists
# re-using the values as names.
# Additionally, if a contrast value list or regular expression (see below) is
# unnamed, the value's key (`reference`/`alternative`) is used as name.
def _expand_contrast(contrast_data, value_key, *args):
  value = contrast_data[value_key]
  if value_key == "confounders":
    if not isinstance(value, list):
      contrast_data[value_key] = [ value ]
    return
  if isinstance(value, str):
    contrast_data[value_key] = { "name": value, "values": [ value ] }
    return
  if isinstance(value, list):
    contrast_data[value_key] = { "name": value_key, "values": value }
    return
  if "value" in value:
    value["values"] = [ value["value"] ]
    del value["value"]
  if not "name" in value:
    value["name"] = value_key

# Apply (and verify) contrasts data standardization as per the above helper
# functions.
_standardize_contrasts(contrasts_dict=config["contrasts"],
                       schema_file="../schemas/contrasts.expanded.schema.yaml",
                       standardize_value_fun=_expand_contrast)
del _expand_contrast

# The config schema allows to define each contrast's reference and alternative
# value(s) by (named) value(s) (see above), or, alternatively, using a regular
# expression.
# This is a convenience to allow for more compact configurations while still
# allowing more explicit definitions.
# Here, the regular expression case is generalized to the more explicit one to
# simplify the downstream code by ensuring the values are named lists of
# strings always.
# As above, an (even) more strict schema is used to verify the generalized
# contrasts config.

# Validate that annotated scRNA-seq data input file i) exists, ii) is readable,
# iii) is an HDF5 file, and iv) contains an `obs` element.
# Load these observation data (*i.e.* cell metadata) from the input H5ad file.
def _load_obs(input_h5ad):
  try:
    h5ad = h5file(input_h5ad, mode = 'r')
  except OSError:
    raise  WorkflowError(f"Failed to open input H5ad file `{input_h5ad}`!")
  with h5ad:
    try:
      return read_elem(h5ad["obs"])
    except KeyError:
      raise  WorkflowError(f"Input H5ad file `{input_h5ad}` does not contain"
                           " `obs` element!")
_OBSERVATIONS = _load_obs(config["input"]["annotated_scrnaseq_data"])
del _load_obs

# Helper function to expand contrast value regular expressions into value
# string lists based on the values that occur in the observation data loaded
# from the input H5ad file for the observation defining the contrast of
# interest.
def _expand_contrast_value_regex(contrast_data, value_key, contrast, h5ad_obs,
                                 input_h5ad):
  value = contrast_data[value_key]
  if not "regex" in value:
    return
  observation = contrast_data["observation"]
  if not observation in h5ad_obs.columns:
     raise WorkflowError(f"Observation `{observation}` specified for"
                         f" (regular-expression-defined) contrast `{contrast}`"
                         f" does not exist in input H5ad file"
                         f" `{input_h5ad}`!""")
  observation_values = set(h5ad_obs[observation])
  regex = as_regex(value["regex"])
  value["values"] = [ value for value in observation_values
                      if regex.match(value) ]
  del value["regex"]

# Apply (and verify) contrasts data standardization as per the above helper
# function.
_standardize_contrasts(contrasts_dict=config["contrasts"],
                       schema_file="../schemas/contrasts.standardized.schema.yaml",
                       standardize_value_fun=_expand_contrast_value_regex,
                       h5ad_obs=_OBSERVATIONS,
                       input_h5ad=config["input"]["annotated_scrnaseq_data"])
del _expand_contrast_value_regex
del _standardize_contrast_values
del _standardize_contrasts

# The above validation ensures (amongst other things) that each contrast's
# 'reference', 'alternative', and 'confounders' lists do not contain any
# duplicates within themselves.
# Since their order is irrelevant, `set` is a more appropriate type for these
# values.
# Since the config is meant to remain constant throughout the workflow anyway,
# `frozenset`s appears to be even more appropriate.
# Those casts also enable to check for overlaps between each contrast's
# 'reference' and 'alternative' definitions.
for contrast, contrast_data in config["contrasts"].items():
  for key in [ "reference", "alternative" ]:
    contrast_data[key]["values"] = frozenset(contrast_data[key]["values"])
  contrast_data["confounders"] = frozenset(contrast_data["confounders"])
  if not contrast_data["reference"]["values"].isdisjoint(
      contrast_data["alternative"]["values"]):
    intersection = contrast_data["reference"]["values"].intersection(
      contrast_data["alternative"]["values"]
    )
    multi_intersection = len(intersection) > 1
    # Cast single value string set to simple string to improve readability of
    # error message definition (below).
    if not multi_intersection:
      intersection = list(intersection)[0]
    raise WorkflowError(
      f"Contrast `{contrast}` has overlapping definitions of the corresponding"
      " `reference` and `alternative` sets!\n"
      f"The following value" + ("s" if multi_intersection else "") + " of"
     f" observation `{contrast_data['observation']}` simultaneously declare" +
      ("" if multi_intersection else "s") + " the corresponding cell(s) to be"
      " part of both, the `reference` *and* the `alternative` sets of contrast"
     f" `{contrast}`:" + (("\n - `" + "`\n - `".join(intersection) + "`")
                          if multi_intersection else f" `{intersection}`")
    )

# Validate the optional parameters section of the configuration (and set the
# corresponding default values).
# Note: As `params` is entirely optional, an empty dictionary is assigned
# first, if necessary, to avoid a key error.
if not "params" in config:
  config["params"] = dict()
validate(config["params"], schema="../schemas/params.config.schema.yaml")

# In the config we allow to define a list of (at least two) samples (in order)
# to consider or to indicate to consider all samples in the provided dataset
# (ordered alphabetically) via the special (string) value 'all'.
# The same applies to the cell types to test.
# Similarly, a single reference cell type can be specified as a string or
# several can be specified in a (non-empty) list to trigger a consensus vote
# approach.
# Finally, the desired false discovery rate (FDR) might be a single numeric
# value (greater than zero and smaller or equal to one) or a list of several
# such values to get results for independently.
# These are conveniences to avoid user error for the common simple cases while
# still allowing the more complex scenarios.
# Here, the simple cases are generalized to the more complex one to simplify
# the downstream code by ensuring the (reference) cell types are defined as
# list of strings and the desired FDR values as a list of numeric values
# always.
# For an extra level of certainty, a more strict schema is used to verify the
# generalized contrasts config.

# Helper function to standardize the optional parameters section of the config
# by expanding the special `all` value to a list of all cell types observed in
# the dataset, single reference cell type value string into a single value
# string list, and a single desired false discovery numerical value into a
# single value numerical list.
def _standardize_params(params_data, h5ad_obs, sample_identifier,
                        cell_type_identifier, input_h5ad):
  sccoda_params = params_data["sccoda"]
  samples = sccoda_params["samples"]
  cell_types = sccoda_params["cell_types"]
  reference_cell_types = sccoda_params["reference_cell_types"]
  est_fdr = sccoda_params["est_fdr"]
  palettes = params_data["plot"]["palettes"]
  if isinstance(samples, str):
    assert samples == "all"
    if not sample_identifier in h5ad_obs.columns:
      raise WorkflowError(f"Identifier `{sample_identifier}` (specified as"
                           " `sample` identifier) does not exist in input"
                          f" H5ad file `{input_h5ad}`!""")
    h5ad_samples = set(h5ad_obs[sample_identifier])
    if len(h5ad_samples) < 2:
      raise WorkflowError("Less than two samples (identified by observation"
                        f" `{sample_identifier}`) found in input H5ad file"
                        f" `{input_h5ad}`!""")
    sccoda_params["samples"] = sorted(list(h5ad_samples))
  if isinstance(palettes["cell_type"], str) or isinstance(cell_types, str):
    if not cell_type_identifier in h5ad_obs.columns:
      raise WorkflowError(f"Identifier `{cell_type_identifier}` (specified as"
                           " `cell_type` identifier) does not exist in input"
                          f" H5ad file `{input_h5ad}`!""")
    h5ad_cell_types = set(h5ad_obs[cell_type_identifier])
  if not isinstance(est_fdr, list):
    sccoda_params["est_fdr"] = [ est_fdr ]
  if isinstance(cell_types, str):
    assert cell_types == "all"
    if len(h5ad_cell_types) < 2:
      raise WorkflowError("Less than two cell types (identified by observation"
                        f" `{cell_type_identifier}`) found in input H5ad file"
                        f" `{input_h5ad}`!""")
    sccoda_params["cell_types"] = sorted(list(h5ad_cell_types))
  if isinstance(palettes["cell_type"], str):
    palette = palettes["cell_type"]
    if not (palette in colormaps):
      raise WorkflowError(
        "Palette '" + palette + "' specified to use for cell types is not a"
       " valid `matplotlib` palette!\n"
      )
    palette = colormaps[palette]
    cell_types = sccoda_params["cell_types"]
    palette = dict(zip(cell_types,
                       map(color_to_hex,
                           palette([ i % palette.N
                                     for i in range(len(cell_types)) ]))))
    palettes["cell_type"] = palette
  if not isinstance(reference_cell_types, str):
    return
  if reference_cell_types != "all":
    sccoda_params["reference_cell_types"] = [ reference_cell_types ]
    return
  sccoda_params["reference_cell_types"] = cell_types

# Apply (and verify) params data standardization as per the above helper
# function.
_standardize_config(config_dict=config["params"],
                    schema_file="../schemas/params.standardized.schema.yaml",
                    standardization_fun=_standardize_params,
                    h5ad_obs=_OBSERVATIONS,
                    sample_identifier=config["identifiers"]["sample"],
                    cell_type_identifier=config["identifiers"]["cell_type"],
                    input_h5ad=config["input"]["annotated_scrnaseq_data"])
del _standardize_params
del _standardize_config

# The above validation ensures (amongst other things) that the lists of samples
# and cell types to consider contain at least two elements and that neither
# those nor the list of cell types to use as reference cell types for scCODA
# contain any duplicates.
# However, it does not guarantee that the latter is a subset of the former,
# which is a requirement of scCODA.
# Similarly, it ensures that the cell type color palette is a named list
# (implemented as a `dict`) of strings, but not that the names (i.e. keys) are
# exactly covering all valid cell type names and the strings (i.e. values) are
# valid color specifications.
# Thus, we check these separately now.
# While we are at it, we also adjust the config entries' type to clearly
# reflect the above invariants:
# For the reference cell types, the order is irrelevant.
# Thus, `set` appears to be an appropriate type.
# Since the config is meant to remain constant throughout the workflow anyway,
# `frozenset`s appears to be even more appropriate.
# For the lists of samples and cell types to consider for scCODA at all, we
# want to preserve the order to allow the user to configure the order of
# appearance of cell types in output tables and plots.
# Thus, ideally, we'd use a sorted version of `frozenset`, but that does not
# seem to exist in Python.
# Instead we use the (mutable) `OrderedSet` type provided by `ordered_set`.
# Those casts also enable to perform the subset check between the `cell_types`
# and `reference_cell_types` definitions in a readable way.
# Note: In addition to the cell types to test, we make sure that the special
# value `automatic` remains a valid reference cell type.
config["params"]["sccoda"]["samples"] = OrderedSet(
  config["params"]["sccoda"]["samples"]
)
config["params"]["sccoda"]["cell_types"] = OrderedSet(
  config["params"]["sccoda"]["cell_types"]
)
config["params"]["sccoda"]["reference_cell_types"] = frozenset(
  config["params"]["sccoda"]["reference_cell_types"]
)
if not config["params"]["sccoda"]["reference_cell_types"].difference(
         { "automatic" }).issubset(config["params"]["sccoda"]["cell_types"]):
  difference = config["params"]["sccoda"]["reference_cell_types"].difference(
    { "automatic" }.union(config["params"]["sccoda"]["cell_types"])
  )
  multi_difference = len(difference) > 1
  # Cast single value string set to simple string to improve readability of
  # error message definition (below).
  if not multi_difference:
    difference = list(difference)[0]
  raise WorkflowError(
    "Untested reference cell type" + ("s" if multi_difference else "") + "!\n"
    "The following cell type" + ("s" if multi_difference else "") + " declared"
   " as reference cell type" + ("s are" if multi_difference else " is") +
   " missing from the set of cell types to test:" +
     ( ("\n - `" + "`\n - `".join(difference) + "`")
         if multi_difference else f" `{difference}`" )
  )
_palette_cell_types = frozenset(
  config["params"]["plot"]["palettes"]["cell_type"].keys()
)
_cell_types = config["params"]["sccoda"]["cell_types"]
if _palette_cell_types != _cell_types:
  if not _palette_cell_types.issubset(_cell_types):
    difference = _palette_cell_types.difference(_cell_types)
    multi_difference = len(difference) > 1
    # Cast single value string set to simple string to improve readability of
    # error message definition (below).
    if not multi_difference:
      difference = list(difference)[0]
    raise WorkflowError(
      "Invalid cell type" + ("s" if multi_difference else "") + " in"
     " palette!\n"
      "The following cell type" + ("s" if multi_difference else "") + " got a"
     " color assigned in the corresponding palette but " +
      ( "are" if multi_difference else "is" ) + " missing from the list of"
     " cell types to consider:" +
      ( ("\n - `" + "`\n - `".join(difference) + "`")
         if multi_difference else f" `{difference}`" )
    )
  # implicit: `if (not _cell_types.issubset(_palette_cell_types):`
  difference = _cell_types.difference(_palette_cell_types)
  multi_difference = len(difference) > 1
  # Cast single value string set to simple string to improve readability of
  # error message definition (below).
  if not multi_difference:
    difference = list(difference)[0]
  raise WorkflowError(
    "Cell type" + ("s" if multi_difference else "") + " missing from"
   " palette!\n"
    "The following cell type" + ("s" if multi_difference else "") + " to"
   " consider got no color assigned in the corresponding palette:" +
    ( ("\n - `" + "`\n - `".join(difference) + "`")
       if multi_difference else f" `{difference}`" )
  )
del _palette_cell_types, _cell_types
_invalid_colors = frozenset({
  color for color in config["params"]["plot"]["palettes"]["cell_type"].values()
  if not is_valid_color(color)
})
if len(_invalid_colors) > 0:
  reverse_palette = {
    color: cell_type
    for cell_type, color
      in config["params"]["plot"]["palettes"]["cell_type"].items()
    if color in _invalid_colors
  }
  multi_invalid_colors = len(_invalid_colors) > 1
  # Cast single value string set to simple string to improve readability of
  # error message definition (below).
  if not multi_invalid_colors:
    _invalid_colors = list(_invalid_colors)[0]
  raise WorkflowError(
    "Invalid (cell type) colors!\n"
    "The following color" + ("s" if multi_invalid_colors else "") + " assigned"
   " to the following cell type" + ("s" if multi_invalid_colors else "") +
   " in the corresponding palette " +
    ("are" if multi_invalid_colors else "is") + " not" +
    ("" if multi_invalid_colors else " a") + " valid color name" +
    ("s" if multi_invalid_colors else "") + ":" +
    ( ("\n - " + "\n - ".join([ f"`{color}` (`{reverse_palette[color]}`)"
                                 for color in _invalid_colors ]) + "`")
       if multi_invalid_colors
       else f" `{_invalid_colors}` (`{reverse_palette[_invalid_colors]}`)" )
  )
del _invalid_colors


#########
# Input #
#########

# Validate that the observation data (*i.e* cell metadata) loaded from the
# input H5ad (see above):
# 1. contain all identifiers specified in the config as well as
# 2. all observations and confounding factors specified for any contrast to run
#    scCODA on,
# 3. has at least one occurrence of all of the corresponding `reference` and
#    `alternative` values for each contrast in the respective observation,
# 4. contain identical values of all contrasts' `observation` for all `var`s
#    (*i.e.* cells) of any given sample (identified by the respective
#    identifier),
# 5. the same holds true for all confounding factors specified for any
#    contrast,
# 6. contain the samples to consider, and
# 7. contain the cell types to test (and thus the reference cell types [see
#    above]) in the corresponding observation, if specified.
def _check_obs(h5ad_obs, identifiers, contrasts, samples, cell_types,
               input_h5ad):
  for identifier_name, identifier in identifiers.items():
    if not identifier in h5ad_obs.columns:
      raise WorkflowError(f"Identifier `{identifier}` (specified as"
                         f" `{identifier_name}` identifier) does not exist in"
                         f" input H5ad file `{input_h5ad}`!""")
  sample_identifier = identifiers["sample"]
  for contrast, contrast_data in contrasts.items():
    observation = contrast_data["observation"]
    if not observation in h5ad_obs.columns:
      raise WorkflowError(f"Observation `{observation}` specified for contrast"
                         f" `{contrast}` does not exist in input H5ad file"
                         f" `{input_h5ad}`!""")
    confounders = contrast_data["confounders"]
    for confounder in confounders:
      if not confounder in h5ad_obs.columns:
        raise WorkflowError(f"Confounding factor `{confounder}` specified for"
                           f" contrast `{contrast}` does not exists in input"
                           f" H5ad file `{input_h5ad}`!")
    observation_values = frozenset(h5ad_obs[observation])
    for key in ["reference", "alternative"]:
      for value in contrast_data[key]["values"]:
        if not value in observation_values:
          raise WorkflowError(f"Value `{value}` specified as {key} for"
                             f" contrast `{contrast}` does not exists in the"
                             f" corresponding observation `{observation}` in"
                             f" input H5ad file `{input_h5ad}`!")
    for obs in { observation }.union(confounders):
      sample2obs_counts = (h5ad_obs[list({ sample_identifier, obs })]
                           .drop_duplicates()[sample_identifier]
                           .value_counts()).to_dict()
      for sample, obs_count in sample2obs_counts.items():
        if obs_count > 1:
          raise WorkflowError(f"Sample `{sample}` (specified via the"
                             f" identifier `{sample_identifier}`) matches"
                              " `var`s (*i.e.* cells) with different values"
                             f" for `{obs}`, " + (
                                 "the observation" if obs == observation
                                 else "a confounding factor"
                               ) + f" specified for contrast `{contrast}`, in"
                             f" input H5ad file `{input_h5ad}`!")
  h5ad_samples = frozenset(h5ad_obs[sample_identifier])
  if not samples.issubset(h5ad_samples):
    difference = samples.difference(h5ad_samples)
    multi_difference = len(difference) > 1
    # Cast single value string set to simple string to improve readability of
    # error message definition (below).
    if not multi_difference:
      difference = list(difference)[0]
    raise WorkflowError(
      "Invalid sample" + ("s" if multi_difference else "") + " to consider!\n"
      "The following sample" + ("s" if multi_difference else "") + " to"
     " be considered do" + ("" if multi_difference else " es") + " not exist"
    f" in `{sample_type_identifier}` observation (specified as `sample`"
    f" identifier) in input H5ad file `{input_h5ad}`:" +
       ( ("\n - `" + "`\n - `".join(difference) + "`")
         if multi_difference else f" `{difference}`" )
    )
  cell_type_identifier = identifiers["cell_type"]
  h5ad_cell_types = frozenset(h5ad_obs[cell_type_identifier])
  if not cell_types.issubset(h5ad_cell_types):
    difference = cell_types.difference(h5ad_cell_types)
    multi_difference = len(difference) > 1
    # Cast single value string set to simple string to improve readability of
    # error message definition (below).
    if not multi_difference:
      difference = list(difference)[0]
    raise WorkflowError(
      "Invalid cell type" + ("s" if multi_difference else "") + " to test!\n"
      "The following cell type" + ("s" if multi_difference else "") + " to"
     " be tested do" + ("" if multi_difference else " es") + " not exist in"
    f" `{cell_type_identifier}` observation (specified as `cell_type`"
    f" identifier) in input H5ad file `{input_h5ad}`:" +
       ( ("\n - `" + "`\n - `".join(difference) + "`")
         if multi_difference else f" `{difference}`" )
    )
_check_obs(h5ad_obs=_OBSERVATIONS, identifiers=config["identifiers"],
           contrasts=config["contrasts"],
           samples=config["params"]["sccoda"]["samples"],
           cell_types=config["params"]["sccoda"]["cell_types"],
           input_h5ad=config["input"]["annotated_scrnaseq_data"])
del _check_obs
del _OBSERVATIONS


#############
# Wildcards #
#############

# Globally constrain common wildcards for extra robustness.
wildcard_constraints:
  contrast = '|'.join([ escape(contrast)
                        for contrast in config["contrasts"].keys() ]),
  reference_cell_type = '|'.join([
    escape(reference_cell_type)
    for reference_cell_type
    in config["params"]["sccoda"]["reference_cell_types"]
  ]),
  est_fdr = '|'.join([ escape(f"{est_fdr}")
                       for est_fdr in config["params"]["sccoda"]["est_fdr"] ])


#########
# Paths #
#########

# Globally define paths and (config-dependent) directory and file names.
RESULTS_DIR = Path(RESULTS_DIR_NAME)
LOGS_DIR = Path(LOGS_DIR_NAME)
PER_CONTRAST_RESULTS_DIR = RESULTS_DIR / PER_CONTRAST_DIR_NAME
PER_CONTRAST_LOGS_DIR = LOGS_DIR / PER_CONTRAST_DIR_NAME
SC_EXPRESSION_H5AD_NAME = Path(config["input"]["annotated_scrnaseq_data"]).name
CELL_COMPOSITION_H5AD_NAME = Path(SC_EXPRESSION_H5AD_NAME).with_suffix(
  CELL_COMPOSITION_H5AD_SUFFIX
).name
SCCODA_RESULTS_H5AD_NAME = Path(SC_EXPRESSION_H5AD_NAME).with_suffix(
  SCCODA_RESULTS_H5AD_SUFFIX
).name
SCCODA_MODEL_PKL_NAME = Path(SC_EXPRESSION_H5AD_NAME).with_suffix(
  SCCODA_MODEL_PKL_SUFFIX
).name
SCCODA_CREDIBLE_EFFECTS_TSV_NAME = Path(SCCODA_RESULTS_H5AD_NAME).with_suffix(
  SCCODA_CREDIBLE_EFFECTS_TSV_SUFFIX
).name
SCCODA_CONSENSUS_VOTE_TSV_NAME = (
  Path(SCCODA_CREDIBLE_EFFECTS_TSV_NAME).with_suffix(
    SCCODA_CONSENSUS_VOTE_TSV_SUFFIX
  )
).name
