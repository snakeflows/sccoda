# SPDX-FileCopyrightText: © 2025 Marcel Schilling <mschilling@ub.edu>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:    workflow/rules/common.smk
# Author:  Marcel Schilling <mschilling@ub.edu>
# Created: 2025-03-24
# License: GNU Affero General Public License version 3 or later
# Purpose: Global setup of Snakemake workflow setup (common to all
#          rules) for the scCODA Snakemake workflow.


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


##########
# Config #
##########

# Validate (general) Snakemake config.
# Note: This also sets default values defined in
# `workflow/schemas/config.schema.yaml`.
validate(config, schema = "../schemas/config.schema.yaml")

# The config schema allows to define each contrast's reference and contrast
# value(s) as a list of strings, or (in the case of a single value only),
# alternatively, as a plain string value.
# This is a convenience to avoid user error for the common simple case while
# still allowing the more complex scenario.
# Here, the simple case is generalized to the more complex one to simplify the
# downstream code by ensuring the values are lists of strings always.
# For an extra level of certainty, a more strict schema is used to verify the
# generalized contrasts config.
for second_try in range(2):
  try:
    validate(config["contrasts"],
             schema = "../schemas/contrasts.standardized.schema.yaml")
  # Note: `snakemake.utils.validate` catches the underlying
  # `jsonschema.exceptions.ValidationError` and raises a `WorkflowError`
  # instead.
  except WorkflowError as validation_error:
    if second_try: raise validation_error
    for contrast, values in config["contrasts"].items():
      for key in ["reference", "contrast"]:
        if not isinstance(values[key], list):
          config["contrasts"][contrast][key] = [values[key]]

# The above validation ensures (amongst other things) that each contrast's
# 'reference' and 'contrast' lists do not contain any duplicates within
# themselves.
# Since their order is irrelevant, `set` is a more appropriate type for these
# values.
# Since the config is meant to remain constant throughout the workflow anyway,
# `frozenset`s appears to be even more appropriate.
# Those casts also enable to check for overlaps between each contrast's
# 'reference' and 'contrast' definitions.
for key in ["reference", "contrast"]:
  for contrast, contrast_data in config["contrasts"].items():
    contrast_data[key] = frozenset(contrast_data[key])
  if not contrast_data["reference"].isdisjoint(contrast_data["contrast"]):
    intersection = contrast_data["reference"].intersection(
      contrast_data["contrast"]
    )
    multi_intersection = len(intersection) > 1
    # Cast single value string set to simple string to improve readability of
    # error message definition (below).
    if not multi_intersection:
      intersection = list(intersection)[0]
    raise WorkflowError(
      f"Contrast `{contrast}` has overlapping definitions of the corresponding"
      " `reference` and `contrast` sets!\n"
      f"The following value" + ("s" if multi_intersection else "") + " of"
     f" observation `{contrast_data['observation']}` simultaneously declare" +
      ("" if multi_intersection else "s") + " the corresponding cell(s) to be"
      " part of both, the `reference` *and* the `contrast` sets of contrast"
     f" `{contrast}`:" + (("\n - `" + "`\n - `".join(intersection) + "`")
                          if multi_intersection else f" `{intersection}`")
    )


#########
# Input #
#########

# Validate that annotated scRAN-seq data input file i) exists, ii) is readable,
# iii) is an HDF5 file, iv) contains an `obs` element that v) contains all
# observations specified for any contrast to run scCODA on, and vi) has at
# least one occurrence of all of the corresponding `reference` and `contrast`
# values for each contrast in the respective observation.
def check_h5ad(input_h5ad, contrasts):
  try:
    h5ad = h5file(input_h5ad, mode = 'r')
  except OSError:
    raise  WorkflowError(f"Failed to open input H5ad file `{input_h5ad}`!")
  with h5ad:
    try:
      obs = read_elem(h5ad["obs"])
    except KeyError:
      raise  WorkflowError(f"Input H5ad file `{input_h5ad}` does not contain"
                           " `obs` element!")
    for contrast, contrast_data in contrasts.items():
      observation = contrast_data["observation"]
      if not observation in obs.columns:
        raise WorkflowError(f"Observation `{observation}` specified for"
                           f" contrast `{contrast}` does not exist in input"
                           f" H5ad file `{input_h5ad}`!""")
      values = set(obs[observation])
      for key in ["reference", "contrast"]:
        for value in contrast_data[key]:
          if not value in values:
            raise WorkflowError(f"Value `{value}` specified as {key} for"
                               f" contrast `{contrast}` does not exists in"
                                " the corresponding observation"
                               f" `{observation}` in input H5ad file"
                               f" `{input_h5ad}`!")
check_h5ad(config["input"]["annotated_scrnaseq_data"], config["contrasts"])


#############
# Wildcards #
#############

# Globally constrain common wildcards for extra robustness.
wildcard_constraints:
  contrast = '|'.join(config["contrasts"].keys())
