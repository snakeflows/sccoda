# SPDX-FileCopyrightText: © 2025-2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     workflow/rules/common.smk
# Author:   Marcel Schilling <mschilling@idibell.cat>
# Created:  2025-03-24
# Modified: 2026-12-13
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Global setup of Snakemake workflow setup (common to all
#           rules) for the scCODA Snakemake workflow.


###########
# License #
###########

# Common Snakefile for scCODA Snakemake workflow.
# Copyright (C) 2025-2026  Marcel Schilling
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

import json
from runpy import run_path

# Enable validation of config against JSON schemas.
from snakemake.utils import validate

# Enable handling of upstream errors with custom messages.
from snakemake.exceptions import WorkflowError

# Enable regular expression matching.
from re import compile as as_regex
from re import error as RegexError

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

ANNOTATED_SCRNASEQ_DATA_RDS = config["input"].get(
  "annotated_scrnaseq_data_rds"
)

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

# Helper function to expand single confounding factor strings into single value
# string lists and single contrast value strings into single value string lists
# re-using the values as names.
# Additionally, if a contrast value list or regular expression (see below) is
# unnamed, the value's key (`reference`/`alternative`) is used as name.
def _expand_contrast(contrast_data, value_key):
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

# Expand the shorthand here. The checkpoint resolves regexes from the
# H5AD observations and checks the result against the standardized schema.
for contrast, contrast_data in config["contrasts"].items():
  for key in ("reference", "alternative", "confounders"):
    _expand_contrast(contrast_data, key)
  for key in ("reference", "alternative"):
    value = contrast_data[key]
    if "regex" in value:
      try:
        as_regex(value["regex"])
      except RegexError as error:
        raise WorkflowError(
          f"Invalid {key} regex for contrast `{contrast}`: {error}"
        ) from error

validate(
  config["contrasts"], schema="../schemas/contrasts.expanded.schema.yaml"
)

# Applying schema defaults here keeps them available to all rules. FDRs
# are known before the checkpoint and determine static effect paths.
config.setdefault("params", {})
validate(config["params"], schema="../schemas/params.config.schema.yaml")
# The checkpoint expands all samples, cell types, and reference cell types
# from observed labels. Explicit sample and cell type lists keep their
# configured order. Normalize scalar FDRs and reference labels here.
SCCODA_PARAMS = config["params"]["sccoda"]
if not isinstance(SCCODA_PARAMS["est_fdr"], list):
  SCCODA_PARAMS["est_fdr"] = [SCCODA_PARAMS["est_fdr"]]
references = SCCODA_PARAMS["reference_cell_types"]
if isinstance(references, str) and references != "all":
  SCCODA_PARAMS["reference_cell_types"] = [references]
if (isinstance(references, list) and "automatic" in references
    and len(references) > 1):
  raise WorkflowError(
    "`params.sccoda.reference_cell_types`: `automatic` must stand alone."
  )

FILE_FORMAT_PARAMS = config["params"]["file_formats"]
PLOT_PARAMS = config["params"]["plot"]


#############
# Wildcards #
#############

# Globally constrain common wildcards for extra robustness.
wildcard_constraints:
  contrast = '|'.join([ escape(contrast)
                        for contrast in config["contrasts"].keys() ]),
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
if ANNOTATED_SCRNASEQ_DATA_RDS is None:
  SC_EXPRESSION_H5AD = config["input"]["annotated_scrnaseq_data_h5ad"]
else:
  rds_stem = Path(ANNOTATED_SCRNASEQ_DATA_RDS).stem
  SC_EXPRESSION_H5AD = (
    Path("resources/annotated_scrnaseq") / f"{rds_stem}.h5ad"
  )
SC_EXPRESSION_H5AD_NAME = Path(SC_EXPRESSION_H5AD).name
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


########################
# Resolve observations #
########################

SCHEMA_DIR = workflow.current_basedir.join("../schemas")


checkpoint resolve_observations:
  input:
    sc_expression_h5ad = SC_EXPRESSION_H5AD,
    resolver = workflow.source_path("../scripts/resolve_observations.py"),
    schemas = [
      workflow.source_path(f"../schemas/{name}.schema.yaml")
      for name in (
        "common", "contrasts.config", "contrasts.expanded",
        "contrasts.standardized", "params.config", "params.standardized",
      )
    ]
  output:
    resolved_observations = ensure(
      RESULTS_DIR / ".sccoda" / Path(SC_EXPRESSION_H5AD_NAME).with_suffix(
        ".resolved_observations.json"
      ),
      non_empty=True)
  params:
    identifiers = config["identifiers"],
    contrasts = config["contrasts"],
    samples = SCCODA_PARAMS["samples"],
    cell_types = SCCODA_PARAMS["cell_types"],
    reference_cell_types = SCCODA_PARAMS["reference_cell_types"],
    cell_type_palette = PLOT_PARAMS["palettes"]["cell_type"]
  run:
    # Use the workflow's existing Conda injection and schema validator.
    resolve = run_path(input.resolver)["resolve_observations"]
    manifest = resolve(input.sc_expression_h5ad, params)
    validate(
      manifest["contrasts"],
      schema=SCHEMA_DIR.join("contrasts.standardized.schema.yaml"),
      set_default=False,
    )
    # Validate just the observation-dependent parameters. The raw params
    # schema already checked the other values, including the FDRs.
    validate(
      {
        "sccoda": {
          key: manifest[key]
          for key in ("samples", "cell_types", "reference_cell_types")
        },
        "plot": {"palettes": {"cell_type": manifest["cell_type_palette"]}},
      },
      schema=SCHEMA_DIR.join("params.standardized.schema.yaml"),
      set_default=False,
    )
    Path(output.resolved_observations).write_text(
      json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )


def resolved_observations(wildcards):
  return checkpoints.resolve_observations.get().output.resolved_observations


def read_reference_cell_types(manifest):
  with manifest.open() as handle:
    return json.load(handle)["reference_cell_types"]


def reference_cell_types(wildcards):
  return read_reference_cell_types(resolved_observations(wildcards))


def resolved_observations_for_reference(wildcards):
  manifest = resolved_observations(wildcards)
  references = read_reference_cell_types(manifest)
  if wildcards.reference_cell_type not in references:
    raise WorkflowError(
      f"Reference cell type `{wildcards.reference_cell_type}`"
      " was not selected. "
      f"Available reference targets: {', '.join(references)}."
    )
  return manifest
