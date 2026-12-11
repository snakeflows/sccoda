# SPDX-FileCopyrightText: © 2025-2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     workflow/rules/model_inference.smk
# Author:   Marcel Schilling <mschilling@idibell.cat>
# Created:  2025-04-23
# Modified: 2026-12-11
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Fit scCODA model(s) for the scCODA Snakemake workflow.


###########
# License #
###########

# Model inference Snakefile for scCODA Snakemake workflow.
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


#########
# Paths #
#########

def model_paths(wildcards, filename):
  references = reference_cell_types(wildcards)
  return [
    str(
      PER_CONTRAST_RESULTS_DIR / contrast / PER_REFERENCE_CELL_TYPE_DIR_NAME /
      reference / filename
    )
    for contrast in config["contrasts"]
    for reference in references
  ]


# Paths to H5AD files with scCODA results for each contrast and reference.
def fitted_h5ads(wildcards):
  return model_paths(wildcards, SCCODA_RESULTS_H5AD_NAME)


# Paths to the corresponding pickled scCODA models.
def fitted_models(wildcards):
  return model_paths(wildcards, SCCODA_MODEL_PKL_NAME)


#########
# Rules #
#########

# Fit scCODA model using the corresponding Jupyter Notebook as script & log.
rule model_inference_single_contrast:
  input:
    cell_composition_h5ad = (PER_CONTRAST_RESULTS_DIR / "{contrast}" /
                               CELL_COMPOSITION_H5AD_NAME),
    resolved_observations = resolved_observations_for_reference
  output:
    sccoda_results_h5ad = ensure(PER_CONTRAST_RESULTS_DIR / "{contrast}" /
                                   PER_REFERENCE_CELL_TYPE_DIR_NAME /
                                   "{reference_cell_type}" /
                                   SCCODA_RESULTS_H5AD_NAME,
                                 non_empty=True),
    sccoda_model_pkl = ensure(PER_CONTRAST_RESULTS_DIR / "{contrast}" /
                                PER_REFERENCE_CELL_TYPE_DIR_NAME /
                                "{reference_cell_type}" /
                                SCCODA_MODEL_PKL_NAME,
                              non_empty=True)
  log:
    notebook = ensure(PER_CONTRAST_LOGS_DIR / "{contrast}" /
                        PER_REFERENCE_CELL_TYPE_DIR_NAME /
                        "{reference_cell_type}" /
                        "model_inference.ipynb",
                      non_empty=True)
  params:
    confounders = lambda wildcards: (
      config["contrasts"][wildcards.contrast]["confounders"]
    ),
    write_h5ad = FILE_FORMAT_PARAMS["h5ad"]["write"],
    write_pkl = FILE_FORMAT_PARAMS["pkl"]["write"]
  conda:
    "../envs/model_inference.yaml"
  notebook:
    "../notebooks/model_inference.py.ipynb"


###########
# Targets #
###########

# Convenience pseudo-rule to fit scCODA model for all contrasts defined in the
# config.
rule model_inference_all_contrasts:
  input:
    sccoda_results_h5ads = fitted_h5ads,
    sccoda_model_pkls = fitted_models

# Convenience pseudo-rule to fit all scCODA models.
rule model_inference_all:
  input:
    sccoda_results_h5ads = lambda wc: (
      rules.model_inference_all_contrasts.input.sccoda_results_h5ads(wc)
    ),
    sccoda_model_pkls = lambda wc: (
      rules.model_inference_all_contrasts.input.sccoda_model_pkls(wc)
    )
