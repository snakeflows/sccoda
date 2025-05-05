# SPDX-FileCopyrightText: © 2025 Marcel Schilling <mschilling@ub.edu>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     workflow/rules/model_inference.smk
# Author:   Marcel Schilling <mschilling@ub.edu>
# Created:  2025-04-23
# Modified: 2025-05-05
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Fit scCODA model(s) for the scCODA Snakemake workflow.


###########
# License #
###########

# Model inference Snakefile for scCODA Snakemake workflow.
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


#########
# Paths #
#########

# List of paths to H5ad files with scCODA results for one specific contrast and
# reference cell type combination each.
SCCODA_RESULTS_H5ADS = [
  PER_CONTRAST_RESULTS_DIR / contrast /
    PER_REFERENCE_CELL_TYPE_DIR_NAME / reference_cell_type /
    SCCODA_RESULTS_H5AD_NAME
  for contrast in config["contrasts"]
  for reference_cell_type in config["params"]["sccoda"]["reference_cell_types"]
]

# List of paths to pickle files with scCODA model for one specific contrast and
# reference cell type combination each.
SCCODA_MODEL_PKLS = [ sccoda_results_h5ad.parent / SCCODA_MODEL_PKL_NAME
                      for sccoda_results_h5ad in SCCODA_RESULTS_H5ADS ]


#########
# Rules #
#########

# Fit scCODA model using the corresponding Jupyter Notebook as script & log.
rule model_inference_single_contrast:
  input:
    cell_composition_h5ad = (PER_CONTRAST_RESULTS_DIR / "{contrast}" /
                               CELL_COMPOSITION_H5AD_NAME)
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
    sccoda_results_h5ads = SCCODA_RESULTS_H5ADS,
    sccoda_model_pkls = SCCODA_MODEL_PKLS

# Convenience pseudo-rule to fit all scCODA models.
rule model_inference_all:
  input: rules.model_inference_all_contrasts.input
