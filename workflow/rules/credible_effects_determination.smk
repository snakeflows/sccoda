# SPDX-FileCopyrightText: © 2025 Marcel Schilling <mschilling@ub.edu>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:    workflow/rules/credible_effects_determination.smk
# Author:  Marcel Schilling <mschilling@ub.edu>
# Created: 2025-05-05
# License: GNU Affero General Public License version 3 or later
# Purpose: Query credible effects from scCODA model(s) for the scCODA Snakemake
#          workflow.


###########
# License #
###########

# Credible effects determination Snakefile for scCODA Snakemake workflow.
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

# List of paths to TSV files with credible effects as per scCODA results for
# one specific contrast, reference cell type and desired false discovery rate
# each.
SCCODA_CREDIBLE_EFFECTS_TSVS = [
  PER_CONTRAST_RESULTS_DIR / contrast /
    PER_REFERENCE_CELL_TYPE_DIR_NAME / reference_cell_type /
    PER_EST_FDR_DIR_NAME / f"{est_fdr}" /
    SCCODA_CREDIBLE_EFFECTS_TSV_NAME
  for est_fdr in config["params"]["sccoda"]["est_fdr"]
  for reference_cell_type in config["params"]["sccoda"]["reference_cell_types"]
  for contrast in config["contrasts"]
]


#########
# Rules #
#########

# Fit scCODA model using the corresponding Jupyter Notebook as script & log.
rule credible_effects_determination:
  input:
    sccoda_results_h5ad = ( PER_CONTRAST_RESULTS_DIR / "{contrast}" /
                              PER_REFERENCE_CELL_TYPE_DIR_NAME /
                              "{reference_cell_type}" /
                              SCCODA_RESULTS_H5AD_NAME ),
    sccoda_model_pkl = ( PER_CONTRAST_RESULTS_DIR / "{contrast}" /
                           PER_REFERENCE_CELL_TYPE_DIR_NAME /
                           "{reference_cell_type}" /
                           SCCODA_MODEL_PKL_NAME )
  output:
    sccoda_credible_effects_tsv = ensure(
      PER_CONTRAST_RESULTS_DIR / "{contrast}" /
        PER_REFERENCE_CELL_TYPE_DIR_NAME / "{reference_cell_type}" /
        PER_EST_FDR_DIR_NAME / "{est_fdr}" / SCCODA_CREDIBLE_EFFECTS_TSV_NAME,
      non_empty=True)
  log:
    notebook = ensure(PER_CONTRAST_LOGS_DIR / "{contrast}" /
                        PER_REFERENCE_CELL_TYPE_DIR_NAME /
                        "{reference_cell_type}" /
                        PER_EST_FDR_DIR_NAME / "{est_fdr}" /
                        "credible_effects_determination.ipynb",
                      non_empty=True)
  conda:
    "../envs/credible_effects_determination.yaml"
  notebook:
    "../notebooks/credible_effects_determination.py.ipynb"


###########
# Targets #
###########

# Convenience pseudo-rule to fit all scCODA models.
rule credible_effects_determination_all:
  input: SCCODA_CREDIBLE_EFFECTS_TSVS
