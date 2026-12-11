# SPDX-FileCopyrightText: © 2025-2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     workflow/rules/credible_effects_determination.smk
# Author:   Marcel Schilling <mschilling@idibell.cat>
# Created:  2025-05-05
# Modified: 2026-12-11
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Query credible effects from scCODA model(s) for the
#           scCODA Snakemake workflow.


###########
# License #
###########

# Credible effects determination Snakefile for scCODA Snakemake workflow.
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

# Paths to credible-effects TSVs for the given contrasts, reference cell
# types, and desired false discovery rates.
def credible_effects_paths(contrasts, fdrs, references):
  return [
    str(
      PER_CONTRAST_RESULTS_DIR / contrast / PER_REFERENCE_CELL_TYPE_DIR_NAME /
      reference / PER_EST_FDR_DIR_NAME / str(fdr) /
      SCCODA_CREDIBLE_EFFECTS_TSV_NAME
    )
    for fdr in fdrs
    for reference in references
    for contrast in contrasts
  ]


def all_credible_effects(wildcards):
  return credible_effects_paths(
    config["contrasts"], SCCODA_PARAMS["est_fdr"],
    reference_cell_types(wildcards),
  )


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
                           SCCODA_MODEL_PKL_NAME ),
    resolved_observations = resolved_observations_for_reference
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
  params:
    read_pkl = FILE_FORMAT_PARAMS["pkl"]["read"],
    write_tsv = FILE_FORMAT_PARAMS["tsv"]["write"]
  conda:
    "../envs/credible_effects_determination.yaml"
  notebook:
    "../notebooks/credible_effects_determination.py.ipynb"


###########
# Targets #
###########

# Convenience pseudo-rule to fit all scCODA models.
rule credible_effects_determination_all:
  input:
    sccoda_credible_effects_tsvs = all_credible_effects
