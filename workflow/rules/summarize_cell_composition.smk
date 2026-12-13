# SPDX-FileCopyrightText: © 2025-2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     workflow/rules/summarize_cell_composition.smk
# Author:   Marcel Schilling <mschilling@idibell.cat>
# Created:  2025-04-10
# Modified: 2026-12-13
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Summarize cell composition for the scCODA Snakemake workflow.


###########
# License #
###########

# Cell composition summary Snakefile for scCODA Snakemake workflow.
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

# List of paths to H5AD files with (previously) annotated scRNA-seq data
# (subset and) formatted for running scCODA for one specific contrast each.
CELL_COMPOSITION_H5ADS = [
  PER_CONTRAST_RESULTS_DIR / contrast / CELL_COMPOSITION_H5AD_NAME
  for contrast in config["contrasts"]
]


#########
# Rules #
#########

# Summarize cell composition for scCODA using the corresponding Jupyter
# Notebook as script & log.
rule summarize_cell_composition_single_contrast:
  input:
    sc_expression_h5ad = config["input"]["annotated_scrnaseq_data_h5ad"],
    resolved_observations = resolved_observations
  output:
    cell_composition_h5ad = ensure(PER_CONTRAST_RESULTS_DIR / "{contrast}" /
                                     CELL_COMPOSITION_H5AD_NAME,
                                   non_empty=True)
  log:
    notebook = ensure(PER_CONTRAST_LOGS_DIR / "{contrast}" /
                        "summarize_cell_composition.ipynb",
                      non_empty=True)
  params:
    identifiers = config["identifiers"],
    h5ad = FILE_FORMAT_PARAMS["h5ad"],
    plots = PLOT_PARAMS["cell_composition"],
    contrast_palette = PLOT_PARAMS["palettes"]["contrast"]
  conda:
    "../envs/summarize_cell_composition.yaml"
  notebook:
    "../notebooks/summarize_cell_composition.py.ipynb"


###########
# Targets #
###########

# Convenience pseudo-rule to summarize the cell composition for all contrasts
# defined in the config.
rule summarize_cell_composition_all_contrasts:
  input: CELL_COMPOSITION_H5ADS

# Convenience pseudo-rule to generate all cell composition summary targets.
rule summarize_cell_composition_all:
  input:
    lambda wildcards: rules.summarize_cell_composition_all_contrasts.input
