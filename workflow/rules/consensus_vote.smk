# SPDX-FileCopyrightText: © 2025-2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     workflow/rules/consensus_vote.smk
# Author:   Marcel Schilling <mschilling@idibell.cat>
# Created:  2025-04-29
# Modified: 2026-12-13
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Summarize scCODA results across reference cell types for the scCODA
#           Snakemake workflow.


###########
# License #
###########

# Consensus vote Snakefile for scCODA Snakemake workflow.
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

# List of paths to TSV files with scCODA consensus vote results for one
# specific contrast and desired false discovery rate.
SCCODA_CONSENSUS_VOTE_TSVS = [
  PER_CONTRAST_RESULTS_DIR / contrast /
    PER_EST_FDR_DIR_NAME / f"{est_fdr}" /
    SCCODA_CONSENSUS_VOTE_TSV_NAME
  for est_fdr in config["params"]["sccoda"]["est_fdr"]
  for contrast in config["contrasts"]
]


def consensus_effects(wildcards):
  # For one contrast and FDR, paths follow the manifest's reference order.
  return credible_effects_paths(
    [wildcards.contrast], [wildcards.est_fdr], reference_cell_types(wildcards)
  )


def consensus_automatic_fit(wildcards):
  if reference_cell_types(wildcards) == ["automatic"]:
    return [
      PER_CONTRAST_RESULTS_DIR / wildcards.contrast /
      PER_REFERENCE_CELL_TYPE_DIR_NAME / "automatic" / SCCODA_RESULTS_H5AD_NAME
    ]
  return []


#########
# Rules #
#########

# Summarize scCODA results across reference cell types using the corresponding
# Jupyter Notebook as script & log.
rule consensus_vote_single_contrast_and_fdr:
  input:
    sccoda_per_reference_cell_type_credible_effects_tsvs = consensus_effects,
    automatic_fit_h5ad = consensus_automatic_fit,
    resolved_observations = resolved_observations
  output:
    sccoda_consensus_vote_tsv = ensure(PER_CONTRAST_RESULTS_DIR /
                                         "{contrast}" /
                                         PER_EST_FDR_DIR_NAME / "{est_fdr}" /
                                         SCCODA_CONSENSUS_VOTE_TSV_NAME,
                                       non_empty=True)
  log:
    notebook = ensure(PER_CONTRAST_LOGS_DIR / "{contrast}" /
                        PER_EST_FDR_DIR_NAME / "{est_fdr}" /
                        "consensus_vote.ipynb",
                      non_empty=True)
  params:
    consensus = config["params"]["consensus_vote"],
    tsv = FILE_FORMAT_PARAMS["tsv"]
  conda:
    "../envs/consensus_vote.yaml"
  threads: config["params"]["file_formats"]["tsv"]["read"]["n_threads"]
  notebook:
    "../notebooks/consensus_vote.py.ipynb"


###########
# Targets #
###########

# Convenience pseudo-rule to summarize scCODA results across reference cell
# types for all contrasts and desired false discovery rates defined in the
# config.
rule consensus_vote_all_contrasts_and_fdrs:
  input: SCCODA_CONSENSUS_VOTE_TSVS

# Convenience pseudo-rule to summarize all scCODA results across reference cell
# types.
rule consensus_vote_all:
  input:
    lambda wildcards: rules.consensus_vote_all_contrasts_and_fdrs.input
