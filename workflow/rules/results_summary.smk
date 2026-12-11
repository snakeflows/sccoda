# SPDX-FileCopyrightText: © 2025-2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     workflow/rules/results_summary.smk
# Author:   Marcel Schilling <mschilling@idibell.cat>
# Created:  2025-05-14
# Modified: 2026-12-11
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Summarize scCODA results across desired false discovery rates for
#           the scCODA Snakemake workflow.


###########
# License #
###########

# Results summary Snakefile for scCODA Snakemake workflow.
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

# List of paths to Jupyter notebooks with scCODA results summary results for
# one specific contrast.
RESULTS_SUMMARY_LOGS = [
  PER_CONTRAST_LOGS_DIR / contrast / "results_summary.ipynb"
  for contrast in config["contrasts"]
]


#########
# Rules #
#########

# Summarize scCODA results across desired false discovery values using the
# corresponding Jupyter Notebook as script, output & log.
rule results_summary_single_contrast:
  input:
    sccoda_per_est_fdr_consensus_credible_effects_tsvs = [
      PER_CONTRAST_RESULTS_DIR / "{contrast}" / PER_EST_FDR_DIR_NAME /
        f"{est_fdr}" / SCCODA_CONSENSUS_VOTE_TSV_NAME
      for est_fdr in config["params"]["sccoda"]["est_fdr"]
    ],
    resolved_observations = resolved_observations
  log:
    notebook = ensure(PER_CONTRAST_LOGS_DIR / "{contrast}" /
                        "results_summary.ipynb",
                      non_empty=True)
  params:
    cell_type_identifier = config["identifiers"]["cell_type"],
    read_tsv = FILE_FORMAT_PARAMS["tsv"]["read"],
    est_fdr = SCCODA_PARAMS["est_fdr"]
  conda:
    "../envs/results_summary.yaml"
  threads: config["params"]["file_formats"]["tsv"]["read"]["n_threads"]
  notebook:
    "../notebooks/results_summary.py.ipynb"


###########
# Targets #
###########

# Convenience pseudo-rule to summarize scCODA results across desired false
# discovery rates for all contrasts defined in the config.
rule results_summary_all_contrasts:
  input: RESULTS_SUMMARY_LOGS

# Convenience pseudo-rule to summarize all scCODA results across desired false
# discovery rates.
rule results_summary_all:
  input:
    notebooks = lambda wc: rules.results_summary_all_contrasts.input
