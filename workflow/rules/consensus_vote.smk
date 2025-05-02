# SPDX-FileCopyrightText: © 2025 Marcel Schilling <mschilling@ub.edu>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     workflow/rules/consensus_vote.smk
# Author:   Marcel Schilling <mschilling@ub.edu>
# Created:  2025-04-29
# Modified: 2025-05-02
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Summarize scCODA results across reference cell types for the scCODA
#           Snakemake workflow.


###########
# License #
###########

# Consensus vote Snakefile for scCODA Snakemake workflow.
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

# List of paths to TSV files with scCODA consensus vote results for one
# specific contrast.
SCCODA_CONSENSUS_VOTE_TSVS = [
  PER_CONTRAST_RESULTS_DIR / contrast /
    SCCODA_CONSENSUS_VOTE_TSV_NAME
  for contrast in config["contrasts"]
]


#########
# Rules #
#########

# Summarize scCODA results across reference cell types using the corresponding
# Jupyter Notebook as script & log.
rule consensus_vote_single_contrast:
  input:
    sccoda_results_h5ads = [
      PER_CONTRAST_RESULTS_DIR / "{contrast}" /
        PER_REFERENCE_CELL_TYPE_DIR_NAME / reference_cell_type /
        SCCODA_RESULTS_H5AD_NAME
      for reference_cell_type in
        config["params"]["sccoda"]["reference_cell_types"]
    ]
  output:
    sccoda_consensus_vote_tsv = ensure(PER_CONTRAST_RESULTS_DIR /
                                         "{contrast}" /
                                         SCCODA_CONSENSUS_VOTE_TSV_NAME,
                                       non_empty=True)
  log:
    notebook = ensure(PER_CONTRAST_LOGS_DIR / "{contrast}" /
                        "consensus_vote.ipynb",
                      non_empty=True)
  conda:
    "../envs/consensus_vote.yaml"
  notebook:
    "../notebooks/consensus_vote.py.ipynb"


###########
# Targets #
###########

# Convenience pseudo-rule to summarize scCODA results across reference cell
# types for all contrasts defined in the config.
rule consensus_vote_all_contrasts:
  input: SCCODA_CONSENSUS_VOTE_TSVS

# Convenience pseudo-rule to summarize all scCODA results across reference cell
# types.
rule consensus_vote_all:
  input: rules.consensus_vote_all_contrasts.input
