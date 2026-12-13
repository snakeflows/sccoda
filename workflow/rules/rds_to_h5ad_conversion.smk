# SPDX-FileCopyrightText: © 2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:    workflow/rules/rds_to_h5ad_conversion.smk
# Author:  Marcel Schilling <mschilling@idibell.cat>
# Created: 2026-12-13
# License: GNU Affero General Public License version 3 or later
# Purpose: Convert an annotated Seurat RDS to a cell-level H5AD.


###########
# License #
###########

# Seurat RDS conversion rule for the scCODA Snakemake workflow.
# Copyright (C) 2026  Marcel Schilling
#
# This file is part of the scCODA Snakemake workflow.
# The scCODA Snakemake workflow is free software: you can redistribute it
# and/or modify it under the terms of the GNU Affero General Public
# License as published by the Free Software Foundation, either version 3
# of the License, or (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Affero General Public License for more details.
#
# You should have received a copy of the GNU Affero General Public
# License along with this program.
# If not, see <https://www.gnu.org/licenses/>.


#############
# Constants #
#############

# Retain the columns needed across all contrasts in one converted file.
SEURAT_ANNOTATION_COLUMNS = set(config["identifiers"].values())
for contrast_data in config["contrasts"].values():
  SEURAT_ANNOTATION_COLUMNS.add(contrast_data["observation"])
  SEURAT_ANNOTATION_COLUMNS.update(contrast_data["confounders"])

RDS_TO_H5AD_LOG_STEM = (LOGS_DIR / "rds_to_h5ad_conversion" /
                       Path(SC_EXPRESSION_H5AD).stem)


#########
# Rules #
#########

rule rds_to_h5ad_conversion:
  input:
    seurat_rds = ANNOTATED_SCRNASEQ_DATA_RDS
  output:
    anndata_h5ad = ensure(SC_EXPRESSION_H5AD, non_empty=True)
  log:
    output_log = f"{RDS_TO_H5AD_LOG_STEM}.out",
    error_log = f"{RDS_TO_H5AD_LOG_STEM}.err"
  params:
    seurat_assay = config["input"]["seurat_assay"],
    count_data_layer = config["input"]["count_data_layer"],
    annotation_columns = sorted(SEURAT_ANNOTATION_COLUMNS)
  conda:
    "../envs/rds_to_h5ad_conversion.yaml"
  script:
    "../scripts/rds_to_h5ad_conversion.R"


###########
# Targets #
###########

rule rds_to_h5ad_conversion_all:
  input:
    lambda wildcards: rules.rds_to_h5ad_conversion.output.anndata_h5ad
