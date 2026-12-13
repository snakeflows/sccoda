#!/usr/bin/env Rscript
# SPDX-FileCopyrightText: © 2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:    .test/make_seurat_fixture.R
# Author:  Marcel Schilling <mschilling@idibell.cat>
# Created: 2026-12-13
# License: GNU Affero General Public License version 3 or later
# Purpose: Build a synthetic Seurat RDS for the conversion checks.


###########
# License #
###########

# Build a synthetic Seurat RDS for the conversion checks.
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
# Libraries #
#############

suppressPackageStartupMessages(library(SeuratObject))


##########################
# Seurat fixture writing #
##########################

cells <- read.delim(snakemake@input[["cells"]], row.names = "barcode",
                    check.names = FALSE)
feature_ids <- c("feature-a", "feature-b")
counts <- Matrix::Matrix(t(as.matrix(cells[, feature_ids])), sparse = TRUE)
# Keep the matrix in a different barcode order from the input table.
counts <- counts[, rev(colnames(counts)), drop = FALSE]
annotations <- cells[, !names(cells) %in% feature_ids, drop = FALSE]
annotations$cell_type <- factor(annotations$cell_type)
annotations$condition <- ordered(annotations$condition, levels = c(
  "holdout", "control", "response_early", "response_late"
))
annotations$unused <- "not used by scCODA"
annotations$included <- TRUE
annotations$missing_character <- NA_character_
annotations$missing_integer <- NA_integer_
annotations[["_index"]] <- "reserved"

# CreateSeuratObject drops the ordered class when it reorders metadata.
annotations <- annotations[colnames(counts), , drop = FALSE]
seurat <- CreateSeuratObject(counts = CreateAssay5Object(counts = counts),
                             meta.data = annotations)
stopifnot(is.ordered(seurat[[]][["condition"]]))
if (ncol(counts) > 1L) {
  LayerData(seurat[["RNA"]], layer = "partial") <- counts[, -1, drop = FALSE]
}

# The override selects a different layer with distinct counts.
alternate_counts <- 2 * counts
alternate_assay <- CreateAssay5Object(counts = alternate_counts)
LayerData(alternate_assay, layer = "selected") <- alternate_counts
LayerData(alternate_assay, layer = "single") <- (
  alternate_counts[1, , drop = FALSE]
)
seurat[["ALT"]] <- alternate_assay

saveRDS(seurat, snakemake@output[["seurat_rds"]])
