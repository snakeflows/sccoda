#!/usr/bin/env Rscript
# SPDX-FileCopyrightText: © 2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:    workflow/scripts/rds_to_h5ad_conversion.R
# Author:  Marcel Schilling <mschilling@idibell.cat>
# Created: 2026-12-13
# License: GNU Affero General Public License version 3 or later
# Purpose: Convert a full Seurat counts layer with annotations to H5AD.


###########
# License #
###########

# Seurat RDS conversion script for the scCODA Snakemake workflow.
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


##############
# Parameters #
##############

rds_input <- snakemake@input[["seurat_rds"]]
h5ad_output <- snakemake@output[["anndata_h5ad"]]
seurat_assay <- snakemake@params[["seurat_assay"]]
count_data_layer <- snakemake@params[["count_data_layer"]]
annotation_columns <- snakemake@params[["annotation_columns"]]


##################
# Output logging #
##################

sink(snakemake@log[["output_log"]], split = TRUE)
sink(file(snakemake@log[["error_log"]], open = "wt"), type = "message")


#############
# Libraries #
#############

suppressPackageStartupMessages({
  library(SeuratObject)
  library(SingleCellExperiment)
  library(anndataR)
})


#############
# Functions #
#############

valid_ids <- function(ids) {
  length(ids) > 0L && !anyNA(ids) && all(nzchar(ids)) &&
    anyDuplicated(ids) == 0L
}


#####################
# RDS input reading #
#####################

seurat <- readRDS(rds_input)
if (!inherits(seurat, "Seurat")) {
  stop("Input file `", rds_input, "` must contain a Seurat object.")
}


####################
# Count extraction #
####################

# SingleCellExperiment loads another Assays function.
if (!seurat_assay %in% SeuratObject::Assays(seurat)) {
  stop("Assay `", seurat_assay, "` does not exist in `", rds_input, "`.")
}

assay <- seurat[[seurat_assay]]
layer_description <- paste0("Layer `", count_data_layer, "` of assay `",
                            seurat_assay, "` in `", rds_input, "`")
if (!count_data_layer %in% Layers(assay)) {
  stop(layer_description, " does not exist. Select one exact layer name.")
}

count_matrix <- LayerData(assay, layer = count_data_layer)
if (!is(count_matrix, "dgCMatrix")) {
  stop(layer_description, " must be a sparse dgCMatrix, found ",
       class(count_matrix)[1], ".")
}
stored_counts <- count_matrix@x
if (any(!is.finite(stored_counts)) || any(stored_counts < 0) ||
    any(stored_counts != round(stored_counts))) {
  stop(layer_description, " must contain finite, nonnegative integer counts.")
}
if (!valid_ids(rownames(count_matrix))) {
  stop(layer_description, " must have unique, nonempty feature IDs.")
}


########################
# Annotation alignment #
########################

barcodes <- colnames(count_matrix)
source_barcodes <- colnames(seurat)
if (!valid_ids(barcodes) || !valid_ids(source_barcodes)) {
  stop(layer_description, " and the Seurat object must have unique, ",
       "nonempty cell barcodes.")
}
if (!setequal(barcodes, source_barcodes)) {
  stop(layer_description, " must cover all Seurat cells (",
       length(setdiff(source_barcodes, barcodes)), " missing, ",
       length(setdiff(barcodes, source_barcodes)), " unexpected barcodes).")
}

annotations <- seurat[[]]
if (!setequal(rownames(annotations), barcodes)) {
  stop("Cell annotation barcodes in `", rds_input,
       "` do not match the selected count layer.")
}
missing_columns <- setdiff(annotation_columns, names(annotations))
if (length(missing_columns) > 0L) {
  stop("Missing required Seurat annotation columns in `", rds_input, "`: ",
       paste(missing_columns, collapse = ", "), ".")
}
if ("_index" %in% annotation_columns) {
  stop("Seurat annotation `_index` is reserved for H5AD barcodes. ",
       "Rename the metadata column and update the scCODA configuration.")
}
annotations <- annotations[barcodes, annotation_columns, drop = FALSE]

# Free memory before allocating the H5AD representation.
rm(seurat, assay)
invisible(gc())


###################
# AnnData writing #
###################

sce <- SingleCellExperiment(
  assays = list(counts = count_matrix),
  colData = DataFrame(annotations, check.names = FALSE)
)
adata <- as_AnnData(sce, x_mapping = "counts", layers_mapping = FALSE)
rm(sce, count_matrix, stored_counts, annotations)
invisible(gc())

write_h5ad(adata, h5ad_output)
