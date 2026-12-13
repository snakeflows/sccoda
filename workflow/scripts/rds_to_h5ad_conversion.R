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

write_encoding <- function(h5_object, encoding, version) {
  rhdf5::h5writeAttribute(encoding, h5_object, "encoding-type",
                         asScalar = TRUE)
  rhdf5::h5writeAttribute(version, h5_object, "encoding-version",
                         asScalar = TRUE)
}

write_singleton_array <- function(file, name, data_type, value, encoding,
                                  memory_type = NULL) {
  shape <- rhdf5::H5Screate_simple(1L)
  on.exit(rhdf5::H5Sclose(shape))
  dataset <- rhdf5::H5Dcreate(file, name, data_type, shape)
  on.exit(rhdf5::H5Dclose(dataset), add = TRUE, after = FALSE)
  rhdf5::H5Dwrite(dataset, value, h5type = memory_type)
  write_encoding(dataset, encoding, "0.2.0")
}

write_nullable_singleton <- function(file, name, data_type, source) {
  rhdf5::h5createGroup(file, name)
  group <- rhdf5::H5Gopen(file, name)
  on.exit(rhdf5::H5Gclose(group))
  values_name <- paste0(name, "/values")
  if (is.character(source)) {
    write_encoding(group, "nullable-string-array", "0.1.0")
    rhdf5::h5writeAttribute("NA", group, "na-value", asScalar = TRUE)
    write_singleton_array(file, values_name, data_type, "", "string-array")
  } else {
    write_encoding(group, "nullable-integer", "0.1.0")
    write_singleton_array(file, values_name, "H5T_STD_I32LE", 0L, "array")
  }
  mask_type <- rhdf5::H5Tenum_create("H5T_NATIVE_SCHAR")
  rhdf5::H5Tenum_insert(mask_type, name = "FALSE", value = 0L)
  rhdf5::H5Tenum_insert(mask_type, name = "TRUE", value = 1L)
  write_singleton_array(file, paste0(name, "/mask"), mask_type, as.raw(1L),
                        "array", memory_type = mask_type)
}

write_scalar_as_array <- function(file, name, encoding, source) {
  scalar <- rhdf5::H5Dopen(file, name)
  data_type <- rhdf5::H5Dget_type(scalar)
  value <- rhdf5::H5Dread(scalar)
  rhdf5::H5Dclose(scalar)
  rhdf5::h5delete(file, name)

  # Scalar serialization loses the null mask for strings and integers.
  if ((is.character(source) || is.integer(source)) && is.na(source)) {
    write_nullable_singleton(file, name, data_type, source)
    return(invisible(NULL))
  }
  if (is.factor(value)) {
    # rhdf5 reads the HDF5 Boolean enum as a factor with codes 1 and 2.
    codes <- as.raw(as.integer(value) - 1L)
    write_singleton_array(file, name, data_type, codes, encoding,
                          memory_type = data_type)
  } else {
    write_singleton_array(file, name, data_type, value, encoding)
  }
}

# anndataR 1.2.3 writes length-one data frame vectors as scalars.
# AnnData requires arrays for the row index and columns.
fix_singleton_dataframe <- function(path, group, source_annotations) {
  file <- rhdf5::H5Fopen(path)
  on.exit(rhdf5::H5Fclose(file))
  dataframe_attributes <- rhdf5::h5readAttributes(file, group)
  columns <- c(dataframe_attributes[["_index"]],
               dataframe_attributes[["column-order"]])
  array_encoding <- c(string = "string-array", "numeric-scalar" = "array")
  for (column in columns) {
    name <- paste(group, column, sep = "/")
    encoding <- rhdf5::h5readAttributes(file, name)[["encoding-type"]]
    if (encoding %in% names(array_encoding)) {
      write_scalar_as_array(file, name, array_encoding[[encoding]],
                            source_annotations[[column]])
    }
  }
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
singleton_axes <- c(obs = ncol(sce) == 1L, var = nrow(sce) == 1L)
adata <- as_AnnData(sce, x_mapping = "counts", layers_mapping = FALSE)
rm(sce, count_matrix, stored_counts, annotations)
invisible(gc())

write_h5ad(adata, h5ad_output)
for (group in names(singleton_axes)[singleton_axes]) {
  source_annotations <- if (group == "obs") adata$obs else NULL
  fix_singleton_dataframe(h5ad_output, group, source_annotations)
}
