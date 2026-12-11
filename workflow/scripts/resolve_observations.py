# SPDX-FileCopyrightText: © 2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:    workflow/scripts/resolve_observations.py
# Author:  Marcel Schilling <mschilling@idibell.cat>
# Created: 2026-12-11
# License: GNU Affero General Public License version 3 or later
# Purpose: Resolve and validate observation-dependent scCODA inputs.


###########
# License #
###########

# Copyright (C) 2026  Marcel Schilling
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


"""Resolve observation-dependent config for one annotated H5AD."""

from copy import deepcopy
from re import compile as as_regex

from anndata.io import read_elem
from h5py import File as h5file
from matplotlib import colormaps
from matplotlib.colors import is_color_like as is_valid_color
from matplotlib.colors import to_hex as color_to_hex
from ordered_set import OrderedSet


# Read obs element-wise without loading the expression matrix.
def load_observations(input_h5ad):
  try:
    h5ad = h5file(input_h5ad, mode="r")
  except OSError as error:
    raise ValueError(
      f"Failed to open input H5AD file `{input_h5ad}`!"
    ) from error
  with h5ad:
    if "obs" not in h5ad:
      raise ValueError(
        f"Input H5AD file `{input_h5ad}` does not contain an `obs` element!"
      )
    return read_elem(h5ad["obs"])


def select_entries(obs, column, selection, label, input_h5ad):
  observed = set(obs[column])
  if selection == "all":
    if len(observed) < 2:
      raise ValueError(
        f"Less than two {label} (identified by observation `{column}`) "
        f"found in input H5AD file `{input_h5ad}`!"
      )
    if any(not isinstance(value, str) for value in observed):
      raise ValueError(
        f"Expected string labels in observation `{column}` in `{input_h5ad}`!"
      )
    return sorted(observed)
  missing = OrderedSet(selection).difference(observed)
  if missing:
    raise ValueError(
      f"Unknown {label} in observation `{column}` in input H5AD file "
      f"`{input_h5ad}`: {', '.join(missing)}"
    )
  return selection


def resolve_contrasts(contrasts, obs, sample_column, input_h5ad):
  contrasts = deepcopy(contrasts)
  for name, contrast in contrasts.items():
    column = contrast["observation"]
    if column not in obs:
      raise ValueError(
        f"Observation `{column}` specified for contrast `{name}` does not "
        "exist "
        f"in input H5AD file `{input_h5ad}`!"
      )
    observed = set(obs[column])
    for key in ("reference", "alternative"):
      group = contrast[key]
      if "regex" in group:
        pattern = as_regex(group.pop("regex"))
        if any(not isinstance(value, str) for value in observed):
          raise ValueError(
            f"Regex for {key} of contrast `{name}` requires string labels in "
            f"observation `{column}` in `{input_h5ad}`!"
          )
        group["values"] = sorted(
          value for value in observed if pattern.match(value)
        )
        if not group["values"]:
          raise ValueError(
            f"Regex `{pattern.pattern}` for {key} of contrast `{name}` "
            "matched "
            f"no values in observation `{column}` in `{input_h5ad}`!"
          )
      else:
        missing = sorted(set(group["values"]) - observed)
        if missing:
          raise ValueError(
            f"Values specified as {key} for contrast `{name}` do not exist in "
            f"observation `{column}` in `{input_h5ad}`: {', '.join(missing)}"
          )
    overlap = set(contrast["reference"]["values"]).intersection(
      contrast["alternative"]["values"]
    )
    if overlap:
      raise ValueError(
        f"Contrast `{name}` has overlapping definitions of reference and "
        f"alternative values in `{column}`: {', '.join(sorted(overlap))}"
      )

    # Each sample must have a single value for the contrast observation
    # and for each configured confounder.
    for observation in dict.fromkeys([column, *contrast["confounders"]]):
      role = (
        "the observation" if observation == column else "a confounding factor"
      )
      if observation not in obs:
        raise ValueError(
          f"Observation `{observation}`, {role} specified for "
          f"contrast `{name}`, "
          f"does not exist in input H5AD file `{input_h5ad}`!"
        )
      sample_counts = obs[list(dict.fromkeys([sample_column, observation]))]
      sample_counts = (
        sample_counts.drop_duplicates()[sample_column].value_counts()
      )
      for sample in sample_counts[sample_counts > 1].index:
        raise ValueError(
          f"Sample `{sample}` (specified via identifier `{sample_column}`) "
          f"matches cells with different values for `{observation}`, {role} "
          f"specified for contrast `{name}`, in input H5AD "
          f"file `{input_h5ad}`!"
        )
  return contrasts


def resolve_palette(palette, cell_types):
  if isinstance(palette, str):
    if palette not in colormaps:
      raise ValueError(
        f"Palette `{palette}` is not a valid matplotlib palette!"
      )
    colormap = colormaps[palette]
    return {
      cell_type: color_to_hex(colormap(index % colormap.N))
      for index, cell_type in enumerate(cell_types)
    }

  missing = sorted(set(cell_types) - palette.keys())
  extra = sorted(palette.keys() - set(cell_types))
  if missing or extra:
    raise ValueError(
      f"Cell type palette must cover exactly the selected cell types. "
      f"Missing: {', '.join(missing) or 'none'}. "
      f"Extra: {', '.join(extra) or 'none'}."
    )
  for cell_type, color in palette.items():
    if not is_valid_color(color):
      raise ValueError(f"Invalid color `{color}` for cell type `{cell_type}`!")
  return palette


def resolve_observations(input_h5ad, params):
  obs = load_observations(input_h5ad)
  for role, column in params.identifiers.items():
    if column not in obs:
      raise ValueError(
        f"Identifier `{column}` (specified as `{role}` identifier) does not "
        f"exist in input H5AD file `{input_h5ad}`!"
      )
  sample_column = params.identifiers["sample"]
  cell_type_column = params.identifiers["cell_type"]
  samples = select_entries(
    obs, sample_column, params.samples, "samples", input_h5ad
  )
  cell_types = select_entries(
    obs, cell_type_column, params.cell_types, "cell types", input_h5ad
  )
  contrasts = resolve_contrasts(
    params.contrasts, obs, sample_column, input_h5ad
  )
  references = params.reference_cell_types
  if references == "all":
    references = cell_types
  unselected = sorted(set(references) - set(cell_types) - {"automatic"})
  if unselected:
    raise ValueError(f"Untested reference cell types: {', '.join(unselected)}")
  return {
    "contrasts": contrasts,
    "samples": samples,
    "cell_types": cell_types,
    "reference_cell_types": references,
    "cell_type_palette": resolve_palette(params.cell_type_palette, cell_types),
  }
