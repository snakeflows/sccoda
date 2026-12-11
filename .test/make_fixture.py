# SPDX-FileCopyrightText: © 2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:    .test/make_fixture.py
# Author:  Marcel Schilling <mschilling@idibell.cat>
# Created: 2026-12-11
# License: GNU Affero General Public License version 3 or later
# Purpose: Generate the synthetic cell-level H5AD fixture.


###########
# License #
###########

# Generate the synthetic cell-level H5AD fixture.
# Copyright (C) 2026  Marcel Schilling
#
# This file is part of the scCODA Snakemake workflow.
# The scCODA Snakemake workflow is free software: you can redistribute it
# and/or modify it under the terms of the GNU Affero General Public License
# as published by the Free Software Foundation, either version 3 of the
# License, or (at your option) any later version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Affero General Public
# License for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.


"""Generate a cell-level H5AD for the synthetic composition example."""


###########
# Imports #
###########

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


CELL_TYPES = ("type_a", "type_b", "type_c")
# Sample, condition, collection day, and cell counts in CELL_TYPES order.
SAMPLES = (
  ("sample_a", "control", 1, (4, 2, 1)),
  ("sample_b", "response_early", 1, (2, 5, 3)),
  ("sample_c", "control", 2, (3, 1, 4)),
  ("sample_d", "response_late", 2, (1, 3, 6)),
  ("sample_e", "holdout", 1, (5, 4, 3)),
)


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("output", type=Path, help="destination H5AD")
  parser.add_argument(
    "--inconsistent-day", action="store_true",
    help="give one cell in sample_a a different collection day",
  )
  args = parser.parse_args()

  cells = [
    (sample, condition, day, cell_type)
    for sample, condition, day, counts in SAMPLES
    for cell_type, count in zip(CELL_TYPES, counts, strict=True)
    for _ in range(count)
  ]
  obs = pd.DataFrame(
    cells, columns=["sample_id", "condition", "collection_day", "cell_type"],
    index=pd.Index([f"cell_{i:03d}" for i in range(len(cells))], name="barcode"),
  )
  if args.inconsistent_day:
    obs.iloc[0, obs.columns.get_loc("collection_day")] = 2
  for column in ("sample_id", "condition", "cell_type"):
    obs[column] = obs[column].astype("category")

  features = pd.DataFrame(index=["feature_a", "feature_b"])
  expression = csr_matrix(np.tile(np.array([1, 2], dtype=np.int32), (len(obs), 1)))
  args.output.parent.mkdir(parents=True, exist_ok=True)
  ad.AnnData(X=expression, obs=obs, var=features).write_h5ad(args.output)


if __name__ == "__main__":
  main()
