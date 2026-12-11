# SPDX-FileCopyrightText: © 2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     .test/check_baseline.py
# Author:   Marcel Schilling <mschilling@idibell.cat>
# Created:  2026-12-11
# Modified: 2026-12-11
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Check the scCODA public entry points with a synthetic H5AD.


###########
# License #
###########

# Check the scCODA public entry points with a synthetic H5AD.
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


"""Check the synthetic example through Snakemake's public entry points."""


###########
# Imports #
###########

import csv
import re
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import anndata as ad
import numpy as np
from pandas.api.types import is_numeric_dtype
from scipy.sparse import issparse


TEST_DIR = Path(__file__).resolve().parent
REPO = TEST_DIR.parent
PROFILE = REPO / "workflow/profiles/default"
CONFIG = TEST_DIR / "config/config.yaml"
INPUT = Path("resources/synthetic.h5ad")
STANDALONE = REPO / "workflow/Snakefile"
WORKED_IMPORT = TEST_DIR / "Snakefile"
MANIFEST = "results/.sccoda/synthetic.resolved_observations.json"
COMPOSITION_H5AD = "results/per_contrast/response/synthetic.cell_composition.h5ad"

CHECKPOINT = "resolve_observations"
PRODUCER = "generate_synthetic_h5ad"
COMPOSITION_RULE = "summarize_cell_composition_single_contrast"
FIT_RULE = "model_inference_single_contrast"
EFFECTS_RULE = "credible_effects_determination"
COMPOSITION_TARGET = "summarize_cell_composition_all"
FIT_TARGET = "model_inference_all"
EFFECTS_TARGET = "credible_effects_determination_all"
JOB_BLOCK = re.compile(
  r"^[ \t]*(?:local)?(?:rule|checkpoint)[ \t]+(\w+):[ \t]*\n"
  r"((?:[ \t]+[^\n]*\n)*)",
  re.MULTILINE,
)


def planned_jobs(output):
  """Read the rule and concrete file paths from each dry-run job."""
  for rule, block in JOB_BLOCK.findall(output):
    files = {}
    for line in block.splitlines():
      directive, _, paths = line.strip().partition(":")
      if directive in ("input", "output"):
        files[directive] = frozenset(paths.strip().split(", "))
    yield rule, files.get("input", frozenset()), files.get("output", frozenset())


class BaselineTests(unittest.TestCase):
  def setUp(self):
    scratch = tempfile.TemporaryDirectory(prefix="sccoda-baseline-")
    self.addCleanup(scratch.cleanup)
    self.workdir = Path(scratch.name)

  def make_fixture(self, *options):
    self.run_command(sys.executable, TEST_DIR / "make_fixture.py", INPUT, *options)

  def run_command(self, *args, succeeds=True):
    result = subprocess.run(
      args, cwd=self.workdir, capture_output=True, text=True, check=False,
    )
    self.assertEqual(
      result.returncode == 0, succeeds,
      f"{' '.join(map(str, args))}\n{result.stdout}\n{result.stderr}",
    )
    return result

  def snakemake(self, snakefile, *targets, options=(), configs=(), succeeds=True):
    return self.run_command(
      "snakemake", "--snakefile", snakefile, "--workflow-profile", PROFILE,
      "--cores", "1", *options, "--configfile", CONFIG, *configs, "--", *targets,
      succeeds=succeeds,
    )

  def check_plan(self, snakefile, references, alias="", prefix="", configs=()):
    self.snakemake(snakefile, alias + CHECKPOINT, configs=configs)
    targets = (
      alias + COMPOSITION_TARGET, alias + FIT_TARGET, alias + EFFECTS_TARGET,
    )
    result = self.snakemake(
      snakefile, *targets, options=("--dry-run", "--nocolor"), configs=configs,
    )
    jobs = Counter(planned_jobs(result.stdout + "\n" + result.stderr))

    input_path = self.workdir / INPUT if alias else INPUT
    composition = prefix + COMPOSITION_H5AD
    manifest = prefix + MANIFEST
    expected = [
      (alias + COMPOSITION_RULE, frozenset([str(input_path), manifest]),
       frozenset([composition])),
      (alias + COMPOSITION_TARGET, frozenset([composition]), frozenset()),
    ]
    results = f"{prefix}results/per_contrast/response"
    effects = []
    fitted = []
    for reference in references:
      fit_dir = f"{results}/per_reference_cell_type/{reference}"
      model_files = frozenset([
        f"{fit_dir}/synthetic.sccoda_results.h5ad",
        f"{fit_dir}/synthetic.sccoda_model.pkl",
      ])
      fit_inputs = frozenset([composition, manifest])
      expected.append((alias + FIT_RULE, fit_inputs, model_files))
      fitted.extend(model_files)
      for fdr in ("0.05", "0.1"):
        path = f"{fit_dir}/per_est_fdr/{fdr}/synthetic.sccoda_results.credible_effects.tsv"
        effect_inputs = model_files | {manifest}
        expected.append(
          (alias + EFFECTS_RULE, effect_inputs, frozenset([path]))
        )
        effects.append(path)
    expected.append((alias + FIT_TARGET, frozenset(fitted), frozenset()))
    expected.append((alias + EFFECTS_TARGET, frozenset(effects), frozenset()))
    self.assertEqual(jobs, Counter(expected))

  def check_reference_cases(self, snakefile, **namespace):
    with self.subTest(reference="default all"):
      self.check_plan(snakefile, ("type_a", "type_b", "type_c"), **namespace)

    automatic = self.workdir / "automatic.yaml"
    automatic.write_text("params:\n  sccoda:\n    reference_cell_types: automatic\n")
    with self.subTest(reference="automatic"):
      self.check_plan(snakefile, ("automatic",), configs=(automatic,), **namespace)

  def test_standalone_plan(self):
    self.make_fixture()
    self.check_reference_cases(STANDALONE)

  def test_import_plan(self):
    self.make_fixture()
    self.check_reference_cases(WORKED_IMPORT, alias="sccoda_", prefix="sccoda/")

  def test_import_composition(self):
    self.make_fixture()
    self.snakemake(WORKED_IMPORT, "composition")
    self.check_composition()

  def test_import_composition_from_producer(self):
    producer = self.workdir / "producer.yaml"
    producer.write_text("produce_fixture: true\n")
    self.assertFalse((self.workdir / INPUT).exists())
    planned = self.snakemake(
      WORKED_IMPORT, "composition", "sccoda_" + EFFECTS_TARGET,
      options=("--dry-run", "--nocolor"), configs=(producer,),
    )
    jobs = {rule: (inputs, outputs) for rule, inputs, outputs
            in planned_jobs(planned.stdout + planned.stderr)}
    self.assertEqual(set(jobs), {
      PRODUCER, "sccoda_" + CHECKPOINT, "sccoda_" + COMPOSITION_RULE,
      "composition", "sccoda_" + EFFECTS_TARGET,
    })
    h5ad = str(self.workdir / INPUT)
    self.assertEqual(jobs[PRODUCER][1], {h5ad})
    checkpoint_inputs, checkpoint_outputs = jobs["sccoda_" + CHECKPOINT]
    self.assertIn(h5ad, checkpoint_inputs)
    self.assertEqual(checkpoint_outputs, {"sccoda/" + MANIFEST})
    source_names = {
      Path(path.removesuffix(" (cached)")).name for path in checkpoint_inputs
    }
    self.assertTrue({
      "resolve_observations.py",
      "contrasts.standardized.schema.yaml",
      "params.standardized.schema.yaml",
    }.issubset(source_names))
    self.assertFalse((self.workdir / INPUT).exists())

    self.snakemake(WORKED_IMPORT, "composition", configs=(producer,))
    self.check_composition()
    warm = self.snakemake(WORKED_IMPORT, "composition", configs=(producer,))
    self.assertIn("Nothing to be done", warm.stdout + warm.stderr)

    references = self.workdir / "references.yaml"
    references.write_text(
      "params:\n  sccoda:\n    reference_cell_types: [type_a, type_c]\n"
    )
    self.check_plan(
      WORKED_IMPORT, ("type_a", "type_c"),
      alias="sccoda_", prefix="sccoda/", configs=(producer, references),
    )
    removed_reference = (
      "sccoda/results/per_contrast/response/per_reference_cell_type/type_b/"
      "synthetic.sccoda_results.h5ad"
    )
    rejected = self.snakemake(
      WORKED_IMPORT, removed_reference, options=("--dry-run",),
      configs=(producer, references), succeeds=False,
    )
    self.assertIn(
      "Reference cell type `type_b` was not selected",
      rejected.stdout + rejected.stderr,
    )

  def check_composition(self):
    composition = ad.read_h5ad(self.workdir / "sccoda" / COMPOSITION_H5AD)

    samples = ["sample_a", "sample_b", "sample_c", "sample_d"]
    self.assertEqual(list(composition.obs_names), samples)
    self.assertEqual(list(composition.obs["sample_id"]), samples)
    self.assertEqual(list(composition.var_names), ["type_a", "type_b", "type_c"])
    counts = composition.X.toarray() if issparse(composition.X) else composition.X
    np.testing.assert_array_equal(counts, [
      [4, 2, 1],
      [2, 5, 3],
      [3, 1, 4],
      [1, 3, 6],
    ])
    self.assertEqual(list(composition.obs["response"]), [
      "control", "response", "control", "response",
    ])
    self.assertTrue(is_numeric_dtype(composition.obs["collection_day"]))
    self.assertEqual(list(composition.obs["collection_day"]), [1, 1, 2, 2])

  def test_import_credible_effects_from_producer(self):
    producer = self.workdir / "producer.yaml"
    producer.write_text("produce_fixture: true\n")
    fit_dir = Path(
      "sccoda/results/per_contrast/response/per_reference_cell_type/type_a"
    )
    effects = (
      fit_dir / "per_est_fdr/0.1" /
      "synthetic.sccoda_results.credible_effects.tsv"
    )
    self.snakemake(WORKED_IMPORT, str(effects), configs=(producer,))
    self.check_composition()

    fit = ad.read_h5ad(self.workdir / fit_dir / "synthetic.sccoda_results.h5ad")
    cell_types = ["type_a", "type_b", "type_c"]
    self.assertEqual(list(fit.var_names), cell_types)
    summaries = (
      "intercept_df",
      "effect_df_Q('response')[T.response]",
      "effect_df_Q('collection_day')",
    )
    for key in summaries:
      self.assertEqual(list(fit.varm[key].index), cell_types)
    self.assertGreater(
      (self.workdir / fit_dir / "synthetic.sccoda_model.pkl").stat().st_size, 0,
    )

    with (self.workdir / effects).open(newline="") as stream:
      reader = csv.DictReader(stream, delimiter="\t")
      self.assertTrue(
        {"cell_type", "credible_effect", "enriched", "log2fc"}
        .issubset(reader.fieldnames or [])
      )
      rows = list(reader)
    self.assertCountEqual([row["cell_type"] for row in rows], cell_types)
    for row in rows:
      log2fc = float(row["log2fc"])
      self.assertIn(row["credible_effect"], {"true", "false"})
      expected = ""
      if row["credible_effect"] == "true":
        expected = "control" if log2fc < 0 else "response"
      self.assertEqual(row["enriched"], expected)

  def test_import_rejects_inconsistent_sample_covariate(self):
    self.make_fixture("--inconsistent-day")
    result = self.snakemake(
      WORKED_IMPORT, "composition", succeeds=False,
    )
    diagnostic = result.stdout + result.stderr
    self.assertIn("Sample `sample_a`", diagnostic)
    self.assertIn("with different values for `collection_day`", diagnostic)
    self.assertIn("a confounding factor specified for contrast `response`", diagnostic)
    self.assertFalse((self.workdir / "sccoda" / COMPOSITION_H5AD).exists())

  def test_named_palette_with_all_cell_types_and_references(self):
    self.make_fixture()
    palette = self.workdir / "palette.yaml"
    palette.write_text(
      "params:\n  plot:\n    palettes:\n      cell_type:\n"
      "        type_a: red\n        type_b: green\n        type_c: blue\n"
    )
    self.check_plan(
      WORKED_IMPORT, ("type_a", "type_b", "type_c"),
      alias="sccoda_", prefix="sccoda/", configs=(palette,),
    )

  def test_import_rejects_an_unknown_sample(self):
    self.make_fixture()
    samples = self.workdir / "samples.yaml"
    samples.write_text(
      "params:\n  sccoda:\n    samples: [sample_a, unknown_sample]\n"
    )
    result = self.snakemake(
      WORKED_IMPORT, "composition", configs=(samples,), succeeds=False,
    )
    self.assertIn("Unknown samples in observation `sample_id`", result.stderr)
    self.assertIn("unknown_sample", result.stderr)
    self.assertFalse((self.workdir / "sccoda" / COMPOSITION_H5AD).exists())


if __name__ == "__main__":
  unittest.main()
