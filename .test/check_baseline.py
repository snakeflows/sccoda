# SPDX-FileCopyrightText: © 2026 Marcel Schilling <mschilling@idibell.cat>
# SPDX-License-Identifier: AGPL-3.0-or-later


#########
# About #
#########

# File:     .test/check_baseline.py
# Author:   Marcel Schilling <mschilling@idibell.cat>
# Created:  2026-12-11
# Modified: 2026-12-13
# License:  GNU Affero General Public License version 3 or later
# Purpose:  Check the scCODA public entry points with synthetic inputs.


###########
# License #
###########

# Check the scCODA public entry points with synthetic inputs.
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


"""Check synthetic inputs through the public Snakemake entry points."""


###########
# Imports #
###########

import csv
import json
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
SEURAT_CONFIG = TEST_DIR / "config/seurat.yaml"
INPUT = Path("resources/synthetic.h5ad")
SEURAT_INPUT = Path("resources/synthetic.rds")
CONVERTED_H5AD = Path("resources/annotated_scrnaseq/synthetic.h5ad")
STANDALONE = REPO / "workflow/Snakefile"
WORKED_IMPORT = TEST_DIR / "Snakefile"
MANIFEST = "results/.sccoda/synthetic.resolved_observations.json"
COMPOSITION_H5AD = "results/per_contrast/response/synthetic.cell_composition.h5ad"

CHECKPOINT = "resolve_observations"
CONVERTER = "rds_to_h5ad_conversion"
PRODUCER = "generate_synthetic_h5ad"
COMPOSITION_RULE = "summarize_cell_composition_single_contrast"
FIT_RULE = "model_inference_single_contrast"
EFFECTS_RULE = "credible_effects_determination"
COMPOSITION_TARGET = "summarize_cell_composition_all"
FIT_TARGET = "model_inference_all"
EFFECTS_TARGET = "credible_effects_determination_all"
CONSENSUS_RULE = "consensus_vote_single_contrast_and_fdr"
SUMMARY_RULE = "results_summary_single_contrast"
CONTRAST_RESULTS = Path("results/per_contrast/response")
CONTRAST_LOGS = Path("logs/per_contrast/response")
EFFECTS_TSV = "synthetic.sccoda_results.credible_effects.tsv"
CONSENSUS_TSV = "synthetic.sccoda_results.credible_effects.consensus_vote.tsv"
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

  def make_seurat_fixture(self, single_cell=False):
    self.make_fixture()
    cells = ad.read_h5ad(self.workdir / INPUT).obs
    cells["collection_day"] += 0.25
    cells["feature-a"] = np.arange(len(cells)) % 5
    cells["feature-b"] = 2 * (np.arange(len(cells)) % 3)
    if single_cell:
      cells = cells.iloc[[1]]
    cells.to_csv(self.workdir / "resources/seurat_cells.tsv", sep='\t')
    self.snakemake(WORKED_IMPORT, "generate_synthetic_seurat",
                   configfile=SEURAT_CONFIG)
    return cells

  def run_command(self, *args, succeeds=True):
    result = subprocess.run(
      args, cwd=self.workdir, capture_output=True, text=True, check=False,
    )
    self.assertEqual(
      result.returncode == 0, succeeds,
      f"{' '.join(map(str, args))}\n{result.stdout}\n{result.stderr}",
    )
    return result

  def snakemake(self, snakefile, *targets, options=(), configs=(),
                configfile=CONFIG, succeeds=True):
    return self.run_command(
      "snakemake", "--snakefile", snakefile, "--workflow-profile", PROFILE,
      "--cores", "1", *options, "--configfile", configfile, *configs,
      "--", *targets,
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

    automatic.write_text(
      "params:\n  sccoda:\n    reference_cell_types: [automatic]\n"
    )
    with self.subTest(reference="automatic list"):
      self.check_plan(
        snakefile, ("automatic",), configs=(automatic,), **namespace,
      )

  def test_standalone_plan(self):
    self.make_fixture()
    self.check_reference_cases(STANDALONE)

  def test_config_rejects_mixed_automatic_and_named_references(self):
    reference = self.workdir / "mixed.yaml"
    reference.write_text(
      "params:\n  sccoda:\n    reference_cell_types: [automatic, type_a]\n"
    )
    for snakefile, target in (
      (STANDALONE, CHECKPOINT), (WORKED_IMPORT, "sccoda_" + CHECKPOINT),
    ):
      with self.subTest(snakefile=snakefile):
        result = self.snakemake(
          snakefile, target, options=("--dry-run",), configs=(reference,),
          succeeds=False,
        )
        diagnostic = result.stdout + result.stderr
        self.assertIn("`automatic` must stand alone", diagnostic)
        self.assertNotIn("MissingInputException", diagnostic)

  def test_standalone_results_summary(self):
    self.make_fixture()
    reference = self.workdir / "reference.yaml"
    reference.write_text(
      "params:\n  sccoda:\n    reference_cell_types: type_a\n"
    )
    self.snakemake(STANDALONE, configs=(reference,))

    results = self.workdir / "results/per_contrast/response"
    logs = self.workdir / "logs/per_contrast/response"
    notebooks = [logs / "results_summary.ipynb"]
    for fdr in ("0.05", "0.1"):
      fdr_dir = Path("per_est_fdr") / fdr
      consensus = (
        results / fdr_dir /
        "synthetic.sccoda_results.credible_effects.consensus_vote.tsv"
      )
      with consensus.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
      self.assertCountEqual(
        [row["cell_type"] for row in rows], ["type_a", "type_b", "type_c"],
      )
      notebooks.append(logs / fdr_dir / "consensus_vote.ipynb")

    for notebook in notebooks:
      with self.subTest(notebook=notebook.relative_to(logs)):
        self.notebook_outputs(notebook)

  def test_standalone_automatic_reference(self):
    self.make_fixture()
    reference = self.workdir / "automatic.yaml"
    reference.write_text(
      "params:\n  sccoda:\n    reference_cell_types: [automatic]\n"
    )
    self.snakemake(STANDALONE, configs=(reference,))

    fit_dir = (self.workdir / CONTRAST_RESULTS
               / "per_reference_cell_type/automatic")
    fit = ad.read_h5ad(fit_dir / "synthetic.sccoda_results.h5ad")
    selected = fit.uns["scCODA_params"]["reference_cell_type"]
    self.assertIn(selected, fit.var_names)
    for fdr in ("0.05", "0.1"):
      with self.subTest(fdr=fdr):
        consensus_log = self.notebook_outputs(
          CONTRAST_LOGS / "per_est_fdr" / fdr / "consensus_vote.ipynb"
        )
        self.assertIn(f"Automatic reference cell type: {selected}",
                      self.notebook_text(consensus_log))
        votes = self.consensus_rows(fdr)
        self.assertCountEqual(votes, fit.var_names)
        effects = fit_dir / "per_est_fdr" / fdr / EFFECTS_TSV
        with effects.open(newline="") as stream:
          for effect in csv.DictReader(stream, delimiter="\t"):
            vote = votes[effect["cell_type"]]
            credible = effect["credible_effect"] == "true"
            self.assertEqual(int(vote["times_credible"]), int(credible))
            self.assertEqual(float(vote["fraction_credible"]), int(credible))
            self.assertEqual(vote["unambiguous_direction"],
                             "true" if credible else "")
            self.assertEqual(vote["enriched"], effect["enriched"])
            self.assertEqual(vote["credible_consensus"],
                             effect["credible_effect"])
            self.assertEqual(
              float(vote["mean_log2fc"]), float(effect["log2fc"]),
            )
    self.notebook_outputs(CONTRAST_LOGS / "results_summary.ipynb")

  def notebook_outputs(self, notebook):
    cells = json.loads((self.workdir / notebook).read_text())["cells"]
    code = [cell for cell in cells if cell["cell_type"] == "code"]
    self.assertTrue(code)
    outputs = []
    for cell in code:
      self.assertIsNotNone(cell["execution_count"])
      for output in cell["outputs"]:
        self.assertNotEqual(output["output_type"], "error", output)
        outputs.append(output)
    return outputs

  def notebook_text(self, outputs):
    return "\n".join(
      "".join(output.get("text", output.get("data", {}).get("text/plain", "")))
      for output in outputs
    )

  def stage_effects(self, tables, references=("type_a", "type_b"),
                    cell_types=("type_a", "type_b", "type_c"),
                    automatic_reference=None):
    """Provide deterministic per-reference effects to the default target."""
    self.make_fixture()
    if cell_types != ("type_a", "type_b", "type_c"):
      data = ad.read_h5ad(self.workdir / INPUT)
      labels = data.obs["cell_type"].cat.rename_categories(cell_types[:3])
      if len(cell_types) == 4:
        labels = labels.cat.add_categories([cell_types[3]])
        labels.iloc[0] = cell_types[3]
      data.obs["cell_type"] = labels
      data.write_h5ad(self.workdir / INPUT)
    reference = self.workdir / "references.yaml"
    reference.write_text(
      "params:\n  sccoda:\n"
      f"    reference_cell_types: [{', '.join(references)}]\n"
    )
    self.snakemake(STANDALONE, CHECKPOINT, configs=(reference,))
    if automatic_reference is not None:
      fit_dir = (self.workdir / CONTRAST_RESULTS
                 / "per_reference_cell_type/automatic")
      fit_dir.mkdir(parents=True, exist_ok=True)
      ad.AnnData(uns={
        "scCODA_params": {"reference_cell_type": automatic_reference},
      }).write_h5ad(fit_dir / "synthetic.sccoda_results.h5ad")
    self.write_effects(tables, references, cell_types)
    return reference

  def write_effects(self, tables, references, cell_types):
    for fdr, fits in tables.items():
      for label in references:
        votes = fits.get(label, {})
        path = (self.workdir / CONTRAST_RESULTS / "per_reference_cell_type"
                / label / "per_est_fdr" / fdr / EFFECTS_TSV)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as stream:
          writer = csv.writer(stream, delimiter="\t")
          writer.writerow(
            ["cell_type", "credible_effect", "enriched", "log2fc"],
          )
          for cell_type in cell_types:
            direction, fold_change = votes.get(cell_type, ("", 0))
            writer.writerow(
              [cell_type, str(bool(direction)).lower(), direction, fold_change]
            )

  def consensus_rows(self, fdr):
    table = (
      self.workdir / CONTRAST_RESULTS / "per_est_fdr" / fdr / CONSENSUS_TSV
    )
    with table.open(newline="") as stream:
      return {row.pop("cell_type"): row
              for row in csv.DictReader(stream, delimiter="\t")}

  def test_reference_eligibility_changes_the_vote_and_reruns_consensus(self):
    tables = {"0.05": {"type_a": {"type_b": ("response", 2),
                                 "type_c": ("response", 3)}},
              "0.1": {"type_a": {"type_a": ("", -1)},
                      "type_b": {"type_a": ("control", -3)}}}
    reference = self.stage_effects(tables)
    self.snakemake(STANDALONE, configs=(reference,))
    self.assertEqual(self.consensus_rows("0.05")["type_c"], {
      "times_credible": "1", "fraction_credible": "1.0",
      "unambiguous_direction": "true", "enriched": "response",
      "mean_log2fc": "3.0", "credible_consensus": "true",
    })

    effects = list((self.workdir / CONTRAST_RESULTS).rglob(EFFECTS_TSV))
    timestamps = {path: path.stat().st_mtime_ns for path in effects}
    threshold = self.workdir / "threshold.yaml"
    threshold.write_text(
      "params:\n  consensus_vote:\n    credibility_count_max: 1\n",
    )
    configs = (reference, threshold)
    result = self.snakemake(
      STANDALONE, options=("--dry-run",), configs=configs,
    )
    jobs = planned_jobs(result.stdout + result.stderr)
    self.assertEqual(
      Counter(rule for rule, _, _ in jobs),
      {CONSENSUS_RULE: 2, SUMMARY_RULE: 1, "all": 1},
    )
    self.snakemake(STANDALONE, configs=configs)
    self.assertEqual(
      {path: path.stat().st_mtime_ns for path in effects}, timestamps,
    )
    self.assertEqual(self.consensus_rows("0.05")["type_c"], {
      "times_credible": "1", "fraction_credible": "0.5",
      "unambiguous_direction": "true", "enriched": "response",
      "mean_log2fc": "1.5", "credible_consensus": "false",
    })
    self.assertEqual(self.consensus_rows("0.1")["type_a"], {
      "times_credible": "1", "fraction_credible": "0.5",
      "unambiguous_direction": "true", "enriched": "control",
      "mean_log2fc": "-2.0", "credible_consensus": "false",
    })

  def test_summary_preserves_available_fdrs_and_reports_unavailable_fdrs(self):
    references = ("type_a", "type_b")
    cell_types = (*references, "type_c")
    available = {"type_a": {"type_c": ("response", 2)},
                 "type_b": {"type_c": ("response", 4)}}
    reciprocal = {"type_a": {"type_b": ("response", 3),
                             "type_c": ("response", 2)},
                  "type_b": {"type_a": ("control", -3)}}
    reference = self.stage_effects({"0.05": available, "0.1": reciprocal})
    read_options = self.workdir / "tsv-read.yaml"
    read_options.write_text(
      "params:\n  file_formats:\n    pkl: {}\n    tsv:\n      read:\n"
      "        schema_overrides: {}\n",
    )
    configs = (reference, read_options)
    self.snakemake(STANDALONE, configs=configs)
    self.assertEqual(self.consensus_rows("0.05")["type_c"], {
      "times_credible": "2", "fraction_credible": "1.0",
      "unambiguous_direction": "true", "enriched": "response",
      "mean_log2fc": "3.0", "credible_consensus": "true",
    })
    unavailable = {
      cell_type: {"times_credible": "0", "fraction_credible": "",
                  "unambiguous_direction": "", "enriched": "",
                  "mean_log2fc": "", "credible_consensus": "false"}
      for cell_type in cell_types
    }
    self.assertEqual(self.consensus_rows("0.1"), unavailable)
    consensus_log = self.notebook_outputs(
      CONTRAST_LOGS / "per_est_fdr/0.1/consensus_vote.ipynb"
    )
    self.assertIn("Consensus unavailable at FDR 0.1",
                  self.notebook_text(consensus_log))
    summary = CONTRAST_LOGS / "results_summary.ipynb"
    outputs = self.notebook_outputs(summary)
    report = self.notebook_text(outputs)
    self.assertIn("Consensus unavailable at FDR 0.1", report)
    self.assertRegex(report, r"│ type_c\s+┆\s+3\.0\s+┆\s+0\.05\s+│")
    self.assertTrue(any("image/png" in out.get("data", {}) for out in outputs))

    self.write_effects({"0.05": reciprocal}, references, cell_types)
    self.snakemake(STANDALONE, configs=configs)
    self.assertEqual(self.consensus_rows("0.05"), unavailable)
    self.assertEqual(self.consensus_rows("0.1"), unavailable)
    outputs = self.notebook_outputs(summary)
    report = self.notebook_text(outputs)
    for fdr in ("0.05", "0.1"):
      self.assertIn(f"Consensus unavailable at FDR {fdr}", report)
    self.assertIn("No fold-change plot is available", report)
    plots = [out for out in outputs if "image/png" in out.get("data", {})]
    self.assertEqual(plots, [])

  def test_mixed_directions_and_all_negative_votes(self):
    reference = self.stage_effects({
      "0.05": {"type_a": {"type_c": ("response", 3)},
               "type_b": {"type_c": ("control", -1)}},
      "0.1": {"type_a": {"type_c": ("", 1)},
              "type_b": {"type_c": ("", 3)}},
    })
    self.snakemake(STANDALONE, configs=(reference,))
    self.assertEqual(self.consensus_rows("0.05")["type_c"], {
      "times_credible": "2", "fraction_credible": "1.0",
      "unambiguous_direction": "false", "enriched": "",
      "mean_log2fc": "1.0", "credible_consensus": "false",
    })
    all_negative = self.consensus_rows("0.1")
    self.assertCountEqual(all_negative, ["type_a", "type_b", "type_c"])
    averages = {"type_a": "0.0", "type_b": "0.0", "type_c": "2.0"}
    for cell_type, mean in averages.items():
      self.assertEqual(all_negative[cell_type], {
        "times_credible": "0", "fraction_credible": "0.0",
        "unambiguous_direction": "", "enriched": "",
        "mean_log2fc": mean, "credible_consensus": "false",
      })

  def test_reference_screen_is_applied_once_and_mixed_majority_fails(self):
    references = ("type_a", "type_b", "type_c")
    reference = self.stage_effects({
      "0.05": {"type_a": {"type_b": ("response", 2),
                         "type_x": ("response", 3)},
               "type_b": {"type_a": ("control", -1)}},
      "0.1": {"type_a": {"type_x": ("response", 2)},
              "type_b": {"type_x": ("response", 4)},
              "type_c": {"type_x": ("control", -3)}},
    }, references=references, cell_types=(*references, "type_x"))
    self.snakemake(STANDALONE, configs=(reference,))
    self.assertEqual(self.consensus_rows("0.05")["type_x"], {
      "times_credible": "0", "fraction_credible": "0.0",
      "unambiguous_direction": "", "enriched": "",
      "mean_log2fc": "0.0", "credible_consensus": "false",
    })
    self.assertEqual(self.consensus_rows("0.1")["type_x"], {
      "times_credible": "3", "fraction_credible": "1.0",
      "unambiguous_direction": "false", "enriched": "",
      "mean_log2fc": "1.0", "credible_consensus": "false",
    })

  def test_effects_stay_paired_with_the_fit_that_produced_them(self):
    reference = self.stage_effects({
      "0.05": {"T": {"T-cell": ("response", 2), "X": ("response", 3)},
               "T-cell": {"X": ("control", -1)}},
      "0.1": {},
    }, references=("T-cell", "T"), cell_types=("T", "T-cell", "X"))
    self.snakemake(STANDALONE, configs=(reference,))
    self.assertEqual(self.consensus_rows("0.05")["X"], {
      "times_credible": "1", "fraction_credible": "1.0",
      "unambiguous_direction": "true", "enriched": "response",
      "mean_log2fc": "3.0", "credible_consensus": "true",
    })

  def test_named_and_automatic_reference_cast_the_same_positive_vote(self):
    scratch = self.workdir
    references = (("type_a", None), ("automatic", "type_a"))
    for label, automatic_reference in references:
      with self.subTest(reference=label):
        self.workdir = scratch / label
        self.workdir.mkdir()
        tables = {fdr: {label: {"type_c": ("response", 2)}}
                  for fdr in ("0.05", "0.1")}
        reference = self.stage_effects(
          tables, references=(label,), automatic_reference=automatic_reference,
        )
        self.snakemake(STANDALONE, configs=(reference,))
        self.assertEqual(self.consensus_rows("0.05")["type_c"], {
          "times_credible": "1", "fraction_credible": "1.0",
          "unambiguous_direction": "true", "enriched": "response",
          "mean_log2fc": "2.0", "credible_consensus": "true",
        })

  def test_standalone_seurat_plan(self):
    source = self.workdir / SEURAT_INPUT
    source.parent.mkdir()
    source.touch()
    result = self.snakemake(
      STANDALONE, COMPOSITION_TARGET, options=("--dry-run", "--nocolor"),
      configfile=SEURAT_CONFIG,
    )
    jobs = {rule: (inputs, outputs) for rule, inputs, outputs
            in planned_jobs(result.stdout + result.stderr)}
    h5ad = str(CONVERTED_H5AD)
    self.assertEqual(jobs[CONVERTER], ({str(SEURAT_INPUT)}, {h5ad}))
    self.assertIn(h5ad, jobs[CHECKPOINT][0])
    self.assertIn(h5ad, jobs[COMPOSITION_RULE][0])
    self.assertFalse((self.workdir / CONVERTED_H5AD).exists())

  def test_seurat_converts_before_composition(self):
    cells = self.make_seurat_fixture()
    override = self.workdir / "assay-and-layer.yaml"
    override.write_text(
      "input:\n  seurat_assay: ALT\n  count_data_layer: selected\n"
    )
    for snakefile, target, prefix, configs, scale in (
      (STANDALONE, COMPOSITION_TARGET, "", (), 1),
      (WORKED_IMPORT, "composition", "sccoda", (override,), 2),
    ):
      with self.subTest(snakefile=snakefile):
        h5ad = self.workdir / prefix / CONVERTED_H5AD
        self.assertFalse(h5ad.exists())
        self.snakemake(
          snakefile, target, options=("--show-failed-logs",), configs=configs,
          configfile=SEURAT_CONFIG,
        )

        data = ad.read_h5ad(h5ad)
        self.assertCountEqual(data.obs_names, cells.index)
        self.assertEqual(list(data.var_names), ["feature-a", "feature-b"])
        self.assertTrue(issparse(data.X))
        data = data[cells.index]
        np.testing.assert_array_equal(
          data.X.toarray(),
          scale * cells[["feature-a", "feature-b"]].to_numpy(),
        )
        columns = ["sample_id", "cell_type", "condition", "collection_day"]
        self.assertCountEqual(data.obs.columns, columns)
        for column in columns:
          self.assertEqual(list(data.obs[column]), list(cells[column]))
        self.assertEqual(data.obs["cell_type"].dtype.name, "category")
        self.assertTrue(data.obs["condition"].cat.ordered)
        self.assertEqual(list(data.obs["condition"].cat.categories), [
          "holdout", "control", "response_early", "response_late",
        ])
        self.assertTrue(is_numeric_dtype(data.obs["collection_day"]))
        self.check_composition(
          prefix=prefix, match_by_name=True,
          collection_days=(1.25, 1.25, 2.25, 2.25),
        )

  def test_seurat_conversion_diagnostics(self):
    self.make_seurat_fixture()
    overrides = self.workdir / "invalid.yaml"
    log = self.workdir / "logs/rds_to_h5ad_conversion/synthetic.err"
    for config, expected in (
      ("identifiers:\n  cell_type: missing_cell_type\n",
       ("Missing required Seurat annotation columns", "missing_cell_type")),
      ("input:\n  count_data_layer: partial\n",
       ("must cover all Seurat cells (1 missing, 0 unexpected barcodes)",)),
      ("identifiers:\n  cell_type: _index\n",
       ("`_index`", "reserved")),
    ):
      with self.subTest(expected=expected):
        overrides.write_text(config)
        self.snakemake(
          STANDALONE, CONVERTER, configfile=SEURAT_CONFIG,
          configs=(overrides,), succeeds=False,
        )
        diagnostic = log.read_text()
        for message in expected:
          self.assertIn(message, diagnostic)
        self.assertFalse((self.workdir / CONVERTED_H5AD).exists())
        log.unlink()

  def test_seurat_converts_one_feature(self):
    cells = self.make_seurat_fixture()
    override = self.workdir / "single-layer.yaml"
    override.write_text(
      "input:\n  seurat_assay: ALT\n  count_data_layer: single\n"
    )
    self.snakemake(
      STANDALONE, "rds_to_h5ad_conversion_all", configfile=SEURAT_CONFIG,
      configs=(override,), options=("--show-failed-logs",),
    )
    data = ad.read_h5ad(self.workdir / CONVERTED_H5AD)
    self.assertEqual(list(data.var_names), ["feature-a"])
    self.assertTrue(issparse(data.X))
    np.testing.assert_array_equal(
      data[cells.index].X.toarray()[:, 0], 2 * cells["feature-a"].to_numpy(),
    )

  def test_seurat_converts_one_cell(self):
    cells = self.make_seurat_fixture(single_cell=True)
    override = self.workdir / "singleton-covariates.yaml"
    override.write_text(
      "contrasts:\n  response:\n    confounders: [collection_day, included, "
      "missing_character, missing_integer]\n"
    )
    self.snakemake(
      STANDALONE, CONVERTER, options=("--show-failed-logs",),
      configfile=SEURAT_CONFIG, configs=(override,),
    )
    data = ad.read_h5ad(self.workdir / CONVERTED_H5AD)
    self.assertEqual(list(data.obs_names), list(cells.index))
    for column in ("sample_id", "condition", "cell_type", "collection_day"):
      self.assertEqual(list(data.obs[column]), list(cells[column]))
    self.assertEqual(data.obs["included"].dtype.kind, "b")
    self.assertEqual(list(data.obs["included"]), [True])
    self.assertTrue(data.obs["missing_character"].isna().all())
    self.assertTrue(data.obs["missing_integer"].isna().all())
    self.assertEqual(data.obs["missing_integer"].dtype.kind, "i")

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

  def check_composition(self, prefix="sccoda", collection_days=(1, 1, 2, 2),
                        match_by_name=False):
    composition = ad.read_h5ad(self.workdir / prefix / COMPOSITION_H5AD)

    samples = ["sample_a", "sample_b", "sample_c", "sample_d"]
    cell_types = ["type_a", "type_b", "type_c"]
    if match_by_name:
      self.assertCountEqual(composition.obs_names, samples)
      self.assertCountEqual(composition.var_names, cell_types)
      composition = composition[samples, cell_types]
    self.assertEqual(list(composition.obs_names), samples)
    self.assertEqual(list(composition.obs["sample_id"]), samples)
    self.assertEqual(list(composition.var_names), cell_types)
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
    self.assertEqual(tuple(composition.obs["collection_day"]), collection_days)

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
