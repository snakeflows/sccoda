<!--
SPDX-FileCopyrightText: © 2026 Marcel Schilling <mschilling@idibell.cat>
SPDX-License-Identifier: FSFAP
-->


[#]: # (#######)
[#]: # ( About )
[#]: # (#######)

[#]: # (File:     .test/README.md)
[#]: # (Author:   Marcel Schilling <mschilling@idibell.cat>)
[#]: # (Created:  2026-12-11)
[#]: # (Modified: 2026-12-13)
[#]: # (License:  GNU All-Permissive License)
[#]: # (Purpose:  Document the synthetic input checks.)


[#]: # (#########)
[#]: # ( License )
[#]: # (#########)

[#]: # (Maintainer test guide for the scCODA Snakemake workflow.)
[#]: # (Copyright \(C\) 2026  Marcel Schilling)
[#]: #
[#]: # (Copying and distribution of this file, with or without modification,)
[#]: # (are permitted in any medium without royalty provided the copyright)
[#]: # (notice and this notice are preserved.)
[#]: # (This file is offered as-is, without any warranty.)


[#]: # (########)
[#]: # ( README )
[#]: # (########)

# Synthetic input checks

The checks run the standalone and imported workflows with an existing H5AD
and exercise an import that produces the H5AD in the same invocation.
They assert cold and expanded job plans, compare imported composition
counts and sample metadata, and check annotation diagnostics.
One producer import also fits a model, reopens its H5AD, and checks the
per-reference credible-effects table.
The standalone default target checks consensus TSVs and the executed
notebooks for named and automatic single-reference fits at two FDRs.
Deterministic per-reference TSVs exercise the same target for eligibility,
vote direction, and reports with a mix of available and unavailable FDRs
or with every FDR unavailable.
The suite also checks that changing only the credibility count limit
reuses the existing per-reference TSVs and that configuration validation
rejects a list mixing automatic and named references.

The Seurat checks round-trip a synthetic RDS through the standalone and
selective-import composition targets.
They compare all converted cells by barcode, including sparse counts,
feature IDs, ordered categories, and numeric covariates.
The checks cover the one-feature and one-cell exports and diagnostics
for a missing annotation or an incomplete layer.

## Run the suite

With Snakemake and Conda available, run these commands from the workflow checkout.
The suite was verified with Snakemake 9.27.2.

```sh
conda env create --name sccoda-fixture --file workflow/envs/global.yaml
fixture_python="$(conda run --name sccoda-fixture python -c 'import sys; print(sys.executable)')"
repo="$(pwd)"
work="$(mktemp -d)"
export SNAKEMAKE_CONDA_PREFIX="$work/job-envs"
"$fixture_python" "$repo/.test/check_baseline.py" -v
```

The suite generates its inputs and outputs in temporary working directories.
Use a fresh Conda prefix to solve the declared job environments.

## Run the targets manually

The Workflow Catalog uses `.test/` and the workflow template puts test
configuration in `.test/config/config.yaml`.
Copy the test config to the temporary working directory to keep the
fixture and job outputs out of the checkout.
[Workflow Catalog][catalog] · [Workflow template][template]

```sh
mkdir -p "$work/config"
cp "$repo/.test/config/config.yaml" "$work/config/config.yaml"
cd "$work"
"$fixture_python" "$repo/.test/make_fixture.py" resources/synthetic.h5ad

snakemake --snakefile "$repo/workflow/Snakefile" \
  --workflow-profile "$repo/workflow/profiles/default" --cores 1 \
  resolve_observations
snakemake --snakefile "$repo/workflow/Snakefile" \
  --workflow-profile "$repo/workflow/profiles/default" --cores 1 --dry-run \
  summarize_cell_composition_all credible_effects_determination_all
```

Use a separate empty directory for the producer import.
The test-only `produce_fixture` setting adds an ordinary rule that writes
the configured H5AD.

```sh
mkdir "$work/producer"
cd "$work/producer"
printf 'produce_fixture: true\n' > producer.yaml

snakemake --snakefile "$repo/.test/Snakefile" \
  --workflow-profile "$repo/workflow/profiles/default" --cores 1 --dry-run \
  --configfile "$work/config/config.yaml" producer.yaml -- \
  composition sccoda_credible_effects_determination_all

snakemake --snakefile "$repo/.test/Snakefile" \
  --workflow-profile "$repo/workflow/profiles/default" --cores 1 \
  --configfile "$work/config/config.yaml" producer.yaml -- composition
```

Repeat the first producer command after the composition run to inspect the
expanded model and effects plan.

The fixture has five samples and three cell types.
The `response` contrast includes `control`, `response_early`, and `response_late`.
The two response labels match the regex.
The `holdout` sample stays outside the contrast.

The expanded default plan has three fits and six credible-effects jobs for
FDRs 0.05 and 0.1.
The `automatic` case in the suite has one fit and two credible-effects jobs.

The [import Snakefile](Snakefile) passes the test config to the scCODA workflow.
It imports the checkpoint, composition, fit, and credible-effects rules
and their aggregate targets.
The producer, checkpoint, and composition rule all use the same absolute
H5AD path.
Imported results and logs use the `sccoda/` prefix.

The `composition` target follows the aliased rule's named
`cell_composition_h5ad` output.
Read the output at
`sccoda/results/per_contrast/response/synthetic.cell_composition.h5ad` and
the executed notebook at
`sccoda/logs/per_contrast/response/summarize_cell_composition.ipynb`.

[catalog]: https://snakemake.github.io/snakemake-workflow-catalog/docs/catalog.html#workflow-pages
[template]: https://github.com/snakemake-workflows/snakemake-workflow-template/tree/main/.test/config
