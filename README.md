<!--
SPDX-FileCopyrightText: © 2025-2026 Marcel Schilling <mschilling@idibell.cat>
SPDX-License-Identifier: FSFAP
-->


[#]: # (#######)
[#]: # ( About )
[#]: # (#######)

[#]: # (File:     README.md)
[#]: # (Author:   Marcel Schilling <mschilling@idibell.cat>)
[#]: # (Created:  2025-03-14)
[#]: # (Modified: 2026-12-13)
[#]: # (License:  GNU All-Permissive License)
[#]: # (Purpose:  Document the scCODA Snakemake workflow.)


[#]: # (#########)
[#]: # ( License )
[#]: # (#########)

[#]: # (README Markdown file for scCODA Snakemake workflow.)
[#]: # (Copyright \(C\) 2025-2026  Marcel Schilling)
[#]: #
[#]: # (Copying and distribution of this file, with or without modification,)
[#]: # (are permitted in any medium without royalty provided the copyright)
[#]: # (notice and this notice are preserved.  This file is offered as-is,)
[#]: # (without any warranty.)


[#]: # (########)
[#]: # ( README )
[#]: # (########)

# scCODA Snakemake workflow

A [Snakemake][snakemake] [workflow][snakemake-workflow-catalog] to run
[scCODA][sccoda].

**Note: This workflow is currently under development**.


---
## Table of contents

* [License](#license)
* [Usage](#usage)
* [Installation](#installation)
* [Run a composition summary](#run-a-composition-summary)
* [Citation](#citation)
---


## License

Copyright © 2025-2026  [Marcel Schilling](mailto:mschilling@idibell.cat)

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU Affero General Public License as published by the Free
Software Foundation, either version 3 of the License, or (at your option) any
later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE.
See the GNU Affero General Public License for more details.

You should have received [a copy of the GNU Affero General Public
License](LICENSES/AGPL-3.0-or-later.txt) along with this program.
If not, see <https://www.gnu.org/licenses/>.


## Usage

The usage of this workflow should eventually be described in the [Snakemake
Workflow Catalog][workflow-usage-in-snakemake-workflow-catalog].

**Note: The above link won't work until initial publication of the workflow and
its subsequent inclusion in the [Snakemake Workflow
Catalog][snakemake-workflow-catalog].**

In short:

1. Adjust [the `config.yaml` file in the `config` directory](config/config.yaml)
   to your needs as described in [the workflow's configuration
`README`](config/README.md).
2. Run `snakemake` from the workflow's root directory.

Note that depending on the specific environment, `snakemake` might require
additional parameters (like [`--cores`][snakemake-cores] for running on locally
on the same machine or [`--profile`][snakemake-profile] to submit jobs to
cluster nodes via a scheduler or run in the cloud.
Please refer to [the Snakemake documentation][snakemake-cli] for details.

If you want to use this workflow as a [module][snakemake-modules] in your own
Snakemake workflow, see [the corresponding documentation][snakemake-modules] for
instructions.


## Installation

This workflow is based on [Snakemake][snakemake] and obtains all of its other
dependencies via [Conda][conda] (which also provides [Snakemake][snakemake]
itself).
It was developed/tested on 64-bit GNU/Linux and provides package pinnings for
improved reproducibility for that platform only.

For detailed documentation regarding the use of Snakemake workflows, see [the
Snakemake Workflow Catalog documentation][snakemake-workflow-catalog-usage] and
specifically [the deployment section for this
workflow][snakemake-workflow-catalog-deploy].

In short:

1. [Install][conda-install] [Conda][conda]:

   ```sh
   bash <(curl 'https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh')
   ```

2. [Install][snakemake-install] [Snakemake][snakemake]:

   ```sh
   conda create -c conda-forge -c bioconda -n snakemake snakemake
   conda activate snakemake
   ```

3. Create a local copy of [the workflow][workflow-repo]:

   ```sh
   git clone 'https://codeberg.org/mschilli/snakeflow.sccoda.git'
   cd snakeflow.sccoda
   ```

   , or deploy [the workflow][workflow-repo] as [a module][snakemake-modules]
   via [Snakedeploy][snakedeploy]:


   ```sh
   mkdir snakeflow.sccoda
   cd snakeflow.sccoda
   snakedeploy deploy-workflow 'https://codeberg.org/mschilli/snakeflow.sccoda.git'
   ```

## Run a composition summary

Start with an annotated H5AD or Seurat RDS containing the sample,
cell-type, contrast, and covariate columns named in your
[configuration](config/README.md#input-data-configuration).
For an H5AD, set `input.annotated_scrnaseq_data_h5ad` to its path.
For a Seurat RDS, use `input.annotated_scrnaseq_data_rds` and set
`input.seurat_assay` or `input.count_data_layer` if needed.
The defaults are `RNA` and `counts`.

The `rds_to_h5ad_conversion` rule writes
`resources/annotated_scrnaseq/<rds-stem>.h5ad` before the
`resolve_observations` checkpoint validates the H5AD annotations.
The composition target schedules these jobs in the same run.
To request just the converted H5AD, use `rds_to_h5ad_conversion_all`.
Conversion logs are in `logs/rds_to_h5ad_conversion/` with the RDS stem
and `.out` or `.err` extensions.

```sh
snakemake --cores 1 --dry-run summarize_cell_composition_all
CONDA_PINNED_PACKAGES='polars<2' snakemake --cores 1 \
  --conda-prefix .snakemake/conda-polars1 summarize_cell_composition_all
```

The composition notebook uses a categorical API from Polars 1.
The command uses a dedicated Conda prefix for that dependency.
Find the sample-by-cell-type count matrix and its sample metadata in
`results/per_contrast/<contrast>/<input-stem>.cell_composition.h5ad`.
Use `credible_effects_determination_all` to request per-reference,
per-FDR credible-effects tables after model fitting.


## Import with an upstream H5AD

Pass the producer's output path as `input.annotated_scrnaseq_data_h5ad`
in the imported workflow's config.
If you set a module prefix, pass the same absolute H5AD path to both
workflows so the prefix applies to the scCODA outputs while both sides
refer to the same input file.

For a selective rule import, include `resolve_observations` along with the
analysis rules and targets you use.
On Snakemake 8.0.0 and 9.5.1, also import the input rules of any selected
catch-all target, such as `summarize_cell_composition_all_contrasts` for
`summarize_cell_composition_all`.
The [synthetic import](.test/Snakefile) demonstrates an ordinary producer
and renamed rules with a path prefix.
The verified import configuration uses a single scCODA instance per
invocation.

The checkpoint resolves regex contrasts and the `all` selectors from the
input annotations.
A cold dry run shows the checkpoint, any upstream producer, and the
targets that are already known.
Reference-dependent model and effect paths appear once Snakemake has a
current checkpoint output.
Run `resolve_observations` (or its imported alias) first if you need to
inspect the expanded dry run without running the analysis notebooks.


## Import with a Seurat RDS

Pass `input.annotated_scrnaseq_data_rds` in the imported workflow config.
If you set a module prefix, use an absolute path for a Seurat RDS supplied
by the consuming workflow or shared with its rules.
The converted H5AD, logs, and results use the module prefix.

For a selective rule import, include `rds_to_h5ad_conversion`,
`resolve_observations`, and the analysis rules and targets you use.
Include `rds_to_h5ad_conversion_all` if you want to request that target
by name.
The [synthetic import](.test/Snakefile) demonstrates selective imports
with renamed rules and a path prefix.
The verified import configuration uses a single scCODA instance per
invocation.


## Troubleshooting

This workflow uses [Jupyter Notebooks][jupyter-notebook] to implement and
document the individual steps.
The [`workflow/notebooks`](workflow/notebooks) directory contains those
notebooks.
After running the workflow, the `logs` directory will contain the executed
notebooks for each instance any of those notebooks was run.
Tabular data contained in these notebooks is rendered as
[DataTables][data-tables] using [JavaScript][ecmascript] via the
[ITables][itables] [Python][python] wrapper to allow for intactive exploration
of the data.

When you open such a (log) notebook generated by this workflow, you might see a
message such as the following:

> This is the `init_notebook_mode` cell from ITables v2.3.0  
> (you should not see this message)

In this case you will notice, that instead of the table output you get just the
table's header followed by a message such as the following:

> Loading ITables v2.3.0 from the `init_notebook_mode` cell... (need
> [help][itables-troubleshooting]?)

In this case, you have to follow [the instructions linked in the error message
above regarding trusting the notebook][itables-troubleshooting-trust]:

1. Click on 'View' in Jupyter's menu bar.
2. Click on 'Activate Command Palette'.
3. Search for 'Trust Notebook'.
4. Execute the command by clicking on it.
5. Confirm the warning by clicking on 'Trust'.

Now all your tables should render fine in this particular (log) notebook.

Note: This is a security feature to prevent execution of malicious (JavaScript)
code from a notebook you have downloaded from the internet.
However, in this case you can inspect the workflow's Snakemake code to verify
that these log notebooks are indeed just the result of running the notebooks in
the [workflow/notebooks](workflow/notebooks) directory (which you can inspect
to rule out any malicious code as well) without any further modification.
Therefore, trusting the log notebooks is save, as long as you trust workflow
itself (otherwise you shouldn't run the workflow itself either).


## Maintainer checks

Run the [synthetic input checks](.test/README.md) to verify conversion,
composition, and the standalone and imported entry points.


## Citation

This workflow is unpublished so far.
If you use it for your research, please consider citing [the workflow's
repository][workflow-repo] in the meantime.



[#]: # (############)
[#]: # ( References )
[#]: # (############)

[snakemake]: https://snakemake.github.io "Snakemake home page"
[snakemake-workflow-catalog]: https://snakemake.github.io/snakemake-workflow-catalog/ "Snakemake Workflow Catalog"
[sccoda]: https://sccoda.readthedocs.io "scCODA home page"
[workflow-usage-in-snakemake-workflow-catalog]: https://snakemake.github.io/snakemake-workflow-catalog/docs/workflows/mschilli87%20snakeflow.sccoda "Workflow usage documentation in the Snakemake Workflow Catalog"
[snakemake-cores]: https://snakemake.readthedocs.io/en/stable/executing/cli.html#useful-command-line-arguments "Snakemake --cores parameter documentation"
[snakemake-profile]: https://snakemake.readthedocs.io/en/stable/executing/cli.html#profiles "Snakemake --profile parameter documentation"
[snakemake-cli]: https://snakemake.readthedocs.io/en/stable/executing/cli.html "Snakemake CLI documentation"
[snakemake-modules]: https://snakemake.readthedocs.io/en/stable/snakefiles/modularization.html#snakefiles-modules "Snakemake Modules documentation"
[snakemake-workflow-catalog-usage]: https://snakemake.github.io/snakemake-workflow-catalog/docs/catalog.html#using-workflows "Snakemake Workflow Catalog usage"
[snakemake-workflow-catalog-deploy]: https://snakemake.github.io/snakemake-workflow-catalog/docs/workflows/mschilli87%20snakeflow.sccoda#deployment "Deployment of the workflow from the Snakemake Workflow Catalog"
[conda-install]: https://docs.conda.io/docs/user-guide/install "Conda install guide"
[conda]: https://conda.io "Conda home page"
[snakemake-install]: https://snakemake.readthedocs.io/en/stable/getting_started/installation.html#full-installation "Snakemake install guide"
[snakedeploy]: https://snakedeploy.readthedocs.io/ "Snakedeploy home page"
[workflow-repo]: https://codeberg.org/mschilli/snakeflow.sccoda "Workflow repository"
[jupyter-notebook]: https://jupyter-notebook.readthedocs.io "Jupyter Notebook documentation"
[data-tables]: https://datatables.net "DataTables home page"
[ecmascript]: https://ecma-international.org/publications-and-standards/standards/ecma-262/ "ECMAScript home page"
[python]: https://www.python.org "Python home page"
[itables]: https://mwouts.github.io/itables "ITables home page"
[itables-troubleshooting]: https://mwouts.github.io/itables/troubleshooting.html "ITables troubleshooting documentation"
[itables-troubleshooting-trust]: https://mwouts.github.io/itables/troubleshooting.html#trust-your-notebook "Notbook trust section of ITables troubleshooting documentation"
