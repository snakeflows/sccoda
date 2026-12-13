<!--
SPDX-FileCopyrightText: © 2025-2026 Marcel Schilling <mschilling@idibell.cat>
SPDX-License-Identifier: FSFAP
-->


[#]: # (#######)
[#]: # ( About )
[#]: # (#######)

[#]: # (File:     config/README.md)
[#]: # (Author:   Marcel Schilling <mschilling@idibell.cat>)
[#]: # (Created:  2025-03-14)
[#]: # (Modified: 2026-12-13)
[#]: # (License:  GNU All-Permissive License)
[#]: # (Purpose:  Document how to configure the scCODA Snakemake workflow.)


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

# scCODA Snakemake workflow configuration

To configure the scCODA Snakemake workflow, simply modify [the
`config/config.yaml` file](config.yaml) according to the comments in that file.


---
## Table of contents

* [Input data configuration](#input-data-configuration)
* [Output directories](#output-directories)
* [Identifiers selection](#identifiers-selection)
* [Definition of contrasts](#definition-of-contrasts)
* [Optional parameters](#optional-parameters)
---


## Input data configuration

Choose one input in the `input` section of [`config.yaml`](config.yaml).

- Set `annotated_scrnaseq_data_h5ad` to an annotated [H5AD][h5ad] file
  containing an [AnnData][anndata] object.
- Set `annotated_scrnaseq_data_rds` to an annotated Seurat RDS.
  The optional `seurat_assay` and `count_data_layer` fields default
  to `RNA` and `counts`, respectively.

When updating from an earlier revision, rename
`input.annotated_scrnaseq_data` to `input.annotated_scrnaseq_data_h5ad`
in both standalone and imported config.

Conversion requires one layer with sparse `dgCMatrix` counts and unique,
nonempty cell barcodes and feature IDs.
The layer must contain every cell in the Seurat object and store finite,
nonnegative integer counts.
The workflow writes the full layer to `X` in cells-by-features order.
It retains feature IDs and exports the columns named by `identifiers`
and all configured contrast observations and confounders.
These columns must be in the Seurat cell metadata.
Use text or factors for sample, cell-type, and contrast labels.
For example, copy an active Seurat identity to a named metadata column
before saving the RDS if it supplies the cell-type labels.
The export preserves the annotation values and types, including
factors and numeric covariates, and aligns rows by cell barcode.
If you need to use a metadata column called `_index`, rename it in
Seurat and use the new name in the config.
H5AD uses `_index` to store the barcode index.
The analysis applies cell and sample selection after conversion.

To run the workflow on several datasets, either:

* provide an input H5ad file with all dataset analyzed jointly and define
  several 'contrasts' (see [below](#definition-of-contrasts)) for the
  corresponding subsets of cells, or
* run the workflow independently for each dataset (for example by providing
  alternative [`config.yaml`](config.yaml) files using Snakemake's
  [`--configfile`][snakemake-configfile] parameter or by wrapping this workflow
  as a [module][snakemake-modules] into a higher-level Snakefile that handles
  the different datasets along with their specific input/output paths etc.).

### Examples:

A valid input data configuration section could look like this:

```yaml
input:
  annotated_scrnaseq_data_h5ad: "input/annotated_scrnaseq_data.h5ad"
```

In the above example, the `input` directory would be expected to exist within
the root (*i.e.* top-level) directory of (your copy of) the workflow directory.

To use a file outside of the directory containing the workflow itself, absolute
paths can be used:

```yaml
input:
  annotated_scrnaseq_data_h5ad: "/data/project_x/scrna/clustered.h5ad"
```

For a Seurat RDS, replace the `input` section in `config/config.yaml`
with this setting.

```yaml
input:
  annotated_scrnaseq_data_rds: "input/annotated_scrnaseq_data.rds"
```

To keep both configurations, use a separate working directory with its
own `config/config.yaml` and pass this workflow's `workflow/Snakefile`
via `--snakefile`.
Snakemake merges `--configfile` overlays into the workflow config.
Adding the RDS path through an overlay on an H5AD config therefore
leaves both input keys and fails validation.


## Output directories

The optional top-level settings `output_dir` and `log_dir` default to
`results` and `logs`, respectively.
Set either in standalone config or in the config passed by an importing
workflow.

```yaml
output_dir: results/sccoda
log_dir: logs/sccoda
```

The result directory includes the observation checkpoint, composition
H5ADs, fits, credible-effects tables, and consensus tables.
The log directory includes the Seurat conversion logs and executed
notebooks.
The converted cell-level H5AD uses the existing
`resources/annotated_scrnaseq/` directory.


## Identifiers selection

The input H5ad file (see [above](#input-data-configuration)) must contain
'observations' (*i.e.* metadata columns) defining which cells to consider (and
how to group them) when running scCODA.

The (column) names of these observations will be referred to as 'identifiers'
throughout the workflow documentation must be specified in the section of the
same name in [the `config.yaml` file](config.yaml).


### Identifiers

The following identifiers must be specified and exists in (the `obs` element
of) the `AnnData` object provided by the input H5ad file (see
[above](#input-data-configuration)):


#### `sample`

Observation name based on which to assign the cells to samples.

Relevant quotes from the corresponding [pertpy][pertpy]
[documentation][pertpy-sccoda-dataset]:
<!--
SPDX-SnippetBegin
SPDX-License-Identifier: Apache-2.0
SPDX-SnippetCopyrightText: 2023 Johannes Ostner <johannes.ostner@online.de>
-->
> The term “samples” in scCODA refers to its statistical meaning.
> Each sample should contain all cells that were processed under the same
> conditions (e.g. same subject, treatment, disease status, …), which will be
> combined into one row of the aggregated data set.

> When creating the aggregated dataset, scCODA will check the uniqueness of
> each additional covariate.
> Only if all cells in each sample have the same covariate value, it is
> possible to assign a value to the whole sample.
<!--
SPDX-SnippetEnd
-->


#### `cell_type`

Observation name based on which to assign the cells to cell types (*i.e.*
groups/clusters for which to test if the distribution of cells into those
categories changes across condition).


### Example:

The identifier selection could look like this:

```yaml
identifiers:
  sample: "sample_and_replicate"
  cell_type: "cluster"
```


## Definition of contrasts

The purpose of scCODA is to compare cluster (*e.g.* cell types, see
[above](#cell_type)) distributions in scRNA-seq *across conditions*.
Thus, part of the required configuration of this workflow is the specification
of at least one so-called 'contrast'.

Each contrast will result in an (independent) run of scCODA splitting (and, if
applicable, subsetting \[see below\]) the cells into two groups to compare: The
'reference' group to compare to and the 'alternative' group to compare (or,
well, contrast) against the 'reference' group.
The assignment of each cell to either of these to groups (if any) is based on a
(contrast-specific) 'observation' that must exist in (the `obs` element of) the
`AnnData` object provided by the input H5ad file (see
[above](#input-data-configuration)).

To refer to a specific contrast (*e.g.* in reports, logs, plots, output file
names, etc.), it must be given a (unique!) name.
In addition, each contrast requires *at least* the following three properties
to be defined:

1. `observation`: name of the 'observation' to subset/split the cells by (see
   above),
2. `reference`:  value(s) of the given 'observation' that define(s) the
   'reference' group of cells (see above), and
3. `alternative`: value(s) of the given 'observation' that define(s) the
   'alternative' group of cells (see above).

To specify the value(s) of the `reference` and `alternative`, respectively,
exactly one of the following options must be chosen:

1. `value`: single value
2. `values`: list of values
3. `regex`: [regular expression][python-howto-regex]

Additionally, the resulting set of values (*i.e.* 'condition') can (optionally)
be named using a `name` field.
Otherwise, in the case of a single value (see above), that value will
implicitly be (re-)used as name and for the list and regular expression cases,
a generic name ('reference' or 'alternative', respectively) will be used for
the corresponding the value set.
Except when defining the value(s) by a regular expression, when not explicitly
specifying a `name`, the value(s) can be directly assigned to the corresponding
(`reference` or `alternative`) field (without explicitly using the
`value`/`values` property).
See [the examples below](#examples-1) for clarification.

Cells with any other value of the 'observation' specified by the contrast's
`observation` property (besides the ones defined as value(s) of the
corresponding `reference` or `alternative`) will be excluded from the scCODA
analysis *for this specific contrast*.
Therefore, it is possible to define different contrasts to operate on different
subsets of the same dataset (*i.e.* the one specified in the input H5ad file
\[see [above](#input-data-configuration)\]).

All `observation`s specified for any contrast must refer to existing columns in
(the `obs` element of) the `AnnData` object stored in [the input H5ad
file](#input-data-configuration).

Finally, for any given contrast, the `reference` and `alternative` value(s)
must:

1. each contain/match at least one value,
2. both contain only values actually observed for the corresponding
   `observation` in [the input H5ad file](#input-data-configuration) (or a
   regular expression),
3. both not contain/match any value(s) twice, and
4. not have any (matched) value(s) in common (a cell can only be part of
   *either* the 'reference' *or* the 'alternative' group of any given contrast,
   but not both).

In addition to those three mandatory properties described above, each contrast
*might* have an additional `confounders` property specifying (an) additional
'observation(s)' to include as confounding factor(s) in the scCODA model.
This can either be a single 'observation' or a list 'observations'.
All of the 'observations' defined as confounding factors must exist as columns
in (the `obs` element of) the `AnnData` object stored in [the input H5ad
file](#input-data-configuration).


### Examples:

A definition of contrasts could look like this:

```yaml
contrasts:
  treatmentA:
    observation: "cohort"
    reference:
      name: "ctrl"
      values:
        - "ctrl_rep1"
        - "ctrl_rep2"
        - "ctrl_rep3"
    alternative:
      name: "treatA"
      values:
        - "treatA_rep1"
        - "treatA_rep2"
        - "treatA_rep3"
  treatmentB:
    observation: "cohort"
    reference:
      name: "ctrl"
      regex: "^ctrl_rep"
    alternative:
      name: "treatB"
      regex: "^treatB_rep"
    confounders:
      - "batch"
      - "age"
```

Note that all of the following definitions are equivalent:

```yaml
# quoted single-element lists
contrasts:
  ko_vs_wt:
    observation: "genotype"
    reference:
      name: "WT"
      values:
        - "WT"
    alternative:
      name: "KO"
      values:
        - "KO"
    confounders:
      - "replicate"
```

```yaml
# unquoted single-element lists
contrasts:
  ko_vs_wt:
    observation: genotype
    reference:
      name: WT
      values:
        - WT
    alternative:
      name: KO
      values:
        - KO
    confounders:
      - replicate
```

```yaml
# single-element inline lists
contrasts:
  ko_vs_wt:
    observation: genotype
    reference:
      name: WT
      values: [ WT ]
    alternative:
      name: KO
      values: [ KO ]
    confounders: [ replicate ]
```

```yaml
# single-element inline lists without spaces
contrasts:
  ko_vs_wt:
    observation: genotype
    reference:
      name: WT
      values: [WT]
    alternative:
      name: KO
      values: [KO]
    confounders: [replicate]
```

```yaml
# single (unquoted) string value
# Note the switch from `values` to `value`!
contrasts:
  ko_vs_wt:
    observation: genotype
    reference:
      name: WT
      value: WT
    alternative:
      name: KO
      value: KO
    confounders: replicate
```

```yaml
# inline definition of properties
contrasts:
  ko_vs_wt:
    observation: genotype
    reference: { name: WT, value: WT }
    alternative: { name: KO,  value: KO }
    confounders: replicate
```

```yaml
# implicit names for single values
contrasts:
  ko_vs_wt:
    observation: genotype
    reference: { value: WT }
    alternative: { value: KO }
    confounders: replicate
```

```yaml
# implicit `value` keyword for single values with implicit names
contrasts:
  ko_vs_wt:
    observation: genotype
    reference: WT
    alternative: KO
    confounders: replicate
```

Note: While most of the equivalences illustrated above are directly derived from
the [YAML specification][yaml-spec], some are convenience additions
specific to this Snakemake workflow to simplify the syntax for the (common)
case of single-value reference/alternative contrasts while still allowing for
the more general (list- or regular-expression-based) syntax to support more
complex cases.


## Optional parameters

In addition to the required configuration values described above, the workflow
supports additional - **optional** - parameters in the `params` section that
allow overwriting the corresponding defaults.

See below for all supported optional parameters and their the respective
default values.


### scCODA parameters

The `params:sccoda` subsection allows to specify optional parameters that
how scCODA is run by the workflow.


#### Samples parameter

Samples to consider.
The order in which the samples are specified determines their sort order
throughout the output files/tables/plots.
Must be a list with at least two values as at least one of the samples will
have to be assigned to the reference and at least one to the alternative group
of the contrast to test (see [above](#definition-of-contrasts)).
Alternatively, the special value `all` considers all samples in the dataset (in
alphabetical order).


##### Default value

This is the default cell types parameter used by the workflow:

```yaml
params:
  sccoda:
    cell_types: "all"
```


#### Cell types parameter

Cell types to test for changes.
The order in which the cell types are specified determines their sort order
throughout the output files/tables/plots.
Must be a list with at least two values as at least one of the cell types has
to serve as reference (see [below](#reference-cell-type-s-parameter)).
Alternatively, the special value `all` considers all cell types in the dataset
(in alphabetical order).


##### Default value

This is the default cell types parameter used by the workflow:

```yaml
params:
  sccoda:
    cell_types: "all"
```


#### Reference cell type(s) parameter

The comparison of cell type abundances across conditions performed by scCODA
requires a reference cell type that is assumed not to change across conditions.
The `params:sccoda:reference_cell_types` parameter allows to optionally specify
that (or several such; see below) reference cell type(s) for the workflow.
See [the pertpy documentation][pertpy-sccoda-setup-and-inference] for an
explanation and links to additional information.

Multiple values can be specified as a list.
In that case, scCODA will be run using each of them one at a time and a
consensus vote will be applied.
See [the pertpy documentation][pertpy-sccoda-multiple-references] for more
information regarding this strategy.

Two special values select a reference strategy.

1. `automatic` lets scCODA pick a single reference cell type.
   Specify it as a scalar or as the only item in a list.
   The consensus log reports the selected cell type.
   [Pertpy reference selection][pertpy-sccoda-prepare]
2. `all`: Runs scCODA with every cell type to test (see
   [above](#cell-types-parameter)) as reference individually and applies the
   consensus vote strategy (see [the corresponding
   documentation][pertpy-sccoda-multiple-references] for details).

Therefore, having a cell type called 'automatic' or 'all' is not supported by
this workflow.


##### Default value

This is the default reference cell type(s) parameter used by the workflow:

```yaml
params:
  sccoda:
    reference_cell_types: "all"
```


#### Desired FDR parameter

Since scCODA is a [Bayesian][wiki-bayesian] method, it does not provide
p-values to assess significance of cell type composition changes across
conditions.
Instead, the [false discovery rate (FDR)][wiki-fdr] is estimated and used to
identify 'credible' (rather than 'significant') effects.
The `params:sccoda:est_fdr` parameter allows to optionally adjust the FDR
threshold for the workflow.
See [the pertpy documentation][pertpy-sccoda-adjusting-the-fdr] for an
explanation and recommendations.

This workflow supports providing a list of several desired FDR values.
In that case, credible effects are determined for each of the provided
desired FDR values separately.


##### Default value

This is the default desired FDR parameter used by the workflow:

```yaml
params:
  sccoda:
    est_fdr: 0.05
```


### Plot parameters

The `params:plot` subsection allows to specify optional parameters that modify
plots generated by the workflow.


#### Palettes parameters

The `params:plot:palettes` susbscetion allows to specify optional parameters
affecting color palettes used across plots of the workflow.


##### Cell type palette parameter

The `params:plot:palettes:cell_type` susbscetion allows to specify the color
palette used across plots of the workflow when coloring by cell type.

It can either have one entry for each cell type to test (see
[above](#cell-types-parameter)), mapping that cell type to a valid color
specification (*e.g.* a color name, or a hex code), or simply a single string
value specifying the name of a [Matplotlib][matplotlib] palette to use.
See [the corresponding documentation][matplotlib-qualitative-colormaps]
for available choices.


###### Default value

This is the default cell type palette parameter used by the workflow:

```yaml
params:
  plot:
    palettes:
      cell_type: "tab20"
```


##### Contrast palette parameter

The `params:plot:palettes:cell_type` susbscetion allows to specify the color
palette used across plots of the workflow when coloring by contrast.


###### Default value

This is the default contrast palette parameter used by the workflow:

```yaml
params:
  plot:
    palettes:
      contrast: "BuPu"
```


#### Cell composition plot parameters

The `params:plot:cell_composition` subsection allows to specify optional
parameters that modify cell composition plots generated by the workflow.


##### Cell composition stacked barplot parameters

The `params:plot:cell_composition:stacked_barplot` subsection allows to specify
optional parameters to pass to [pertpy][pertpy]'s
[`pertpy.tools.Sccoda.plot_stacked_barplot`][pertpy-sccoda-stacked-barplot]
function.
See [the corresponding documentation][pertpy-sccoda-stacked-barplot] for all
supported parameters and their documentation (including default values for
parameters not listed [below](#default-values)).


###### Default values

These are the default cell composition stacked barplot parameters used by the
workflow:

```yaml
params:
  plot:
    cell_composition:
      stacked_barplot:
        feature_name: "sample"
```

Additionally, the `palette` parameter defaults to the palette set in
[`params:plot:palettes:cell_type`](#cell-type-palette-parameter),


##### Cell composition boxplots parameters

The `params:plot:cell_composition:boxplots` subsection allows to specify
optional parameters to pass to [pertpy][pertpy]'s
[`pertpy.tools.Sccoda.plot_boxplots`][pertpy-sccoda-boxplots] function.
See [the corresponding documentation][pertpy-sccoda-boxplots] for all supported
parameters and their documentation (including default values for parameters
not listed [below](#default-values-1)).


###### Default values

These are the default cell composition boxplots parameters used by the workflow:

```yaml
params:
  plot:
    cell_composition:
      boxplots:
        y_scale: "log10"
        add_dots: True
```

Additionally, the `palette` parameter defaults to the palette set in
[`params:plot:palettes:contrast`](#contrast-palette-parameter),


### Consensus vote parameters

The `params:consensus_vote` subsection sets how the workflow combines
scCODA runs across reference cell types, separately for each contrast and
estimated FDR.
One named or automatically selected reference uses the same voting rules.

See [the corresponding section in pertpy's advanced scCODA
tutorial][pertpy-sccoda-multiple-references] for more information.


#### Credibility count threshold parameter

The workflow counts how many fits call each fitted reference cell type
credible before excluding any runs.
A reference run is eligible when the count for its reference cell type is
at most `params:consensus_vote:credibility_count_max`.
Setting the limit at or above the number of fitted references makes every
run eligible.


#### Default value

The default keeps reference runs whose reference cell type never shows a
credible effect at that FDR.

```yaml
params:
  consensus_vote:
    credibility_count_max: 0
```


#### Credibility fraction threshold parameter

The credible fraction divides the number of credible votes by the number
of eligible reference runs.
Each eligible run contributes one row per tested cell type, including its
own noncredible reference row.
`mean_log2fc` averages all those rows.

An effect is credible by consensus when its fraction strictly exceeds
`params:consensus_vote:credibility_fraction_exclusive_min` and every
credible vote gives the same direction.
If credible votes give both directions, the table reports the count and
fraction, sets `unambiguous_direction=false`, and leaves `enriched` blank.


#### Default value

The default requires a credible fraction greater than 0.5.

```yaml
params:
  consensus_vote:
    credibility_fraction_exclusive_min: 0.5
```


#### Unavailable consensus

When no reference run is eligible, the workflow reports consensus as
unavailable for that contrast and FDR.
The TSV retains each tested cell type with zero credible votes,
`credible_consensus=false`, and blank fraction, direction, enrichment, and
mean fold change.
When eligible runs give zero credible votes, the fraction is zero and
`mean_log2fc` reflects those runs.

The results summary identifies unavailable FDRs and reports the lowest
tested FDR with a positive consensus call for each cell type.
When every FDR is unavailable, the summary shows a message in place of
the fold-change plot.

The standalone `consensus_vote_all` target writes
`*.sccoda_results.credible_effects.consensus_vote.tsv` under
`<output_dir>/per_contrast/<contrast>/per_est_fdr/<fdr>/`.
The default target also runs the summary notebook at
`<log_dir>/per_contrast/<contrast>/results_summary.ipynb`.


### File format parameters

The `params:file_formats` subsection allows to specify optional parameters that
modify how the workflow handles specfic files.


#### H5ad parameters

The `params:file_formats:h5ad` subsection allows to specify optional parameters
that modify how the workflow handles [H5ad][h5ad] files.


##### H5ad reading parameters

The `params:file_formats:h5ad:read` subsection allows to specify optional
parameters to pass to [AnnData][anndata]'s
[`anndata.io.read_h5ad`][anndata-read-h5ad] function.
See [the corresponding documentation][anndata-read-h5ad] for all supported
parameters and their documentation (including default values for parameters not
listed [below](#default-values-2)).


###### Default values

These are the default H5ad reading parameters used by the workflow:

```yaml
params:
  file_formats:
    h5ad:
      read:
        backed: "r"
```


##### H5ad writing parameters

The `params:file_formats:h5ad:write` subsection allows to specify optional
parameters to pass to [AnnData][anndata]'s
[`anndata.AnnData.write_h5ad`][anndata-write-h5ad] function.
See [the corresponding documentation][anndata-write-h5ad] for all supported
parameters and their documentation (including default values for parameters not
listed [below](#default-values-3)).


###### Default values

These are the default H5ad writing parameters used by the workflow:

```yaml
params:
  file_formats:
    h5ad:
      write:
        compression: "gzip"
```


#### TSV parameters

The `params:file_formats:tsv` subsection allows to specify optional parameters
that modify how the workflow handles [TSV][tsv] files.


##### TSV reading parameters

The `params:file_formats:tsv:read` subsection allows to specify optional
parameters to pass to [Polars][polars]' [`polars.read_csv`][polars-read-csv]
function when used to read data from a TSV file.
See [the corresponding documentation][polars-read-csv] for all supported
parameters and their documentation (including default values for parameters not
listed [below](#default-values-4)).


###### Default values

These are the default TSV reading parameters used by the workflow:

```yaml
params:
  file_formats:
    tsv:
      read:
        separator: "\t"
        n_threads: 1
```


##### TSV writing parameters

The `params:file_formats:tsv:write` subsection allows to specify optional
parameters to pass to [Polars][polars]'
[`polars.DataFrame.write_csv`][polars-write-csv] function when used to write
data to a TSV file.
See [the corresponding documentation][polars-write-csv] for all supported
parameters and their documentation (including default values for parameters not
listed [below](#default-values-5)).


###### Default values

These are the default TSV writing parameters used by the workflow:

```yaml
params:
  file_formats:
    tsv:
      write:
        separator: "\t"
```

#### Pickle parameters

The `params:file_formats:pkl` subsection allows to specify optional parameters
that modify how the workflow handles [Pickle][pickle] files.


##### Pickle reading parameters

The `params:file_formats:pkl:read` subsection allows to specify optional
parameters to pass to the [`pickle.load`][pickle-laod] function to read
Python objects from a ([binary][binary-file]) Pickle file.
See [the corresponding documentation][pickle-load] for all supported
parameters and their documentation (including default values for parameters not
listed [below](#default-values-6)).


###### Default values

These are the default pickle reading parameters used by the workflow:

```yaml
params:
  file_formats:
    pkl:
      read:
        fix_imports: false
```


##### Pickle writing parameters

The `params:file_formats:pkl:write` subsection allows to specify optional
parameters to pass to the [`pickle.dump`][pickle-dump] function to write
Python objects to a ([binary][binary-file]) Pickle file.
See [the corresponding documentation][pickle-dump] for all supported
parameters and their documentation (including default values for parameters not
listed [below](#default-values-7)).


###### Default values

These are the default pickle writing parameters used by the workflow:

```yaml
params:
  file_formats:
    pkl:
      write:
        protocol: -1
        fix_imports: false
```


[#]: # (############)
[#]: # ( References )
[#]: # (############)

[h5ad]: https://anndata.readthedocs.io/en/stable/fileformat-prose.html "H5ad file specification"
[anndata]: https://anndata.readthedocs.io "AnnData home page"
[snakemake-configfile]: https://snakemake.readthedocs.io/en/stable/executing/cli.html#all-options "Snakemake CLI parameters documentation"
[snakemake-modules]: https://snakemake.readthedocs.io/en/stable/snakefiles/modularization.html#modules "Snakemake modules documentation"
[yaml-spec]: https://yaml.org/spec/ "YAML specification"
[pertpy]: https://pertpy.readthedocs.io "Pertpy home page"
[pertpy-sccoda-dataset]: https://pertpy.readthedocs.io/en/stable/tutorials/notebooks/sccoda.html#dataset "Dataset section of pertpy scCODA tutorial"
[python-howto-regex]: https://docs.python.org/3/howto/regex.html "Python regular expression HOWTO"
[pertpy-sccoda-setup-and-inference]: https://pertpy.readthedocs.io/en/stable/tutorials/notebooks/sccoda.html#model-setup-and-inference "Pertpy scCODA model setup and inference tutorial"
[pertpy-sccoda-multiple-references]: https://pertpy.readthedocs.io/en/stable/tutorials/notebooks/sccoda_extended.html#using-all-cell-types-as-reference-alternatively-to-reference-selection "Pertpy scCODA multplice references tutorial"
[pertpy-sccoda-prepare]: https://pertpy.readthedocs.io/en/stable/api/tools/pertpy.tools.Sccoda.html#pertpy.tools.Sccoda.prepare "Pertpy scCODA prepare function documentation"
[wiki-fdr]: https://en.wikipedia.org/wiki/false_discovery_rate "Wikipedia article on FDR"
[wiki-bayesian]: https://en.wikipedia.org/wiki/Bayesian_statistics "Wikipedia article on Bayesian statistics"
[pertpy-sccoda-adjusting-the-fdr]: https://pertpy.readthedocs.io/en/stable/tutorials/notebooks/sccoda.html#adjusting-the-false-discovery-rate "Pertpy scCODA FDR adjusting tutorial"
[pertpy-sccoda-stacked-barplot]: https://pertpy.readthedocs.io/en/stable/api/tools/pertpy.tools.Sccoda.html#pertpy.tools.Sccoda.plot_stacked_barplot "Pertpy cell composition stacked barplot function documentation"
[matplotlib-listedcolormap]: https://matplotlib.org/stable/api/_as_gen/matplotlib.colors.ListedColormap.html "Matplotlib documentation for colormaps generated from color list"
[matplotlib]: https://matplotlib.org "Matplotlib Documentation"
[matplotlib-qualitative-colormaps]: https://matplotlib.org/stable/users/explain/colors/colormaps.html#qualitative "Matplotlib qualitative colormaps documentation"
[pertpy-sccoda-boxplots]: https://pertpy.readthedocs.io/en/stable/api/tools/pertpy.tools.Sccoda.html#pertpy.tools.Sccoda.plot_boxplots "Pertpy cell composition boxplots function documentation"
[anndata-read-h5ad]: https://anndata.readthedocs.io/en/stable/generated/anndata.io.read_h5ad.html "AnnData H5ad reading documentation"
[anndata-write-h5ad]: https://anndata.readthedocs.io/en/stable/generated/anndata.AnnData.write_h5ad.html "AnnData H5ad writing documentation"
[tsv]: https://en.wikipedia.org/wiki/Tab-separated_values "Wikipedia article for the TSV format"
[polars]: https://pola.rs "Polars home page"
[polars-read-csv]: https://docs.pola.rs/api/python/stable/reference/api/polars.read_csv.html "Polars CSV reading documentation"
[polars-write-csv]: https://docs.pola.rs/api/python/stable/reference/api/polars.DataFrame.write_csv.html "Polars CSV writing documentation"
[pickle]: https://docs.python.org/3/library/pickle.html "Python documentation for the pickle module"
[binary-file]: https://en.wikipedia.org/wiki/Binary_files "Wikipedia article for binary files"
[pickle-load]: https://docs.python.org/3/library/pickle.html#pickle.load "Python documentation for pickle loading"
[pickle-dump]: https://docs.python.org/3/library/pickle.html#pickle.dump "Python documentation for pickle dumping"
