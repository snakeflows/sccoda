<!--
SPDX-FileCopyrightText: © 2025 Marcel Schilling <mschilling@ub.edu>
SPDX-License-Identifier: FSFAP
-->


[#]: # (#######)
[#]: # ( About )
[#]: # (#######)

[#]: # (File:     config/README.md)
[#]: # (Author:   Marcel Schilling <mschilling@ub.edu>)
[#]: # (Created:  2025-03-14)
[#]: # (Modified: 2025-03-24)
[#]: # (License:  GNU All-Permissive License)
[#]: # (Purpose:  Document how to configure the scCODA Snakemake workflow.)


[#]: # (#########)
[#]: # ( License )
[#]: # (#########)

[#]: # (README Markdown file for scCODA Snakemake workflow.)
[#]: # (Copyright \(C\) 2025  Marcel Schilling)
[#]: #
[#]: # (Copying and distribution of this file, with or without modification,)
[#]: # (are permitted in any medium without royalty provided the copyright)
[#]: # (notice and this notice are preserved.  This file is offered as-is,)
[#]: # (without any warranty.)


[#]: # (########)
[#]: # ( README )
[#]: # (########)

# scCODA Snakemake workflow configuration

To configure the scCODA Snakemake workflow, simply modify [the `config.yaml`
file](config.yaml) according to the comments in that file.


---
## Table of contents

* [Input data configuration](#input-data-configuration)
* [Definition of contrasts](#definitions-of-contrasts)
---


## Input data configuration

The `input` section of [the `config.yaml` file](config.yaml) specifies the
input data for scCODA.

The `annotated_scrnaseq_data` field is requiered and must point to a valid (and
readable) [H5ad](h5ad) file containing an [AnnData](anndata) object with the
(previously) annotated scRNA-seq data to run scCODA on.

Throughout the workflow documentation this file might also be referred to
simply as '*the input H5ad file*'.

To run the workflow on several datasets, either:

* provide an input H5ad file with all dataset analyzed jointly and define
  several 'contrasts' (see [below](#definition-of-contrasts)) for the
  corresponding sub-sets of cells, or
* run the workflow independently for each dataset (for example by providing
  alternative [`config.yaml`](config.yaml) files using Snakemake's
  [`--configfile`](snakemake-configfile) parameter or by wrapping this workflow
  as a [module](snakemake-modules) into a higher-level Snakefile that handles
  the different datasets along with their specific input/output paths etc.).

### Examples:

A valid input data configuration section could look like this:

```yaml
input:
  annotated_scrnaseq_data: "input/annotated_scrnaseq_data.h5ad"
```

In the above example, the `input` directory would be expected to exist within
the root (*i.e.* top-level) directory of (your copy of) the workflow directory.

To use a file outside of the directory containing the workflow itself, absolute
paths can be used:

```yaml
input:
  annotated_scrnaseq_data: "/data/project_x/scrna/clustered.h5ad"
```


## Definition of contrasts

The purpose of scCODA is to compare cluster (*e.g.* cell type) distributions in
scRNA-seq *across conditions*.
Thus, part of the required configuration of this workflow is the specification
of at least one so-called 'contrast'.

Each contrast will result in an (independent) run of scCODA splitting (and, if
applicable, subsetting \[see below\]) the cells into two groups to compare: The
'reference' group to compare to and the 'contrast' group to compare (or, well,
contrast) against the 'reference' group.
The assignment of each cell to either of these to groups (if any) is based on a
(contrast-specific) 'observation' that must exist in (the `obs` element of) the
`AnnData` object provided by the input H5ad file (see
[above](#input-data-configuration)).

To refer to a specific contrast (*e.g.* in reports, logs, plots, output file
names, etc.), it must be given a (unique!) name.
In addition, each contrasts requires *exactly* the following three properties
to be defined:

1. `observation`: name of the 'observation' to subset/split the cells by (see
   above),
2. `reference`: (list of) value(s) of the given 'observation' that define the
   'reference' group of cells (see above), and
3. `contrast`: (list of) value(s) of the given 'observation' that define the
   'contrast' group of cells (see above).

Cells with any other value of the 'observation' specified by the contrast's
`observation` property (besides the ones listed in the corresponding
`reference` or `contrast` lists) will be excluded from the scCODA analysis *for
this specific contrast*.
Therefore, it is possible to define different contrasts to operate on different
subsets of the same dataset (*i.e.* the one specified in the input H5ad file
\[see [above](#input-data-configuration)\]).

All `observation`s specified for a contrast must refer to existing columns in
the `AnnData` object stored in [the input H5ad
file](#input-data-configuration).

For any given contrast, the `reference` and `contrast` lists must:

1. each contain at least one value,
2. both contain only values actually observed for the corresponding
   `observation` in [the input H5ad file](#input-data-configuration),
3. both not contain any value(s) twice, and
4. not have any value(s) in common (a cell can only be part of *either* the
   'reference' *or* the 'contrast' group of any given contrast, but not both).

### Examples:

A definition of contrasts could look like this:

```yaml
contrasts:
  treatmentA:
    observation: "cohort"
    reference:
      - "ctrl_rep1"
      - "ctrl_rep2"
      - "ctrl_rep3"
    contrast:
      - "treatA_rep1"
      - "treatA_rep2"
      - "treatA_rep3"
  treatmentB:
    observation: "cohort"
    reference:
      - "ctrl_rep1"
      - "ctrl_rep2"
      - "ctrl_rep3"
    contrast:
      - "treatB_rep1"
      - "treatB_rep2"
      - "treatB_rep3"
```

Note, that all of the following definitions are equivalent:

```yaml
# quoted single-element lists
contrasts:
  ko_vs_wt:
    observation: "genotype"
    reference:
      - "WT"
    contrast:
      - "KO"
```

```yaml
# unquoted single-element lists
contrasts:
  ko_vs_wt:
    observation: genotype
    reference:
      - WT
    contrast:
      - KO
```

```yaml
# single-element inline lists
contrasts:
  ko_vs_wt:
    observation: genotype
    reference: [ WT ]
    contrast: [ KO ]
```

```yaml
# single-element inline lists without spaces
contrasts:
  ko_vs_wt:
    observation: genotype
    reference: [WT]
    contrast: [KO]
```

```yaml
# single (unquoted) string value
contrasts:
  ko_vs_wt:
    observation: genotype
    reference: WT
    contrast: KO
```

Note: While the other equivalences illustrated above are directly derived from
the [YAML specifications](yaml-specs), the last one is a convenience addition
specific to this Snakemake workflow to simplify the syntax for the (common)
case of single-value reference/contrast constrasts while still allowing for the
more general (list-based) syntax enabling to support more complex cases.


[#]: # (############)
[#]: # ( References )
[#]: # (############)

[h5ad]: "https://anndata.readthedocs.io/en/stable/fileformat-prose.htmlh" "H5ad file specification"
[anndata]: "https://anndata.readthedocs.io" "AnnData home page"
[snakemake-configfile]: "https://snakemake.readthedocs.io/en/stable/executing/cli.html#all-options" "Snakemake CLI parameters documentation"
[snakemake-modules]: "https://snakemake.readthedocs.io/en/stable/snakefiles/modularization.html#modules" "Snakemake modules documentation"
[yaml-spec]: "https://yaml.org/spec/" "YAML specification"
