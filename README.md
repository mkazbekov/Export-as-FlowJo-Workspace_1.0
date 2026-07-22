# Export as FlowJo Workspace

`flowjoexport` turns gates created in an R cytometry pipeline into an editable
FlowJo `.wsp` workspace. It supports rectangle and polygon gates, nested
population trees, compensation matrices, display transforms, sample counts,
and FCS keywords.

The exporter runs locally. It references your FCS files by path and does not
embed event data or send data anywhere.

## Install

Install the released package directly from GitHub:

```r
install.packages("remotes")
remotes::install_github("mkazbekov/Export-as-FlowJo-Workspace")
```

Reading FCS files and converting `flowCore` gates requires `flowCore`:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("flowCore")
```

The workspace writer itself has no required package dependencies beyond R.

## Quick start

```r
library(flowjoexport)

files <- list.files("path/to/fcs", pattern = "\\.fcs$", full.names = TRUE)
samples <- flowjo_samples_from_fcs(files, transformation = FALSE)

primary_vertices <- matrix(
  c(10000,  5000,
    90000,  7000,
    95000, 70000,
    12000, 65000),
  ncol = 2,
  byrow = TRUE,
  dimnames = list(NULL, c("FSC-A", "SSC-A"))
)

gates <- list(
  flowjo_polygon_gate("Primary", primary_vertices),
  flowjo_rectangle_gate(
    "Selected",
    ranges = list("Comp-FL1-A" = c(2500, 262144)),
    parent = "Primary"
  )
)

spillover <- diag(1, 1)
dimnames(spillover) <- list("FL1-A", "FL1-A")

export_flowjo_workspace(
  samples = samples,
  gates = gates,
  compensation = spillover,
  output = "results/analysis.wsp"
)
```

Open `results/analysis.wsp` in FlowJo. FlowJo reads the referenced FCS files and
recalculates the population statistics.

## Add it to an existing R pipeline

If your pipeline already keeps named `flowFrame` objects and `flowCore` gates,
the integration can stay close to the export stage:

```r
library(flowjoexport)

# `frames`, `file_paths`, and `pipeline_gates` come from your pipeline.
samples <- flowjo_samples_from_frames(frames = frames, file_paths = file_paths)

gates <- list(
  flowjo_gate("Primary", pipeline_gates$primary),
  flowjo_gate("Singlets", pipeline_gates$singlets, parent = "Primary"),
  flowjo_gate(
    "Target", pipeline_gates$target, parent = "Singlets", counts = target_counts
  )
)

export_flowjo_workspace(
  samples = samples,
  gates = gates,
  compensation = compensation_matrix,
  output = file.path(output_dir, "analysis.wsp"),
  overwrite = TRUE
)
```

`file_paths` may be in the same order as `frames`, or it may be a named vector
whose names match `names(frames)`. Gate counts are optional. Supply one count,
an unnamed value per sample, or a named numeric vector keyed by sample name.

### Gates made in transformed coordinates

FlowJo stores gate boundaries in compensated-linear coordinates. If an R
pipeline found a boundary after a logicle transform, convert it during gate
construction:

```r
to_linear <- flowjo_inverse_logicle(w = 0.5, t = 262144, m = 4.5, a = 0)

target_gate <- flowjo_rectangle_gate(
  "Target",
  ranges = list("Comp-FL1-A" = c(transformed_cutoff, transformed_maximum)),
  parent = "Singlets",
  inverse_transforms = list("Comp-FL1-A" = to_linear)
)
```

You can use any inverse function, not only logicle:

```r
inverse_transforms = list("Comp-FL1-A" = function(x) 10^x)
```

### Control FlowJo display scaling

Display transforms change the axes shown in FlowJo; they do not change gate
coordinates. Unspecified parameters use a linear display.

```r
export_flowjo_workspace(
  samples,
  gates,
  output = "analysis.wsp",
  display_transforms = list(
    "FSC-A" = "linear",
    "FL1-A" = list(type = "log", offset = 0.1, decades = 4)
  )
)
```

Supported display types are `linear`, `log`, and `miltenyi`.

## Use without retaining flowFrames

For pipelines that already collect metadata, create lightweight sample
descriptions directly:

```r
sample <- flowjo_sample(
  name = "Sample 01",
  path = "path/to/Sample 01.fcs",
  parameters = data.frame(
    name = c("FSC-A", "SSC-A", "FL1-A"),
    min = c(0, 0, 0),
    max = c(262144, 262144, 262144)
  ),
  event_count = 50000,
  keywords = list(`$FIL` = "Sample 01.fcs")
)
```

This route uses only base R.

## Validation and troubleshooting

Every export is validated automatically. You can also validate a file later:

```r
validate_flowjo_workspace("results/analysis.wsp")
```

If FlowJo cannot find a sample, confirm that the FCS path still exists on the
computer opening the workspace. FCS files are referenced rather than copied.
When moving a workspace between computers, preserve the referenced directory
layout or use FlowJo to locate the files again.

If a gate is missing, check that every gate parameter exactly matches an FCS
parameter name. Compensated dimensions use the configured prefix, `Comp-` by
default. Parent values refer to population names and must form an acyclic tree.

## Scope

The package writes editable rectangle and polygon populations for FlowJo 10.x.
It is intended as an interchange step for reproducible R pipelines, not as a
replacement for FlowJo or a general Gating-ML implementation. Always review a
new workspace in FlowJo before using it downstream.
