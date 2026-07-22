library(flowjoexport)

if (requireNamespace("flowCore", quietly = TRUE)) {
  set.seed(42)
  values <- matrix(
    stats::runif(3000, 0, 1000),
    ncol = 3,
    dimnames = list(NULL, c("FSC-A", "SSC-A", "FL1-A"))
  )
  frame <- flowCore::flowFrame(values)
  fcs_path <- tempfile(fileext = ".fcs")
  workspace_path <- tempfile(fileext = ".wsp")
  flowCore::write.FCS(frame, fcs_path)

  samples <- flowjo_samples_from_fcs(fcs_path, transformation = FALSE)
  primary <- flowCore::rectangleGate(
    filterId = "Primary",
    "FSC-A" = c(100, 900),
    "SSC-A" = c(100, 900)
  )
  vertices <- matrix(
    c(200, 200, 800, 200, 500, 800),
    ncol = 2,
    byrow = TRUE,
    dimnames = list(NULL, c("FSC-A", "SSC-A"))
  )
  subset <- flowCore::polygonGate(filterId = "Subset", .gate = vertices)
  gates <- list(
    flowjo_gate("Primary", primary),
    flowjo_gate("Subset", subset, parent = "Primary")
  )

  export_flowjo_workspace(samples, gates, workspace_path)
  stopifnot(
    samples[[1L]]$event_count == 1000,
    isTRUE(validate_flowjo_workspace(workspace_path))
  )
}
