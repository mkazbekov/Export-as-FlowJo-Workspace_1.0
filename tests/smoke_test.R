library(flowjoexport)

temporary_directory <- tempfile("flowjoexport-test-")
dir.create(temporary_directory)
sample_paths <- file.path(temporary_directory, c("sample one.fcs", "sample two.fcs"))
stopifnot(all(file.create(sample_paths)))

parameters <- data.frame(
  name = c("FSC-A", "SSC-A", "FL1-A"),
  min = c(0, 0, 0),
  max = c(262144, 262144, 262144),
  stringsAsFactors = FALSE
)
samples <- list(
  flowjo_sample("Sample & one", sample_paths[[1L]], parameters,
                keywords = list(`$FIL` = "sample one.fcs"), event_count = 1000),
  flowjo_sample("Sample two", sample_paths[[2L]], parameters,
                keywords = list(`$FIL` = "sample two.fcs"), event_count = 2000)
)

vertices <- matrix(
  c(100, 100, 900, 100, 900, 900, 100, 900),
  ncol = 2,
  byrow = TRUE,
  dimnames = list(NULL, c("FSC-A", "SSC-A"))
)
gates <- list(
  flowjo_polygon_gate("Primary", vertices, counts = c(800, 1600)),
  flowjo_rectangle_gate(
    "Selected & checked",
    list("Comp-FL1-A" = c(250, Inf)),
    parent = "Primary",
    counts = c("Sample & one" = 100, "Sample two" = 200)
  )
)
compensation <- matrix(1, dimnames = list("FL1-A", "FL1-A"))
workspace <- file.path(temporary_directory, "result.wsp")

result <- export_flowjo_workspace(
  samples,
  gates,
  workspace,
  compensation = compensation,
  display_transforms = list("FL1-A" = list(type = "log", offset = 0.1, decades = 4))
)
stopifnot(file.exists(result), isTRUE(validate_flowjo_workspace(result)))

xml <- paste(readLines(result, warn = FALSE), collapse = "\n")
stopifnot(
  grepl("Sample &amp; one", xml, fixed = TRUE),
  grepl("Selected &amp; checked", xml, fixed = TRUE),
  grepl("file:/", xml, fixed = TRUE),
  grepl("%20", xml, fixed = TRUE),
  grepl('gating:parent_id="ID', xml, fixed = TRUE),
  grepl('gating:max="262144"', xml, fixed = TRUE)
)

duplicate_error <- try(
  export_flowjo_workspace(samples, c(gates, gates[1L]),
                          file.path(temporary_directory, "duplicate.wsp")),
  silent = TRUE
)
stopifnot(inherits(duplicate_error, "try-error"))

unlink(temporary_directory, recursive = TRUE)
