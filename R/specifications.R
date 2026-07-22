# Public input constructors ---------------------------------------------------

.flowjo_stop <- function(..., call. = FALSE) {
  stop(..., call. = call.)
}

.flowjo_scalar_string <- function(x, name, allow_empty = FALSE) {
  if (!is.character(x) || length(x) != 1L || is.na(x) ||
      (!allow_empty && !nzchar(x))) {
    .flowjo_stop("`", name, "` must be one non-empty string.")
  }
  x
}

.flowjo_parameters <- function(parameters) {
  if (!is.data.frame(parameters) || !"name" %in% names(parameters)) {
    .flowjo_stop("`parameters` must be a data frame with a `name` column.")
  }
  if (!all(c("min", "max") %in% names(parameters))) {
    .flowjo_stop("`parameters` must contain `min` and `max` columns.")
  }
  parameters <- parameters[, c("name", "min", "max"), drop = FALSE]
  parameters$name <- as.character(parameters$name)
  parameters$min <- suppressWarnings(as.numeric(parameters$min))
  parameters$max <- suppressWarnings(as.numeric(parameters$max))
  if (!nrow(parameters) || anyNA(parameters$name) ||
      any(!nzchar(parameters$name)) || anyDuplicated(parameters$name)) {
    .flowjo_stop("Parameter names must be non-empty and unique.")
  }
  parameters$min[is.na(parameters$min)] <- 0
  parameters$max[is.na(parameters$max)] <- 262144
  if (any(parameters$max <= parameters$min)) {
    .flowjo_stop("Each parameter maximum must be greater than its minimum.")
  }
  parameters
}

#' Describe one sample for a FlowJo workspace
#'
#' Use this constructor when a pipeline already has the FCS metadata it needs.
#' Most users can call [flowjo_samples_from_fcs()] instead.
#'
#' @param name Display name for the sample.
#' @param path Path to the FCS file. The data are referenced, not embedded.
#' @param parameters Data frame with unique `name`, `min`, and `max` columns.
#' @param keywords Optional named list of scalar FCS keywords.
#' @param event_count Number of events in the sample.
#' @param cytometer Optional cytometer name.
#' @return A `flowjo_sample` object.
#' @export
flowjo_sample <- function(name, path, parameters, keywords = list(),
                          event_count = 0L, cytometer = NULL) {
  name <- .flowjo_scalar_string(name, "name")
  path <- .flowjo_scalar_string(path, "path")
  parameters <- .flowjo_parameters(parameters)
  if (!is.list(keywords) || (length(keywords) && is.null(names(keywords)))) {
    .flowjo_stop("`keywords` must be a named list.")
  }
  event_count <- suppressWarnings(as.numeric(event_count))
  if (length(event_count) != 1L || is.na(event_count) || event_count < 0) {
    .flowjo_stop("`event_count` must be one non-negative number.")
  }
  if (!is.null(cytometer)) {
    cytometer <- .flowjo_scalar_string(cytometer, "cytometer")
  }
  structure(list(
    name = name,
    path = path,
    parameters = parameters,
    keywords = keywords,
    event_count = event_count,
    cytometer = cytometer
  ), class = "flowjo_sample")
}

.flowjo_frame_to_sample <- function(frame, path, name) {
  if (!inherits(frame, "flowFrame")) {
    .flowjo_stop("Every item in `frames` must be a flowCore flowFrame.")
  }
  if (!requireNamespace("flowCore", quietly = TRUE)) {
    .flowjo_stop("Install Bioconductor package `flowCore` to use flowFrame inputs.")
  }

  parameter_object <- flowCore::parameters(frame)
  parameter_data <- tryCatch(
    methods::slot(parameter_object, "data"),
    error = function(e) NULL
  )
  if (is.null(parameter_data) || !is.data.frame(parameter_data)) {
    .flowjo_stop("Could not extract parameter metadata from flowFrame `", name, "`.")
  }
  parameter_names <- if ("name" %in% names(parameter_data)) {
    parameter_data$name
  } else {
    flowCore::colnames(frame)
  }
  min_values <- if ("minRange" %in% names(parameter_data)) parameter_data$minRange else 0
  max_values <- if ("maxRange" %in% names(parameter_data)) parameter_data$maxRange else 262144

  keywords <- flowCore::keyword(frame)
  file_keyword <- keywords[["$FIL"]]
  if (is.null(file_keyword) || !length(file_keyword) || !nzchar(file_keyword[[1L]])) {
    keywords[["$FIL"]] <- basename(path)
  }
  cytometer <- keywords[["$CYT"]]
  if (is.null(cytometer) || !length(cytometer)) cytometer <- NULL

  flowjo_sample(
    name = name,
    path = path,
    parameters = data.frame(
      name = parameter_names,
      min = min_values,
      max = max_values,
      stringsAsFactors = FALSE
    ),
    keywords = keywords,
    event_count = nrow(frame),
    cytometer = if (is.null(cytometer)) NULL else as.character(cytometer[[1L]])
  )
}

#' Convert flowFrames to workspace sample descriptions
#'
#' @param frames A named list of `flowCore::flowFrame` objects.
#' @param file_paths A character vector of source FCS paths, in frame order or
#'   named to match `frames`.
#' @param sample_names Optional display names. Defaults to the frame names.
#' @return A list of `flowjo_sample` objects.
#' @export
flowjo_samples_from_frames <- function(frames, file_paths,
                                       sample_names = names(frames)) {
  if (!is.list(frames) || !length(frames)) {
    .flowjo_stop("`frames` must be a non-empty list.")
  }
  if (is.null(names(frames)) || any(!nzchar(names(frames))) ||
      anyDuplicated(names(frames))) {
    .flowjo_stop("`frames` must have unique, non-empty names.")
  }
  if (!is.character(file_paths)) {
    .flowjo_stop("`file_paths` must be a character vector.")
  }
  if (!is.null(names(file_paths))) {
    missing_paths <- setdiff(names(frames), names(file_paths))
    if (length(missing_paths)) {
      .flowjo_stop("No file path supplied for: ", paste(missing_paths, collapse = ", "), ".")
    }
    file_paths <- unname(file_paths[names(frames)])
  }
  if (length(file_paths) != length(frames)) {
    .flowjo_stop("`file_paths` must have one entry per frame.")
  }
  if (is.null(sample_names)) sample_names <- names(frames)
  if (!is.character(sample_names) || length(sample_names) != length(frames) ||
      anyNA(sample_names) || any(!nzchar(sample_names)) || anyDuplicated(sample_names)) {
    .flowjo_stop("`sample_names` must contain one unique, non-empty name per frame.")
  }

  Map(.flowjo_frame_to_sample, frames, file_paths, sample_names)
}

#' Read FCS files as workspace sample descriptions
#'
#' The FCS event data are read only long enough to collect event counts and
#' metadata. The returned objects do not retain the event matrix.
#'
#' @param files Character vector of FCS file paths.
#' @param sample_names Optional display names. Defaults to file names without
#'   the extension.
#' @param ... Additional arguments passed to `flowCore::read.FCS`.
#' @return A list of `flowjo_sample` objects.
#' @export
flowjo_samples_from_fcs <- function(files, sample_names = NULL, ...) {
  if (!requireNamespace("flowCore", quietly = TRUE)) {
    .flowjo_stop(
      "Install Bioconductor package `flowCore` to read FCS files: ",
      "BiocManager::install(\"flowCore\")."
    )
  }
  if (!is.character(files) || !length(files) || anyNA(files)) {
    .flowjo_stop("`files` must be a non-empty character vector.")
  }
  missing_files <- files[!file.exists(files)]
  if (length(missing_files)) {
    .flowjo_stop("FCS file does not exist: ", missing_files[[1L]])
  }
  if (is.null(sample_names)) {
    sample_names <- tools::file_path_sans_ext(basename(files))
  }
  if (anyDuplicated(sample_names)) {
    .flowjo_stop("Derived sample names are not unique; provide `sample_names`.")
  }
  frames <- lapply(files, flowCore::read.FCS, ...)
  names(frames) <- sample_names
  flowjo_samples_from_frames(frames, files, sample_names)
}

.flowjo_counts <- function(counts) {
  if (is.null(counts)) return(NULL)
  if (!is.numeric(counts) || anyNA(counts) || any(counts < 0)) {
    .flowjo_stop("`counts` must be a non-negative numeric vector or NULL.")
  }
  counts
}

.flowjo_graph <- function(graph) {
  if (is.null(graph)) return(NULL)
  if (!is.character(graph) || length(graph) < 1L || length(graph) > 2L ||
      anyNA(graph) || any(!nzchar(graph))) {
    .flowjo_stop("`graph` must contain one or two parameter names.")
  }
  unname(graph)
}

.flowjo_apply_inverse <- function(values, channel, inverse_transforms) {
  transform <- inverse_transforms[[channel]]
  if (is.null(transform)) return(as.numeric(values))
  if (!is.function(transform)) {
    .flowjo_stop("The inverse transform for `", channel, "` is not a function.")
  }
  result <- as.numeric(transform(values))
  if (length(result) != length(values) || anyNA(result)) {
    .flowjo_stop("The inverse transform for `", channel, "` returned invalid values.")
  }
  result
}

.flowjo_gate_structure <- function(name, type, coordinates, parent, counts,
                                   graph) {
  structure(list(
    name = .flowjo_scalar_string(name, "name"),
    type = type,
    coordinates = coordinates,
    parent = if (is.null(parent)) NULL else .flowjo_scalar_string(parent, "parent"),
    counts = .flowjo_counts(counts),
    graph = .flowjo_graph(graph)
  ), class = "flowjo_gate")
}

#' Define a rectangle gate
#'
#' @param name Population name.
#' @param ranges Named list of numeric `c(min, max)` ranges, one per parameter.
#' @param parent Parent population name, or `NULL` for a root gate.
#' @param counts Optional scalar count or named counts by sample.
#' @param graph Optional one or two parameter names used for display.
#' @param inverse_transforms Optional named list of functions that map gate
#'   coordinates back to compensated-linear values.
#' @return A `flowjo_gate` object.
#' @export
flowjo_rectangle_gate <- function(name, ranges, parent = NULL, counts = NULL,
                                  graph = NULL, inverse_transforms = list()) {
  if (!is.list(ranges) || !length(ranges) || is.null(names(ranges)) ||
      any(!nzchar(names(ranges))) || anyDuplicated(names(ranges))) {
    .flowjo_stop("`ranges` must be a uniquely named, non-empty list.")
  }
  if (!is.list(inverse_transforms) ||
      (length(inverse_transforms) && is.null(names(inverse_transforms)))) {
    .flowjo_stop("`inverse_transforms` must be a named list.")
  }
  converted <- lapply(names(ranges), function(channel) {
    value <- suppressWarnings(as.numeric(ranges[[channel]]))
    if (length(value) != 2L || anyNA(value)) {
      .flowjo_stop("Range for `", channel, "` must be two numbers.")
    }
    value <- .flowjo_apply_inverse(value, channel, inverse_transforms)
    if (value[[1L]] > value[[2L]]) {
      .flowjo_stop("Range minimum exceeds maximum for `", channel, "`.")
    }
    value
  })
  names(converted) <- names(ranges)
  .flowjo_gate_structure(name, "rectangle", converted, parent, counts, graph)
}

#' Define a polygon gate
#'
#' @param name Population name.
#' @param vertices Numeric matrix or data frame with exactly two named columns.
#' @inheritParams flowjo_rectangle_gate
#' @return A `flowjo_gate` object.
#' @export
flowjo_polygon_gate <- function(name, vertices, parent = NULL, counts = NULL,
                                graph = NULL, inverse_transforms = list()) {
  vertices <- as.matrix(vertices)
  storage.mode(vertices) <- "double"
  if (ncol(vertices) != 2L || nrow(vertices) < 3L ||
      is.null(colnames(vertices)) || any(!nzchar(colnames(vertices))) ||
      anyNA(vertices) || any(!is.finite(vertices))) {
    .flowjo_stop(
      "`vertices` must have at least three rows and exactly two named, finite numeric columns."
    )
  }
  if (!is.list(inverse_transforms) ||
      (length(inverse_transforms) && is.null(names(inverse_transforms)))) {
    .flowjo_stop("`inverse_transforms` must be a named list.")
  }
  for (channel in colnames(vertices)) {
    vertices[, channel] <- .flowjo_apply_inverse(
      vertices[, channel], channel, inverse_transforms
    )
  }
  .flowjo_gate_structure(name, "polygon", vertices, parent, counts, graph)
}

#' Convert a flowCore gate to a workspace gate
#'
#' @param gate A `flowCore::rectangleGate` or `flowCore::polygonGate`.
#' @inheritParams flowjo_rectangle_gate
#' @return A `flowjo_gate` object.
#' @export
flowjo_gate <- function(name, gate, parent = NULL, counts = NULL, graph = NULL,
                        inverse_transforms = list()) {
  if (inherits(gate, "rectangleGate")) {
    lower <- methods::slot(gate, "min")
    upper <- methods::slot(gate, "max")
    channels <- union(names(lower), names(upper))
    ranges <- lapply(channels, function(channel) c(lower[[channel]], upper[[channel]]))
    names(ranges) <- channels
    return(flowjo_rectangle_gate(
      name, ranges, parent, counts, graph, inverse_transforms
    ))
  }
  if (inherits(gate, "polygonGate")) {
    vertices <- methods::slot(gate, "boundaries")
    return(flowjo_polygon_gate(
      name, vertices, parent, counts, graph, inverse_transforms
    ))
  }
  .flowjo_stop("`gate` must be a flowCore rectangleGate or polygonGate.")
}

#' Create an inverse logicle transform for gate coordinates
#'
#' @param w,t,m,a Logicle transform parameters passed to
#'   `flowCore::logicleTransform`.
#' @return A function that converts transformed values to linear values.
#' @export
flowjo_inverse_logicle <- function(w, t, m, a = 0) {
  if (!requireNamespace("flowCore", quietly = TRUE)) {
    .flowjo_stop(
      "Install Bioconductor package `flowCore` to create a logicle transform."
    )
  }
  transform <- flowCore::logicleTransform(w = w, t = t, m = m, a = a)
  inverse <- flowCore::inverseLogicleTransform(transform)
  function(value) {
    tryCatch(
      as.numeric(inverse(value)),
      error = function(e) as.numeric(methods::slot(inverse, ".Data")(value))
    )
  }
}
