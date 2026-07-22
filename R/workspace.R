# XML primitives -------------------------------------------------------------

.flowjo_xml_escape <- function(value) {
  value <- as.character(value)
  value <- gsub("&", "&amp;", value, fixed = TRUE)
  value <- gsub("<", "&lt;", value, fixed = TRUE)
  value <- gsub(">", "&gt;", value, fixed = TRUE)
  value <- gsub('"', "&quot;", value, fixed = TRUE)
  value <- gsub("'", "&apos;", value, fixed = TRUE)
  value
}

.flowjo_number <- function(value) {
  format(as.numeric(value), digits = 15L, scientific = FALSE, trim = TRUE)
}

.flowjo_file_uri <- function(path) {
  path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  path <- gsub("%", "%25", path, fixed = TRUE)
  path <- gsub(" ", "%20", path, fixed = TRUE)
  path <- gsub("#", "%23", path, fixed = TRUE)
  path <- gsub("?", "%3F", path, fixed = TRUE)
  if (grepl("^[A-Za-z]:/", path)) paste0("file:/", path) else paste0("file://", path)
}

.flowjo_keyword_xml <- function(keywords, indent) {
  lines <- character()
  for (name in names(keywords)) {
    value <- keywords[[name]]
    if (length(value) == 1L && is.atomic(value) && !is.na(value)) {
      lines <- c(lines, sprintf(
        '%s  <Keyword name="%s" value="%s" />',
        indent, .flowjo_xml_escape(name), .flowjo_xml_escape(value)
      ))
    }
  }
  paste0(
    indent, "<Keywords>\n",
    if (length(lines)) paste0(paste(lines, collapse = "\n"), "\n") else "",
    indent, "</Keywords>\n"
  )
}

# Input validation -----------------------------------------------------------

.flowjo_validate_samples <- function(samples, check_files) {
  if (!is.list(samples) || !length(samples) ||
      !all(vapply(samples, inherits, logical(1), "flowjo_sample"))) {
    .flowjo_stop(
      "`samples` must be a non-empty list created by `flowjo_sample()`, ",
      "`flowjo_samples_from_fcs()`, or `flowjo_samples_from_frames()`."
    )
  }
  sample_names <- vapply(samples, `[[`, character(1), "name")
  if (anyDuplicated(sample_names)) {
    .flowjo_stop("Sample names must be unique.")
  }
  if (isTRUE(check_files)) {
    paths <- vapply(samples, `[[`, character(1), "path")
    missing <- paths[!file.exists(paths)]
    if (length(missing)) .flowjo_stop("Sample file does not exist: ", missing[[1L]])
  }
  samples
}

.flowjo_validate_compensation <- function(compensation, samples) {
  if (is.null(compensation)) return(NULL)
  compensation <- as.matrix(compensation)
  storage.mode(compensation) <- "double"
  if (!nrow(compensation) || nrow(compensation) != ncol(compensation) ||
      is.null(rownames(compensation)) || is.null(colnames(compensation)) ||
      any(!nzchar(rownames(compensation))) || any(!nzchar(colnames(compensation))) ||
      anyDuplicated(rownames(compensation)) || anyDuplicated(colnames(compensation)) ||
      !setequal(rownames(compensation), colnames(compensation)) ||
      anyNA(compensation) || any(!is.finite(compensation))) {
    .flowjo_stop(
      "`compensation` must be a finite square numeric matrix with matching, ",
      "unique row and column names."
    )
  }
  compensation <- compensation[rownames(compensation), rownames(compensation), drop = FALSE]
  for (sample in samples) {
    missing <- setdiff(colnames(compensation), sample$parameters$name)
    if (length(missing)) {
      .flowjo_stop(
        "Compensation parameter `", missing[[1L]], "` is absent from sample `",
        sample$name, "`."
      )
    }
  }
  compensation
}

.flowjo_gate_dimensions <- function(gate) {
  if (identical(gate$type, "rectangle")) names(gate$coordinates) else colnames(gate$coordinates)
}

.flowjo_validate_gates <- function(gates, samples, compensation, comp_prefix) {
  if (!is.list(gates) || !length(gates) ||
      !all(vapply(gates, inherits, logical(1), "flowjo_gate"))) {
    .flowjo_stop("`gates` must be a non-empty list of flowjo gate objects.")
  }
  gate_names <- vapply(gates, `[[`, character(1), "name")
  if (anyDuplicated(gate_names)) .flowjo_stop("Gate names must be unique.")

  parent_names <- vapply(gates, function(gate) {
    if (is.null(gate$parent)) NA_character_ else gate$parent
  }, character(1))
  missing_parents <- setdiff(stats::na.omit(parent_names), gate_names)
  if (length(missing_parents)) {
    .flowjo_stop("Unknown parent gate: ", missing_parents[[1L]])
  }
  if (any(parent_names == gate_names, na.rm = TRUE)) {
    .flowjo_stop("A gate cannot be its own parent.")
  }

  parent_by_name <- stats::setNames(parent_names, gate_names)
  for (name in gate_names) {
    seen <- character()
    cursor <- name
    while (!is.na(parent_by_name[[cursor]])) {
      if (cursor %in% seen) .flowjo_stop("Gate hierarchy contains a cycle.")
      seen <- c(seen, cursor)
      cursor <- parent_by_name[[cursor]]
    }
  }

  comp_names <- if (is.null(compensation)) character() else {
    paste0(comp_prefix, colnames(compensation))
  }
  for (sample in samples) {
    available <- c(sample$parameters$name, comp_names)
    used <- unique(unlist(lapply(gates, function(gate) {
      c(.flowjo_gate_dimensions(gate), gate$graph)
    }), use.names = FALSE))
    missing <- setdiff(used, available)
    if (length(missing)) {
      .flowjo_stop(
        "Gate or graph parameter `", missing[[1L]], "` is absent from sample `",
        sample$name, "`."
      )
    }
  }
  gates
}

.flowjo_count <- function(gate, sample_name, sample_index, sample_count) {
  counts <- gate$counts
  if (is.null(counts)) return(0)
  if (length(counts) == 1L) return(counts[[1L]])
  if (!is.null(names(counts))) {
    value <- counts[[sample_name]]
    if (is.null(value)) return(0)
    return(value)
  }
  if (length(counts) != sample_count) {
    .flowjo_stop(
      "Unnamed counts for gate `", gate$name,
      "` must contain one value per sample."
    )
  }
  counts[[sample_index]]
}

# Transform and compensation XML --------------------------------------------

.flowjo_transform_spec <- function(parameter, parameters, display_transforms,
                                   comp_prefix) {
  spec <- display_transforms[[parameter]]
  if (is.null(spec)) {
    raw_parameter <- sub(paste0("^", .flowjo_regex_escape(comp_prefix)), "", parameter)
    spec <- display_transforms[[raw_parameter]]
  }
  raw_parameter <- sub(paste0("^", .flowjo_regex_escape(comp_prefix)), "", parameter)
  row <- parameters[match(raw_parameter, parameters$name), , drop = FALSE]
  default_min <- if (nrow(row)) row$min[[1L]] else 0
  default_max <- if (nrow(row)) row$max[[1L]] else 262144

  if (is.null(spec)) {
    return(list(type = "linear", min = default_min, max = default_max, gain = 1))
  }
  if (is.character(spec) && length(spec) == 1L) spec <- list(type = spec)
  if (!is.list(spec) || is.null(spec$type) || length(spec$type) != 1L) {
    .flowjo_stop("Invalid display transform for `", parameter, "`.")
  }
  spec$type <- match.arg(spec$type, c("linear", "log", "miltenyi"))
  if (identical(spec$type, "linear")) {
    spec$min <- spec$min %||% default_min
    spec$max <- spec$max %||% default_max
    spec$gain <- spec$gain %||% 1
  } else if (identical(spec$type, "log")) {
    spec$offset <- spec$offset %||% 0.1
    spec$decades <- spec$decades %||% 4
  } else {
    spec$max <- spec$max %||% 1000
  }
  spec
}

`%||%` <- function(left, right) if (is.null(left)) right else left

.flowjo_regex_escape <- function(value) {
  gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", value)
}

.flowjo_one_transform_xml <- function(parameter, spec, indent) {
  parameter <- .flowjo_xml_escape(parameter)
  if (identical(spec$type, "linear")) {
    sprintf(
      paste0(
        '%s<transforms:linear transforms:minRange="%s" ',
        'transforms:maxRange="%s" gain="%s">\n',
        '%s  <data-type:parameter data-type:name="%s" />\n',
        '%s</transforms:linear>'
      ),
      indent, .flowjo_number(spec$min), .flowjo_number(spec$max),
      .flowjo_number(spec$gain), indent, parameter, indent
    )
  } else if (identical(spec$type, "log")) {
    sprintf(
      paste0(
        '%s<transforms:log transforms:offset="%s" transforms:decades="%s">\n',
        '%s  <data-type:parameter data-type:name="%s" />\n',
        '%s</transforms:log>'
      ),
      indent, .flowjo_number(spec$offset), .flowjo_number(spec$decades),
      indent, parameter, indent
    )
  } else {
    sprintf(
      paste0(
        '%s<transforms:miltenyi transforms:maxRange="%s">\n',
        '%s  <data-type:parameter data-type:name="%s" />\n',
        '%s</transforms:miltenyi>'
      ),
      indent, .flowjo_number(spec$max), indent, parameter, indent
    )
  }
}

.flowjo_transformations_xml <- function(sample, compensation, comp_prefix,
                                         display_transforms, indent) {
  parameters <- sample$parameters$name
  if (!is.null(compensation)) {
    parameters <- c(parameters, paste0(comp_prefix, colnames(compensation)))
  }
  lines <- vapply(parameters, function(parameter) {
    spec <- .flowjo_transform_spec(
      parameter, sample$parameters, display_transforms, comp_prefix
    )
    .flowjo_one_transform_xml(parameter, spec, paste0(indent, "  "))
  }, character(1))
  paste0(
    indent, "<Transformations>\n", paste(lines, collapse = "\n"), "\n",
    indent, "</Transformations>\n"
  )
}

.flowjo_matrix_xml <- function(compensation, matrix_id, comp_prefix, indent) {
  channels <- colnames(compensation)
  parameter_lines <- paste0(vapply(channels, function(channel) sprintf(
    paste0(
      '%s    <data-type:parameter data-type:name="%s" ',
      'userProvidedCompInfix="%s" />\n'
    ),
    indent, .flowjo_xml_escape(channel),
    .flowjo_xml_escape(paste0(comp_prefix, channel))
  ), character(1)), collapse = "")

  row_lines <- paste0(vapply(channels, function(row_channel) {
    coefficients <- paste0(vapply(channels, function(column_channel) sprintf(
      paste0(
        '%s    <transforms:coefficient data-type:parameter="%s" ',
        'transforms:value="%s" />\n'
      ),
      indent, .flowjo_xml_escape(column_channel),
      .flowjo_number(compensation[row_channel, column_channel])
    ), character(1)), collapse = "")
    paste0(
      sprintf(
        paste0(
          '%s  <transforms:spillover data-type:parameter="%s" ',
          'userProvidedCompInfix="%s">\n'
        ),
        indent, .flowjo_xml_escape(row_channel),
        .flowjo_xml_escape(paste0(comp_prefix, row_channel))
      ),
      coefficients,
      indent, "  </transforms:spillover>\n"
    )
  }, character(1)), collapse = "")

  paste0(
    sprintf(
      paste0(
        '%s<transforms:spilloverMatrix spectral="0" prefix="%s" ',
        'name="Pipeline compensation" editable="1" status="FINALIZED" ',
        'transforms:id="%s">\n'
      ),
      indent, .flowjo_xml_escape(comp_prefix), .flowjo_xml_escape(matrix_id)
    ),
    indent, "  <data-type:parameters>\n", parameter_lines,
    indent, "  </data-type:parameters>\n", row_lines,
    indent, "</transforms:spilloverMatrix>\n"
  )
}

# Gate and population XML ----------------------------------------------------

.flowjo_resolve_gate_ranges <- function(gate, sample, comp_prefix) {
  if (!identical(gate$type, "rectangle")) return(gate)
  for (parameter in names(gate$coordinates)) {
    raw_parameter <- if (startsWith(parameter, comp_prefix)) {
      substring(parameter, nchar(comp_prefix) + 1L)
    } else {
      parameter
    }
    row <- sample$parameters[match(raw_parameter, sample$parameters$name), , drop = FALSE]
    if (!nrow(row)) {
      .flowjo_stop("Cannot resolve range for unknown parameter `", parameter, "`.")
    }
    range <- gate$coordinates[[parameter]]
    if (is.infinite(range[[1L]]) && range[[1L]] < 0) range[[1L]] <- row$min[[1L]]
    if (is.infinite(range[[2L]]) && range[[2L]] > 0) range[[2L]] <- row$max[[1L]]
    if (any(!is.finite(range)) || range[[1L]] > range[[2L]]) {
      .flowjo_stop("Gate `", gate$name, "` has an invalid range for `", parameter, "`.")
    }
    gate$coordinates[[parameter]] <- range
  }
  gate
}

.flowjo_rectangle_xml <- function(gate, indent) {
  dimension_lines <- paste0(vapply(names(gate$coordinates), function(parameter) {
    range <- gate$coordinates[[parameter]]
    sprintf(
      paste0(
        '%s  <gating:dimension gating:min="%s" gating:max="%s">\n',
        '%s    <data-type:fcs-dimension data-type:name="%s" />\n',
        '%s  </gating:dimension>\n'
      ),
      indent, .flowjo_number(range[[1L]]), .flowjo_number(range[[2L]]),
      indent, .flowjo_xml_escape(parameter), indent
    )
  }, character(1)), collapse = "")
  paste0(
    indent, '<gating:RectangleGate eventsInside="1" userDefined="1">\n',
    dimension_lines,
    indent, "</gating:RectangleGate>\n"
  )
}

.flowjo_polygon_xml <- function(gate, indent) {
  vertices <- gate$coordinates
  dimension_lines <- paste0(vapply(colnames(vertices), function(parameter) sprintf(
    paste0(
      "%s  <gating:dimension>\n",
      '%s    <data-type:fcs-dimension data-type:name="%s" />\n',
      "%s  </gating:dimension>\n"
    ),
    indent, indent, .flowjo_xml_escape(parameter), indent
  ), character(1)), collapse = "")
  vertex_lines <- paste0(apply(vertices, 1L, function(vertex) sprintf(
    paste0(
      "%s  <gating:vertex>\n",
      '%s    <gating:coordinate data-type:value="%s" />\n',
      '%s    <gating:coordinate data-type:value="%s" />\n',
      "%s  </gating:vertex>\n"
    ),
    indent, indent, .flowjo_number(vertex[[1L]]),
    indent, .flowjo_number(vertex[[2L]]), indent
  )), collapse = "")
  paste0(
    indent, '<gating:PolygonGate eventsInside="1" userDefined="1">\n',
    dimension_lines, vertex_lines,
    indent, "</gating:PolygonGate>\n"
  )
}

.flowjo_graph_xml <- function(parameters, indent) {
  if (length(parameters) == 1L) {
    paste0(
      sprintf('%s<Graph type="Histogram" fast="1">\n', indent),
      sprintf(
        '%s  <Axis dimension="x" name="%s" label="" auto="auto" />\n',
        indent, .flowjo_xml_escape(parameters[[1L]])
      ),
      indent, "  <GraphSettings graphResolution=\"256\" />\n",
      indent, "  <GraphEnvironment showGates=\"1\" showGateNameOnPlots=\"1\" />\n",
      indent, "</Graph>\n"
    )
  } else {
    paste0(
      sprintf(
        '%s<Graph heatMapStatParameter="%s" type="Pseudocolor" fast="1">\n',
        indent, .flowjo_xml_escape(parameters[[2L]])
      ),
      sprintf(
        '%s  <Axis dimension="x" name="%s" label="" auto="auto" />\n',
        indent, .flowjo_xml_escape(parameters[[1L]])
      ),
      sprintf(
        '%s  <Axis dimension="y" name="%s" label="" auto="auto" />\n',
        indent, .flowjo_xml_escape(parameters[[2L]])
      ),
      indent, "  <GraphSettings graphResolution=\"256\" showOutliers=\"0\" />\n",
      indent, "  <GraphEnvironment showGates=\"1\" showGateNameOnPlots=\"1\" />\n",
      indent, "</Graph>\n"
    )
  }
}

.flowjo_population_xml <- function(gate_name, gate_by_name, children_by_parent,
                                    ids, sample_name, sample_index, sample_count,
                                    group_name, indent) {
  gate <- gate_by_name[[gate_name]]
  gate_id <- ids[[gate_name]]
  parent_id <- if (is.null(gate$parent)) NULL else ids[[gate$parent]]
  gate_inner <- if (identical(gate$type, "rectangle")) {
    .flowjo_rectangle_xml(gate, paste0(indent, "    "))
  } else {
    .flowjo_polygon_xml(gate, paste0(indent, "    "))
  }
  gate_wrapper <- paste0(
    sprintf(
      '%s  <Gate gating:id="%s"%s>\n',
      indent, gate_id,
      if (is.null(parent_id)) "" else paste0(' gating:parent_id="', parent_id, '"')
    ),
    gate_inner,
    indent, "  </Gate>\n"
  )
  graph_parameters <- gate$graph %||% .flowjo_gate_dimensions(gate)
  graph <- .flowjo_graph_xml(graph_parameters, paste0(indent, "  "))

  children <- children_by_parent[[gate_name]]
  child_xml <- if (is.null(children) || !length(children)) "" else paste0(
    indent, "  <Subpopulations>\n",
    paste0(vapply(children, .flowjo_population_xml, character(1),
      gate_by_name = gate_by_name,
      children_by_parent = children_by_parent,
      ids = ids,
      sample_name = sample_name,
      sample_index = sample_index,
      sample_count = sample_count,
      group_name = group_name,
      indent = paste0(indent, "    ")
    ), collapse = ""),
    indent, "  </Subpopulations>\n"
  )

  count <- .flowjo_count(gate, sample_name, sample_index, sample_count)
  paste0(
    sprintf(
      paste0(
        '%s<Population name="%s" annotation="" owningGroup="%s" ',
        'expanded="1" count="%d">\n'
      ),
      indent, .flowjo_xml_escape(gate$name), .flowjo_xml_escape(group_name),
      as.integer(round(count))
    ),
    graph, gate_wrapper, child_xml,
    indent, "</Population>\n"
  )
}

.flowjo_gate_tree_xml <- function(gates, sample_name, sample_index, sample_count,
                                  group_name, id_generator, indent) {
  gate_names <- vapply(gates, `[[`, character(1), "name")
  gate_by_name <- stats::setNames(gates, gate_names)
  parents <- vapply(gates, function(gate) gate$parent %||% "", character(1))
  children_by_parent <- split(gate_names[nzchar(parents)], parents[nzchar(parents)])
  roots <- gate_names[!nzchar(parents)]
  ids <- stats::setNames(vapply(gate_names, function(unused) id_generator(), character(1)), gate_names)
  paste0(vapply(roots, .flowjo_population_xml, character(1),
    gate_by_name = gate_by_name,
    children_by_parent = children_by_parent,
    ids = ids,
    sample_name = sample_name,
    sample_index = sample_index,
    sample_count = sample_count,
    group_name = group_name,
    indent = indent
  ), collapse = "")
}

# Workspace assembly ---------------------------------------------------------

.flowjo_sample_xml <- function(sample, sample_id, gates, compensation,
                               matrix_id, comp_prefix, display_transforms,
                               group_name, id_generator, sample_index,
                               sample_count) {
  gates <- lapply(gates, .flowjo_resolve_gate_ranges,
                  sample = sample, comp_prefix = comp_prefix)
  gate_tree <- .flowjo_gate_tree_xml(
    gates, sample$name, sample_index, sample_count, group_name,
    id_generator, "        "
  )
  root_graph_parameters <- utils::head(sample$parameters$name, 2L)
  matrix_xml <- if (is.null(compensation)) "" else {
    .flowjo_matrix_xml(compensation, matrix_id, comp_prefix, "      ")
  }
  paste0(
    "    <Sample>\n",
    sprintf(
      '      <DataSet uri="%s" sampleID="%d" />\n',
      .flowjo_xml_escape(.flowjo_file_uri(sample$path)), sample_id
    ),
    matrix_xml,
    .flowjo_transformations_xml(
      sample, compensation, comp_prefix, display_transforms, "      "
    ),
    .flowjo_keyword_xml(sample$keywords, "      "),
    sprintf(
      paste0(
        '      <SampleNode name="%s" annotation="" owningGroup="" ',
        'expanded="1" count="%d" sampleID="%d">\n'
      ),
      .flowjo_xml_escape(sample$name), as.integer(round(sample$event_count)), sample_id
    ),
    .flowjo_graph_xml(root_graph_parameters, "        "),
    "        <Subpopulations>\n", gate_tree, "        </Subpopulations>\n",
    "      </SampleNode>\n",
    "    </Sample>\n"
  )
}

.flowjo_cytometer_xml <- function(sample, compensation, matrix_id, comp_prefix,
                                   display_transforms, cytometer) {
  name <- cytometer %||% sample$cytometer %||% "Cytometer"
  transforms <- .flowjo_transformations_xml(
    sample, compensation, comp_prefix, display_transforms, "        "
  )
  paste0(
    "  <Cytometers>\n",
    sprintf(
      '    <Cytometer name="%s" cyt="%s" useFCS3="1">\n',
      .flowjo_xml_escape(name), .flowjo_xml_escape(name)
    ),
    "      <TransformStore>\n",
    if (is.null(compensation)) "" else sprintf(
      '        <MatrixID matrixId="%s">\n', .flowjo_xml_escape(matrix_id)
    ),
    transforms,
    if (is.null(compensation)) "" else "        </MatrixID>\n",
    "      </TransformStore>\n",
    "    </Cytometer>\n",
    "  </Cytometers>\n"
  )
}

.flowjo_workspace_header <- function(flowjo_version, group_name) {
  paste0(
    '<?xml version="1.0" encoding="UTF-8"?>\n',
    sprintf(
      paste0(
        '<Workspace version="20.0" modDate="%s" flowJoVersion="%s" ',
        'curGroup="%s" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" ',
        'xmlns:gating="http://www.isac-net.org/std/Gating-ML/v2.0/gating" ',
        'xmlns:transforms="http://www.isac-net.org/std/Gating-ML/v2.0/transformations" ',
        'xmlns:data-type="http://www.isac-net.org/std/Gating-ML/v2.0/datatypes">\n'
      ),
      format(Sys.time(), "%a %b %d %H:%M:%S %Y"),
      .flowjo_xml_escape(flowjo_version), .flowjo_xml_escape(group_name)
    ),
    '  <WindowPosition x="0" y="0" width="1400" height="800" displayed="1" />\n',
    '  <TextTraits font="SansSerif" size="11" style="plain" color="#000000" />\n',
    "  <Columns>\n",
    '    <TColumn width="612"><Property key="fj.appnode.prop.name" /></TColumn>\n',
    '    <TColumn width="452"><Property key="fj.appnode.prop.statistic" /></TColumn>\n',
    '    <TColumn width="451"><Property key="fj.appnode.prop.ncells" /></TColumn>\n',
    "  </Columns>\n"
  )
}

.flowjo_groups_xml <- function(sample_ids, group_name) {
  references <- paste0(sprintf(
    '          <SampleRef sampleID="%d" />\n', sample_ids
  ), collapse = "")
  paste0(
    "  <Groups>\n",
    sprintf(
      paste0(
        '    <GroupNode name="%s" annotation="" owningGroup="%s" ',
        'expanded="1" count="-1">\n'
      ),
      .flowjo_xml_escape(group_name), .flowjo_xml_escape(group_name)
    ),
    sprintf(
      '      <Group name="%s" live="1" synchronized="0">\n',
      .flowjo_xml_escape(group_name)
    ),
    "        <Criteria />\n",
    "        <SampleRefs>\n", references, "        </SampleRefs>\n",
    "        <Keywords />\n",
    "      </Group>\n",
    "    </GroupNode>\n",
    "  </Groups>\n"
  )
}

#' Export gates and samples as a FlowJo workspace
#'
#' Gate coordinates must be in the compensated-linear values stored by FlowJo.
#' Use [flowjo_inverse_logicle()] through a gate constructor's
#' `inverse_transforms` argument when a pipeline stores transformed boundaries.
#'
#' @param samples List of `flowjo_sample` objects.
#' @param gates List of rectangle or polygon gate objects.
#' @param output Destination `.wsp` path.
#' @param compensation Optional named square spillover matrix.
#' @param display_transforms Optional named list of display-transform specs.
#'   Each value may be `"linear"`, `"log"`, `"miltenyi"`, or a list with a
#'   `type` field and relevant numeric settings.
#' @param group_name Workspace group name.
#' @param cytometer Optional cytometer display name.
#' @param flowjo_version FlowJo version recorded in the workspace.
#' @param comp_prefix Prefix for compensated parameters.
#' @param overwrite Whether an existing output may be replaced.
#' @param check_files Whether sample paths must exist during export.
#' @param validate Whether to validate the written workspace.
#' @return The normalized output path, invisibly.
#' @export
export_flowjo_workspace <- function(samples, gates, output,
                                    compensation = NULL,
                                    display_transforms = list(),
                                    group_name = "All Samples",
                                    cytometer = NULL,
                                    flowjo_version = "10.10.1",
                                    comp_prefix = "Comp-",
                                    overwrite = FALSE,
                                    check_files = TRUE,
                                    validate = TRUE) {
  samples <- .flowjo_validate_samples(samples, check_files)
  compensation <- .flowjo_validate_compensation(compensation, samples)
  comp_prefix <- .flowjo_scalar_string(comp_prefix, "comp_prefix")
  gates <- .flowjo_validate_gates(gates, samples, compensation, comp_prefix)
  output <- .flowjo_scalar_string(output, "output")
  group_name <- .flowjo_scalar_string(group_name, "group_name")
  flowjo_version <- .flowjo_scalar_string(flowjo_version, "flowjo_version")
  if (!is.null(cytometer)) cytometer <- .flowjo_scalar_string(cytometer, "cytometer")
  if (!is.list(display_transforms) ||
      (length(display_transforms) && is.null(names(display_transforms)))) {
    .flowjo_stop("`display_transforms` must be a named list.")
  }
  if (file.exists(output) && !isTRUE(overwrite)) {
    .flowjo_stop("Output already exists; use `overwrite = TRUE` to replace it: ", output)
  }

  sample_ids <- seq_along(samples)
  matrix_id <- "FLOWJOEXPORT-COMPENSATION-1"
  id_generator <- local({
    value <- 100000000L
    function() {
      value <<- value + 1L
      paste0("ID", value)
    }
  })
  sample_xml <- paste0(vapply(sample_ids, function(index) {
    .flowjo_sample_xml(
      samples[[index]], sample_ids[[index]], gates, compensation, matrix_id,
      comp_prefix, display_transforms, group_name, id_generator, index,
      length(samples)
    )
  }, character(1)), collapse = "")
  matrices_xml <- if (is.null(compensation)) "" else paste0(
    "  <Matrices>\n",
    .flowjo_matrix_xml(compensation, matrix_id, comp_prefix, "    "),
    "  </Matrices>\n"
  )
  document <- paste0(
    .flowjo_workspace_header(flowjo_version, group_name),
    matrices_xml,
    .flowjo_cytometer_xml(
      samples[[1L]], compensation, matrix_id, comp_prefix,
      display_transforms, cytometer
    ),
    .flowjo_groups_xml(sample_ids, group_name),
    "  <SampleList>\n", sample_xml, "  </SampleList>\n",
    "  <TableEditor />\n",
    "  <LayoutEditor />\n",
    "  <Scripts />\n",
    "  <Experiment />\n",
    "  <Exports />\n",
    "</Workspace>\n"
  )

  output_directory <- dirname(output)
  if (!dir.exists(output_directory)) {
    dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  }
  temporary <- tempfile("flowjoexport-", tmpdir = output_directory, fileext = ".wsp")
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  writeLines(document, temporary, useBytes = TRUE, sep = "")
  if (!file.copy(temporary, output, overwrite = isTRUE(overwrite))) {
    .flowjo_stop("Could not write workspace: ", output)
  }
  if (isTRUE(validate)) validate_flowjo_workspace(output)
  invisible(normalizePath(output, winslash = "/", mustWork = TRUE))
}

.flowjo_xml_values <- function(text, pattern) {
  matches <- gregexpr(pattern, text, perl = TRUE)[[1L]]
  if (identical(matches, -1L)) return(character())
  full <- regmatches(text, list(matches))[[1L]]
  sub(pattern, "\\1", full, perl = TRUE)
}

.flowjo_validate_xml_balance <- function(text) {
  tokens <- regmatches(text, gregexpr("<[^>]+>", text, perl = TRUE))[[1L]]
  stack <- character()
  for (token in tokens) {
    if (grepl("^<\\?|^<!|/\\s*>$", token, perl = TRUE)) next
    if (grepl("^</", token)) {
      name <- sub("^</\\s*([^ >]+).*$", "\\1", token)
      if (!length(stack) || utils::tail(stack, 1L) != name) return(FALSE)
      stack <- utils::head(stack, -1L)
    } else {
      name <- sub("^<\\s*([^ >]+).*$", "\\1", token)
      stack <- c(stack, name)
    }
  }
  !length(stack)
}

#' Validate a generated FlowJo workspace
#'
#' Checks XML structure plus gate and sample references without external
#' packages.
#'
#' @param path Path to a `.wsp` file.
#' @return `TRUE`, invisibly. Invalid workspaces raise an error.
#' @export
validate_flowjo_workspace <- function(path) {
  path <- .flowjo_scalar_string(path, "path")
  if (!file.exists(path) || file.info(path)$size <= 0) {
    .flowjo_stop("Workspace does not exist or is empty: ", path)
  }
  text <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  if (!grepl('^<\\?xml version="1.0" encoding="UTF-8"\\?>', text) ||
      !grepl("<Workspace(?: |>)", text, perl = TRUE) ||
      !grepl("</Workspace>\\s*$", text, perl = TRUE)) {
    .flowjo_stop("Workspace has an invalid XML header or root element.")
  }
  if (grepl("&(?!amp;|lt;|gt;|quot;|apos;)", text, perl = TRUE)) {
    .flowjo_stop("Workspace contains an unescaped ampersand.")
  }
  if (!.flowjo_validate_xml_balance(text)) {
    .flowjo_stop("Workspace XML elements are not balanced.")
  }
  gate_ids <- .flowjo_xml_values(text, '<Gate gating:id="([^"]+)"')
  parent_ids <- .flowjo_xml_values(text, 'gating:parent_id="([^"]+)"')
  if (anyDuplicated(gate_ids)) .flowjo_stop("Workspace contains duplicate gate IDs.")
  missing_parents <- setdiff(parent_ids, gate_ids)
  if (length(missing_parents)) .flowjo_stop("Workspace contains an unknown parent gate ID.")

  data_set_ids <- .flowjo_xml_values(text, '<DataSet[^>]+sampleID="([^"]+)"')
  sample_refs <- .flowjo_xml_values(text, '<SampleRef sampleID="([^"]+)"')
  if (anyDuplicated(data_set_ids) || !setequal(data_set_ids, sample_refs)) {
    .flowjo_stop("Workspace sample IDs or group references are inconsistent.")
  }
  invisible(TRUE)
}
