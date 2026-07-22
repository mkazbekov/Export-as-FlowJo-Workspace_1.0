\name{flowjoexport}
\alias{flowjoexport-package}
\alias{export_flowjo_workspace}
\alias{flowjo_gate}
\alias{flowjo_inverse_logicle}
\alias{flowjo_polygon_gate}
\alias{flowjo_rectangle_gate}
\alias{flowjo_sample}
\alias{flowjo_samples_from_fcs}
\alias{flowjo_samples_from_frames}
\alias{validate_flowjo_workspace}
\title{Export Cytometry Gates as FlowJo Workspaces}
\description{
Create sample descriptions and generic rectangle or polygon gate trees, then
write and validate a FlowJo-compatible workspace.
}
\usage{
flowjo_sample(name, path, parameters, keywords = list(),
  event_count = 0L, cytometer = NULL)

flowjo_samples_from_fcs(files, sample_names = NULL, ...)

flowjo_samples_from_frames(frames, file_paths,
  sample_names = names(frames))

flowjo_rectangle_gate(name, ranges, parent = NULL, counts = NULL,
  graph = NULL, inverse_transforms = list())

flowjo_polygon_gate(name, vertices, parent = NULL, counts = NULL,
  graph = NULL, inverse_transforms = list())

flowjo_gate(name, gate, parent = NULL, counts = NULL, graph = NULL,
  inverse_transforms = list())

flowjo_inverse_logicle(w, t, m, a = 0)

export_flowjo_workspace(samples, gates, output, compensation = NULL,
  display_transforms = list(), group_name = "All Samples",
  cytometer = NULL, flowjo_version = "10.10.1",
  comp_prefix = "Comp-", overwrite = FALSE, check_files = TRUE,
  validate = TRUE)

validate_flowjo_workspace(path)
}
\arguments{
  \item{name}{A sample or population display name.}
  \item{path}{An FCS or workspace file path, depending on the function.}
  \item{parameters}{A data frame with \code{name}, \code{min}, and \code{max}.}
  \item{keywords}{A named list of scalar FCS keywords.}
  \item{event_count}{A non-negative event count.}
  \item{cytometer}{An optional cytometer display name.}
  \item{files}{A character vector of FCS paths.}
  \item{sample_names}{Optional unique sample display names.}
  \item{...}{Arguments forwarded to \code{flowCore::read.FCS}.}
  \item{frames}{A named list of \code{flowCore::flowFrame} objects.}
  \item{file_paths}{FCS paths in frame order or named by frame.}
  \item{ranges}{A named list of two-number minimum and maximum ranges.}
  \item{parent}{A parent population name or \code{NULL}.}
  \item{counts}{Optional scalar, ordered, or sample-named counts.}
  \item{graph}{Optional one or two display parameter names.}
  \item{inverse_transforms}{Named coordinate inverse functions.}
  \item{vertices}{A finite numeric matrix with two named columns.}
  \item{gate}{A flowCore rectangle or polygon gate.}
  \item{w,t,m,a}{Parameters for a flowCore logicle transform.}
  \item{samples}{A non-empty list of sample descriptions.}
  \item{gates}{A non-empty list of gate descriptions.}
  \item{output}{Destination workspace path.}
  \item{compensation}{An optional named square spillover matrix.}
  \item{display_transforms}{Optional named FlowJo display transform specs.}
  \item{group_name}{The workspace sample-group name.}
  \item{flowjo_version}{FlowJo version recorded in the workspace.}
  \item{comp_prefix}{Prefix for compensated dimensions.}
  \item{overwrite}{Whether to replace an existing output.}
  \item{check_files}{Whether referenced sample files must exist.}
  \item{validate}{Whether to validate after writing.}
}
\value{
Constructors return sample, gate, or inverse-transform objects. The exporter
returns the normalized output path invisibly. The validator returns
\code{TRUE} invisibly.
}
\examples{
parameters <- data.frame(
  name = c("FSC-A", "SSC-A"), min = c(0, 0), max = c(1000, 1000)
)
sample <- flowjo_sample("Example", "example.fcs", parameters)
gate <- flowjo_rectangle_gate(
  "Primary", list("FSC-A" = c(100, 900), "SSC-A" = c(100, 900))
)
}
