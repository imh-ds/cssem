% Generated from R/constraints.R
\name{cssem_constraint}
\alias{cssem_constraint}
\title{Declare narrow linear structural coefficient constraints}
\usage{cssem_constraint(equal = list(), fixed = numeric())}
\arguments{
\item{equal}{A list of character edge groups constrained to equal locked-score slopes.}
\item{fixed}{A named numeric vector of fixed locked-score coefficients.}
}
\value{An object of class \code{cssem_constraint}.}
\description{
Constraints apply only to selected linear structural edges on locked scores and
use deterministic pooled constrained least squares. Every selected edge of the
association must be linear, so declare edges with \code{linear()}.
Errors-in-variables correction, information weighting, interactions, nonlinear
shapes, measurement equality, and categorical structural outcomes are outside
this contract: with active constraints, \code{\link{associate}} rejects
\code{eiv_bootstrap} above zero, a \code{reliability} override, information
weighting, and categorical outcomes.
}
\section{Results from a constrained fit}{
The following holds for every edge of the association, including edges that no
constraint names.
\itemize{
\item \code{corrected_effects} and \code{\link{effect_ledger}} give the
constrained coefficient as \code{naive_estimate}. The corrected estimate, its
interval, \code{corrected_se}, \code{corrected_p}, the latent-standardized
columns, and the correction diagnostics are \code{NA}, and
\code{eiv_applicable} is \code{FALSE}.
\item \code{\link{parameter_table}} reports the constrained coefficient with
basis \code{"naive"}; \code{se} and \code{p_value} are \code{NA}.
\item Cross-validated results for the declared model (R-squared, error changes,
the curvature p-value, specification gaps, and out-of-fold predictions) are
\code{NA}. In-sample fitted values use the constrained coefficients.
}
Functions that use the result behave as follows.
\itemize{
\item \code{\link{indirect_effect}} reports naive effects from the constrained
coefficients and requires \code{eiv_bootstrap = 0}.
\item \code{\link{causal_effect}} and \code{\link{causal_indirect_effect}} stop,
so \code{\link{route}} stops when it is given causal edges. Other routing works.
\item \code{\link{evidence_report}} works without causal effects and stops if
any are supplied.
\item \code{\link{contrast}} reruns \code{\link{associate}} with the
constraints on each draw. Parameter IDs ending in \code{:corrected} are
unavailable.
\item \code{\link{group_comparison}} applies the constraints within each group,
including every permutation draw. Equality-linked paths share one value per
group, which may differ between groups; fixed paths have no contrast. Its
permutation p-values are label-randomization diagnostics.
\item \code{\link{marginal_contrast}} refits each bootstrap replicate under the
constraints. A fixed path has no interval.
}
}
\examples{
constraint <- cssem_constraint(equal = list(c("Y~X", "Z~X")), fixed = c("W~X" = 0))
}
