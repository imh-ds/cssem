\name{structural_outcome}
\alias{structural_outcome}
\alias{binary_outcome}
\alias{ordinal_outcome}
\title{Declare a binary or ordinal (logit) structural outcome}
\usage{
structural_outcome(family = c("gaussian", "binomial", "ordinal"),
  link = NULL, levels = NULL)

binary_outcome(levels = c(0, 1))

ordinal_outcome(levels = NULL)
}
\arguments{
  \item{family}{Response family: \code{"gaussian"}, \code{"binomial"}, or \code{"ordinal"}.}
  \item{link}{Response link. Gaussian supports \code{"identity"}; binomial and ordinal support \code{"logit"}.}
  \item{levels}{Optional numeric outcome levels. Binomial levels must be \code{c(0, 1)}. Ordinal levels must be increasing, unique integer values with at least two categories.}
}
\description{
Use these to fit \strong{logit models}: a logistic regression for a yes/no
(0/1) outcome with \code{binary_outcome()}, or a proportional-odds (cumulative
logit) model for an ordered outcome with \code{ordinal_outcome()}. Pass the
result in the named \code{families} argument of \code{specify_structure()} or
\code{cssem_structure()}. Outcomes without a declaration are fitted as
continuous (Gaussian). The family is always declared explicitly; declaring a
column \code{ordinal()} in the measurement model does not change how the
outcome is fitted.
}
\details{
The outcome must be a single observed column kept in its original codes.
Declare it with \code{manifest("column", standardize = FALSE)};
\code{manifest()} standardizes by default, and standardized values are no longer
0/1 or whole numbers. A score built from several items is continuous and cannot
be a binary or ordinal outcome.

Coefficients are log-odds, with standard errors and Wald p-values that treat
the construct scores as fixed. They are not corrected for measurement error.
Predictors may enter as \code{linear()} main effects and \code{A:B}
interactions; other shapes are not available. The indirect-effect, causal and
group-comparison functions fit a categorical outcome as continuous and warn, or
refuse it when the model has an interaction.
}
\value{
A validated \code{cssem_structural_outcome} object.
}
\examples{
\donttest{
survey <- simulate_states(n = 300, seed = 1)
set.seed(2)
a <- as.numeric(scale(rowMeans(survey[paste0("a", 1:4)], na.rm = TRUE)))
survey$bought <- rbinom(300, 1, plogis(a))

model <- specify_measurement(
  A = ordinal("a1", "a2", "a3", "a4"),
  Bought = manifest("bought", standardize = FALSE),
  folds = 3
)
fit <- fit_states(model, survey, seed = 1, iterations = 30,
  diagnostics = FALSE)
structure <- specify_structure(
  Bought ~ linear(A),
  order = c("A", "Bought"),
  families = list(Bought = binary_outcome())
)
association <- associate(fit, structure, structural_repeats = 1, seed = 2)
parameter_table(association)
}
}
\seealso{\code{\link{specify_structure}}, \code{\link{cssem_structure}}}
