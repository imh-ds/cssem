\name{parameter_table}
\alias{parameter_table}
\title{Extract a stable CS-SEM parameter or effect table}
\usage{
parameter_table(x, ...)
}
\arguments{
  \item{x}{A fitted CS-SEM result object.}
  \item{...}{Additional arguments reserved for methods.}
}
\description{
Returns a data frame with estimates, their reporting basis and units, sample
size, uncertainty method, and an explicit availability reason. Measurement
fits expose encoder parameters; structural and effect objects expose the
reported edge or effect table. Categorical structural coefficients include
likelihood-based standard errors, Wald intervals and two-sided Wald z
\code{p_value}s in family-appropriate units; like the interval, the test
conditions on the locked scores and does not carry measurement uncertainty. For errors-in-variables corrected structural edges, \code{se} and
\code{p_value} come from the \code{eiv_bootstrap} draws of
\code{\link{associate}} and are \code{NA} otherwise; \code{p_value} is
\code{NA} for every other kind of row. For an association fitted with an active
\code{\link{cssem_constraint}}, each structural edge reports its constrained
coefficient with basis \code{"naive"}, and \code{se} and \code{p_value} are
\code{NA}. Missing standard errors and intervals remain missing rather than
being inferred from marginal intervals.
}
\value{
A data frame with stable estimate and availability columns.
}
\seealso{\code{\link{effect_ledger}}, \code{\link{construct_card}}}
