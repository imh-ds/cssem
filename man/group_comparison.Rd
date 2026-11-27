\name{group_comparison}
\alias{group_comparison}
\title{Compare declared structural paths between groups}
\usage{
group_comparison(association, group, reference = NULL, permutations = 999L,
  seed = 1L, min_group_size = 20L, level = 0.95)
}
\arguments{
  \item{association}{A \code{cssem_association} result from \code{associate()}.}
  \item{group}{A column name or group vector aligned to the association input.}
  \item{reference}{Optional reference-group label. Defaults to the first
  observed group.}
  \item{permutations}{Number of size-preserving label permutations. Zero
  returns raw contrasts without a p-value.}
  \item{seed}{Integer permutation seed.}
  \item{min_group_size}{Minimum group size used for the small-group warning.}
  \item{level}{Confidence level recorded in result metadata.}
}
\description{
Refits the association's selected structural shapes within groups using the
pooled locked construct scores. Linear and product edges receive scalar,
reference-directed contrasts. Nonlinear edges remain explicitly unavailable
when a single scalar contrast is not defined. Permutation p-values are
label-randomization diagnostics, not causal interaction tests. An unavailable
contrast has \code{NA} for its difference, null interval, and p-value.
}
\section{Constrained associations}{
For an association fitted with an active \code{\link{cssem_constraint}}, the
constraints are applied within each group: each group, observed or permuted, is
solved by constrained least squares on its own rows, using the rows that are
complete for every construct in the structural model.
\itemize{
\item Equality-constrained paths share one value within a group. That value may
differ between groups; nothing is forced to be equal across groups. Linked paths
therefore have identical differences and p-values, and are one comparison rather
than several.
\item A fixed path takes its declared value in every group, including a group
that cannot be solved. Its contrast is unavailable, with no difference or
p-value.
\item Other paths are compared as usual, from the constrained within-group solve.
\item A group with fewer rows than the largest outcome equation's predictors
plus three, or whose constrained system is rank deficient, is unavailable with
that reason. Permutation draws that cannot be solved are left out of the p-value
and null interval.
}
\code{group_effects} and \code{contrasts} then have a \code{constraint} column,
and \code{contrasts} also reports \code{successful_permutations}, the number of
draws used.
}
\value{
An object of class \code{cssem_group_comparison} containing group effects,
reference contrasts, permutation settings, group-size flags, status, and
methodological limitations.
}
\seealso{\code{\link{associate}}, \code{\link{cssem_constraint}},
\code{\link{measurement_invariance}}}
