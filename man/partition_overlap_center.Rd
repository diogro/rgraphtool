\name{partition_overlap_center}
\alias{partition_overlap_center}
\alias{nested_partition_overlap_center}
\title{Maximum-overlap centre of a set of partitions}
\usage{
partition_overlap_center(partitions, init = NULL, return_partitions = FALSE)
nested_partition_overlap_center(partitions, init = NULL,
  return_partitions = FALSE)
}
\arguments{
  \item{partitions}{A list of partitions of the same items. For
  \code{partition_overlap_center()}, integer label vectors (1-based) of equal
  length, with \code{NA} for an item absent from a partition. For
  \code{nested_partition_overlap_center()}, each partition is a list of label
  vectors, one per level, where level \eqn{l + 1} labels the groups of level
  \eqn{l}.}
  \item{init}{Optional initial centre, in the format of one partition. By
  default all items start in one group.}
  \item{return_partitions}{If \code{TRUE}, also return the partitions
  relabelled to match the centre.}
}
\description{
Finds a partition with the largest total overlap with a set of partitions,
and the fraction of item labels that disagree with it. These are the R
counterparts of graph-tool 4.2's \code{partition_overlap_center()} and
\code{nested_partition_overlap_center()}.
}
\details{
The centre \eqn{\hat b} of the partitions \eqn{b^{(1)}, \dots, b^{(M)}}
solves the double maximization
\deqn{\hat b_i = \mathop{\mathrm{argmax}}_r \sum_m \delta_{\mu_m(b^{(m)}_i),
r}, \qquad \mu_m = \mathop{\mathrm{argmax}}_\mu \sum_r m^{(m)}_{r,
\mu(r)},}{b^_i = argmax_r sum_m delta(mu_m(b^(m)_i), r), mu_m = argmax_mu
sum_r m^(m)_(r, mu(r)),}
where \eqn{\mu_m} is a one-to-one relabelling of the groups of partition
\eqn{m} and \eqn{m^{(m)}_{rs}} is its contingency table with the centre. The
two steps are iterated until the centre stops changing: every partition is
aligned with the centre (as \code{\link{align_partition_labels}} does), and
every item takes its most common label. The result is a local optimum that
can depend on \code{init}.

The uncertainty is
\deqn{r = 1 - \frac{1}{NM}\sum_i\sum_m \delta_{\mu_m(b^{(m)}_i), \hat
b_i},}{r = 1 - (1/(N M)) sum_i sum_m delta(mu_m(b^(m)_i), b^_i),}
the mean fraction of the partitions that disagree with the centre on an item.
Absent items are left out of the counts. For nested partitions the same is
done at every level, and the levels are combined with weights \eqn{N_l - 1},
where \eqn{N_l} is the number of items (groups of the level below) at level
\eqn{l}.

The group labels of the centre are arbitrary, and need not be those that
graph-tool returns for the same partitions: compare centres as partitions,
for instance with \code{\link{rand_index}}.
}
\value{
A list with \code{center} (an integer label vector, or a list of them for
nested partitions), \code{uncertainty} (a number in \eqn{[0, 1]}) and, if
\code{return_partitions = TRUE}, \code{partitions} (the relabelled
partitions).
}
\references{
Peixoto, T. P. (2021). Revealing consensus and dissensus between network
partitions. \emph{Physical Review X} 11, 021003.
doi:10.1103/PhysRevX.11.021003
}
\seealso{\code{\link{partition_overlap}}, \code{\link{partition_mode_state}}
for a model-based consensus with per-item marginals,
\code{\link{variation_information}}}
\examples{
set.seed(1)
x <- c(6, 6, 3, 1, 2, 1, 2, 1, 1, 1, 1)
bs <- lapply(1:100, function(m) {
  y <- x
  y[sample(length(y), 1)] <- sample(5, 1)   # one item moved
  sample(6)[y]                              # labels shuffled
})
res <- partition_overlap_center(bs)
res$uncertainty
align_partition_labels(res$center, x)

# nested partitions: items in 4 groups, and the groups in 2
nx <- list(rep(1:4, each = 5), c(1, 1, 2, 2))
nbs <- lapply(1:50, function(m) {
  y <- nx
  y[[1]][sample(20, 1)] <- sample(4, 1)
  y
})
nres <- nested_partition_overlap_center(nbs)
nres$center
nres$uncertainty
}
