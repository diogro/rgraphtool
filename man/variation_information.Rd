\name{variation_information}
\alias{variation_information}
\alias{mutual_information}
\alias{reduced_mutual_information}
\alias{rand_index}
\alias{split_join_distance}
\alias{contingency_graph}
\title{Compare two partitions of the same items}
\usage{
variation_information(x, y, norm = FALSE)
mutual_information(x, y, norm = FALSE, adjusted = FALSE,
  avg_method = c("arithmetic", "min", "max", "geometric"))
reduced_mutual_information(x, y, norm = FALSE,
  norm_method = c("asymmetric", "symmetric"))
rand_index(x, y, adjusted = FALSE)
split_join_distance(x, y, norm = FALSE)
contingency_graph(x, y)
}
\arguments{
  \item{x, y}{Group labels of the same items, as two vectors of equal length:
  integers, whole numbers, strings or factors. The labels are arbitrary: they
  need not be \code{1..B}, may have gaps or be negative, and the two vectors
  may use different labels. A missing label (\code{NA}) is an error.}
  \item{norm}{If \code{TRUE}, return the normalized value (see Details).
  \code{mutual_information()} ignores it when \code{adjusted = TRUE}.}
  \item{adjusted}{For \code{mutual_information()}, return the adjusted mutual
  information. For \code{rand_index()}, return the adjusted Rand index of
  Hubert and Arabie (ARI) instead of the plain Rand index.}
  \item{avg_method}{The average of the two entropies that normalizes the
  adjusted mutual information. Used only when \code{adjusted = TRUE}.}
  \item{norm_method}{The pseudo-normalization of the reduced mutual
  information. Used only when \code{norm = TRUE}.}
}
\description{
Similarity and distance measures between two partitions, computed from their
contingency table. These are the R counterparts of graph-tool 4.2's
\code{variation_information()}, \code{mutual_information()},
\code{reduced_mutual_information()}, \code{rand_index()},
\code{split_join_distance()} and \code{contingency_graph()}, and return the
same values.
}
\details{
Let \eqn{m_{rs}} be the number of items in group \eqn{r} of \code{x} and group
\eqn{s} of \code{y} (the contingency table), \eqn{n_r = \sum_s m_{rs}} and
\eqn{n'_s = \sum_r m_{rs}} the group sizes, and \eqn{N} the number of items.
Logarithms are natural. Only the nonzero cells of the table are stored, so
the cost is linear in \eqn{N} whatever the number of groups (except for the
adjusted mutual information, see below).

\strong{Variation of information} (Meila 2003), a metric on partitions:
\deqn{VI(x, y) = -\frac{1}{N}\sum_{rs} m_{rs}\left[\ln\frac{m_{rs}}{n_r} +
\ln\frac{m_{rs}}{n'_s}\right] = H_x + H_y - 2\,MI(x, y).}{VI(x, y) = -(1/N)
sum_rs m_rs [ln(m_rs / n_r) + ln(m_rs / n'_s)] = H_x + H_y - 2 MI(x, y).}
With \code{norm = TRUE} it is divided by its largest value \eqn{\ln N}.

\strong{Mutual information}:
\deqn{MI(x, y) = \frac{1}{N}\sum_{rs} m_{rs}\ln\frac{N m_{rs}}{n_r n'_s}.}{MI(x,
y) = (1/N) sum_rs m_rs ln(N m_rs / (n_r n'_s)).}
With \code{norm = TRUE} it is divided by \eqn{(H_x + H_y)/2}, where
\eqn{H_x = -\sum_r (n_r/N)\ln(n_r/N)} is the entropy of \code{x}. With
\code{adjusted = TRUE} the result is the adjusted mutual information (Vinh,
Epps and Bailey 2009),
\deqn{AMI(x, y) = \frac{MI(x, y) - E[MI]}{\mathrm{avg}(H_x, H_y) -
E[MI]},}{AMI(x, y) = (MI(x, y) - E[MI]) / (avg(H_x, H_y) - E[MI]),}
where \eqn{E[MI]} is the mean of the mutual information when the items of one
partition are permuted at random (a sum of hypergeometric terms over all pairs
of groups), and \code{avg} is the minimum, maximum, arithmetic or geometric
mean chosen by \code{avg_method}. As in graph-tool, a denominator smaller than
machine epsilon is replaced by machine epsilon. \eqn{E[MI]} takes time
proportional to \eqn{\sum \min(a, b)} over the pairs of distinct group sizes
\eqn{a} of \code{x} and \eqn{b} of \code{y}, which is at most of order
\eqn{N^{3/2}}.

\strong{Reduced mutual information} (Newman, Cantwell and Young 2020), which
subtracts from the mutual information the cost of transmitting the contingency
table:
\deqn{RMI(x, y) = \frac{1}{N}\left[\ln\frac{N!\prod_{rs} m_{rs}!}{\prod_r n_r!
\prod_s n'_s!} - \ln\Omega(n, n')\right],}{RMI(x, y) = (1/N) [ln(N! prod_rs
m_rs! / (prod_r n_r! prod_s n'_s!)) - ln Omega(n, n')],}
where \eqn{\Omega(n, n')} is the number of contingency tables with the given
row and column sums, in the closed-form approximation of that paper. With
\code{norm = TRUE} it is divided by \eqn{RMI(x, x)} (\code{"asymmetric"}) or
by \eqn{[RMI(x, x) + RMI(y, y)]/2} (\code{"symmetric"}), so that identical
partitions give one. The RMI can be negative, and the pseudo-normalized value
can exceed one for different partitions: these are properties of the measure.

\strong{Rand index} (Rand 1971), the fraction of the \eqn{N(N-1)/2} pairs of
items on which the partitions agree (together in both, or apart in both):
\deqn{RI(x, y) = 1 - \frac{\sum_r {n_r \choose 2} + \sum_s {n'_s \choose 2} -
2\sum_{rs} {m_{rs} \choose 2}}{{N \choose 2}}.}{RI(x, y) = 1 - [sum_r C(n_r,
2) + sum_s C(n'_s, 2) - 2 sum_rs C(m_rs, 2)] / C(N, 2).}
It lies in \eqn{[0, 1]} and is close to one for any two partitions with many
groups. With \code{adjusted = TRUE} the result is the \strong{adjusted Rand
index} (Hubert and Arabie 1985), which subtracts the value expected for random
partitions with the same group sizes:
\deqn{ARI(x, y) = \frac{\sum_{rs}{m_{rs} \choose 2} - E}{\frac{1}{2}\left[
\sum_r {n_r \choose 2} + \sum_s {n'_s \choose 2}\right] - E}, \qquad
E = \frac{\sum_r {n_r \choose 2}\sum_s {n'_s \choose 2}}{{N \choose
2}}.}{ARI(x, y) = (sum_rs C(m_rs, 2) - E) / ([sum_r C(n_r, 2) + sum_s C(n'_s,
2)] / 2 - E), E = sum_r C(n_r, 2) sum_s C(n'_s, 2) / C(N, 2).}
It is zero on average for unrelated partitions, one for identical partitions,
and can be negative. This is the index that \code{mclust::adjustedRandIndex()}
and \code{igraph::compare(method = "adjusted.rand")} return. The default,
\code{adjusted = FALSE}, is the plain index.

\strong{Split-join distance} (van Dongen 2000), the number of items to move
to turn one partition into the other when groups may only be split or joined:
\deqn{d(x, y) = 2N - \sum_r \max_s m_{rs} - \sum_s \max_r m_{rs}.}{d(x, y) =
2N - sum_r max_s m_rs - sum_s max_r m_rs.}
With \code{norm = TRUE} it is divided by \eqn{2N}, which bounds it. graph-tool
has no normalized version.

\strong{Degenerate cases.} The values are those of graph-tool. Without items,
the variation of information and the (reduced) mutual information are
\code{NaN}, both Rand indices are one and the split-join distance is zero.
The normalized variation of information of a single item is \code{NaN}
(\eqn{\ln N = 0}). When both partitions have a single group the normalized
mutual information is \code{NaN} (no entropy), the adjusted mutual
information is zero, and both Rand indices are one. The pseudo-normalized
reduced mutual information is \code{NaN} when its denominator is zero (for
\code{"asymmetric"}, when \code{x} has a single group), where graph-tool
raises a division error. When one partition is a single group or all
singletons and the other is not, the adjusted mutual information is zero
divided by zero up to rounding, and its value is not meaningful.

Differences from graph-tool: graph-tool ignores the items labelled \code{-1}
in the three information measures. Here \code{-1} is a label like any other
and \code{NA} is an error: drop the items to ignore from both vectors.

\code{contingency_graph()} returns the contingency table as a bipartite graph
with one vertex per group of \code{x}, then one per group of \code{y}, both
in order of first appearance, and an edge for every nonzero \eqn{m_{rs}}.
}
\value{
A single number, except \code{contingency_graph()}, which returns an
undirected \code{rgraphtool_graph} with the vertex properties \code{label}
(the group label) and \code{partition} (\code{FALSE} for the groups of
\code{x}, \code{TRUE} for those of \code{y}), and the edge property
\code{mrs} (the number of items in both groups).
}
\references{
Meila, M. (2003). Comparing clusterings by the variation of information. In
\emph{Learning Theory and Kernel Machines}, 173-187. Springer.
doi:10.1007/978-3-540-45167-9_14

Vinh, N. X., Epps, J. and Bailey, J. (2009). Information theoretic measures
for clusterings comparison: is a correction for chance necessary?
\emph{Proceedings of the 26th International Conference on Machine Learning},
1073-1080. doi:10.1145/1553374.1553511

Newman, M. E. J., Cantwell, G. T. and Young, J.-G. (2020). Improved mutual
information measure for clustering, classification, and community detection.
\emph{Physical Review E} 101, 042304. doi:10.1103/PhysRevE.101.042304

Rand, W. M. (1971). Objective criteria for the evaluation of clustering
methods. \emph{Journal of the American Statistical Association} 66, 846-850.
doi:10.1080/01621459.1971.10482356

Hubert, L. and Arabie, P. (1985). Comparing partitions. \emph{Journal of
Classification} 2, 193-218. doi:10.1007/BF01908075

van Dongen, S. (2000). Performance criteria for graph clustering and Markov
cluster experiments. Technical Report INS-R0012, Centrum voor Wiskunde en
Informatica.
}
\seealso{\code{\link{partition_overlap}}, \code{\link{partition_overlap_center}},
\code{\link{align_partition_labels}}}
\examples{
set.seed(42)
x <- sample(10, 1000, replace = TRUE)
y <- x
y[1:200] <- sample(10, 200, replace = TRUE)   # y: x with 20\% of the items moved
z <- sample(10, 1000, replace = TRUE)         # unrelated to x

variation_information(x, y)
variation_information(x, y, norm = TRUE)

mutual_information(x, y)
mutual_information(x, y, norm = TRUE)
mutual_information(x, y, adjusted = TRUE)
mutual_information(x, z, adjusted = TRUE)     # close to zero

reduced_mutual_information(x, y)
reduced_mutual_information(x, y, norm = TRUE)

rand_index(x, y)
rand_index(x, y, adjusted = TRUE)
rand_index(x, z)                              # high for unrelated partitions
rand_index(x, z, adjusted = TRUE)             # close to zero

split_join_distance(c(1, 1, 1, 2, 2, 2), c(1, 1, 2, 2, 3, 3))

# labels are arbitrary
rand_index(letters[x], y + 100L, adjusted = TRUE)

g <- contingency_graph(c("a", "a", "b", "b", "b"), c(1, 2, 2, 2, 2))
cbind(graph_edges(g), mrs = graph_edge_property(g, "mrs"))
graph_vertex_property(g, "label")
}
