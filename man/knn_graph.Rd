\name{knn_graph}
\alias{knn_graph}
\alias{knn_neighbors}
\title{Exact k-Nearest-Neighbour Graphs}
\description{
\code{knn_neighbors()} finds the \code{k} nearest neighbours of every row of
a numeric matrix by exact brute-force search. \code{knn_graph()} turns them
into an undirected simple graph with one vertex per row, for example to fit
a block model to points in an embedding.
}
\usage{
knn_neighbors(x, k = 15L, metric = c("euclidean", "cosine"), nthreads = NULL)

knn_graph(x, k = 15L, mode = c("union", "mutual"),
          metric = c("euclidean", "cosine"), nthreads = NULL)
}
\arguments{
\item{x}{Numeric matrix (or data frame) with one row per point and no
missing or infinite values.}
\item{k}{Number of neighbours per point, between 1 and \code{nrow(x) - 1}.
A point is never its own neighbour.}
\item{mode}{How to symmetrize: \code{"union"} (default) links \code{i} and
\code{j} when either is among the other's \code{k} nearest neighbours;
\code{"mutual"} only when both are.}
\item{metric}{\code{"euclidean"} (default) or \code{"cosine"}, the cosine
distance \eqn{1 - \cos\theta}. Cosine distance needs every row to have
nonzero length.}
\item{nthreads}{Number of threads (\code{NULL} uses
\code{\link{rgraphtool_num_threads}()}). Results do not depend on the thread
count.}
}
\value{
\code{knn_neighbors()} returns a list with \code{index}, an
\code{nrow(x) x k} integer matrix of 1-based neighbour rows ordered from
nearest to farthest, and \code{distance}, the matching distances. Row names
of \code{x} are kept.

\code{knn_graph()} returns an undirected \code{rgraphtool_graph} with
\code{nrow(x)} vertices and no self-loops or parallel edges. Each edge
\code{(i, j)} has \code{i < j}, edges are sorted by \code{i} then \code{j},
and the edge property \code{"distance"} holds the distance between the two
points. Row names of \code{x}, if any, become the vertex property
\code{"name"}.
}
\details{
The search compares every pair of rows, so it takes \eqn{O(N^2 d)} time for
\eqn{N} rows and \eqn{d} columns and \eqn{O(N k)} memory. It is exact, and
practical up to tens of thousands of rows. Ties are broken in favour of the
smaller row index.

The graph depends on \code{k}, \code{mode} and on how \code{x} was built
(scaling, number of components), none of which a block model fitted to the
graph can see. With \code{mode = "union"} vertex degrees are at least
\code{k}; with \code{"mutual"} they are at most \code{k} and some vertices
may be isolated.
}
\examples{
set.seed(1)
x <- rbind(matrix(rnorm(100), 50, 2), matrix(rnorm(100, mean = 6), 50, 2))
nb <- knn_neighbors(x, k = 5)
dim(nb$index)
g <- knn_graph(x, k = 5)
g
head(graph_edge_property(g, "distance"))
}
\seealso{
\code{\link{graph_create}}, \code{\link{minimize_nested_blockmodel_dl}}
}
