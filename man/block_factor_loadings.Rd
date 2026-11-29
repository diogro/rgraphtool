\name{block_factor_loadings}
\alias{block_factor_loadings}
\title{Posterior loadings of items on their block's factor}
\description{
Summarizes the item loadings of a block-factor posterior for a given
partition of the items: how strongly each item follows the latent factor of
its block, per layer.
}
\usage{
block_factor_loadings(x, labels = NULL, chains = NULL, reference = NULL)
}
\arguments{
  \item{x}{A \code{block_factor_posterior}.}
  \item{labels}{Partition of the items to report on (one label per item,
    \code{NA} for items to leave out). Default: the consensus partition of
    the first chain.}
  \item{chains}{Chains to average over (default: all).}
  \item{reference}{Optional numeric matrix, items x layers (or a vector for
    one layer): the loadings of each block and layer are oriented to
    correlate positively with it.}
}
\details{
The sampler keeps the loadings of every kept sweep, but blocks are
relabelled between sweeps, an item can sit in another block for a while, and
a factor and all its loadings can change sign together. So for every kept
sweep and every block of \code{labels}, the sampled block holding most of
the block's items stands for it. An item in that sampled block contributes
its loading, with the sign of the factor aligned between sweeps; an item
outside it contributes zero, since in that sweep it does not follow the
block's factor. Averages run over all kept sweeps of the chosen chains.

The sign of a factor is arbitrary, so the signs within a block and layer are
only meaningful relative to each other. With \code{reference}, each block
and layer is oriented to correlate positively with it.
}
\value{
A list of items x layers matrices: \code{loading} (posterior mean of the
signed loading), \code{loading_sq} (posterior mean of the squared loading,
the share of the item's variance that the block's factor explains),
\code{active} (share of kept sweeps in which the item was in the sampled
block standing for its block with a non-zero loading in that layer: with
layers and a spike, the posterior probability that the item follows the
block's factor in the layer), and the vector \code{membership} (share of kept sweeps in which the item was in the
sampled block standing for its block). Items with \code{NA} labels, or alone
in their block, are \code{NA}.
}
\seealso{\code{\link{sample_block_factor}}}
\examples{
set.seed(1)
f <- rnorm(60)
Z <- rbind(t(replicate(8, 0.8 * f + 0.6 * rnorm(60))), matrix(rnorm(4 * 60), 4))
post <- sample_block_factor(Z, levels = 1L, sweeps = 60L, burnin = 30L)
round(block_factor_loadings(post)$loading_sq[, 1], 2)
}
