\name{plotGSEACompare}
\alias{plotGSEACompare}
\title{Plot pathway enrichment across groups}
\usage{
plotGSEACompare(
  fit,
  terms = NULL,
  groups = NULL,
  type = c("nes", "leading_edge"),
  genes = NULL
)
}
\arguments{
\item{fit}{A result from \code{compareGSEA()}.}

\item{terms}{Pathway IDs in row order. The NES view defaults to up to ten
terms ordered by their smallest adjusted P value. Supply one term for the
leading-edge view.}

\item{groups}{Group names in column order. Defaults to all fitted groups.}

\item{type}{Use \code{"nes"} for stored normalized enrichment scores or
\code{"leading_edge"} for gene membership in a selected term.}

\item{genes}{Optional gene IDs for the leading-edge view. By default the
plot shows up to 15 genes found in at least one selected group's leading
edge, including both shared and group-specific patterns when available.}
}
\value{
An editable ggplot. Tile data retain the source values and status.
The NES view marks significance as recorded by \code{compareGSEA()}.
The leading-edge view distinguishes genes outside a group's ranking and
terms without a test result.
}
\description{
Plot pathway enrichment across groups using a saved grouped GSEA result.
}
\seealso{
\code{compareGSEA()}, \code{pathwayGenes()}
}
