\name{metaCohort}
\alias{metaCohort}
\title{Pool paired expression differences for one gene and tissue}
\usage{metaCohort(x)}
\arguments{\item{x}{One gene and tissue returned by genCohort.}}
\description{Excludes discovery and unavailable rows. Assumes independent
studies with comparable log2 measurements. DerSimonian-Laird random effects
with modified Hartung-Knapp confidence interval (variance multiplier at least
one). Study SE is the sample SD of paired differences divided by the square
root of pair count. Heterogeneity estimates are uncertain with few studies.}
\value{A summary with contributing and omitted studies, pooled effect,
95 percent interval, Cochran Q, I squared in percent and tau squared.}
\examples{
\dontrun{
metaCohort(genCohort("INHBA", discovery = "GSE19826"))
}
}
