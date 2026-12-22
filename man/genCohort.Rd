\name{genCohort}
\alias{genCohort}
\alias{plotCohort}
\title{Compare expression across paired GEO cancer cohorts}
\usage{
genCohort(gene = NULL, tissue = NULL, discovery = NULL, exclude = NULL)
plotCohort(x)
}
\arguments{
\item{gene}{Human symbols or Entrez IDs. Omit to list the offline panel.}
\item{tissue}{One of stomach, pancreas, breast, liver, lung or kidney. A discovery study sets this automatically.}
\item{discovery}{Optional GSE accession in the panel.}
\item{exclude}{Additional GSE or GSM accessions to remove entire cohorts.}
\item{x}{A gene-level result from genCohort.}
}
\description{Compare paired tumor minus non-tumor expression in a frozen GEO panel (2026-12-12).}
\details{The highest mean probe per Entrez ID was fitted with a patient effect and limma eBayes. BH adjustment covers all tested genes per study. Concordance requires the same sign with both adjusted P values below 0.05. Different accessions cannot establish patient independence. Check histology and sample preparation before interpreting results. Listing cohorts works offline. The first gene query downloads and verifies a fixed 7.8 MB reference, then saves it in the Genekitr cache for offline reuse.}
\value{A data frame with samples and excluded studies in attributes samples and excluded. The plot returns an editable ggplot.}
\examples{
genCohort(tissue = "stomach")
\dontrun{
x <- genCohort("INHBA", discovery = "GSE19826")
plotCohort(x)
}
}
