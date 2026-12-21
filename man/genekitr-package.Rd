\name{genekitr-package}
\alias{genekitr}
\alias{genekitr-package}
\docType{package}
\title{Genekitr 2.0 workflows}
\description{
Convert and audit gene identifiers, analyze bulk or single-cell results,
score pathways by sample, and review candidate evidence across public
assays and studies. Use the task index to find a starting function and its
example.
}
\section{Basic workflows}{
\describe{
  \item{Look up and convert IDs}{Use \code{\link{genInfo}()} to look up
    a gene and \code{\link{transId}()} to convert identifiers.}
  \item{Look up public measurements}{Use \code{\link{genExpr}()} and
    \code{\link{genProt}()} to review available expression or protein data.}
  \item{Analyze pathways}{Use \code{\link{genORA}()} with selected genes and
    an eligible background, or \code{\link{genGSEA}()} with ranked genes.}
  \item{Plot and export}{Use \code{\link{plotEnrich}()} or
    \code{\link{plotGSEA}()} for figures and \code{\link{exportXlsx}()}
    to save results.}
}
}
\section{Pro workflows}{
\describe{
  \item{Audit identifiers}{Use \code{\link{auditId}()} to inspect
    competing mappings or \code{\link{genInfo}(history = TRUE)} to trace
    retired NCBI Gene IDs.}
  \item{Compare and simplify enrichment}{Use \code{\link{checkEnrich}()}
    to check input coverage, \code{\link{compareORA}()} or
    \code{\link{compareGSEA}()} to compare groups, and
    \code{\link{exportEnrich}()} to save the comparison for reuse.
    Follow \code{\link{simplifyEnrich}()} with \code{\link{viewGO}()} to
    review grouped terms.}
  \item{Analyze sample-level data}{Use \code{\link{cellBulk}()},
    \code{\link{cellDE}()} and \code{\link{cellEnrich}()} for pseudobulk
    workflows or \code{\link{pathwayScore}()} to score pathways by sample.}
  \item{Review candidate evidence}{Use \code{\link{genContext}()} for
    source-linked evidence, \code{\link{genCohort}()} or
    \code{\link{genPrioritize}()} for paired cohort evidence, and
    \code{\link{genVariant}()} or \code{\link{genStructure}()} for
    variant and protein structure evidence.}
  \item{Compare assays within a study}{Use \code{\link{listStudies}()}
    to discover cohort codes, \code{\link{genProt}()} for matched CPTAC RNA
    and protein, or \code{\link{genMut}()} to align TCGA mutations with
    available RNA, methylation and copy-number measurements.}
  \item{Follow up a locus or a regulator}{Use \code{\link{genGwas}()},
    \code{\link{genQtl}()} and \code{\link{genColoc}()} for reported
    associations, or \code{\link{genBind}()} and \code{\link{genReg}()}
    for binding and perturbation evidence.}
  \item{Link evidence in figures}{Use \code{\link{plotPanel}()} for linked
    panels and \code{\link{plotPathway}()} for pathways across genes and samples.}
}
}
\section{Start here}{
The \href{https://github.com/reedliu/genekitr/tree/v2.0.0#quick-start}{quick start}
includes an offline ORA, a dot plot and an Excel export. Run
\code{help(package = "genekitr")} for the complete topic list and
\code{news(package = "genekitr")} for the release notes.
}
\seealso{\href{https://reedliu.github.io/genekitr/}{Genekitr 2.0 workflow guides}}
\keyword{package}
