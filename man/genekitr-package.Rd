\name{genekitr-package}
\alias{genekitr}
\alias{genekitr-package}
\docType{package}
\title{Genekitr 2.0 workflows}
\description{
Convert gene identifiers, analyze pathways, and review gene-level evidence
from public datasets. Use the task index to find a starting function and its
examples.
}
\section{Choose a workflow}{
\describe{
  \item{Map identifiers}{Use \code{\link{transId}()} to convert identifiers,
    \code{\link{genInfo}()} to look up a gene, and \code{\link{auditId}()}
    to review mappings against a fixed reference.}
  \item{Analyze pathways}{Use \code{\link{genORA}()} with selected genes and a
    tested background, or \code{\link{genGSEA}()} with a ranked gene list.
    Use \code{\link{compareORA}()} or \code{\link{compareGSEA}()} to compare
    groups.}
  \item{Review results}{Use \code{\link{plotEnrich}()} or
    \code{\link{plotGSEA}()} for figures. Group related terms with
    \code{\link{simplifyEnrich}()} and inspect original GO terms with
    \code{\link{viewGO}()}. Write tables with \code{\link{exportXlsx}()}.}
  \item{Review candidate evidence}{Use \code{\link{genContext}()} for
    source-linked evidence, \code{\link{genCohort}()} for paired expression
    across cohorts, and \code{\link{genVariant}()} for variant evidence.}
  \item{Analyze sample-level data}{Use \code{\link{cellBulk}()} and
    \code{\link{cellDE}()} for pseudobulk workflows or
    \code{\link{pathwayScore}()} to score pathways by sample.}
}
}
\section{Start here}{
The \href{https://github.com/reedliu/genekitr/tree/v2.0.0#quick-start}{quick start}
includes an offline ORA, a dot plot and an Excel export. Run
\code{help(package = "genekitr")} for the complete topic list and
\code{news(package = "genekitr")} for the release notes.
}
\seealso{\href{https://github.com/reedliu/genekitr/tree/v2.0.0/docs/v2}{Genekitr 2.0 workflow guides}}
\keyword{package}
