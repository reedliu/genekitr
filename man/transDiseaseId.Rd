\name{transDiseaseId}
\alias{transDiseaseId}
\title{Convert disease identifiers using MONDO equivalences}
\usage{transDiseaseId(id, to = "DOID")}
\arguments{
\item{id}{Character vector of prefixed identifiers with a colon or underscore.}
\item{to}{One of DOID, MONDO, EFO, MESH, ICD10CM or ICD9.}
}
\description{Offline mapping using explicit equivalentTo annotations from
Mondo Disease Ontology, release 2026-12-01, \url{https://mondo.monarchinitiative.org/}.
Specify the ICD edition. Bare codes and broader mappings are not inferred.}
\value{One row per input with original and normalized IDs, MONDO intermediate,
target, status and release. Unknown, ambiguous or unavailable equivalents
return missing targets.}
\examples{transDiseaseId(c("MONDO_0001056", "ICD10CM:C16", "EFO:0000305"))}
