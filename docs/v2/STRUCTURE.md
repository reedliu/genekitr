# Where does a protein have structural evidence?

Read `A319V` as a change from A to V at position 319 of a protein. The letters are amino acid codes. This page shows how to identify the protein, locate the change on a model, and trace the record back to its database.

The examples query public databases. The observations below were checked on 15 December 2026 and can change with new releases.

| Starting point | First step | Check before interpreting |
|---|---|---|
| Gene symbol | `genInfo("UAP1L1", fields = "all")` | Species, UniProt accession and the attribution in the summary |
| Protein accession | `genStructure("Q3KQV9")` | Selected model and sequence length |
| Human rsID | `genVariant("rs1122444")` | GRCh38 alleles, transcripts and isoforms |
| Cohort question | `genVariant("rs429358", phewas = TRUE)` | Assembly, effect allele and reporting coverage for each cohort |

## What do we know about UAP1L1?

```r
library(genekitr)
gene <- genInfo("UAP1L1", fields = "all")
gene[c("symbol", "entrezid", "uniprot", "summary")]
```

The human record maps to Q3KQV9. If the RefSeq summary is missing, the human and mouse tables can supply an Alliance description distributed by NCBI Gene. Keep the attribution and the word *predicted* when reporting it. Use `genProt()` for measured protein abundance.

Start with a single gene and species. For an ambiguous gene, supply a UniProt accession from the reported matches.

```r
library(genekitr)
x <- genStructure("UAP1L1")
mouse <- genStructure("Uap1l1", org = "mm")
x$sources
x$models
x$structure
x$domain
x$sites
p <- plotStructure(x)
ggplot2::ggsave("UAP1L1.pdf", p, width = 10, height = 6)
if (requireNamespace("plotly", quietly = TRUE)) plotStructure(x, "3D")
```

![UAP1L1 confidence and annotations](UAP1L1.png)

> **Read model confidence and clinical evidence separately.** Confidence describes how sure a structure model is about that part of the protein. Evidence about a variant comes from other records. Match the protein and position first, then read the database record for that variant.

For human Q3KQV9, the [8QH2](https://www.rcsb.org/structure/8QH2) chain A mapping covers UniProt residues 58 through 507. Other parts of the construct map to a different protein. Check experimental coordinates before interpreting a specific residue. The InterPro tracks include family and superfamily annotations. For evidence codes on individual sites inspect x$features.

The 3D alpha-carbon trace uses a sequence-matched [AlphaFold prediction](https://alphafold.ebi.ac.uk/entry/Q3KQV9). Orange through dark blue indicates increasing local confidence with cutoffs at 50, 70 and 90. The figure reports the mean from the coordinate file. The model list reports the API value. Neither establishes catalytic activity.

UniProt and EBI receive the protein accession. Complete queries are cached locally. Use genStructure("Q3KQV9", refresh = TRUE) to update, and saveRDS(x, "UAP1L1.rds") to preserve the exact annotations. Check source status if a track is missing.

## Where are the reported variants?

```r
x <- genStructure("UAP1L1", variants = c("rs7037849", "P373S"))
x$variants
if (requireNamespace("plotly", quietly = TRUE)) plotStructure(x, "3D")
ggplot2::ggsave("variants.pdf", plotStructure(x), width = 10, height = 6)
```

![A319V and P373S on the human UAP1L1 sequence](UAP1L1-variants.png)

The red markers identify UniProt substitutions. In `x$variants`, inspect `status` first. A `reference_mismatch` means the annotated amino acid failed the sequence check. A `not_in_uniprot` result leaves the input visible for follow-up. Both are excluded from the variant markers.

Only mapped UniProt natural substitutions appear in the figure. Check status for unmatched inputs. A single rsID can have several alternate alleles and transcript positions. For example, Q3KQV9 includes A319V for rs7037849. An alternate transcript can number that site 196. The pLDDT column describes local model confidence. PDB ranges indicate sequence overlap only. Neither establishes a clinical effect.

## Does a clinical record refer to the same allele?

```r
x <- genVariant("rs1122444", protein = "Q3KQV9")
x$alleles
x$transcripts
x$clinvar
x$protein$transcript_matches
plotStructure(x$protein)
x$sources
saveRDS(x, "rs1122444.rds")
```

For rs1122444, compare P250S on ENST00000360271 (Q3KQV9-2) with P373S on ENST00000409858 (Q3KQV9-1). Only P373S matches the displayed sequence. [ClinVar VCV002225603.2](https://www.ncbi.nlm.nih.gov/clinvar/variation/2225603/) reported uncertain significance from one submitter with no specific condition. A high pLDDT at residue 373 cannot resolve that uncertainty.

## What changes if I choose another allele?

```r
all_bases <- genVariant("rs7037849")
all_bases$alleles
one <- genVariant("rs7037849", alt = "T", protein = "Q3KQV9")
one$protein$transcript_matches
```

Choose `alt` from the forward-strand DNA bases in the first table. A, G and T give A319D, A319G and A319V on ENST00000409858. Only A319V matched the UniProt natural variant record in this example. A missing ClinVar link (`no_links`) leaves clinical significance unresolved. For `incomplete`, check the source URL and retry.

## How much of the cohort result can I use?

```r
y <- genVariant("rs429358", phewas = TRUE)
table(y$clinvar$status)
subset(y$clinvar, status == "matched")
attr(y$phewas, "queries")
```

Six of seven linked ClinVar records described haplotypes. Only one matched the individual substitution. For UK Biobank SAIGE, 1,212 of 1,403 phenotypes were reportable after source flags. FinnGen R13 supplied numerical P values for 559 of 2,754 phenotypes. Missing P values do not imply a negative association. Review the source flags and decide how to handle multiple testing before selecting traits.

Only matched single nucleotide substitutions receive ClinVar germline classifications. Check the review status, evaluation date and conditions. The PheWAS table retains all returned alleles for the rsID and each source assembly. Use alt = "T" to narrow the transcript and clinical lookup, leaving PheWAS separate.
