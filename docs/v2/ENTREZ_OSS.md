# V2 gene annotations

## Use the shared staging annotation

The monthly workflow publishes one release for `genInfo()` and `transId()`
covering human, mouse, rat, and zebrafish. In a V2 development session, set
the staging URL once and use the usual function arguments.

```r
options(genekitr.annotation_manifest_url = paste0(
  "https://genekitr-china.oss-accelerate.aliyuncs.com/",
  "info/gene/v2/staging/genes/latest.json"
))
converted <- transId(c("TP53", "P04637"), transTo = "entrez")
genes <- genInfo(converted$entrezid)
identical(attr(converted, "annotation_version"), attr(genes, "annotation_version"))
```

The package verifies both downloaded files by SHA-256 and uses the same
cached release in both functions. If a refresh is unavailable, an existing
verified copy is reused. The English message identifies the date and version
actually used. `annotation_version` also records the full checksums.

The shared staging schema contains gene names, aliases, coordinates, and cross-references.
The additional catalog covers the other 313 organisms and strains listed in
`ensOrg_name`. The package downloads one file per requested organism and uses
it in both functions. The initial files preserve their 2024-10-16 source
snapshot date. ID types and fields depend on the organism's annotations.
Human hg19 uses its dedicated legacy annotation.

## Human SNP annotation

`annotateSnp()` queries Ensembl VEP for human GRCh38 rsIDs in batches and can use
dbSNP to resolve merged IDs. The results retain individual transcript
consequences and the Ensembl release. The function caches responses locally.

```r
annotateSnp(c("rs429358", "rs630496"))
```
