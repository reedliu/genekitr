test_that("clinical evidence is gated by allele and record type", {
  v <- list(id="rs1",assembly_name="GRCh38",seq_region_name="9",strand=1,start=101,end=101,
            allele_string="C/A/T",colocated_variants=list(list(id="rs1",start=101,
            seq_region_name="9",var_synonyms=list(ClinVar=list("VCV000001","VCV000002")))))
  a <- list(accession="VCV000001",obj_type="single nucleotide variant",
            variation_set=list(list(canonical_spdi="NC_000009.12:100:C:T",
              variation_xrefs=list(list(db_source="dbSNP",db_id="1")))),
            germline_classification=list(description="Uncertain significance"))
  b <- a
  b$obj_type <- "Haplotype"
  b$accession <- "VCV000002"
  fetch <- function(url) as.character(jsonlite::toJSON(if(grepl("ensembl",url)) list(v)
    else list(result=list("1"=a,"2"=b)),auto_unbox=TRUE))
  z <- variantQuery("rs1",fetch=fetch)
  expect_equal(z$clinvar$status,c("matched","excluded_record_type"))
  expect_true(is.na(z$clinvar$classification[2]))
  expect_true(all(is.na(variantQuery("rs1","A",fetch)$clinvar$classification)))
  expect_error(variantQuery("rs1","G",fetch),"Available")
  expect_error(genVariant("not an rsID"),"rsID")
  v$strand <- -1
  expect_error(variantQuery("rs1",fetch=fetch),"forward")
})
test_that("alternative isoforms cannot supply displayed sequence matches", {
  x <- list(protein=list(accession="Q3KQV9"),displayed_isoforms="Q3KQV9-1",
            variants=data.frame(rsid="rs1",change="A319V",status="mapped"))
  out <- list(alleles=data.frame(rsid="rs1"),transcripts=data.frame(isoform="Q3KQV9-2",change="A319V"))
  expect_equal(nrow(variantProtein(out,x)$variants),0L)
  out$transcripts$isoform <- "Q3KQV9-1"
  expect_equal(nrow(variantProtein(out,x)$variants),1L)
})
