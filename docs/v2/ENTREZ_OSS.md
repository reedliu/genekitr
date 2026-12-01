# Publish V2 gene annotations to OSS

The publish job targets the `genekitr-china` bucket in `cn-shenzhen`. The first
publication uses `info/gene/v2/staging`. Published releases have a date and a
content-based version. The publishing job verifies public downloads of each
release file before updating `latest.json`.

## Configure Alibaba Cloud

1. In the RAM console, open SSO management, Role SSO, and OIDC. Create a
   provider named `genekitr-github`. Set the issuer to
   `https://token.actions.githubusercontent.com` and the client ID to
   `sts.aliyuncs.com`. Use the console to obtain the certificate fingerprint.
2. Create a RAM role named `genekitr-oss-publisher`. Select the OIDC provider
   above, and set the following exact conditions in its trust policy.

   | Condition | Value |
   | --- | --- |
   | `oidc:iss` | `https://token.actions.githubusercontent.com` |
   | `oidc:aud` | `sts.aliyuncs.com` |
   | `oidc:sub` | `repo:reedliu@34302878/genekitr@1477519287:ref:refs/heads/master` |

3. Under Permissions, create a custom policy using the script editor. Attach
   it to the role. For staging only, use `info/gene/v2/staging/*` in the
   resource. The rule below covers both staging and production.

   ```json
   {
     "Version": "1",
     "Statement": [
       {
         "Effect": "Allow",
         "Action": ["oss:PutObject", "oss:GetObject"],
         "Resource": ["acs:oss:*:*:genekitr-china/info/gene/v2/*"]
       }
     ]
   }
   ```

4. In the OSS console, open the bucket authorization policy. Ensure anonymous
   `oss:GetObject` is allowed for the staging prefix. If the existing policy
   already grants that read access, it covers this step. Scope any new rule
   to the intended reference prefix and grant read access only. The publish
   job checks the public URL after upload.

[RAM OIDC provider documentation](https://help.aliyun.com/zh/ram/user-guide/manage-an-oidc-idp) · [RAM role documentation](https://help.aliyun.com/zh/ram/user-guide/create-a-ram-role-for-a-trusted-idp) · [OSS permissions](https://help.aliyun.com/zh/oss/user-guide/common-examples-of-ram-policies)

## Configure the repository and validate

Under GitHub **Settings → Secrets and variables → Actions → Variables**, create:

| Repository variable | Value |
| --- | --- |
| `GENEKITR_OSS_ROLE_ARN` | The ARN shown on the role's detail page |
| `GENEKITR_OSS_OIDC_PROVIDER_ARN` | The ARN shown on the OIDC provider's detail page |
| `GENEKITR_OSS_PUBLISH_PREFIX` | `info/gene/v2/staging` |

After the publishing workflow is on `master`, run **Actions → Build Entrez
reference candidate → Run workflow** on `master`. The publish job requests
temporary credentials using OIDC. The staging index should become available
at the following URL.

```text
https://genekitr-china.oss-accelerate.aliyuncs.com/info/gene/v2/staging/latest.json
```

Test with a development build of Genekitr. The option sets the index URL once
per R session. Calls with an explicit `entrez_reference` use that file.

```r
options(genekitr.entrez_manifest_url = paste0(
  "https://genekitr-china.oss-accelerate.aliyuncs.com/",
  "info/gene/v2/staging/latest.json"
))
transId("TP53")
transId("Trp53", org = "mouse")
```

The first eligible call in an R session checks the index. Genekitr verifies the
reference and version record, caches the file locally, and reports the actual
date and version. If the refresh fails, it can reuse a verified local version.

After staging validation, use `info/gene/v2` for the repository prefix when
publishing production references. Extend public read access to the production
reference paths if needed. The production index URL for the V2 release is
`https://genekitr-china.oss-accelerate.aliyuncs.com/info/gene/v2/latest.json`.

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

The bundle combines gene identifiers and names from NCBI Gene, HGNC and MGI,
coordinates from Ensembl BioMart, and reviewed UniProtKB accessions with a
GeneID cross-reference. Ensembl IDs from BioMart supplement the mapping when
the ID has a single GeneID and the mapping has no existing GeneID for that ID.
Coordinates are attached to the matching Ensembl and Entrez pair. Earlier
human builds (`hgVersion = "v19"`) and other species use legacy annotation.
The bundle returns the gene names, aliases, coordinates, and cross-references
in these sources. Legacy narrative summaries and pathway fields are outside
the shared staging schema.

## Rat and zebrafish staging reference

The same staging workflow generates a separate rat and zebrafish snapshot from
NCBI Gene and publishes it under `info/gene/v2/staging/additional-species/`.
The reference includes gene symbols, synonyms, Entrez IDs, and Ensembl gene
cross-references for NCBI taxa 10116 and 7955. Its manifest records the input
checksums and row counts. In the V2 development build, the same R session
option locates the correct snapshot for each species.

```r
transId("Tp53", org = "rat")
transId("tp53", org = "zebrafish")
```

## Reviewed UniProtKB and SNP annotation

The staging workflow also publishes a versioned UniProtKB reference for human,
mouse, rat, and zebrafish. The reference uses reviewed UniProtKB entries with
an explicit NCBI GeneID cross-reference. With the staging URL configured,
`transId()` uses this reference for UniProt conversions.

```r
transId("TP53", "uniprot")
transId("P04637", "entrez")
```

`annotateSnp()` queries Ensembl VEP for human GRCh38 rsIDs in batches and can use
dbSNP to resolve merged IDs. The results retain individual transcript
consequences and the Ensembl release. The function caches responses locally.

```r
annotateSnp(c("rs429358", "rs630496"))
```
