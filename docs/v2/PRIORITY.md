# Which candidates have support across paired tumor studies?

A gene looks more highly expressed in tumors in one study. Would it look higher in another group of people? Start with tumor and non-tumor samples paired within each patient, then check the direction of the difference and the number of pairs study by study.

The GEO panel covers 18 paired tumor and non-tumor studies in six tissues. The first gene query downloads the fixed 7.8 MB reference and saves it for offline reuse. Pick one tissue per comparison. Supply human gene symbols or Entrez IDs. To see the available studies and pairing counts, run `genCohort()`.

```r
library(genekitr)
ids <- c("INHBA","GKN1","UAP1L1","MKI67","CD274","ERBB2","ESR1","GAST","FAKEID")
x <- genPrioritize(ids, "stomach")
x$summary
subset(x$evidence, input_id == "UAP1L1")
ggplot2::ggsave("stomach.pdf", plotPriority(x), width = 10, height = 5.5)
```

![Tumor minus non-tumor expression by study, including an unresolved control](priority.png)

The figure uses the 2026-12-12 panel. Each cell gives the original study contrast. A star marks a nonzero contrast with within-study BH-adjusted P below 0.05. Study sizes describe the paired design. Each study contributes at most once per input. Repeated IDs retain their input row numbers. FAKEID is a deliberate negative control.

Read the direction before the rank. INHBA increased and GKN1 decreased significantly in three studies each. They share first rank. UAP1L1 increased significantly in two studies. Its other two estimates were positive with adjusted P above the threshold. Ranking requires two or more significant results in the same direction and no significant opposite result. Equal support counts share the same rank. A missing rank calls for a review of coverage and direction. A larger study has more power, and separate studies can share patients.

> **Read the direction, precision and stars separately.** Imagine four people measuring a table. All say it is wider than a metre, though some give a rougher measurement. In the [four-cohort plot](https://reedliu.github.io/genekitr/#pro), the dot shows the estimated difference and the line extends one standard error on either side. A longer line means a less precise estimate. The stars on this page are based on adjusted P values.

## Would the conclusion change without one study?

> **What happens if you remove a study?** Leave out one study and build the shortlist again with the same rules. If one omission changes the result, note which study it was and compare its samples and measurements with the others.

```r
y <- genPrioritize(ids, "stomach", exclude = "GSE66229")
subset(y$summary, input_id == "UAP1L1")
y$excluded
x$samples[["GSE66229"]][1:4, ]
```

Omitting [GSE66229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66229) leaves one significant increase among three studies. Use this comparison to assess sensitivity to cohort selection. A GSM exclusion also removes its entire study. The frozen panel does not refit individual samples.

## What if no gene ranks?

```r
b <- genPrioritize(c("ESR1","ERBB2","TP53","CD274"), "breast")
b$summary
plotPriority(b)
```

ESR1 and ERBB2 each have support in one of two studies. TP53 has two measurements with no significant contrast. CD274 has one usable measurement. Consider another cohort with CD274 coverage before comparing it to the other genes. These descriptive ranks cannot establish disease causality, cell-specific effects or clinical utility.
