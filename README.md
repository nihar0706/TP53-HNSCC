# Predicting TP53 mutation status from gene expression in HPV-negative head and neck cancer (HNSCC)

**Author:** Nihar Naveen · BTech BSBE, IIT Guwahati
**Tools:** R, glmnet, pROC, cBioPortal / TCGA

## Summary

Can a tumour's gene expression reveal whether its *TP53* gene is mutated, and what biology does a model use to do it? Using 415 HPV-negative head and neck squamous cell carcinomas (HNSCC) from TCGA, I trained LASSO logistic regression models and evaluated them with repeated stratified train/test splits.

**Key findings**
- TP53 status is predictable from expression with a **mean test AUC of 0.76** (95% range 0.64–0.87 over 50 splits).
- A model using only **33 canonical p53 target genes performed identically** to a genome-wide model (0.762 vs 0.762), with lower variance. **CCNG1** was selected in 50/50 splits.
- The genome-wide model often selected **chromosome 3 genes** (3p loss, 3q gain), reflecting copy-number changes that co-occur with TP53 mutation. They were redundant with the p53-target signal.
- **Missense and truncating** tumours were perfectly separable only through *TP53* mRNA itself (nonsense-mediated decay). Once *TP53* was removed, the AUC fell to **chance (0.51)**, so no distinct gain-of-function expression programme was detectable in bulk tumours.

## 1. Question and motivation

Mutant p53 is proposed to have gain-of-function (GOF) effects beyond loss of normal p53 activity, including effects on the tumour microenvironment and immune evasion. Before comparing immune environments across TP53 mutation classes (planned follow-up project), this project asks:
1. How strongly is TP53 mutation status encoded in the tumour transcriptome?
2. Does the signal reflect loss of p53 transcriptional activity, co-occurring genomic changes, or both?
3. Do missense (GOF-candidate) and truncating (null) mutations produce distinguishable expression profiles?

## 2. Data

| Item | Details |
|---|---|
| Source | TCGA HNSC, PanCancer Atlas (`hnsc_tcga_pan_can_atlas_2018`), via cBioPortal |
| Cohort | 415 HPV-negative primary tumours (HPV-positive excluded: HPV E6 degrades p53, confounding TP53 status) |
| Labels | 341 TP53-mutant, 74 wild-type |
| Features | 17,823 genes; RSEM values, log2(x+1); genes expressed (log2 > 1) in ≥20% of tumours |
| Copy number | GISTIC discrete calls (−2 to +2) |

**Mutation classes (HPV-negative):** hotspot missense (codons 175, 245, 248, 249, 273, 282) 44 · other missense 123 · truncating (nonsense, frameshift, splice site) 118 · multiple classes 44 · other 12 · wild-type 74.

**Sanity checks:** 82% of HPV-negative tumours are TP53-mutant, matching published HNSCC data. 90% of HPV-positive tumours are wild-type, as expected from E6-mediated p53 degradation.

## 3. Methods

- **Model:** LASSO logistic regression (`glmnet`, α = 1)
- **Evaluation:** stratified 75/25 train/test split; 10-fold stratified cross-validation within training to select λ (`lambda.1se`); test set used once per split
- **Threshold:** Youden's J from out-of-fold training predictions (no test-set information)
- **Metrics:** test AUC with DeLong 95% CI; sensitivity and specificity
- **Robustness:** 50 repeated splits (seeds 1–50); gene selection frequency across splits
- **Biology-guided model:** 33 canonical p53 target genes only, on the same 50 splits
- **Controls:** permutation (shuffled labels); biology-only baseline (CDKN1A + MDM2 logistic regression)
- **Leakage prevention:** all label-dependent steps inside training data only; gene filtering label-blind

## 4. Results

### 4.1 Single splits are unreliable
| Split | Test AUC (95% CI) | Genes kept |
|---|---|---|
| Seed 42 | 0.63 (0.50–0.76) | 1 (APEH) |
| Seed 1 | 0.81 (0.68–0.94) | 9 |

With only 74 wild-type tumours, the test set contains ~18 wild-types, so performance depends heavily on which tumours land in it. For seed 42, the cross-validated AUC (0.81) lay above the entire test CI, showing optimistic selection bias.

### 4.2 Repeated splits give an honest estimate
- Mean test AUC **0.762**; median 0.774; 95% range **0.643–0.871**
- Model size varied (1–41 genes; median 6.5), but core genes were stable:

| Gene | Selected | Location | Interpretation |
|---|---|---|---|
| APEH | 92% | 3p21.31 | 3p loss |
| CCNG1 | 68% | 5q34 | p53 target |
| ALG3 | 48% | 3q27.1 | 3q gain |
| RHOA | 46% | 3p21.31 | 3p loss |
| PSMD2 | 42% | 3q27.1 | 3q gain |

11 of the top 20 genes lie on chromosome 3. SPATA18, a p53-inducible gene, also appeared (22%).

### 4.3 Chromosome 3 genes are copy-number passengers
- 3p loss (APEH locus): **86%** of TP53-mutant vs **35%** of wild-type tumours
- APEH expression tracked its copy number (−1 < 0 < +1), a gene-dosage effect

### 4.4 p53 target activity carries the full signal
- **25/33** p53 targets were lower in mutant tumours (largest: SPATA18, EDA2R, CCNG1)
- ZMAT3 was *higher* in mutants, likely because it sits on gained 3q26
- Baseline model: CDKN1A (p = 0.011) and MDM2 (p = 0.025) both negatively associated with mutation

| Model | Genes | Mean test AUC (95% range) |
|---|---|---|
| All genes | 17,823 | 0.762 (0.643–0.871) |
| **p53 targets only** | **33** | **0.762 (0.668–0.864)** |

CCNG1 was selected in 50/50 splits. Univariate AUC: CCNG1 [add value] > SPATA18 (0.715), despite SPATA18's larger median difference, so separation depends on overlap, not fold-change alone.

### 4.5 Permutation control
Shuffled labels gave a mean test AUC of 0.568 (0.464–0.662). This range doesn't overlap the real-label range, so the signal is not an artefact of the method. (A single shuffle was used; averaging several shuffles should centre near 0.5.)

### 4.6 Mutation class
**p53 activity score** (mean z-score of 33 targets), medians: WT +0.18 · hotspot +0.05 · truncating −0.05 · other missense −0.10 (Kruskal–Wallis p = 6 × 10⁻¹⁰).
- All mutant classes lower than WT (adjusted p ≤ 0.0012)
- Other missense = truncating (p = 0.92)
- Hotspot slightly higher than both (p = 0.035), possibly from a retained wild-type allele

**Missense vs truncating classifier (30 splits):**
| Features | Mean test AUC (95% range) | Selected gene |
|---|---|---|
| All genes | 0.951 (0.912–0.990) | *TP53* (30/30) |
| All genes except *TP53* | **0.509 (0.437–0.629)** | none consistently |

Truncating tumours had ~4-fold lower *TP53* mRNA, consistent with nonsense-mediated decay. This is a **shortcut feature** that encodes the label.

### 4.7 Immune signal (preview of follow-up project)
INPP5D (SHIP1, expressed mainly by immune cells) was ~2-fold lower in TP53-mutant tumours (Wilcoxon p = 7.5 × 10⁻⁸), suggesting reduced immune infiltration.

## 5. Conclusions

1. TP53 mutation status in HPV-negative HNSCC is moderately predictable from expression (AUC ≈ 0.76).
2. The signal is fully captured by loss of p53 target-gene activity. Chromosome 3 copy-number changes co-occur with TP53 mutation, consistent with p53's role in suppressing aneuploidy, but add no independent predictive information.
3. Beyond nonsense-mediated decay of *TP53* mRNA, missense and truncating tumours are transcriptionally indistinguishable in bulk data. No distinct GOF expression programme was detected.

## 6. Limitations

- Bulk RNA-seq mixes tumour, stromal and immune cells; tumour-intrinsic effects may be diluted
- GOF mechanisms acting through protein interactions need not change mRNA levels
- The hotspot group is small (n = 44); the missense group is biologically mixed
- GISTIC copy number misses copy-neutral LOH and is diluted by tumour purity
- Results come from one cohort; no external validation yet

## 7. Lessons learned

- **Never trust a single split** with a small minority class
- **Cross-validated scores are optimistic** after model selection
- **Accuracy misleads** under class imbalance (65% accuracy vs 83% for always predicting "mutant")
- **Models find correlated shortcuts:** chromosome 3 passengers, and *TP53* mRNA via NMD
- **Biology-guided features** matched genome-wide performance with lower variance
- **Too-good-to-be-true AUCs** deserve suspicion before celebration

## 8. Next steps

- Hotspot-only vs truncating comparison (without *TP53*)
- Immune deconvolution across mutation classes, controlling for aneuploidy, smoking, site and TMB (follow-up project)
- LOH estimation from variant allele frequency adjusted for purity

## 9. Repository structure

| Script | Purpose |
|---|---|
| `hnsc_tp53_cohort.R` | Build cohort: mutation classes, HPV status, copy number |
| `project1_step1_prepare.R` | Download data, log-transform, filter, attach labels |
| `project1_step2_lasso.R` | First LASSO model, threshold, test, baseline |
| `project1_step3_repeats.R` | 50 repeated splits, gene selection frequency |
| `project1_step4_targets.R` | p53-target-only model, permutation control |
| `project1_step5_classes.R` | Mutation-class analyses |

## References

- Cancer Genome Atlas Network. Comprehensive genomic characterization of head and neck squamous cell carcinomas. *Nature* (2015).
- Davoli T et al. Tumor aneuploidy correlates with markers of immune evasion and with reduced response to immunotherapy. *Science* (2017).
- Boettcher S et al. A dominant-negative effect drives selection of TP53 missense mutations in myeloid malignancies. *Science* (2019).
- Poeta ML et al. TP53 mutations and survival in squamous-cell carcinoma of the head and neck. *NEJM* (2007).
- Alexandrova EM et al. p53 loss-of-heterozygosity is a necessary prerequisite for mutant p53 stabilization and gain-of-function in vivo. *Cell Death Dis* (2017).
- Di Minin G et al. Mutant p53 reprograms TNF signaling in cancer cells through interaction with the tumor suppressor DAB2IP. *Mol Cell* (2014).
- Friedman J, Hastie T, Tibshirani R. Regularization paths for generalized linear models via coordinate descent. *J Stat Softw* (2010).
