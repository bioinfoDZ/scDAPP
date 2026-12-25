# Comparative designs: `sample_metadata`, `comps`, and `scRNAseq_pipeline_runner()`

This cookbook shows how to set up comparisons between groups of samples. Parameter lists are in [Usage.md](Usage.md).

scDAPP can run these comparative analyses:

- **Differential expression (DE):** pseudobulk tests if you have replicates, or Seurat `FindMarkers` if you do not.
- **Pathway analysis:** GSEA on the DE results, and optionally over-representation analysis (ORA).
- **Composition:** Propeller if you have replicates, or `prop.test()` if you do not.
- **Milo (optional):** differential abundance of cell neighborhoods. Needs replicates.

**Contents**

- [The two tables](#the-two-tables)
- [Writing a contrast](#writing-a-contrast)
- [Checking your design first](#checking-your-design-first)
- [1. Single-cell 1v1](#1-single-cell-1v1)
- [2. A vs B](#2-a-vs-b)
- [3. A vs B vs C](#3-a-vs-b-vs-c)
- [4. Batch and other covariates](#4-batch-and-other-covariates)
- [5. Interactions](#5-interactions)
- [6. Paired samples](#6-paired-samples)
- [7. Averages over groups](#7-averages-over-groups)
- [8. Worked example: genotype, treatment and time](#8-worked-example-genotype-treatment-and-time)
- [9. Milo](#9-milo)
- [Reading the results](#reading-the-results)
- [Choosing a test](#choosing-a-test)
- [Messages you may see](#messages-you-may-see)
- [Moving from an earlier version](#moving-from-an-earlier-version)

<br />

## The two tables

Both are required. Each can be a path to a CSV file or an R data frame.

### `sample_metadata`: one row per sample

| Column | Needed | Meaning |
| --- | --- | --- |
| `Sample` | Yes | Matches the Cell Ranger folder or the Seurat file name |
| `Condition` | Yes | The sample's group. Used in the overview plots, and in most comparisons. |
| `Code` | No | A short, unique name for plots. Default: `Condition_Sample`. |
| Anything else | No | Covariates such as `Batch`, `Genotype`, `Patient` or `Age` |

Every column is also added to the integrated Seurat object.

### Order of groups

The first level of each column is its **baseline**. The order also sets the order and colors of groups in plots. Each group keeps the same color in every plot.

- **From a CSV:** the order is first appearance. Put control samples in the first rows.
- **From a data frame:** text columns follow the same rule. For a factor, your level order is used.

```r
sample_metadata <- read.csv("path/to/sample_metadata.csv")
sample_metadata$Condition <- factor(sample_metadata$Condition, levels = c("Control", "Treatment"))
sample_metadata$Genotype  <- factor(sample_metadata$Genotype, levels = c("WT", "KO"))
```

**Numbers are treated as numbers.** `Age` is fitted as a straight-line trend. If batches are coded 1, 2, 3, make them text (`Batch1`) or a factor. Condition and `(1|Patient)` columns are always treated as groups.

**Fill in every value.** A sample with a blank value in a column that a formula uses cannot be modeled, so preflight stops.

### `comps`: one row per comparison

| Column | Needed | Meaning |
| --- | --- | --- |
| `c0`, `c1` | Unless `contrast` is set | Reference and test group, from the Condition column |
| `contrast` | Unless `c0` and `c1` are set | What to compare, written with group names |
| `formula` | No | The model. Default: `~ Condition`. |
| `label` | Sometimes | Names the outputs, and must be unique. Two-group rows are named automatically, such as `Treatment_vs_Control`, with the formula added if it is not `~ Condition`. Other rows need a label. |

Each row is one question. Rows with different formulas can go in the same file. The order of the rows sets the order of the report.

<br />

## Writing a contrast

If you only want to compare two Condition groups, fill in `c0` and `c1` and skip this section.

A contrast is arithmetic on groups. The same text works for every pseudobulk test, Propeller and Milo.

| Question | Contrast |
| --- | --- |
| Treatment vs Control | `Treatment - Control` |
| Average of two groups vs a third | `(A + B)/2 - C` |
| Is the treatment effect different in KO than in WT? | `(Treatment_KO - Control_KO) - (Treatment_WT - Control_WT)` |
| Batch B vs batch A | `BatchB - BatchA` |
| A trend with age | `Age` |
| The interaction term of a model | `TreatmentDrug:GenotypeKO` |

- **Direction:** a positive result means higher on the **+** side.
- **Names:** use the group name on its own. If the same name appears in two columns, or is only a number, put the column name in front, such as `ConditionTreatment` or `Time10`.
- **Math:** `+`, `-`, `*`, `/`, numbers and parentheses.
- **Balance:** the weights of the groups must add up to zero. `Treatment` alone is not a comparison.
- **Symbols and spaces:** put the name in backticks, such as `` `SARS-CoV-2` - Mock ``.

<br />

## Checking your design first

`preflight_comparisons()` runs in seconds, and stops at the first problem.

```r
scDAPP::preflight_comparisons(
  sample_metadata = sample_metadata,   # data frame or path
  comps = comps,
  Pseudobulk_mode = TRUE,
  DE_test = "EdgeR-LRT"
)
```

It prints what each row tests. For the rows in section 5b:

```
Baselines: Condition = Vehicle_WT, Treatment = Vehicle, Genotype = WT

Drug_vs_Vehicle_in_WT   Drug vs Vehicle, in Genotype = WT (baseline)
KO_vs_WT_in_Vehicle     KO vs WT, in Treatment = Vehicle (baseline)
Drug_x_KO               TreatmentDrug:GenotypeKO (Up / Down)
Drug_vs_Vehicle_in_KO   Drug vs Vehicle, in Genotype = KO
Drug_average            Drug - Vehicle + 0.5*TreatmentDrug:GenotypeKO (Up / Down)
```

Read this before a long run. It is the easiest way to catch a baseline you did not intend.

<br />

## 1. Single-cell 1v1

**Use this when** you have one sample per group, or too few to use as replicates.

DE uses Seurat's `FindMarkers` and composition uses `prop.test()`. Both compare two Condition groups directly, so `formula` is not used.

### `sample_metadata`

| Sample | Condition | Code |
| --- | --- | --- |
| Control_1 | Control | Control_1 |
| Treatment_1 | Treatment | Treatment_1 |

### `comps`

| c0 | c1 |
| --- | --- |
| Control | Treatment |

### Run it

```r
scDAPP::scRNAseq_pipeline_runner(
  datadir = "path/to/datadir",
  outdir = "path/to/outdir",
  sample_metadata = "path/to/sample_metadata.csv",
  comps = "path/to/comps.csv",
  Pseudobulk_mode = FALSE,
  DE_test = "wilcox"
)
```

`DE_test` can also be `wilcox_limma`, `bimod`, `t`, `negbinom`, `poisson`, `LR`, `MAST` or `DESeq2`. `roc` is not supported.

<br />

## 2. A vs B

**Use this when** you have replicates in both groups.

### `sample_metadata`

| Sample | Condition | Code |
| --- | --- | --- |
| Control_1 | Control | Control_1 |
| Control_2 | Control | Control_2 |
| Treatment_1 | Treatment | Treatment_1 |
| Treatment_2 | Treatment | Treatment_2 |

### `comps`

| c0 | c1 |
| --- | --- |
| Control | Treatment |

You can also leave `c0` and `c1` blank and write `Treatment - Control` as the `contrast`. The results, name and plots are the same.

### Run it

```r
scDAPP::scRNAseq_pipeline_runner(
  datadir = "path/to/datadir",
  outdir = "path/to/outdir",
  sample_metadata = "path/to/sample_metadata.csv",
  comps = "path/to/comps.csv",
  Pseudobulk_mode = TRUE,
  DE_test = "EdgeR-LRT"   # or "EdgeR-QLF" or "DESeq2"
)
```

Sections 3 to 5, 7 and 8 use this same call.

<br />

## 3. A vs B vs C

**Use this when** you have three or more groups. Write one row per pair. All samples are modeled together, so every group helps to estimate the variability.

### `sample_metadata`

| Sample | Condition | Code |
| --- | --- | --- |
| Control_1 | Control | Control_1 |
| Control_2 | Control | Control_2 |
| Treatment_1 | Treatment | Treatment_1 |
| Treatment_2 | Treatment | Treatment_2 |
| Other_1 | Other | Other_1 |
| Other_2 | Other | Other_2 |

### `comps`

| c0 | c1 |
| --- | --- |
| Control | Treatment |
| Control | Other |
| Treatment | Other |

<br />

## 4. Batch and other covariates

**Use this when** something other than Condition may affect expression, such as batch, sex or age. Add it as a column, then add it to `formula`.

- **`formula`** lists everything that may affect expression. Each effect is estimated with the others held constant. This is what "adjusted for" means.
- **`c0`/`c1` or `contrast`** picks which of those effects to test.

### `sample_metadata`

| Sample | Condition | Code | Batch | Age |
| --- | --- | --- | --- | --- |
| Control_1 | Control | Control_1 | BatchA | 41 |
| Control_2 | Control | Control_2 | BatchB | 58 |
| Control_3 | Control | Control_3 | BatchA | 63 |
| Treatment_1 | Treatment | Treatment_1 | BatchA | 55 |
| Treatment_2 | Treatment | Treatment_2 | BatchB | 39 |
| Treatment_3 | Treatment | Treatment_3 | BatchB | 60 |

### `comps`

| c0 | c1 | formula | contrast | label |
| --- | --- | --- | --- | --- |
| Control | Treatment | `~ Condition + Batch` | | Treatment_vs_Control_batch_adj |
| Control | Treatment | `~ Condition + Age` | | Treatment_vs_Control_age_adj |
| Control | Treatment | `~ Condition + Batch + Age` | | Treatment_vs_Control_batch_age_adj |
| | | `~ Condition + Batch` | `BatchB - BatchA` | BatchB_vs_BatchA |
| | | `~ Condition + Age` | `Age` | Age_trend |

- **Rows 1 to 3** ask the usual question, Treatment vs Control. They adjust for batch, for age, and for both.
- **Row 4** tests the batch effect itself, adjusted for Condition. Its results are named BatchB and BatchA.
- **Row 5** tests for a trend with age, adjusted for Condition. The logFC is the change per year.

**Two things to check before adding a covariate:**

- **Each batch should contain samples from more than one Condition.** If one batch holds all the controls, batch and Condition cannot be separated.
- **Each covariate costs power.** With six samples, row 3 leaves only two samples' worth of information to estimate variability. Add the covariates you have a reason to expect, not every column you have.

<br />

## 5. Interactions

**Use this when** you want to know if an effect differs between two kinds of samples. For example: does the drug act differently in KO than in WT?

> (Drug_KO − Vehicle_KO) − (Drug_WT − Vehicle_WT)

In words: the drug effect in KO, minus the drug effect in WT.

- **Positive logFC:** the drug raises the gene more in KO than in WT, or lowers it less.
- **Negative logFC:** the opposite.
- **Zero:** the drug does the same thing in both.

A positive value does not mean the gene is higher with the drug. That is why these rows are labelled Up and Down.

There are two ways to write it. Both use the table below and give the same answer, so use whichever you find more natural. Use at least two samples per combination.

### `sample_metadata`

| Sample | Condition | Code | Treatment | Genotype |
| --- | --- | --- | --- | --- |
| Vehicle_WT_1 | Vehicle_WT | Vehicle_WT_1 | Vehicle | WT |
| Vehicle_WT_2 | Vehicle_WT | Vehicle_WT_2 | Vehicle | WT |
| Vehicle_KO_1 | Vehicle_KO | Vehicle_KO_1 | Vehicle | KO |
| Vehicle_KO_2 | Vehicle_KO | Vehicle_KO_2 | Vehicle | KO |
| Drug_WT_1 | Drug_WT | Drug_WT_1 | Drug | WT |
| Drug_WT_2 | Drug_WT | Drug_WT_2 | Drug | WT |
| Drug_KO_1 | Drug_KO | Drug_KO_1 | Drug | KO |
| Drug_KO_2 | Drug_KO | Drug_KO_2 | Drug | KO |

`Condition` holds the combination, which keeps the overview plots readable. `Treatment` and `Genotype` are only needed for 5b.

### 5a. Compare the combined groups

The formula stays `~ Condition`, and every group can be named directly. The `formula` column is optional here, but we include it for clarity.

| c0 | c1 | formula | contrast | label |
| --- | --- | --- | --- | --- |
| Vehicle_WT | Drug_WT | `~ Condition` | | |
| Vehicle_KO | Drug_KO | `~ Condition` | | |
| | | `~ Condition` | `(Drug_KO - Vehicle_KO) - (Drug_WT - Vehicle_WT)` | Drug_x_KO |
| | | `~ Condition` | `(Drug_KO + Drug_WT)/2 - (Vehicle_KO + Vehicle_WT)/2` | Drug_average |

All of these names, such as `Drug_KO`, are groups in the Condition column.

- **Rows 1 and 2:** the drug effect in WT, and in KO.
- **Row 3:** the interaction.
- **Row 4:** the drug effect averaged over both genotypes.

### 5b. Model the two factors

The formula does not need Condition. Plots still group samples by Condition where that fits.

`~ Treatment * Genotype` is short for:

```
~ Treatment + Genotype + Treatment:Genotype
```

The model starts from the baseline group, here Vehicle_WT, and adds terms to reach the other groups:

| Group | How the model builds it |
| --- | --- |
| Vehicle_WT | baseline |
| Drug_WT | baseline + Treatment |
| Vehicle_KO | baseline + Genotype |
| Drug_KO | baseline + Treatment + Genotype + Treatment:Genotype |

Subtract two groups to see which terms answer your question. Drug_WT − Vehicle_WT leaves only Treatment. Drug_KO − Vehicle_KO leaves Treatment + Treatment:Genotype.

Here the names come from the Treatment and Genotype columns. An interaction is written with the column name in front of each group: `TreatmentDrug` is Drug in the Treatment column, and `GenotypeKO` is KO in the Genotype column. The short form `Drug:KO` means the same.

| formula | contrast | label |
| --- | --- | --- |
| `~ Treatment * Genotype` | `Drug - Vehicle` | Drug_vs_Vehicle_in_WT |
| `~ Treatment * Genotype` | `KO - WT` | KO_vs_WT_in_Vehicle |
| `~ Treatment * Genotype` | `TreatmentDrug:GenotypeKO` | Drug_x_KO |
| `~ Treatment * Genotype` | `Drug - Vehicle + TreatmentDrug:GenotypeKO` | Drug_vs_Vehicle_in_KO |
| `~ Treatment * Genotype` | `Drug - Vehicle + 0.5*TreatmentDrug:GenotypeKO` | Drug_average |

| Row | Terms it uses | Question |
| --- | --- | --- |
| 1 | Treatment | What does the drug do in WT? |
| 2 | Genotype | What does the KO do without the drug? |
| 3 | Treatment:Genotype | How much does the drug effect change in KO, relative to WT? |
| 4 | Treatment + Treatment:Genotype | What does the drug do in KO? |
| 5 | Treatment + half of Treatment:Genotype | What does the drug do on average? |

**In a formula with an interaction, a plain difference is the effect at the baseline of the other factor.** `Drug - Vehicle` is the drug effect in WT only, not the overall drug effect. To make KO the baseline, list the KO samples first or set the factor levels. The plots for rows 1, 2 and 4 show only the samples being compared.

The same questions in both styles:

| Question | 5a | 5b |
| --- | --- | --- |
| Drug effect in WT | Row 1 | Row 1 |
| Drug effect in KO | Row 2 | Row 4 |
| Interaction | Row 3 | Row 3 |
| Average over genotypes | Row 4 | Row 5 |

**If you expect no interaction,** use `~ Treatment + Genotype`. `Drug - Vehicle` is then one drug effect shared by both genotypes, and uses all samples.

<br />

## 6. Paired samples

**Use this when** the same patient or animal gives more than one sample, such as before and after treatment.

Add a column for the patient, add `(1|Patient)` to the formula, and set `DE_test = "Dream"`. Propeller and Milo use the pairing too.

Dream is slow. With up to 20 samples it uses a more accurate but much slower method (Kenward-Roger). In a test with 8 samples of 500 cells and `workernum = 3`, each cluster took about 5 minutes. Set `workernum` as high as your computer allows.

### 6a. Simple pairing

#### `sample_metadata`

| Sample | Condition | Code | Patient |
| --- | --- | --- | --- |
| Before_P1 | Before | Before_P1 | P1 |
| After_P1 | After | After_P1 | P1 |
| Before_P2 | Before | Before_P2 | P2 |
| After_P2 | After | After_P2 | P2 |
| Before_P3 | Before | Before_P3 | P3 |
| After_P3 | After | After_P3 | P3 |

#### `comps`

| c0 | c1 | formula |
| --- | --- | --- |
| Before | After | `~ Condition + (1\|Patient)` |

#### Run it

```r
scDAPP::scRNAseq_pipeline_runner(
  datadir = "path/to/datadir",
  outdir = "path/to/outdir",
  sample_metadata = "path/to/sample_metadata.csv",
  comps = "path/to/comps.csv",
  Pseudobulk_mode = TRUE,
  DE_test = "Dream",
  workernum = 4
)
```

### 6b. Pairing with a second factor

Did patients who responded change more than patients who did not?

#### `sample_metadata`

| Sample | Condition | Code | Patient |
| --- | --- | --- | --- |
| P1_Before | NonResponder_Before | P1_Before | P1 |
| P1_After | NonResponder_After | P1_After | P1 |
| P2_Before | NonResponder_Before | P2_Before | P2 |
| P2_After | NonResponder_After | P2_After | P2 |
| P3_Before | Responder_Before | P3_Before | P3 |
| P3_After | Responder_After | P3_After | P3 |
| P4_Before | Responder_Before | P4_Before | P4 |
| P4_After | Responder_After | P4_After | P4 |

#### `comps`

| c0 | c1 | formula | contrast | label |
| --- | --- | --- | --- | --- |
| NonResponder_Before | NonResponder_After | `~ Condition + (1\|Patient)` | | NonResponder_change |
| Responder_Before | Responder_After | `~ Condition + (1\|Patient)` | | Responder_change |
| | | `~ Condition + (1\|Patient)` | `(Responder_After - Responder_Before) - (NonResponder_After - NonResponder_Before)` | Difference_in_change |

Any contrast in this cookbook can be paired this way.

<br />

## 7. Averages over groups

**Use this when** you want one overall answer from several groups, such as the treatment effect across time points.

### `sample_metadata`

| Sample | Condition | Code |
| --- | --- | --- |
| Control_D3_1 | Control_D3 | Control_D3_1 |
| Control_D3_2 | Control_D3 | Control_D3_2 |
| Control_D10_1 | Control_D10 | Control_D10_1 |
| Control_D10_2 | Control_D10 | Control_D10_2 |
| Treatment_D3_1 | Treatment_D3 | Treatment_D3_1 |
| Treatment_D3_2 | Treatment_D3 | Treatment_D3_2 |
| Treatment_D10_1 | Treatment_D10 | Treatment_D10_1 |
| Treatment_D10_2 | Treatment_D10 | Treatment_D10_2 |

### `comps`

| contrast | label |
| --- | --- |
| `(Treatment_D3 + Treatment_D10)/2 - (Control_D3 + Control_D10)/2` | Treatment_average |

- **Divide each side by its number of groups.** Otherwise the logFC is too large.
- **Every group counts equally,** even if some have more samples.
- **An average can hide a difference.** If the effect is up on D3 and down on D10, the average is near zero. Look at each time point too.

**Average, do not relabel.** You could get one overall answer by renaming every sample to `Treatment` or `Control`. That ignores time: differences between time points become noise, and if the time points are not evenly sampled, they can look like a treatment effect.

<br />

## 8. Worked example: genotype, treatment and time

WT and KO mice are Treated or Untreated, and sampled on D3 or D10. The main question is whether the treatment acts differently in KO.

| Row | Question |
| --- | --- |
| 1 | What does the treatment do in WT on D3? |
| 2 | What does the treatment do in KO on D3? |
| 3 | On D3, how much does the treatment effect change in KO, relative to WT? |
| 4 | The same question on D10 |
| 5 | What does the treatment do in KO, averaged over both days? |
| 6 | How much does the answer to row 3 change from D3 to D10? |

As in section 5, there are two ways to write these. Both use the table below, have the same rows, and give the same answers.

### `sample_metadata`

| Sample | Condition | Code | Genotype | Treatment | Time |
| --- | --- | --- | --- | --- | --- |
| WT_Untreated_D3_1 | WT_Untreated_D3 | WT_Un_D3_1 | WT | Untreated | D3 |
| WT_Untreated_D3_2 | WT_Untreated_D3 | WT_Un_D3_2 | WT | Untreated | D3 |
| WT_Treated_D3_1 | WT_Treated_D3 | WT_Tr_D3_1 | WT | Treated | D3 |
| WT_Treated_D3_2 | WT_Treated_D3 | WT_Tr_D3_2 | WT | Treated | D3 |
| KO_Untreated_D3_1 | KO_Untreated_D3 | KO_Un_D3_1 | KO | Untreated | D3 |
| KO_Untreated_D3_2 | KO_Untreated_D3 | KO_Un_D3_2 | KO | Untreated | D3 |
| KO_Treated_D3_1 | KO_Treated_D3 | KO_Tr_D3_1 | KO | Treated | D3 |
| KO_Treated_D3_2 | KO_Treated_D3 | KO_Tr_D3_2 | KO | Treated | D3 |
| WT_Untreated_D10_1 | WT_Untreated_D10 | WT_Un_D10_1 | WT | Untreated | D10 |
| WT_Untreated_D10_2 | WT_Untreated_D10 | WT_Un_D10_2 | WT | Untreated | D10 |
| WT_Treated_D10_1 | WT_Treated_D10 | WT_Tr_D10_1 | WT | Treated | D10 |
| WT_Treated_D10_2 | WT_Treated_D10 | WT_Tr_D10_2 | WT | Treated | D10 |
| KO_Untreated_D10_1 | KO_Untreated_D10 | KO_Un_D10_1 | KO | Untreated | D10 |
| KO_Untreated_D10_2 | KO_Untreated_D10 | KO_Un_D10_2 | KO | Untreated | D10 |
| KO_Treated_D10_1 | KO_Treated_D10 | KO_Tr_D10_1 | KO | Treated | D10 |
| KO_Treated_D10_2 | KO_Treated_D10 | KO_Tr_D10_2 | KO | Treated | D10 |

- **`Condition`** holds the combination. `Genotype`, `Treatment` and `Time` are only needed for 8b.
- **Two samples per group** is the minimum. Rows 3, 4 and 6 compare one effect with another, so they need more samples than rows 1 and 2 to find a change of the same size.

### 8a. Compare the combined groups

| c0 | c1 | formula | contrast | label |
| --- | --- | --- | --- | --- |
| WT_Untreated_D3 | WT_Treated_D3 | `~ Condition` | | |
| KO_Untreated_D3 | KO_Treated_D3 | `~ Condition` | | |
| | | `~ Condition` | `(KO_Treated_D3 - KO_Untreated_D3) - (WT_Treated_D3 - WT_Untreated_D3)` | Treated_x_KO_D3 |
| | | `~ Condition` | `(KO_Treated_D10 - KO_Untreated_D10) - (WT_Treated_D10 - WT_Untreated_D10)` | Treated_x_KO_D10 |
| | | `~ Condition` | `(KO_Treated_D3 + KO_Treated_D10)/2 - (KO_Untreated_D3 + KO_Untreated_D10)/2` | Treated_in_KO_average |
| | | `~ Condition` | `((KO_Treated_D10 - KO_Untreated_D10) - (WT_Treated_D10 - WT_Untreated_D10)) - ((KO_Treated_D3 - KO_Untreated_D3) - (WT_Treated_D3 - WT_Untreated_D3))` | Treated_x_KO_x_D10 |

### 8b. Model the three factors

`~ Genotype * Treatment * Time` includes each column, each pair of columns, and all three together. The baseline is WT, Untreated, D3.

| formula | contrast | label |
| --- | --- | --- |
| `~ Genotype * Treatment * Time` | `Treated - Untreated` | Treated_in_WT_D3 |
| `~ Genotype * Treatment * Time` | `Treated - Untreated + GenotypeKO:TreatmentTreated` | Treated_in_KO_D3 |
| `~ Genotype * Treatment * Time` | `GenotypeKO:TreatmentTreated` | Treated_x_KO_D3 |
| `~ Genotype * Treatment * Time` | `GenotypeKO:TreatmentTreated + GenotypeKO:TreatmentTreated:TimeD10` | Treated_x_KO_D10 |
| `~ Genotype * Treatment * Time` | `Treated - Untreated + GenotypeKO:TreatmentTreated + 0.5*TreatmentTreated:TimeD10 + 0.5*GenotypeKO:TreatmentTreated:TimeD10` | Treated_in_KO_average |
| `~ Genotype * Treatment * Time` | `GenotypeKO:TreatmentTreated:TimeD10` | Treated_x_KO_x_D10 |

- **Rows 1 and 3** are answers at the baseline: WT and D3 for row 1, and D3 for row 3.
- **Other rows add terms to move away from the baseline.** Row 4 is row 3 plus the term that changes it from D3 to D10.
- **With three columns, 8a is usually easier to write and to check.**

### Common changes to this design

- **Samples from before treatment (D0):** use 8a. In 8b, with D0 listed first, `Treated - Untreated` would be the effect on D0, and there are no treated D0 samples.
- **The same mouse sampled on both days:** add a `Mouse` column, add `+ (1|Mouse)` to each formula, and set `DE_test = "Dream"`, as in [section 6](#6-paired-samples). The table gets one more column and no more rows.

<br />

## 9. Milo

Add `run_MILO = TRUE`. Milo then tests every row, using the same formula and contrast as DE.

With `(1|Patient)` in the formula, Milo uses a paired model. This needs a version of miloR with a fix made on 15 December 2026 ([miloR pull request 386](https://github.com/MarioniLab/miloR/pull/386)). Without it, Milo can miss real changes in paired data, so preflight stops. Pass `run_MILO = TRUE` to `preflight_comparisons()` to check this too.

As of 23 December 2026, the fix is only on GitHub. Bioconductor and conda do not have it yet. To install it:

```r
remotes::install_github("MarioniLab/miloR@350cb64")
```

The version number does not show whether you have the fix. This does, by printing `TRUE`:

```r
"dispersion.method" %in% names(formals(miloR::fitGLMM))
```

Comparisons without pairing work with any version.

<br />

## Reading the results

### Names and directions

| Row | A positive result is called | A negative result is called |
| --- | --- | --- |
| Two groups: `c0`/`c1`, `KO - WT`, `BatchB - BatchA` | The first group (`c1`, `KO`, `BatchB`) | The second group |
| Three or more groups, an interaction, or a number such as `Age` | Up | Down |

These names appear in the DEG counts, ORA tables and plot captions.

### What each output shows

| Output | Two groups | Up / Down rows |
| --- | --- | --- |
| **DEG counts and bar plot** | `KO_high`, `WT_high` | `Up`, `Down` |
| **DEG filter** ([cutoffs](Usage.md)) | Up genes must be expressed in enough cells of the first group, and down genes in the second | Genes must be expressed in enough cells of any one group |
| **DEG dot plot and single-cell heatmap** | The samples being compared | Every group in the contrast |
| **DEG heatmap, pseudobulk** | All samples, with a color bar for each variable | Same |
| **GSEA** | Positive NES: the pathway is higher in the first group | Positive NES: the pathway follows the + side |
| **ORA** | Two lists, named by group | Two lists, Up and Down |
| **Composition heatmap** | Bar shows each group's mean proportion | Bar shows the t-statistic |
| **Composition table** | Mean proportions, their ratio, t-statistic, p-value, FDR | t-statistic, p-value, FDR |

<br />

## Choosing a test

| `DE_test` | Replicates | Pairing | Notes |
| --- | --- | --- | --- |
| `EdgeR-LRT` | Yes | No | Default when `Pseudobulk_mode = TRUE` |
| `EdgeR-QLF` | Yes | No | Often more conservative |
| `DESeq2` | Yes | No | Wald test |
| `Dream` | Yes | Yes | Needs `(1\|Patient)` in `formula` |
| `wilcox` and other `FindMarkers` tests | No | No | `Pseudobulk_mode = FALSE`. Two Condition groups only. |

The first four accept every contrast in this cookbook. Dream needs `(1|Patient)` in the formula, and the other three do not accept it.

<br />

## Messages you may see

Except for the last one, these are errors. Preflight stops before the run starts, so you can fix the tables first.

| Problem | What to do |
| --- | --- |
| A name is not found | Check the spelling. The message lists the valid names. Names with hyphens or spaces need backticks. |
| A name is in two columns | Put the column name in front, such as `ConditionTreatment` |
| Weights do not add up to zero | Write a difference: `Treatment - Control`, not `Treatment` |
| `contrast` disagrees with `c0` and `c1` | Clear `c0` and `c1`, or swap them |
| A label is missing or repeated | Give that row its own `label` |
| A sample has a blank value in a column that a formula uses | Fill it in, or remove that sample or that column from the comparison |
| A formula has as many terms as samples | Remove covariates, or add samples |
| A comparison needs a combination that has no samples | Compare the combined groups instead, as in [5a](#5a-compare-the-combined-groups) |
| A comparison cannot be separated from a covariate, such as a batch | Remove that covariate from `formula`, or compare groups that share it |
| A random effect is not `(1\|column)`, such as `(Time\|Patient)` | Use `(1\|Patient)` |
| A cluster was skipped for a comparison (Warning, not an error) | Nothing. The cluster has fewer than two samples with enough cells in one of the groups you compared, or too few samples for the formula, which is common for small or rare clusters. All other clusters and comparisons get results. |

<br />

## Moving from an earlier version

- **`comps` files from v1.3.1** still work. A `c2` column is renamed to `c0`.
- **`DE_test = "EdgeR"`** is removed. Use `EdgeR-LRT` or `EdgeR-QLF`.
- **`DE_test = "DESeq2-LRT"`** is removed. Use `DESeq2`, `EdgeR-LRT` or `EdgeR-QLF`.
- **`ConditionTreatment - ConditionControl`** still works. The shorter `Treatment - Control` means the same.
- **DESeq2-style contrasts** have a new form: `Condition;Treatment;Control` becomes `Treatment - Control`.
