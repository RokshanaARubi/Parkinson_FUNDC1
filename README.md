# Cross-Dataset Transcriptomic Characterization of FUNDC1 in Parkinson's Disease

## Overview

This project investigates the transcriptomic expression pattern and potential biological relevance of **FUN14 domain-containing protein 1 (FUNDC1)**, a mitochondrial outer-membrane mitophagy receptor, in **Parkinson's disease (PD)**.

The study uses publicly available **Gene Expression Omnibus (GEO)** transcriptomic datasets and follows an independent discovery-validation design to determine whether FUNDC1 shows a consistent expression pattern across PD cohorts.

Rather than merging datasets, each cohort was analyzed independently, and the direction and magnitude of FUNDC1 expression were compared across datasets.

---

## Conference

This work was accepted for **oral presentation** at:

**GSTU Interdisciplinary Summit 2026 (GIS 2026)**  
Gopalganj Science and Technology University, Bangladesh

**Abstract ID:** GIS2026-LFC-0004

---

## Research Question

> Does FUNDC1 show a consistent transcriptomic expression pattern in Parkinson's disease across independent publicly available datasets, and are FUNDC1-associated genes enriched in mitochondrial and mitophagy-related biological pathways?

---

## Objectives

The study aimed to:

1. Investigate the expression of **FUNDC1** in Parkinson's disease.
2. Validate the observed expression pattern using an independent GEO dataset.
3. Evaluate the ability of FUNDC1 expression to distinguish PD from control samples using ROC analysis.
4. Identify genes correlated with FUNDC1 expression.
5. Investigate biological functions and pathways associated with FUNDC1-correlated genes.
6. Assess whether mitophagy-related transcriptional patterns are consistently altered in PD.

---

## Datasets

Two independent substantia nigra transcriptomic datasets from the NCBI GEO database were analyzed.

| Dataset | Role | Tissue | Platform |
|---|---|---|---|
| **GSE7621** | Discovery | Substantia nigra | Microarray |
| **GSE49036** | Validation | Substantia nigra | Microarray |

The datasets were analyzed **independently** rather than merged in order to avoid introducing cross-dataset batch effects.

---

## Analysis Workflow

```text
Public GEO Datasets
        │
        ├── GSE7621 (Discovery)
        │
        └── GSE49036 (Validation)
                │
                ▼
         Data Preprocessing / QC
                │
                ▼
       Differential Expression
              (limma)
                │
                ▼
        FUNDC1 Expression Analysis
                │
        ┌───────┼────────┐
        ▼       ▼        ▼
      ROC   Correlation  Cross-dataset
    Analysis Analysis    Comparison
                │
                ▼
        Functional Analysis
        ┌───────┼──────────┐
        ▼       ▼          ▼
       GO      KEGG        GSEA
                │
                ▼
       STRING Interaction
                │
                ▼
     Biological Interpretation
```

---

# Methods

## 1. Differential Expression Analysis

Differential expression analysis was performed using the **limma** package in R.

FUNDC1 expression was evaluated independently in the discovery and validation cohorts.

The primary focus was on:

- Log fold change (logFC)
- P-value
- False discovery rate (FDR-adjusted P-value)

---

## 2. Cross-Dataset Validation

FUNDC1 expression was evaluated independently in both datasets.

The consistency of:

- Direction of expression change
- Effect size
- Statistical evidence

was assessed across the discovery and validation cohorts.

---

## 3. ROC Analysis

Receiver operating characteristic (ROC) analysis was performed to evaluate the ability of FUNDC1 expression to distinguish Parkinson's disease samples from controls.

**Observed AUC: 0.764**

This result is considered exploratory and requires validation in larger independent cohorts.

---

## 4. Gene Correlation Analysis

Genes correlated with FUNDC1 expression were investigated to identify transcriptional patterns associated with FUNDC1.

---

## 5. Functional Enrichment Analysis

FUNDC1-associated genes were analyzed using:

- Gene Ontology (GO)
- Kyoto Encyclopedia of Genes and Genomes (KEGG)

The analysis focused on biological processes and pathways related to:

- Mitochondrial organization
- Oxidative phosphorylation
- Autophagy
- Mitophagy

---

## 6. Gene Set Enrichment Analysis

GSEA was performed to determine whether predefined biological gene sets showed coordinated changes between Parkinson's disease and control samples.

Mitophagy-related gene sets showed evidence of coordinated reduction.

---

## 7. Protein-Protein Interaction Analysis

**STRING** was used to investigate potential functional and protein-protein interaction relationships among genes associated with FUNDC1.

---

# Key Results

## FUNDC1 Shows Consistent Downregulation

FUNDC1 showed a consistent negative expression change across both independent datasets:

| Dataset | logFC | P-value | FDR |
|---|---:|---:|---:|
| GSE7621 | -0.393 | 0.0209 | 0.311 |
| GSE49036 | -0.230 | 0.1036 | 0.368 |

The direction of change was replicated across both cohorts.

However, **FUNDC1 did not reach FDR < 0.05 in either dataset**. Therefore, the result should be interpreted as a replicated expression trend rather than definitive differential expression evidence.

---

## ROC Analysis

FUNDC1 achieved:

**AUC = 0.764**

This suggests moderate discriminatory potential in the analyzed data, but independent prospective validation is required before considering FUNDC1 as a diagnostic biomarker.

---

## Pathway-Level Findings

FUNDC1-associated transcriptional patterns were enriched for biological processes involving:

- Mitochondrial organization
- Oxidative phosphorylation
- Autophagy
- Mitophagy

GSEA further indicated coordinated reduction of mitophagy-related gene expression.

---

# Key Figures

The main figures from the analysis are shown below.

> **Note:** Replace the image paths with the actual names and locations of your figure files in the GitHub repository.

## 1. FUNDC1 Expression Across Parkinson's Disease Cohorts

![FUNDC1 Expression](04_Figures/02_QC_density_before.png)
![FUNDC1 Expression](04_Figures/02_QC_density_after.png)

*Comparison of FUNDC1 expression between Parkinson's disease and control samples across the analyzed datasets.*

---

## 2. ROC Curve

![ROC Curve](04_Figures/06_FUNDC1_ROC_curve.png)

*ROC analysis evaluating the ability of FUNDC1 expression to distinguish Parkinson's disease samples from control samples.*

**Observed AUC: 0.764**

---

## 3. Differential Expression / Cross-Dataset Validation

![Cross Dataset Validation](04_Figures/11_FUNDC1_validation_boxplot.png)

*Comparison of the direction and magnitude of FUNDC1 expression changes across the discovery and validation datasets.*

---

## 4. Functional Enrichment Analysis

![Functional Enrichment](04_Figures/08_GO_BP_dotplot.png)
![Functional Enrichment](04_Figures/08_KEGG_dotplot.png)
*Gene Ontology and KEGG pathway enrichment analysis of FUNDC1-associated genes.*

---

## 5. GSEA Results

![GSEA](04_Figures/09_GSEA_KEGG_NES_barplot.png)

*Gene set enrichment analysis showing coordinated changes in mitophagy-related gene sets.*

---

## 6. STRING Protein-Protein Interaction Network

![STRING Network](04_Figures/10_STRING_network_preview.png)

*Protein-protein interaction network of genes associated with FUNDC1.*

---

# Main Findings

The study identified three main observations:

1. **FUNDC1 was consistently downregulated across two independent PD transcriptomic cohorts.**
2. **FUNDC1-associated genes showed enrichment in mitochondrial and mitophagy-related biological pathways.**
3. **GSEA provided pathway-level evidence of coordinated changes in mitophagy-related gene sets.**

Together, these findings support further investigation of FUNDC1 in Parkinson's disease-associated mitochondrial and mitophagy dysregulation.

---

# Statistical Considerations

An important limitation of this study is that FUNDC1 did not achieve FDR-adjusted statistical significance in either individual dataset.

Therefore, the study does **not** claim that FUNDC1 is a confirmed PD biomarker.

Instead, the findings are interpreted as:

> **A consistent cross-dataset transcriptomic signal that warrants further investigation.**

The pathway-level results provide additional biological context but do not establish a causal role for FUNDC1 in Parkinson's disease.

---

# Limitations

- The study relies on publicly available retrospective transcriptomic datasets.
- The sample sizes and characteristics of the original cohorts limit statistical power.
- FUNDC1 did not reach FDR significance in either individual cohort.
- The analysis is based on transcriptomic expression and does not directly measure FUNDC1 protein activity or mitophagy flux.
- ROC performance requires validation in independent, preferably prospective cohorts.
- Correlation and enrichment analyses do not establish causality.
- Experimental validation is required to determine the functional role of FUNDC1 in PD.

---

# Future Work

Future studies could extend this work by:

- Validating FUNDC1 in additional PD cohorts.
- Performing meta-analysis across compatible datasets.
- Integrating transcriptomic, proteomic, and metabolomic data.
- Investigating FUNDC1 at the single-cell level.
- Examining cell-type-specific FUNDC1 expression in the substantia nigra.
- Experimentally validating FUNDC1-mediated mitophagy mechanisms.
- Evaluating FUNDC1 protein expression and mitophagy activity in PD models.

---

# Tools and Technologies

- **R**
- **limma**
- **GEO / GEOquery**
- **Biobase**
- **GO enrichment**
- **KEGG enrichment**
- **GSEA**
- **STRING**
- **ROC analysis**
- **Gene correlation analysis**

---

# Project Structure

```text
FUNDC1-Parkinsons-Transcriptomics/
│
├── 01_Data/
│   ├── GSE7621/
│   └── GSE49036/
│
├── 02_Scripts/
│   ├── 01_Data_Loading.R
│   ├── 02_Preprocessing.R
│   ├── 03_Differential_Expression.R
│   ├── 04_FUNDC1_Analysis.R
│   ├── 05_ROC_Analysis.R
│   ├── 06_Correlation_Analysis.R
│   ├── 07_GO_KEGG.R
│   ├── 08_GSEA.R
│   ├── 09_STRING_Analysis.R
│   └── ...
│
├── 03_Results/
│   ├── GSE7621_DEG_table.rds
│   ├── GSE49036_DEG_table.rds
│   └── ...
│
├── 04_Figures/
│   ├── FUNDC1_expression/
│   ├── ROC/
│   ├── enrichment/
│   ├── GSEA/
│   └── STRING/
│
├── 05_Tables/
│
├── 06_Manuscript/
│
└── README.md
```

> File names may differ depending on the final organization of the repository.

---

# Reproducibility

All analyses were performed using R and publicly available GEO datasets.

The study follows an independent discovery-validation strategy:

**GSE7621 → Discovery**

**GSE49036 → Independent Validation**

The datasets were not merged for the primary cross-dataset validation analysis.

---

# Citation

If you use this repository or build upon this analysis, please cite the associated conference abstract:

> Rubi, R. A., & Isfita, M. F. (2026). *Cross-Dataset Transcriptomic Characterization of the Mitophagy Receptor FUNDC1 Reveals Consistent Downregulation in Parkinson's Disease*. GSTU Interdisciplinary Summit 2026, Gopalganj, Bangladesh.

**Abstract ID:** GIS2026-LFC-0004

---

# Related References

1. Guo X, et al. FUNDC1-dependent mitophagy ameliorate motor neuron death in an amyotrophic lateral sclerosis mouse model. *Neurobiology of Disease*. 2024;197:106534.  
   DOI: 10.1016/j.nbd.2024.106534

2. Chun KY, Kim SN. Integrative analysis of plasma and substantia nigra in Parkinson's disease: unraveling biomarkers and insights from the lncRNA–miRNA–mRNA ceRNA network. *Frontiers in Aging Neuroscience*. 2024;16.  
   DOI: 10.3389/fnagi.2024.1388655

3. Liu H, et al. The role of FUNDC1 in mitophagy, mitochondrial dynamics and human diseases. *Biochemical Pharmacology*. 2021;194:114891.  
   DOI: 10.1016/j.bcp.2021.114891

---

# Authors

**Rokshana Akter Rubi**  
Bioinformatics Engineering  
Department of Computer Science and Mathematics  
Bangladesh Agricultural University  
Mymensingh, Bangladesh

**Mumtahina Fatema Isfita**  
Bioinformatics Engineering  
Department of Computer Science and Mathematics  
Bangladesh Agricultural University  
Mymensingh, Bangladesh

---

# Disclaimer

This project is an independent bioinformatics re-analysis of publicly available transcriptomic datasets. The findings are exploratory and should not be interpreted as clinical diagnostic evidence or as proof of a causal role of FUNDC1 in Parkinson's disease.
