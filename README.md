# SCOUT: Spatially Consistent Gene Programs Under Phenotype Enrichment

This repository contains the code used to build the datasets and generate the patches for SCOUT.

**Labeled dataset:** [smtran8/hest-1k-labeled](https://huggingface.co/datasets/smtran8/hest-1k-labeled)
# Overview

We derive spot-level cell-type labels for [HEST-1k](https://huggingface.co/datasets/MahmoodLab/hest). The source data provides spatial coordinates and gene expression for each spot, along with a class for each segmented nucleus, but no spot-level labels. We assign each spot the majority class of the nuclei it contains.

## Nucleus Classes

Nucleus segmentations are provided in the `cellvit_seg` directory of HEST-1k.

| Classes used by SCOUT| Name in HEST-1k |
|---|---|
| Neoplastic epithelial | Neoplastic |
| Non-neoplastic epithelial | Epithelial |
| Stromal | Connective |
| Inflammatory | Inflammatory |
| Necrotic | Dead |

## Labeling Procedure

For each spot with center coordinates (x, y) and radius r:

1. Identify all nuclei whose distance from the spot center is less than r.
2. Count these nuclei by class.
3. Assign the most frequent class as the spot label.

The radius r depends on the profiling technology (e.g., Visium or Xenium).

In case of ties by classes, we take all classes that share the highest count.

## Output Format

Each sample is saved as an `.h5ad` file containing spatial coordinates, gene expression values and spot labels:

```python
import scanpy as sc

adata = sc.read_h5ad("path/to/sample.h5ad")
labels = adata.obs["labels"]
```

## Data Availability

We applied this procedure to all 1,276 samples (spatial transcriptomics profiles) in HEST-1k. Each output file is about 10–20 MB, and the labeled dataset is hosted on [Hugging Face](https://huggingface.co/datasets/smtran8/hest-1k-labeled).

Tasks: Find cancer distribution, for example kindey or breast cancer => How many percent; for each type, decide whatever technology they are having. Check 8.1, 8.2, 8.3 => We think they are supposed to find patches => Check if they do have this?

https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.community.louvain.louvain_communities.html

April 19th Update: Run Leiden Algorithm + Convex Polygon algorithm on 10 samples in breast cancer. <br/>
Breast Cancer - IDC - Spatial Transcriptomics (2016 method): SPA100 and SPA101 <br/>
Breast Cancer - IDC - Visium: TENX 13 and TENX14 <br/>
Breast Cancer - IDC - Visium HD: TENX161 and TENX162 <br/>
Breast Cancer - IDC - Xenium: TENX191 and TENX192 <br/>

 <br/> New task: Find research papers about methods of selecting genes from ST data (describe some possible diseases) - PubMed and Google Scholar

 July 14th - Run some new samples - Target different samples + Retrieve the Master File for Professors
  <br/>
 Cancer: INT10 - Kidney and MEND162 - Prostate - Human
  <br/>
 Diseased: TENX164 - Lymphoid - Human   <br/>
 Genetically Modified: NCBI806 - Brain - Mouse
  <br/>
 Healthy: MEND123 - Brain - Mouse and MEND96 - Bowel - Human
  <br/>
 Treated: MISC13 - Lung - Human
  <br/>
 Tumor: MISC52 - Bowel - Human


 Continue 2 sections: Domain Identification and Spatially Variable Gene Selection. Create an ORCID ID
