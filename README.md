# SCOUT: Spatially Consistent Gene Programs Under Phenotype Enrichment

This repository contains the code used to build the datasets and generate the patches for SCOUT.

**Labeled dataset:** [smtran8/hest-1k-labeled](https://huggingface.co/datasets/smtran8/hest-1k-labeled)
# Overview
In this paper, we derive our data from the Spatial Transcriptomics dataset HEST-1k. [HEST-1k](https://huggingface.co/datasets/MahmoodLab/hest) is a public collection of spatial transcriptomics profiles from human and mouse tissue, curated by the Mahmood Lab ([Jaume et al., NeurIPS 2024](https://arxiv.org/abs/2406.16192)). It contains 1,276 samples, each paired with an aligned H&E-stained whole-slide image and metadata. The full list of samples, with organ, technology and disease annotations, is available in the [metadata file](https://huggingface.co/datasets/MahmoodLab/hest/blob/main/HEST_v1_3_0.csv).

The source data provides spatial coordinates and gene expression for each spot, along with a class for each segmented nucleus, but no spot-level labels. We derive these labels by assigning each spot the majority class of the nuclei it contains.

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


# Patches Generation

## Phenotype-Weighted Spatial Graph

We build a k-nearest-neighbor (kNN) graph $`G = (V, E)`$ from the spatial coordinates, where each node is a spot. Each edge is weighted by the phenotype labels of the two spots it connects:

| Edge type | Condition | Weight |
|---|---|---|
| Target–target | Both spots have the target label | 2.0 |
| Same non-target | Both spots share a label other than the target | 1.0 |
| Boundary | The spots have different labels | 0.01 |

This scheme favors grouping target spots together and discourages communities from crossing phenotype boundaries.

## Community Detection and Patch Selection

We apply Leiden community detection to the weighted graph to obtain candidate spatial communities. Let $`V_t \subseteq V`$ be the set of spots with the target label. For a candidate community $`Q \subseteq V`$, the target-phenotype enrichment is

```math
\eta(Q) = \frac{\lvert Q \cap V_t \rvert}{\lvert Q \rvert}
```

A community is retained as a phenotype-enriched patch if it satisfies both criteria:

1. Its enrichment $`\eta(Q)`$ is at least a prescribed threshold.
2. It contains at least a minimum number of spots.

The retained patches are denoted $`P_1, P_2, \ldots`$ in decreasing order of size, so $`P_i`$ is the $`i`$-th largest patch.

## All-Target Patch

We also construct a patch containing every target-labeled spot:

```math
P_{\text{all}} = V_t
```

The localized patches $`P_i`$ evaluate gene programs within individual phenotype-enriched tissue regions, whereas $`P_{\text{all}}`$ evaluates common support across the complete target-labeled population.

## Additional Patch Geometries

Each localized patch $`P_j`$ is evaluated under two geometries.

**Non-convex (NC).** The original community membership:

```math
P_j^{\mathrm{NC}} = P_j
```

**Convex (C).** All spots that lie within the convex hull of the original patch:

```math
\tilde{P}_j^{\mathrm{C}} = \left\{ i \in V : c_i \in \mathrm{ConvHull}\{ c_u : u \in P_j^{\mathrm{NC}} \} \right\}
```

where $`c_i`$ denotes the spatial coordinates of spot $`i`$.

Because convex expansion may introduce non-target spots, we recompute the target-phenotype enrichment after expansion. We retain the convex patch, $`P_j^{\mathrm{C}} = \tilde{P}_j^{\mathrm{C}}`$, only if it still satisfies the enrichment threshold. Otherwise, the convex configuration is marked as not applicable.

No convex variant is constructed for $`P_{\text{all}}`$, since it represents all target-labeled spots independently of their geometry.
