Dataset and Patch Generation processes used for Paper: SCOUT - Spatially Consistent Gene PrOgrams Under PhenoType Enrichment

I) Reference Dataset: [HEST-1K](https://huggingface.co/datasets/MahmoodLab/hest) 
   - Data already had spatial coordinates and gene expression values; however, the labels need to be extracted through each nucleus classes that form a spatial spot.
   - Strategy: Even if they do not have label per spot, they DO have label per nucleus that creates that spot. Nucleus is stored inside folder cellvit_seq when download the input data.<br/>
   <br/>
   +Each nucelus is devided into 5 classes: Neoplastic Epithelial (Referred by the dataset as Neoplastic), Non-Neoplastic Epithelial (Referred by the dataset as Epithelial), Stromal (Referred by the dataset as Connective), Inflammatory (kept in dataset) and Necrotic (Referred as Dead in the dataset). As agreed, we would take one label per spot; so the label with the highest number of nucleus in a spot will become the label of that spot<br/>
   <br/>
   - In this dataset, each spatial spot is represented by a specific radius (call this r), calculated by nano-meters; r could vary based on the technology (Vissium, Xenium) for example <br/>
   + Within a given radius, there would be a number of nucleus that form a spot => The label of nucleus should be the label of spots that we need. <br/>
   + Therefore, for every spots in a sample, I take their spatial coordinates (x,y) and the given radius (r), I can easily find all the nuclei within that spot range, by setting their distance < radius. <br/>
   + For a sample, my final output would be a .h5ad file that has spatial coordinates, gene expressions and lastly, another column with labels. To access this, simply use: <br/>
   adata_out.obs['labels'] (#With adata_out being the file .h5ad)
<br/>
I repeat the same process for all 1276 samples (or ST profiles). However since for each sample the final output would be around 10-20MB, I have to use Hugging Face to store the dataset. It can be accessed at: <br/>

https://huggingface.co/datasets/smtran8/hest-1k-labeled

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
