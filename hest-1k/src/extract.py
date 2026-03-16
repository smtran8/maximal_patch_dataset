import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import issparse

def load_st_data(h5ad_path: str):
    print(f"Loading data from {h5ad_path}...")
    adata = sc.read_h5ad(h5ad_path)
    print(f"Loaded: {adata.n_obs} spots x {adata.n_vars} genes")
    
    coords = adata.obsm['spatial']
    coords_df = pd.DataFrame(coords, columns=['x', 'y'])
    
    if issparse(adata.X):
        expression_matrix = adata.X.toarray()
    else:
        expression_matrix = adata.X
        
    expression_df = pd.DataFrame(
        expression_matrix,
        columns=adata.var_names
    )
    
    result_df = pd.concat([coords_df, expression_df], axis=1)
    
    print(f"Extraction complete. Matrix shape: {result_df.shape}")
    #print(f"Columns: x, y + {len(adata.var_names)} genes")
    
    return result_df


def get_spot_radius(h5ad_path:str):
    adata = sc.read_h5ad(h5ad_path)
    sample_key = list(adata.uns['spatial'].keys())[0] #Get the first key, which is the sample Name, e.g., "TENX95"
    
    diameter = adata.uns['spatial'][sample_key]['scalefactors']['spot_diameter_fullres'] #This code is just to extract the spot diameter based on how they build the adata.uns 
    radius = diameter / 2
    
    print(f"Spot diameter (pixels): {diameter:.4f}")
    print(f"Spot radius (pixels): {radius:.4f}")
    
    return radius


if __name__ == "__main__":
    H5AD_PATH = 'hest-1k/data/TENX95/st/TENX95.h5ad'
    
    # Test extraction
    df = load_st_data(H5AD_PATH)
    print("\n=== FIRST 5 ROWS ===")
    print(df.iloc[:5, :5])  # show first 5 rows, first 5 columns only
    
    print("\n=== DATAFRAME SHAPE ===")
    print(df.shape)         # should be (11845, 543) — 11845 spots, 2 coords + 541 genes
    
    # Test radius extraction
    print("\n=== SPOT RADIUS ===")
    radius = get_spot_radius(H5AD_PATH)
    
    
    #Note that there are some spots that are not on the tissue; therefore, zero gene expression. We will filter this out by setting adata.obs["in_tissue"] == 1
    
    