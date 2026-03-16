from extract import *
import shapely.wkb as wkb
import scanpy as sc
from scipy.sparse import csr_matrix
import os
#Call loading function in extract.py  
def load_data_aggregate(h5ad_path: str, parquet_path: str):
    
    print(f"Loading data from {h5ad_path}...")
    df_spots = load_st_data(h5ad_path) 
    #print(f"\nFiltering spots on tissue only")
    #adata = sc.read_h5ad(h5ad_path)
    #in_tissue_mask = adata.obs["in_tissue"].values == 1
    #df_spots = df_spots[in_tissue_mask].reset_index(drop=True) 
    #print(f"\nOn tissue spots remaining {len(df_spots)}")
    # #The dataset already filters out the spots that are not on the tissue, so we have 11845 spots remaining
    
    #Get spot radius
    
    print("\nExtracting spot radius")
    radius = get_spot_radius(h5ad_path)
    
    #Load CellVit data
    print("\nLoading CellVit data...")
    
    nuclei_raw = pd.read_parquet(parquet_path, engine = 'fastparquet')
    
    print(f"Loaded {len(nuclei_raw)} nuclei from CellVit")
    
    #Decode geometry from WKB to Shapely objects
    
    nuclei_raw['geometry'] = nuclei_raw['geometry'].apply(wkb.loads)#After the 1st run, erase this line because the parquet is already transformed 
    nuclei_raw['centroid_x'] = nuclei_raw['geometry'].apply(lambda geom: geom.centroid.x)
    nuclei_raw['centroid_y'] = nuclei_raw['geometry'].apply(lambda geom: geom.centroid.y)
    
    #Keep only the data that we need
    
    nuclei = nuclei_raw[['centroid_x', 'centroid_y', 'class']].reset_index(drop=True)
    print(f"\nProcessed nuclei data with centroids. Total nuclei: {len(nuclei)}")
    
    return df_spots, nuclei, radius

def aggregate_labels(df_spots: pd.DataFrame, nuclei: pd.DataFrame, radius:float):
    nuclei_x = nuclei['centroid_x'].values
    nuclei_y = nuclei['centroid_y'].values
    nuclei_classes = nuclei['class'].values
    
    labels = []
    
    total_spots = len(df_spots)
    na_count = 0
    tie_count = 0
    
    print(f"Aggregating labels for {total_spots} spots...")
    for i, row in df_spots.iterrows():
        spot_x = row['x']
        spot_y = row['y']
        
        distances = np.sqrt((nuclei_x - spot_x) ** 2 + (nuclei_y - spot_y) ** 2)
        within_radius = nuclei_classes[distances <= radius]
        
        if len(within_radius) == 0:#Handle empty spots
            labels.append(['NA'])
            na_count += 1
            continue
        #Count each class
        unique_classes, counts = np.unique(within_radius, return_counts=True)
        
        max_count = counts.max()
        winning_classes = unique_classes[counts == max_count].tolist()
        
        if len(winning_classes) > 1:
            tie_count += 1
            
        labels.append(winning_classes)
        
        #Progress update every 1000 spots
        if (i + 1) % 1000 == 0:
            print(f"Processed {i + 1}/{total_spots} spots...")
            
    print(f"Aggregation complete. NA count: {na_count}, Tie count: {tie_count}")
    #print(f"Single label spots: {total_spots - na_count - tie_count}")
            
    return pd.Series(labels, name='labels')   
    
def build_final_output(df_spots: pd.DataFrame, labels: pd.Series, output_dir: str, sample_id:str):
    #Append label columns to spot matrix
    final_df= df_spots.copy()
    final_df['labels'] = labels.values 
    print(f"Final matrix shape: {final_df.shape}")
    
    #print(f"Columns: {list(final_df.columns[:5])} ... {list(final_df.columns[-3:])}")
    
    #Label Distribution Summary
    #print("\n=== LABEL DISTRIBUTION ===")
    #na_count = final_df['labels'].apply(lambda x: x == ['NA']).sum()#Note that if we put 'N/A', it will be 0 for NA because we already defined it as lists
    #labeled_count = final_df['labels'].apply(lambda x: x != ['NA']).sum()
    #print(f"N/A spots: {na_count} ({na_count/len(final_df)*100:.1f}%)")
    #print(f"Labeled spots: {labeled_count} ({labeled_count/len(final_df)*100:.1f}%)")
    
    #Classes Breakdown:
    #class_counts = {}
    #for label in final_df['labels']:
        #if label != ['NA']:
            #for cls in label:
                #class_counts[cls] = class_counts.get(cls, 0) + 1
    
    #print("\nClass breakdown:")
    #for cls, count in sorted(class_counts.items(), key=lambda x: x[1], reverse=True):
        #print(f"  {cls}: {count} spots ({count/labeled_count*100:.1f}%)")
        
        
    #Save as CSV:
    os.makedirs(output_dir, exist_ok=True)
    csv_path = os.path.join(output_dir, f"{sample_id}_final.csv")
    final_df.to_csv(csv_path, index=False)
    print(f"\nCSV saved to: {csv_path}")
    
    #Save as .h5ad:
    #What if some genes are named 'x' or 'y'? => Slicing
    gene_cols = final_df.columns[2:-1].tolist()
    expression_matrix = csr_matrix(final_df[gene_cols].values)
    adata_out = sc.AnnData(X=expression_matrix)# In cancer_genetically_modified, we have 48 duplicate genes, so we have to handle this
    adata_out.var_names = gene_cols
    adata_out.obsm['spatial'] = final_df[['x', 'y']].values
    adata_out.obs['labels'] = labels.apply(str).values #Note that some labels are lists; some are just strings 'NA' => Convert all to lists
    
    #Save:
    h5ad_path = os.path.join(output_dir, f"{sample_id}_final.h5ad")
    adata_out.write_h5ad(h5ad_path)
    print(f"h5ad saved to: {h5ad_path}")
    
    return final_df

if __name__ == "__main__":
    H5AD_PATH = 'hest-1k/data/TENX95/st/TENX95.h5ad'
    PARQUET_PATH = 'hest-1k/data/TENX95/cellvit_seg/TENX95_cellvit_seg.parquet'
    OUTPUT_DIR = 'hest-1k/output/TENX95'
    SAMPLE_ID = 'TENX95'
    #1: Load data
    df_spots, nuclei, radius = load_data_aggregate(H5AD_PATH, PARQUET_PATH)
    #2: Aggregate labels
    labels = aggregate_labels(df_spots, nuclei, radius)
    #3: Build final matrix and save
    final_df = build_final_output(df_spots, labels, OUTPUT_DIR, SAMPLE_ID)
    
    print(f"Saved final output to {OUTPUT_DIR}")
    #print("\nData Check")
    #print("\nCheck first x,y coordinates and a couple of genes")
    #print(final_df.iloc[:5, :5])
    #print("\nCheck labels and coordinates for a few random spots")
    #print(final_df[['x', 'y', 'labels']].iloc[3400:3410])