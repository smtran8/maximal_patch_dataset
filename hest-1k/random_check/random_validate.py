import scanpy as sc
import ast

def validate_sample(h5ad_path: str):
    """
    Random validation check for a processed h5ad file.
    Checks:
        1. Spatial coordinates (x, y)
        2. Gene expression shape and range
        3. Label distribution and unique classes
    """
    
    print(f"Loading {h5ad_path}...")
    adata = sc.read_h5ad(h5ad_path)
    print(f"Loaded successfully.")
    
    print(f"\n{'='*50}")
    print(f"OVERVIEW")
    print(f"{'='*50}")
    print(f"Number of spots: {adata.n_obs}")
    print(f"Number of genes: {adata.n_vars}")
    
    # --- Check 1: Spatial Coordinates ---
    print(f"\n{'='*50}")
    print(f"CHECK 1: SPATIAL COORDINATES")
    print(f"{'='*50}")
    
    if 'spatial' in adata.obsm:
        coords = adata.obsm['spatial']
        print(f"Coordinates shape: {coords.shape}")
        print(f"X range: {coords[:, 0].min():.2f} → {coords[:, 0].max():.2f}")
        print(f"Y range: {coords[:, 1].min():.2f} → {coords[:, 1].max():.2f}")
        print(f"Any NaN in coordinates: {any(coords.flatten() != coords.flatten())}")
        print(f"First 3 coordinates:")
        for i in range(3):
            print(f"  Spot {i}: ({coords[i, 0]:.2f}, {coords[i, 1]:.2f})")
    else:
        print("WARNING: No spatial coordinates found in obsm['spatial']")
    
    # --- Check 2: Gene Expression ---
    print(f"\n{'='*50}")
    print(f"CHECK 2: GENE EXPRESSION")
    print(f"{'='*50}")
    
    import numpy as np
    from scipy.sparse import issparse
    
    X = adata.X.toarray() if issparse(adata.X) else adata.X
    
    print(f"Expression matrix shape: {X.shape}")
    print(f"Min value: {X.min():.4f}")
    print(f"Max value: {X.max():.4f}")
    print(f"Mean value: {X.mean():.4f}")
    print(f"Sparsity: {(X == 0).sum() / X.size * 100:.1f}% zeros")
    print(f"First 5 gene names: {adata.var_names[:5].tolist()}")
    print(f"Last 5 gene names: {adata.var_names[-5:].tolist()}")
    
    # Check for duplicate gene names
    duplicate_count = len(adata.var_names) - len(set(adata.var_names.tolist()))
    print(f"Duplicate gene names: {duplicate_count}")
    
    # --- Check 3: Labels ---
    print(f"\n{'='*50}")
    print(f"CHECK 3: LABELS")
    print(f"{'='*50}")
    
    if 'labels' in adata.obs:
        labels_raw = adata.obs['labels'].astype(str)  # Ensure it's string type for parsing
        
        # Parse labels back from string to list
        def parse_label(label_str):
            try:
                return ast.literal_eval(label_str)
            except:
                return label_str
        
        labels_parsed = labels_raw.apply(parse_label)
        
        # Count unique classes
        class_counts = {}
        na_count = 0
        NA_VARIANTS = [['N/A'], ['NA'], 'N/A', 'NA']
        for label in labels_parsed:
            if label in NA_VARIANTS:
                na_count += 1
            else:
                for cls in label:
            # Extra safety - skip if individual class is an NA string
                    if cls in ('N/A', 'NA'):
                        na_count += 1
                    else:
                        class_counts[cls] = class_counts.get(cls, 0) + 1
        
        total = len(labels_parsed)
        labeled = total - na_count
        
        print(f"Total spots: {total}")
        print(f"N/A spots: {na_count} ({na_count/total*100:.1f}%)")
        print(f"Labeled spots: {labeled} ({labeled/total*100:.1f}%)")
        
        print(f"\nUnique classes found:")
        for cls, count in sorted(class_counts.items(), key=lambda x: x[1], reverse=True):
            print(f"  {cls}: {count} spots ({count/labeled*100:.1f}%)")
        
        # Flag any unexpected classes
        expected_classes = {'Connective', 'Neoplastic', 'Inflammatory', 'Epithelial', 'Dead'}
        found_classes = set(class_counts.keys())
        na_classes = {'N/A', 'NA'}
        unexpected = found_classes - expected_classes - na_classes
        
        if unexpected:
            print(f"\nUNEXPECTED CLASSES FOUND: {unexpected}")
        else:
            print(f"\nAll classes are within expected 5 classes")
            
    else:
        print("WARNING: No labels found in obs['labels']")
    
    print(f"\n{'='*50}")
    print(f"VALIDATION COMPLETE")
    print(f"{'='*50}")


if __name__ == "__main__":
    validate_sample("hest-1k/random_check/MISC30_final.h5ad")#In the treated folder 