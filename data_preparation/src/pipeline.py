import os
import shutil
import pandas as pd
from dotenv import load_dotenv
from pathlib import Path
from huggingface_hub import HfApi
from download import download_hest1k_sample
from aggregate import load_data_aggregate,aggregate_labels, build_final_output


env_path = Path(__file__).resolve().parents[2] / '.env'
load_dotenv(dotenv_path=env_path)

HF_TOKEN = os.getenv("HF_TOKEN_WRITE")
HF_REPO_ID = "smtran8/hest-1k-labeled"
BASE_DATA_DIR = "hest-1k/data"
BASE_OUTPUT_DIR = "hest-1k/output"

DISEASE_FOLDER_MAP = {
    'Cancer': 'Cancer',
    'Diseased': 'Diseased',
    'Healthy': 'Healthy',
    'Treated': 'Treated',
    'Tumor': 'Tumor',
    'Genetically modified': 'Genetically modified',
    'Cancer/Genetically modified': 'Cancer_Genetically_Modified' #Change folder name for better control
}

def push_to_huggingface(local_path: str, repo_path: str):
    api = HfApi()
    api.upload_file(
        path_or_fileobj=local_path,
        path_in_repo=repo_path,
        repo_id=HF_REPO_ID,
        repo_type="dataset",
        token=HF_TOKEN
    )
    print(f"Pushed to HuggingFace: {repo_path}")
    
def delete_raw_data(sample_id: str):
    """Delete raw downloaded data for a sample to free up space."""
    raw_path = os.path.join(BASE_DATA_DIR, sample_id)
    if os.path.exists(raw_path):
        shutil.rmtree(raw_path)#Command to delete raw data
        print(f"Deleted raw data for {sample_id}")

def process_sample(sample_id: str, disease_folder: str):
    """
    Full pipeline for one sample:
    Download → Process → Push → Delete raw data
    
    Args:
        sample_id: e.g. 'NCBI806'
        disease_folder: e.g. 'Genetically_Modified'
    """
    print(f"\n{'='*50}")
    print(f"Processing {sample_id} ({disease_folder})")
    print(f"{'='*50}")
    
    # --- Paths ---
    h5ad_path = os.path.join(BASE_DATA_DIR, sample_id, 'st', f'{sample_id}.h5ad')
    parquet_path = os.path.join(BASE_DATA_DIR, sample_id, 'cellvit_seg', f'{sample_id}_cellvit_seg.parquet')
    output_dir = os.path.join(BASE_OUTPUT_DIR, sample_id)
    
    
    # --- Step 1: Download ---
    print(f"\n[1/4] Downloading {sample_id}...")
    download_hest1k_sample([sample_id], BASE_DATA_DIR)
    
    # --- Step 2: Process ---
    print(f"\n[2/4] Processing {sample_id}...")
    df_spots, nuclei, radius = load_data_aggregate(h5ad_path, parquet_path)
    labels = aggregate_labels(df_spots, nuclei, radius)
    build_final_output(df_spots, labels, output_dir, sample_id)
    
    # --- Step 3: Push to HuggingFace ---
    print(f"\n[3/4] Pushing {sample_id} to HuggingFace...")
    h5ad_output = os.path.join(output_dir, f'{sample_id}_final.h5ad')
    repo_path = f"{disease_folder}/{sample_id}_final.h5ad"
    push_to_huggingface(h5ad_output, repo_path)
    
    # --- Step 4: Delete raw data and disk output ---
    print(f"\n[4/4] Cleaning up raw data for {sample_id}...")
    delete_raw_data(sample_id)
    shutil.rmtree(output_dir)
    print(f"Deleted output directory for {sample_id}")
    print(f"\n{sample_id} complete!")
    
    
def run_pipeline(disease_states: list, start_from: int = 0):
    """
    Run the full pipeline for all samples matching the given disease states.
    
    Args:
        disease_states: list of disease states to process
        e.g. ['Genetically modified']
    """
    # Load metadata
    print("Loading HEST metadata...")
    meta_df = pd.read_csv("hf://datasets/MahmoodLab/hest/HEST_v1_3_0.csv")
    
    # Filter by disease state
    filtered_df = meta_df[meta_df['disease_state'].isin(disease_states)]
    filtered_df = filtered_df.reset_index(drop=True)
    print(f"Found {len(filtered_df)} samples for disease states: {disease_states}")
    if (start_from > 0):
        print(f"Resuming from sample index {start_from} ({filtered_df.loc[start_from, 'id']})")
        filtered_df = filtered_df.iloc[start_from:]
    # Track progress
    total = len(filtered_df)
    completed = []
    
    for i, row in filtered_df.iterrows():
        sample_id = row['id']
        disease_folder = DISEASE_FOLDER_MAP[row['disease_state']]
        
        print(f"\nProgress: {len(completed)+1}/{total}")
        
        # Process sample — stop everything if error
        process_sample(sample_id, disease_folder)
        completed.append(sample_id)
    
    print(f"Pipeline complete!")
    print(f"Processed {len(completed)}/{total} samples")
    print(f"Completed: {completed}")
