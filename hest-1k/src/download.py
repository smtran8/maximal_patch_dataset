import os 
import zipfile
from dotenv import load_dotenv
from huggingface_hub import login, snapshot_download
from tqdm import tqdm

load_dotenv()
token = os.getenv("HF_TOKEN")
login(token=token)

def download_hest1k_sample(sample_ids: list, base_dir: str):
    """Here I download 1 sample from the HEST-1k dataset.
    Args:
        sample_ids: list of sample ids to download
        local_dir: local directory to save the downloaded files
    """

    for id in sample_ids:
        local_dir = os.path.join(base_dir, id)
        os.makedirs(local_dir, exist_ok=True)
        print(f"Downloading sample {id} to {local_dir}...")  
            
        snapshot_download(
        repo_id = "MahmoodLab/hest",
        allow_patterns=[
                f"st/{id}.*",           # st/ folder
                f"cellvit_seg/{id}_cellvit_seg.*",  # cellvit_seg/ folder
                f"metadata/{id}.*",     # metadata/ folder
            ],#Only allow the data we need => save time and space 
        local_dir = local_dir,
        repo_type = "dataset",
    )
    print(f"Download {id} completed")
    
def unzip_cellvit(local_dir: str):
    """Unzip Cellvit files after downloading."""
    seg_dir = os.path.join(local_dir, 'cellvit_seg')
    if not os.path.exists(seg_dir):
        print("No cellvit_seg folder found. Skipping.")
        return
    zip_files = [f for f in os.listdir(seg_dir) if f.endswith('.zip')]
    if not zip_files:
        print("No zip files found. Skipping.")
        return  
    
    print(f"Unzipping {len(zip_files)} files...")
    for filename in tqdm(zip_files):
        file_path = os.path.join(seg_dir, filename)
        with zipfile.ZipFile(file_path, 'r') as zip_ref:
            zip_ref.extractall(seg_dir)
    print("Done zipping")
    
#Now, let's starrt with 1 sample:

if __name__ == "__main__":
    sample_ids = ["TENX95"] 
    base_dir = "hest-1k/data"
    
    download_hest1k_sample(sample_ids, base_dir)
    for id in sample_ids:
        unzip_cellvit(os.path.join(base_dir, id))