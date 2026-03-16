from huggingface_hub import HfApi
from dotenv import load_dotenv
from pathlib import Path
import os

env_path = Path(__file__).resolve().parents[2] / '.env'
load_dotenv(dotenv_path=env_path)

token = os.getenv("HF_TOKEN_WRITE")
api = HfApi()
repo_id = "smtran8/hest-1k-labeled"
api.upload_file(
    path_or_fileobj="hest-1k/output/TENX95/TENX95_final.h5ad",
    path_in_repo = "TENX95/TENX95_final.h5ad", 
    repo_id = repo_id,
    repo_type = "dataset",
    token = token
)
#print("Successfully uploaded to Hugging Face at smtran8/hest-1k-labeled/TENX95/TENX95_final.h5ad")