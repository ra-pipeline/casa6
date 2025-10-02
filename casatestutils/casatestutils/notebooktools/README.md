# Notebook downloader

Utility to download a Jupyter notebook from a git repository. It will try a GitHub raw URL first when possible, otherwise it clones the repository and copies the file.

Usage:

python3 scripts/download_notebook.py <repo> <path/to/notebook.ipynb> [--dest out.ipynb] [--branch BR] [--method auto|raw|git]

Examples:

- Download from GitHub using raw URL (fast):
  python3 scripts/download_notebook.py https://github.com/owner/repo notebooks/example.ipynb --method raw

- Clone and copy from a local repo:
  python3 scripts/download_notebook.py /path/to/local/repo notebooks/example.ipynb --method git

Tests:

pip install -r requirements.txt
pytest -q
