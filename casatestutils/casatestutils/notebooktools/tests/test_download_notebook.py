import json
import subprocess
from pathlib import Path
from notebooktools.download_notebook import download_notebook


def init_local_repo_with_notebook(repo_dir: Path, nb_path: str, content: bytes):
    repo_dir.mkdir(parents=True, exist_ok=True)
    nb_full = repo_dir / nb_path
    nb_full.parent.mkdir(parents=True, exist_ok=True)
    nb_full.write_bytes(content)
    # init git repo and set local user config to avoid global dependency
    subprocess.run(["git", "init"], cwd=repo_dir, check=True, stdout=subprocess.PIPE)
    subprocess.run(["git", "config", "user.email", "test@example.com"], cwd=repo_dir, check=True)
    subprocess.run(["git", "config", "user.name", "Test User"], cwd=repo_dir, check=True)
    subprocess.run(["git", "add", "."], cwd=repo_dir, check=True, stdout=subprocess.PIPE)
    subprocess.run(["git", "commit", "-m", "add notebook"], cwd=repo_dir, check=True, stdout=subprocess.PIPE)


def test_download_from_local_repo(tmp_path):
    # create a local repo and commit a notebook
    repo = tmp_path / "repo"
    nb_path = "notebooks/example.ipynb"
    nb_json = {"cells": [], "metadata": {}, "nbformat": 4, "nbformat_minor": 2}
    content = json.dumps(nb_json).encode("utf-8")
    init_local_repo_with_notebook(repo, nb_path, content)

    dest = tmp_path / "downloaded.ipynb"
    # Use local path for repo URL (git clone accepts local paths)
    repo_url = str(repo)

    download_notebook(repo_url, nb_path, str(dest), method="git")

    assert dest.exists()
    assert dest.read_bytes() == content
# Tests for download_notebook
import json
import subprocess
from pathlib import Path

from notebooktools.download_notebook import download_notebook


def init_local_repo_with_notebook(repo_dir: Path, nb_path: str, content: bytes):
    repo_dir.mkdir(parents=True, exist_ok=True)
    nb_full = repo_dir / nb_path
    nb_full.parent.mkdir(parents=True, exist_ok=True)
    nb_full.write_bytes(content)
    # init git repo and set local user config to avoid global dependency
    subprocess.run(["git", "init"], cwd=repo_dir, check=True, stdout=subprocess.PIPE)
    subprocess.run(["git", "config", "user.email", "test@example.com"], cwd=repo_dir, check=True)
    subprocess.run(["git", "config", "user.name", "Test User"], cwd=repo_dir, check=True)
    subprocess.run(["git", "add", "."], cwd=repo_dir, check=True, stdout=subprocess.PIPE)
    subprocess.run(["git", "commit", "-m", "add notebook"], cwd=repo_dir, check=True, stdout=subprocess.PIPE)


def test_download_from_local_repo(tmp_path):
    # create a local repo and commit a notebook
    repo = tmp_path / "repo"
    nb_path = "notebooks/example.ipynb"
    nb_json = {"cells": [], "metadata": {}, "nbformat": 4, "nbformat_minor": 2}
    content = json.dumps(nb_json).encode("utf-8")
    init_local_repo_with_notebook(repo, nb_path, content)

    dest = tmp_path / "downloaded.ipynb"
    # Use local path for repo URL (git clone accepts local paths)
    repo_url = str(repo)

    download_notebook(repo_url, nb_path, str(dest), method="git")

    assert dest.exists()
    assert dest.read_bytes() == content
import json
import subprocess
from pathlib import Path

from notebooktools.download_notebook import download_notebook


def init_local_repo_with_notebook(repo_dir: Path, nb_path: str, content: bytes):
    repo_dir.mkdir(parents=True, exist_ok=True)
    nb_full = repo_dir / nb_path
    nb_full.parent.mkdir(parents=True, exist_ok=True)
    nb_full.write_bytes(content)
    # init git repo and set local user config to avoid global dependency
    subprocess.run(["git", "init"], cwd=repo_dir, check=True, stdout=subprocess.PIPE)
    subprocess.run(["git", "config", "user.email", "test@example.com"], cwd=repo_dir, check=True)
    subprocess.run(["git", "config", "user.name", "Test User"], cwd=repo_dir, check=True)
    subprocess.run(["git", "add", "."], cwd=repo_dir, check=True, stdout=subprocess.PIPE)
    subprocess.run(["git", "commit", "-m", "add notebook"], cwd=repo_dir, check=True, stdout=subprocess.PIPE)


def test_download_from_local_repo(tmp_path):
    # create a local repo and commit a notebook
    repo = tmp_path / "repo"
    nb_path = "notebooks/example.ipynb"
    nb_json = {"cells": [], "metadata": {}, "nbformat": 4, "nbformat_minor": 2}
    content = json.dumps(nb_json).encode("utf-8")
    init_local_repo_with_notebook(repo, nb_path, content)

    dest = tmp_path / "downloaded.ipynb"
    # Use local path for repo URL (git clone accepts local paths)
    repo_url = str(repo)

    download_notebook(repo_url, nb_path, str(dest), method="git")

    assert dest.exists()
    assert dest.read_bytes() == content