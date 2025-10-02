#!/usr/bin/env python3
"""Download a Jupyter Notebook from a git repository.

This utility tries to download the notebook via a GitHub raw URL when the
repository is hosted on GitHub. If that isn't possible it will clone the
repository (to a temp dir) and copy the requested file.

Functions are written to be testable; a small CLI wrapper is included.
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import tempfile
from typing import Optional
from urllib.parse import urlparse

import requests


class DownloadError(RuntimeError):
    pass


def parse_github_repo(url: str) -> Optional[tuple[str, str]]:
    """If url is a GitHub repo URL, return (owner, repo) else None.

    Accepts urls like:
    - https://github.com/owner/repo
    - git@github.com:owner/repo.git
    - https://github.com/owner/repo.git
    """
    # Normalize
    if url.startswith("git@github.com:"):
        path = url.split("git@github.com:", 1)[1]
    else:
        parsed = urlparse(url)
        if parsed.netloc.endswith("github.com"):
            path = parsed.path.lstrip("/")
        else:
            return None

    if path.endswith(".git"):
        path = path[: -len(".git")]

    parts = path.split("/")
    if len(parts) >= 2:
        owner, repo = parts[0], parts[1]
        return owner, repo
    return None


def download_raw_github(owner: str, repo: str, path_in_repo: str, branch: str = "main") -> bytes:
    raw_url = f"https://raw.githubusercontent.com/{owner}/{repo}/{branch}/{path_in_repo}"
    r = requests.get(raw_url, timeout=15)
    if r.status_code == 200:
        return r.content
    raise DownloadError(f"GitHub raw download failed ({r.status_code}) for {raw_url}")


def clone_and_copy(repo_url: str, path_in_repo: str, branch: Optional[str], dest_path: str) -> None:
    # Clone into temp dir
    with tempfile.TemporaryDirectory() as tmp:
        cmd = ["git", "clone", "--depth", "1"]
        if branch:
            cmd += ["--branch", branch]
        cmd += [repo_url, tmp]
        try:
            subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        except FileNotFoundError as exc:
            raise DownloadError("git not found: please install git or use a GitHub URL") from exc
        except subprocess.CalledProcessError as e:
            raise DownloadError(f"git clone failed: {e.stderr.decode().strip()}") from e

        src = os.path.join(tmp, path_in_repo)
        if not os.path.exists(src):
            raise DownloadError(f"requested file not found in repo: {path_in_repo}")
        os.makedirs(os.path.dirname(dest_path) or ".", exist_ok=True)
        shutil.copyfile(src, dest_path)


def download_notebook_github(repo_url: str, path_in_repo: str, dest: str, branch: Optional[str] = None, method: str = "auto") -> None:
    """Download a notebook from repo_url/path_in_repo and save to dest.

    method: 'auto'|'raw'|'git'. 'raw' only applies to GitHub repos (uses raw.githubusercontent).
    """
    if method not in ("auto", "raw", "git"):
        raise ValueError("method must be one of auto|raw|git")

    owner_repo = parse_github_repo(repo_url)
    branch = branch or "main"
    print(f"Downloading notebook from {repo_url} (branch={branch})...")
    if method in ("auto", "raw") and owner_repo is not None:
        owner, repo = owner_repo
        try:
            data = download_raw_github(owner, repo, path_in_repo, branch=branch)
            os.makedirs(os.path.dirname(dest) or ".", exist_ok=True)
            with open(dest, "wb") as f:
                f.write(data)
            return
        except (requests.RequestException, DownloadError):
            if method == "raw":
                raise
            # else fall back to git

    # fallback: clone and copy
    clone_and_copy(repo_url, path_in_repo, branch if branch else None, dest)


def _cli() -> int:
    parser = argparse.ArgumentParser(description="Download a Jupyter notebook from a git repository")
    parser.add_argument("repo", help="Repository URL (https or ssh) or local path")
    parser.add_argument("path", help="Path to notebook inside repository (e.g. notebooks/example.ipynb)")
    parser.add_argument("--branch", help="Branch or ref to use (default: main)", default=None)
    parser.add_argument("--dest", help="Destination path (default: basename of path)")
    parser.add_argument("--method", choices=("auto", "raw", "git"), default="auto", help="Download method")
    args = parser.parse_args()

    dest = args.dest or os.path.basename(args.path)
    try:
        download_notebook(args.repo, args.path, dest, branch=args.branch, method=args.method)
        print(f"Saved notebook to {dest}")
        return 0
    except (DownloadError, requests.RequestException) as exc:
        print(f"Error: {exc}")
        return 2


if __name__ == "__main__":
    raise SystemExit(_cli())
