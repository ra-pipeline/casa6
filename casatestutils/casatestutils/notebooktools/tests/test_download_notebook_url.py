# Example usage functions
def example_download_from_github():
    """Example: Download notebook from GitHub."""
    downloader = NotebookDownloader()
    
    url = "https://github.com/jakevdp/PythonDataScienceHandbook/blob/master/notebooks/01.00-IPython-Beyond-Normal-Python.ipynb"
    path = downloader.download(url, "python_handbook.ipynb")
    
    # Get info
    info = downloader.get_notebook_info(path)
    print(f"Downloaded notebook has {info['total_cells']} cells")


def example_download_from_gist():
    """Example: Download notebook from GitHub Gist."""
    downloader = NotebookDownloader()
    
    url = "https://gist.github.com/username/gist_id"
    path = downloader.download(url)
    print(f"Saved to: {path}")


def example_download_multiple():
    """Example: Download multiple notebooks."""
    downloader = NotebookDownloader()
    
    urls = [
        "https://github.com/user/repo/blob/main/notebook1.ipynb",
        "https://github.com/user/repo/blob/main/notebook2.ipynb",
    ]
    
    results = downloader.download_multiple(urls, output_dir="notebooks")
    print(f"Downloaded {len([r for r in results if r])} notebooks")