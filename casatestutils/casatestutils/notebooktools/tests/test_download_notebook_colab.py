# Example usage functions
def example_download_public():
    """Example: Download a public notebook."""
    downloader = ColabDownloader()
    
    # Replace with your file ID
    file_id = "1abc123def456"
    output_path = "my_notebook.ipynb"
    
    downloader.download_from_public_url(file_id, output_path)


def example_download_with_auth():
    """Example: Download a private notebook with authentication."""
    # First time: provide path to credentials.json from Google Cloud Console
    downloader = ColabDownloader(credentials_path="credentials.json")
    
    # Authenticate (opens browser first time)
    downloader.authenticate()
    
    # Replace with your file ID
    file_id = "1abc123def456"
    output_path = "my_notebook.ipynb"
    
    downloader.download_from_drive_api(file_id, output_path)


def example_download_from_url():
    """Example: Download from a full Colab URL."""
    downloader = ColabDownloader()
    
    # Extract file ID from URL
    colab_url = "https://colab.research.google.com/drive/1abc123def456"
    file_id = downloader.extract_file_id(colab_url)
    
    downloader.download_from_public_url(file_id, "my_notebook.ipynb")
