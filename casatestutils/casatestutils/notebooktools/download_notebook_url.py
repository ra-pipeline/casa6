"""
Download Jupyter notebooks from various URL sources.

Supports downloading from:
- Direct .ipynb URLs
- GitHub repositories
- GitHub Gist
- Raw URLs
- nbviewer links

Installation requirements:
    pip install requests nbformat
"""

import os
import re
import json
import argparse
from pathlib import Path
from typing import Optional, Tuple
from urllib.parse import urlparse, unquote

try:
    import requests
    import nbformat
    LIBS_AVAILABLE = True
except ImportError:
    LIBS_AVAILABLE = False
    print("Error: Required libraries not installed.")
    print("Run: pip install requests nbformat")
    exit(1)


class NotebookDownloader:
    """Class to handle downloading Jupyter notebooks from various sources."""
    
    def __init__(self, verify_ssl: bool = True, timeout: int = 30):
        """
        Initialize the downloader.
        
        Args:
            verify_ssl: Whether to verify SSL certificates
            timeout: Request timeout in seconds
        """
        self.session = requests.Session()
        self.session.headers.update({
            'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36'
        })
        self.verify_ssl = verify_ssl
        self.timeout = timeout
    
    def download(self, url: str, output_path: Optional[str] = None) -> str:
        """
        Download notebook from URL and save it.
        
        Args:
            url: URL to download from
            output_path: Local path to save (auto-generated if None)
            
        Returns:
            Path where notebook was saved
        """
        # Convert URL to raw format if needed
        raw_url = self.convert_to_raw_url(url)
        print(f"Downloading from: {raw_url}")
        
        # Download content
        response = self.session.get(
            raw_url,
            verify=self.verify_ssl,
            timeout=self.timeout
        )
        response.raise_for_status()
        
        # Validate it's a valid notebook
        try:
            print("Parsing notebook content...")
            notebook_content = response.json()
            nb = nbformat.reads(json.dumps(notebook_content), as_version=4)
        except (json.JSONDecodeError, nbformat.reader.NotJSONError) as e:
            raise ValueError(f"Downloaded content is not a valid Jupyter notebook: {e}")
        
        # Determine output path
        if output_path is None:
            output_path = self.generate_filename(url)
        
        # Ensure .ipynb extension
        if not output_path.endswith('.ipynb'):
            output_path += '.ipynb'
        
        # Create directory if needed
        Path(output_path).parent.mkdir(parents=True, exist_ok=True)
        
        # Save notebook
        with open(output_path, 'w', encoding='utf-8') as f:
            nbformat.write(nb, f)
        
        print(f"✓ Successfully downloaded to: {output_path}")
        return output_path
    
    def convert_to_raw_url(self, url: str) -> str:
        """
        Convert various URL formats to raw content URLs.
        
        Args:
            url: Input URL
            
        Returns:
            Raw content URL
        """
        # GitHub repository URLs
        if 'github.com' in url and '/blob/' in url:
            # Convert: github.com/user/repo/blob/branch/path
            # To: raw.githubusercontent.com/user/repo/branch/path
            url = url.replace('github.com', 'raw.githubusercontent.com')
            url = url.replace('/blob/', '/')
            return url
        
        # GitHub Gist URLs
        if 'gist.github.com' in url:
            # Extract gist ID and get raw URL
            gist_id = url.split('/')[-1].split('#')[0]
            # Get gist metadata to find .ipynb file
            api_url = f"https://api.github.com/gists/{gist_id}"
            response = self.session.get(api_url, timeout=self.timeout)
            response.raise_for_status()
            gist_data = response.json()
            
            # Find the notebook file
            for filename, file_info in gist_data['files'].items():
                if filename.endswith('.ipynb'):
                    return file_info['raw_url']
            
            raise ValueError("No .ipynb file found in gist")
        
        # nbviewer URLs
        if 'nbviewer' in url:
            # Extract the actual notebook URL
            match = re.search(r'nbviewer[^/]*/github/([^/]+)/([^/]+)/blob/([^/]+)/(.+)', url)
            if match:
                user, repo, branch, path = match.groups()
                return f"https://raw.githubusercontent.com/{user}/{repo}/{branch}/{path}"
        
        # Jupyter nbviewer.org URLs
        if 'nbviewer.org' in url or 'nbviewer.jupyter.org' in url:
            # Extract GitHub URL from nbviewer
            if '/github/' in url:
                parts = url.split('/github/')[1]
                parts = parts.split('/')
                if len(parts) >= 4:
                    user, repo, branch = parts[0], parts[1], parts[2]
                    path = '/'.join(parts[3:])
                    return f"https://raw.githubusercontent.com/{user}/{repo}/{branch}/{path}"
        
        # Already a raw URL or direct .ipynb link
        return url
    
    def generate_filename(self, url: str) -> str:
        """
        Generate a filename from URL.
        
        Args:
            url: Source URL
            
        Returns:
            Generated filename
        """
        # Try to extract filename from URL
        parsed = urlparse(url)
        path = unquote(parsed.path)
        
        # Get the last part of the path
        filename = path.split('/')[-1]
        
        # If it doesn't end with .ipynb, try to get a better name
        if not filename.endswith('.ipynb'):
            # Look for .ipynb anywhere in the path
            for part in reversed(path.split('/')):
                if part.endswith('.ipynb'):
                    filename = part
                    break
            else:
                filename = 'downloaded_notebook.ipynb'
        
        # Clean filename
        filename = re.sub(r'[^\w\-_\. ]', '_', filename)
        
        return filename
    
    def download_multiple(self, urls: list, output_dir: str = '.') -> list:
        """
        Download multiple notebooks.
        
        Args:
            urls: List of URLs to download
            output_dir: Directory to save notebooks
            
        Returns:
            List of paths where notebooks were saved
        """
        Path(output_dir).mkdir(parents=True, exist_ok=True)
        
        results = []
        for i, url in enumerate(urls, 1):
            print(f"\n[{i}/{len(urls)}] Processing: {url}")
            try:
                filename = self.generate_filename(url)
                output_path = os.path.join(output_dir, filename)
                path = self.download(url, output_path)
                results.append(path)
            except Exception as e:
                print(f"✗ Failed to download: {e}")
                results.append(None)
        
        return results
    
    def get_notebook_info(self, path: str) -> dict:
        """
        Get information about a downloaded notebook.
        
        Args:
            path: Path to notebook file
            
        Returns:
            Dictionary with notebook metadata
        """
        with open(path, 'r', encoding='utf-8') as f:
            nb = nbformat.read(f, as_version=4)
        
        code_cells = sum(1 for cell in nb.cells if cell.cell_type == 'code')
        markdown_cells = sum(1 for cell in nb.cells if cell.cell_type == 'markdown')
        
        return {
            'path': path,
            'version': nb.nbformat,
            'total_cells': len(nb.cells),
            'code_cells': code_cells,
            'markdown_cells': markdown_cells,
            'metadata': nb.metadata
        }


def main():
    """Main function for command-line usage."""
    parser = argparse.ArgumentParser(
        description='Download Jupyter notebooks from URLs',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Download from GitHub
  python download_notebook.py --url "https://github.com/user/repo/blob/main/notebook.ipynb"
  
  # Download with custom output name
  python download_notebook.py --url "https://raw.githubusercontent.com/user/repo/main/notebook.ipynb" --output my_notebook.ipynb
  
  # Download multiple notebooks
  python download_notebook.py --urls urls.txt --output-dir notebooks/
  
  # Download and show info
  python download_notebook.py --url "https://github.com/user/repo/blob/main/notebook.ipynb" --info

Supported URL formats:
  - GitHub: https://github.com/user/repo/blob/branch/path/notebook.ipynb
  - GitHub Raw: https://raw.githubusercontent.com/user/repo/branch/path/notebook.ipynb
  - GitHub Gist: https://gist.github.com/user/gist_id
  - nbviewer: https://nbviewer.org/github/user/repo/blob/branch/path/notebook.ipynb
  - Direct: Any direct link to .ipynb file
        """
    )
    
    parser.add_argument('--url', type=str, help='URL of the notebook to download')
    parser.add_argument('--urls', type=str, help='File containing list of URLs (one per line)')
    parser.add_argument('--output', '-o', type=str, help='Output file path')
    parser.add_argument('--output-dir', type=str, default='.', help='Output directory for multiple files')
    parser.add_argument('--info', action='store_true', help='Display notebook info after download')
    parser.add_argument('--no-verify-ssl', action='store_true', help='Disable SSL verification')
    parser.add_argument('--timeout', type=int, default=30, help='Request timeout in seconds')
    
    args = parser.parse_args()
    
    if not args.url and not args.urls:
        parser.error("Either --url or --urls must be provided")
    
    # Create downloader
    downloader = NotebookDownloader(
        verify_ssl=not args.no_verify_ssl,
        timeout=args.timeout
    )
    
    try:
        # Download single URL
        if args.url:
            path = downloader.download(args.url, args.output)
            
            if args.info:
                print("\nNotebook Information:")
                info = downloader.get_notebook_info(path)
                for key, value in info.items():
                    if key != 'metadata':
                        print(f"  {key}: {value}")
        
        # Download multiple URLs
        elif args.urls:
            with open(args.urls, 'r') as f:
                urls = [line.strip() for line in f if line.strip()]
            
            print(f"Downloading {len(urls)} notebooks...")
            results = downloader.download_multiple(urls, args.output_dir)
            
            successful = sum(1 for r in results if r is not None)
            print(f"\n{'='*50}")
            print(f"Downloaded {successful}/{len(urls)} notebooks successfully")
    
    except Exception as e:
        print(f"Error: {e}")
        return 1
    
    return 0



#if __name__ == "__main__":
#    exit(main())