"""
Download Jupyter notebooks from Google Colab.

This script provides multiple methods to download notebooks from Google Colab
depending on your authentication setup and access permissions.

Installation requirements:
    pip install google-auth google-auth-oauthlib google-auth-httplib2 google-api-python-client requests
"""

import os
import json
import argparse
from pathlib import Path
from typing import Optional

try:
    from google.oauth2.credentials import Credentials
    from google_auth_oauthlib.flow import InstalledAppFlow
    from google.auth.transport.requests import Request
    from googleapiclient.discovery import build
    from googleapiclient.http import MediaIoBaseDownload
    import pickle
    GOOGLE_LIBS_AVAILABLE = True
except ImportError:
    GOOGLE_LIBS_AVAILABLE = False
    print("Warning: Google API libraries not installed. Some methods won't work.")

import requests


class ColabDownloader:
    """Class to handle downloading notebooks from Google Colab."""
    
    # Google Drive API scopes
    SCOPES = ['https://www.googleapis.com/auth/drive.readonly']
    
    def __init__(self, credentials_path: Optional[str] = None):
        """
        Initialize the downloader.
        
        Args:
            credentials_path: Path to OAuth2 credentials JSON file
        """
        self.credentials_path = credentials_path
        self.creds = None
        
    def authenticate(self):
        """Authenticate with Google Drive API."""
        if not GOOGLE_LIBS_AVAILABLE:
            raise ImportError("Google API libraries not installed. Run: pip install google-auth google-auth-oauthlib google-auth-httplib2 google-api-python-client")
        
        token_path = 'token.pickle'
        
        # Load existing credentials
        if os.path.exists(token_path):
            with open(token_path, 'rb') as token:
                self.creds = pickle.load(token)
        
        # Refresh or get new credentials
        if not self.creds or not self.creds.valid:
            if self.creds and self.creds.expired and self.creds.refresh_token:
                self.creds.refresh(Request())
            else:
                if not self.credentials_path:
                    raise ValueError("credentials_path required for first-time authentication")
                
                flow = InstalledAppFlow.from_client_secrets_file(
                    self.credentials_path, self.SCOPES)
                self.creds = flow.run_local_server(port=0)
            
            # Save credentials for next run
            with open(token_path, 'wb') as token:
                pickle.dump(self.creds, token)
        
        return self.creds
    
    def download_from_drive_api(self, file_id: str, output_path: str):
        """
        Download notebook using Google Drive API.
        
        Args:
            file_id: Google Drive file ID (from the URL)
            output_path: Local path to save the notebook
        """
        if not self.creds:
            self.authenticate()
        
        service = build('drive', 'v3', credentials=self.creds)
        
        # Download the file
        request = service.files().get_media(fileId=file_id)
        
        with open(output_path, 'wb') as f:
            downloader = MediaIoBaseDownload(f, request)
            done = False
            while not done:
                status, done = downloader.next_chunk()
                print(f"Download {int(status.progress() * 100)}%")
        
        print(f"Successfully downloaded to {output_path}")
    
    def download_from_public_url(self, file_id: str, output_path: str):
        """
        Download publicly shared notebook without authentication.
        
        Args:
            file_id: Google Drive file ID (from the URL)
            output_path: Local path to save the notebook
        """
        # Google Drive direct download URL
        url = f"https://drive.google.com/uc?export=download&id={file_id}"
        
        session = requests.Session()
        response = session.get(url, stream=True)
        
        # Handle large file download confirmation
        for key, value in response.cookies.items():
            if key.startswith('download_warning'):
                url = f"https://drive.google.com/uc?export=download&confirm={value}&id={file_id}"
                response = session.get(url, stream=True)
                break
        
        # Save the file
        with open(output_path, 'wb') as f:
            for chunk in response.iter_content(chunk_size=32768):
                if chunk:
                    f.write(chunk)
        
        print(f"Successfully downloaded to {output_path}")
    
    @staticmethod
    def extract_file_id(url: str) -> str:
        """
        Extract file ID from various Google Colab/Drive URL formats.
        
        Args:
            url: Google Colab or Drive URL
            
        Returns:
            File ID string
        """
        # Handle different URL formats
        if '/file/d/' in url:
            # Format: https://drive.google.com/file/d/FILE_ID/view
            file_id = url.split('/file/d/')[1].split('/')[0]
        elif 'id=' in url:
            # Format: https://drive.google.com/open?id=FILE_ID
            file_id = url.split('id=')[1].split('&')[0]
        elif '/drive/' in url and '#fileId=' in url:
            # Colab format: https://colab.research.google.com/drive/FILE_ID
            file_id = url.split('#fileId=')[1].split('&')[0]
        elif 'colab.research.google.com/drive/' in url:
            # Format: https://colab.research.google.com/drive/FILE_ID
            file_id = url.split('/drive/')[1].split('?')[0].split('#')[0]
        else:
            # Assume the URL is just the file ID
            file_id = url.split('/')[-1].split('?')[0].split('#')[0]
        
        return file_id


def main():
    """Main function to run from command line."""
    parser = argparse.ArgumentParser(
        description='Download Jupyter notebooks from Google Colab',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Download public notebook
  python download_notebook_colab.py --url "https://colab.research.google.com/drive/FILE_ID" --output notebook.ipynb
  
  # Download with authentication
  python download_notebook_colab.py --url "https://colab.research.google.com/drive/FILE_ID" --output notebook.ipynb --auth --credentials credentials.json
  
  # Download using just file ID
  python download_notebook_colab.py --file-id "1abc...xyz" --output notebook.ipynb --public
        """
    )
    
    parser.add_argument('--url', type=str, help='Google Colab or Drive URL')
    parser.add_argument('--file-id', type=str, help='Google Drive file ID')
    parser.add_argument('--output', type=str, required=True, help='Output file path')
    parser.add_argument('--public', action='store_true', help='Download public notebook without authentication')
    parser.add_argument('--auth', action='store_true', help='Use Google Drive API authentication')
    parser.add_argument('--credentials', type=str, help='Path to OAuth2 credentials JSON file')
    
    args = parser.parse_args()
    
    # Get file ID
    if args.url:
        file_id = ColabDownloader.extract_file_id(args.url)
    elif args.file_id:
        file_id = args.file_id
    else:
        parser.error("Either --url or --file-id must be provided")
    
    print(f"File ID: {file_id}")
    
    # Create downloader
    downloader = ColabDownloader(credentials_path=args.credentials)
    
    # Download based on method
    try:
        if args.auth:
            print("Downloading using Google Drive API authentication...")
            downloader.download_from_drive_api(file_id, args.output)
        else:
            print("Downloading as public file...")
            downloader.download_from_public_url(file_id, args.output)
    except Exception as e:
        print(f"Error: {str(e)}")
        if not args.public and not args.auth:
            print("\nTip: If the file is private, use --auth flag and provide credentials.")
        return 1
    
    return 0

if __name__ == "__main__":
    exit(main())