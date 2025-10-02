import os
import requests

def first_look_at_imaging(destination_folder=".", extract=False):
        download_and_extract_tar_gz("https://bulk.cv.nrao.edu/almadata/public/casaguides/FirstLook_TWHya_Band7_6.6.1/twhya_calibrated.ms.tar",
                                     destination_folder=destination_folder,
                                     filename="twhya_calibrated.ms.tar",
                                    extract=extract)
        download_and_extract_tar_gz("https://bulk.cv.nrao.edu/almadata/public/ALMA_firstlooks/twhya_uncalibrated.ms.tar", 
                                    filename="twhya_uncalibrated.ms.tar", 
                                    extract=extract)
        download_and_extract_tar_gz("https://bulk.cv.nrao.edu/almadata/public/ALMA_firstlooks/twhya_calibrated_unflagged.ms.tar", 
                                    filename="twhya_calibrated_unflagged.ms.tar", 
                                    extract=extract)

def download_and_extract_tar_gz(url, destination_folder=".", filename=None, extract=False):
    """
    Downloads a .tar.gz file from a given URL and extracts its contents.

    Args:
        url (str): The URL of the .tar.gz file.
        destination_folder (str): The folder where the contents will be extracted.
                                  Defaults to the current directory.
        filename (str, optional): The name to save the downloaded .tar.gz file as.
                                  If None, the filename will be inferred from the URL.
    """
    if not os.path.exists(destination_folder):
        os.makedirs(destination_folder)

    if filename is None:
        filename = url.split('/')[-1]
        if not filename.endswith(".tar.gz"):
            # Attempt to infer a more suitable filename if URL doesn't end with .tar.gz
            filename = "downloaded_archive.tar.gz"

    download_path = os.path.join(destination_folder, filename)

    try:
        print(f"Downloading {url} to {download_path}...")
        with requests.get(url, stream=True) as r:
            r.raise_for_status()  # Raise an exception for bad status codes
            with open(download_path, 'wb') as f:
                for chunk in r.iter_content(chunk_size=8192):
                    f.write(chunk)
        print("Download complete.")
        if extract:
            import tarfile
            if filename.endswith(".tar.gz") or filename.endswith(".tgz"):
                mode = "r:gz"
            elif filename.endswith(".tar.bz2"):
                mode = "r:bz2"
            elif filename.endswith(".tar"):
                mode = "r"
            else:
                print("Unknown tar file format. Cannot extract.")
                mode = None
            if mode:
                print(f"Extracting {download_path} to {destination_folder}...")
                with tarfile.open(download_path, mode) as tar:
                    tar.extractall(path=destination_folder)
                print("Extraction complete.")

        # Optionally, remove the downloaded .tar.gz file after extraction
        # os.remove(download_path)
        # print(f"Removed downloaded file: {download_path}")

    except requests.exceptions.RequestException as e:
        print(f"Error during download: {e}")
    except tarfile.ReadError as e:
        print(f"Error during extraction: {e}")
    except Exception as e:
        print(f"An unexpected error occurred: {e}")