import os
import gdown

# Wrapper functions for gdown, (https://github.com/wkentaro/gdown)
def gdown_download_and_extract(file_id, output_path=None, quiet=False, keep_tar=False):
    """
        Download an archive file and extract it using gdown

    Keyword arguments:
        file_id:        the ID of the GDrive file as taken from the link
        output_path:    directory path to where to extract the file
        quiet:          suppress the terminal output
        keep_tar:       keep the tarfile after extracting the file from it

    Return:         name of extracted file
    """

    try:
        data_tar = gdown.download(id=file_id, quiet=quiet)
        retlist = gdown.extractall(data_tar,to=output_path)
    except:
        print('Cannot download or extract file from GDrive')

    if not keep_tar:
        # Remove tarfile
        os.remove(data_tar)

    return retlist[0]

def gdown_download(file_id, output_path=None, quiet=False):
    """ Download a file from GDrive using gdown

    Keyword arguments:
    file_id:        the ID of the GDrive file as taken from the link
    output_path:    directory path to where to download the file
    quiet:          suppress the terminal output

    Return:         name of extracted file
    """

    try:
        data_file = gdown.download(id=file_id, output=output_path, quiet=quiet)
    except:
        print('Cannot download file from GDrive')

    return data_file

def gdown_download_folder(file_id, output_path=None, quiet=False):
    """ Download a folder from GDrive using gdown

    Keyword arguments:
    file_id:        the ID of the GDrive file as taken from the link
    output_path:    directory path to where to download the folder (default to working directory)
    quiet:          suppress the terminal output

    Return:         list of files downloaded or None if failed
    """

    try:
        data_files = gdown.download_folder(id=file_id, output=output_path, quiet=quiet)
    except:
        print('Cannot download file from GDrive')

    return data_files

