import os
import json
import gdown

def get_msid(msname='', tar=True):
    """
        From an MS name, find the correspondent Google ID in a json file.
    Keyword arguments:
        msname:     name of MS (without .tar suffix)
        tar:        MS file is a tarfile (default True)
    Return :        Google ID of the MS as stored in data_map.json

    The json file has the following structure:
        {
        "ms": [
            {
                "msname": "2017.1.00750.T_tclean_exe1.ms",
                "mstype": "alma",
                "msid": "15wdAax8f32orq1Xqr4JS6KtN8Bi3U8DT",
                "mstar":true
            },...]
        }
    """
    if msname is None:
        return

    try:
        from casatools import ctsys
    except ImportError:
        print('Cannot find casatools in system')

    # Load data_map.json from casatestdata
    data_map_file = ctsys.resolve('stakeholder/data_map.json')
    with open(data_map_file, 'r') as dmj:
        data_map_json = json.load(dmj)

    msid = ''
    found = False
    if not found:
        for mskey,mslist in data_map_json.items():
            for ms in mslist:
                if msname == ms['msname']:
                    msid = ms['msid']
                    print('Found ID: {} for MS: {}'.format(msid, msname))
                    found = True
                    return msid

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

