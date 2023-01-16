###############################################################################
#
#    Wrapper functions for gdown, (https://github.com/wkentaro/gdown)
#
###############################################################################
import os
import json
import gdown

def get_fileid(filename=None):
    """
        From an filename, find the correspondent Google ID in a json file.
    Keyword arguments:
        filename:     name of file such as MS or image (without .tar suffix)
    Return :        Google ID of the filename as stored in data_map.json

    The json file has the following structure:
        {
        "datafiles": [
            {
                "filename": "2017.1.00750.T_tclean_exe1.ms",
                "filetype": "ms",
                "fileid": "15wdAax8f32orq1Xqr4JS6KtN8Bi3U8DT",
                "filetar":true
            },...]
        }
        filetype can be MS, image, other
    """
    if filename is None:
        return
    try:
        from casatools import ctsys
    except ImportError:
        print('Cannot find casatools in system')

    # Load data_map.json from casatestdata
    #data_map_file = ctsys.resolve('stakeholder/data_map.json')
    with open('./data_map.json', 'r') as dmj:
    #with open(data_map_file, 'r') as dmj:
        data_map_json = json.load(dmj)

    fileid: str = ''
    found = False
    if not found:
        for fkey,flist in data_map_json.items():
            for thisfile in flist:
                if filename == thisfile['filename']:
                    fileid = thisfile['fileid']
                    filetype = thisfile['filetype']
                    print('Found ID: {} for {}: {}'.format(fileid, filetype, filename))
                    found = True
                    return fileid

def gdown_download_and_extract(fileid=None, filename=None, outputpath=None, quiet=False, keeptar=False):
    """
        Download an archive file and extract it using gdown
    Keyword arguments:
        filename or fileid:     name or Google ID of archive MS or image (without .tar).
                                If fileid is given, filename is ignored. Only one is needed.
        outputpath:            directory path to where to extract the file
        quiet:                  suppress the terminal output
        keeptar:               keep the tarfile after extracting the file from it
    Return:         name of extracted file
    """

    if filename is None and fileid is None:
        return

    if fileid is not None:
        gfileid = fileid
    elif filename is not None:
        gfileid = get_fileid(filename)

    try:
        data_tar = gdown.download(id=gfileid, quiet=quiet)
        retlist = gdown.extractall(data_tar,to=outputpath)
    except:
        raise Exception('Cannot download or extract file from GDrive')

    if not keeptar:
        # Remove tarfile
        os.remove(data_tar)

    return retlist[0]

def gdown_download_file(fileid=None, filename=None, outputpath=None, quiet=False):
    """ Download a file from GDrive using gdown

    Keyword arguments:
    filename or fileid:     name or Google ID of archive MS or image (without .tar).
                            If fileid is given, filename is ignored. Only one is needed.
    outputpath:            directory path to where to download the file
    quiet:                  suppress the terminal output

    Return:         name of extracted file
    """
    if filename==None and fileid==None:
        return

    if fileid is not None:
        gfileid = fileid
    else:
        gfileid = get_fileid(filename)

    try:
        return gdown.download(id=gfileid, output=outputpath, quiet=quiet)
    except Exception:
        print('Cannot download file from GDrive')

def gdown_download_folder(fileid, outputpath=None, quiet=False):
    """ Download a folder from GDrive using gdown

    Keyword arguments:
    fileid:        the ID of the GDrive file as taken from the link
    outputpath:    directory path to where to download the folder (default to working directory)
    quiet:          suppress the terminal output

    Return:         list of files downloaded or None if failed
    """

    try:
        data_files = gdown.download_folder(id=fileid, output=outputpath, quiet=quiet)
    except:
        print('Cannot download file from GDrive')

    return data_files
