import re
import nbformat

import_casa_tasks = [
        'accor', 'apparentsens', 'appendantab', 'applycal', 'asdmsummary',
        'bandpass', 'blcal', 'calstat', 'clearcal', 'clearstat',
        'concat', 'conjugatevis', 'cvel', 'cvel2', 'deconvolve', 'defintent',
        'delmod', 'exportasdm', 'exportfits', 'exportuvfits', 'feather',
        'fixplanets', 'fixvis', 'flagcmd', 'flagdata', 'flagmanager',
        'fluxscale', 'fringefit', 'ft', 'gaincal', 'gencal', 'getantposalma',
        'getcalmodvla', 'getephemtable', 'hanningsmooth', 'imbaseline',
        'imcollapse', 'imcontsub', 'imdev', 'imfit', 'imhead', 'imhistory', 'immath',
        'immoments', 'impbcor', 'importasap', 'importasdm', 'importatca', 'importfits',
        'importfitsidi', 'importgmrt', 'importmiriad', 'importnro', 'importuvfits',
        'importvla', 'impv', 'imrebin', 'imreframe', 'imregrid', 'imsmooth', 'imstat',
        'imsubimage', 'imtrans', 'imval', 'initweights', 'listcal', 'listfits', 
        'listhistory', 'listobs', 'listpartition', 'listsdm', 'listvis', 'makemask', 
        'mstransform', 'msuvbin', 'msuvbinflag', 'nrobeamaverage', 'partition', 
        'phaseshift', 'plotants', 'plotbandpass' ,'plotprofilemap', 'plotweather', 'polcal', 
        'polfromgain', 'predictcomp', 'rerefant', 'rmfit', 'rmtables', 'sdatmcor', 
        'sdbaseline', 'sdcal', 'sdfit', 'sdfixscan', 'sdgaincal', 'sdimaging', 
        'sdintimaging', 'sdpolaverage', 'sdsidebandsplit', 'sdsmooth', 'sdtimeaverage', 
        'setjy', 'simalma', 'simanalyze', 'simobserve', 'slsearch', 'smoothcal', 'specfit', 
        'specflux', 'specsmooth', 'splattotable', 'split', 'spxfit', 'statwt', 'tclean', 
        'testconcat', 'tsdimaging', 'uvcontsub', 'uvcontsub_old', 'uvmodelfit', 'uvsub', 
        'virtualconcat', 'vishead', 'visstat', 'widebandpbcor', 'wvrgcal'
        ]

casa_tasks = import_casa_tasks + ['plotms']

def pythonize_shell_commands(line):
    """
    Make casapy-friendly shell commands Python compatible.
    Unix shell commands included below in the 'commands' list can be called
    directly from the casapy prompt. These commands cannot be called from inside
    a Python script. To run these commands in a script, place them in an
    os.system call.

    * line = a python statement
    """
    commands = ["ls", "pwd", "less", "pwd", "cd", "cat"]
    firstWord = line.split(" ")[0]
    if firstWord in commands:
        line = 'os.system("' + line + '")'
    if "wget" in line:
        line = "\n"
    return line


def strip_pip_install(line):
    """
    Strip pip install commands from the notebook cells.
    """
    new_line = line
    if "pip install" in line:
        new_line = "print('Skipping pip install command in automated test')"
    return new_line


def extract_task(line):
    """
    Tries to return the task name being called in the line.
    """
    # Fix for a taskcall with plotms in VLA_high_frequency_Spectral_Line_tutorial_-_IRC%2B10216 Guide
    if "plotweather" in line:
        stripped = line.lstrip()
        temp = stripped.find("(")
        if "=" in stripped[0:temp]:
            return stripped[0:temp].split("=")[-1].strip()

    stripped = line.lstrip()
    temp = stripped.find("(")
    if temp == -1:
        return None
    return stripped[0:temp]


def is_task_call(line):
    """
    Tests if the line is a task call.
    """
    if extract_task(line) in casa_tasks:
        return True
    return False


def make_func_noninteractive(line):
    """
    Make calls to specific tasks/functions non interactive.
    Set argument interactive to false for specific tasks and functions.
    """
    # First, check to see if clean is called with function arguments.
    funcName = extract_task(line)
    if (
        funcName == "clean"
        or funcName == "au.plotbandpass"
        or funcName == "tclean"
        or funcName == "plotbandpass"
    ):
        # Set argument interactive to false
        pattern = r"""interactive\ *=\ *(True)"""
        new_line = re.sub(pattern, "interactive = False", line)
        # Leave the mask parameter for testing
        # if funcName == "clean":
        #    # Remove clean mask parameter if it exists
        #    pattern = r'''mask\ *=\ *['"].*['"].*?,?'''
        #    new_line = re.sub( pattern, '', new_line )
        return new_line
    # Second, check for variables in local namespace
    else:
        pattern = r"""^[ \t]*interactive\ *=\ *(True)"""
        # If variable interactive is being set, make sure it is set to false.
        if re.match(pattern, line):
            pattern2 = r"""\ *(True)"""
            new_line = re.sub(pattern2, " False", line)
            return new_line
    return line


def suppress_gui(line):
    """
    Suppress GUIs. Return modified line.
    * line = a python statement
    """
    if is_task_call(line):
        #print("Suppressing GUI for task call:", line)
        # Plotcal
        if extract_task(line) == "plotcal":
            # if showgui is specified, make sure it is false
            pattern = r"""showgui\ *=\ *(True|False)"""
            new_line = re.sub(pattern, "showgui = False", line)
            if new_line == line:  # no substituion made
                # add showgui=False to parameter list
                pattern = r"""\("""
                new_line = re.sub(pattern, "( showgui=False, ", line, count=1)
            return new_line

        if extract_task(line) == "plotms":
            # if showgui is specified, make sure it is false
            pattern = r"""showgui\ *=\ *(True|False)"""
            new_line = re.sub(pattern, "showgui = False", line)
            if new_line == line:  # no substituion made
                # add showgui=False to parameter list
                pattern = r"""\("""
                new_line = re.sub(pattern, "( showgui=False, ", line, count=1)
            return new_line

        # Flagdata

        if extract_task(line) == "flagdata":
            pattern = r"""display\ *=\ *['"].*['"]"""
            if re.search(pattern, line):
                # if showgui is specified, make sure it is false
                new_line = re.sub(pattern, "display=''", line)
                return new_line

        # Suppress GUIs for other tasks here...
    return line

def comment_out_casa_builtins(line):
    patterns = [ r''' *(inp)''',r''' *(go)''',r''' *(help)''']
    for pattern in patterns:
        if extract_task(line) in casa_tasks:
            return line
        if re.search( pattern, line ):
            new_line = ' ' * indentation(line) + line
            line = "#" + new_line
    return line

def indentation(line):
    spaces = 0
    active = True
    for char in line:
        if active == False:
            continue
        if char == " ":
            spaces += 1
        else:
            active=False
    return spaces

def filter_notebook_cells(nb):
    filtered_cells = []
    # Import necessary modules at the start
    import_modules = {
        "source": "import os\nimport sys\nfrom pathlib import Path\nsys.path.append(str(Path('.').resolve().parent))\n"
    }
    
    tasks = ",".join(import_casa_tasks)
    # Import CASA tasks
    import_tasks = {"source": f"from casatasks import {tasks}\n"}

    import_plotms = {"source": "from casaplotms import plotms\n"}
    filtered_cells.append(nbformat.v4.new_code_cell(import_modules["source"]))
    # Import all CASA tasks by default
    filtered_cells.append(nbformat.v4.new_code_cell(import_tasks["source"]))
    filtered_cells.append(nbformat.v4.new_code_cell(import_plotms["source"]))
    for cell in nb.cells:

        # Convert shell commands to python os.system calls
        pythonize_source = []
        for line in cell.source.splitlines():
            if cell.cell_type == "code":
                pythonize_line = pythonize_shell_commands(line)
                pythonize_source.append(pythonize_line)
        cell.source = "\n".join(pythonize_source)

        # Strip pip install commands
        strip_pip_install_source = []
        for line in cell.source.splitlines():
            if cell.cell_type == "code":
                strip_pip_line = strip_pip_install(line)
                strip_pip_install_source.append(strip_pip_line)
        cell.source = "\n".join(strip_pip_install_source)

        # Remove cells that may cause issues during automated testing
        if cell.cell_type == "code" and any(
            x in cell.source for x in ["bash", "execfile"]
        ):
            #print("Skipping cell with bash or execfile command", cell.source)
            continue  # Skip this cell if it contains the content
        elif cell.cell_type == "code" and any(
            x in cell.source for x in ["inp", "help","go"]
        ):
            #print("Modifying cell with inp or help command", cell.source)
            modified_source = []
            for line in cell.source.splitlines():
                modified_line = comment_out_casa_builtins(line)
                modified_source.append(modified_line)
            cell.source = "\n".join(modified_source)
            filtered_cells.append(cell)
        elif cell.cell_type == "code" and any(
            x in cell.source
            for x in ["tclean", "clean", "plotbandpass", "au.plotbandpass"]
        ):
            # Modify plotms calls to suppress GUI
            #print("Modifying interactive tasks/functions to be non-interactive", cell.source)
            modified_source = []
            for line in cell.source.splitlines():
                modified_line = make_func_noninteractive(line)
                modified_source.append(modified_line)
            cell.source = "\n".join(modified_source)
            filtered_cells.append(cell)
        elif cell.cell_type == "code" and any(
            x in cell.source
            for x in ["plotms", "plotcal", "flagdata"]
        ):
            # Modify plotms calls to suppress GUI
            modified_source = []
            for line in cell.source.splitlines():
                modified_line = suppress_gui(line)
                #print("Original line:", line)
                #print("Modified line:", modified_line)
                modified_source.append(modified_line)
            cell.source = "\n".join(modified_source)
            filtered_cells.append(cell)
        elif cell.cell_type == "markdown":
            #print("Skipping markdown cell", cell.source)
            continue  # Skip this cell if it contains the content
        else:
            # print(cell)
            filtered_cells.append(cell)
    nb.cells = filtered_cells
    return filtered_cells
