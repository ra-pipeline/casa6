#!/usr/bin/env python
"""
extractcasascript.py
--------------------
A utility to transform CASA Guide webpages or casapy scripts into cleaned, executable Python scripts
for use in CASA, supporting interactive, non-interactive, and benchmarking modes.

This script can be run from the command line. Use the '-h' option to obtain a help message
explaining the command-line parameters and options.

Modes of Operation
------------------
The script runs in one of three modes:

1) Interactive (default):
   - Generates a casapy script that requests user input when interactive GUIs are invoked.

2) Non-interactive:
   - Generates a casapy script that sleeps for 60s when an interactive GUI is invoked.
     (Note: 60s may not be enough time for some plots.)

3) Benchmark:
   - Generates a casapy script that makes all tasks noninteractive or removes their invocation altogether.
   - The output script imports and uses the module *casa_call.py* to log start and stop time of tasks.
   - *casa_call.py* must be in the casapy Python path when the script is run.
   - The list of CASA tasks hardcoded in this script must match the version of CASA being tested.
     To check or update the list, use the `listCASATasks()` function (see its docstring for details).

Benchmarking mode is intended to:
    1. Allow easy assessment of whether the scripts are working.
    2. Produce useful performance benchmarks (e.g., CPU, disk, machine).

Output
------
    - A cleaned and executable Python script with interactive prompts, non-interactive delays,
      or benchmarking instrumentation.
    - (In benchmark mode) a .benchmark.txt timing log and .expected file of task sequence.

Examples
--------
Extract a script from a CASA Guide HTML page and produce a non-interactive, benchmarked Python 3 script:

    $ extractcasascript.py -b -n -p -d --casa6 --py2to3 <URL or file.py>

See the help message for all options:
    $ extractcasascript.py -h
"""

# =====================
# IMPORTS
# =====================

import urllib
import sys
import codecs
import re
import string
import os, os.path
from optparse import OptionParser, SUPPRESS_HELP

# =====================
# PY3 compatiable
# =====================
py3 = False
if sys.version_info[0] > 2:
    py3 = True
    import urllib.request
else:
    import urllib2

# =====================
# DEFINITIONS
# =====================

# Expression that define the beginning and end of CASA code blocks in the HTML
#beginBlock = "class=\"python source-python\""
#endBlock = "</pre></div></div>"


beginBlocks = ["class=\"p\"","class=\"n\"","class=\"k\"","class=\"s1\"","class=\"s2\""]

endBlock = "</span>"


# interactives
interactive=re.compile("[\s;]*(plotxy|plotcal|plotms|viewer|plotants|imview)")

# CASA task list (used for benchmarking markup, else ignored)
# Check and update this list using function listCASATasks(), below.
# for CASA 4.5...

casa_tasks = [
    'accor','accum', 'applycal', 'asdmsummary', 'bandpass',
    'blcal', 'boxit', 'browsetable', 'calstat', 'caltabconvert', 'clean',
    'clearcal', 'clearplot', 'clearstat', 'concat', 'conjugatevis', 'csvclean',
    'cvel', 'deconvolve', 'delmod', 'exportasdm', 'exportfits', 'exportuvfits',
    'feather', 'find', 'fixplanets', 'fixvis', 'flagcmd', 'flagdata', 'flagmanager',
    'fluxscale', 'ft', 'gaincal', 'gencal', 'hanningsmooth',
    'help par.parametername', 'help taskname', 'imcollapse', 'imcontsub', 'imfit',
    'imhead', 'immath', 'immoments', 'impbcor', 'importasdm', 'importevla',
    'importfits', 'importfitsidi', 'importgmrt', 'importuvfits', 'importvla',
    'impv', 'imreframe', 'imregrid', 'imsmooth', 'imstat', 'imsubimage', 'imtrans',
    'imval', 'imview', 'listcal', 'listfits', 'listhistory', 'listobs',
    'listpartition', 'listsdm', 'listvis', 'makemask', 'mosaic', 'msmoments',
    'mstransform', 'msview', 'partition', 'plotants', 'plotbandpass', 'plotcal',
    'plotms', 'plotuv', 'plotweather', 'plotxy', 'polcal', 'predictcomp', 'rmfit',
    'rmtables', 'sdbaseline', 'sdcal', 'sdfit', 'sdfixscan', 'sdgaincal', 
    'sdimaging', 'sdsmooth', 'setjy', 'simalma', 'simanalyze', 'simobserve', 
    'slsearch', 'smoothcal', 'specfit', 'splattotable', 'split', 'spxfit', 
    'startup', 'oldstatwt', 'taskhelp', 'tasklist', 'taskname', 'tclean', 'testconcat', 'toolhelp', 
    'uvcontsub', 'uvcontsub3', 'uvmodelfit', 'uvsub', 'viewer', 'virtualconcat', 
    'vishead', 'visstat', 'widebandpbcor', 'widefield', 'wvrgcal'
    ]

casa6_tools = [ 
    'agentflagger','atcafiller','atmosphere','calanalysis','calibrater',
    'componentlist','coordsys','functional','image','imagemetadata',
    'imagepol','imager','iterbotsink','logsink','measures',
    'miriadfiller','ms','msmetadata','mstransformer','quanta',
    'regionmanager','sakura','sdm','simulator','singledishms',
    'spectralline','synthesisdeconvolver','synthesisimager','synthesisimstore',
    'synthesisnormalizer','synthesisutils','table','vlafiller','vpmanager'
    ]

# define formatting junk that needs to be filtered
# JFG comments that regular expressions might clean this up
# JBM - cleaned up declaration of the junkStr list

junkStr = [ 
    '<div dir="ltr" class="mw-geshi mw-code mw-content-ltr">',
    '<div class="mw-highlight mw-content-ltr" dir="ltr">',
    "<div dir=\"ltr\" class=\"mw-geshi\" style=\"text-align: left;\">",
    "<div class=\"python source-python\"><pre class=\"de1\">",
    "<pre>",
    "</span>",
    "</pre></div></div>",
    "</pre></div>",
    "&nbsp;",
];


paren1 = "&#40;"
paren2 = "&#41;"
brack2 = "&#93;"
brack1 = "&#91;"
sqirl1 = "&#123;"
sqirl2 = "&#125;"
quote1 = "&quot;"
quote2 = "&#39;"
lessthan = "&lt;"
greaterthan = "&gt;"
ampersand = "&amp;"
substr1 = r"<span class=[^>]*>"
nbsp = "&#160;"

# tasks to suppress in benchmarking run
# plotms -- produces table locks; must be run synchronously
# plotants -- produces a table lock that causes wvrgcal to fail
tasks_to_suppress = ["plotms", "plotants"]

# =====================
# FUNCTIONS
# =====================
def convert_execfile(line):
    """
    Replace execfile calls for Python 3 compatibility.

    Parameters:
        line (str): A line of script code.
    Returns:
        str: Modified line with execfile replaced by exec(open(...).read()).
    Side Effects:
        None.
    """
    if "execfile" in line:
        line = line.replace("execfile",'exec(open')
        line = line + ".read())"
    return line

def comment_out_casa_builtins(line):
    """
    Comment out CASA built-in calls (inp, go, help) to avoid their invocation in scripts.

    Parameters:
        line (str): A line of script code.
    Returns:
        str: Modified line, commented out if it matches a CASA built-in call.
    Side Effects:
        None.
    """
    patterns = [ r''' *(inp)''', r''' *(go)''', r''' *(help)''']
    for pattern in patterns:
        if extract_task(line) in casa_tasks:
            return line
        if re.search(pattern, line):
            new_line = ' ' * indentation(line) + line
            line = "#" + new_line
    return line

def countParen(line):
    """
    Count the net number of open and closed parentheses in a line.

    Parameters:
        line (str): Input string to analyze.
    Returns:
        int: Net count of open minus closed parentheses.
    Side Effects:
        None.
    """
    pcount = 0
    for char in line:
        if char == '(': pcount += 1
        if char == ')': pcount -= 1
    return pcount

def isInput(line):
    """
    Check if a line contains a raw_input call (waiting for user input).

    Parameters:
        line (str): Line of script code.
    Returns:
        bool: True if 'raw_input' is found, False otherwise.
    """
    temp = line.find("raw_input")
    return temp > -1

def extract_task(line):
    """
    Attempt to extract the CASA task name being called in the given line.
    Handles assignment and function call syntax.

    Parameters:
        line (str): Line of script code.
    Returns:
        str or None: Task name, or None if not found.
    """
    # Fix for a taskcall with plotms in VLA_high_frequency_Spectral_Line_tutorial_-_IRC%2B10216 Guide
    # Special case: assignment before plotweather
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

# Uncomment if we swtich from import casatasks; casatasks.<taskname> to from casatasks import <taskname>
def is_task_call_casa6(line,array):
    """
    Check if the line contains a CASA6 task call and append it to a list.

    Parameters:
        line (str): Script line.
        array (list): List of discovered task names.
    Returns:
        list: Modified array with any new task name appended.
    """
    if extract_task(line) in casa_tasks:
        array.append(extract_task(line))
    return array

def is_task_call(line):
    """
    Determine if the given line is a CASA task call.

    Parameters:
        line (str): Script line.
    Returns:
        bool: True if the line calls a known CASA task, False otherwise.
    """
    if extract_task(line) in casa_tasks:
        return True
    return False

def indentation(line):
    """
    Compute the indentation level (number of leading spaces) of a code line.

    Parameters:
        line (str): A line of script code.
    Returns:
        int: Number of leading spaces.
    """
    spaces = 0
    active = True
    for char in line:
        if not active:
            continue
        if char == " ":
            spaces += 1
        else:
            active = False
    return spaces

def add_benchmarking(line, tasknum=0):
    """
    Insert benchmarking calls around a CASA task invocation.

    Parameters:
        line (str): The line containing a CASA task call.
        tasknum (int): Sequential index of the task.
    Returns:
        str: The line wrapped with start and end timing calls.
    Side Effects:
        None.
    """
    this_task = extract_task(line)
    indents = indentation(line)
    pre_string = ""
    for i in range(indents):
        pre_string += " "
    before = pre_string + "this_call = casa_call.Call('{}','{}')\n".format(this_task, str(tasknum))
    after = "\n" + pre_string + "this_call.end(out_file)"
    return before + line + after

def suppress_for_benchmark(line):
    """
    Determine whether a CASA task call should be suppressed in benchmarking mode.

    Parameters:
        line (str): A line of script code.
    Returns:
        bool: True if the task should be suppressed (e.g., plotms, plotants); False otherwise.
    """
    if not is_task_call(line):
        return False
    if extract_task(line) in tasks_to_suppress:
        return True
    return False

def make_func_noninteractive(line):
    """
    Make calls to specific tasks/functions non-interactive by setting 'interactive=False'.
    Also sets interactive variable to False if assigned in local namespace.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with interactive mode disabled if applicable.
    """
    funcName = extract_task(line)
    if funcName in ["clean", "au.plotbandpass", "tclean", "plotbandpass"]:
        # Set argument interactive to false
        pattern = r'''interactive\ *=\ *(True)'''
        new_line = re.sub(pattern, 'interactive = False', line)
        # (mask parameter left for testing)
        return new_line
    else:
        # Check for assignment of interactive variable and set to False
        pattern = r'''^[ \t]*interactive\ *=\ *(True)'''
        if re.match(pattern, line):
            pattern2 = r'''\ *(True)'''
            new_line = re.sub(pattern2, ' False', line)
            return new_line
    return line

def suppress_gui(line):
    """
    Suppress GUI windows for certain CASA tasks by modifying parameters in the call.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with GUI options disabled.
    """
    if is_task_call(line):
        # For plotcal and plotms, ensure showgui=False
        if extract_task(line) == "plotcal":
            pattern = r'''showgui\ *=\ *(True|False)'''
            new_line = re.sub(pattern, 'showgui = False', line)
            if new_line == line:
                # Add showgui=False if not present
                pattern = r'''\('''
                new_line = re.sub(pattern, '( showgui=False, ', line, count=1)
            return new_line
        if extract_task(line) == "plotms":
            pattern = r'''showgui\ *=\ *(True|False)'''
            new_line = re.sub(pattern, 'showgui = False', line)
            if new_line == line:
                pattern = r'''\('''
                new_line = re.sub(pattern, '( showgui=False, ', line, count=1)
            return new_line
        # For flagdata, ensure display=''
        if extract_task(line) == "flagdata":
            pattern = r"""display\ *=\ *['"].*['"]"""
            if re.search(pattern, line):
                new_line = re.sub(pattern, "display=''", line)
                return new_line
        # Suppress GUIs for other tasks as needed
    return line


def turnTaskOff(taskname, line):
    """
    Turn off calls to a specific CASA task by replacing the call with a print statement.

    Parameters:
        taskname (str): Name of the task to turn off.
        line (str): Line of script code.
    Returns:
        str: Modified line with the task call replaced by a print statement if matched.
    """
    if is_task_call(line):
        if extract_task(line) == taskname:
            line = ' ' * indentation(line) + "print('Turned " + taskname + " off')"
    return line

def turnPlotmsOff(line):
    """
    Turn off plotms calls by replacing them with a print statement.

    Parameters:
        line (str): Line of script code.
    Returns:
        str: Modified line with plotms call replaced.
    """
    line = turnTaskOff("plotms", line)
    return line


def turnDiagPlotsOff(line):
    """
    Turn off diagnostic plot tasks by replacing them with print statements.

    Parameters:
        line (str): Line of script code.
    Returns:
        str: Modified line with diagnostic plot tasks disabled.
    """
    line = turnTaskOff("plotms", line)
    line = turnTaskOff("plotcal", line)
    line = turnTaskOff("plotants", line)
    line = turnTaskOff("plotxy", line)
    line = turnTaskOff("plotbandpass", line)
    line = turnTaskOff("plotweather", line)
    line = turnTaskOff("viewer", line)
    line = turnTaskOff("imview", line)
    line = turnTaskOff("au.plotWVRSolutions", line)
    line = suppress_gui(line)
    line = exclude_raw_input(line)
    return line

def loseTheJunk(line):
    """
    Clean up HTML strings by removing or replacing HTML markup and extraneous formatting,
    converting them to valid Python code.

    Parameters:
        line (str): Line of HTML/script to clean.
    Returns:
        str: Cleaned Python code line.
    """
    outline = line
    outline = re.sub(substr1, r'', outline)
    for junk in junkStr:
        outline = outline.replace(junk, "")
    outline = outline.replace(quote1, "\"")
    outline = outline.replace(quote2, "\'")
    outline = outline.replace(paren1, "(")
    outline = outline.replace(paren2, ")")
    outline = outline.replace(brack1, "[")
    outline = outline.replace(brack2, "]")
    outline = outline.replace(sqirl1, "{")
    outline = outline.replace(sqirl2, "}")
    outline = outline.replace(lessthan, "<")
    outline = outline.replace(greaterthan, ">")
    outline = outline.replace(ampersand, "&")
    outline = outline.replace(nbsp, " ")
    outline = outline.replace("<br />", " ")
    outline = outline.replace("<snip>", " ")

    #some additional parsing -- scripting has slightly different
    #syntax than interactive session for tget, default, and go
    #(presumably among others). 

    newline = outline
    newline = newline.replace(r'tget ', r'tget(')
    newline = newline.replace(r'default ', r'default(')
    if newline == 'go':
        newline = 'go('
    if newline != outline:
        newline = newline + ')'
    outline = newline
    return outline

def addInteractivePause(outline):
    """
    Append an interactive pause after a CASA task call.
    Prints the command and waits for user confirmation before continuing.

    Parameters:
        outline (str): The CASA command line.
    Returns:
        str: The line plus interactive prompt code.
    Side Effects:
        None.
    """
    newoutline = outline
    indent = " " * indentation(outline)
    # Use a raw string for the print statement because outline could contain
    # single and/or double quotes.
    newoutline += "\n" + indent + "print r'''Command: " + outline.lstrip().replace('\n', '\\n') + "'''"
    newoutline += "\n" + indent + "user_check=raw_input('When you are done with the window, close it and press enter to continue:')"
    return newoutline

def addNonInteractivePause(outline):
    """
    Append a non-interactive pause for automated scripts.
    Inserts a sleep call to allow GUI windows to render.

    Parameters:
        outline (str): The CASA command line.
    Returns:
        str: The line plus sleep code (inp() and time.sleep(30)).
    """
    newoutline = outline
    newoutline += "\ninp()\nprint('Pausing for 30 seconds...')\n"
    newoutline += "time.sleep(30)\n"
    newoutline = ' ' * indentation(outline) + newoutline
    return newoutline

# Return the pre-material needed to set up benchmarking
def benchmark_header( scriptName='script' ):
    """
    Generate header lines needed to set up a benchmarking script.

    Parameters:
        scriptName (str): Name of the output script.
    Returns:
        list of str: Lines to be placed at the top of the script for benchmarking setup.
    """
    out_file = scriptName.replace('.py', '.benchmark.txt')
    lines = []
    lines.append("### Begin Benchmarking Material")
    lines.append("import casa_call")
    lines.append("try:")
    lines.append("    out_file")
    lines.append("except NameError:")
    lines.append("    out_file = '" + out_file + "'")
    lines.append("if os.path.exists(out_file):")
    lines.append("    counter = 1")
    lines.append("    while os.path.exists(out_file+'.'+str(counter)):")
    lines.append("        counter += 1")
    lines.append("    os.system('mv '+out_file+' '+out_file+'.'+str(counter))")
    lines.append("os.system('rm -rf '+out_file)")
    lines.append("### End Benchmarking Material")
    return lines

def pythonize_shell_commands(line):
    """
    Make casapy-friendly shell commands Python compatible.
    Converts certain shell commands (ls, pwd, less, cd, cat) to os.system() calls.
    Removes wget commands.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with shell command wrapped or removed.
    """
    commands = ['ls', 'pwd', 'less', 'pwd', 'cd', 'cat']
    firstWord = line.split(' ')[0]
    if firstWord in commands:
        line = 'os.system("' + line + '")'
    if 'wget' in line:
        line = '\n'
    return line

def make_system_call_noninteractive(line):
    """
    Make calls to os.system non-interactive by replacing interactive shell commands.
    For example, replaces 'more' with 'cat'.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with interactive shell commands replaced.
    """
    command = ''
    newCommand = ''
    # Extract the system command from the os.system statement
    pattern = r'''os.system\ *\(\ *(['"])(.*)\1\ *\)'''
    matchObj = re.match(pattern, line)
    if matchObj:
        command = matchObj.group(2)
        command = command.strip()
        # Replace more with cat
        pattern2 = r'''^more\ '''
        newCommand = re.sub(pattern2, 'cat ', command)
        # Add additional substitutions here if needed
    newLine = line.replace(command, newCommand, 1)
    return newLine

def include_raw_input(task, line):
    """
    Insert a raw_input prompt after a task call to pause for user input.

    Parameters:
        task (str): Task to check for.
        line (str): Script line.
    Returns:
        str: Modified line with a raw_input prompt appended if task is matched.
    """
    if is_task_call(line):
        if extract_task(line) == task:
            line = '' * indentation(line) + line + '\n'
        line += ' ' * indentation(line) + 'user_check=raw_input("press enter to continue script")\n'
    return line

def exclude_raw_input(line):
    """
    Exclude raw_input calls from non-interactive scripts by commenting them out and adding a pass statement.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with raw_input commented out and replaced by pass.
    """
    pattern = r'''raw_input\ *\('''
    if re.search(pattern, line):
        newline = ' ' * indentation(line) + '#' + line
        newline += '\n' + ' ' * indentation(line) + 'pass\n'
        line = newline
    return line

def correct_casa_builtins_go(line):
    """
    Correct 'go' CASA built-in usage for non-interactive scripts.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with go() call properly formatted.
    """
    pattern = r''' *(go )'''
    if re.search(pattern, line):
        new_line = re.sub(pattern, 'go', line)
        new_line = ' ' * indentation(line) + new_line + ')'
        line = new_line
    return line

def correct_casa_builtins_inp(line):
    """
    Correct 'inp' CASA built-in usage for non-interactive scripts.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with inp() call properly formatted.
    """
    pattern = r''' *(inp )'''
    if re.search(pattern, line):
        new_line = re.sub(pattern, 'inp(', line)
        new_line = ' ' * indentation(line) + new_line + ')'
        line = new_line
    return line

def correct_casa_builtins_help(line):
    """
    Correct 'help' CASA built-in usage for non-interactive scripts by commenting out.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with help() call commented out.
    """
    pattern = r''' *(help )'''
    if re.search(pattern, line):
        new_line = re.sub(pattern, 'help(', line)
        new_line = ' ' * indentation(line) + new_line + ')'
        new_line = "#" + new_line
        line = new_line
    return line

def correct_execfile(line):
    """
    Correct execfile usage for Python 3 compatibility.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with execfile replaced by exec(open(...).read()).
    """
    pattern = r''' *(execfile)'''
    if re.search(pattern, line):
        new_line = re.sub(pattern, 'exec(open', line)
        new_line = ' ' * indentation(line) + new_line + '.read())'
        line = new_line
    return line

def make_noninteractive(line):
    """
    Transform a line to be non-interactive by disabling prompts and GUIs.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with interactivity disabled.
    """
    line = make_func_noninteractive(line)
    line = make_system_call_noninteractive(line)
    line = exclude_raw_input(line)
    line = correct_casa_builtins_inp(line)
    line = correct_casa_builtins_help(line)
    line = suppress_gui(line)
    return line

def listCASATasks():
    """
    Return a list of all CASA tasks as obtained from the casapy 'tasks' module,
    and print the difference between that list and the hardcoded list in this script.
    This function requires the casapy module 'tasks'.

    Usage (in casapy):
        >>> import extractCASAscript
        >>> taskList = extractCASAscript.listCASATasks()
    Review the difference between the lists and update casa_tasks as needed.
    """
    from tasks import allcat
    all_tasks = []
    for key in allcat.keys():
        for taskname in allcat[key]:
            if (taskname[0] == '(') or (taskname[0] == '{'):
                taskname = taskname[1:-1]
            if taskname not in all_tasks:
                all_tasks.append(taskname)
    all_tasks.sort()
    all_tasks_set = set(all_tasks)
    casa_tasks_set = set(casa_tasks)
    print("Tasks in casapy but not in this module: " +
          str(all_tasks_set.difference(casa_tasks_set)))
    print("Tasks in this module but not in casapy: " +
          str(casa_tasks_set.difference(all_tasks_set)))
    return all_tasks

def checkModules():
    """
    Check that modules required for the benchmarking script are in the Python path.
    Raises ImportError if casa_call is not found.
    """
    try:
        import casa_call
    except ImportError:
        print("casa_call.py must exist in the casapy module search path!")
        raise


def casa6_line(line):
    """
    Prefix CASA6 task calls with 'casatasks.'.

    Parameters:
        line (str): Script line.
    Returns:
        str: Modified line with 'casatasks.' prefix if task call is detected.
    """
    if extract_task(line) in casa_tasks:
        line = "casatasks.{}".format(line)
    return line

# =====================
# MAIN PROGRAM
# =====================

def main(URL, benchmark=False, diagplotoff=False, plotmsoff=False, noninteractive=False, casa6=False, py2to3=False):
    """
    Create a Python script from a CASA Guide webpage or an existing Python script.

    This function handles both interactive and non-interactive processing of CASA test scripts.
    It fetches or reads the source, parses it into a Python-compatible form, transforms GUI/task
    calls depending on mode, and writes a new script.

    Parameters:
        URL (str): URL to a CASA Guide HTML page or path to a local Python script.
        benchmark (bool): If True, wrap each CASA task call with casa_call timing logic.
        diagplotoff (bool): If True, disable diagnostic plotting commands like plotcal, viewer, etc.
        plotmsoff (bool): If True, specifically disable plotms.
        noninteractive (bool): If True, replace GUI prompts with `sleep` and disable raw_input.
        casa6 (bool): If True, output script will use CASA6-compliant imports (casatools, casatasks).
        py2to3 (bool): If True, update syntax for Python 3 (print function, execfile replacement).
    Returns:
        None. Writes a cleaned and transformed script into the current working directory.

    Files Written:
        - <basename>.py: Output CASA-compatible script.
        - <basename>.benchmark.txt: Benchmark log (if benchmark=True).
        - <basename>.expected: Task sequence (if benchmark=True).
    """
    # Step 1: Determine if the input file is a Python script
    pyInput = False
    if URL[-3:].upper() == '.PY':
        pyInput = True

    # Step 2: Fetch or read the input file (web or local)
    responseLines = []
    outFile = ''
    if URL[:4].upper() == 'HTTP':
        print("Acquiring " + URL)
        # Handle SSL context for Mac OS X and Python 3+
        if os.uname()[0] == 'Darwin':
            import ssl
            if py3:
                req = urllib.request.Request(URL)
                gcontext = ssl.SSLContext(ssl.PROTOCOL_TLS)
                response = urllib.request.urlopen(req, context=gcontext)
                responseLines = response.read().decode('utf-8').split("\n")
            else:
                req = urllib2.Request(URL)
                gcontext = ssl.SSLContext(ssl.PROTOCOL_TLS)
                response = urllib2.urlopen(req, context=gcontext)
                responseLines = response.read().split("\n")
        else:
            if py3:
                req = urllib.request.Request(URL)
                response = urllib.request.urlopen(req)
                responseLines = response.read().decode('utf-8').split("\n")
            else:
                req = urllib2.Request(URL)
                response = urllib2.urlopen(req)
                responseLines = response.read().split("\n")
        # Clean up the output file name
        outFile = URL.split('/')[-1]
        if not pyInput:
            outFile += '.py'
        outFile = outFile.replace("index.php?title=", "")
        outFile = outFile.replace(":", "")
        outFile = outFile.replace("_", "")
        outFile = outFile.replace("%", "_")
    else:
        print("Copying " + URL + " to CWD.")
        os.system('cp ' + URL + ' ./')
        outFile = os.path.basename(URL)
        localFile = open(outFile, 'r')
        responseLines = localFile.read().split("\n")

    # Step 3: Initialize the parser and output line list
    readingCode = False
    lineList = []

    if pyInput:
        # If input is a Python script, use all lines as code
        lineList = responseLines
    else:
        # If input is HTML, extract Python code blocks
        for line in responseLines:
            # Check for the start of a Python code block
            if not readingCode:
                if any([beginBlocks[0] in line, beginBlocks[1] in line, beginBlocks[2] in line, beginBlocks[3] in line, beginBlocks[4] in line]):
                    readingCode = True
                    outline = loseTheJunk(line)
                    lineList += [outline]
                    if endBlock in line:
                        readingCode = False

    # Step 4: Compress lines into logical code statements (handle multi-line statements)
    compressedList = []
    iline = 0
    while iline < len(lineList):
        line = lineList[iline]
        pcount = countParen(line)
        while pcount > 0:
            line += '\n'
            iline += 1
            line += lineList[iline]
            pcount = countParen(line)
        if py3:
            line = line.expandtabs()
        else:
            line = string.expandtabs(line)
        compressedList += [line]
        iline += 1

    print(str(len(lineList)) + " total lines become")
    print(str(len(compressedList)) + " compressed lines")

    # Step 5: Convert shell commands to Python os.system() calls
    for i, line in enumerate(compressedList):
        compressedList[i] = pythonize_shell_commands(compressedList[i])

    # Step 6: Apply non-interactive transformation if requested
    if noninteractive:
        for i, line in enumerate(compressedList):
            compressedList[i] = make_noninteractive(compressedList[i])

    # Step 7: Write output script in the chosen mode
    if benchmark:
        # Benchmark mode: wrap each CASA task call with timing logic
        task_list = []
        task_nums = []
        print("Writing file for execution in benchmarking mode.")
        tasknum = 0
        f = codecs.open(outFile, 'w', 'utf-8')
        checkModules()
        header = benchmark_header(scriptName=outFile)
        for line in header:
            if py3:
                print(line, file=f)
            else:
                print >>f, line
        for line in compressedList:
            if suppress_for_benchmark(line):
                # Suppress tasks that should not run in benchmarking mode
                if py3:
                    print(' ' * indentation(line) + 'pass #' +
                          line.replace('\n', ''), file=f)
                else:
                    print >>f, ' ' * indentation(line) + 'pass #' + \
                        line.replace('\n', '')
            else:
                line = suppress_gui(line)
                if is_task_call(line):
                    this_task = extract_task(line)
                    print("I found a task call for ", this_task)
                    tasknum += 1
                    line = add_benchmarking(line, tasknum)
                    task_list.append(this_task)
                    task_nums.append(tasknum)
                if py3:
                    print(line.decode('utf-8'), file=f)
                else:
                    print >>f, line.decode('utf-8')
        if py3:
            print('casa_call.summarize_bench( out_file, out_file+".summary" )', file=f)
        else:
            print >>f, 'casa_call.summarize_bench( out_file, out_file+".summary" )'
        f.close()

        # Write task list to expectation file for benchmarking
        exp_file = outFile + '.expected'
        print("I am writing the expected flow to a file called " + exp_file)
        f = codecs.open(exp_file, 'w', 'utf-8')
        for i in range(len(task_list)):
            if py3:
                print(task_list[i], task_nums[i], file=f)
            else:
                print >>f, task_list[i], task_nums[i]
        f.close()
    else:
        # Interactive and non-interactive script writing
        f = codecs.open(outFile, 'w', 'utf-8')
        if casa6:
            # CASA6: Gather all task calls for import statements
            task_list = []
            for line in compressedList:
                task_list = is_task_call_casa6(line, task_list)
            task_list = sorted(set(task_list))

            # Remove plotms and viewer from casatasks and import separately if needed
            use_casaplotms = False
            if "plotms" in task_list:
                use_casaplotms = True
                task_list.remove("plotms")
            use_casaviewer = False
            if "viewer" in task_list:
                use_casaviewer = True
                task_list.remove("viewer")
            tasks = ', '.join(map(str, task_list))

            # Write CASA6 import statements
            print("import os, sys, numpy", file=f)
            print("import casatools", file=f)
            print("import casatasks", file=f)
            if not plotmsoff:
                if use_casaplotms:
                    print("import casaplotms", file=f)
                    print("from casaplotms import plotms", file=f)
            if not diagplotoff:
                if use_casaviewer:
                    print("import casaviewer", file=f)
                    print("from casaviewer import viewer", file=f)
            print("from casatasks import ", tasks, file=f)

        for line in compressedList:
            # Step-wise processing for each line
            # Special case: 'viewer' as a bare line
            if line == 'viewer':
                line = 'viewer()\n'
            # Comment out shell escape lines
            if line.startswith("!") or line.startswith("%"):
                line = "#" + line
            # Turn off a generic 'taskname' call (if present)
            line = turnTaskOff('taskname', line)
            # Optionally disable diagnostic plots
            if diagplotoff:
                line = turnDiagPlotsOff(line)
            # Optionally disable plotms
            if plotmsoff:
                line = turnPlotmsOff(line)
            # Non-interactive mode modifications
            if noninteractive:
                line = exclude_raw_input(line)
                line = suppress_gui(line)
                # Special: add pause for plotms
                if extract_task(line) == 'plotms':
                    line = addNonInteractivePause(line)
            else:
                # Interactive: correct built-in calls
                line = correct_casa_builtins_inp(line)
                line = correct_casa_builtins_help(line)
            # Python 2 to 3 compatibility
            if py2to3:
                line = correct_execfile(line)
            # CASA6 compatibility
            if casa6:
                line = correct_casa_builtins_go(line)
                line = comment_out_casa_builtins(line)
                line = convert_execfile(line)
            # Final output
            if py3:
                line = convert_execfile(line)
                print(line, file=f)
            else:
                print(line.decode('utf-8'), file=f)
        f.close()

    print("New file " + outFile + " written to current directory.")
    print("In casapy, run the file using ")
    if sys.version_info[0] > 2 or py2to3:
        print('exec(open("' + outFile + '").read())')
    else:
        print('execfile("' + outFile + '")')
    return


if __name__ == "__main__":
    usage = (
        "%prog [options] URL\n"
        "*URL* should point to a CASA Guide webpage or to a Python script. *URL* can also be\n"
        "a local file system path."
    )
    parser = OptionParser(usage=usage)
    parser.add_option('-a', '--casa6', action="store_true", default=False, help=SUPPRESS_HELP)  # produce CASA6 compatible script
    parser.add_option('-t', '--py2to3', action="store_true", default=False, help=SUPPRESS_HELP)  # produce python 3 compatible script
    parser.add_option('-b', '--benchmark', action="store_true", default=False, help="produce benchmark test script")
    parser.add_option('-n', '--noninteractive', action="store_true", default=False, help="make script non-interactive (non-benchmark mode only)")
    parser.add_option('-p', '--plotmsoff', action="store_true", help="turn off all plotms commands")
    parser.add_option('-d', '--diagplotoff', action="store_true", help="turn off diagnostic plots (imview, plotms, plotcal, aU.plotbandpass, plotants, plotxy)")
    (options, args) = parser.parse_args()
    if len(args) != 1:
        parser.print_help()
        sys.exit(1)
    main(
        args[0],
        benchmark=options.benchmark,
        diagplotoff=options.diagplotoff,
        plotmsoff=options.plotmsoff,
        noninteractive=options.noninteractive,
        casa6=options.casa6,
        py2to3=options.py2to3
    )
    sys.exit(0)


