"""Module for asynchronously running shell commands and processing their output within the test suite.

This module provides functionality to execute shell commands asynchronously with streaming
stdout and stderr output handling. It is primarily used to run test executables, capture their
output in real-time, and detect test failures or passes based on output patterns.

The ShellRunner class encapsulates this functionality and maintains state about failed tests
and overall test suite pass status.

Usage:
    runner = ShellRunner()
    failed_tests = runner.runshell(['./mytest'], timeout=60)
"""

import subprocess
import os, sys

import asyncio

# Streaming logic from here:
# https://kevinmccarthy.org/2016/07/25/streaming-subprocess-stdin-and-stdout-with-asyncio-in-python/

async def _read_stream(stream, cb):
    """
    Asynchronously read lines from a stream and pass them to a callback.

    Parameters
    ----------
    stream : asyncio.StreamReader
        The asynchronous stream to read lines from (stdout or stderr).
    cb : callable
        Callback function to process each line read from the stream.

    Returns
    -------
    None

    Notes
    -----
    This coroutine reads the stream line-by-line until EOF is reached.
    """
    while True:
        line = await stream.readline()  # Read one line asynchronously
        if line:
            cb(line)  # Process the line using the callback
        else:
            break  # EOF reached, exit loop


async def _stream_subprocess(cmd, stdout_cb, stderr_cb, cwd):
    """
    Execute a subprocess asynchronously with streaming stdout and stderr.

    Parameters
    ----------
    cmd : list of str
        Command and arguments to execute.
    stdout_cb : callable
        Callback to process stdout lines.
    stderr_cb : callable
        Callback to process stderr lines.
    cwd : str
        Working directory in which to execute the command.

    Returns
    -------
    int
        The subprocess return code.

    Notes
    -----
    Uses asyncio subprocess API to launch the command and concurrently read stdout and stderr.
    Compatibility logic is included for Python versions <= 3.11.
    """
    process = await asyncio.create_subprocess_exec(*cmd,
                                                   stdout=asyncio.subprocess.PIPE,
                                                   stderr=asyncio.subprocess.PIPE,
                                                   cwd=cwd)
    # Concurrently read stdout and stderr streams
    if sys.version_info <= (3,11):
        await asyncio.wait([
            _read_stream(process.stdout, stdout_cb),
            _read_stream(process.stderr, stderr_cb)
        ])
    else:
        await asyncio.gather(
            _read_stream(process.stdout, stdout_cb),
            _read_stream(process.stderr, stderr_cb)
        )
    return await process.wait()  # Wait for process to exit and return code


def execute(cmd, to,stdout_cb, stderr_cb, cwd):
    """
    Run the given command asynchronously with a timeout, processing output via callbacks.

    Parameters
    ----------
    cmd : list of str
        Command and arguments to execute.
    to : int
        Timeout in seconds for command execution.
    stdout_cb : callable
        Callback to process stdout lines.
    stderr_cb : callable
        Callback to process stderr lines.
    cwd : str
        Working directory for command execution.

    Returns
    -------
    int
        The return code of the executed command.

    Notes
    -----
    Runs the asynchronous subprocess execution within the current event loop, enforcing a timeout.
    """
    loop = asyncio.get_event_loop()
    rc = loop.run_until_complete(asyncio.wait_for(
        _stream_subprocess(
            cmd,
            stdout_cb,
            stderr_cb,
            cwd
        ), timeout=to))
    #loop.close()
    return rc


class ShellRunner:
    """
    Class to run shell commands with asynchronous streaming output handling for test execution.

    Attributes
    ----------
    mypath : str
        Directory path of this script.
    failed_tests : list of str
        List of test names that failed during execution.
    test_suite_passed : bool
        Flag indicating if the test suite passed based on output parsing.

    Methods
    -------
    process_stdout(x)
        Process a line of stdout output.
    process_stderr(x)
        Process a line of stderr output and detect failures or passes.
    runshell(cmd, timeout, cwd=None)
        Run a shell command with timeout and capture failed tests.
    """

    mypath = ""

    def __init__(self):
        """
        Initialize ShellRunner instance, setting path and initializing state.
        """
        self.mypath = os.path.dirname(os.path.realpath(__file__))
        self.failed_tests = []
        self.test_suite_passed = False

    def process_stdout(self, x):
        """
        Process a line of standard output from the subprocess.

        Parameters
        ----------
        x : bytes
            A line of output from stdout.

        Returns
        -------
        None

        Notes
        -----
        Decodes the line and prints it.
        """
        message = x.decode('utf-8').rstrip("\n\r")
        print("%s" % message)

    def process_stderr(self, x):
        """
        Process a line of standard error from the subprocess and detect test results.

        Parameters
        ----------
        x : bytes
            A line of output from stderr.

        Returns
        -------
        None

        Notes
        -----
        Decodes the line, prints it, and parses for failure or pass indicators.
        Updates internal lists and flags accordingly.
        """
        message = x.decode('utf-8').rstrip("\n\r")
        print("%s" % message)
        if(message.startswith("FAIL:")):
            # Extract failed test name and record it
            self.failed_tests.append(message.split("FAIL: ")[1].split()[0])
        # Some MPI tests will return 1 "by design" so check for "OK" message
        if (message.startswith("OK (skipped=")):
            print("Marking test as passed.")
            self.test_suite_passed = True

    def runshell(self, cmd, timeout,cwd=None,):
        """
        Run a shell command with a timeout, capturing failed tests and handling exceptions.

        Parameters
        ----------
        cmd : list of str
            Command and arguments to execute.
        timeout : int
            Timeout in seconds for command execution.
        cwd : str, optional
            Working directory to execute the command in. Defaults to '../work' relative to script.

        Returns
        -------
        list of str
            List of failed test names detected during execution.

        Raises
        ------
        TypeError
            If cmd is not a list.

        Notes
        -----
        Executes the command asynchronously with streaming output.
        Handles subprocess errors and exceptions by recording failures.
        """
        if not isinstance(cmd, list):
            raise TypeError("Input type must a list.")
        if cwd == None:
            cwd = self.mypath + "/../work"
        print("Executing: " + str(cmd))
        # result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, cwd=self.mypath + "../work")
        try: 
            # Execute the command asynchronously with callbacks for stdout and stderr
            result = execute(
                cmd,
                int(timeout),
                lambda x: self.process_stdout(x),
                lambda x: self.process_stderr(x),
                cwd
            )
            print ("Executor result: " + str(result))
            if (result != 0 ):
                # Record failure if non-zero exit code
                self.failed_tests.append("Executor returned a non-zero exit code")
                if self.test_suite_passed:
                    # Special case: test script indicates pass despite non-zero exit code,
                    # likely due to MPI teardown issues
                    print("Test executor returned a non-zero exit code but test script indicates a pass with" +
                        "\"OK (skipped=...\". Assuming failed MPI teardown. Marking test as passed.")
                    self.failed_tests = []
        except Exception as e:
            # Catch all exceptions during execution and record failure
            print(str(e))
            self.failed_tests.append("Caught exception during test execution.")
         
        print ("Failed tests:" + str(self.failed_tests))
        return self.failed_tests
