"""Module for generating xUnit-compatible XML test reports.

This module defines the Xunit class, which collects test results and generates
an XML report suitable for integration with CI systems that support the xUnit format.
"""

class Xunit:
    xml_escape_table = {
        "&": "&amp;",
        '"': "&quot;",
        "'": "&apos;",
        ">": "&gt;",
        "<": "&lt;",
    }

    results = []
    fail_total = 0

    def append_result(self, testname, runtime, returncode, testerr):
        """
        Append a test result to the internal results list.

        Parameters:
            testname (str): The name of the test.
            runtime (str): The runtime of the test as a string (e.g., 'HH:MM:SS.ssssss').
            returncode (int): The return code of the test process.
            testerr (str): The error message or output from the test if any.

        Returns:
            None
        """
        result = {
            "testname": testname,
            "runtime": runtime,
            "returncode": returncode,
            "testerr": testerr,
        }
        self.results.append(result)

    def xml_escape(self, text):
        """
        Escape special XML characters in a string to ensure valid XML output.

        Parameters:
            text (str): The input string to escape.

        Returns:
            str: The escaped string safe for XML.
        """
        return "".join(self.xml_escape_table.get(c, c) for c in text)

    def test_result_to_xml(self, result):
        """
        Convert a single test result dictionary to an xUnit XML testcase element string.

        Parameters:
            result (dict): A dictionary containing keys 'testname', 'runtime', 'returncode', and 'testerr'.

        Returns:
            str: An XML string representing the testcase element.

        Notes:
            - The runtime string is parsed into total seconds.
            - If the return code is non-zero, a failure element is added with a signal description.
            - The failure count is updated accordingly.
        """
        import signal
        import datetime
        import time

        # Parse the runtime string into a time struct, ignoring microseconds part after comma
        x = time.strptime(result['runtime'].split(',')[0], '%H:%M:%S.%f')
        runtime = datetime.timedelta(
            hours=x.tm_hour,
            minutes=x.tm_min,
            seconds=x.tm_sec).total_seconds()

        # Increment fail_total by length of testerr string (may be zero if no error)
        self.fail_total = self.fail_total + len(result['testerr'])

        # Construct the opening testcase tag with classname, name, and time attributes
        testxml = '<testcase classname="' + result['testname'].replace(".py", "") + '.{}"'.format(result['testname'].replace(".py", "")) \
            + ' name="' + result['testname'].replace(".py", "") + '" time="' + str(runtime) + '">'

        if (result['returncode'] != 0):
            fMessage = result['testerr']
            try:
                # Attempt to get a human-readable signal description for the return code
                fMessage = signal.strsignal(abs(result['returncode']))
            except:
                # Fallback to signal name if strsignal is unavailable
                fMessage = signal.Signals(abs(result['returncode'])).name
            # Append failure element with the failure message
            testxml = testxml + '<failure>' + str(fMessage) + '</failure>'
            if self.fail_total == 0:
                # Ensure fail_total is at least 1 if failure detected
                self.fail_total = self.fail_total + 1

        testxml = testxml + '</testcase>\n'
        return testxml

    def generateXml(self, testname):
        """
        Generate the full xUnit XML report file from the collected test results.

        Parameters:
            testname (str): The base name for the output XML file (prefix 'xUnit-' will be added).

        Returns:
            None

        Notes:
            - The XML file is written to "xUnit-{testname}.xml".
            - Includes test suite metadata such as total tests, failures, timestamp, and hostname.
        """
        import datetime, socket
        e = datetime.datetime.now()
        timestamp = e.strftime('%Y-%m-%dT%H:%M:%S.%f')

        # Convert all test results to XML testcase elements
        xmlResults = list(map(lambda result: self.test_result_to_xml(result), self.results))

        # Construct the XML header with testsuite attributes
        testHeader = '<?xml version="1.0" encoding="UTF-8"?>' + "\n" \
            + '<testsuites><testsuite name="runtest.bamboo" tests="' \
            + str(len(self.results)) + '" errors="' + str(self.fail_total) + '"' \
            + ' failures="' + str(self.fail_total) + '" skipped="0" timestamp="' + timestamp \
            + '" hostname="' + socket.gethostname() + '">\n'

        # Debug print of the results list
        print("Results: " + str(self.results))

        # Closing tags for testsuite and testsuites
        testFooter = "\n</testsuite></testsuites>"

        # Write the complete XML string to the output file
        with open("xUnit-" + testname + ".xml", "w+") as xUnit:
            xUnit.write(testHeader + ''.join(xmlResults) + testFooter)
