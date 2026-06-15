"""
XML Test Result Converter

This script converts raw or incomplete test result files into a standardized
JUnit-style XML format suitable for test reporting systems such as Bamboo.

Functionality:
- If the input file is missing or empty, generates a default XML file with
  a single failure entry indicating no tests were run.
- If the input file exists, parses <testsuite> elements from its contents,
  aggregates test statistics (tests, failures, errors, skipped), and
  writes a consolidated XML report.
- Preserves test case details and timestamps, and formats results according
  to JUnit-compatible XML conventions.

Key Features:
- Aggregates multiple <testsuite> sections into a single XML report.
- Distinguishes between skipped and failed tests, while treating errors
  as failures for Bamboo compatibility.
- Automatically sets metadata such as hostname, timestamp, and runtime.
- Uses Python’s built-in `xml.etree` for XML generation and parsing.

Usage:
    python convert_results.py --infile <input_file> --outfile <output_file>

Args:
    --infile   Path to the input test results file.
    --outfile  Path to the output JUnit XML file.
"""

import xml.etree.ElementTree as ET
import re
import datetime
import socket
import argparse
import os


def convert(filename, outfile, xmlmod="xmlrunner"):
    """
    Converts a test result file to an XML format suitable for a test report.

    This function reads a test result file, either creating a default XML file if the
    input file does not exist or converting the contents of an existing test result file
    into a standardized XML format.

    If the input file does not exist:
    - Creates a new XML file with default values indicating that no tests were generated.
    - Sets various attributes such as the hostname, timestamp, and test details.

    If the input file exists:
    - Reads the file contents and extracts test results using regular expressions.
    - Parses and aggregates test results, including the number of tests, failures, errors,
      and skipped tests.
    - Constructs an XML document with the aggregated results and writes it to the specified
      output file.

    Args:
        filename (str): The path to the input test result file. If the file does not exist,
                        a default XML file is generated.
        outfile (str): The path to the output XML file where the converted results will be
                       written.
        xmlmod (str): The XML module used for parsing. Default is "xmlrunner". If set to
                      "unittest-xml-reporting", the function will handle the XML format accordingly.

    Returns:
        None

    Raises:
        Exception: If there is an issue with reading the input file or writing to the output
                   file.

    Example:
        convert('input_results.xml', 'output_results.xml')
    """
    if not os.path.isfile(filename) or os.stat(filename).st_size == 0:
        if os.path.isfile(filename):
            os.remove(filename)
        print(f"File {filename} does not exist. Generating:...")
        fmessage = f"{filename} Not Generated. Check Log"
        name = filename.split(".py")[0].split("/")[-1]
        e = datetime.datetime.now()
        timestamp = e.strftime("%Y-%m-%dT%H:%M:%S.%f")

        data = ET.Element("testsuites")
        element1 = ET.SubElement(data, "testsuite")
        element1.set("name", "'{}'".format(name))
        element1.set("errors", "0")
        element1.set("failures", "1")
        element1.set("skipped", "0")
        element1.set("tests", "1")
        element1.set("time", "0.01")
        element1.set("timestamp", timestamp)
        element1.set("hostname", socket.gethostname())

        s_elem1 = ET.SubElement(element1, "testcase")
        s_elem1.set("classname", "{}.SomeClass".format(name))
        s_elem1.set("name", "{}".format(name))
        s_elem1.set("time", "0.01")

        ss_elem1 = ET.SubElement(s_elem1, "failure")
        ss_elem1.set("message", fmessage)
        ss_elem1.text = fmessage
        b_xml = ET.tostring(data)

        with open(outfile, "wb") as f:
            f.write(b_xml)
        return

    print("Reading: ", filename)
    with open(filename, "r") as f:
        data = f.read()
    print("Converting... ")
    if xmlmod == 'unittest-xml-reporting':
        data = data.replace("<testsuites>","").replace("</testsuites>","")
        declaration = ""
    else:
        declaration="<?xml version='1.0' encoding='UTF-8'?>"

    results = re.findall('(?s)(?<=<testsuite).*?(?=</testsuite>)', data)
    start="""{}
    <testsuite
    """.format(declaration)
    end="""</testsuite>"""
    name = filename.split(".py")[0].split("/")[-1]

    e = datetime.datetime.now()
    timestamp = e.strftime("%Y-%m-%dT%H:%M:%S.%f")
    data = ET.Element("testsuites")
    element1 = ET.SubElement(data, "testsuite")
    element1.set("name", "'{}'".format(name))

    tests, failures, errors, skipped = 0, 0, 0, 0

    runtime = 0.0
    for result in results:
        s = "{}{}{}".format(start, result, end)
        root = ET.fromstring(s)
        if "tests" in root.attrib.keys():
            tests = tests + int(root.attrib["tests"])
        if "failures" in root.attrib.keys():
            failures = failures + int(root.attrib["failures"])
        if "errors" in root.attrib.keys():
            errors = errors + int(root.attrib["errors"])
        # if "skipped" in root.attrib.keys(): skipped = skipped + int(root.attrib['skipped'])
        runtime = runtime + float(root.attrib["time"])

        for i,value in enumerate(root):
            if not root[i].attrib: continue
            #print(root[i].attrib)
            s_elem1 = ET.SubElement(element1, 'testcase')
            s_elem1.set('classname', "{}".format(name))
            s_elem1.set('name', "{}.{}".format(root[i].attrib['classname'],root[i].attrib['name']))
            s_elem1.set('time', root[i].attrib['time'])
            if len(list(root[i])) != 0:
                for child in list(root[i]):
                    if child.attrib:
                        if child.attrib['type'] == 'skip':
                            ss_elem1 = ET.SubElement(s_elem1, 'skipped')
                            skipped = skipped + 1
                        else:
                            ss_elem1 = ET.SubElement(s_elem1, 'failure')
                        fmessage = child.attrib['message']
                        ss_elem1.set('message', fmessage)
                        ss_elem1.text = fmessage

    element1.set('hostname', socket.gethostname())
    element1.set('timestamp', timestamp)
    element1.set('errors', "0") # for Bamboo, Errors are treated as Failures
    element1.set('failures', str(max(failures, errors))) # for Bamboo, Errors are treated as Failures
    element1.set('skipped', str(skipped))
    element1.set('tests', str(tests))
    element1.set('time', str(round(runtime, 3)))
    b_xml = ET.tostring(data)

    with open(outfile, "wb") as f:
        if xmlmod == 'unittest-xml-reporting':
            f.write(b"<?xml version='1.0' encoding='UTF-8'?>")
        f.write(b_xml)
    print("File Written To: ",outfile )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--infile", help="XMLRunner module File")
    parser.add_argument("--outfile", help="Converted XMLRunner Output File")
    parser.add_argument("--xmlmod", help="PyUnit-based test runner installed",
                         nargs='?', const="xmlrunner")
    args = parser.parse_args()

    convert(args.infile, args.outfile, args.xmlmod)
