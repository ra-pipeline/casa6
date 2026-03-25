"""
Weblog Module Documentation
===========================

The `Weblog` class is responsible for generating comprehensive HTML reports and pytest-compatible XML
test summaries for CASA (Common Astronomy Software Applications) regression and unit tests.

Key Responsibilities:
- Generate interactive HTML weblogs with detailed test results
- Create pytest-style XML reports for test infrastructure integration
- Format and style test summaries, status tables, and detailed test information
- Handle visualization of test artifacts (images, logs, execution details)

Core Methods:

1. __init__(taskname, localdict)
    Initializes a Weblog instance with task metadata and test results.

2. generate_pytest_xml(testname, dictionary)
    Creates a JUnit-compatible XML file documenting all test results with timing and status information.
    Output filename: "<testname>_pytest.xml"

3. generate_header(testname)
    Creates the HTML document structure including DOCTYPE, head, and title elements.
    Output filename: "test_<taskname>_weblog.html"

4. write_modal_style()
    Defines CSS styles for modal dialogs used to display enlarged images and detailed content views.

5. generate_status_table_style(dictionary)
    Applies comprehensive CSS styling to the status table including collapsible sections and responsive design.

6. generate_tail(dictionary)
    Writes closing HTML tags and JavaScript for interactive features (collapsible sections, image modals).

7. generate_table_row(counter, test, description, runtime, status_color)
    Generates a single table row displaying individual test results with status coloring.

8. generate_status_table(dictionary, show_passed)
    Creates the main status table summarizing all test results with pass/fail indicators and runtimes.

9. generate_summary_box(dictionary, show_passed)
    Generates detailed collapsible summary sections for each test with task execution details.

10. generate_summary_box_intro(dictionary, key, show_passed)
     Creates the header section for a test summary including title, description, timing, and status.

11. write_inline_list(array)
     Renders an HTML unordered list with support for embedded images and PNG display with modal functionality.

12. write_inline_dict(dictionary)
     Formats a dictionary as displayable HTML key-value pairs.

13. add_miscellaneous_info(subdictionary)
     Processes and displays additional test metadata including lists, nested dictionaries, and formatted text.

14. generate_weblog(show_passed)
     Master orchestration method that sequentially generates all weblog components and XML output in proper order.

- localdict (dict): Contains complete test results and metadata for all tests
- taskname (str): Identifier for the CASA task or test suite being documented
- test_counter (int): Tracks test numbering for table row generation
- total_runtime (float): Accumulated time across all test executions
- collective_runtime (float): Total runtime for XML report calculations
- count (int): Counter for total test cases
- all_passed (bool): Flag indicating whether all tests in current context passed
- failed (int): Counter for failed test cases in XML generation
- timestamp (str): ISO format timestamp for XML report generation
- hostname (str): Machine hostname for XML report metadata

The class generates output files:
- HTML: "test_<taskname>_weblog.html" - Interactive HTML report
- XML: "<testname>_pytest.xml" - JUnit/pytest compatible test results

Design Patterns:
- File I/O: Uses append mode ('a+') for incremental HTML generation
- Styling: Separates CSS into dedicated style-writing methods
- Content Organization: Modular structure with single-responsibility methods
- Interactivity: Integrates JavaScript for modal dialogs and collapsible sections
"""



import datetime
import re
import socket
import casatools

tb = casatools.table()


class Weblog:
    """
    Weblog class for generating HTML reports summarizing CASA test results.

    Attributes:
        localdict (dict): Dictionary containing test results and metadata.
        taskname (str): Name of the CASA task or test suite.
        test_counter (int): Counter for test cases.
        total_runtime (float): Total runtime of all tests.
        all_passed (bool): Whether all tests passed.
    """

    def __init__(self, taskname, localdict):
        """
        Initialize a Weblog instance.

        Args:
            taskname (str): Name of the CASA task or test suite.
            localdict (dict): Dictionary containing test results and metadata.
        """
        self.localdict = localdict
        self.taskname = taskname
        self.test_counter = 1
        self.total_runtime = 0
        self.collective_runtime = 0
        self.count = 0
        self.all_passed = True

    def generate_pytest_xml(self, testname, dictionary):
        """
        Generates a pytest style XML report for the given test results.
        The XML file is named "test_<test>_pytest.xml".
        """
        with open("{}_pytest.xml".format(testname.lower().replace(" ", "_")), 'w') as junitxml_file:
            junitxml_file.write('<?xml version="1.0" encoding="utf-8"?>' + '\n')
            self.collective_runtime = 0
            self.count = 0
            self.failed = 0
            self.timestamp = datetime.datetime.now().strftime('%Y-%m-%dT%H:%M:%S.%f')
            self.hostname = socket.gethostname()

            for key, value in dictionary.items():
                self.collective_runtime += value['runtime']
                if value['status'] == False:
                    self.failed += 1
                self.count += 1
            junitxml_file.write('<testsuites name="pytest tests">' + '\n')
            junitxml_file.write('<testsuite name="\'{}\'" errors="0" failures="{}" skipped="0" tests="{}" time="{}" timestamp="{}" hostname="{}">'.format(
                testname.lower().replace(" ", "_"), self.failed, self.count, self.collective_runtime, self.timestamp, self.hostname) + '\n')
            for key, value in dictionary.items():
                junitxml_file.write('  <testcase classname="{}" name="{}" time="{}">'.format(testname.lower().replace(" ", "_"), key, value['runtime']) + '\n')
                if value['status'] == False:
                    junitxml_file.write('    <failure message="Test {} failed">'.format(key) + '\n')
                    junitxml_file.write('      Test {} failed.'.format(key) + '\n')
                    junitxml_file.write('    </failure>' + '\n')
                junitxml_file.write('  </testcase>' + '\n')
            junitxml_file.write('</testsuite>' + '\n')
            junitxml_file.write('</testsuites>' + '\n')

    def generate_header(self, testname):
        """
        Write the HTML header and opening tags for the weblog.

        Args:
            testname (str): Name of the test to display in the header.
        """
        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "w"
        ) as self.html:
            self.html.write("<!doctype html>" + "\n")
            self.html.write('<html lang="en">' + "\n")
            self.html.write("<head>" + "\n")
            self.html.write('<meta charset="utf-8">' + "\n")
            self.html.write("<title>{}</title>".format(testname) + "\n")
            self.html.write(
                '<meta name="description" content="The HTML5 Herald">' + "\n"
            )
            self.html.write('<meta name="author" content="SitePoint">' + "\n")
            self.html.write(
                '<link rel="stylesheet" href="css/styles.css?v=1.0">' + "\n"
            )
            self.html.write("</head>" + "\n")
            self.html.write("<body>" + "\n")
            self.html.write('<script src="js/scripts.js"></script>' + "\n")
            self.html.write("<h1>{}</h1>".format(testname) + "\n")

    def write_modal_style(self):
        """
        Write CSS styles for modal image display in the weblog HTML.
        """
        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "a+", encoding='utf-8'
        ) as self.html:
            self.html.write(" /* Style the Image Used to Trigger the Modal */" + "\n")
            self.html.write(".myImg {" + "\n")
            self.html.write(
                "border-radius: 5px; cursor: pointer; transition: 0.3s; }" + "\n"
            )
            self.html.write(".myImg:hover{" + "\n")
            self.html.write("opacity: 0.7;}" + "\n")
            self.html.write("/* The Modal (background) */" + "\n")
            self.html.write(".modal {" + "\n")
            self.html.write("  display: none; /* Hidden by default */" + "\n")
            self.html.write("  position: fixed; /* Stay in place */" + "\n")
            self.html.write("  z-index: 1; /* Sit on top */" + "\n")
            self.html.write("  padding-top: 100px; /* Location of the box */" + "\n")
            self.html.write("  left: 0;" + "\n")
            self.html.write("  top: 0;" + "\n")
            self.html.write("  width: 100%; /* Full width */" + "\n")
            self.html.write("  height: 100%; /* Full height */" + "\n")
            self.html.write("  overflow: auto; /* Enable scroll if needed */" + "\n")
            self.html.write(
                "  background-color: rgb(0,0,0); /* Fallback color */" + "\n"
            )
            self.html.write(
                "  background-color: rgba(0,0,0,0.9); /* Black w/ opacity */" + "\n"
            )
            self.html.write("  word-wrap: break-word; /* Wrap Text */" + "\n")
            self.html.write("}" + "\n")
            self.html.write("/* Modal Content (Image) */" + "\n")
            self.html.write(".modal-content {" + "\n")
            self.html.write("  margin: auto;" + "\n")
            self.html.write("  display: block;" + "\n")
            self.html.write("  width: 80%;" + "\n")
            self.html.write("  max-width: 700px;" + "\n")
            self.html.write("}" + "\n")
            self.html.write(
                "/* Caption of Modal Image (Image Text) - Same Width as the Image */"
                + "\n"
            )
            self.html.write("#caption {" + "\n")
            self.html.write("  margin: auto;" + "\n")
            self.html.write("  display: block;" + "\n")
            self.html.write("  width: 80%;" + "\n")
            self.html.write("  max-width: 700px;" + "\n")
            self.html.write("  text-align: center;" + "\n")
            self.html.write("  color: #ccc;" + "\n")
            self.html.write("  padding: 10px 0;" + "\n")
            self.html.write("  height: 150px;" + "\n")
            self.html.write("}" + "\n")
            self.html.write("/* Add Animation - Zoom in the Modal */" + "\n")
            self.html.write(".modal-content, #caption {" + "\n")
            self.html.write("  animation-name: zoom;" + "\n")
            self.html.write("  animation-duration: 0.6s;" + "\n")
            self.html.write("}" + "\n")
            self.html.write("@keyframes zoom {" + "\n")
            self.html.write("  from {transform:scale(0)}" + "\n")
            self.html.write("  to {transform:scale(1)}" + "\n")
            self.html.write("}" + "\n")
            self.html.write("/* The Close Button */" + "\n")
            self.html.write(".close {" + "\n")
            self.html.write("  position: absolute;" + "\n")
            self.html.write("  top: 15px;" + "\n")
            self.html.write("  right: 35px;" + "\n")
            self.html.write("  color: #f1f1f1;" + "\n")
            self.html.write("  font-size: 40px;" + "\n")
            self.html.write("  font-weight: bold;" + "\n")
            self.html.write("  transition: 0.3s;" + "\n")
            self.html.write("}" + "\n")
            self.html.write(".close:hover," + "\n")
            self.html.write(".close:focus {" + "\n")
            self.html.write("  color: #bbb;" + "\n")
            self.html.write("  text-decoration: none;" + "\n")
            self.html.write("  cursor: pointer;" + "\n")
            self.html.write("}" + "\n")

            self.html.write(".wrap {" + "\n")
            self.html.write(
                "  text-wrap: wrap; text-wrap-style: wrap;flex: 1 0 auto;" + "\n"
            )
            self.html.write("}" + "\n")

            self.html.write("/* 100% Image Width on Smaller Screens */" + "\n")
            self.html.write("@media only screen and (max-width: 700px){" + "\n")
            self.html.write("  .modal-content {" + "\n")
            self.html.write("    width: 100%;" + "\n")
            self.html.write("  }" + "\n")
            self.html.write("} " + "\n")

    def generate_status_table_style(self, dictionary):
        """
        Write CSS styles for the status table and call modal style writer.

        Args:
            dictionary (dict): Test results dictionary (for context).
        """
        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "a+"
        ) as self.html:
            self.html.write('<style type="text/css">' + "\n")
            self.html.write(
                ".collapsible {background-color: #777;color: white;cursor: pointer;padding: 18px;width: 100%;border: none;text-align: left;outline: none;font-size: 15px;}"
                + "\n"
            )
            self.html.write(
                ".active, .collapsible:hover { background-color: #555;}" + "\n"
            )
            self.html.write(
                ".content {padding: 0 18px;display: none;overflow: hidden;background-color: #f1f1f1;}"
                + "\n"
            )
            self.html.write(
                ".boxed { border: 1px solid green ;padding: 0 5px 0 5px;margin: 50px}"
                + "\n"
            )
            self.html.write(".tg  {border-collapse:collapse;border-spacing:0;}" + "\n")
            self.html.write(
                ".tg td{font-family:Arial, sans-serif;font-size:14px;padding:10px 5px;border-style:solid;border-width:1px;overflow:hidden;word-break:normal;border-color:black;word-wrap:break-word;}"
                + "\n"
            )
            self.html.write(
                ".tg th{font-family:Arial, sans-serif;font-size:14px;font-weight:normal;padding:10px 5px;border-style:solid;border-width:1px;overflow:hidden;word-break:normal;border-color:black;word-wrap:break-word;}"
                + "\n"
            )
            self.html.write(".tg .tg-0lax{text-align:left;vertical-align:top}" + "\n")
            self.html.write(
                ".tg .tg-ck9b{background-color:#009901;color:#32cb00;text-align:left;vertical-align:top}"
                + "\n"
            )
            self.html.write(
                ".tg .tg-r50r{background-color:#cb0000;text-align:left;vertical-align:top}"
                + "\n"
            )
            self.html.write(
                ".tg-sort-header::-moz-selection{background:0 0}.tg-sort-header::selection{background:0 0}.tg-sort-header{cursor:pointer}.tg-sort-header:after{content:"
                ";float:right;margin-top:7px;border-width:0 5px 5px;border-style:solid;border-color:#404040 transparent;visibility:hidden}.tg-sort-header:hover:after{visibility:visible}.tg-sort-asc:after,.tg-sort-asc:hover:after,.tg-sort-desc:after{visibility:visible;opacity:.4}.tg-sort-desc:after{border-bottom:none;border-width:5px 5px 0}"
                + "\n"
            )
        Weblog(self.taskname, self.localdict).write_modal_style()
        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "a+"
        ) as self.html:
            self.html.write("</style>" + "\n")

    def generate_tail(self, dictionary):
        """
        Write the closing HTML and JavaScript for the weblog, including modal and collapsible logic.

        Args:
            dictionary (dict): Test results dictionary (for context).
        """
        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "a+"
        ) as self.html:
            self.html.write("<script>" + "\n")
            self.html.write(
                'var coll = document.getElementsByClassName("collapsible");' + "\n"
            )
            self.html.write("var i;" + "\n")
            self.html.write("for (i = 0; i < coll.length; i++) {" + "\n")
            self.html.write('  coll[i].addEventListener("click", function() {' + "\n")
            self.html.write('    this.classList.toggle("active");' + "\n")
            self.html.write("    var content = this.nextElementSibling;" + "\n")
            self.html.write('    if (content.style.display === "block") {' + "\n")
            self.html.write('      content.style.display = "none";' + "\n")
            self.html.write("    } else {" + "\n")
            self.html.write('      content.style.display = "block";' + "\n")
            self.html.write("    }" + "\n")
            self.html.write("  });" + "\n")
            self.html.write("}" + "\n")
            self.html.write("// Get the modal" + "\n")
            self.html.write("var modal = document.getElementById('myModal');" + "\n")
            self.html.write(
                '// Get the image and insert it inside the modal - use its "alt" text as a caption'
                + "\n"
            )
            self.html.write("var img = $('.myImg');" + "\n")
            self.html.write('var modalImg = $("#img01");' + "\n")
            self.html.write(
                'var captionText = document.getElementById("caption");' + "\n"
            )
            self.html.write("$('.myImg').click(function(){" + "\n")
            self.html.write('    modal.style.display = "block";' + "\n")
            self.html.write("    var newSrc = this.src;" + "\n")
            self.html.write("    modalImg.attr('src', newSrc);" + "\n")
            self.html.write("    captionText.innerHTML = this.alt;" + "\n")
            self.html.write("});" + "\n")
            self.html.write("// Get the <span> element that closes the modal" + "\n")
            self.html.write(
                'var span = document.getElementsByClassName("close")[0];' + "\n"
            )
            self.html.write(
                "// When the user clicks on <span> (x), close the modal" + "\n"
            )
            self.html.write("span.onclick = function() {" + "\n")
            self.html.write('  modal.style.display = "none";' + "\n")
            self.html.write("}" + "\n")
            self.html.write("</script>" + "\n")
            self.html.write("</body>" + "\n")
            self.html.write("</html>" + "\n")

    def generate_table_row(self, counter, test, description, runtime, status_color):
        """
        Write a single row of the status table in the weblog HTML.

        Args:
            ... (see implementation for details)
        """
        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "a+"
        ) as self.html:
            self.html.write("<tr>" + "\n")
            self.html.write('<td class="tg-0lax">{}</td>'.format(counter) + "\n")
            self.html.write('<td class="tg-0lax">{}</td>'.format(test) + "\n")
            self.html.write('<td class="tg-0lax">{}</td>'.format(description) + "\n")
            # print("######################## RUNTIME: {}".format(runtime))
            if isinstance(runtime, float):
                self.html.write(
                    '<td class="tg-0lax">{}s</td>'.format(round(runtime, 2)) + "\n"
                )
            else:
                self.html.write(
                    '<td class="tg-0lax">{}s</td>'.format(round(runtime[0], 2)) + "\n"
                )
            self.html.write("<td class={}></td>".format(status_color) + "\n")
            self.html.write("</tr>" + "\n")

    def generate_status_table(self, dictionary, show_passed):
        """
        Write the full status table of test results to the weblog HTML.

        Args:
            dictionary (dict): Test results dictionary.
            show_passed (bool): Whether to include passed tests in the table.
        """
        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "a+"
        ) as self.html:
            self.html.write('<table id="tg-cC48w" class="tg">' + "\n")
            self.html.write("<tr>" + "\n")
            self.html.write('<th class="tg-0lax">#</th>' + "\n")
            self.html.write('<th class="tg-0lax">Test Name</th>' + "\n")
            self.html.write('<th class="tg-0lax">Description </th>' + "\n")
            self.html.write('<th class="tg-0lax">Run Time</th>' + "\n")
            self.html.write('<th class="tg-0lax">Status</th>' + "\n")
            self.html.write("</tr>" + "\n")
        self.test_counter = 1
        self.all_passed = True
        for key, value in dictionary.items():
            if not show_passed:
                if value['status'] == True:
                    continue
            self.all_passed = False
            Weblog(self.taskname, self.localdict).generate_table_row(str(self.test_counter), str(key), value['description'],  value['runtime'], "tg-ck9b" if value['status'] == True else "tg-r50r" )
            self.total_runtime += value['runtime']
            self.test_counter += 1
        Weblog(self.taskname, self.localdict).generate_table_row(
            str(self.test_counter),
            "Total",
            "Total test runtime",
            self.total_runtime,
            "tg-ck9b",
        )

        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "a+"
        ) as self.html:
            if self.all_passed:
                self.html.write("<tr>" + "\n")
                self.html.write('<td class="tg-0lax">All Test Passed</td>' + "\n")
                self.html.write("</tr>" + "\n")
            self.html.write("</table>" + "\n")

    def generate_summary_box(self, dictionary, show_passed):
        """
        Write a summary box with overall test results to the weblog HTML.

        Args:
            dictionary (dict): Test results dictionary.
            show_passed (bool): Whether to include passed tests in the summary.
        """
        for key, value in dictionary.items():
            if not show_passed:
                if value['status'] == True:
                    continue
            Weblog(self.taskname, self.localdict).generate_summary_box_intro(dictionary, key, show_passed)
            Weblog(self.taskname, self.localdict).write_inline_list( value['taskcall'] )
            Weblog(self.taskname, self.localdict).add_miscellaneous_info(value)
            with open("test_{}_weblog.html".format(self.taskname.lower()), 'a+') as self.html:
                self.html.write('<p><b>Re-Run:</b> {}</p>'.format(value['rerun'])+ '\n')
                self.html.write('</div>' + '\n')
                self.html.write('</div>' + '\n')

    def generate_summary_box_intro(self, dictionary, key, show_passed):
        """
        Write an introductory summary for a specific test or group in the weblog HTML.

        Args:
            dictionary (dict): Test results dictionary.
            key: Key for the test or group.
            show_passed (bool): Whether to include passed tests in the summary.
        """
        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "a+"
        ) as self.html:

            self.html.write(
                '<button class="collapsible">{}</button>'.format(key) + "\n"
            )
            self.html.write('<div class="content">' + "\n")
            self.html.write('<div class="boxed">' + "\n")
            self.html.write("<h3>{}</h3>".format(key) + "\n")
            self.html.write(
                "<i><sub>{}</sub></i>".format(dictionary[key]["description"]) + "\n"
            )
            self.html.write(
                "<p><b>Elapsed Time:</b> {} Seconds</p>".format(
                    dictionary[key]["runtime"]
                )
                + "\n"
            )
            self.html.write(
                "<p><b>Status:</b> {}</p>".format(
                    "PASS" if dictionary[key]["status"] == True else "FAIL"
                )
                + "\n"
            )
            self.html.write("<p><b>Task Executions:</b></p>" + "\n")

    def write_inline_list(self, array):
        """
        Write an inline HTML representation of a list for the weblog.

        Args:
            array (list): List to display inline.
        """
        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "a+"
        ) as self.html:
            self.html.write("<ul>" + "\n")
            for item in array:
                if isinstance(item, str):
                    item = re.sub(
                        r",(?=(?:[^'\"]*[\"'][^\"]*[\"'])*[^\"']*$)", ", ", item
                    )
                    self.html.write(
                        '<li class="wrap">{}</li>'.format(item.replace("\\,", "\n"))
                        + "\n"
                    )
                else:
                    self.html.write('<li class="wrap">{}</li>'.format(item) + "\n")
                if str(item).endswith(".png"):
                    self.html.write(
                        '<script src="https://ajax.googleapis.com/ajax/libs/jquery/2.1.1/jquery.min.js"></script>'
                        + "\n"
                    )
                    self.html.write(
                        '<img  class="myImg" src="{}" alt="{}" height="300" width="300">'.format(
                            item, item
                        )
                        + "\n"
                    )
                    self.html.write('<div id="myModal" class="modal">' + "\n")
                    self.html.write(
                        "  <span class=\"close\" onclick=\"document.getElementById('myModal').style.display='none'\">&times;</span>"
                        + "\n"
                    )
                    self.html.write('  <img class="modal-content" id="img01">' + "\n")
                    self.html.write('  <div id="caption"></div>' + "\n")
                    self.html.write("</div>" + "\n")
                    self.html.write("</img>" + "\n")
            self.html.write("</ul>" + "\n")

    def write_inline_dict(self, dictionary):
        """
        Write an inline HTML representation of a dictionary for the weblog.

        Args:
            dictionary (dict): Dictionary to display inline.
        """
        with open(
            "test_{}_weblog.html".format(self.taskname.lower()), "a+"
        ) as self.html:
            self.html.write("<ul>" + "\n")
            for key, value in sorted(dictionary.items()):
                self.html.write("<p><b>{}</b>: {}</p>".format(key, value) + "\n")
            self.html.write("</ul>" + "\n")

    def add_miscellaneous_info(self, subdictionary):
        """
        Add miscellaneous information from a subdictionary to the weblog HTML.

        Args:
            subdictionary (dict): Dictionary of miscellaneous info.
        """

        default_keys = ["description", "status", "runtime", "taskcall", "rerun"]
        for key, value in subdictionary.items():
            if key in default_keys:
                continue
            if isinstance(subdictionary[key], list):
                with open(
                    "test_{}_weblog.html".format(self.taskname.lower()), "a+"
                ) as self.html:
                    self.html.write("<p><b>{}:</b></p>".format(key) + "\n")
                Weblog(self.taskname, self.localdict).write_inline_list(
                    subdictionary[key]
                )
            elif isinstance(subdictionary[key], dict):
                with open(
                    "test_{}_weblog.html".format(self.taskname.lower()), "a+"
                ) as self.html:
                    self.html.write("<p><b>{}:</b></p>".format(key) + "\n")
                Weblog(self.taskname, self.localdict).write_inline_dict(
                    subdictionary[key]
                )
            else:
                with open(
                    "test_{}_weblog.html".format(self.taskname.lower()), "a+"
                ) as self.html:
                    self.html.write(
                        '<span style="white-space: pre-line"><p><b>{}:</b> {}</p></span>'.format(
                            key, subdictionary[key]
                        )
                        + "\n"
                    )

    def generate_weblog(self,show_passed):
        """
        Generate a weblog report.
        This method orchestrates the creation of a complete weblog document by sequentially
        generating various components including headers, status tables, summary information,
        and pytest XML output.
        Args:
            show_passed (bool): Flag to determine whether to include passed tests in the
                               generated weblog output.
        Returns:
            None
        """
        #print("Generating Weblog: {}".format(self.taskname))
        Weblog(self.taskname, self.localdict).generate_header("Test {}".format(self.taskname))
        Weblog(self.taskname, self.localdict).generate_status_table_style(self.localdict)
        Weblog(self.taskname, self.localdict).generate_status_table(self.localdict, show_passed)
        Weblog(self.taskname, self.localdict).generate_summary_box(self.localdict, show_passed)
        Weblog(self.taskname, self.localdict).generate_tail(self.localdict)
        Weblog(self.taskname, self.localdict).generate_pytest_xml("Test {}".format(self.taskname), self.localdict)