"""Helper module to manage a virtual framebuffer (Xvfb) for graphical applications in a headless environment.

This module provides the XvfbHelper class, which can start and stop an Xvfb server instance,
set the DISPLAY environment variable accordingly, and manage related authentication cookies.

Usage:
    helper = XvfbHelper()
    helper.start_virtual_frame_buffer()
    # Run graphical applications here
    helper.signal_stop_virtual_frame_buffer()
"""

import subprocess  # To deploy virtual frame buffer
import tempfile
import uuid
import os
import traceback

class XvfbHelper:
    """
    Helper class to manage Xvfb virtual framebuffer lifecycle.

    This class facilitates starting an Xvfb server on a dynamically chosen display port,
    setting up X authentication cookies, and cleaning up resources on shutdown.
    """

    def start_virtual_frame_buffer(self):
        """
        Starts the Xvfb virtual framebuffer and sets the DISPLAY environment variable.

        This method generates a unique display port, creates an X authority cookie,
        runs Xvfb with appropriate authentication, and redirects output to a logfile.

        Parameters:
            None

        Returns:
            None

        Notes:
            - The logfile 'casatest_xvfb.log' is opened in append mode to capture Xvfb logs.
            - Temporary files and directories are used for X authority management and cleaned up after use.
            - If any exception occurs during startup, it is logged and the Xvfb process is not started.
        """
        # Open a logfile descriptor to capture Xvfb and xauth output for debugging
        self.__logfile_descriptor = open("casatest_xvfb.log", 'a')

        def gen_displayport():
            """
            Produces a unique display port string in the format ':<port>'.

            The port is initially set to the process ID and incremented until
            an unused X lock file is found, ensuring no conflicts with existing X servers.

            Returns:
                str: Display port string (e.g., ':345')
            """
            displayport = os.getpid()
            # Increment port number until no lock file exists for that display
            while os.path.exists('/tmp/.X%d-lock' % displayport):
                displayport += 1

            return ":%d" % displayport

        def gen_xauth_cookie():
            """
            Generates an X authentication cookie suitable for use with 'xauth add'.

            Attempts to use the 'mcookie' command; if unavailable, generates a UUID-based cookie.

            Returns:
                str: Hexadecimal authentication cookie string
            """
            try:
                # Attempt to generate a random cookie using the mcookie utility
                cookie = subprocess.check_output(['mcookie'],
                                                 universal_newlines=True).strip()
            except Exception:
                # Fallback to a UUID-based cookie if mcookie is not available
                cookie = str(uuid.uuid4()).replace('-', '')

            return cookie

        def run_xauth_xvfb(xauth_dir, xauthfile, port, cookie):
            """
            Runs xauth to add the authentication cookie and starts the Xvfb server.

            Parameters:
                xauth_dir (str): Directory path for temporary X authority files
                xauthfile (tempfile.NamedTemporaryFile): Temporary file object for X authority
                port (str): Display port string (e.g., ':345')
                cookie (str): Authentication cookie string

            Returns:
                None

            Notes:
                - Calls 'xauth add' to add the cookie to the authority file.
                - Starts Xvfb with specified screen size and authentication file.
                - Attempts to remove the cookie and clean up temporary files after starting Xvfb.
                - All subprocess output is logged to the logfile descriptor.
            """
            # Add the authentication cookie to the xauth file
            subprocess.call(['xauth', '-f', xauthfile.name, 'add', port, '.', cookie],
                            stdout=self.__logfile_descriptor,
                            stderr=self.__logfile_descriptor)

            # Prepare the Xvfb command with screen size and auth file
            xvfb_cmd = ['Xvfb', port, '-screen', '0', '2048x2048x24+32', '-auth', xauthfile.name]
            print(" ".join(xvfb_cmd))

            # Start the Xvfb process, redirecting stdout and stderr to logfile
            self.__virtual_frame_buffer_process = subprocess.Popen(
                xvfb_cmd,
                stdout=self.__logfile_descriptor, stderr=self.__logfile_descriptor,
                shell=False)

            try:
                # Remove the cookie from the xauth file after Xvfb has started
                subprocess.call(['xauth', '-f', xauthfile.name, 'remove', port],
                                stdout=self.__logfile_descriptor,
                                stderr=self.__logfile_descriptor)
                # Close the temporary xauth file
                xauthfile.close()
                # Remove the temporary xauth directory if it exists
                if os.path.isdir(xauth_dir):
                    os.rmdir(xauth_dir)
            except OSError as exc:
                # Log any issues encountered during cleanup
                print("xauth file and its subdirectory could not be removed cleanly:"
                      " {}, with exception: {}".format(xauthfile.name, exc))

        print("Starting Xvfb")
        # Generate a unique display port string
        self.__virtual_frame_buffer_port = gen_displayport()

        # Create a temporary directory and file for X authority management
        xauth_dir = tempfile.mkdtemp(prefix='CASA_testrunner_xauth')
        xauthfile = tempfile.NamedTemporaryFile(dir=xauth_dir)

        # Generate the authentication cookie
        cookie = gen_xauth_cookie()

        try:
            # Run xauth add and start Xvfb with the generated port and cookie
            run_xauth_xvfb(xauth_dir, xauthfile, self.__virtual_frame_buffer_port, cookie)

            # Set the DISPLAY environment variable to point to the new Xvfb server
            os.environ['DISPLAY'] = self.__virtual_frame_buffer_port

            print("Deployed virtual frame buffer at port {} with PID {}".format(
                         self.__virtual_frame_buffer_port,  str(self.__virtual_frame_buffer_process.pid)))
        except Exception:
            # On failure, set process to None and log the traceback for debugging
            self.__virtual_frame_buffer_process = None
            formatted_traceback = traceback.format_exc()
            print("Exception deploying virtual frame buffer at {}: {}".format(
                    self.__virtual_frame_buffer_port, str(formatted_traceback)))

    def signal_stop_virtual_frame_buffer(self):
        """
        Stops the running Xvfb virtual framebuffer process and closes the logfile.

        Attempts to terminate the Xvfb process gracefully and logs the shutdown status.

        Parameters:
            None

        Returns:
            None

        Notes:
            - If the Xvfb process was not started, logs that no framebuffer is deployed.
            - Exceptions during termination are caught and logged.
            - The logfile descriptor is closed regardless of process status.
        """
        print ("Stopping framebuffer {}".format(self.__virtual_frame_buffer_process))
        # Close the logfile descriptor to flush and release the file handle
        self.__logfile_descriptor.close()

        if self.__virtual_frame_buffer_process is not None:
            try:
                # Attempt to terminate the Xvfb process gracefully
                self.__virtual_frame_buffer_process.terminate()
                print("Virtual frame buffer deployed at {} with pid {} successfully shutdown".format(
                       self.__virtual_frame_buffer_port, self.__virtual_frame_buffer_process.pid))
            except:
                # Log any exceptions raised during termination
                formatted_traceback = traceback.format_exc()
                print("Exception shutting down virtual frame buffer deployed at {} with pid {}: {}".format(
                        self.__virtual_frame_buffer_port,
                        str(self.__virtual_frame_buffer_process.pid),
                        str(formatted_traceback)))
        else:
            # Inform that no Xvfb process was deployed
            print("Virtual frame buffer (port {}) not deployed".format(self.__virtual_frame_buffer_port))

    def signal_stop_service_request(self):
        """
        Signals a request to stop the service.

        Sets an internal flag indicating that a stop has been requested.

        Parameters:
            None

        Returns:
            None

        Notes:
            - This method currently only sets a flag and does not perform any action.
            - Intended for use in service control or monitoring loops.
        """
        self.__stop_service_requested = True
