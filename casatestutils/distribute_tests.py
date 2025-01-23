from dask.distributed import Client
import os, shutil
import subprocess
import time
import tarfile
from pathlib import Path
import sys
import argparse
import xml.etree.ElementTree as ET



def find_files(directory, extension):
    result = []
    for root, dirs, files in os.walk(directory):
        for file in files:
            if file.endswith(extension):
                result.append(os.path.join(root, file))
    return result

def run(parent_dir,python_executable_path,  testlist):
    client = Client()

    def update_xml(filename):
        
        xmlTree = ET.parse(filename)

        rootElement = xmlTree.getroot()
        for element in rootElement.iter():
            if element.tag == 'testcase':
                testname = element.attrib['name']
                testscript = element.attrib['classname'].split(".")[-2]
                testclass = element.attrib['classname'].split(".")[1]
                element.set("classname",testscript)
                element.set("name",'.'.join([testclass,testname]))
        xmlTree.write(filename,encoding='UTF-8',xml_declaration=True)

    def execute_test_script(x):
        testname = x.split("/")[-1].split(".")[0]
        path = os.path.join(parent_dir, testname)
        subprocess.run([python_executable_path, "-m", "pytest","-v", testname+".py", "--junitxml={}.xml".format(testname)], cwd=path)
        update_xml(os.path.join(path,"{}.xml".format(testname)))
        return

    futures = client.map(execute_test_script, testlist)
    results = client.gather(futures)
    client.close()
    return results

# Run your code in parallel
if __name__ == '__main__':
    cwd = os.getcwd()
    parent_dir = os.path.join(cwd, "work")
    os.mkdir(parent_dir)

    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument('-p','--pkg', help='Tarball', required=False)
    parser.add_argument('-t','--tests_dir', help='Tests directory', required=True)

    args, unknownArgs = parser.parse_known_args()

   
    testpath = args.tests_dir
    if args.pkg:
        tarfile_path = args.pkg
        with tarfile.open(tarfile_path, "r:xz") as tar:
            tar.extractall()

        python_executable_path = "{}/{}/bin/python3".format(cwd, Path(Path(tarfile_path).stem).stem)
    else:
        python_executable_path = sys.executable
    tests = find_files(testpath, ".py")
    for test in tests:
        testname = test.split("/")[-1].split(".")[0]
        path = os.path.join(parent_dir, testname)
        os.mkdir(path)
        shutil.copyfile(test, os.path.join(path,testname+".py"))
    t0 = time.time()
    run(parent_dir,python_executable_path,  tests)
    t1 = time.time()
    total = t1-t0

    print("Total Time: ", total)
    

