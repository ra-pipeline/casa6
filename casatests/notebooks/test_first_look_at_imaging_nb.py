"""
Pytest script for testing Jupyter notebooks.

This script extracts and executes code cells from a Jupyter notebook
and provides various testing capabilities.

Installation requirements:
    pip install pytest nbformat nbconvert ipython requests ipykernel
"""

import os
import shutil
import json
from glob import glob
import unittest
from pathlib import Path
import pytest
import nbformat
from nbconvert.preprocessors import ExecutePreprocessor
import casatestutils
from casatestutils.notebooktools import (
    download_notebook,
    clean_notebook,
    download_casaguide_data,
)
import casatestutils.notebooktools as nt

class NotebookTestError(Exception):
    """Custom exception for notebook testing errors."""
    pass

def read_notebook(notebook_path):
    """Read and parse a Jupyter notebook."""
    with open(notebook_path, "r", encoding="utf-8") as f:
        return nbformat.read(f, as_version=4)

def execute_notebook(notebook_path, timeout=600):
    """
    Execute a notebook and return the executed notebook object.

    Args:
        notebook_path: Path to the notebook file
        timeout: Maximum time in seconds to execute each cell (default: 600)

    Returns:
        Executed notebook object
    """
    nb = read_notebook(notebook_path)
    nb.cells = clean_notebook.filter_notebook_cells(nb)
    ep = ExecutePreprocessor(timeout=timeout, kernel_name="python3")
    try:
        ep.preprocess(nb, {"metadata": {"path": Path(notebook_path).parent}})
        return nb
    except Exception as e:
        raise NotebookTestError(f"Error executing notebook: {str(e)}")

# Example test functions
class TestNotebook(unittest.TestCase):
    """Test suite for Jupyter notebook."""

    @classmethod
    def setUp(self):
        # Download data files if needed
        download_casaguide_data.first_look_at_imaging(
            destination_folder=".", extract=True
        )
        self.notebook_path = "first_look_at_imaging.ipynb"
        # Download the notebook from GitHub
        download_notebook.download_notebook_github(
            repo_url="https://github.com/CasaGuides/sphinx_demo",
            path_in_repo=f"docs/{self.notebook_path}",
            dest=self.notebook_path,
            method="auto",
        )

    def tearDown(self):
        os.remove(self.notebook_path)

        # Remove tar files
        os.remove("twhya_calibrated.ms.tar")
        os.remove("twhya_uncalibrated.ms.tar")
        os.remove("twhya_calibrated_unflagged.ms.tar")

        # Remove extracted data directories
        shutil.rmtree("twhya_calibrated.ms", ignore_errors=True)
        shutil.rmtree("twhya_calibrated_unflagged.ms", ignore_errors=True)
        shutil.rmtree("twhya_uncalibrated.ms", ignore_errors=True)
        shutil.rmtree("twhya_smoothed.ms", ignore_errors=True)

        # Remove generated files
        for match in glob("amp_cal*"):
            shutil.rmtree(match)
        for match in glob("phase_cal*"):
            shutil.rmtree(match)
        for match in glob("twhya_cont*"):
            shutil.rmtree(match)

        os.remove("twhya_listobs.txt")

        os.system("rm -rf *.last")
        os.system("rm -rf *.flagversions")

    def test_notebook_executes_without_errors(self):
        """Test that the notebook executes without errors."""
        # notebook_path = "example_notebook.ipynb"  # Change to your notebook path

        try:
            execute_notebook(self.notebook_path)
        except NotebookTestError as e:
            pytest.fail(f"Notebook execution failed: {str(e)}")
        cfg_path = os.sep.join([
            casatestutils.__path__[0], "notebooktools", "casaguide_output.json"
        ])
        if not os.path.exists(cfg_path):
            self.skipTest(f"Missing table list: {cfg_path}")
        with open(cfg_path, 'r', encoding='utf-8') as f:
            data = json.load(f)
        table_names = data.get("test_first_look_at_imaging")['tables'] or []
        for table_name in table_names:
            with self.subTest(table=table_name):
                self.assertTrue(nt.openTable(table_name), f"Failed to open {table_name}")

if __name__ == "__main__":
    # Run tests with: python test_notebook.py
    # Or use: pytest test_notebook.py -v
    #pytest.main([__file__, "-v"])
    unittest.main()
