"""
Pytest script for testing Jupyter notebooks.

This script extracts and executes code cells from a Jupyter notebook
and provides various testing capabilities.

Installation requirements:
    pip install pytest nbformat nbconvert ipython requests ipykernel
"""

import os
import shutil
from glob import glob
import unittest
from pathlib import Path
import pytest
import nbformat
from nbconvert.preprocessors import ExecutePreprocessor
from casatestutils.notebooktools import (
    download_notebook,
    clean_notebook,
    download_casaguide_data,
)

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
        # download_and_extract_tar_gz("https://bulk.cv.nrao.edu/almadata/public/casaguides/FirstLook_TWHya_Band7_6.6.1/twhya_calibrated.ms.tar", filename="twhya_calibrated.ms.tar", extract=True)
        # download_and_extract_tar_gz("https://bulk.cv.nrao.edu/almadata/public/ALMA_firstlooks/twhya_uncalibrated.ms.tar", filename="twhya_uncalibrated.ms.tar", extract=True)
        # download_and_extract_tar_gz("https://bulk.cv.nrao.edu/almadata/public/ALMA_firstlooks/twhya_calibrated_unflagged.ms.tar", filename="twhya_calibrated_unflagged.ms.tar", extract=True)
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

    @pytest.mark.skip
    def test_notebook_has_required_cells(self):
        """Test that notebook contains expected code cells."""
        notebook_path = "example_notebook.ipynb"  # Change to your notebook path
        nb = read_notebook(notebook_path)

        code_cells = [cell for cell in nb.cells if cell.cell_type == "code"]

        assert len(code_cells) > 0, "Notebook should contain at least one code cell"

    @pytest.mark.skip
    def test_notebook_imports(self):
        """Test that notebook contains required imports."""
        notebook_path = "example_notebook.ipynb"  # Change to your notebook path
        nb = read_notebook(notebook_path)

        required_imports = ["pandas", "numpy"]  # Modify as needed

        all_code = " ".join(
            [cell.source for cell in nb.cells if cell.cell_type == "code"]
        )

        for imp in required_imports:
            assert (
                f"import {imp}" in all_code or f"from {imp}" in all_code
            ), f"Notebook should import {imp}"

    @pytest.mark.skip
    def test_notebook_cell_outputs(self):
        """Test specific cell outputs from the notebook."""
        notebook_path = "example_notebook.ipynb"  # Change to your notebook path
        nb = execute_notebook(notebook_path)

        # Example: Check that at least one cell produced output
        cells_with_output = [
            cell
            for cell in nb.cells
            if cell.cell_type == "code" and cell.get("outputs", [])
        ]

        assert len(cells_with_output) > 0, "At least one cell should produce output"

    @pytest.mark.skip
    def test_notebook_no_errors_in_output(self):
        """Test that no cells produced error outputs."""
        notebook_path = "example_notebook.ipynb"  # Change to your notebook path
        nb = execute_notebook(notebook_path)

        for i, cell in enumerate(nb.cells):
            if cell.cell_type == "code":
                outputs = cell.get("outputs", [])
                for output in outputs:
                    assert (
                        output.get("output_type") != "error"
                    ), f"Cell {i} produced an error: {output.get('evalue', 'Unknown error')}"

    @pytest.mark.skip
    def test_notebook_variables_exist(self):
        """Test that specific variables are defined in the notebook."""
        notebook_path = "example_notebook.ipynb"  # Change to your notebook path
        nb = execute_notebook(notebook_path)

        # This is a basic check - for more sophisticated variable checking,
        # you'd need to parse the execution namespace
        required_variables = ["df", "result"]  # Modify as needed

        all_code = " ".join(
            [cell.source for cell in nb.cells if cell.cell_type == "code"]
        )

        for var in required_variables:
            assert var in all_code, f"Variable '{var}' should be defined in notebook"


"""

@pytest.fixture
def executed_notebook():
    "Fixture that provides an executed notebook for multiple tests."
    notebook_path = "example_notebook.ipynb"  # Change to your notebook path
    return execute_notebook(notebook_path)


def test_with_fixture(executed_notebook):
    "Example test using the fixture."
    code_cells = [
        cell for cell in executed_notebook.cells 
        if cell.cell_type == 'code'
    ]
    assert len(code_cells) > 0

# Parametrized test example
@pytest.mark.parametrize("notebook_path", [
    "notebook1.ipynb",
    "notebook2.ipynb",
])
def test_multiple_notebooks(notebook_path):
    "Test multiple notebooks with the same test logic."
    if Path(notebook_path).exists():
        try:
            execute_notebook(notebook_path)
        except NotebookTestError as e:
            pytest.fail(f"Notebook {notebook_path} execution failed: {str(e)}")
    else:
        pytest.skip(f"Notebook {notebook_path} not found")
"""

if __name__ == "__main__":
    # Run tests with: python test_notebook.py
    # Or use: pytest test_notebook.py -v
    pytest.main([__file__, "-v"])
