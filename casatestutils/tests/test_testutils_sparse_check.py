"""Test suite for sparse data downloading using the sparse_check module."""

import os, shutil
import unittest
from casatestutils import sparse_check

class test_data_download(unittest.TestCase):
    """Test suite verifying correct dataset retrieval by name."""

    @classmethod
    def tearDownClass(cls):
        for dataset in ["ngc5921.ms", "pm_ngc5921.ms","gaincaltest2.ms","gaincaltest2.ms.G0","gaincaltest2.ms.T0"]:
            if os.path.exists(dataset):
                shutil.rmtree(dataset)

    def test_single_download_similar_name(self):
        """Verify that downloading 'ngc5921.ms' retrieves only that dataset.
        
        After download, 'ngc5921.ms' should exist, while similarly named datasets like 'pm_ngc5921.ms' should not.
        """
        sparse_check.download_data(["ngc5921.ms"])
        self.assertTrue(os.path.exists("ngc5921.ms"))
        self.assertFalse(os.path.exists("pm_ngc5921.ms"))

    def test_single_download_data_ms_no_table(self):
        """Verify that downloading 'gaincaltest2.ms' retrieves the dataset without extra tables.
        
        After download, 'gaincaltest2.ms' should exist, but associated tables 'gaincaltest2.ms.G0' and 'gaincaltest2.ms.T0' should not.
        """
        sparse_check.download_data(["gaincaltest2.ms"])
        self.assertTrue(os.path.exists("gaincaltest2.ms"))
        self.assertFalse(os.path.exists("gaincaltest2.ms.G0"))
        self.assertFalse(os.path.exists("gaincaltest2.ms.T0"))

if __name__ == '__main__':
    unittest.main()
