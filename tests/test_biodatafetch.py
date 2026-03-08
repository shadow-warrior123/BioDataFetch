import unittest
from unittest.mock import patch, MagicMock
from pathlib import Path
import pandas as pd
import tempfile
import os

from biodatafetch.core.utils import parse_compound_list
from biodatafetch.core.downloader import BioDatasetDownloader
from biodatafetch.sources.geo import search_geo, download_series_matrix
from biodatafetch.sources.tggates import process_tggates_compound
from biodatafetch.core.fuzzy import get_base_compound, build_aliased_query

class TestBioDataFetch(unittest.TestCase):
    def setUp(self):
        """Create a temporary directory for file I/O operations"""
        self.test_dir = tempfile.TemporaryDirectory()
        self.output_dir = Path(self.test_dir.name)
        
    def tearDown(self):
        self.test_dir.cleanup()

    def test_parse_compound_list_csv(self):
        """Test parsing and deduplicating an input list of compounds from CSV"""
        csv_path = self.output_dir / "test_compounds.csv"
        df = pd.DataFrame({"compound_name": ["Acetaminophen", "Troglitazone", "Acetaminophen", ""]})
        df.to_csv(csv_path, index=False)
        
        compounds = parse_compound_list(str(csv_path), "compound_name")
        self.assertEqual(len(compounds), 2)
        self.assertIn("Acetaminophen", compounds)
        self.assertIn("Troglitazone", compounds)
        
    def test_fuzzy_chemistry_nlp(self):
        """Test the salt-stripper and IUPAC numbering NLP extractor"""
        self.assertEqual(get_base_compound("Diclofenac sodium"), "Diclofenac")
        self.assertEqual(get_base_compound("Verapamil hydrochloride"), "Verapamil")
        self.assertEqual(get_base_compound("1,4-Butanediol"), "Butanediol")
        self.assertEqual(get_base_compound("(1R)-Camphor"), "Camphor")
        self.assertEqual(get_base_compound("dl-alpha-Tocopherol acetate"), "dl-alpha-Tocopherol")
        
        # Ensure aliased queries format properly for Entrez
        alias = build_aliased_query("Diclofenac sodium")
        self.assertEqual(alias, '("Diclofenac sodium"[All Fields] OR "Diclofenac"[All Fields])')

    @patch('biodatafetch.sources.geo.Entrez')
    def test_search_geo(self, mock_entrez):
        """Test the Entrez search logic using mocked API responses so we don't hit the network"""
        mock_handle = MagicMock()
        mock_entrez.esearch.return_value = mock_handle
        
        # We simulate the 2-step process of esearch followed by esummary
        mock_entrez.read.side_effect = [
            {"IdList": ["123", "456"]}, # esearch response simulated
            [{"Accession": "GSE123"}, {"title": "Dataset GSE456"}] # esummary response simulated
        ]
        
        # Don't wait on the sleeps during the test
        with patch('biodatafetch.sources.geo.time.sleep', return_value=None):
            results = search_geo("TestDrug", "test@example.com", "Homo sapiens", ["liver", "hepatocyte"])
            
        self.assertEqual(len(results), 2)
        self.assertIn("GSE123", results)
        self.assertIn("GSE456", results)
        
    @patch('biodatafetch.sources.tggates.ftplib.FTP')
    def test_process_tggates_compound(self, mock_ftp_class):
        """Test the TG-GATEs FTP crawler logic by mocking the directory structure"""
        mock_ftp = MagicMock()
        mock_ftp_class.return_value = mock_ftp
        
        # Simulate FTP directory navigation for "drug_a"
        mock_ftp.nlst.side_effect = [
            ["drug_a", "drug_b"], # At root, list of compound folders
            ["drug_a_data.zip", "other_file.txt"] # Inside "drug_a" folder, list of payloads
        ]
        
        # We mock open and write to avoid creating fake zip files
        with patch('builtins.open', MagicMock()):
            compound, success, msg = process_tggates_compound("Drug_a", self.output_dir, "Rat", ["kidney"])
            
        self.assertTrue(success)
        self.assertEqual(msg, "Success")
        self.assertEqual(compound, "Drug_a")
        mock_ftp.retrbinary.assert_called_once()
        
    @patch('biodatafetch.core.downloader.download_geo')
    @patch('biodatafetch.core.downloader.download_tggates')
    @patch('biodatafetch.core.downloader.download_dilimap')
    def test_downloader_orchestrator(self, mock_dilimap, mock_tg, mock_geo):
        """Test the main package interface routing commands to the submodules"""
        csv_path = self.output_dir / "test.csv"
        df = pd.DataFrame({"compound_name": ["DrugA"]})
        df.to_csv(csv_path, index=False)
        
        downloader = BioDatasetDownloader("test@pfizer.com", str(self.output_dir))
        downloader.fetch_from_all_sources(str(csv_path), "compound_name", ["GEO", "TG-GATES", "DILIMAP"])
        
        mock_geo.assert_called_once()
        mock_tg.assert_called_once()
        mock_dilimap.assert_called_once()
        
        # Verify it passed down the parsed compound list and directories correctly
        called_compounds = mock_geo.call_args[0][0]
        self.assertEqual(called_compounds, ["DrugA"])

if __name__ == '__main__':
    unittest.main(verbosity=2)
