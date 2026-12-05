import subprocess
import sysconfig
import unittest
from importlib.machinery import ExtensionFileLoader
from pathlib import Path

from mango_chiapet import _core


class InstalledPackageTests(unittest.TestCase):
    def test_native_module(self):
        self.assertIsInstance(_core.__loader__, ExtensionFileLoader)

    def test_legacy_native_function_names(self):
        self.assertIs(_core.parse_fastq, _core.classify_and_trim_fastq)
        self.assertIs(_core.build_bedpe, _core.build_and_deduplicate_bedpe)

    def test_legacy_build_tagalign_import(self):
        from mango_chiapet import peaks, stage4

        self.assertIs(stage4.build_tagalign, peaks.build_tagalign)

    def test_cli_help(self):
        cli = Path(sysconfig.get_path("scripts")) / "mango-chiapet"
        help_text = subprocess.check_output([cli, "--help"], text=True)
        self.assertIn("mango-chiapet", help_text)
