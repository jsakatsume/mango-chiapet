import subprocess
import sysconfig
import unittest
from importlib.machinery import ExtensionFileLoader
from pathlib import Path

from mango_chiapet import _core


class InstalledPackageTests(unittest.TestCase):
    def test_native_module(self):
        self.assertIsInstance(_core.__loader__, ExtensionFileLoader)

    def test_cli_help(self):
        cli = Path(sysconfig.get_path("scripts")) / "mango-chiapet"
        help_text = subprocess.check_output([cli, "--help"], text=True)
        self.assertIn("mango-chiapet", help_text)
