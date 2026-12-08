#!/usr/bin/env python3
"""Regression check for the legacy SQuIRE count<5 filtering path."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class LegacyCountFilterTest(unittest.TestCase):
    def test_active_pipeline_does_not_use_legacy_count_filter(self):
        active_files = []
        for directory in (ROOT / "workflow", ROOT / "config"):
            active_files.extend(
                path for path in directory.rglob("*")
                if path.is_file()
                and path.suffix in {".py", ".smk", ".sh", ".yaml", ".yml", ".R", ".md"}
            )

        self.assertTrue(active_files, "no active pipeline files found")
        for path in active_files:
            text = path.read_text(errors="replace")
            self.assertNotIn("07_build_squire_table.R", text, str(path))
            self.assertNotIn("supplement_subfamily_locus/scripts", text, str(path))
            self.assertIsNone(
                re.search(r"\bcount\s*<\s*5\b", text),
                f"legacy count<5 filter found in {path}",
            )


if __name__ == "__main__":
    unittest.main()
