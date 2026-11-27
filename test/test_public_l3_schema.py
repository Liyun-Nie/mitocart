#!/usr/bin/env python3
"""Public subset of L3 schema field-contract tests (no sequencing reads)."""
from __future__ import annotations

import os
import sys
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, ROOT)

from utils.assess_modules.l3_schema import (  # noqa: E402
    NA_LINK_BAIT,
    canonical,
    bse_display,
    is_non_bse_eligible_row,
    worst_path_class,
)


class TestCanonical(unittest.TestCase):
    def test_primary_key(self):
        self.assertEqual(canonical({'n_bridge_u': 4}, 'n_bridge_u'), 4)

    def test_deprecated_alias(self):
        self.assertEqual(canonical({'bse_n_bridge_u': 7}, 'n_bridge_u'), 7)


class TestNaSentinel(unittest.TestCase):
    def test_link_bait_gets_na(self):
        row = {'unit_type': 'link_bait', 'bait_mode': 'composite'}
        self.assertTrue(is_non_bse_eligible_row(row))
        self.assertEqual(bse_display(row, 'n_bridge_u'), NA_LINK_BAIT)


class TestPathSummaryHelpers(unittest.TestCase):
    def test_worst_path_class(self):
        self.assertEqual(
            worst_path_class(['ROUTING_OK', 'MINORITY_REPEAT_PATH', 'JUNCTION_GAP']),
            'JUNCTION_GAP',
        )


if __name__ == '__main__':
    unittest.main()
