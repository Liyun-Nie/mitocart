#!/usr/bin/env python3
"""CLI smoke tests that do not require sequencing reads or BLAST."""
from __future__ import annotations

import os
import subprocess
import sys
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
CLI = os.path.join(ROOT, 'MitoCart.py')


def _run(args):
    return subprocess.run(
        [sys.executable, CLI] + args,
        cwd=ROOT,
        capture_output=True,
        text=True,
    )


class TestCliSmoke(unittest.TestCase):
    def test_version(self):
        proc = _run(['--version'])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn('0.9.0', proc.stdout + proc.stderr)

    def test_help(self):
        proc = _run(['--help'])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        combined = proc.stdout + proc.stderr
        self.assertIn('assess', combined)
        self.assertNotIn('reference database not found', combined)


if __name__ == '__main__':
    unittest.main()
