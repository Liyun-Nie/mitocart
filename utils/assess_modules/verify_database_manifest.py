#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Explicit slow verifier/regenerator for the committed builtin database manifest.

Not imported by assess_graph or ordinary tests. Future database changes must
regenerate the manifest with ``--write`` and re-run this verifier.
"""
from __future__ import annotations

import argparse
import json
import sys
from typing import List, Optional

from .l5_threelayer import (
    builtin_database_root,
    verify_database_manifest,
    write_database_manifest,
)


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--write",
        action="store_true",
        help="regenerate the committed manifest from the live database tree",
    )
    ap.add_argument(
        "--database-root",
        default=None,
        help="override builtin mitoCart/database path",
    )
    args = ap.parse_args(argv)
    root = args.database_root or builtin_database_root()
    if args.write:
        summary = write_database_manifest(root)
        print(json.dumps(summary, indent=2, ensure_ascii=False))
        return 0
    summary = verify_database_manifest(root)
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0 if summary.get("ok") else 1


if __name__ == "__main__":
    sys.exit(main())
