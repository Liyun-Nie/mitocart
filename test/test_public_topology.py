#!/usr/bin/env python3
"""Public topology tests for isolated linear components (no sequencing reads)."""
from __future__ import annotations

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_UTILS = os.path.join(_HERE, "..", "utils")
sys.path.insert(0, os.path.abspath(_UTILS))

import common  # noqa: E402


def _link(a, b, ao="+", bo="+"):
    return (a, ao, b, bo, "0M")


def test_isolated_linear_single_node_excluded():
    seqs = {"lin": "A" * 1000, "circ": "C" * 300}
    links = [_link("circ", "circ")]
    info = common.classify_components(seqs, links)
    assert info["main_component"] == {"circ"}, info
    assert info["has_analyzable"] is True
    assert "lin" in info["orphan_nodes"], info
    assert any(n == "lin" for n, _bp in info["skipped_linear"]), info
    orphans = common.identify_orphan_nodes(seqs, links)
    assert "lin" in orphans and "circ" not in orphans


def test_single_node_selfloop_is_circular():
    seqs = {"c": "C" * 500}
    links = [_link("c", "c")]
    info = common.classify_components(seqs, links)
    assert info["has_analyzable"] is True
    assert info["main_component"] == {"c"}
    assert not info["orphan_nodes"]


def test_multinode_circle_retained():
    seqs = {"a": "A" * 600, "b": "B" * 600}
    links = [_link("a", "b"), _link("b", "a")]
    info = common.classify_components(seqs, links)
    assert info["has_analyzable"] is True
    assert info["main_component"] == {"a", "b"}
    assert not info["orphan_nodes"]


def test_all_linear_genome_no_analyzable():
    seqs = {"e1": "A" * 3000, "e2": "C" * 200, "e3": "G" * 50}
    links = []
    info = common.classify_components(seqs, links)
    assert info["main_component"] is None, info
    assert info["has_analyzable"] is False
    assert info["orphan_nodes"] == {"e1", "e2", "e3"}, info


def _run_all():
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    failed = 0
    for fn in fns:
        try:
            fn()
            print("  PASS %s" % fn.__name__)
        except AssertionError as e:
            failed += 1
            print("  FAIL %s: %s" % (fn.__name__, e))
    print("\n%s/%s passed" % (len(fns) - failed, len(fns)))
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(_run_all())
