#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MitoCart Assessment Module - Main Entry Point (v4.0)

Delegates to specialized submodules in assess_modules/:
    - assess_graph:   One-click graph assessment (topology + segment + link
                       + gene + overall grading + FastQC-style report)
    - assess_gene:    Gene completeness assessment (tblastn)
    - prune:          Graph pruning based on path support evidence
    - linearize:      Graph linearization via auto-doubling of repeat hubs
    - visualize:      Depth plot visualization for individual nodes

v4.0 change log:
    - Removed `run_assess_path` (the legacy `assess path` CLI is gone).
    - Link-level validation is now an internal helper of assess_graph.

Date: 2026-04-22
"""

from .common import validate_file_exists  # noqa: F401  (kept for callers)

from .assess_modules import (
    run_assess_gene_completeness,
    run_assess_graph as _run_assess_graph_impl,
)
from .assess_modules.prune import run_prune_graph
from .assess_modules.linearize import run_linearize_graph
from .assess_modules.visualize import run_visualize_depthplot


def run_assess_gene(args):
    """Entry point for gene completeness assessment (tblastn)."""
    return run_assess_gene_completeness(args)


def run_assess_graph(args):
    """Entry point for the unified one-click graph assessment."""
    return _run_assess_graph_impl(args)


def run_prune(args):
    """Entry point for graph pruning based on path support evidence."""
    return run_prune_graph(args)


def run_linearize(args):
    """Entry point for graph linearization (auto-doubling hub nodes)."""
    return run_linearize_graph(args)


def run_visualize(args):
    """Entry point for depth plot visualization."""
    return run_visualize_depthplot(args)


__all__ = [
    'run_assess_gene',
    'run_assess_graph',
    'run_prune',
    'run_linearize',
    'run_visualize',
]

__version__ = "4.0.0"
__author__ = "MitoCart Development Team"
