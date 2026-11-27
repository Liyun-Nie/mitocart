#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Graph Model for MitoCart v4.8.1

Central data structure representing a GFA assembly graph. Built during L1
(topology overview) and progressively enriched through L3 (node-path
assessment) with quality grades and blame attribution results.

The GraphModel bridges L1 topology analysis and L3 quality grading:
- L1 fills: nodes, edges, topology stats, node types
- L3 fills: node_d1, node_d2, node_grade, edge_quality

Graph visualization uses Bandage CLI via --bandage-image flag (v4.8.1).

Version: 1.1
Created: 2026-05-18
Updated: 2026-05-21
"""

import logging
import os
import re as _re
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple



@dataclass
class NodeInfo:
    length: int = 0
    depth: float = 0.0
    node_type: str = ''  # isolated, dangling, simple, hub, self_loop, self_loop_simple
    sequence: str = ''


@dataclass
class EdgeInfo:
    overlap: str = '0M'
    rc_count: int = 0


class GraphModel:
    """GFA graph model that flows through L1 -> L3 -> report."""

    def __init__(self):
        self.nodes: Dict[str, NodeInfo] = {}
        self.edges: Dict[Tuple[str, str, str, str], EdgeInfo] = {}
        # L1 topology
        self.topology: Dict = {}
        # L3 quality (populated by blame attribution)
        self.node_d1: Dict[str, str] = {}
        self.node_d2: Dict[str, str] = {}
        self.node_grade: Dict[str, str] = {}
        self.edge_quality: Dict[Tuple[str, str, str, str], str] = {}

    @classmethod
    def from_gfa(cls, gfa_path: str,
                 node_info: Optional[Dict] = None,
                 gfa_sequences: Optional[Dict[str, str]] = None) -> 'GraphModel':
        """Build a GraphModel from a GFA file.

        Args:
            gfa_path: Path to GFA file.
            node_info: Output of classify_nodes() - provides node types.
            gfa_sequences: Pre-parsed sequences dict (avoids re-reading).
        """
        model = cls()
        sequences = gfa_sequences or {}
        links = []

        if not sequences:
            if not os.path.exists(gfa_path):
                return model
            with open(gfa_path, 'r') as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if not parts:
                        continue
                    if parts[0] == 'S' and len(parts) >= 3:
                        sequences[parts[1]] = parts[2]

        with open(gfa_path, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if not parts:
                    continue
                if parts[0] == 'L' and len(parts) >= 6:
                    links.append(parts)

        for node_id, seq in sequences.items():
            depth = 0.0
            ntype = ''
            if node_info and node_id in node_info:
                ntype = node_info[node_id].get('type', '')
            model.nodes[node_id] = NodeInfo(
                length=len(seq),
                depth=depth,
                node_type=ntype,
                sequence=seq,
            )

        for parts in links:
            fn, fo, tn, to_ = parts[1], parts[2], parts[3], parts[4]
            overlap = parts[5] if len(parts) > 5 else '0M'
            rc = 0
            for tag in parts[6:]:
                if tag.startswith('RC:i:'):
                    try:
                        rc = int(tag[5:])
                    except ValueError:
                        pass
            key = (fn, fo, tn, to_)
            model.edges[key] = EdgeInfo(overlap=overlap, rc_count=rc)

        return model

    @staticmethod
    def _extract_node_name(ctx: str) -> str:
        """Extract bare node ID from context strings like 'edge_4+@3000bp' or 'edge_4+(3000bp)'."""
        if not ctx or ctx == '(none)':
            return ''
        m = _re.match(r'^([A-Za-z0-9_]+)', ctx)
        return m.group(1) if m else ctx.strip()

    def attribute_blame(self, node_rows: List[dict]):
        """Phase 2+3: Node-level blame attribution and 2D quadrant grading.

        Reads per-unit assessment results, decomposes D2 by region,
        attributes quality evidence to graph nodes, and computes
        per-node 2D quadrant grades.
        """
        node_d1_evidence: Dict[str, List[str]] = {}
        node_d2_evidence: Dict[str, List[str]] = {}

        # fix6.10 T-H-A: collect per-node graph_topology from node bait rows so
        # isolated/dangling structural WARN can be re-injected after the 2D
        # quadrant grade (T-B moved topology out of verdict_support; this
        # consumer must read the dedicated column).
        node_topology: Dict[str, str] = {}

        # fix6.4 Phase2 I1: L3 grade evidence from node bait only (D3 node-only)
        for row in node_rows:
            bait_mode = row.get('bait_mode', '')
            if bait_mode != 'node':
                continue
            node_id = row.get('node_id', '')
            verdict_support = row.get('verdict_support', '')
            verdict_continuity = row.get('verdict_continuity', '')

            if node_id not in node_d1_evidence:
                node_d1_evidence[node_id] = []
            node_d1_evidence[node_id].append(verdict_support)

            if node_id not in node_d2_evidence:
                node_d2_evidence[node_id] = []
            node_d2_evidence[node_id].append(verdict_continuity)

            gt = row.get('graph_topology', '')
            if gt and node_id not in node_topology:
                node_topology[node_id] = gt

        # Summarize per-node D1
        for node_id in self.nodes:
            evidences = node_d1_evidence.get(node_id, [])
            if not evidences:
                self.node_d1[node_id] = 'PASS'
            elif any('WARN' in e or 'NO_SUPPORT' in e or 'NO_ALIGNMENT' in e
                     for e in evidences):
                self.node_d1[node_id] = 'WARN'
            elif all('PASS' in e for e in evidences):
                self.node_d1[node_id] = 'PASS'
            else:
                self.node_d1[node_id] = 'WARN'

        # Summarize per-node D2
        for node_id in self.nodes:
            evidences = node_d2_evidence.get(node_id, [])
            if not evidences:
                self.node_d2[node_id] = 'PASS'
            elif any('WARN' in e for e in evidences):
                self.node_d2[node_id] = 'WARN'
            elif all('PASS' in e or 'SKIP' in e for e in evidences):
                self.node_d2[node_id] = 'PASS'
            else:
                self.node_d2[node_id] = 'PASS'

        # 2D Quadrant grading — FAIL requires explicit FAIL-level verdict,
        # dual-WARN stays WARN (v4.9.1: Issue 7 fix)
        for node_id in self.nodes:
            d1 = self.node_d1.get(node_id, 'PASS')
            d2 = self.node_d2.get(node_id, 'PASS')
            if d1 == 'FAIL' or d2 == 'FAIL':
                self.node_grade[node_id] = 'FAIL'
            elif d1 == 'WARN' or d2 == 'WARN':
                self.node_grade[node_id] = 'WARN'
            else:
                self.node_grade[node_id] = 'PASS'

        # fix6.10 T-H-A: structural topology axis — isolated/dangling nodes
        # must be at least WARN regardless of their D1/D2 support facts. This
        # restores the pre-T-B behaviour where WARN_ISOLATED in verdict_support
        # made node_d1=WARN. off_main is NOT elevated here (its grading lives
        # in L5/L4 logic). Semantically equivalent to scoring.py:142-146.
        for node_id in self.nodes:
            gt = node_topology.get(node_id, '')
            if gt in ('isolated', 'dangling') and self.node_grade[node_id] == 'PASS':
                self.node_grade[node_id] = 'WARN'

        # Set edge quality for edges not already blamed
        for key in self.edges:
            if key not in self.edge_quality:
                self.edge_quality[key] = 'PASS'


# render_graph_topology() and render_graph_colored() removed in v4.8.1
# Graph visualization now uses Bandage CLI via --bandage-image flag
