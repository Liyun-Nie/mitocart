#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Node-Path Assessment Module for MitoCart v4.5

Unified graph-native assessment framework. Each GFA node is classified
by its connectivity (Isolated/Dangling/Simple/Hub/Self-loop) and produces
one or more assessment units with appropriate bait construction.

v4.5 architecture:
- Node classification: endpoint degree model (left_degree, right_degree)
  replacing the directed in_degree/out_degree model to correctly interpret
  GFA link bidirectional semantics.
- Bait construction: orientation-aware sequence extraction via _get_oriented_seq(),
  applying reverse complement when neighbor orientation is '-'. Consistent with
  reconstruct_modules/path_validator.get_sequence_with_orient().
- Hub path generation: U-Hub+-D architecture (Hub fixed in + orientation),
  left_neighbors = U (upstream), right_neighbors = D (downstream).
  Single-end fork hubs (L=0 or R=0) emit node_bait + link_baits.
- 3 bait types: node (full contig), path (Hub composite), junction (self-loop)
- 2-dimension assessment: Read Support + Depth Continuity
- Effective reads only: R_FL for long nodes, R_SP for short nodes/paths/junctions
- Relative threshold: max(3, 20% × graph_median_depth)
- Hub conformer analysis: Major/Minor/Equimolar annotations

Version: 2.1
Created: 2026-04-30
Updated: 2026-05-05
"""

import logging
import os
import re
import subprocess
from collections import defaultdict
from typing import Dict, List, Optional, Set, Tuple

from ..common import reverse_complement

import numpy as np

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False

# Constants
DEFAULT_MIN_PIDENT = 98.0
PIDENT_BY_DATA_TYPE = {
    'hifi': 98.0,
    'clr': 95.0,
    'ont': 93.0,
}
DEFAULT_BOUNDARY_SIZE = 3000
DEFAULT_JUNCTION_MARGIN = 1000  # fix6.4: junction D2/Het zone half-width (bp)
LOW_DEPTH_FRAC = 0.20  # sliding-window low-depth threshold = mean * this fraction
# L-T1a: fraction of graph_median_depth used to realize support threshold T.
# Distinct from LOW_DEPTH_FRAC and from per-bait support_ratio.
DEFAULT_SUPPORT_THRESHOLD_RATIO = 0.20


def compute_support_threshold(graph_median_depth, support_threshold_ratio=None):
    """T = max(3, int(graph_median_depth * support_threshold_ratio)).

    ``support_threshold_ratio`` defaults to 0.20. The same helper is the only
    support-threshold formula for L3 node/path/junction gates and for L4.
    """
    if support_threshold_ratio is None:
        support_threshold_ratio = DEFAULT_SUPPORT_THRESHOLD_RATIO
    median = float(graph_median_depth or 0)
    ratio = float(support_threshold_ratio)
    return max(3, int(median * ratio))


def _l3_info(msg, *args, **kwargs):
    """Detailed L3 lines stay on mitocart.l3.detail when Assess attaches it.

    Without that handler the call still reaches the root logger, so other
    entry points do not go silent.
    """
    detail = logging.getLogger('mitocart.l3.detail')
    if detail.handlers:
        detail.info(msg, *args, **kwargs)
    else:
        logging.getLogger().info(msg, *args, **kwargs)


UNIFORMITY_WINDOW_SIZE = 500
UNIFORMITY_STEP_SIZE = 250
R_SP_THRESHOLD = 0.98
R_FL_THRESHOLD = 0.98

# Named threshold constants (P0-9 audit)
VMR_WARN_THRESHOLD = 25  # fix6.5 C1: descriptive only, no longer drives het
HET_MIN_SPANNING = 2  # fix6.5 C1.3: region must have >= this many R_FL to call het

# fix4: per-HSP absolute minimum alignment length (bp) for Tier1 noise
# filtering; replaces the old region-fraction min_aln_len that discarded
# most reads. Tier2 uses its own coverage-band gate (>=90%).
_MIN_WINDOW_ALN_BP = 50

# fix4: Tier2 recovery band thresholds — reads with pident in [90,98) AND
# window coverage in [90%,98%) are formal evidence for heterogeneity.
_TIER2_MIN_PIDENT = 90.0
# fix6 F-L3-6: _TIER2_MAX_PIDENT (98.0) and _TIER2_MIN_COVERAGE (0.90)
# removed — their references were eliminated in fix5 F1a; they were dead
# constants. Tier2 gate is now purely _TIER2_MIN_PIDENT-based.

# rc.3-fix3 / fix6.9 T1: legacy read-count floor (kept for compatibility; the
# fix6.9 evidence-named het verdict no longer asserts a causal "strong" tier).
_MIN_READS_FOR_STRONG = 10

# fix5 F1b: variant calling is now biological (binomial test against a data-type
# error floor) rather than fixed-count thresholds. The error floor epsilon is
# taken as the complement of R_FL_THRESHOLD_BY_DATA_TYPE (HiFi~2%, CLR~5%,
# ONT~10%); see _epsilon_for_data_type(). A site is a candidate variant when the
# dominant-alt binomial p-value < _VARIANT_ALPHA, keeping only a minimal anti-
# single-read floor (n>=2 and k>=2). The old cov>=5 / count>=2 hard gates are
# removed.
_VARIANT_ALPHA = 0.01
_HAP_MIN_VARIANT_SITES = 2      # minimum |V| to attempt the 2-component mixture
_HAP_MIN_READ_SITES = 2         # a read must co-cover >=2 variant sites to phase
_HAP_MIN_ALT_FREQ = 0.2         # detection floor for asserting a 2nd haplotype
# Kass & Raftery (1995) Bayes-factor / BIC scale: 2lnBF in 6-10 = strong,
# >10 = very strong. deltaBIC ~= 2lnBF (2-component vs 1-component).
_HAP_DELTABIC_MIN = 6.0
_HAP_STRONG_DELTABIC = 10.0
# fix6.9 T1: legacy "alt becomes majority" frequency margin (kept for any
# residual references; het verdict tiers now key purely on f vs 0.2 / 0.5).
_HAP_STRONG_ALT_FREQ = 0.6
# Variant density (sites/kb) legacy threshold (kept for compatibility). Causal
# dense-block vs sparse-variant interpretation now lives in the L5 classify_het
# (T12), not in the descriptive L3 het verdict.
_HET_DENSE_SITES_PER_KB = 5.0
# Minimum median variant-site coverage to treat "no second haplotype" as a
# positive CONSISTENT call (organism reads support the assembly); below this the
# window is genuinely undecided (NO_DATA / NO_ALIGNED_READS).
_HET_MIN_MEDIAN_COV_FOR_CALL = 3

# Unified plotting style for all assess module figures
PLOT_STYLE = {
    'font_family': 'sans-serif',
    'title_size': 12,
    'title_weight': 'bold',
    'axis_label_size': 10,
    'tick_label_size': 9,
    'legend_size': 9,
    'annotation_size': 8,
    'line_width': 1.0,
    'facecolor': 'white',
    'format': 'svg',
    'palette': {
        'PASS': '#4CAF50',
        'WARN': '#FF9800',
        'FAIL': '#F44336',
        'neutral': '#9E9E9E',
        'MT_cluster': '#1976D2',
        'HIGH_cluster': '#F44336',
        'LOW_cluster': '#FF9800',
    },
}


def get_min_pident(data_type: Optional[str] = None) -> float:
    """Return the minimum pident threshold for the given data type.

    Falls back to DEFAULT_MIN_PIDENT when data_type is None or unrecognised.
    """
    if data_type and data_type.lower() in PIDENT_BY_DATA_TYPE:
        return PIDENT_BY_DATA_TYPE[data_type.lower()]
    return DEFAULT_MIN_PIDENT


R_FL_THRESHOLD_BY_DATA_TYPE = {'hifi': 0.98, 'clr': 0.95, 'ont': 0.90}
R_SP_THRESHOLD_BY_DATA_TYPE = {'hifi': 0.98, 'clr': 0.95, 'ont': 0.90}


def get_r_fl_threshold(data_type: Optional[str] = None) -> float:
    if data_type and data_type.lower() in R_FL_THRESHOLD_BY_DATA_TYPE:
        return R_FL_THRESHOLD_BY_DATA_TYPE[data_type.lower()]
    return R_FL_THRESHOLD


def get_r_sp_threshold(data_type: Optional[str] = None) -> float:
    if data_type and data_type.lower() in R_SP_THRESHOLD_BY_DATA_TYPE:
        return R_SP_THRESHOLD_BY_DATA_TYPE[data_type.lower()]
    return R_SP_THRESHOLD


def _epsilon_for_data_type(data_type: Optional[str] = None) -> float:
    """fix5 F1b: sequencing error floor epsilon for binomial variant calling.

    Taken as the complement of the data-type full-length identity threshold
    (HiFi 0.98 -> 0.02, CLR 0.95 -> 0.05, ONT 0.90 -> 0.10). Defaults to the
    HiFi-like 2% floor when the data type is unknown.
    """
    return max(1e-4, 1.0 - get_r_fl_threshold(data_type))


# ==============================================================================
# Bait Construction Primitives
# ==============================================================================

def take_anchor(seq: str, side: str, boundary_size: int = DEFAULT_BOUNDARY_SIZE) -> str:
    """
    Extract anchor sequence from a neighbor node.

    side='upstream'  -> take 3' end (adjacent to core)
    side='downstream' -> take 5' end (adjacent to core)

    When seq is shorter than boundary_size, return the full sequence.
    """
    if seq is None or len(seq) == 0:
        return ''
    n = min(boundary_size, len(seq))
    return seq[-n:] if side == 'upstream' else seq[:n]


def _get_oriented_seq(node: str, orient: str,
                      gfa_sequences: Dict[str, str]) -> Optional[str]:
    """Return the node sequence, applying reverse complement when orient is '-'.

    Mirrors path_validator.get_sequence_with_orient() from reconstruct_modules,
    ensuring architectural consistency between assess_modules and reconstruct_modules.
    """
    seq = gfa_sequences.get(node)
    if seq is None:
        return None
    if orient == '-':
        return reverse_complement(seq)
    return seq


def build_bait(
    core_seq: str,
    upstream_seq: Optional[str] = None,
    downstream_seq: Optional[str] = None,
    boundary_size: int = DEFAULT_BOUNDARY_SIZE,
    bait_mode: str = 'core_only',
) -> Tuple[str, List[Tuple[str, int, int]]]:
    """
    Unified bait construction for all node types.

    Returns (bait_seq, layout) where layout is a list of
    (component_name, start, end) tuples for coordinate mapping.

    bait_mode:
      'node'          : bait = core_seq (full node sequence; renamed from 'core_only')
      'core_only'     : alias for 'node' (legacy compatibility)
      'composite'     : bait = U_anchor + core_seq + D_anchor (for hub paths)
      'loop_junction' : bait = core_tail + core_head (for self-loop closure)
    """
    if bait_mode in ('node', 'core_only'):
        layout = [('node', 0, len(core_seq))]
        return core_seq, layout

    if bait_mode == 'loop_junction':
        eff_b = min(boundary_size, len(core_seq) // 2)
        tail_seq = core_seq[-eff_b:] if eff_b > 0 else ''
        head_seq = core_seq[:eff_b] if eff_b > 0 else ''
        full = tail_seq + head_seq
        layout = [
            ('loop_tail', 0, len(tail_seq)),
            ('loop_head', len(tail_seq), len(full)),
        ]
        return full, layout

    # composite (Hub path / link bait)
    u_anchor = take_anchor(upstream_seq, 'upstream', boundary_size) if upstream_seq else ''
    d_anchor = take_anchor(downstream_seq, 'downstream', boundary_size) if downstream_seq else ''
    full = u_anchor + core_seq + d_anchor
    layout = [
        ('upstream_anchor', 0, len(u_anchor)),
        ('node', len(u_anchor), len(u_anchor) + len(core_seq)),
        ('downstream_anchor', len(u_anchor) + len(core_seq), len(full)),
    ]
    return full, layout


# ==============================================================================
# Node Classification
# ==============================================================================

def classify_nodes(gfa_sequences: Dict[str, str],
                   gfa_links: List[Tuple]) -> Dict[str, Dict]:
    """Classify each GFA node by connectivity type using an endpoint degree model.

    GFA link semantics (endpoint-centric, v4.5):
      L from fo to to_ overlap
      fo='+' → from node's RIGHT end (3') participates
      fo='-' → from node's LEFT  end (5') participates
      to_='+' → to   node's LEFT  end (5') participates
      to_='-' → to   node's RIGHT end (3') participates

    This correctly models bidirectional overlaps, avoiding the directed-graph
    misclassification that occurs when treating GFA links as A→B edges.

    Node types (6 canonical):
      isolated         – no self-loop, left_deg==0, right_deg==0
      dangling         – no self-loop, total==1 (one end has a connection, other is open)
      simple           – no self-loop, left_deg==1 AND right_deg==1
      self_loop        – self-loop link present, no external links
      self_loop_simple – self-loop link present, total==1 external link
      hub              – all other cases:
                           (L>=2 or R>=2) and both sides non-zero → branching node
                           (L>=2 and R==0) or (L==0 and R>=2)   → single-end fork tip
                           self-loop + total>=2 external links

    Args:
        gfa_sequences: {node_id: sequence}
        gfa_links: list of (from_node, from_orient, to_node, to_orient, overlap)

    Returns:
        {node_id: {'type': str, 'left_degree': int, 'right_degree': int,
                   'total_links': int,
                   'left_neighbors': [(node, orient), ...],
                   'right_neighbors': [(node, orient), ...],
                   'is_self_loop': bool}}
    """
    left_degree = defaultdict(int)
    right_degree = defaultdict(int)
    left_neighbors = defaultdict(list)
    right_neighbors = defaultdict(list)
    self_loop_nodes = set()

    for fn, fo, tn, to_, _ov in gfa_links:
        if fn == tn:
            self_loop_nodes.add(fn)
            continue

        # Neighbors are stored relative to the hub fixed in '+' orientation
        # (see U-Hub+-D architecture below). When the hub's native orientation
        # in the link is '-', the link must be read in reverse, which flips the
        # neighbor's orientation label to its complement (T1b directionality fix).
        # flip('+')='-', flip('-')='+'; degree counts are orientation-agnostic.
        # fn side: fo='+' → fn's right end; fo='-' → fn's left end
        if fo == '+':
            # Case 1: hub=fn(+) → tn(to_); tn is downstream, label unchanged.
            right_degree[fn] += 1
            right_neighbors[fn].append((tn, to_))
        else:
            # Case 2: hub=fn(-) → tn(to_) ≡ tn(¬to_) → hub(+); tn is upstream,
            # flip its orientation label.
            left_degree[fn] += 1
            left_neighbors[fn].append((tn, '-' if to_ == '+' else '+'))

        # tn side: to_='+' → tn's left end; to_='-' → tn's right end
        if to_ == '+':
            # Case 3: fn(fo) → hub=tn(+); fn is upstream, label unchanged.
            left_degree[tn] += 1
            left_neighbors[tn].append((fn, fo))
        else:
            # Case 4: fn(fo) → hub=tn(-) ≡ hub(+) → fn(¬fo); fn is downstream,
            # flip its orientation label.
            right_degree[tn] += 1
            right_neighbors[tn].append((fn, '-' if fo == '+' else '+'))

    result = {}
    for node_id in gfa_sequences:
        l_deg = left_degree.get(node_id, 0)
        r_deg = right_degree.get(node_id, 0)
        total_links = l_deg + r_deg
        is_self_loop = node_id in self_loop_nodes

        if is_self_loop:
            if total_links == 0:
                node_type = 'self_loop'
            elif total_links == 1:
                node_type = 'self_loop_simple'
            else:
                node_type = 'hub'
        elif total_links == 0:
            node_type = 'isolated'
        elif total_links == 1 or ((l_deg == 0) != (r_deg == 0)):
            node_type = 'dangling'
        elif l_deg == 1 and r_deg == 1:
            node_type = 'simple'
        elif l_deg >= 1 and r_deg >= 1 and (l_deg + r_deg) >= 3:
            node_type = 'hub'
        else:
            node_type = 'dangling'

        # fix6.1 (L3-H6): a node has a *hanging port* when it is not a self-loop
        # and exactly one end is open (one side degree==0, the other >0). This
        # unifies the classic "dangling" (total==1) and the single-end fork tip
        # (e.g. l=0,r=2) under one flag so L3 D1 can raise WARN_DANGLING in line
        # with the L1 port model (Hanging count). node_type is intentionally NOT
        # changed (bait generation / L4 inclusion stay as-is).
        _has_hanging = (not is_self_loop) and ((l_deg == 0) != (r_deg == 0))
        result[node_id] = {
            'type': node_type,
            'left_degree': l_deg,
            'right_degree': r_deg,
            'total_links': total_links,
            'left_neighbors': left_neighbors.get(node_id, []),
            'right_neighbors': right_neighbors.get(node_id, []),
            'is_self_loop': is_self_loop,
            'has_hanging_port': _has_hanging,
            'open_end_side': ('5p' if _has_hanging and l_deg == 0
                              else '3p' if _has_hanging else None),
        }

    return result


# ==============================================================================
# Assessment Unit Generation
# ==============================================================================

def generate_assessment_units(
    gfa_sequences: Dict[str, str],
    node_info: Dict[str, Dict],
    boundary_size: int = DEFAULT_BOUNDARY_SIZE,
    n50_read_len: int = 15000,
) -> List[Dict]:
    """
    Generate all assessment units based on node classification.

    Returns a list of assessment_unit dicts.
    """
    units = []

    for node_id, info in node_info.items():
        node_seq = gfa_sequences[node_id]
        node_type = info['type']

        # ---------------------------------------------------------------
        # isolated: no connections — node bait only; marked WARN_ISOLATED
        # dangling:  1 external link — node bait + 1 path link bait
        # simple:    in==1, out==1 — node bait only
        # ---------------------------------------------------------------
        if node_type in ('isolated', 'simple'):
            bait_seq, layout = build_bait(node_seq, bait_mode='node')
            units.append({
                'unit_id': f"{node_id}_{node_type}",
                'unit_type': node_type,
                'node_id': node_id,
                'node_orient': '+',
                'upstream': None,
                'downstream': None,
                'bait_seq': bait_seq,
                'bait_layout': layout,
                'sibling_count': 1,
                'bait_mode': 'node',
                'bait_too_long_for_spanning': len(node_seq) > n50_read_len,
            })

        elif node_type == 'dangling':
            # Unit 1: node bait
            bait_seq, layout = build_bait(node_seq, bait_mode='node')
            units.append({
                'unit_id': f"{node_id}_dangling",
                'unit_type': 'dangling',
                'node_id': node_id,
                'node_orient': '+',
                'upstream': None,
                'downstream': None,
                'bait_seq': bait_seq,
                'bait_layout': layout,
                'sibling_count': 1,
                'bait_mode': 'node',
                'bait_too_long_for_spanning': len(node_seq) > n50_read_len,
            })

            # Unit 2: path link bait testing the single connection boundary.
            # left_neighbors connect to the 5' (left) end of this node → upstream anchors.
            # right_neighbors connect to the 3' (right) end of this node → downstream anchors.
            left_nbrs = info['left_neighbors']
            right_nbrs = info['right_neighbors']
            for u_node, u_orient in left_nbrs:
                u_seq = _get_oriented_seq(u_node, u_orient, gfa_sequences)
                if u_seq:
                    bait_seq_link, layout_link = build_bait(
                        node_seq, upstream_seq=u_seq,
                        bait_mode='composite', boundary_size=boundary_size,
                    )
                    actual_len = len(take_anchor(u_seq, 'upstream', boundary_size))
                    units.append({
                        'unit_id': f"link_{u_node}{u_orient}_to_{node_id}+",
                        'unit_type': 'dangling_link',
                        'node_id': node_id,
                        'node_orient': '+',
                        'upstream': {'node': u_node, 'orient': u_orient,
                                     'anchor_len_actual': actual_len},
                        'downstream': None,
                        'bait_seq': bait_seq_link,
                        'bait_layout': layout_link,
                        'sibling_count': 1,
                        'bait_mode': 'composite',
                        'bait_too_long_for_spanning': len(bait_seq_link) > n50_read_len,
                    })
            for d_node, d_orient in right_nbrs:
                d_seq = _get_oriented_seq(d_node, d_orient, gfa_sequences)
                if d_seq:
                    bait_seq_link, layout_link = build_bait(
                        node_seq, downstream_seq=d_seq,
                        bait_mode='composite', boundary_size=boundary_size,
                    )
                    actual_len = len(take_anchor(d_seq, 'downstream', boundary_size))
                    units.append({
                        'unit_id': f"link_{node_id}+_to_{d_node}{d_orient}",
                        'unit_type': 'dangling_link',
                        'node_id': node_id,
                        'node_orient': '+',
                        'upstream': None,
                        'downstream': {'node': d_node, 'orient': d_orient,
                                       'anchor_len_actual': actual_len},
                        'bait_seq': bait_seq_link,
                        'bait_layout': layout_link,
                        'sibling_count': 1,
                        'bait_mode': 'composite',
                        'bait_too_long_for_spanning': len(bait_seq_link) > n50_read_len,
                    })

        # ---------------------------------------------------------------
        # hub: total >= 3 external links, or both left_deg>=1 and right_deg>=1
        #      with at least one side having >= 2 connections, or a single-end
        #      fork (L>=2,R==0 or L==0,R>=2), or self-loop with >= 2 ext links.
        #
        # U-Hub+-D architecture (consistent with reconstruct_modules U-RU+-D):
        #   Hub node is fixed in + orientation.
        #   left_neighbors  = U (upstream) neighbors connecting to Hub+ 5' end
        #   right_neighbors = D (downstream) neighbors connecting to Hub+ 3' end
        #
        # Cases:
        #   Both L>=1 and R>=1: Cartesian product (L × R) path baits
        #   L>=2, R==0: node bait + L link baits (single-end fork tip, left side)
        #   L==0, R>=2: node bait + R link baits (single-end fork tip, right side)
        #   self-loop hub: also emit node bait + loop junction bait
        # ---------------------------------------------------------------
        elif node_type == 'hub':
            left_nbrs = info['left_neighbors']
            right_nbrs = info['right_neighbors']
            l_deg = info['left_degree']
            r_deg = info['right_degree']
            is_sl = info.get('is_self_loop', False)

            # If this hub also has a self-loop, add node + loop junction baits
            if is_sl:
                bait_seq, layout = build_bait(node_seq, bait_mode='node')
                units.append({
                    'unit_id': f"{node_id}_self_loop_node",
                    'unit_type': 'self_loop_node',
                    'node_id': node_id,
                    'node_orient': '+',
                    'upstream': None,
                    'downstream': None,
                    'bait_seq': bait_seq,
                    'bait_layout': layout,
                    'sibling_count': 2,
                    'bait_mode': 'node',
                    'bait_too_long_for_spanning': len(node_seq) > n50_read_len,
                })
                bait_seq_lj, layout_lj = build_bait(
                    node_seq, bait_mode='loop_junction', boundary_size=boundary_size)
                units.append({
                    'unit_id': f"{node_id}_self_loop_junction",
                    'unit_type': 'self_loop_junction',
                    'node_id': node_id,
                    'node_orient': '+',
                    'upstream': None,
                    'downstream': None,
                    'bait_seq': bait_seq_lj,
                    'bait_layout': layout_lj,
                    'sibling_count': 2,
                    'bait_mode': 'loop_junction',
                    'bait_too_long_for_spanning': len(bait_seq_lj) > n50_read_len,
                })

            if l_deg >= 1 and r_deg >= 1:
                # fix6.4 T1: every hub with both-side connections gets a node bait
                if not is_sl:
                    bait_seq_n, layout_n = build_bait(node_seq, bait_mode='node')
                    units.append({
                        'unit_id': f"{node_id}_hub_node",
                        'unit_type': 'hub_node',
                        'node_id': node_id,
                        'node_orient': '+',
                        'upstream': None,
                        'downstream': None,
                        'bait_seq': bait_seq_n,
                        'bait_layout': layout_n,
                        'sibling_count': 1,
                        'bait_mode': 'node',
                        'bait_too_long_for_spanning': len(node_seq) > n50_read_len,
                    })

                # Normal hub with connections on both sides: Cartesian product U × D
                path_count = l_deg * r_deg
                for u_node, u_orient in left_nbrs:
                    for d_node, d_orient in right_nbrs:
                        u_seq = _get_oriented_seq(u_node, u_orient, gfa_sequences)
                        d_seq = _get_oriented_seq(d_node, d_orient, gfa_sequences)

                        bait_seq, layout = build_bait(
                            node_seq,
                            upstream_seq=u_seq,
                            downstream_seq=d_seq,
                            boundary_size=boundary_size,
                            bait_mode='composite',
                        )

                        u_context = None
                        if u_node:
                            actual_len = len(take_anchor(u_seq, 'upstream', boundary_size)) if u_seq else 0
                            u_context = {
                                'node': u_node, 'orient': u_orient,
                                'anchor_len_actual': actual_len,
                            }
                        d_context = None
                        if d_node:
                            actual_len = len(take_anchor(d_seq, 'downstream', boundary_size)) if d_seq else 0
                            d_context = {
                                'node': d_node, 'orient': d_orient,
                                'anchor_len_actual': actual_len,
                            }

                        u_label = f"{u_node}{u_orient}" if u_node else "none"
                        d_label = f"{d_node}{d_orient}" if d_node else "none"
                        unit_id = f"path_{u_label}_{node_id}+_{d_label}"

                        units.append({
                            'unit_id': unit_id,
                            'unit_type': 'hub_path',
                            'node_id': node_id,
                            'node_orient': '+',
                            'upstream': u_context,
                            'downstream': d_context,
                            'bait_seq': bait_seq,
                            'bait_layout': layout,
                            'sibling_count': path_count,
                            'bait_mode': 'composite',
                            'bait_too_long_for_spanning': len(bait_seq) > n50_read_len,
                        })
            else:
                # Single-end fork tip: one side has >= 2 connections, other is open.
                # Emit node bait + one link bait per connection on the populated side.
                bait_seq, layout = build_bait(node_seq, bait_mode='node')
                units.append({
                    'unit_id': f"{node_id}_hub_node",
                    'unit_type': 'hub_path',
                    'node_id': node_id,
                    'node_orient': '+',
                    'upstream': None,
                    'downstream': None,
                    'bait_seq': bait_seq,
                    'bait_layout': layout,
                    'sibling_count': 1,
                    'bait_mode': 'node',
                    'bait_too_long_for_spanning': len(node_seq) > n50_read_len,
                })

                # left side has connections (L>=2, R==0): emit link baits as upstream links
                for u_node, u_orient in left_nbrs:
                    u_seq = _get_oriented_seq(u_node, u_orient, gfa_sequences)
                    if u_seq:
                        bait_seq_link, layout_link = build_bait(
                            node_seq, upstream_seq=u_seq,
                            bait_mode='composite', boundary_size=boundary_size,
                        )
                        actual_len = len(take_anchor(u_seq, 'upstream', boundary_size))
                        units.append({
                            'unit_id': f"link_{u_node}{u_orient}_to_{node_id}+",
                            'unit_type': 'hub_path',
                            'node_id': node_id,
                            'node_orient': '+',
                            'upstream': {'node': u_node, 'orient': u_orient,
                                         'anchor_len_actual': actual_len},
                            'downstream': None,
                            'bait_seq': bait_seq_link,
                            'bait_layout': layout_link,
                            'sibling_count': l_deg,
                            'bait_mode': 'composite',
                            'bait_too_long_for_spanning': len(bait_seq_link) > n50_read_len,
                        })

                # right side has connections (L==0, R>=2): emit link baits as downstream links
                for d_node, d_orient in right_nbrs:
                    d_seq = _get_oriented_seq(d_node, d_orient, gfa_sequences)
                    if d_seq:
                        bait_seq_link, layout_link = build_bait(
                            node_seq, downstream_seq=d_seq,
                            bait_mode='composite', boundary_size=boundary_size,
                        )
                        actual_len = len(take_anchor(d_seq, 'downstream', boundary_size))
                        units.append({
                            'unit_id': f"link_{node_id}+_to_{d_node}{d_orient}",
                            'unit_type': 'hub_path',
                            'node_id': node_id,
                            'node_orient': '+',
                            'upstream': None,
                            'downstream': {'node': d_node, 'orient': d_orient,
                                           'anchor_len_actual': actual_len},
                            'bait_seq': bait_seq_link,
                            'bait_layout': layout_link,
                            'sibling_count': r_deg,
                            'bait_mode': 'composite',
                            'bait_too_long_for_spanning': len(bait_seq_link) > n50_read_len,
                        })

        # ---------------------------------------------------------------
        # self_loop: pure self-loop, no external links
        #   — node bait + loop junction bait
        # ---------------------------------------------------------------
        elif node_type == 'self_loop':
            # Unit 1: node bait
            bait_seq, layout = build_bait(node_seq, bait_mode='node')
            units.append({
                'unit_id': f"{node_id}_self_loop_node",
                'unit_type': 'self_loop_node',
                'node_id': node_id,
                'node_orient': '+',
                'upstream': None,
                'downstream': None,
                'bait_seq': bait_seq,
                'bait_layout': layout,
                'sibling_count': 2,
                'bait_mode': 'node',
                'bait_too_long_for_spanning': len(node_seq) > n50_read_len,
            })

            # Unit 2: loop junction closure
            bait_seq_lj, layout_lj = build_bait(
                node_seq, bait_mode='loop_junction',
                boundary_size=boundary_size,
            )
            units.append({
                'unit_id': f"{node_id}_self_loop_junction",
                'unit_type': 'self_loop_junction',
                'node_id': node_id,
                'node_orient': '+',
                'upstream': None,
                'downstream': None,
                'bait_seq': bait_seq_lj,
                'bait_layout': layout_lj,
                'sibling_count': 2,
                'bait_mode': 'loop_junction',
                'bait_too_long_for_spanning': len(bait_seq_lj) > n50_read_len,
            })

        # ---------------------------------------------------------------
        # self_loop_simple: self-loop + exactly 1 external link
        #   — node bait + loop junction bait + 1 link bait
        # ---------------------------------------------------------------
        elif node_type == 'self_loop_simple':
            # Unit 1: node bait
            bait_seq, layout = build_bait(node_seq, bait_mode='node')
            units.append({
                'unit_id': f"{node_id}_self_loop_node",
                'unit_type': 'self_loop_node',
                'node_id': node_id,
                'node_orient': '+',
                'upstream': None,
                'downstream': None,
                'bait_seq': bait_seq,
                'bait_layout': layout,
                'sibling_count': 2,
                'bait_mode': 'node',
                'bait_too_long_for_spanning': len(node_seq) > n50_read_len,
            })

            # Unit 2: loop junction closure
            bait_seq_lj, layout_lj = build_bait(
                node_seq, bait_mode='loop_junction',
                boundary_size=boundary_size,
            )
            units.append({
                'unit_id': f"{node_id}_self_loop_junction",
                'unit_type': 'self_loop_junction',
                'node_id': node_id,
                'node_orient': '+',
                'upstream': None,
                'downstream': None,
                'bait_seq': bait_seq_lj,
                'bait_layout': layout_lj,
                'sibling_count': 2,
                'bait_mode': 'loop_junction',
                'bait_too_long_for_spanning': len(bait_seq_lj) > n50_read_len,
            })

            # Unit 3: single external link bait (orientation-aware)
            # left_neighbors connect to the 5' end → upstream anchor
            # right_neighbors connect to the 3' end → downstream anchor
            left_nbrs = info['left_neighbors']
            right_nbrs = info['right_neighbors']
            for u_node, u_orient in left_nbrs:
                u_seq = _get_oriented_seq(u_node, u_orient, gfa_sequences)
                if u_seq:
                    bait_seq_link, layout_link = build_bait(
                        node_seq, upstream_seq=u_seq,
                        bait_mode='composite', boundary_size=boundary_size,
                    )
                    actual_len = len(take_anchor(u_seq, 'upstream', boundary_size))
                    units.append({
                        'unit_id': f"link_{u_node}{u_orient}_to_{node_id}+",
                        'unit_type': 'link_bait',
                        'node_id': node_id,
                        'node_orient': '+',
                        'upstream': {'node': u_node, 'orient': u_orient,
                                     'anchor_len_actual': actual_len},
                        'downstream': None,
                        'bait_seq': bait_seq_link,
                        'bait_layout': layout_link,
                        'sibling_count': 1,
                        'bait_mode': 'composite',
                        'bait_too_long_for_spanning': len(bait_seq_link) > n50_read_len,
                    })
            for d_node, d_orient in right_nbrs:
                d_seq = _get_oriented_seq(d_node, d_orient, gfa_sequences)
                if d_seq:
                    bait_seq_link, layout_link = build_bait(
                        node_seq, downstream_seq=d_seq,
                        bait_mode='composite', boundary_size=boundary_size,
                    )
                    actual_len = len(take_anchor(d_seq, 'downstream', boundary_size))
                    units.append({
                        'unit_id': f"link_{node_id}+_to_{d_node}{d_orient}",
                        'unit_type': 'link_bait',
                        'node_id': node_id,
                        'node_orient': '+',
                        'upstream': None,
                        'downstream': {'node': d_node, 'orient': d_orient,
                                       'anchor_len_actual': actual_len},
                        'bait_seq': bait_seq_link,
                        'bait_layout': layout_link,
                        'sibling_count': 1,
                        'bait_mode': 'composite',
                        'bait_too_long_for_spanning': len(bait_seq_link) > n50_read_len,
                    })

    _l3_info(
        f"  Generated {len(units)} assessment units "
        f"(from {len(gfa_sequences)} nodes)"
    )
    return units


# ==============================================================================
# BLAST & Read Classification
# ==============================================================================

def blastn_bait_vs_reads(bait_seq: str, bait_id: str,
                         reads_db: str, work_dir: str,
                         min_identity: float = 90.0,
                         threads: int = 4,
                         blast_evidence_dir: Optional[str] = None) -> Optional[str]:
    """
    Run blastn with bait as query against reads database.

    Returns path to BLAST output file, or None on failure.
    """
    os.makedirs(work_dir, exist_ok=True)
    query_fa = os.path.join(work_dir, f'{bait_id}_query.fa')
    out_file = os.path.join(work_dir, f'{bait_id}_blast.txt')

    with open(query_fa, 'w') as f:
        f.write(f">{bait_id}\n{bait_seq}\n")

    cmd = [
        'blastn', '-query', query_fa, '-db', reads_db,
        '-outfmt', '6 qseqid sseqid pident length mismatch gapopen '
                   'qstart qend sstart send evalue bitscore qlen slen',
        '-perc_identity', str(min_identity),
        '-max_target_seqs', '10000',
        '-num_threads', str(threads),
        '-out', out_file,
    ]

    try:
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        if result.stderr and 'Error' in result.stderr:
            logging.warning(f"  BLAST warning for {bait_id}: {result.stderr[:200]}")
    except subprocess.CalledProcessError as e:
        logging.error(f"  BLAST failed for {bait_id}: {e.stderr[:200] if e.stderr else str(e)}")
        return None
    except FileNotFoundError:
        logging.error("  blastn not found; please install BLAST+")
        return None

    if blast_evidence_dir:
        os.makedirs(blast_evidence_dir, exist_ok=True)
        import shutil
        shutil.copy2(out_file, os.path.join(blast_evidence_dir, f'{bait_id}_blast.txt'))

    return out_file


def parse_blast_hits(blast_file: str, bait_len: int,
                     read_lengths: Dict[str, int],
                     data_type: Optional[str] = None) -> List[Dict]:
    """
    Parse BLAST tabular output and compute dual-dimension classification.

    Returns list of hit dicts with classification fields.
    """
    if not os.path.exists(blast_file):
        return []

    hits_by_read = defaultdict(list)

    with open(blast_file, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.strip().split('\t')
            if len(fields) < 14:
                continue
            try:
                hit = {
                    'qseqid': fields[0],
                    'sseqid': fields[1],
                    'pident': float(fields[2]),
                    'length': int(fields[3]),
                    'qstart': int(fields[6]),
                    'qend': int(fields[7]),
                    'sstart': int(fields[8]),
                    'send': int(fields[9]),
                    'evalue': float(fields[10]),
                    'bitscore': float(fields[11]),
                    'qlen': int(fields[12]),
                    'slen': int(fields[13]),
                }
                hits_by_read[hit['sseqid']].append(hit)
            except (ValueError, IndexError):
                continue

    classified_reads = []

    for read_id, hsps in hits_by_read.items():
        read_len = read_lengths.get(read_id, 0)
        if read_len == 0 and hsps:
            read_len = hsps[0]['slen']

        # Merge HSPs for coverage computation
        bait_covered = set()
        read_covered = set()
        pidents = []

        _min_pident = get_min_pident(data_type)
        for hsp in hsps:
            if hsp['pident'] < _min_pident:
                continue
            pidents.append(hsp['pident'])
            # Bait (query) coverage
            qs, qe = min(hsp['qstart'], hsp['qend']), max(hsp['qstart'], hsp['qend'])
            for i in range(qs - 1, qe):
                bait_covered.add(i)
            # Read (subject) coverage
            ss, se = min(hsp['sstart'], hsp['send']), max(hsp['sstart'], hsp['send'])
            for i in range(ss - 1, se):
                read_covered.add(i)

        if not pidents:
            # Check for lower-pident hits (diagnostic layers)
            _low_thresh = max(get_min_pident(data_type) - 8.0, 85.0)
            low_pidents = [h['pident'] for h in hsps if h['pident'] >= _low_thresh]
            if low_pidents:
                classified_reads.append({
                    'read_id': read_id,
                    'read_len': read_len,
                    'max_pident': max(low_pidents),
                    'bait_cov_frac': 0.0,
                    'read_cov_frac': 0.0,
                    'classification': 'below_threshold',
                    'r_fl': False, 'r_pl': False,
                    'r_sp': False, 'r_local': False,
                    'bait_covered_positions': set(),
                    'read_covered_positions': set(),
                })
            continue

        bait_cov_frac = len(bait_covered) / bait_len if bait_len > 0 else 0
        read_cov_frac = len(read_covered) / read_len if read_len > 0 else 0
        max_pident = max(pidents)

        # Dual-dimension classification (adaptive thresholds by data_type)
        _r_fl_t = get_r_fl_threshold(data_type)
        _r_sp_t = get_r_sp_threshold(data_type)
        _min_p = get_min_pident(data_type)
        r_fl = read_cov_frac >= _r_fl_t and max_pident >= _min_p
        r_pl = not r_fl and max_pident >= _min_p
        r_sp = bait_cov_frac >= _r_sp_t and max_pident >= _min_p
        r_local = not r_sp and max_pident >= _min_p

        classified_reads.append({
            'read_id': read_id,
            'read_len': read_len,
            'max_pident': max_pident,
            'bait_cov_frac': bait_cov_frac,
            'read_cov_frac': read_cov_frac,
            'r_fl': r_fl, 'r_pl': r_pl,
            'r_sp': r_sp, 'r_local': r_local,
            'bait_covered_positions': bait_covered,
            'read_covered_positions': read_covered,
            'pidents': pidents,
        })

    return classified_reads


def compute_read_counts(classified_reads: List[Dict]) -> Dict[str, int]:
    """Compute the 6-count classification summary."""
    counts = {
        'n_R_FL': 0, 'n_R_SP': 0,
        'n_R_FL_SP': 0, 'n_R_PL_SP': 0,
        'n_R_FL_LOCAL': 0, 'n_R_PL_LOCAL': 0,
    }
    for r in classified_reads:
        if r.get('classification') == 'below_threshold':
            continue
        if r['r_fl']:
            counts['n_R_FL'] += 1
            if r['r_sp']:
                counts['n_R_FL_SP'] += 1
            else:
                counts['n_R_FL_LOCAL'] += 1
        if r['r_sp']:
            counts['n_R_SP'] += 1
            if r['r_pl']:
                counts['n_R_PL_SP'] += 1

    return counts


# ==============================================================================
# Depth Computation
# ==============================================================================

def compute_support_depth(classified_reads: List[Dict], bait_len: int,
                          bait_mode: str = 'node',
                          bait_too_long_for_spanning: bool = False) -> np.ndarray:
    """Compute per-base depth using only effective (support) reads.

    Effective reads are determined by whether the bait is too long for spanning:
      - bait_too_long_for_spanning=True  (any mode): R_FL only
        (bait exceeds read N50; R_SP necessarily 0, use R_FL for depth)
      - bait_too_long_for_spanning=False (any mode): R_SP only
        (bait is short enough for spanning reads)

    The bait_too_long_for_spanning flag is the authoritative selector regardless
    of bait_mode, ensuring long path/path-link baits report correct depth.
    """
    use_fl = bait_too_long_for_spanning

    depth = np.zeros(bait_len, dtype=np.int32)
    for r in classified_reads:
        if r.get('classification') == 'below_threshold':
            continue
        if use_fl:
            if not r.get('r_fl', False):
                continue
        else:
            if not r.get('r_sp', False):
                continue
        for pos in r.get('bait_covered_positions', set()):
            if 0 <= pos < bait_len:
                depth[pos] += 1
    return depth


def compute_layered_depth(classified_reads: List[Dict], bait_len: int,
                          layer: Optional[str] = None) -> np.ndarray:
    """Per-base depth for R_FL, R_SP, or all support reads (layer=None).

    Display-only (v1.3 depth plots); does not affect verdict grading.
    """
    depth = np.zeros(bait_len, dtype=np.int32)
    for r in classified_reads:
        if r.get('classification') == 'below_threshold':
            continue
        if layer == 'r_fl':
            if not r.get('r_fl', False):
                continue
        elif layer == 'r_sp':
            if not r.get('r_sp', False):
                continue
        else:
            if not (r.get('r_fl') or r.get('r_sp')):
                continue
        for pos in r.get('bait_covered_positions', set()):
            if 0 <= pos < bait_len:
                depth[pos] += 1
    return depth


def _make_windows(bait_len: int,
                  window_size: int = UNIFORMITY_WINDOW_SIZE,
                  step_size: int = UNIFORMITY_STEP_SIZE) -> List[Tuple[int, int]]:
    """Generate sliding window intervals covering the full bait length.

    Uses 50% overlap (window=500, step=250) for smoother depth curves.
    The last window is extended to cover the bait tail so no region is lost.
    """
    if bait_len <= 0:
        return []
    windows = []
    for i in range(0, bait_len, step_size):
        w_end = min(i + window_size, bait_len)
        if w_end - i < step_size and windows:
            break
        windows.append((i, w_end))
    if windows and windows[-1][1] < bait_len:
        windows[-1] = (windows[-1][0], bait_len)
    return windows


def _sliding_window_flags(
    depth_arr: np.ndarray,
    low_frac: float = LOW_DEPTH_FRAC,
) -> Tuple[List[Tuple[int, int]], List[str]]:
    """Return (windows, flag per window) using the same rules as D2_window_details."""
    wins = _make_windows(len(depth_arr))
    if not wins:
        return wins, []
    mean = float(np.mean(depth_arr))
    thr = mean * low_frac
    flags: List[str] = []
    for ws, we in wins:
        d = float(np.mean(depth_arr[ws:we]))
        if d == 0:
            flags.append('zero')
        elif d < thr:
            flags.append('low')
        else:
            flags.append('normal')
    return wins, flags


def _terminal_taper_indices(flags: List[str]) -> Set[int]:
    """Indices of terminal depth-ramp windows (consecutive low/zero from each end)."""
    n = len(flags)
    out: Set[int] = set()
    for i in range(n):
        if flags[i] in ('low', 'zero'):
            out.add(i)
        else:
            break
    for i in range(n - 1, -1, -1):
        if flags[i] in ('low', 'zero'):
            out.add(i)
        else:
            break
    return out


def _node_core_window_mask(depth_arr: np.ndarray
                           ) -> Tuple[Set[int], Set[int], List[Tuple[int, int]], List[str]]:
    """Unified core/taper partition for node bait (fix6.6 F1).

    Returns (core_idx, taper_idx, windows, flags).
    Reuses _sliding_window_flags/_terminal_taper_indices without modification.
    """
    depth_arr = np.asarray(depth_arr)
    wins, flags = _sliding_window_flags(depth_arr)
    taper = _terminal_taper_indices(flags) if wins else set()
    all_idx = set(range(len(wins)))
    core = all_idx - taper
    return core, taper, wins, flags


def _node_core_window_counts(depth_arr: np.ndarray) -> Tuple[int, int]:
    """Core-only zero/low window counts for node bait (fix6.6 D2 core-only).

    Core = all sliding windows except terminal consecutive low/zero runs from
    each end (boundary taper).
    """
    if depth_arr is None or len(depth_arr) == 0:
        return 0, 0
    core, _t, _w, flags = _node_core_window_mask(depth_arr)
    zc = lc = 0
    for i in core:
        if flags[i] == 'zero':
            zc += 1
        elif flags[i] == 'low':
            lc += 1
    return zc, lc


def _node_window_is_boundary(win_idx: int, taper: Set[int]) -> bool:
    """True when a node-bait window is in terminal boundary taper (not core)."""
    return win_idx in taper


def _junction_zones_for_unit(unit: Dict,
                             junction_margin: int = DEFAULT_JUNCTION_MARGIN
                             ) -> Tuple[Optional[Tuple[int, int]],
                                        Optional[Tuple[int, int]]]:
    """Compute junction zones for a composite/path bait (fix6.4).

    Returns (junc_u, junc_d) where each is (start, end) or None.
    Node baits or baits without anchors return (None, None).
    Single-side link baits only enable the present junction zone (D2).
    """
    if unit.get('bait_mode') == 'node':
        return None, None
    layout = unit.get('bait_layout', [])
    bait_len = len(unit.get('bait_seq', ''))
    u_end = None
    d_start = None
    has_u_anchor = False
    has_d_anchor = False
    for seg_name, seg_start, seg_end in layout:
        if seg_name == 'upstream_anchor' and seg_end > seg_start:
            u_end = seg_end
            has_u_anchor = True
        elif seg_name == 'downstream_anchor' and seg_end > seg_start:
            d_start = seg_start
            has_d_anchor = True
    junc_u = None
    junc_d = None
    if has_u_anchor and u_end is not None:
        junc_u = (max(0, u_end - junction_margin),
                  min(bait_len, u_end + junction_margin))
    if has_d_anchor and d_start is not None:
        junc_d = (max(0, d_start - junction_margin),
                  min(bait_len, d_start + junction_margin))
    return junc_u, junc_d


def _window_in_zone(ws: int, we: int,
                    junc_u: Optional[Tuple[int, int]],
                    junc_d: Optional[Tuple[int, int]]) -> bool:
    """Return True if window center falls in either junction zone."""
    w_center = (ws + we) // 2
    if junc_u and junc_u[0] <= w_center < junc_u[1]:
        return True
    if junc_d and junc_d[0] <= w_center < junc_d[1]:
        return True
    return False


def compute_depth_stats(depth: np.ndarray,
                        layout: List[Tuple[str, int, int]],
                        window_size: int = UNIFORMITY_WINDOW_SIZE,
                        step_size: int = UNIFORMITY_STEP_SIZE,
                        junction_zones: Optional[Tuple] = None) -> Dict:
    """Compute depth statistics for the bait."""
    bait_len = len(depth)
    if bait_len == 0:
        return {'node_mean_depth': 0, 'node_coverage_pct': 0,
                'node_min_window_depth': 0, 'depth_vmr': float('inf'),
                'zero_window_frac': 1.0}

    # Find node region from layout (renamed from 'core' to 'node' in v4.4.2)
    node_start, node_end = 0, bait_len
    for name, start, end in layout:
        if name in ('node', 'core'):
            node_start, node_end = start, end
            break

    node_depth_arr = depth[node_start:node_end]
    node_mean = float(np.mean(node_depth_arr)) if len(node_depth_arr) > 0 else 0
    node_depth_sd = float(np.std(node_depth_arr)) if len(node_depth_arr) > 0 else 0
    node_coverage = float(np.sum(node_depth_arr > 0) / len(node_depth_arr) * 100) if len(node_depth_arr) > 0 else 0

    # Window-based stats (50% overlap, full tail coverage)
    win_intervals = _make_windows(bait_len, window_size, step_size)
    # fix6.4 T2: path baits — D2 stats only from junction-zone windows
    if junction_zones:
        junc_u, junc_d = junction_zones
        _filtered = [(ws, we) for ws, we in win_intervals
                     if _window_in_zone(ws, we, junc_u, junc_d)]
        if _filtered:
            win_intervals = _filtered
    windows = [float(np.mean(depth[ws:we])) for ws, we in win_intervals]

    if not windows:
        return {
            'node_mean_depth': node_mean,
            'node_coverage_pct': node_coverage,
            'node_min_window_depth': 0,
            'depth_vmr': float('inf'),
            'zero_window_frac': 1.0,
            'n_windows': 0,
        }

    window_arr = np.array(windows)
    mu = float(np.mean(window_arr))
    window_sd = float(np.std(window_arr))
    var = float(np.var(window_arr))
    vmr = var / mu if mu > 0 else float('inf')
    zero_frac = float(np.sum(window_arr == 0) / len(window_arr))
    zero_count = int(np.sum(window_arr == 0))
    min_window = float(np.min(window_arr))
    max_window = float(np.max(window_arr))

    # Regional zero window decomposition (U/H/D)
    u_end = 0
    d_start = bait_len
    for name, start, end in layout:
        if name == 'upstream_anchor':
            u_end = end
        elif name == 'downstream_anchor':
            d_start = start

    zero_U = zero_H = zero_D = 0
    for (ws, we), w_depth in zip(win_intervals, windows):
        if w_depth == 0:
            w_center = (ws + we) / 2
            if w_center < u_end:
                zero_U += 1
            elif w_center >= d_start:
                zero_D += 1
            else:
                zero_H += 1

    # Anchor depths (for path baits)
    u_depth = None
    d_depth = None
    for name, start, end in layout:
        if name == 'upstream_anchor' and end > start:
            u_depth = float(np.mean(depth[start:end]))
        elif name == 'downstream_anchor' and end > start:
            d_depth = float(np.mean(depth[start:end]))

    return {
        'node_mean_depth': node_mean,
        'node_depth_sd': node_depth_sd,
        'node_coverage_pct': node_coverage,
        'node_min_window_depth': min_window,
        'upstream_anchor_depth': u_depth,
        'downstream_anchor_depth': d_depth,
        'depth_vmr': vmr,
        'zero_window_frac': zero_frac,
        'zero_window_count': zero_count,
        'zero_window_count_U': zero_U,
        'zero_window_count_H': zero_H,
        'zero_window_count_D': zero_D,
        'n_windows': len(windows),
        'window_mean_depth': mu,
        'window_depth_sd': window_sd,
        'max_window_depth': max_window,
    }


# ==============================================================================
# Statistical Tests
# ==============================================================================

def test_a_fidelity(classified_reads: List[Dict]) -> Dict:
    """
    Test A: Sequence Fidelity — are reads high-identity to the bait?
    """
    all_pidents = []
    for r in classified_reads:
        if r.get('classification') == 'below_threshold':
            if r.get('max_pident', 0) >= 95.0:
                all_pidents.append(r['max_pident'])
        else:
            all_pidents.extend(r.get('pidents', [r.get('max_pident', 0)]))

    # Filter to >= 95% for the test
    pidents_95 = [p for p in all_pidents if p >= 95.0]

    if len(pidents_95) < 5:
        return {
            'pident_median': None,
            'high_pident_frac': None,
            'verdict_A_fidelity': 'INSUFFICIENT_HITS',
        }

    pident_median = float(np.median(pidents_95))
    high_pident_frac = sum(1 for p in pidents_95 if p >= 99.0) / len(pidents_95)

    # fix6 F-L3-0: verdict_A_fidelity is a descriptive sanity indicator only;
    # it does NOT participate in continuity_grade or L3 grading.
    if pident_median >= 99.0 and high_pident_frac >= 0.80:
        verdict = 'PASS_FIDELITY'
    elif pident_median >= 98.0 and high_pident_frac >= 0.60:
        verdict = 'WARN_FIDELITY'
    else:
        verdict = 'FAIL_FIDELITY'

    return {
        'pident_median': pident_median,
        'high_pident_frac': high_pident_frac,
        'verdict_A_fidelity': verdict,
    }


def _expected_zero_windows(bait_length, window_size=500, step_size=250,
                           read_n50=15000, min_pident=0.98,
                           mean_depth=None):
    """Estimate expected zero-window count from boundary (dome) effect.

    Returns (expected_zero, q95) where q95 is the 95th percentile.

    fix4 note: all dome constants below are provisional/tunable and do NOT
    drive misassembly verdicts — they only contextualize true-zero windows.
    """
    ramp_length = int(read_n50 * (1.0 - min_pident))  # provisional
    n_ramp_windows = max(1, int(np.ceil(ramp_length * 2 / step_size)))
    total_windows = max(1, int(np.ceil((bait_length - window_size) / step_size)) + 1)
    p_zero_per_ramp_window = 0.3  # provisional
    expected_zero = n_ramp_windows * p_zero_per_ramp_window
    try:
        from scipy import stats as scipy_stats
        q95 = float(scipy_stats.poisson.ppf(0.95, max(expected_zero, 0.1)))
    except ImportError:
        q95 = float(max(expected_zero * 3, 2.0))
    except Exception:
        q95 = float(expected_zero * 3)
    return float(expected_zero), float(q95)


def continuity_phenomenon_label(verdict: str) -> str:
    """fix6.1b (T2 / A8): neutral D2 phenomenon words for reports/TSV."""
    _map = {
        'PASS_CONTINUOUS': 'CONTINUOUS',
        'WARN_ZERO_WINDOWS': 'ZERO_WINDOWS',
        'WARN_LOW_COVERAGE_WINDOWS': 'LOW_WINDOWS',
        'WARN_INSUFFICIENT_COVERAGE': 'INSUFFICIENT_COVERAGE',
        'WARN_INSUFFICIENT_CORE': 'INSUFFICIENT_CORE',
        'SKIP_SHORT_BAIT': 'SKIP_SHORT_BAIT',
    }
    return _map.get(verdict or '', verdict or '')


def l3_verdict_display_label(l3v: str) -> str:
    """fix6.1b (T2 / A8): rollup labels — only these use PASS_/WARN_ in reports."""
    _map = {
        # fix6.9 T1: evidence-named het verdicts -> display labels (no causation).
        'NO_ALT_HAPLOTYPE': 'PASS_CONTINUOUS',
        'ALT_HAPLOTYPE_MINOR': 'WARN_ALT_HAPLOTYPE_MINOR',
        'ALT_HAPLOTYPE_MAJOR': 'WARN_ALT_HAPLOTYPE_MAJOR',
        'PASS_CONTINUOUS': 'PASS_CONTINUOUS',
        'WARN_ZERO_WINDOWS': 'WARN_ZERO_WINDOWS',
        'WARN_LOW_COVERAGE_WINDOWS': 'WARN_LOW_COVERAGE_WINDOWS',
        'WARN_INSUFFICIENT_COVERAGE': 'WARN_INSUFFICIENT_COVERAGE',
        'WARN_INSUFFICIENT_CORE': 'WARN_INSUFFICIENT_CORE',
    }
    return _map.get(l3v or '', l3v or '')


def test_c_continuity(depth_stats: Dict, edge_ratio: Optional[float] = None,
                      bait_length: int = 0,
                      n50_read_len: int = 15000) -> Dict:
    """Dimension 2: Depth Continuity — is depth approximately uniform?

    fix6 F-L3-7: VMR is now purely descriptive (written to depth_vmr column
    for depth plots / _het_depth_abnormal helper, but does NOT drive D2
    verdict). D2 verdict is determined solely by zero/low window presence.

    Verdict vocabulary (fix6):
        PASS_CONTINUOUS: no zero windows (regardless of VMR)
        WARN_ZERO_WINDOWS: any zero windows present
        WARN_INSUFFICIENT_COVERAGE: mean depth < 1
        SKIP_SHORT_BAIT: fewer than 3 windows

    edge_ratio is a descriptive metric (does not drive verdict).
    """
    n_windows = depth_stats.get('n_windows', 0)
    if n_windows < 3:
        return {
            'verdict_continuity': 'SKIP_SHORT_BAIT',
        }

    mu = depth_stats.get('node_mean_depth', depth_stats.get('core_mean_depth', 0))
    if mu < 1:
        return {
            'verdict_continuity': 'WARN_INSUFFICIENT_COVERAGE',
        }

    vmr = depth_stats.get('depth_vmr', float('inf'))
    zero_frac = depth_stats.get('zero_window_frac', 0)
    zero_count = depth_stats.get('zero_window_count', 0)

    edge_class = None
    if edge_ratio is not None:
        if edge_ratio >= 0.8:
            edge_class = 'EDGE_CONSISTENT'
        elif edge_ratio >= 0.3:
            edge_class = 'EDGE_REDUCED'
        else:
            edge_class = 'EDGE_DEPLETED'

    expected_zero = None
    q95_threshold = None
    p_value = None

    if zero_frac > 0:
        # fix5 F7: the boundary (dome) test no longer produces a BOUNDARY_EFFECT
        # *verdict*. Any zero windows -> WARN_ZERO_WINDOWS, which triggers het;
        # the benign-boundary judgement is delegated to the alignment het verdict
        # (het=CONSISTENT) — alignment-senior. The Poisson dome statistics are
        # still computed below as a depth-plot dome-curve aid and as a reconcile
        # fallback when no alignment evidence is available, but they are not a
        # primary D2 verdict and are excluded from the D2 results table (F8).
        if bait_length > 0:
            expected_zero, q95_threshold = _expected_zero_windows(
                bait_length, read_n50=n50_read_len, mean_depth=mu)
            try:
                from scipy import stats as scipy_stats
                p_value = float(1.0 - scipy_stats.poisson.cdf(
                    zero_count - 1, max(expected_zero, 0.1)))
            except ImportError:
                lam = max(expected_zero, 0.1)
                p_value = 1.0 if zero_count <= lam else 0.01
            except Exception:
                p_value = None
        verdict = 'WARN_ZERO_WINDOWS'
    else:
        # fix6 F-L3-7: VMR no longer drives verdict; PASS regardless of VMR
        verdict = 'PASS_CONTINUOUS'

    # fix5 F7: with BOUNDARY_EFFECT removed as a verdict, every D2 verdict is
    # model-context and will be reconciled against the alignment het verdict.
    # The internal boundary statistics (expected_zero/q95/p_value) remain as a
    # depth-plot dome aid and reconcile fallback.
    evidence_source = 'model_context'

    result = {
        'verdict_continuity': verdict,
        'evidence_source': evidence_source,
    }
    if edge_class:
        result['edge_class'] = edge_class
    if expected_zero is not None:
        result['expected_zero_windows'] = expected_zero
    if q95_threshold is not None:
        result['q95_threshold'] = q95_threshold
    if p_value is not None:
        result['p_value'] = p_value
    return result


def compute_continuity_grade(verdicts: Dict) -> str:
    """Combine two-dimension verdicts into overall continuity_grade (fix6 F-L3-0).

    Dimension 1 (Read Support): verdict_support
    Dimension 2 (Depth Continuity): verdict_continuity

    L3/L4 are detection layers — they cap at WARN. FAIL is only
    produced by L5 attribution (e.g. LOCAL_MISASSEMBLY_STRONG -> FAIL).

    Grading logic (fix6):
        Any WARN verdict  → WARN
        Otherwise         → PASS

    SKIP and INSUFFICIENT verdicts are treated as non-problematic (PASS).
    """
    dim1 = verdicts.get('verdict_support', 'NA')
    dim2 = verdicts.get('verdict_continuity', 'NA')

    dim1_warn = 'WARN' in dim1 or 'FAIL' in dim1
    dim2_warn = 'WARN' in dim2 or 'FAIL' in dim2

    if dim1_warn or dim2_warn:
        return 'WARN'
    return 'PASS'


def _plot_depth_clustering(depth_entries, clusters, mt_idx, graph_median_depth,
                           support_threshold, output_path, gene_guided=False):
    """Removed in v1.0.0-beta.1 — no longer called."""
    return False
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        return False

    if not depth_entries:
        return False

    from matplotlib.patches import Patch

    seen_nodes: Dict[str, Tuple[str, float, int]] = {}
    for uid, utype, d in depth_entries:
        nid = uid.split('_isolated')[0].split('_simple')[0]
        parts = uid.split('_')
        if uid.startswith('path_'):
            for unit_entry in depth_entries:
                if unit_entry[0] == uid:
                    break
            tokens = uid.replace('path_', '').split('_')
            for t in tokens:
                clean = t.rstrip('+-')
                if clean not in seen_nodes:
                    seen_nodes[clean] = (uid, d, -1)
            continue
        base_nid = uid.replace('_isolated', '').replace('_simple', '')
        if base_nid not in seen_nodes:
            seen_nodes[base_nid] = (uid, d, -1)

    node_entries = []
    for nid, (uid, d, _) in seen_nodes.items():
        cidx = -1
        for ci, cluster in enumerate(clusters):
            if any(e[0] == uid for e in cluster):
                cidx = ci
                break
        node_entries.append((nid, d, cidx))
    node_entries.sort(key=lambda x: x[1])

    cluster_colors = {-1: '#9E9E9E'}
    for i in range(len(clusters)):
        if i == mt_idx:
            cluster_colors[i] = '#4CAF50'
        elif i < mt_idx:
            cluster_colors[i] = '#FF9800'
        else:
            cluster_colors[i] = '#F44336'

    fig, ax = plt.subplots(figsize=(8, 4), dpi=300, facecolor='white')
    ax.set_facecolor('white')

    log_vals = []
    bar_colors = []
    bar_labels = []
    for nid, d, cidx in node_entries:
        if d > 0:
            log_vals.append(np.log10(d))
            bar_colors.append(cluster_colors.get(cidx, '#9E9E9E'))
            bar_labels.append(nid)

    if not log_vals:
        plt.close(fig)
        return False

    x_pos = range(len(log_vals))
    ax.bar(x_pos, log_vals, color=bar_colors, alpha=0.8,
           edgecolor='#424242', linewidth=0.5)

    legend_handles = []
    if graph_median_depth and graph_median_depth > 0:
        gmd_log = np.log10(graph_median_depth)
        line_gmd = ax.axhline(gmd_log, color='#FF6F00', linewidth=1.5, linestyle='--')
        legend_handles.append((line_gmd, f'MT median depth = {graph_median_depth:.1f}'))
    if support_threshold and support_threshold > 0:
        thr_log = np.log10(max(support_threshold, 1))
        line_thr = ax.axhline(thr_log, color='#D32F2F', linewidth=1.0, linestyle=':')
        legend_handles.append((line_thr, f'Support threshold = {support_threshold:.0f}'))

    legend_handles.append((Patch(facecolor='#4CAF50'), 'MT cluster'))
    legend_handles.append((Patch(facecolor='#F44336'), 'HIGH cluster'))
    legend_handles.append((Patch(facecolor='#FF9800'), 'LOW cluster'))

    ax.legend([h for h, _ in legend_handles], [l for _, l in legend_handles],
              fontsize=PLOT_STYLE['legend_size'], loc='upper left',
              bbox_to_anchor=(1.02, 1), framealpha=0.9, edgecolor='#e5e7eb')

    ax.set_ylabel('log10(depth)', fontsize=PLOT_STYLE['axis_label_size'])
    method = 'gene-guided' if gene_guided else 'log-gap'
    ax.set_title(f'Depth Clustering ({method})', fontsize=PLOT_STYLE['title_size'],
                 fontweight=PLOT_STYLE['title_weight'])
    ax.set_xticks(list(x_pos))
    ax.set_xticklabels(bar_labels, rotation=45, ha='right',
                       fontsize=PLOT_STYLE['tick_label_size'])
    ax.tick_params(labelsize=PLOT_STYLE['tick_label_size'])

    plt.tight_layout()
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.savefig(output_path, format='svg', bbox_inches='tight', facecolor='white')
    plt.close(fig)
    _l3_info(f"  Depth clustering plot: {output_path}")
    return True


def _count_genes_per_node(gene_coordinates_path: str) -> Dict[str, int]:
    """Read gene_coordinates.tsv and count distinct gene names per node."""
    import csv
    gene_sets: Dict[str, set] = {}
    try:
        with open(gene_coordinates_path, encoding='utf-8') as fh:
            reader = csv.DictReader(fh, delimiter='\t')
            for row in reader:
                node = row.get('node', '').strip()
                gene = row.get('gene_name', '').strip()
                if node and gene:
                    gene_sets.setdefault(node, set()).add(gene)
    except Exception as e:
        logging.warning(f"  Failed to read gene_coordinates.tsv: {e}")
        return {}
    return {node: len(genes) for node, genes in gene_sets.items()}


def compute_mt_cluster_depth(units: List[Dict], node_info: Dict,
                             output_dir: Optional[str] = None,
                             gene_coordinates_path: Optional[str] = None,
                             complete_mt_gene_counts: Optional[Dict[str, int]] = None,
                             component_gene_content_by_node: Optional[Dict[str, str]] = None,
                             support_threshold_ratio: float = DEFAULT_SUPPORT_THRESHOLD_RATIO,
                             ) -> Tuple[float, Dict[str, str]]:
    """Compute graph_median_depth using gene-guided strategy with log-gap fallback.

    Strategy:
        1. If gene_coordinates_path is provided, count distinct genes per node.
           Nodes with >= 3 genes are "confirmed MT nodes"; their median depth
           becomes graph_median_depth.
        2. If no node qualifies (or gene data unavailable), fall back to
           log-space density clustering (original heuristic).

    Cluster labels (MT/HIGH/LOW) are assigned to all units based on
    the determined graph_median_depth.

    Returns:
        (graph_median_depth, {unit_id: 'MT'/'HIGH'/'LOW'})
    """
    MIN_GENES_FOR_MT = 3
    LOG_GAP_THRESHOLD = 1.0

    depth_entries = []
    for unit in units:
        ds = unit.get('_depth_stats', {})
        d = ds.get('node_mean_depth', 0)
        if d > 0 and unit.get('bait_mode') != 'loop_junction':
            depth_entries.append((unit['unit_id'], unit.get('unit_type', ''), d))

    if not depth_entries:
        return 0.0, {}

    if len(depth_entries) == 1:
        uid, utype, d = depth_entries[0]
        return d, {uid: 'MT'}

    depth_entries_sorted = sorted(depth_entries, key=lambda x: x[2])

    # --- Gene-guided median depth ---
    gene_guided = False
    median_depth = 0.0
    gene_counts: Dict[str, int] = {}
    if complete_mt_gene_counts:
        # D-701-5 (fix7.01 T-D3-a): strict complete-mt gene counts (same source
        # as L2/L5's n_complete_mt) — replaces the loose gene_coordinates.tsv
        # distinct gene_name count, which could admit partial/low-quality or
        # cross-target (mt/pt homolog) hits and wrongly qualify a node as MT.
        gene_counts = dict(complete_mt_gene_counts)
    elif gene_coordinates_path and os.path.isfile(gene_coordinates_path):
        # D-701-6 fallback: legacy callers that do NOT pass complete_mt_gene_counts
        # (standalone unit tests / CLI tools invoking this directly) fall back to
        # the loose count, with an explicit warning. The main pipeline always
        # passes the strict count.
        logging.warning(
            "  compute_mt_cluster_depth: complete_mt_gene_counts not provided, "
            "falling back to loose gene_coordinates.tsv distinct-gene_name count "
            "(D-701-6 fallback path — main pipeline should always pass the "
            "strict count).")
        gene_counts = _count_genes_per_node(gene_coordinates_path)
    if gene_counts:
        mt_nodes = {n for n, cnt in gene_counts.items() if cnt >= MIN_GENES_FOR_MT}
        if mt_nodes:
            # L-A4: exclude PT_ONLY components using L1 component facts.
            # Do not restore largest-bp MAIN/OFF-MAIN grouping, cid==0, or
            # "fall back to off-main mt nodes". Unrelated thresholds unchanged.
            _content = component_gene_content_by_node or {}
            if _content:
                mt_nodes = {
                    n for n in mt_nodes
                    if _content.get(n, "") != "PT_ONLY"
                }
            node_depths: Dict[str, float] = {}
            for unit in units:
                nid = unit.get('node_id') or unit.get('core_node', '')
                ds = unit.get('_depth_stats', {})
                d = ds.get('node_mean_depth', 0)
                if nid and d > 0 and nid not in node_depths:
                    node_depths[nid] = d
            confirmed_depths = [node_depths[n] for n in mt_nodes if n in node_depths]
            if confirmed_depths:
                median_depth = float(np.median(confirmed_depths))
                gene_guided = True
                _l3_info(
                    f"  Gene-guided depth: {len(confirmed_depths)} nodes with "
                    f">={MIN_GENES_FOR_MT} genes, median_depth={median_depth:.1f}")

    # --- Log-gap clustering (fallback or always needed for cluster labels) ---
    log_depths = [np.log10(d) for _, _, d in depth_entries_sorted]

    clusters = []
    current_cluster = [0]
    for i in range(1, len(log_depths)):
        if log_depths[i] - log_depths[i - 1] > LOG_GAP_THRESHOLD:
            clusters.append(current_cluster)
            current_cluster = [i]
        else:
            current_cluster.append(i)
    clusters.append(current_cluster)

    if not gene_guided:
        if len(clusters) == 1:
            depths_in_cluster = [depth_entries_sorted[i][2] for i in clusters[0]]
            median_depth = float(np.median(depths_in_cluster))
            mt_cluster_idx = 0
        else:
            def count_connected(cluster_indices):
                count = 0
                for i in cluster_indices:
                    uid = depth_entries_sorted[i][0]
                    utype = depth_entries_sorted[i][1]
                    if utype in ('simple', 'hub', 'self_loop', 'self_loop_simple',
                                 'self_loop_node', 'dangling_link', 'dangling'):
                        count += 1
                    elif node_info:
                        nid = uid.split('__')[0] if '__' in uid else uid
                        ni = node_info.get(nid, {})
                        if ni.get('type', 'isolated') != 'isolated':
                            count += 1
                return count

            mt_cluster_idx = max(range(len(clusters)),
                                 key=lambda ci: (count_connected(clusters[ci]), len(clusters[ci])))
            mt_cluster = clusters[mt_cluster_idx]

            if count_connected(mt_cluster) == 0:
                typical_mt_log = np.log10(150)
                mt_cluster_idx = min(range(len(clusters)),
                                     key=lambda ci: abs(np.median([log_depths[i] for i in clusters[ci]]) - typical_mt_log))
                mt_cluster = clusters[mt_cluster_idx]

            depths_in_mt = [depth_entries_sorted[i][2] for i in mt_cluster]
            median_depth = float(np.median(depths_in_mt))
        _l3_info(f"  Log-gap clustering fallback: median_depth={median_depth:.1f}")

    # Assign cluster labels based on median_depth (gene-guided or fallback)
    cluster_labels = {}
    if gene_guided:
        for uid, utype, d in depth_entries_sorted:
            if d > 0:
                ratio = d / median_depth if median_depth > 0 else 1.0
                if ratio > 3.0:
                    cluster_labels[uid] = 'HIGH'
                elif ratio < 0.1:
                    cluster_labels[uid] = 'LOW'
                else:
                    cluster_labels[uid] = 'MT'
        mt_cluster_idx = 0
    else:
        for ci, cluster in enumerate(clusters):
            for i in cluster:
                uid = depth_entries_sorted[i][0]
                if ci == mt_cluster_idx:
                    cluster_labels[uid] = 'MT'
                elif ci > mt_cluster_idx:
                    cluster_labels[uid] = 'HIGH'
                else:
                    cluster_labels[uid] = 'LOW'

    if output_dir:
        cluster_groups = [
            [depth_entries_sorted[i] for i in cidxs]
            for cidxs in clusters
        ]
        support_threshold = compute_support_threshold(
            median_depth, support_threshold_ratio)
        # depth_clustering boxplot removed in v4.9.1 (Issue 3)
        # graph_median_depth is recorded in L3 JSON and D1 TSV header instead

    return median_depth, cluster_labels


# ==============================================================================
# Junction Validator
# ==============================================================================

# ==============================================================================
# Depth Plot Generation
# ==============================================================================

def _expected_r_fl_profile(bait_len: int, n50_read_len: int,
                            window: int = UNIFORMITY_WINDOW_SIZE,
                            step: int = UNIFORMITY_STEP_SIZE,
                            t: float = 0.98) -> Tuple[List[int], List[float]]:
    """Compute expected R_FL depth fractions at each window centre.

    Based on the mathematical model: a read of length r satisfies the R_FL
    threshold (read_cov >= t) when at most (1-t)*r bases fall outside the bait.
    This produces a linear ramp at both ends of the bait, with a flat core plateau.

    Returns:
        (positions, fractions) — fraction is in [0, 1] normalised to core depth.
    """
    L = bait_len
    r = max(n50_read_len, 1)
    win_intervals = _make_windows(L, window, step)
    positions = [(ws + we) // 2 for ws, we in win_intervals]
    fractions = []
    for x in positions:
        left = min(x, L - t * r)
        right = max(x - r, -(1 - t) * r)
        frac = max(0.0, (left - right) / r)
        fractions.append(min(frac, 1.0))
    return positions, fractions


def plot_unit_depth(unit_id: str,
                    depth: np.ndarray,
                    layout: List[Tuple[str, int, int]],
                    output_png: str,
                    window: int = UNIFORMITY_WINDOW_SIZE,
                    step: int = UNIFORMITY_STEP_SIZE,
                    classified_reads: Optional[List[Dict]] = None,
                    bait_len: int = 0,
                    bait_mode: str = 'node',
                    bait_too_long: bool = False,
                    n50_read_len: int = 0,
                    junction_zones=None,
                    bse_result: Optional[Dict] = None,
                    save_figure: bool = True,
                    ax=None,
                    ) -> Tuple[bool, Optional[float]]:
    """Render a depth figure for a single assessment unit.

    Panel A: Effective support reads (R_FL or R_SP depending on bait type)
             shown in blue, with non-effective reads in light orange as
             reference context. Total depth (all reads) in grey background.
             For long baits (>= N50), an expected edge profile (orange dashed)
             is overlaid to indicate whether edge depth drop is a normal
             read-length edge effect.
    Panel B (conditional): Sub-threshold diagnostic depth (90-95% and 95-98%
             identity), shown only when diagnostic reads are present.

    Returns:
        (success: bool, edge_ratio: Optional[float])
    """
    if not HAS_MATPLOTLIB:
        logging.debug("  matplotlib not available; skipping depth plot")
        return False, None

    n = len(depth)
    if n == 0:
        return False, None

    use_fl = bait_too_long  # use R_FL whenever bait too long for spanning, regardless of mode

    depth_support = np.zeros(n, dtype=np.int32)
    depth_other = np.zeros(n, dtype=np.int32)

    MIN_PLOT_ALIGN_LEN = 30
    if classified_reads:
        for r in classified_reads:
            positions = r.get('bait_covered_positions', set())
            align_span = len(positions) if positions else 0
            if align_span < MIN_PLOT_ALIGN_LEN:
                continue
            # fix4: skip below_threshold reads entirely in the depth plot
            # (sub-98% / Tier2 evidence is shown in het TSV, not here)
            if r.get('classification') == 'below_threshold':
                continue
            is_support = r.get('r_fl', False) if use_fl else r.get('r_sp', False)
            if is_support:
                for pos in positions:
                    if 0 <= pos < n:
                        depth_support[pos] += 1
            else:
                for pos in positions:
                    if 0 <= pos < n:
                        depth_other[pos] += 1

    win_intervals = _make_windows(n, window, step)
    xs = [(ws + we) // 2 for ws, we in win_intervals]

    def _smooth(arr):
        return [float(np.mean(arr[ws:we])) if we > ws else 0.0
                for ws, we in win_intervals]

    ys_support = _smooth(depth_support)
    ys_other = _smooth(depth_other)
    ys_total = [a + b for a, b in zip(ys_support, ys_other)]

    if xs:
        if xs[0] > 0:
            xs.insert(0, 0)
            for ys in (ys_support, ys_other, ys_total):
                ys.insert(0, ys[0])
        if xs[-1] < n:
            xs.append(n)
            for ys in (ys_support, ys_other, ys_total):
                ys.append(ys[-1])

    support_mean = float(np.mean(depth_support)) if n > 0 else 0.0
    low_thresh = support_mean * LOW_DEPTH_FRAC
    support_label = 'R_FL (support)' if use_fl else 'R_SP (support)'

    _external_ax = ax is not None
    if _external_ax:
        fig = ax.get_figure()
        ax_a = ax
    else:
        fig, ax_a = plt.subplots(figsize=(12, 3.2), dpi=100)
    ax_b = None

    # Low-depth / zero-depth shading — core-only, taper-excluded.
    # Compute flags independently on raw depth_support via _sliding_window_flags
    # (same grid + same taper rule as Table 1's _node_core_window_counts), which
    # avoids the L1909-1917 insert off-by-one and keeps the highlight consistent
    # with zero_window_count_core. Do NOT reuse ys_support here.
    _core_s_plot = 0
    _core_e_plot = n
    for _seg_name, _seg_s, _seg_e in layout:
        if _seg_name in ('node', 'core'):
            _core_s_plot, _core_e_plot = int(_seg_s), int(_seg_e)
    _wins_m, _flags_m = _sliding_window_flags(depth_support)
    _taper_m = _terminal_taper_indices(_flags_m)
    for _wi, (ws, we) in enumerate(_wins_m):
        if _wi in _taper_m:
            continue
        cx = (ws + we) / 2
        if not (_core_s_plot <= cx < _core_e_plot):
            continue
        if _flags_m[_wi] == 'zero':
            ax_a.axvspan(ws, we, color='#F44336', alpha=0.20, zorder=0)
        elif _flags_m[_wi] == 'low':
            ax_a.axvspan(ws, we, color='#FFA726', alpha=0.18, zorder=0)

    # fix4: disambiguated legend labels
    _other_label = 'R_PL (>=98% id, partial)' if use_fl else 'R_LOCAL (>=98% id, local)'
    ax_a.fill_between(xs, ys_total, color='#E0E0E0', alpha=0.4, zorder=1, label='Total (>=98% id)')
    ax_a.fill_between(xs, ys_other, color='#FF9800', alpha=0.25, zorder=2, label=_other_label)
    ax_a.fill_between(xs, ys_support, color='#1976D2', alpha=0.40, zorder=4, label=support_label)
    ax_a.plot(xs, ys_support, color='#0D47A1', linewidth=1.0, zorder=5)

    if junction_zones:
        junc_u, junc_d = junction_zones
        if junc_u:
            ax_a.axvspan(junc_u[0], junc_u[1], alpha=0.08, color='#3b82f6',
                         label='Junction zone', zorder=0)
        if junc_d:
            ax_a.axvspan(junc_d[0], junc_d[1], alpha=0.08, color='#3b82f6', zorder=0)

    if bse_result:
        core_start = core_end = hub_len = 0
        for seg_name, seg_start, seg_end in layout:
            if seg_name in ('node', 'core'):
                core_start = seg_start
                core_end = seg_end
                hub_len = seg_end - seg_start

        def _seam_span_from_result(u_or_d: str) -> Tuple[int, int]:
            start_key = f'seam_{u_or_d}_start_bp'
            end_key = f'seam_{u_or_d}_end_bp'
            ws = int(bse_result.get(start_key) or 0)
            we = int(bse_result.get(end_key) or 0)
            if we > ws:
                return ws, we
            pos_key = f'seam_{u_or_d}_pos_bait'
            bridge_key = f'bridge_{u_or_d}_bp'
            seam_pos = int(bse_result.get(pos_key) or 0)
            bridge_bp = int(bse_result.get(bridge_key) or 0)
            if seam_pos <= 0 and u_or_d == 'u':
                seam_pos = core_start
            if seam_pos <= 0 and u_or_d == 'd':
                seam_pos = core_end
            if bridge_bp <= 0:
                bridge_bp = UNIFORMITY_WINDOW_SIZE
            ws = max(0, seam_pos - bridge_bp)
            we = min(n, seam_pos + bridge_bp)
            return ws, we if we > ws else (0, 0)

        depth_thr = int(bse_result.get('depth_threshold') or 0)
        n_bu = int(bse_result.get('n_bridge_u') or 0)
        n_bd = int(bse_result.get('n_bridge_d') or 0)
        seam_u_ok = bool(bse_result.get('seam_u_proved'))
        seam_d_ok = bool(bse_result.get('seam_d_proved'))

        _seam_label_used = set()
        for _ud, _n_b, _ok in (('u', n_bu, seam_u_ok), ('d', n_bd, seam_d_ok)):
            if bse_result.get(f'n_bridge_{_ud}') is None:
                continue
            _ss, _se = _seam_span_from_result(_ud)
            if _se <= _ss:
                continue
            _sc = '#2E7D32' if _ok else '#F9A825'
            _sl = 'seam pass' if _ok else 'seam gap'
            _lbl = _sl if _sl not in _seam_label_used else None
            _seam_label_used.add(_sl)
            ax_a.axvspan(_ss, _se, color=_sc, alpha=0.30, zorder=3, label=_lbl)


    if support_mean > 0:
        ax_a.axhline(support_mean, color='#2E7D32', linewidth=0.9,
                     linestyle='--', alpha=0.8, label=f'Support mean ({support_mean:.1f}x)')
        ax_a.axhline(low_thresh, color='#C62828', linewidth=0.7,
                     linestyle='--', alpha=0.7,
                     label=f'20% threshold ({low_thresh:.1f}x)')

    # Edge Effect expected edge profile overlay (for long baits >= N50 read length)
    # Skip dome curve for self-loop baits: loop_junction, node baits with loop
    # components, or self_loop_node units (unit_id contains 'self_loop')
    _has_loop_layout = any(name in ('loop_tail', 'loop_head') for name, _, _ in layout)
    _is_self_loop_unit = 'self_loop' in unit_id
    is_self_loop_bait = (bait_mode == 'loop_junction' or _has_loop_layout
                         or _is_self_loop_unit)
    edge_ratio: Optional[float] = None
    exp_positions: List[int] = []
    exp_fractions: List[float] = []
    core_mean: float = 0.0
    if n50_read_len > 0 and n >= n50_read_len and support_mean > 0 and not is_self_loop_bait:
        # Estimate core plateau depth: mean of central region excluding ramp zones
        core_start = int(n50_read_len * 0.98)
        core_end = n - core_start
        if core_end > core_start:
            core_depth_arr = depth_support[core_start:core_end]
            core_mean = float(np.mean(core_depth_arr)) if len(core_depth_arr) > 0 else support_mean
        else:
            core_mean = support_mean
        if core_mean > 0:
            exp_positions, exp_fractions = _expected_r_fl_profile(n, n50_read_len, window, step)
            exp_depth = [f * core_mean for f in exp_fractions]
            # fix5 F7: this dome (expected edge profile) curve is now the sole,
            # purely descriptive home of the boundary/dome model — boundary zero
            # windows no longer produce a BOUNDARY_EFFECT verdict (they route
            # WARN_ZERO_WINDOWS -> het; benign judgement is delivered by the
            # alignment het=CONSISTENT).
            ax_a.plot(exp_positions, exp_depth, '--', color='#FF6F00',
                      linewidth=1.2, alpha=0.75, zorder=6,
                      label=f'Boundary/dome reference (N50={n50_read_len // 1000:.0f}kb)')

            # Compute edge_ratio: compare observed vs expected in ramp zones
            ramp_len = int(n50_read_len * (1.0 - 0.98))  # 0.02 * r
            left_ramp_end = min(ramp_len, n // 4)
            right_ramp_start = max(n - ramp_len, 3 * n // 4)

            obs_left = float(np.mean(depth_support[:left_ramp_end])) if left_ramp_end > 0 else 0.0
            obs_right = (float(np.mean(depth_support[right_ramp_start:]))
                         if right_ramp_start < n else 0.0)

            _left_exp_fracs = [f for pos, f in zip(exp_positions, exp_fractions)
                               if pos < left_ramp_end]
            _right_exp_fracs = [f for pos, f in zip(exp_positions, exp_fractions)
                                if pos > right_ramp_start]
            exp_left = (float(np.mean([f * core_mean for f in _left_exp_fracs]))
                        if _left_exp_fracs else core_mean * 0.5)
            exp_right = (float(np.mean([f * core_mean for f in _right_exp_fracs]))
                         if _right_exp_fracs else core_mean * 0.5)

            edge_ratio_left = obs_left / exp_left if exp_left > 0 else 1.0
            edge_ratio_right = obs_right / exp_right if exp_right > 0 else 1.0
            edge_ratio = (edge_ratio_left + edge_ratio_right) / 2

    # Layout boundary lines and U-H-D region labels
    _layout_labels = {
        'upstream_anchor': 'U',
        'core': 'H',
        'node': 'H',
        'downstream_anchor': 'D',
        'loop_head': 'H',
    }
    # Determine if this is a composite bait (has anchor regions)
    _has_anchors = any(name in ('upstream_anchor', 'downstream_anchor') for name, _, _ in layout)

    for name, start, end in layout:
        if name in ('node', 'core') and start > 0:
            ax_a.axvline(start, color='#424242', linewidth=1.0,
                         linestyle='--', alpha=0.7, zorder=6)
        if name in ('downstream_anchor', 'loop_head') and start > 0:
            ax_a.axvline(start, color='#424242', linewidth=1.0,
                         linestyle='--', alpha=0.7, zorder=6)
        # Add U-H-D text labels for composite baits
        if _has_anchors and name in _layout_labels:
            label_text = _layout_labels[name]
            mid_x = (start + end) / 2
            ax_a.text(mid_x, 1.0, label_text,
                      transform=ax_a.get_xaxis_transform(),
                      ha='center', va='bottom', fontsize=8,
                      fontweight='bold', color='#374151', zorder=7,
                      bbox=dict(boxstyle='round,pad=0.15', facecolor='white',
                                edgecolor='none', alpha=0.7))

    ax_a.set_ylabel(f'Depth (w={window}bp, step={step}bp)')
    ax_a.set_title(f'{unit_id}  (length={n:,} bp)')
    ax_a.set_xlim(0, n)
    ax_a.set_ylim(bottom=0)
    ax_a.legend(loc='upper right', fontsize=7, framealpha=0.7)
    ax_a.grid(True, linestyle=':', alpha=0.4)

    def _add_win_ticks(target_ax):
        """Add window number annotations to x-axis ticks, clamped to bait length."""
        # Get auto-ticks, filter those beyond bait length, always include endpoint n
        raw_ticks = [t for t in target_ax.get_xticks() if 0 <= int(t) <= n]
        if not raw_ticks or int(raw_ticks[-1]) < n:
            raw_ticks = list(raw_ticks) + [n]
        labels = []
        final_ticks = []
        for t in raw_ticks:
            t_int = int(t)
            if t_int > n:
                continue
            final_ticks.append(t_int)
            if step > 0 and t_int >= 0:
                w_num = t_int // step + 1
                labels.append(f'{t_int:,}\n(w{w_num})')
            else:
                labels.append(f'{t_int:,}')
        target_ax.set_xticks(final_ticks)
        target_ax.set_xticklabels(labels, fontsize=6)

    # fix4: always single-panel, no diagnostic sub-panel
    ax_a.set_xlabel('Position (bp)')
    _add_win_ticks(ax_a)

    if not _external_ax:
        plt.tight_layout()
        if save_figure:
            os.makedirs(os.path.dirname(output_png), exist_ok=True)
            fmt = 'svg' if output_png.endswith('.svg') else 'png'
            plt.savefig(output_png, format=fmt, dpi=300, bbox_inches='tight',
                        facecolor='white')
        plt.close(fig)
    return True, edge_ratio


# ==============================================================================
# Helpers
# ==============================================================================

def _derive_zero_window_sources(unit: Dict, depth_stats: Dict) -> List[str]:
    """Derive list of actual node IDs containing zero-depth windows in a hub path.

    Resolves layout region labels (upstream_anchor, node, downstream_anchor)
    to concrete graph node IDs using the unit's context info (v4.9.1).
    """
    zw_total = depth_stats.get('zero_window_count', 0)
    if zw_total == 0:
        return []
    layout = unit.get('bait_layout', [])
    hub_node = unit.get('node_id') or unit.get('core_node', '')
    if not layout or len(layout) <= 1:
        return [hub_node] if hub_node else []

    u_ctx = unit.get('upstream', {}) or {}
    d_ctx = unit.get('downstream', {}) or {}
    u_node_id = u_ctx.get('node', '') if isinstance(u_ctx, dict) else ''
    d_node_id = d_ctx.get('node', '') if isinstance(d_ctx, dict) else ''

    source_nodes = []
    zw_u = depth_stats.get('zero_window_count_U', 0)
    zw_h = depth_stats.get('zero_window_count_H', 0)
    zw_d = depth_stats.get('zero_window_count_D', 0)
    if zw_u > 0:
        source_nodes.append(u_node_id if u_node_id else hub_node)
    if zw_h > 0:
        source_nodes.append(hub_node)
    if zw_d > 0:
        source_nodes.append(d_node_id if d_node_id else hub_node)
    if not source_nodes and zw_total > 0:
        return [hub_node] if hub_node else []
    return source_nodes


def _derive_het_region_layout(unit: Dict, reg_start: int, reg_end: int
                              ) -> Tuple[str, List[str]]:
    """Map a het region to bait_layout component + concrete source node IDs.

    Reuses the same U/H/D layout semantics as ``_derive_zero_window_sources``
    (fix6.3 F2).
    """
    layout = unit.get('bait_layout', [])
    hub_node = unit.get('node_id') or unit.get('core_node', '')
    u_ctx = unit.get('upstream', {}) or {}
    d_ctx = unit.get('downstream', {}) or {}
    u_node_id = u_ctx.get('node', '') if isinstance(u_ctx, dict) else ''
    d_node_id = d_ctx.get('node', '') if isinstance(d_ctx, dict) else ''
    reg_center = (reg_start + reg_end) // 2

    if not layout or len(layout) <= 1:
        # fix6.6 F3: node bait single-segment layout — use taper to label
        bait_mode = unit.get('bait_mode', '')
        if bait_mode == 'node' and hub_node:
            depth_arr = unit.get('_support_depth')
            if depth_arr is not None and len(depth_arr) > 0:
                _core, _taper, _wins, _flags = _node_core_window_mask(
                    np.asarray(depth_arr))
                if _wins:
                    win_idx = None
                    for i, (ws, we) in enumerate(_wins):
                        if ws <= reg_center < we:
                            win_idx = i
                            break
                    if win_idx is not None and win_idx in _taper:
                        return f'{hub_node}:boundary_taper', [hub_node]
            return f'{hub_node}:interior', [hub_node]
        comp = f'{hub_node}:interior' if hub_node else 'node:interior'
        return comp, [hub_node] if hub_node else []

    gap_component = 'unknown'
    source_nodes: List[str] = []
    for seg_nid, seg_start, seg_end in layout:
        if seg_start <= reg_center < seg_end:
            seg_len = max(seg_end - seg_start, 1)
            rel_pos = reg_center - seg_start
            if seg_nid in ('upstream_anchor', 'downstream_anchor'):
                gap_component = seg_nid
                if seg_nid == 'upstream_anchor':
                    source_nodes.append(u_node_id or hub_node)
                else:
                    source_nodes.append(d_node_id or hub_node)
            elif seg_nid in ('loop_tail', 'loop_head'):
                gap_component = f'{seg_nid}:{"boundary" if rel_pos < seg_len * 0.15 or rel_pos > seg_len * 0.85 else "interior"}'
                source_nodes.append(hub_node)
            elif rel_pos < seg_len * 0.15:
                gap_component = f'{seg_nid}:upstream_boundary'
                source_nodes.append(hub_node if seg_nid == 'node' else seg_nid)
            elif rel_pos > seg_len * 0.85:
                gap_component = f'{seg_nid}:downstream_boundary'
                source_nodes.append(hub_node if seg_nid == 'node' else seg_nid)
            else:
                gap_component = f'{seg_nid}:interior'
                source_nodes.append(hub_node if seg_nid == 'node' else seg_nid)
            break
    else:
        bait_len = len(unit.get('bait_seq', '')) or max(reg_end, 1)
        if reg_center < bait_len * 0.3:
            gap_component = 'upstream_junction'
            source_nodes.append(u_node_id or hub_node)
        elif reg_center > bait_len * 0.7:
            gap_component = 'downstream_junction'
            source_nodes.append(d_node_id or hub_node)
        else:
            gap_component = 'mid_region'
            source_nodes.append(hub_node)

    deduped = []
    for n in source_nodes:
        if n and n not in deduped:
            deduped.append(n)
    return gap_component, deduped


def _het_region_source_nodes_from_regions(regions: List[Dict],
                                        min_severity: int = 3) -> List[str]:
    """Collect source nodes from het regions at or above *min_severity*."""
    _sev = {
        'ALT_HAPLOTYPE_MAJOR': 4, 'ALT_HAPLOTYPE_MINOR': 3,
        'NO_ALT_HAPLOTYPE': 1,
        'NO_DATA': 0, 'NO_ALIGNED_READS': 0,
    }
    out: List[str] = []
    for reg in regions or []:
        if _sev.get(reg.get('het_verdict', ''), 0) < min_severity:
            continue
        src = reg.get('het_region_source_nodes', '')
        if isinstance(src, str):
            out.extend(s.strip() for s in src.split(',') if s.strip())
        elif isinstance(src, (list, tuple, set)):
            out.extend(str(x) for x in src if x)
    deduped: List[str] = []
    for n in out:
        if n not in deduped:
            deduped.append(n)
    return deduped


def _het_applies_to_bait(row: Dict, het_v: str) -> bool:
    """Return True when het evidence is localized to this bait's node scope."""
    if not het_v or het_v in ('NO_DATA', 'NO_ALIGNED_READS',
                              'NO_ALT_HAPLOTYPE', ''):
        return False
    regions = row.get('het_regions', []) or []
    if not regions:
        return True
    sources = _het_region_source_nodes_from_regions(regions, min_severity=3)
    if not sources:
        return True
    nid = row.get('node_id', '')
    if row.get('bait_mode') == 'node':
        return nid in sources
    if nid in sources:
        return True
    return False


# ==============================================================================
# Window-level Heterogeneity Assessment (HiFi only)
# ==============================================================================

def _analyze_window_heterogeneity(units, node_rows, gfa_sequences, output_dir,
                                   data_type=None, reads_db=None,
                                   junction_margin: int = DEFAULT_JUNCTION_MARGIN):
    """Unified misassembly hypothesis testing for low/zero-depth windows.

    For each problematic window region:
    1. Extract reference window sequence from bait
    2. Targeted BLAST against reads_db to get aligned read sequences
    3. Per-position base frequency analysis
    4. Misassembly verdict based on consistent variant positions

    Returns:
        Dict[str, Dict]: bait_id -> {het_verdict, n_consistent_variants,
                                     alt_support_frac} for use in L5 diagnostics
    """
    het_results = {}

    if not units or not node_rows:
        return het_results

    het_dir = os.path.join(output_dir, 'L3_heterogeneity')
    os.makedirs(het_dir, exist_ok=True)

    tsv_rows = []

    for row_idx, unit in enumerate(units):
        if row_idx >= len(node_rows):
            break
        row = node_rows[row_idx]
        depth_arr = unit.get('_support_depth')
        classified = unit.get('_classified_reads', [])
        if depth_arr is None or len(depth_arr) == 0:
            continue

        # fix6.5 C2: path baits with BSE continuity_proved=True skip het analysis
        # (their D2 is already PASS_CONTINUOUS from seam bridging; running het on
        # the junction zone would risk false het calls from boundary artifacts that
        # BSE has already vouched as bridged).
        if unit.get('bait_mode') != 'node':
            _bse_proved = row.get('bse_continuity_proved')
            if _bse_proved is True or str(_bse_proved).lower() == 'true':
                continue

        bait_id = row.get('unit_id', f'unit_{row_idx}')
        # rc.3-P0.1 (2(2)A): window/region coordinates live in the COMPOSITE
        # bait coordinate space (U-anchor + hub + D-anchor); _support_depth is
        # built with len(unit['bait_seq']). Using the hub GFA node sequence
        # (gfa_sequences[node_id]) shifted/truncated the ref for path/composite
        # baits, so region>=2 fell off the end and ref was the wrong segment.
        # Use the composite bait sequence as the authoritative ref; fall back to
        # the GFA node sequence only when no composite sequence is available.
        bait_seq = unit.get('bait_seq', '')
        if not bait_seq:
            bait_seq_key = unit.get('node_id') or unit.get('core_node', '')
            bait_seq = gfa_sequences.get(bait_seq_key, '')
        bait_layout = unit.get('bait_layout', [])
        is_short_bait = (not unit.get('bait_too_long_for_spanning', False)
                         and row.get('n_R_SP', 0) == 0)

        # --- Short bait R_LOCAL framework ---
        # When bait is short enough for spanning reads but R_SP==0, R_LOCAL reads
        # provide the diagnostic signal (analogous to R_PL for long baits).
        if is_short_bait and classified:
            r_local_reads = [r for r in classified if r.get('r_local')]
            if r_local_reads:
                bait_len = len(unit.get('bait_seq', ''))
                if bait_len > 0:
                    # Compute R_LOCAL coverage depth
                    rlocal_depth = np.zeros(bait_len, dtype=np.int32)
                    for rd in r_local_reads:
                        for pos in rd.get('bait_covered_positions', set()):
                            if 0 <= pos < bait_len:
                                rlocal_depth[pos] += 1

                    # Detect "almost spanning" reads (bait_cov_frac >= 0.7)
                    almost_spanning = []
                    for rd in r_local_reads:
                        cov_pos = rd.get('bait_covered_positions', set())
                        cov_frac = len(cov_pos) / bait_len if bait_len > 0 else 0
                        if cov_frac >= 0.7:
                            almost_spanning.append(rd)

                    # Identify R_LOCAL coverage break regions (zero depth)
                    rlocal_breaks = _identify_rlocal_breaks(
                        rlocal_depth, bait_layout, bait_len, almost_spanning)

                    if rlocal_breaks:
                        safe_bait = re.sub(r'[^\w.\-]', '_', bait_id)
                        bait_best_verdict = 'NO_DATA'
                        bait_max_alt_frac = 0.0
                        bait_max_n_cv = 0
                        # fix6.9 T2/T12: carry the driving region's het frequency
                        # evidence to node-level (Table 1 + L5 classify_het).
                        bait_alt_haplotype_freq = 0.0
                        bait_n_variant_sites = 0
                        bait_alt_coherence = 0.0
                        bait_single_site_freq = 0.0

                        for brk in rlocal_breaks:
                            reg_start = brk['start']
                            reg_end = brk['end']
                            reg_idx = brk['region_idx']
                            gap_component = brk['gap_layout_component']
                            region_len = reg_end - reg_start
                            if region_len < 10:
                                continue

                            prefix = f"{safe_bait}_rlocal_break{reg_idx + 1}"
                            ref_seq = ''
                            if bait_seq and reg_end <= len(bait_seq):
                                ref_seq = bait_seq[reg_start:reg_end]
                                ref_path = os.path.join(
                                    het_dir, f"{prefix}_ref.fasta")
                                with open(ref_path, 'w') as fh:
                                    fh.write(
                                        f">{bait_id}_break{reg_idx+1}:"
                                        f"{reg_start}-{reg_end}\n")
                                    fh.write(ref_seq + '\n')

                            aligned_reads = []
                            if reads_db and ref_seq and _blast_db_exists(reads_db):
                                aligned_reads = _targeted_blast_window(
                                    ref_seq, reads_db, het_dir, prefix,
                                    classified=classified,
                                    region_start=reg_start,
                                    region_end=reg_end,
                                    bait_len=len(bait_seq) if bait_seq else 0)

                            n_consistent_variants = 0
                            alt_support_frac = 0.0
                            het_verdict = 'NO_DATA'
                            _het_freq = {}
                            # Four-class read counts. R_LOCAL framework defaults
                            # to the local-read count; when targeted BLAST yields
                            # aligned reads, classify all four from read_class.
                            rfl_count = 0
                            rpl_count = 0
                            rsp_count = 0
                            rlocal_count = len(r_local_reads)

                            if aligned_reads and ref_seq:
                                # fix4: distinct read counts
                                _rc_map = defaultdict(set)
                                for r in aligned_reads:
                                    _rc_map[r.get('read_class', 'UNKNOWN')].add(r['read_id'])
                                rfl_count = len(_rc_map.get('R_FL', set()))
                                rpl_count = len(_rc_map.get('R_PL', set()))
                                rsp_count = len(_rc_map.get('R_SP', set()))
                                _rl = len(_rc_map.get('R_LOCAL', set()))
                                if _rl:
                                    rlocal_count = _rl
                                freq_result = _compute_base_frequencies(
                                    ref_seq, aligned_reads, data_type=data_type)
                                _het_freq = freq_result
                                n_consistent_variants = freq_result.get(
                                    'n_consistent_variants', 0)
                                alt_support_frac = freq_result.get(
                                    'alt_support_frac', 0.0)

                                if freq_result.get('per_position'):
                                    freq_path = os.path.join(
                                        het_dir, f"{prefix}_base_freq.tsv")
                                    _write_base_freq_tsv(
                                        freq_result['per_position'],
                                        freq_path, ref_seq)
                                _write_read_fastas(
                                    aligned_reads, het_dir, prefix,
                                    bait_id, reg_idx, reg_start, reg_end)
                                if freq_result.get('alt_consensus'):
                                    alt_path = os.path.join(
                                        het_dir,
                                        f"{prefix}_alt_consensus.fasta")
                                    with open(alt_path, 'w') as fh:
                                        fh.write(
                                            f">{bait_id}_break{reg_idx+1}"
                                            f"_alt_consensus\n")
                                        fh.write(
                                            freq_result['alt_consensus']
                                            + '\n')

                                # fix6 F-L3-4: haplotype reads TSV (short path)
                                _mix2 = freq_result.get('_mix_result', {})
                                _rr2 = _mix2.get('read_responsibilities', [])
                                if len(_rr2) >= 2:
                                    _hp = os.path.join(
                                        het_dir,
                                        f"{prefix}_haplotype_reads.tsv")
                                    # fix6.1 (A14a): tier/read_class per read so the
                                    # C2 het/Tier2 calibration can tell Tier1-R_PL
                                    # from Tier2 recovery reads in the output.
                                    _tier_by_read = {
                                        r.get('read_id'): r.get('tier', '')
                                        for r in aligned_reads}
                                    _class_by_read = {
                                        r.get('read_id'): r.get('read_class', '')
                                        for r in aligned_reads}
                                    with open(_hp, 'w') as fh:
                                        fh.write(
                                            'read_id\tn_variant_sites_covered'
                                            '\talt_count\talt_rate'
                                            '\tcomponent_resp'
                                            '\tcomponent_label'
                                            '\ttier\tread_class\n')
                                        for _rr in _rr2:
                                            _rid = _rr['read_id']
                                            fh.write(
                                                f"{_rid}\t"
                                                f"{_rr['n_sites']}\t"
                                                f"{_rr['alt_count']}\t"
                                                f"{_rr['alt_rate']}\t"
                                                f"{_rr['component_resp']}\t"
                                                f"{_rr['component_label']}\t"
                                                f"{_tier_by_read.get(_rid, '')}\t"
                                                f"{_class_by_read.get(_rid, '')}\n")
                                    # fix6.1 (A10 / F-L3-4): mixture fit params.
                                    _write_haplotype_fit_tsv(
                                        os.path.join(
                                            het_dir,
                                            f"{prefix}_haplotype_fit.tsv"),
                                        reg_idx, _mix2, freq_result)

                                # fix5 F1b-B3 + F6: three-axis window verdict.
                                _d2v = row.get('verdict_continuity', '')
                                _vmr = row.get('depth_vmr')
                                het_verdict = _classify_window_het_verdict(
                                    freq_result, d2_verdict=_d2v,
                                    depth_vmr=_vmr, region_len=region_len)
                                if not het_verdict:
                                    het_verdict = ('NO_ALIGNED_READS'
                                                   if reads_db else 'NO_DATA')
                            else:
                                het_verdict = ('NO_DATA' if not reads_db
                                               else 'NO_ALIGNED_READS')

                            # fix6.9 T1: evidence-named het severity (causal
                            # labels retired; ALT_HAPLOTYPE_* are "worth noting").
                            _vs = {
                                'ALT_HAPLOTYPE_MAJOR': 4,
                                'ALT_HAPLOTYPE_MINOR': 3,
                                'NO_ALT_HAPLOTYPE': 1,
                                'NO_DATA': 0, 'NO_ALIGNED_READS': 0
                            }
                            if _vs.get(het_verdict, 0) > _vs.get(
                                    bait_best_verdict, 0):
                                bait_best_verdict = het_verdict
                                bait_max_alt_frac = alt_support_frac
                                bait_max_n_cv = n_consistent_variants
                                bait_alt_haplotype_freq = _het_freq.get('alt_haplotype_freq', 0.0) or 0.0
                                bait_n_variant_sites = _het_freq.get('n_variant_sites', 0) or 0
                                bait_alt_coherence = _het_freq.get('alt_coherence', 0.0) or 0.0
                                bait_single_site_freq = _het_freq.get('single_site_max_alt_freq', 0.0) or 0.0

                            _gap_comp, _het_src = _derive_het_region_layout(
                                unit, reg_start, reg_end)
                            if gap_component and gap_component != 'unknown':
                                _gap_comp = gap_component
                            tsv_rows.append({
                                'bait_id': bait_id,
                                'region_id': reg_idx + 1,
                                'start_bp': reg_start,
                                'end_bp': reg_end,
                                'region_len': reg_end - reg_start,
                                'n_windows': brk.get('n_windows', 1),
                                'region_type': 'rlocal_break',
                                'n_R_FL': rfl_count,
                                'n_R_PL': rpl_count,
                                'n_R_SP': rsp_count,
                                'n_R_LOCAL': rlocal_count,
                                'n_almost_spanning': len(almost_spanning),
                                'n_consistent_variants':
                                    n_consistent_variants,
                                'n_variant_sites': _het_freq.get('n_variant_sites', n_consistent_variants),
                                'n_haplotypes': _het_freq.get('n_haplotypes', 1),
                                'alt_support_frac':
                                    f'{alt_support_frac:.4f}'
                                    if alt_support_frac else '0.0000',
                                'alt_haplotype_freq': f"{_het_freq.get('alt_haplotype_freq', 0.0):.4f}",
                                'single_site_max_alt_freq': f"{_het_freq.get('single_site_max_alt_freq', 0.0):.4f}",
                                'alt_coherence': f"{_het_freq.get('alt_coherence', 0.0):.4f}",
                                'delta_bic': f"{_het_freq.get('delta_bic', 0.0):.4f}",
                                'n_tier1': _het_freq.get('n_tier1', 0),
                                'n_tier2': _het_freq.get('n_tier2', 0),
                                'median_base_freq_coverage': f"{_het_freq.get('median_base_freq_coverage', 0.0):.2f}",
                                'het_verdict': het_verdict,
                                'het_warn': _het_warn_flag(het_verdict),
                                'gap_layout_component': _gap_comp,
                                'het_region_source_nodes': ','.join(_het_src),
                                # fix6.1 (A11): downloadable het product links.
                                'het_products': _het_product_links(
                                    het_dir, output_dir, prefix),
                            })

                        _rl_regs = [tr for tr in tsv_rows
                                    if tr.get('bait_id') == bait_id]
                        het_results[bait_id] = {
                            'het_verdict': bait_best_verdict,
                            'n_consistent_variants': bait_max_n_cv,
                            'alt_support_frac': bait_max_alt_frac,
                            'alt_haplotype_freq': bait_alt_haplotype_freq,
                            'n_variant_sites': bait_n_variant_sites,
                            'alt_coherence': bait_alt_coherence,
                            'single_site_max_alt_freq': bait_single_site_freq,
                            'het_warn': _het_warn_flag(bait_best_verdict),
                            'het_region_source_nodes': _het_region_source_nodes_from_regions(
                                _rl_regs),
                        }
                        continue  # skip generic window analysis for this unit

        support_mean = float(np.mean(depth_arr)) if len(depth_arr) > 0 else 0.0
        low_thresh = support_mean * LOW_DEPTH_FRAC

        win_intervals = _make_windows(len(depth_arr))
        # fix6.6 F3: node bait — het scans core windows only (taper excluded)
        _is_node_het = unit.get('bait_mode') == 'node'
        _node_het_taper: Set[int] = set()
        if _is_node_het:
            _nh_core, _node_het_taper, _nh_wins, _nh_flags = \
                _node_core_window_mask(np.asarray(depth_arr))
            _eligible = [(i, ws, we) for i, (ws, we) in enumerate(win_intervals)
                         if i not in _node_het_taper]
            win_depths_all = [float(np.mean(depth_arr[ws:we])) for ws, we in win_intervals]
            win_depths = [win_depths_all[i] for i, _, _ in _eligible]
            win_intervals = [(ws, we) for _, ws, we in _eligible]
        else:
            # fix6.4 T3: path baits — problem windows only from junction zone
            _jz_het = _junction_zones_for_unit(unit, junction_margin=junction_margin)
            if any(_jz_het):
                _eligible = [(i, ws, we) for i, (ws, we) in enumerate(win_intervals)
                             if _window_in_zone(ws, we, _jz_het[0], _jz_het[1])]
                win_depths_all = [float(np.mean(depth_arr[ws:we])) for ws, we in win_intervals]
                win_depths = [win_depths_all[i] for i, _, _ in _eligible]
                win_intervals = [(ws, we) for _, ws, we in _eligible]
            else:
                win_depths = [float(np.mean(depth_arr[ws:we])) for ws, we in win_intervals]

        problem_wins = []
        for w_idx, (wd, (ws, we)) in enumerate(zip(win_depths, win_intervals)):
            if wd == 0:
                problem_wins.append((w_idx, ws, we, 'zero'))
            elif low_thresh > 0 and 0 < wd < low_thresh:
                problem_wins.append((w_idx, ws, we, 'low'))

        if not problem_wins:
            continue

        # fix4: merge adjacent problem windows into regions, recording window indices
        regions = []
        cur_start = problem_wins[0][1]
        cur_end = problem_wins[0][2]
        cur_types = [problem_wins[0][3]]
        cur_count = 1
        cur_w_indices = [problem_wins[0][0]]

        for i in range(1, len(problem_wins)):
            pw = problem_wins[i]
            prev_pw = problem_wins[i - 1]
            if pw[0] - prev_pw[0] <= 2:
                cur_end = pw[2]
                cur_types.append(pw[3])
                cur_count += 1
                cur_w_indices.append(pw[0])
            else:
                _rt = 'mixed' if len(set(cur_types)) > 1 else cur_types[0]
                regions.append((cur_start, cur_end, cur_count, _rt, list(cur_w_indices)))
                cur_start = pw[1]
                cur_end = pw[2]
                cur_types = [pw[3]]
                cur_count = 1
                cur_w_indices = [pw[0]]
        _rt = 'mixed' if len(set(cur_types)) > 1 else cur_types[0]
        regions.append((cur_start, cur_end, cur_count, _rt, list(cur_w_indices)))

        bait_best_verdict = 'NO_DATA'
        bait_max_alt_frac = 0.0
        bait_max_n_cv = 0
        # fix6.9 T2/T12: driving-region het frequency evidence (node-level).
        bait_alt_haplotype_freq = 0.0
        bait_n_variant_sites = 0
        bait_alt_coherence = 0.0
        bait_single_site_freq = 0.0

        for reg_idx, (reg_start, reg_end, n_wins, reg_type, w_indices) in enumerate(regions):
            safe_bait = re.sub(r'[^\w.\-]', '_', bait_id)
            prefix = f"{safe_bait}_region{reg_idx + 1}"
            region_len = reg_end - reg_start
            if region_len < 10:
                continue

            # fix4: window_ids string for TSV / ref fasta header
            if w_indices:
                _wid_str = f"w{min(w_indices)+1}-w{max(w_indices)+1}" if len(w_indices) > 1 else f"w{w_indices[0]+1}"
            else:
                _wid_str = ''

            # Reference segment FASTA
            ref_seq = ''
            if bait_seq and reg_end <= len(bait_seq):
                ref_seq = bait_seq[reg_start:reg_end]
                ref_path = os.path.join(het_dir, f"{prefix}_ref.fasta")
                with open(ref_path, 'w') as fh:
                    fh.write(f">{bait_id}_region{reg_idx+1}:{reg_start}-{reg_end}|{_wid_str}\n")
                    fh.write(ref_seq + '\n')

            # Targeted BLAST to extract aligned read sequences
            aligned_reads = []
            if reads_db and ref_seq and _blast_db_exists(reads_db):
                aligned_reads = _targeted_blast_window(
                    ref_seq, reads_db, het_dir, prefix,
                    classified=classified, region_start=reg_start, region_end=reg_end,
                    bait_len=len(bait_seq) if bait_seq else 0)

            # Fallback: use classified reads with coverage info (no actual sequence)
            rfl_count = 0
            rpl_count = 0
            rsp_count = 0
            rlocal_count = 0
            if not aligned_reads and classified:
                region_positions = set(range(reg_start, reg_end))
                for rd in classified:
                    cov_pos = rd.get('bait_covered_positions')
                    if not cov_pos:
                        continue
                    overlap = cov_pos & region_positions
                    if len(overlap) < region_len:
                        continue
                    if rd.get('r_fl'):
                        rfl_count += 1
                    elif rd.get('r_pl'):
                        rpl_count += 1
                    elif rd.get('r_sp'):
                        rsp_count += 1
                    elif rd.get('r_local'):
                        rlocal_count += 1

            # Per-position base frequency analysis
            n_consistent_variants = 0
            alt_support_frac = 0.0
            het_verdict = 'NO_DATA'
            _het_freq = {}

            if aligned_reads and ref_seq:
                freq_result = _compute_base_frequencies(
                    ref_seq, aligned_reads, data_type=data_type)
                _het_freq = freq_result
                n_consistent_variants = freq_result.get('n_consistent_variants', 0)
                alt_support_frac = freq_result.get('alt_support_frac', 0.0)
                n_reads_assembly = freq_result.get('n_reads_assembly', 0)
                n_reads_alt = freq_result.get('n_reads_alt', 0)
                total_aligned = freq_result.get('n_total_reads', 0)

                # Write base frequency TSV
                if freq_result.get('per_position'):
                    freq_path = os.path.join(het_dir, f"{prefix}_base_freq.tsv")
                    _write_base_freq_tsv(freq_result['per_position'], freq_path, ref_seq)

                # Write R_FL/R_PL FASTA with actual sequences
                _write_read_fastas(aligned_reads, het_dir, prefix, bait_id, reg_idx, reg_start, reg_end)

                # Write alternative consensus FASTA
                if freq_result.get('alt_consensus'):
                    alt_path = os.path.join(het_dir, f"{prefix}_alt_consensus.fasta")
                    with open(alt_path, 'w') as fh:
                        fh.write(f">{bait_id}_region{reg_idx+1}_alt_consensus\n")
                        fh.write(freq_result['alt_consensus'] + '\n')

                # fix6 F-L3-4: write per-read haplotype responsibilities TSV
                _mix_result = freq_result.get('_mix_result', {})
                _read_resp = _mix_result.get('read_responsibilities', [])
                if len(_read_resp) >= 2:
                    hap_reads_path = os.path.join(
                        het_dir, f"{prefix}_haplotype_reads.tsv")
                    # fix6.1 (A14a): tier/read_class per read so the C2 het/Tier2
                    # calibration can distinguish Tier1-R_PL from Tier2 recovery.
                    _tier_by_read = {r.get('read_id'): r.get('tier', '')
                                     for r in aligned_reads}
                    _class_by_read = {r.get('read_id'): r.get('read_class', '')
                                      for r in aligned_reads}
                    with open(hap_reads_path, 'w') as fh:
                        fh.write('read_id\tn_variant_sites_covered\talt_count\t'
                                 'alt_rate\tcomponent_resp\tcomponent_label\t'
                                 'tier\tread_class\n')
                        for _rr in _read_resp:
                            _rid = _rr['read_id']
                            fh.write(
                                f"{_rid}\t{_rr['n_sites']}\t"
                                f"{_rr['alt_count']}\t{_rr['alt_rate']}\t"
                                f"{_rr['component_resp']}\t{_rr['component_label']}\t"
                                f"{_tier_by_read.get(_rid, '')}\t"
                                f"{_class_by_read.get(_rid, '')}\n")
                    # fix6.1 (A10 / F-L3-4): persist the 2-component mixture fit
                    # parameters (p0/p1/pi/ΔBIC) that drive the het verdict.
                    _write_haplotype_fit_tsv(
                        os.path.join(het_dir, f"{prefix}_haplotype_fit.tsv"),
                        reg_idx, _mix_result, freq_result)

                # fix5 F1b-B3 + F6: three-axis local window verdict driven by the
                # haplotype mixture (deltaBIC + alt freq) and the D2 depth context.
                _d2v = row.get('verdict_continuity', '')
                _vmr = row.get('depth_vmr')
                het_verdict = _classify_window_het_verdict(
                    freq_result, d2_verdict=_d2v, depth_vmr=_vmr,
                    region_len=region_len)
                if not het_verdict:
                    # Reads present but median coverage insufficient -> undecided.
                    het_verdict = ('NO_ALIGNED_READS' if reads_db else 'NO_DATA')

                # fix4: per-read class counts from distinct reads
                _read_classes = defaultdict(set)
                for r in aligned_reads:
                    _read_classes[r.get('read_class', 'UNKNOWN')].add(r['read_id'])
                rfl_count = len(_read_classes.get('R_FL', set()))
                rpl_count = len(_read_classes.get('R_PL', set()))
                rsp_count = len(_read_classes.get('R_SP', set()))
                rlocal_count = len(_read_classes.get('R_LOCAL', set()))
            elif rfl_count + rpl_count + rsp_count + rlocal_count == 0:
                het_verdict = 'NO_DATA'
            else:
                # rc.3-P0.1 (T6): reads exist but targeted BLAST yielded no
                # usable alignment for this window. This is NOT a missing DB;
                # rename for accurate semantics.
                het_verdict = 'NO_ALIGNED_READS'

            # Update bait-level verdict (worst across regions)
            # fix6.9 T1: evidence-named het severity (causal labels retired).
            _verdict_severity = {
                'ALT_HAPLOTYPE_MAJOR': 4, 'ALT_HAPLOTYPE_MINOR': 3,
                'NO_ALT_HAPLOTYPE': 1,
                'NO_DATA': 0, 'NO_ALIGNED_READS': 0
            }
            if _verdict_severity.get(het_verdict, 0) > _verdict_severity.get(bait_best_verdict, 0):
                bait_best_verdict = het_verdict
                bait_max_alt_frac = alt_support_frac
                bait_max_n_cv = n_consistent_variants
                bait_alt_haplotype_freq = _het_freq.get('alt_haplotype_freq', 0.0) or 0.0
                bait_n_variant_sites = _het_freq.get('n_variant_sites', 0) or 0
                bait_alt_coherence = _het_freq.get('alt_coherence', 0.0) or 0.0
                bait_single_site_freq = _het_freq.get('single_site_max_alt_freq', 0.0) or 0.0

            _gap_comp, _het_src = _derive_het_region_layout(
                unit, reg_start, reg_end)

            tsv_rows.append({
                'bait_id': bait_id,
                'region_id': reg_idx + 1,
                'start_bp': reg_start,
                'end_bp': reg_end,
                'region_len': reg_end - reg_start,
                'n_windows': n_wins,
                'window_ids': _wid_str,
                'region_type': reg_type,
                'n_R_FL': rfl_count,
                'n_R_PL': rpl_count,
                'n_R_SP': rsp_count,
                'n_R_LOCAL': rlocal_count,
                'n_consistent_variants': n_consistent_variants,
                'alt_support_frac': f'{alt_support_frac:.4f}' if alt_support_frac else '0.0000',
                # fix5 F1b: haplotype-mixture signal columns.
                'n_variant_sites': _het_freq.get('n_variant_sites', n_consistent_variants),
                'n_haplotypes': _het_freq.get('n_haplotypes', 1),
                'alt_haplotype_freq': f"{_het_freq.get('alt_haplotype_freq', 0.0):.4f}",
                'single_site_max_alt_freq': f"{_het_freq.get('single_site_max_alt_freq', 0.0):.4f}",
                'alt_coherence': f"{_het_freq.get('alt_coherence', 0.0):.4f}",
                'delta_bic': f"{_het_freq.get('delta_bic', 0.0):.4f}",
                # fix5 observability columns.
                'n_tier1': _het_freq.get('n_tier1', 0),
                'n_tier2': _het_freq.get('n_tier2', 0),
                'median_base_freq_coverage': f"{_het_freq.get('median_base_freq_coverage', 0.0):.2f}",
                'het_verdict': het_verdict,
                'het_warn': _het_warn_flag(het_verdict),
                'gap_layout_component': _gap_comp,
                'het_region_source_nodes': ','.join(_het_src),
                # fix6.1 (A11): downloadable het product links.
                'het_products': _het_product_links(het_dir, output_dir, prefix),
            })

        _bait_regs = [tr for tr in tsv_rows if tr.get('bait_id') == bait_id]
        het_results[bait_id] = {
            'het_verdict': bait_best_verdict,
            'n_consistent_variants': bait_max_n_cv,
            'alt_support_frac': bait_max_alt_frac,
            'alt_haplotype_freq': bait_alt_haplotype_freq,
            'n_variant_sites': bait_n_variant_sites,
            'alt_coherence': bait_alt_coherence,
            'single_site_max_alt_freq': bait_single_site_freq,
            'het_warn': _het_warn_flag(bait_best_verdict),
            'het_region_source_nodes': _het_region_source_nodes_from_regions(
                _bait_regs),
        }

    # L-A3: always write the TSV header so "executed empty" is distinct from
    # "not executed" (missing file).
    tsv_path = os.path.join(output_dir, 'L3_window_heterogeneity.tsv')
    # fix6.1 (A12): n_consistent_variants is a backward-compat ALIAS of
    # n_variant_sites (both equal len(variant_positions); see
    # _compute_base_frequencies return). Canonical column is n_variant_sites
    # (placed first); n_consistent_variants is retained adjacent for existing
    # downstream/compare tooling and will be removed in fix6.2.
    _cols = ['bait_id', 'region_id', 'start_bp', 'end_bp', 'region_len',
             'n_windows', 'window_ids', 'region_type', 'n_R_FL', 'n_R_PL', 'n_R_SP',
             'n_R_LOCAL', 'n_almost_spanning',
             'n_variant_sites', 'n_consistent_variants', 'n_haplotypes',
             'alt_support_frac', 'alt_haplotype_freq', 'single_site_max_alt_freq',
             'alt_coherence', 'delta_bic',
             'n_tier1', 'n_tier2', 'median_base_freq_coverage',
             'het_verdict', 'het_warn',
             'gap_layout_component', 'het_region_source_nodes']
    with open(tsv_path, 'w') as fh:
        fh.write('\t'.join(_cols) + '\n')
        for tr in tsv_rows:
            fh.write('\t'.join(str(tr.get(c, '')) for c in _cols) + '\n')
    _l3_info(
        "  Window heterogeneity: %s (%d regions, status=executed)",
        tsv_path, len(tsv_rows),
    )
    for tr in tsv_rows:
        bid = tr['bait_id']
        if bid in het_results:
            het_results[bid].setdefault('regions', []).append(tr)

    return het_results


def _identify_rlocal_breaks(rlocal_depth, bait_layout, bait_len,
                            almost_spanning):
    """Identify R_LOCAL coverage break regions and map to bait_layout components.

    For short baits where R_SP==0, R_LOCAL reads provide diagnostic signal.
    Coverage breaks (zero depth in R_LOCAL coverage) indicate structural
    discontinuities. Mapping breaks to bait_layout distinguishes:
    - upstream_anchor/node boundary: upstream connection misassembly
    - node/downstream_anchor boundary: downstream connection misassembly
    - node interior: internal merge boundary (typical in PMAT merged nodes)

    Also detects convergent break points from "almost spanning" reads:
    multiple R_LOCAL reads breaking at the same position indicates a
    structural (non-random) discontinuity.
    """
    breaks = []
    if bait_len == 0:
        return breaks

    # Find zero-depth regions in R_LOCAL coverage
    in_break = False
    brk_start = 0
    for pos in range(bait_len):
        if rlocal_depth[pos] == 0:
            if not in_break:
                brk_start = pos
                in_break = True
        else:
            if in_break:
                breaks.append((brk_start, pos))
                in_break = False
    if in_break:
        breaks.append((brk_start, bait_len))

    # Filter out trivial edge breaks (first/last 50bp)
    margin = min(50, bait_len // 10)
    breaks = [(s, e) for s, e in breaks
              if not (e <= margin or s >= bait_len - margin)]

    if not breaks:
        return []

    # Detect convergent break points from almost-spanning reads
    break_edge_counts = defaultdict(int)
    for rd in almost_spanning:
        cov_pos = rd.get('bait_covered_positions', set())
        if not cov_pos:
            continue
        sorted_pos = sorted(cov_pos)
        if sorted_pos:
            # Right edge of coverage = left edge of gap
            right_edge = sorted_pos[-1]
            if right_edge < bait_len - margin:
                break_edge_counts[right_edge] += 1
            # Left edge of coverage = right edge of gap
            left_edge = sorted_pos[0]
            if left_edge > margin:
                break_edge_counts[left_edge] += 1

    # Map each break to bait_layout component
    result = []
    for reg_idx, (brk_start, brk_end) in enumerate(breaks):
        brk_center = (brk_start + brk_end) // 2
        gap_component = 'unknown'
        if bait_layout:
            for seg_nid, seg_start, seg_end in bait_layout:
                if seg_start <= brk_center < seg_end:
                    # Determine position within segment
                    seg_len = seg_end - seg_start
                    rel_pos = brk_center - seg_start
                    if seg_nid.endswith('_anchor') or 'anchor' in seg_nid.lower():
                        gap_component = seg_nid
                    elif rel_pos < seg_len * 0.15:
                        gap_component = f"{seg_nid}:upstream_boundary"
                    elif rel_pos > seg_len * 0.85:
                        gap_component = f"{seg_nid}:downstream_boundary"
                    else:
                        gap_component = f"{seg_nid}:interior"
                    break
            else:
                # Break falls outside all layout segments
                if brk_center < bait_len * 0.3:
                    gap_component = 'upstream_junction'
                elif brk_center > bait_len * 0.7:
                    gap_component = 'downstream_junction'
                else:
                    gap_component = 'mid_region'

        # Count how many almost-spanning reads converge at this break
        n_convergent = 0
        for edge_pos, cnt in break_edge_counts.items():
            if brk_start - 20 <= edge_pos <= brk_end + 20:
                n_convergent = max(n_convergent, cnt)

        # Estimate window count
        brk_len = brk_end - brk_start
        n_wins = max(1, brk_len // 250)

        result.append({
            'start': brk_start,
            'end': brk_end,
            'region_idx': reg_idx,
            'gap_layout_component': gap_component,
            'n_convergent_reads': n_convergent,
            'n_windows': n_wins,
        })

    return result


def _blast_db_exists(reads_db) -> bool:
    """Return True if a BLAST nucleotide DB exists for the given prefix.

    `reads_db` is a BLAST DB *prefix*, not a real file: `os.path.isfile(reads_db)`
    is therefore always False and would suppress targeted BLAST entirely (root
    cause of the batch-wide NO_BLAST_DB, T1). A nucleotide DB materializes as
    index files such as `<prefix>.nsq` / `.nin` / `.ndb` (also multi-volume
    `<prefix>.00.nsq`). We treat the DB as present if any such index exists.
    """
    if not reads_db:
        return False
    import glob as _glob
    for suffix in ('.nsq', '.nin', '.ndb', '.nhr'):
        if os.path.isfile(reads_db + suffix):
            return True
        # Multi-volume DBs: <prefix>.00.nsq, <prefix>.01.nin, ...
        if _glob.glob(reads_db + '.*' + suffix):
            return True
    return False


def _write_blast_failure_log(het_dir, prefix, cmd, returncode, stderr, exc=None):
    """Persist blastn command + stderr to <prefix>_blast.log on failure.

    Prevents the silent fall-through into NO_BLAST_DB when BLAST is attempted
    but errors out (T1: 失败时写出 blastn stderr/命令，禁止静默落入 NO_BLAST_DB).
    """
    try:
        log_path = os.path.join(het_dir, f"{prefix}_blast.log")
        with open(log_path, 'w') as fh:
            fh.write("# targeted BLAST failure log\n")
            fh.write(f"cmd: {' '.join(cmd) if cmd else 'N/A'}\n")
            if exc is not None:
                fh.write(f"exception: {type(exc).__name__}: {exc}\n")
            else:
                fh.write(f"returncode: {returncode}\n")
            if stderr:
                fh.write("stderr:\n")
                fh.write(stderr)
                if not stderr.endswith('\n'):
                    fh.write('\n')
    except OSError:
        pass


def _parse_and_tier_aligned_reads(hit_lines, classified=None,
                                  region_start=0, region_end=0):
    """fix7.01 T-D2.5-survey: parse BLAST outfmt-6 hit lines, assign Tier1/Tier2
    by pident, and group HSPs per read into aligned-read dicts.

    Extracted verbatim from _targeted_blast_window so the identical parse+tier
    logic is shared by (1) the live BLAST path and (2) the tier1-only survey
    script (_survey_tier1_only_impact.py), which reads cached *_blast_hits.txt.
    No functional change vs the previous inline logic.

    ``hit_lines`` = the outfmt-6 lines (14 tab-separated columns:
    qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue
    bitscore sseq qseq). region_start/region_end are accepted for API parity.
    """
    read_class_map = {}
    if classified:
        for rd in classified:
            rid = rd.get('read_id', '')
            if not rid:
                continue
            if rd.get('r_fl'):
                read_class_map[rid] = 'R_FL'
            elif rd.get('r_pl'):
                read_class_map[rid] = 'R_PL'
            elif rd.get('r_sp'):
                read_class_map[rid] = 'R_SP'
            elif rd.get('r_local'):
                read_class_map[rid] = 'R_LOCAL'

    # fix4: per-HSP model — collect ALL HSPs, no per-read dedup at parse time.
    # Reads are classified into Tier1 (pident>=98) or Tier2 (recovery band 90-98).
    raw_hsps = []
    for line in (hit_lines or []):
        if not line.strip():
            continue
        parts = line.strip().split('\t')
        if len(parts) < 14:
            continue
        try:
            pident = float(parts[2])
            aln_len = int(parts[3])
            qstart = int(parts[6])
            qend = int(parts[7])
            sseq = parts[12]
            qseq = parts[13]
            read_id = parts[1]
        except (ValueError, IndexError):
            continue

        # Tier assignment: Tier1 (>=98%), Tier2 (recovery band 90-98%). The Tier2
        # band admits divergent paralog/MTPT/chimeric-junction HSPs by the per-HSP
        # absolute minimum overlap only (no window-coverage gate); see fix5 F1a.
        if pident >= 98.0:
            if aln_len < _MIN_WINDOW_ALN_BP:
                continue
            tier = 'tier1'
        elif pident >= _TIER2_MIN_PIDENT:
            if aln_len < _MIN_WINDOW_ALN_BP:
                continue
            tier = 'tier2'
        else:
            continue

        ref_offset = min(qstart, qend) - 1
        rc = read_class_map.get(read_id, 'UNKNOWN')
        raw_hsps.append({
            'read_id': read_id,
            'read_class': rc,
            'pident': pident,
            'aln_len': aln_len,
            'ref_offset': ref_offset,
            'sseq': sseq.replace('-', ''),
            'qseq': qseq,
            'aligned_sseq': sseq,
            'aligned_qseq': qseq,
            'tier': tier,
        })

    # fix4: group HSPs by read; keep all HSPs for per-position base_freq.
    read_hsps = defaultdict(list)
    for hsp in raw_hsps:
        read_hsps[hsp['read_id']].append(hsp)

    aligned_reads = []
    for read_id, hsps in read_hsps.items():
        best_hsp = max(hsps, key=lambda h: h['aln_len'])
        best_tier = 'tier1' if any(h['tier'] == 'tier1' for h in hsps) else 'tier2'
        aligned_reads.append({
            'read_id': read_id,
            'read_class': best_hsp['read_class'],
            'pident': best_hsp['pident'],
            'aln_len': best_hsp['aln_len'],
            'ref_offset': best_hsp['ref_offset'],
            'sseq': best_hsp['sseq'],
            'qseq': best_hsp['qseq'],
            'aligned_sseq': best_hsp['aligned_sseq'],
            'aligned_qseq': best_hsp['aligned_qseq'],
            'tier': best_tier,
            '_all_hsps': hsps,
        })

    return aligned_reads


def _targeted_blast_window(ref_seq, reads_db, het_dir, prefix,
                           classified=None, region_start=0, region_end=0,
                           bait_len=0):
    """Run targeted BLAST of reference window against reads database.

    Returns list of aligned read dicts with actual sequences.
    """
    import subprocess
    import tempfile

    query_path = os.path.join(het_dir, f"{prefix}_blast_query.fasta")
    with open(query_path, 'w') as fh:
        fh.write(f">query_{prefix}\n{ref_seq}\n")

    out_path = os.path.join(het_dir, f"{prefix}_blast_hits.txt")
    outfmt = '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore sseq qseq'

    # rc.3-P0.1: write BLAST hits directly via -out so stale hits from a prior
    # run (different ref under the same prefix) can never be reused. The reader
    # below always parses the freshly written file.
    cmd = [
        'blastn', '-query', query_path, '-db', reads_db,
        '-outfmt', outfmt, '-evalue', '1e-10',
        '-max_target_seqs', '500', '-num_threads', '2',
        '-dust', 'no', '-word_size', '11',
        '-out', out_path,
    ]
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        if result.returncode != 0:
            _write_blast_failure_log(
                het_dir, prefix, cmd, result.returncode, result.stderr)
            return []
    except (FileNotFoundError, subprocess.TimeoutExpired, Exception) as _exc:
        _write_blast_failure_log(het_dir, prefix, cmd, None, None, exc=_exc)
        return []

    # Read the freshly written BLAST hits, remove the transient query FASTA, then
    # delegate parse + tier + group to _parse_and_tier_aligned_reads (T-D2.5-survey
    # refactor: the same routine is reused by the cached-hits survey script).
    if os.path.isfile(out_path):
        with open(out_path) as fh:
            lines = fh.readlines()
    else:
        lines = []

    try:
        os.remove(query_path)
    except OSError:
        pass

    return _parse_and_tier_aligned_reads(
        lines, classified=classified,
        region_start=region_start, region_end=region_end)


def _binom_test_greater(k: int, n: int, p: float) -> float:
    """One-sided binomial test P(X >= k | n, p). scipy if available, else exact.

    Used by F1b to call a candidate variant when the dominant-alt count is
    significantly above the sequencing error floor epsilon.
    """
    if n <= 0:
        return 1.0
    k = max(0, min(k, n))
    try:
        from scipy.stats import binomtest as _bt
        return float(_bt(k, n, p, alternative='greater').pvalue)
    except Exception:
        pass
    try:
        from scipy.stats import binom as _binom
        # P(X >= k) = sf(k-1)
        return float(_binom.sf(k - 1, n, p))
    except Exception:
        pass
    # Pure-python exact upper tail via log-gamma (no scipy)
    import math
    p = min(max(p, 1e-12), 1.0 - 1e-12)
    total = 0.0
    logp, log1p = math.log(p), math.log1p(-p)
    for i in range(k, n + 1):
        log_c = (math.lgamma(n + 1) - math.lgamma(i + 1)
                 - math.lgamma(n - i + 1))
        total += math.exp(log_c + i * logp + (n - i) * log1p)
    return min(1.0, total)


def _fit_haplotype_mixture(read_alt, read_cov, read_ids=None):
    """fix5 F1b / fix6 F-L3-4: lightweight 2-component binomial mixture.

    Each read contributes (k=alt-allele count, n=variant sites it covers) across
    the candidate variant set. Component 0 = reference/assembly haplotype (low
    alt rate), component 1 = alternative haplotype (high alt rate). EM estimates
    the mixing weight pi (= alt_haplotype_freq), the two binomial rates, and a
    coherence score; deltaBIC (2-component vs 1-component) tests whether a second
    haplotype is real (Kass-Raftery). Methodology aligns with MQuad / vireoSNP.

    fix6 F-L3-4: additionally returns per-read responsibilities for persistence.

    Returns dict: alt_haplotype_freq, alt_coherence, delta_bic, n_haplotypes,
    n_phasing_reads, p0, p1, read_responsibilities (list of dicts).
    """
    import math
    ks = [float(k) for k in read_alt]
    ns = [float(n) for n in read_cov]
    _rids = read_ids or [f'read_{i}' for i in range(len(ks))]
    n_reads = len(ns)
    n_phasing = sum(1 for n in ns if n >= _HAP_MIN_READ_SITES)
    base = {'alt_haplotype_freq': 0.0, 'alt_coherence': 0.0,
            'delta_bic': 0.0, 'n_haplotypes': 1, 'n_phasing_reads': n_phasing,
            'p0': 0.0, 'p1': 0.0, 'read_responsibilities': []}
    sum_n = sum(ns)
    if n_reads < 2 or sum_n <= 0 or n_phasing < 2:
        return base

    def _ll_bern(k, n, p):
        p = min(max(p, 1e-6), 1.0 - 1e-6)
        return k * math.log(p) + (n - k) * math.log(1.0 - p)

    # 1-component model
    p_all = min(max(sum(ks) / sum_n, 1e-6), 1.0 - 1e-6)
    ll1 = sum(_ll_bern(k, n, p_all) for k, n in zip(ks, ns))

    # 2-component EM
    p0 = 0.02
    p1 = max(0.5, min(0.95, p_all * 2.0 if p_all > 0 else 0.5))
    pi = 0.3
    prev_ll = None
    for _ in range(200):
        # E-step responsibilities for component 1 (alt)
        resp = []
        ll2 = 0.0
        for k, n in zip(ks, ns):
            l1 = math.log(pi) + _ll_bern(k, n, p1)
            l0 = math.log(1.0 - pi) + _ll_bern(k, n, p0)
            m = max(l1, l0)
            denom = m + math.log(math.exp(l1 - m) + math.exp(l0 - m))
            r = math.exp(l1 - denom)
            resp.append(r)
            ll2 += denom
        # M-step
        sr = sum(resp)
        pi = min(max(sr / n_reads, 1e-4), 1.0 - 1e-4)
        num1 = sum(r * k for r, k in zip(resp, ks))
        den1 = sum(r * n for r, n in zip(resp, ns))
        num0 = sum((1 - r) * k for r, k in zip(resp, ks))
        den0 = sum((1 - r) * n for r, n in zip(resp, ns))
        if den1 > 0:
            p1 = min(max(num1 / den1, 1e-6), 1.0 - 1e-6)
        if den0 > 0:
            p0 = min(max(num0 / den0, 1e-6), 1.0 - 1e-6)
        if prev_ll is not None and abs(ll2 - prev_ll) < 1e-4:
            prev_ll = ll2
            break
        prev_ll = ll2

    ll2_final = prev_ll if prev_ll is not None else ll1

    # Orient so component 1 is the higher-rate (alternative) haplotype
    if p1 < p0:
        p0, p1 = p1, p0
        pi = 1.0 - pi
        resp = [1.0 - r for r in resp]

    # deltaBIC = BIC(1) - BIC(2); positive favours the 2-component model.
    # Binomial-coefficient terms cancel between models (same data), so omitted.
    k1, k2 = 1, 3
    bic1 = -2.0 * ll1 + k1 * math.log(max(n_reads, 2))
    bic2 = -2.0 * ll2_final + k2 * math.log(max(n_reads, 2))
    delta_bic = bic1 - bic2

    # Coherence = mean hard-assignment confidence (how cleanly reads split).
    coherence = (sum(max(r, 1.0 - r) for r in resp) / n_reads) if resp else 0.0

    real_second = (delta_bic >= _HAP_DELTABIC_MIN
                   and pi >= _HAP_MIN_ALT_FREQ
                   and (p1 - p0) >= 0.1)

    # fix6 F-L3-4: build per-read responsibilities for persistence
    _read_resp = []
    for idx in range(n_reads):
        alt_rate = ks[idx] / ns[idx] if ns[idx] > 0 else 0.0
        comp_label = 'ALT' if resp[idx] >= 0.5 else 'ASSEMBLY'
        _read_resp.append({
            'read_id': _rids[idx],
            'alt_count': int(ks[idx]),
            'n_sites': int(ns[idx]),
            'alt_rate': round(alt_rate, 4),
            'component_resp': round(resp[idx], 4),
            'component_label': comp_label,
        })

    return {
        'alt_haplotype_freq': round(pi, 4),
        'alt_coherence': round(coherence, 4),
        'delta_bic': round(delta_bic, 4),
        'n_haplotypes': 2 if real_second else 1,
        'n_phasing_reads': n_phasing,
        'p0': round(p0, 6),
        'p1': round(p1, 6),
        'read_responsibilities': _read_resp,
    }


def _compute_base_frequencies(ref_seq, aligned_reads, data_type=None):
    """Per-site compositional heterogeneity analysis (fix6 F-L3-5 terminology).

    Computes per-position base frequencies (*_base_freq.tsv) which represent
    **per-site compositional heterogeneity** — NOT haplotype reconstruction.

    When sufficient candidate variant sites are found (|V| >= 2), a lightweight
    2-component binomial mixture (`_fit_haplotype_mixture`) is invoked to test
    whether a coherent **cross-site phased haplotype mixture** exists. This is
    the **haplotype mixture analysis** step (fix5 F1b / fix6 F-L3-4).

    Returns dict with per_position data plus: n_consistent_variants (=|V|),
    n_variant_sites, alt_support_frac, alt_haplotype_freq, alt_coherence,
    delta_bic, n_haplotypes, single_site_max_alt_freq, median_base_freq_coverage,
    median_variant_cov, alt_consensus, _mix_result (fix6: full mixture result).
    """
    ref_len = len(ref_seq)
    _empty = {
        'n_consistent_variants': 0, 'n_variant_sites': 0,
        'alt_support_frac': 0.0, 'alt_haplotype_freq': 0.0,
        'alt_coherence': 0.0, 'delta_bic': 0.0, 'n_haplotypes': 1,
        'single_site_max_alt_freq': 0.0,
        'per_position': [], 'alt_consensus': '', 'n_total_reads': 0,
        'n_reads_assembly': 0, 'n_reads_alt': 0,
        'n_tier1': 0, 'n_tier2': 0,
        'median_variant_cov': 0.0, 'median_base_freq_coverage': 0.0,
    }
    if ref_len == 0 or not aligned_reads:
        return dict(_empty)

    epsilon = _epsilon_for_data_type(data_type)

    # D-701-7 (fix7.01 T-D2.5): the het verdict chain uses Tier1 reads only
    # (>=98% identity: R_FL/R_PL/R_SP/R_LOCAL). Tier2 (90-98%, recovery band) is
    # dominated by mis-recruited paralog/repeat reads at this identity band
    # (Amborella 12-region empirical check: 8/10 variant regions were pure Tier2
    # artefacts); it is kept ONLY as an observational count (n_tier2 below), never
    # feeding base composition / variant calling / mixture fitting. Both callers
    # (node-bait core het and path-bait junction het) benefit uniformly.
    verdict_reads = [r for r in aligned_reads if r.get('tier') == 'tier1']
    if not verdict_reads:
        # aligned_reads non-empty but ALL Tier2: return an empty verdict (treated
        # downstream as NO_DATA) while still recording the observed tier counts.
        _r = dict(_empty)
        _r['n_tier1'] = 0
        _r['n_tier2'] = sum(1 for r in aligned_reads if r.get('tier') == 'tier2')
        return _r

    base_counts = [{b: 0 for b in 'ATCGN'} for _ in range(ref_len)]
    total_coverage = [0] * ref_len

    # Iterate all HSPs per read for per-position coverage (de-dup via visited).
    # T-D2.5: iterate verdict_reads (Tier1-only) — not aligned_reads.
    for read in verdict_reads:
        all_hsps = read.get('_all_hsps', [read])
        visited_positions = set()
        for hsp in all_hsps:
            qseq = hsp.get('aligned_qseq', '')
            sseq = hsp.get('aligned_sseq', '')
            if not qseq or not sseq or len(qseq) != len(sseq):
                continue
            ref_pos = hsp.get('ref_offset', 0)
            for qi in range(len(qseq)):
                if ref_pos >= ref_len:
                    break
                qbase = qseq[qi].upper()
                sbase = sseq[qi].upper()
                if qbase == '-':
                    continue
                if 0 <= ref_pos < ref_len and sbase in 'ATCG':
                    if ref_pos not in visited_positions:
                        base_counts[ref_pos][sbase] += 1
                        total_coverage[ref_pos] += 1
                        visited_positions.add(ref_pos)
                ref_pos += 1

    per_position = []
    variant_positions = []          # candidate variant sites V (binomial test)
    variant_alt_base = {}           # pos -> dominant alt base
    alt_consensus_bases = list(ref_seq)
    single_site_max_alt_freq = 0.0

    for pos in range(ref_len):
        ref_base = ref_seq[pos].upper()
        counts = base_counts[pos]
        total = total_coverage[pos]
        if total == 0:
            per_position.append({
                'position': pos, 'ref_base': ref_base,
                'A': 0, 'T': 0, 'C': 0, 'G': 0,
                'dominant_alt': '', 'alt_consistency': 0.0
            })
            continue

        alt_bases = {b: c for b, c in counts.items()
                     if b != ref_base and b != 'N' and c > 0}
        if alt_bases:
            dominant_alt_base = max(alt_bases, key=alt_bases.get)
            n_dominant_alt = alt_bases[dominant_alt_base]
            alt_consistency = n_dominant_alt / total
        else:
            dominant_alt_base = ''
            n_dominant_alt = 0
            alt_consistency = 0.0

        per_position.append({
            'position': pos, 'ref_base': ref_base,
            'A': counts['A'], 'T': counts['T'], 'C': counts['C'], 'G': counts['G'],
            'dominant_alt': dominant_alt_base,
            'alt_consistency': round(alt_consistency, 4)
        })

        # F1b B1: binomial variant judgement vs error floor epsilon. Keep only a
        # minimal anti-single-read floor (n>=2 and k>=2); drop the cov>=5 gate.
        if dominant_alt_base and total >= 2 and n_dominant_alt >= 2:
            pval = _binom_test_greater(n_dominant_alt, total, epsilon)
            if pval < _VARIANT_ALPHA:
                variant_positions.append(pos)
                variant_alt_base[pos] = dominant_alt_base
                alt_consensus_bases[pos] = dominant_alt_base
                if alt_consistency > single_site_max_alt_freq:
                    single_site_max_alt_freq = alt_consistency

    n_variant_sites = len(variant_positions)
    alt_consensus = ''.join(alt_consensus_bases)

    # Build per-read AD/DP over the candidate variant set V (aggregating HSPs).
    n_reads_assembly = 0
    n_reads_alt = 0
    n_total = len(verdict_reads)   # T-D2.5: Tier1-only reads participating in verdict
    read_alt = []   # alt-allele count per read across V
    read_cov = []   # variant sites covered per read
    read_ids_for_mix = []  # fix6 F-L3-4: read IDs parallel to read_alt/read_cov

    if n_variant_sites > 0:
        _vset = set(variant_positions)
        # T-D2.5: iterate verdict_reads (Tier1-only) — not aligned_reads.
        for read in verdict_reads:
            all_hsps = read.get('_all_hsps', [read])
            per_pos_allele = {}
            for hsp in all_hsps:
                qseq = hsp.get('aligned_qseq', '')
                sseq = hsp.get('aligned_sseq', '')
                if not qseq or not sseq:
                    continue
                ref_pos = hsp.get('ref_offset', 0)
                for qi in range(len(qseq)):
                    if ref_pos >= ref_len:
                        break
                    if qseq[qi] == '-':
                        continue
                    if ref_pos in _vset and ref_pos not in per_pos_allele:
                        sbase = sseq[qi].upper() if qi < len(sseq) else 'N'
                        per_pos_allele[ref_pos] = sbase
                    ref_pos += 1
            if not per_pos_allele:
                continue
            cov = len(per_pos_allele)
            alt = sum(1 for p, b in per_pos_allele.items()
                      if b == variant_alt_base.get(p, ''))
            read_alt.append(alt)
            read_cov.append(cov)
            read_ids_for_mix.append(read.get('read_id', f'read_{len(read_ids_for_mix)}'))
            if alt > (cov - alt):
                n_reads_alt += 1
            else:
                n_reads_assembly += 1

    alt_support_frac = 0.0
    if n_reads_assembly + n_reads_alt > 0:
        alt_support_frac = n_reads_alt / (n_reads_assembly + n_reads_alt)

    # F1b B2: face->line haplotype mixture as the primary judgement.
    if n_variant_sites >= _HAP_MIN_VARIANT_SITES:
        mix = _fit_haplotype_mixture(read_alt, read_cov, read_ids=read_ids_for_mix)
    else:
        # |V| < 2: cannot phase; fall back to single-site dominant logic (the
        # caller caps the verdict at MODERATE). No deltaBIC evidence.
        mix = {'alt_haplotype_freq': round(single_site_max_alt_freq, 4),
               'alt_coherence': 0.0, 'delta_bic': 0.0,
               'n_haplotypes': 1, 'n_phasing_reads': 0,
               'p0': 0.0, 'p1': 0.0, 'read_responsibilities': []}

    n_tier1 = sum(1 for r in aligned_reads if r.get('tier') == 'tier1')
    n_tier2 = sum(1 for r in aligned_reads if r.get('tier') == 'tier2')
    variant_site_coverages = [total_coverage[p] for p in variant_positions] if variant_positions else []
    median_variant_cov = float(np.median(variant_site_coverages)) if variant_site_coverages else 0.0
    _covered = [c for c in total_coverage if c > 0]
    median_base_freq_coverage = float(np.median(_covered)) if _covered else 0.0

    return {
        'n_consistent_variants': n_variant_sites,
        'n_variant_sites': n_variant_sites,
        'alt_support_frac': round(alt_support_frac, 4),
        'alt_haplotype_freq': mix['alt_haplotype_freq'],
        'alt_coherence': mix['alt_coherence'],
        'delta_bic': mix['delta_bic'],
        'n_haplotypes': mix['n_haplotypes'],
        'single_site_max_alt_freq': round(single_site_max_alt_freq, 4),
        'per_position': per_position,
        'alt_consensus': alt_consensus if n_variant_sites > 0 else '',
        'n_total_reads': n_total,
        'n_reads_assembly': n_reads_assembly,
        'n_reads_alt': n_reads_alt,
        'n_tier1': n_tier1,
        'n_tier2': n_tier2,
        'median_variant_cov': median_variant_cov,
        'median_base_freq_coverage': median_base_freq_coverage,
        '_mix_result': mix,
    }


def _het_depth_abnormal(d2_verdict, depth_vmr):
    """Legacy helper: is the D2 depth context abnormal? Reuses existing D2 codes.

    fix6.9 T1/T12: no longer used by the descriptive L3 het verdict. Causal
    depth-signature reasoning (D2 zero/discontinuous) now lives in the L5
    classify_het (T12-E3), which keys on real D2 zero/discontinuity (NOT
    WARN_JUNCTION_GAP) — see node_diagnostics.classify_het.
    """
    if d2_verdict in ('WARN_ZERO_WINDOWS', 'WARN_LOW_COVERAGE_WINDOWS',
                      'WARN_DISCONTINUOUS', 'EDGE_DEPLETED',
                      'WARN_JUNCTION_GAP', 'WARN_DISCONTINUITY'):
        return True
    return False


def _classify_window_het_verdict(freq_result, d2_verdict='', depth_vmr=None,
                                 region_len=0):
    """fix6.9 T1: evidence-named het verdict (causation moved to L5).

    L3 het is a **descriptive** result-verdict (Results章), not a causal label.
    It only answers "is there a coherent alternative haplotype, and how frequent"
    — never *why* (misassembly / polymorphism / config). Three-tier vocabulary
    keyed on the effective alternative-haplotype frequency ``f``:

      - ``NO_ALT_HAPLOTYPE``    no coherent 2nd haplotype (= benign), median cov OK
      - ``ALT_HAPLOTYPE_MINOR`` 0.2 <= f < 0.5
      - ``ALT_HAPLOTYPE_MAJOR`` f >= 0.5

    ``f`` source (disambiguated downstream by ``n_variant_sites``):
      n_var >= 2 -> mixture weight pi (``alt_haplotype_freq``);
      n_var == 1 -> single-site degenerate (``single_site_max_alt_freq``).

    Thresholds unchanged (``_HAP_*``). Depth/D2 coupling (``_het_depth_abnormal``)
    and the dense-block test are REMOVED here — those are causal inputs the L5
    ``classify_het`` (T12) consumes, not part of the descriptive het verdict.
    Returns '' (undecided) when median coverage is inadequate so the caller can
    emit NO_DATA / NO_ALIGNED_READS.
    """
    delta_bic = freq_result.get('delta_bic', 0.0) or 0.0
    f = freq_result.get('alt_haplotype_freq', 0.0) or 0.0
    n_vsites = freq_result.get('n_variant_sites', 0) or 0
    median_cov = freq_result.get('median_base_freq_coverage', 0.0) or 0.0
    median_cov_ok = median_cov >= _HET_MIN_MEDIAN_COV_FOR_CALL

    coherent_second = (delta_bic >= _HAP_DELTABIC_MIN
                       and f >= _HAP_MIN_ALT_FREQ
                       and n_vsites >= _HAP_MIN_VARIANT_SITES)

    if coherent_second:
        # Effective frequency from the multi-site phased mixture weight.
        return 'ALT_HAPLOTYPE_MAJOR' if f >= 0.5 else 'ALT_HAPLOTYPE_MINOR'

    # Single-variant-site fallback (|V| == 1, cannot phase): use single-site freq.
    if 1 <= n_vsites < _HAP_MIN_VARIANT_SITES:
        ssf = freq_result.get('single_site_max_alt_freq', 0.0) or 0.0
        if ssf >= 0.5:
            return 'ALT_HAPLOTYPE_MAJOR' if median_cov_ok else ''
        if ssf >= _HAP_MIN_ALT_FREQ:
            return 'ALT_HAPLOTYPE_MINOR'

    # No coherent alternative haplotype: benign when coverage is adequate.
    return 'NO_ALT_HAPLOTYPE' if median_cov_ok else ''


def _het_warn_flag(het_verdict: str) -> bool:
    """fix6.9 T1: het_warn boolean (ALT_HAPLOTYPE_* -> True). Independent column;
    NOT a het_verdict suffix (keeps het_verdict a clean three-tier enum)."""
    return het_verdict in ('ALT_HAPLOTYPE_MINOR', 'ALT_HAPLOTYPE_MAJOR')


def _het_product_links(het_dir, output_dir, prefix):
    """fix6.1 (A11): relative hrefs (from assessment_report.html) to the het
    product files actually written for a region. The report lives one level
    above the L3 output_dir; necessary het products stay in
    L3/L3_heterogeneity/, so hrefs target that native location.
    Returns a list of (label, relative_href) for files that exist on disk."""
    _base = os.path.basename(os.path.normpath(output_dir)) or 'L3'
    links = []
    for label, suffix in (('base_freq', '_base_freq.tsv'),
                          ('haplotype_reads', '_haplotype_reads.tsv'),
                          ('haplotype_fit', '_haplotype_fit.tsv'),
                          ('alt_consensus', '_alt_consensus.fasta')):
        try:
            if os.path.exists(os.path.join(het_dir, f"{prefix}{suffix}")):
                links.append(
                    (label, f"{_base}/L3_heterogeneity/{prefix}{suffix}")
                )
        except OSError:
            continue
    return links


def _write_haplotype_fit_tsv(fit_path, reg_idx, mix_result, freq_result):
    """fix6.1 (A10 / F-L3-4): persist the 2-component binomial mixture fit
    parameters that drive the heterozygosity verdict, one row per problem region.

    Columns: region_id, p0, p1, pi (= alt_haplotype_freq), delta_bic, n_haplotypes,
    n_phasing_reads, alt_coherence, n_variant_sites. Appends if the file already
    exists (a bait may produce several regions)."""
    mix_result = mix_result or {}
    freq_result = freq_result or {}
    _header = ('region_id\tp0\tp1\tpi\tdelta_bic\tn_haplotypes\t'
               'n_phasing_reads\talt_coherence\tn_variant_sites\n')
    _exists = os.path.isfile(fit_path)
    with open(fit_path, 'a') as fh:
        if not _exists:
            fh.write(_header)
        fh.write(
            f"{reg_idx + 1}\t"
            f"{mix_result.get('p0', 0.0)}\t"
            f"{mix_result.get('p1', 0.0)}\t"
            f"{mix_result.get('alt_haplotype_freq', 0.0)}\t"
            f"{mix_result.get('delta_bic', 0.0)}\t"
            f"{mix_result.get('n_haplotypes', 1)}\t"
            f"{mix_result.get('n_phasing_reads', 0)}\t"
            f"{mix_result.get('alt_coherence', 0.0)}\t"
            f"{freq_result.get('n_variant_sites', 0)}\n")


def _write_base_freq_tsv(per_position, freq_path, ref_seq):
    """Write per-position base frequency TSV."""
    with open(freq_path, 'w') as fh:
        fh.write('position\tref_base\tA\tT\tC\tG\tdominant_alt\talt_consistency\n')
        for pp in per_position:
            fh.write(f"{pp['position']}\t{pp['ref_base']}\t"
                     f"{pp['A']}\t{pp['T']}\t{pp['C']}\t{pp['G']}\t"
                     f"{pp['dominant_alt']}\t{pp['alt_consistency']:.4f}\n")


def _write_read_fastas(aligned_reads, het_dir, prefix, bait_id, reg_idx, reg_start, reg_end):
    """Write R_FL and R_PL FASTA files with actual aligned sequences."""
    rfl_reads = [r for r in aligned_reads if r.get('read_class') == 'R_FL']
    rpl_reads = [r for r in aligned_reads if r.get('read_class') == 'R_PL']
    rsp_reads = [r for r in aligned_reads if r.get('read_class') == 'R_SP']
    rlocal_reads = [r for r in aligned_reads if r.get('read_class') == 'R_LOCAL']

    for label, reads in [('R_FL', rfl_reads), ('R_PL', rpl_reads),
                         ('R_SP', rsp_reads), ('R_LOCAL', rlocal_reads)]:
        if reads:
            fpath = os.path.join(het_dir, f"{prefix}_{label}.fasta")
            with open(fpath, 'w') as fh:
                for rd in reads:
                    seq = rd.get('sseq', '')
                    if seq:
                        fh.write(f">{rd['read_id']}|{bait_id}_r{reg_idx+1}:{reg_start}-{reg_end}|{label}\n")
                        fh.write(seq + '\n')



# ==============================================================================
# Main Assessment Pipeline
# ==============================================================================

def assess_node_continuity(
    gfa_sequences: Dict[str, str],
    gfa_links: List[Tuple],
    reads_db: str,
    read_lengths: Dict[str, int],
    output_dir: str,
    work_dir: str,
    boundary_size: int = DEFAULT_BOUNDARY_SIZE,
    threads: int = 4,
    blast_evidence_dir: Optional[str] = None,
    plots_dir: Optional[str] = None,
    data_type: Optional[str] = None,
    gene_coordinates_path: Optional[str] = None,
    component_gene_content_by_node: Optional[Dict[str, str]] = None,
    junction_margin: int = DEFAULT_JUNCTION_MARGIN,
    complete_mt_gene_counts: Optional[Dict[str, int]] = None,
    support_threshold_ratio: float = DEFAULT_SUPPORT_THRESHOLD_RATIO,
) -> Tuple[List[Dict], List[Dict], List[Dict], float, Dict]:
    """Main entry point for Node-Path Assessment (v4.3).

    Two-dimension framework:
        Dimension 1: Read Support (effective reads vs 20% graph median threshold)
        Dimension 2: Depth Continuity (VMR from effective-read depth)

    Returns:
        (node_rows, hub_summary, [], graph_median_depth, per_node_synthesis)
        — junction_rows list is empty (v4.3 compat); per_node_synthesis is the
        v1.2 per-node dossier map (node_id -> PerNodeSynthesis dict).
    """
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(work_dir, exist_ok=True)

    # Compute N50 read length
    if read_lengths:
        lengths_arr = sorted(read_lengths.values(), reverse=True)
        total_bases = sum(lengths_arr)
        cumsum = 0
        n50_read_len = lengths_arr[0]
        for l in lengths_arr:
            cumsum += l
            if cumsum >= total_bases / 2:
                n50_read_len = l
                break
    else:
        n50_read_len = 15000

    _l3_info(f"  Read N50: {n50_read_len:,} bp")
    _l3_info(f"  min_pident={get_min_pident(data_type):.1f}% (data_type={data_type or 'hifi'})")

    # L-A4: graph_topology is isolated/dangling only. Do not label nodes
    # OFF-MAIN from a largest-bp main CC. Native L5 OFF_MAIN codes stay until L-D.
    _junction_margin = junction_margin
    _l3_info(f"  Junction margin: {_junction_margin} bp (fix6.4)")

    # Step 1: Classify nodes
    node_info = classify_nodes(gfa_sequences, gfa_links)
    type_counts = defaultdict(int)
    for info in node_info.values():
        type_counts[info['type']] += 1
    _l3_info(
        f"  Node classification: "
        + ", ".join(f"{t}={c}" for t, c in sorted(type_counts.items()))
    )

    # fix6.5: simple↔simple input contract check (§3.6)
    _simple_simple_warned = set()
    for _nid, _ninfo in node_info.items():
        if _ninfo['type'] != 'simple':
            continue
        for _nbr, _nbr_orient in (_ninfo.get('left_neighbors', [])
                                   + _ninfo.get('right_neighbors', [])):
            _nbr_info = node_info.get(_nbr, {})
            if _nbr_info.get('type') == 'simple':
                _pair = tuple(sorted([_nid, _nbr]))
                if _pair not in _simple_simple_warned:
                    _simple_simple_warned.add(_pair)
                    logging.warning(
                        f"  INPUT CONTRACT: simple\u2194simple adjacency detected: "
                        f"{_nid} \u2194 {_nbr}. Consider bandage linear merge before assess.")

    # Step 2: Generate assessment units
    units = generate_assessment_units(
        gfa_sequences, node_info,
        boundary_size=boundary_size,
        n50_read_len=n50_read_len,
    )

    # Step 3: BLAST and classify reads for each unit
    node_rows = []
    for i, unit in enumerate(units):
        uid = unit['unit_id']
        bait_mode_v43 = _bait_mode_v43(unit['bait_mode'])
        _l3_info(f"  [{i+1}/{len(units)}] Assessing unit: {uid} "
                     f"(type={bait_mode_v43}, "
                     f"bait_len={len(unit['bait_seq'])})")

        unit_work_dir = os.path.join(work_dir, uid)

        blast_file = blastn_bait_vs_reads(
            bait_seq=unit['bait_seq'],
            bait_id=uid,
            reads_db=reads_db,
            work_dir=unit_work_dir,
            min_identity=90.0,
            threads=threads,
            blast_evidence_dir=blast_evidence_dir,
        )

        if blast_file is None:
            logging.warning(f"    BLAST failed for {uid}; marking as FAIL")
            node_rows.append(_empty_row(unit))
            continue

        # Parse and classify
        classified_reads = parse_blast_hits(blast_file, len(unit['bait_seq']), read_lengths,
                                            data_type=data_type)
        counts = compute_read_counts(classified_reads)
        unit['_counts'] = counts
        unit['_classified_reads'] = classified_reads

        # Record read IDs for downstream analysis
        read_ids_dir = os.path.join(output_dir, 'read_ids')
        os.makedirs(read_ids_dir, exist_ok=True)
        r_fl_ids = [r['read_id'] for r in classified_reads
                     if r.get('r_fl') and r.get('classification') != 'below_threshold']
        r_sp_ids = [r['read_id'] for r in classified_reads
                     if r.get('r_sp') and r.get('classification') != 'below_threshold']
        with open(os.path.join(read_ids_dir, f'{uid}_R_FL.txt'), 'w') as f_fl:
            f_fl.write('\n'.join(r_fl_ids) + '\n' if r_fl_ids else '')
        with open(os.path.join(read_ids_dir, f'{uid}_R_SP.txt'), 'w') as f_sp:
            f_sp.write('\n'.join(r_sp_ids) + '\n' if r_sp_ids else '')

        bait_len = len(unit['bait_seq'])
        too_long = unit.get('bait_too_long_for_spanning', False)

        # Depth from effective (support) reads only
        depth = compute_support_depth(
            classified_reads, bait_len,
            bait_mode=bait_mode_v43,
            bait_too_long_for_spanning=too_long,
        )
        unit['_support_depth'] = depth
        unit['_support_depth_fl'] = compute_layered_depth(classified_reads, bait_len, 'r_fl')
        unit['_support_depth_sp'] = compute_layered_depth(classified_reads, bait_len, 'r_sp')
        unit['_support_depth_total'] = compute_layered_depth(classified_reads, bait_len, None)
        _jz = _junction_zones_for_unit(unit, junction_margin=_junction_margin) \
              if unit.get('bait_mode') != 'node' else (None, None)
        depth_stats = compute_depth_stats(
            depth, unit['bait_layout'],
            junction_zones=_jz if any(_jz) else None)

        # Depth plot (edge_ratio only; composite SVG written post-synthesis)
        if plots_dir:
            _jz_plot = (_junction_zones_for_unit(unit, junction_margin=_junction_margin)
                        if unit.get('bait_mode') != 'node' else None)
            _plot_ok, _edge_ratio = plot_unit_depth(
                unit_id=uid,
                depth=depth,
                layout=unit['bait_layout'],
                output_png=os.path.join(plots_dir, f"{uid}.svg"),
                classified_reads=classified_reads,
                bait_len=bait_len,
                bait_mode=bait_mode_v43,
                bait_too_long=too_long,
                n50_read_len=n50_read_len,
                junction_zones=_jz_plot,
                save_figure=False,
            )
            if _edge_ratio is not None:
                unit['_edge_ratio'] = _edge_ratio

        # Dimension 2: Depth Continuity (uses effective-read depth)
        _unit_edge_ratio = unit.get('_edge_ratio', None)
        test_c = test_c_continuity(depth_stats, edge_ratio=_unit_edge_ratio,
                                   bait_length=bait_len,
                                   n50_read_len=n50_read_len)

        # Retain pident stats for debugging (not used in grading)
        test_a = test_a_fidelity(classified_reads)

        unit['_depth_stats'] = depth_stats
        unit['_test_a'] = test_a
        unit['_test_c'] = test_c

    # Step 4: Compute graph median depth (gene-guided with log-gap fallback)
    graph_median_depth, depth_cluster_labels = compute_mt_cluster_depth(
        units, node_info, output_dir=output_dir,
        gene_coordinates_path=gene_coordinates_path,
        complete_mt_gene_counts=complete_mt_gene_counts,
        component_gene_content_by_node=component_gene_content_by_node,
        support_threshold_ratio=support_threshold_ratio)
    depth_threshold = compute_support_threshold(
        graph_median_depth, support_threshold_ratio)

    if graph_median_depth > 0:
        _l3_info(f"  graph_median_depth = {graph_median_depth:.1f}x")
        _l3_info(
            "  support_threshold_ratio=%s graph_median_depth=%s support_threshold=%s",
            support_threshold_ratio, graph_median_depth, depth_threshold,
        )

    # Step 5: Compute Dimension 1 (Read Support) verdicts and final grades
    for unit in units:
        counts = unit.get('_counts', {})
        too_long = unit.get('bait_too_long_for_spanning', False)
        bait_mode_v43 = _bait_mode_v43(unit['bait_mode'])

        # Determine effective read count: use max(R_FL, R_SP)
        n_fl = counts.get('n_R_FL', 0)
        n_sp = counts.get('n_R_SP', 0)
        n_support = max(n_fl, n_sp)
        support_type = 'R_FL' if n_fl >= n_sp else 'R_SP'

        if n_support >= depth_threshold:
            verdict_support = 'PASS_SUPPORT'
        elif n_support >= 1:
            verdict_support = 'WARN_LOW_SUPPORT'
        else:
            verdict_support = 'WARN_NO_SUPPORT'

        # fix6.10 610-T-B (M4): the D1 support FACT is NO LONGER overwritten by
        # topology. ``verdict_support`` keeps the read-support fact verbatim
        # (PASS_SUPPORT / WARN_LOW_SUPPORT / WARN_NO_SUPPORT); the topology code
        # moves to an independent ``graph_topology`` column.
        # L-A4: isolated / dangling only. Do not emit off_main / MAIN.
        unit_type = unit.get('unit_type', '')
        _is_node_bait = unit.get('bait_mode') == 'node'
        _nid = unit.get('node_id', '')
        if unit_type == 'isolated':
            graph_topology = 'isolated'
        elif unit_type == 'dangling':
            graph_topology = 'dangling'
        elif (_is_node_bait
              and node_info.get(_nid, {}).get('has_hanging_port')):
            # fix6.1 (L3-H6): single-end fork tip (e.g. l=0,r=2).
            graph_topology = 'dangling'
        else:
            graph_topology = ''

        unit['_support_type'] = support_type
        unit['_n_support'] = n_support
        unit['_depth_threshold'] = depth_threshold
        unit['_verdict_support'] = verdict_support
        unit['_graph_topology'] = graph_topology

        verdicts = {
            'verdict_support': verdict_support,
            'verdict_continuity': unit.get('_test_c', {}).get('verdict_continuity', 'NA'),
        }
        grade = compute_continuity_grade(verdicts)

        depth_stats = unit.get('_depth_stats', {})
        test_a = unit.get('_test_a', {})

        diag_codes = []
        # 610-T-B: topology diag codes now derive from graph_topology; the support
        # fact (previously masked by the override) surfaces independently so a
        # dangling/isolated node can carry BOTH a topology code and a support code.
        if graph_topology == 'isolated':
            diag_codes.append('ISOLATED_NODE')
        elif graph_topology == 'dangling':
            diag_codes.append('DANGLING_NODE')
        if 'FAIL' in verdict_support:
            diag_codes.append('SUPPORT_FAIL')
        elif 'WARN' in verdict_support:
            diag_codes.append('SUPPORT_WARN')
        if 'FAIL' in verdicts.get('verdict_continuity', ''):
            diag_codes.append('CONTINUITY_FAIL')
        elif 'WARN' in verdicts.get('verdict_continuity', ''):
            diag_codes.append('CONTINUITY_WARN')

        row = {
            'unit_id': unit['unit_id'],
            'unit_type': unit['unit_type'],
            'bait_mode': bait_mode_v43,
            'node_id': unit.get('node_id') or unit.get('core_node', ''),
            'node_length': len(gfa_sequences.get(unit.get('node_id') or unit.get('core_node', ''), '')),
            'upstream_context': _format_context(unit.get('upstream')),
            'downstream_context': _format_context(unit.get('downstream')),
            'bait_total_length': len(unit.get('bait_seq', '')),
            'bait_too_long_for_spanning': unit.get('bait_too_long_for_spanning', False),
            'n_R_FL': counts.get('n_R_FL', 0),
            'n_R_SP': counts.get('n_R_SP', 0),
            'support_type': support_type,
            'n_support': n_support,
            'support_threshold': depth_threshold,
            'support_threshold_ratio': support_threshold_ratio,
            'verdict_support': verdict_support,
            'graph_topology': graph_topology,
            'node_mean_depth': depth_stats.get('node_mean_depth', 0),
            'node_depth_sd': depth_stats.get('node_depth_sd', 0),
            'upstream_anchor_depth': depth_stats.get('upstream_anchor_depth'),
            'downstream_anchor_depth': depth_stats.get('downstream_anchor_depth'),
            'node_coverage_pct': depth_stats.get('node_coverage_pct', 0),
            'node_min_window_depth': depth_stats.get('node_min_window_depth', 0),
            'pident_median': test_a.get('pident_median'),
            'high_pident_frac': test_a.get('high_pident_frac'),
            'depth_vmr': depth_stats.get('depth_vmr'),
            'zero_window_frac': depth_stats.get('zero_window_frac'),
            'zero_window_count': depth_stats.get('zero_window_count', 0),
            'zero_window_count_U': depth_stats.get('zero_window_count_U', 0),
            'zero_window_count_H': depth_stats.get('zero_window_count_H', 0),
            'zero_window_count_D': depth_stats.get('zero_window_count_D', 0),
            'zero_window_source_nodes': _derive_zero_window_sources(
                unit, depth_stats),
            'n_windows': depth_stats.get('n_windows', 0),
            'window_mean_depth': depth_stats.get('window_mean_depth', 0),
            'window_depth_sd': depth_stats.get('window_depth_sd', 0),
            'max_window_depth': depth_stats.get('max_window_depth', 0),
            'low_window_count': 0,
            'edge_ratio': unit.get('_edge_ratio'),
            **unit.get('_test_c', {}),
            'continuity_grade': grade,
            'diag_codes': ';'.join(diag_codes) if diag_codes else '',
            'depth_cluster': depth_cluster_labels.get(unit['unit_id'], 'MT'),
        }

        # Add WARN_DEPTH_HIGH / WARN_DEPTH_LOW flags from depth clustering (B4)
        _dc = row['depth_cluster']
        if _dc == 'HIGH':
            row['diag_codes'] = (row['diag_codes'] + ';WARN_DEPTH_HIGH'
                                 if row['diag_codes'] else 'WARN_DEPTH_HIGH')
        elif _dc == 'LOW':
            row['diag_codes'] = (row['diag_codes'] + ';WARN_DEPTH_LOW'
                                 if row['diag_codes'] else 'WARN_DEPTH_LOW')

        node_rows.append(row)

    # Step 5b: Compute depth_ratio_to_median and flag anomalies
    for row in node_rows:
        if graph_median_depth > 0 and row.get('node_mean_depth', 0) > 0:
            ratio = row['node_mean_depth'] / graph_median_depth
            row['depth_ratio_to_median'] = ratio
            if ratio > 1.5:
                row['depth_flag'] = 'HIGH_DEPTH'
                if row.get('diag_codes'):
                    row['diag_codes'] += ';HIGH_DEPTH'
                else:
                    row['diag_codes'] = 'HIGH_DEPTH'
            elif ratio < 0.5:
                row['depth_flag'] = 'LOW_DEPTH'
                if row.get('diag_codes'):
                    row['diag_codes'] += ';LOW_DEPTH'
                else:
                    row['diag_codes'] = 'LOW_DEPTH'
            else:
                row['depth_flag'] = 'NORMAL'
        else:
            row['depth_ratio_to_median'] = None
            row['depth_flag'] = 'NA'

    # Step 5b+: Core-zone window counts (v1.3 display only — does NOT affect D2 verdict)
    for row_idx, unit in enumerate(units):
        if row_idx >= len(node_rows):
            break
        row = node_rows[row_idx]
        if row.get('bait_mode') == 'node':
            depth_arr = unit.get('_support_depth')
            if depth_arr is not None and len(depth_arr) > 0:
                zc, lc = _node_core_window_counts(np.asarray(depth_arr))
                row['zero_window_count_core'] = zc
                row['low_window_count_core'] = lc
            else:
                row['zero_window_count_core'] = 0
                row['low_window_count_core'] = 0
        else:
            row['zero_window_count_core'] = ''
            row['low_window_count_core'] = ''

    # Step 5c: Compute low window counts + low_window_frac (fix6: PASS_ELEVATED removed)
    # fix6.6 F2: node bait uses core-only windows for D2 verdict.
    for row_idx, unit in enumerate(units):
        if row_idx >= len(node_rows):
            break
        row = node_rows[row_idx]
        depth_arr = unit.get('_support_depth')
        if depth_arr is not None and len(depth_arr) > 0:
            is_node_bait = unit.get('bait_mode') == 'node'
            if is_node_bait:
                # fix6.6 F2: core-only D2 for node bait
                _core_idx, _taper_idx, _core_wins, _core_flags = \
                    _node_core_window_mask(np.asarray(depth_arr))
                if not _core_idx and _core_wins:
                    # Taper swallowed all windows — INSUFFICIENT_CORE
                    row['verdict_continuity'] = 'WARN_INSUFFICIENT_CORE'
                    row['continuity_grade'] = 'WARN'
                    row['low_window_count'] = 0
                    row['low_window_frac'] = 0.0
                    _dc = row.get('diag_codes', '')
                    _dc = (_dc + ';INSUFFICIENT_CORE') if _dc else 'INSUFFICIENT_CORE'
                    row['diag_codes'] = _dc
                    continue
                support_mean = float(np.mean(depth_arr)) if len(depth_arr) > 0 else 0.0
                low_thresh = support_mean * LOW_DEPTH_FRAC
                core_low = sum(1 for i in _core_idx if _core_flags[i] == 'low')
                core_zero = sum(1 for i in _core_idx if _core_flags[i] == 'zero')
                n_core = len(_core_idx)
                row['low_window_count'] = core_low
                row['low_window_frac'] = round(core_low / n_core, 4) if n_core > 0 else 0.0

                # fix6.6 F2: D2 override uses core counts
                cur_verdict = row.get('verdict_continuity', '')
                het_v = row.get('het_verdict', '')
                if core_zero > 0 and cur_verdict == 'PASS_CONTINUOUS':
                    row['verdict_continuity'] = 'WARN_ZERO_WINDOWS'
                    row['continuity_grade'] = compute_continuity_grade({
                        'verdict_support': row['verdict_support'],
                        'verdict_continuity': 'WARN_ZERO_WINDOWS',
                    })
                    _dc = row.get('diag_codes', '')
                    _dc = (_dc + ';CONTINUITY_WARN') if _dc else 'CONTINUITY_WARN'
                    row['diag_codes'] = _dc
                elif (core_low > 0 and core_zero == 0
                        and cur_verdict == 'PASS_CONTINUOUS'
                        and het_v in ('NO_DATA', 'NO_ALIGNED_READS', '')):
                    row['verdict_continuity'] = 'WARN_LOW_COVERAGE_WINDOWS'
                    row['continuity_grade'] = compute_continuity_grade({
                        'verdict_support': row['verdict_support'],
                        'verdict_continuity': 'WARN_LOW_COVERAGE_WINDOWS',
                    })
                    _dc = row.get('diag_codes', '')
                    _dc = (_dc + ';CONTINUITY_WARN') if _dc else 'CONTINUITY_WARN'
                    row['diag_codes'] = _dc
                elif core_zero == 0 and core_low == 0:
                    # Core is clean — override any full-bait WARN back to PASS
                    if cur_verdict in ('WARN_ZERO_WINDOWS', 'WARN_LOW_COVERAGE_WINDOWS'):
                        row['verdict_continuity'] = 'PASS_CONTINUOUS'
                        row['continuity_grade'] = compute_continuity_grade({
                            'verdict_support': row['verdict_support'],
                            'verdict_continuity': 'PASS_CONTINUOUS',
                        })

                # Also update zero counts to core-only
                row['zero_window_count'] = core_zero
                row['zero_window_frac'] = round(core_zero / n_core, 4) if n_core > 0 else 0.0
            else:
                # Non-node bait: existing junction-zone logic unchanged
                _jz5 = _junction_zones_for_unit(unit, junction_margin=_junction_margin)
                win_intervals = _make_windows(len(depth_arr))
                if any(_jz5):
                    win_intervals = [(ws, we) for ws, we in win_intervals
                                     if _window_in_zone(ws, we, _jz5[0], _jz5[1])]
                win_depths = [float(np.mean(depth_arr[ws:we])) for ws, we in win_intervals]
                support_mean = float(np.mean(depth_arr)) if len(depth_arr) > 0 else 0.0
                low_thresh = support_mean * LOW_DEPTH_FRAC
                low_count = sum(1 for wd in win_depths if 0 < wd < low_thresh)
                n_total_wins = len(win_depths)
                row['low_window_count'] = low_count
                row['low_window_frac'] = round(low_count / n_total_wins, 4) if n_total_wins > 0 else 0.0
                zero_win_frac = row.get('zero_window_frac', 0) or 0
                cur_verdict = row.get('verdict_continuity', '')
                het_v = row.get('het_verdict', '')
                if (low_count > 0 and zero_win_frac == 0
                        and cur_verdict == 'PASS_CONTINUOUS'
                        and het_v in ('NO_DATA', 'NO_ALIGNED_READS', '')):
                    row['verdict_continuity'] = 'WARN_LOW_COVERAGE_WINDOWS'
                    row['continuity_grade'] = compute_continuity_grade({
                        'verdict_support': row['verdict_support'],
                        'verdict_continuity': 'WARN_LOW_COVERAGE_WINDOWS',
                    })
                    _dc = row.get('diag_codes', '')
                    _dc = (_dc + ';CONTINUITY_WARN') if _dc else 'CONTINUITY_WARN'
                    row['diag_codes'] = _dc

    # Step 5d: BSE (fix6.5 — SFM + junction rollup + Phase B1 verdict map)
    from . import bse_continuity as _bse
    _bse_results = _bse.run_bse_all_units(
        units=units,
        depth_threshold=depth_threshold,
        gfa_sequences=gfa_sequences,
        n50_read_len=n50_read_len,
    )
    _bse_eligible = [r for r in _bse_results if r is not None]
    _bse.write_l3_spanning_frontier_tsv(
        _bse_eligible,
        os.path.join(output_dir, 'L3_spanning_frontier.tsv'))
    _junction_rows = _bse.compute_junction_rollup(_bse_eligible, node_info)
    _bse.write_l3_junction_continuity_tsv(
        _junction_rows,
        os.path.join(output_dir, 'L3_junction_continuity.tsv'))

    # B1: map BSE continuity onto eligible path/loop rows only
    for row_idx, unit in enumerate(units):
        if row_idx >= len(node_rows):
            break
        _bse_row = _bse_results[row_idx]
        if _bse_row is None:
            continue
        _bse.apply_bse_verdict_to_node_row(node_rows[row_idx], _bse_row)
        node_rows[row_idx]['continuity_grade'] = compute_continuity_grade({
            'verdict_support': node_rows[row_idx].get('verdict_support', ''),
            'verdict_continuity': node_rows[row_idx].get('verdict_continuity', ''),
        })
    _bse.annotate_node_bait_bse_adjacency(node_rows, _bse_eligible)

    # B3 (r4-3): seam-bridged vouching for Simple node terminal windows
    _bse.vouch_simple_terminal_windows(node_rows, _bse_eligible, node_info)

    # B2: composite depth plots deferred until per_node_synthesis is built (fix6.5 L3 viz v1.2 P1-4)

    # Step 6: keep the hub_summary return contract for assess_graph callers.
    # L3_path_junction is the product reader; do not write hub_path_summary.tsv.
    hub_summary = _build_hub_path_summary(units, node_rows)

    # Per-bait continuous scores (must be computed BEFORE TSV write)
    for _idx, _r in enumerate(node_rows, 1):
        _r['bait_id'] = f'#{_idx}'
        # rc.3-P1 (1(1)): Support Ratio now reports node mean depth / threshold
        # instead of spanning-read-count / threshold. The raw spanning count
        # scales with bait length and sequencing yield, so it was not
        # comparable across baits; mean depth normalises that and reads as
        # "how many times the minimum-depth threshold is met". The PASS/WARN
        # verdict_support is unchanged (still keyed on the spanning read count).
        _r['support_ratio'] = (
            round(_r.get('node_mean_depth', 0) / _r['support_threshold'], 4)
            if _r.get('support_threshold', 0) > 0 else 0.0)
        zwf = _r.get('zero_window_frac') or 0.0
        lwf = _r.get('low_window_frac') or 0.0
        _r['continuity_score'] = round(max(0.0, 1.0 - zwf - 0.5 * lwf), 4)

    # Write outputs (P4-1: node_continuity.tsv removed, use L3_read_support + L3_depth_continuity)
    # fix5 F8: L3_depth_continuity.tsv is deferred until after het analysis +
    # reconcile so the table can carry the Het Verdict + L3 Verdict (rollup)
    # columns in processing order (descriptive -> Continuity -> Het -> L3 Verdict).
    _write_read_support_tsv(node_rows, os.path.join(output_dir, 'L3_read_support.tsv'))

    # Write window-level details for D2 diagnostic
    _write_d2_window_details(
        units, graph_median_depth,
        os.path.join(output_dir, 'D2_window_details.tsv'),
        junction_margin=_junction_margin)

    # Window-level heterogeneity assessment (HiFi only)
    het_results = _analyze_window_heterogeneity(
        units, node_rows, gfa_sequences, output_dir,
        data_type=data_type, reads_db=reads_db,
        junction_margin=_junction_margin)

    # Inject het_verdict into node_rows for L5 diagnostic consumption
    if het_results:
        for r in node_rows:
            uid = r.get('unit_id', '')
            if uid in het_results:
                r['het_verdict'] = het_results[uid].get('het_verdict', '')
                r['het_n_consistent_variants'] = het_results[uid].get('n_consistent_variants', 0)
                r['het_alt_support_frac'] = het_results[uid].get('alt_support_frac', 0.0)
                r['het_regions'] = het_results[uid].get('regions', [])
                r['het_region_source_nodes'] = het_results[uid].get(
                    'het_region_source_nodes', [])
                # fix6.9 T2/T12: node-level het frequency evidence for Table 1
                # (Het + n_var) and L5 classify_het (alt_coherence E4).
                r['het_warn'] = het_results[uid].get('het_warn', False)
                r['alt_haplotype_freq'] = het_results[uid].get('alt_haplotype_freq', 0.0)
                r['n_variant_sites'] = het_results[uid].get('n_variant_sites', 0)
                r['alt_coherence'] = het_results[uid].get('alt_coherence', 0.0)
                r['single_site_max_alt_freq'] = het_results[uid].get('single_site_max_alt_freq', 0.0)

    # fix5 F8: reconcile model (D2 verdict_continuity) vs alignment (het_verdict)
    # into the rollup `l3_verdict`. When reads are present the alignment het
    # verdict is senior (F7: boundary benign judgement is now delivered by the
    # alignment het=CONSISTENT, not by the dome model); otherwise the D2 model
    # verdict carries (with D1 as a final fallback).
    for r in node_rows:
        d1_verdict = r.get('verdict_support', '')
        d2_verdict = r.get('verdict_continuity', '')
        het_v = r.get('het_verdict', '')
        if not het_v or het_v in ('NO_DATA', 'NO_ALIGNED_READS', ''):
            r['evidence_final'] = 'model'
            r['l3_verdict'] = d2_verdict or d1_verdict
        elif _het_applies_to_bait(r, het_v):
            r['evidence_final'] = 'alignment'
            r['l3_verdict'] = het_v
        else:
            # fix6.3 F2: het localized to another layout segment — bait cites only.
            r['evidence_final'] = 'alignment_localized'
            r['l3_verdict'] = d2_verdict or d1_verdict

    # fix6 F-L3-1: het-driven continuity_grade (capped at WARN).
    # After reconcile, use l3_verdict (het senior) to recalculate continuity_grade.
    # fix6.9 T1: evidence-named het verdict -> continuity_grade contribution.
    # ALT_HAPLOTYPE_* keep the "worth noting" WARN (= het_warn=true); the benign
    # NO_ALT_HAPLOTYPE is grade-neutral (PASS). Causation stays in L5.
    _L3V_TO_GRADE = {
        'ALT_HAPLOTYPE_MAJOR': 'WARN',
        'ALT_HAPLOTYPE_MINOR': 'WARN',
        'NO_ALT_HAPLOTYPE': 'PASS',
    }
    for row in node_rows:
        l3v = row.get('l3_verdict', '')
        het_grade = _L3V_TO_GRADE.get(l3v)
        if het_grade is not None:
            row['continuity_grade'] = het_grade
            if het_grade == 'WARN' and 'HET_WARN' not in row.get('diag_codes', ''):
                dc = row.get('diag_codes', '')
                row['diag_codes'] = (dc + ';HET_WARN') if dc else 'HET_WARN'
        # else: l3v is NO_DATA/empty/D2-model -> keep existing grade from compute_continuity_grade

    # fix6.10 T-H-A′: structural topology axis — isolated/dangling node bait
    # rows must carry continuity_grade=WARN regardless of D1/D2/het outcomes.
    # This MUST run AFTER het reconcile (above) so it is not overwritten by
    # _L3V_TO_GRADE. L-A4: do not elevate a MAIN/OFF-MAIN proxy.
    # Equivalent to T-H-A for the row-level grade (Table 1 Grade column).
    for row in node_rows:
        if row.get('bait_mode') != 'node':
            continue
        if (row.get('graph_topology', '') in ('isolated', 'dangling')
                and row.get('continuity_grade', 'PASS') == 'PASS'):
            row['continuity_grade'] = 'WARN'

    # fix6.5 L3 viz v1.1/v1.2: synthesis — rollup + path_class + per-node model
    from . import l3_synthesis as _synth
    _path_class_map = _synth.build_path_class_map(_bse_eligible, _junction_rows)
    _synth.annotate_node_rows(
        node_rows, _junction_rows, _bse_eligible, _path_class_map)
    node_rows = _synth.sort_node_rows(node_rows)

    _per_node_synthesis = _synth.build_per_node_synthesis(
        node_rows, _junction_rows, _bse_eligible,
        het_rows=het_results if het_results else None,
        plots_dir=plots_dir,
    )
    _synthesis_rows = [
        _synth.per_node_to_synthesis_row(_per_node_synthesis[nid])
        for nid in sorted(_per_node_synthesis.keys(),
                          key=_synth.natural_node_id_key)
    ]
    _synth.write_l3_graph_synthesis_tsv(
        _synthesis_rows,
        os.path.join(output_dir, 'L3_graph_synthesis.tsv'))
    _synth.write_l3_node_interior_tsv(
        _per_node_synthesis,
        os.path.join(output_dir, 'L3_node_interior.tsv'))
    _synth.write_l3_path_junction_tsv(
        _per_node_synthesis, _junction_rows,
        os.path.join(output_dir, 'L3_path_junction.tsv'))

    if plots_dir and _per_node_synthesis:
        from . import l3_depth_composite as _l3dc
        _units_by_uid = {u['unit_id']: u for u in units}
        _bse_by_uid: Dict[str, Dict] = {}
        for _ui, _u in enumerate(units):
            if _bse_results[_ui]:
                _bse_by_uid[_u['unit_id']] = _bse_results[_ui]
        _l3dc.plot_all_composite_depths(
            _per_node_synthesis, _units_by_uid, _bse_by_uid, plots_dir,
            depth_threshold=depth_threshold,
        )

    # fix5 F8: now that het_verdict + l3_verdict are populated, write the
    # depth-continuity table with the reordered columns.
    _write_depth_continuity_tsv(node_rows, os.path.join(output_dir, 'L3_depth_continuity.tsv'))

    # fix6.4 Phase2 T4-c: thin main-panel TSV + per-bait metrics JSON (dual-write)
    _write_l3_assessment_tsv(node_rows, os.path.join(output_dir, 'L3_assessment.tsv'))
    _write_l3_bait_metrics_json(
        node_rows, units,
        os.path.join(output_dir, 'l3_bait_metrics.json'),
        junction_margin=_junction_margin)

    # Consolidate read_ids/ into 2 summary files: R_FL_read_ids.tsv and R_SP_read_ids.tsv
    read_ids_dir = os.path.join(output_dir, 'read_ids')
    _write_consolidated_read_ids(read_ids_dir, output_dir)

    import json as _json

    # Per-graph aggregates (fix6: n_fail removed — L3 only produces PASS/WARN)
    _n_units = len(node_rows)
    _n_pass = sum(1 for r in node_rows if r.get('continuity_grade') == 'PASS')
    _n_warn = sum(1 for r in node_rows if r.get('continuity_grade') == 'WARN')
    _mean_sr = (sum(r.get('support_ratio', 0) for r in node_rows) / _n_units
                if _n_units > 0 else 0.0)
    _mean_cs = (sum(r.get('continuity_score', 0) for r in node_rows) / _n_units
                if _n_units > 0 else 0.0)
    _total_len = sum(r.get('bait_total_length', 0) for r in node_rows)
    _pass_len = sum(r.get('bait_total_length', 0) for r in node_rows
                    if r.get('continuity_grade') == 'PASS')

    _l3_json = {
        'junction_margin_inner': _junction_margin,
        'boundary_size': boundary_size,
        'n50_read_len': n50_read_len,
        'graph_median_depth': graph_median_depth,
        'support_threshold': depth_threshold,
        'support_threshold_ratio': support_threshold_ratio,
        'n_units': _n_units,
        'n_pass': _n_pass,
        'n_warn': _n_warn,
        'mean_support_ratio': round(_mean_sr, 4),
        'mean_continuity_score': round(_mean_cs, 4),
        'total_assessed_length_bp': _total_len,
        'pass_length_bp': _pass_len,
        'units': [],
    }
    _het_tsv = os.path.join(output_dir, 'L3_window_heterogeneity.tsv')
    if os.path.isfile(_het_tsv):
        with open(_het_tsv, 'r', encoding='utf-8') as _hf:
            _het_n = max(0, sum(1 for _ln in _hf) - 1)
        _l3_json['window_heterogeneity_status'] = 'executed'
        _l3_json['window_heterogeneity_n_regions'] = _het_n
    else:
        _l3_json['window_heterogeneity_status'] = 'not_executed'
        _l3_json['window_heterogeneity_n_regions'] = 0
    for _r in node_rows:
        _hub_nid = _r.get('node_id') if _r.get('unit_type') in (
            'hub_path', 'hub') else None
        _zwsn = _r.get('zero_window_source_nodes', '')
        _zwsn_list = [s.strip() for s in _zwsn.split(',') if s.strip()] if isinstance(_zwsn, str) else (_zwsn or [])

        _d1 = {
            'verdict': _r.get('verdict_support'),
            'n_R_FL': _r.get('n_R_FL', 0),
            'n_R_SP': _r.get('n_R_SP', 0),
            'n_support': _r.get('n_support', 0),
            'support_threshold': _r.get('support_threshold', 0),
            'support_ratio': _r.get('support_ratio', 0),
            'node_mean_depth': _r.get('node_mean_depth', 0),
            'node_depth_sd': _r.get('node_depth_sd', 0),
        }

        _d2 = {
            'verdict': _r.get('verdict_continuity'),
            'n_windows': _r.get('n_windows', 0),
            'window_mean_depth': _r.get('window_mean_depth', 0),
            'window_depth_sd': _r.get('window_depth_sd', 0),
            'max_window_depth': _r.get('max_window_depth', 0),
            'depth_vmr': _r.get('depth_vmr'),
            'zero_window_count': _r.get('zero_window_count', 0),
            'zero_window_frac': _r.get('zero_window_frac', 0),
            'continuity_score': _r.get('continuity_score', 0),
            'zero_window_source_nodes': _zwsn_list if _zwsn_list else None,
            'low_window_count': _r.get('low_window_count', 0),
            'low_window_frac': _r.get('low_window_frac', 0),
            'edge_ratio': _r.get('edge_ratio'),
            'edge_class': _r.get('edge_class'),
        }
        if _r.get('expected_zero_windows') is not None:
            _d2['boundary_test'] = {
                'expected_zero_windows': _r.get('expected_zero_windows'),
                'q95_threshold': _r.get('q95_threshold'),
                'p_value': _r.get('p_value'),
            }

        _unit_json = {
            'bait_id': _r.get('bait_id'),
            'unit_id': _r.get('unit_id'),
            'unit_type': _r.get('unit_type'),
            'hub_node_id': _hub_nid,
            'bait_mode': _r.get('bait_mode'),
            'bait_total_length': _r.get('bait_total_length', 0),
            'grade': _r.get('continuity_grade'),
            'd1': _d1,
            'd2': _d2,
        }
        _l3_json['units'].append(_unit_json)

    with open(os.path.join(output_dir, 'l3_assessment.json'), 'w') as _jf:
        _json.dump(_l3_json, _jf, indent=2)

    _l3_info(
        f"  Node-Path Assessment complete: {len(node_rows)} units assessed, "
        f"support threshold = {depth_threshold}"
    )

    return node_rows, hub_summary, [], graph_median_depth, _per_node_synthesis


# ==============================================================================
# Output Helpers
# ==============================================================================

def _write_d2_window_details(units: List[Dict], graph_median_depth: float,
                              output_path: str,
                              junction_margin: int = DEFAULT_JUNCTION_MARGIN) -> None:
    """Write window-level D2 depth details to TSV.

    Columns: node_id, unit_id, region_node_id, window_number, window_start,
             window_end, window_depth, window_flag, junction_zone (fix6.4)

    region_node_id traces each window back to the U/H/D node in a hub path,
    or equals node_id for node-type baits.
    """
    elevated_threshold = graph_median_depth * 2.0 if graph_median_depth > 0 else float('inf')

    with open(output_path, 'w') as fh:
        fh.write('node_id\tunit_id\tregion_node_id\twindow_number\t'
                 'window_start\twindow_end\twindow_depth\twindow_flag\tjunction_zone\n')
        for unit in units:
            uid = unit.get('unit_id', '')
            nid = unit.get('node_id') or unit.get('core_node', '')
            depth_arr = unit.get('_support_depth')
            if depth_arr is None or len(depth_arr) == 0:
                continue

            support_mean = float(np.mean(depth_arr)) if len(depth_arr) > 0 else 0.0
            low_thresh = support_mean * LOW_DEPTH_FRAC

            layout = unit.get('bait_layout', [])
            layout_ranges = []
            for seg_nid, seg_start, seg_end in layout:
                layout_ranges.append((seg_nid, seg_start, seg_end))

            _jz_w = _junction_zones_for_unit(unit, junction_margin=junction_margin) \
                    if unit.get('bait_mode') != 'node' else (None, None)
            _use_jz = any(_jz_w)
            bait_len = len(depth_arr)
            _node_taper: Set[int] = set()
            if unit.get('bait_mode') == 'node':
                _, _node_flags = _sliding_window_flags(np.asarray(depth_arr))
                _node_taper = _terminal_taper_indices(_node_flags)

            win_intervals = _make_windows(len(depth_arr))
            for w_idx, (ws, we) in enumerate(win_intervals, start=1):
                win_depth = float(np.mean(depth_arr[ws:we]))
                if win_depth == 0:
                    flag = 'zero'
                elif 0 < win_depth < low_thresh:
                    flag = 'low'
                elif win_depth > elevated_threshold:
                    flag = 'elevated'
                else:
                    flag = 'normal'

                win_center = (ws + we) // 2
                region_nid = nid
                for seg_nid, seg_start, seg_end in layout_ranges:
                    if seg_start <= win_center < seg_end:
                        region_nid = seg_nid
                        break

                if _use_jz:
                    in_jz = _window_in_zone(ws, we, _jz_w[0], _jz_w[1])
                elif unit.get('bait_mode') == 'node':
                    in_jz = _node_window_is_boundary(w_idx - 1, _node_taper)
                else:
                    in_jz = True

                fh.write(f'{nid}\t{uid}\t{region_nid}\tw{w_idx}\t'
                         f'{ws}\t{we}\t{win_depth:.2f}\t{flag}\t{in_jz}\n')
    _l3_info(f"  D2 window details: {output_path}")


def _write_consolidated_read_ids(read_ids_dir: str, output_dir: str) -> None:
    """Merge per-unit read_ids/ files into two summary TSVs.

    Outputs:
        L3/R_FL_read_ids.tsv  columns: node_id, unit_id, read_id
        L3/R_SP_read_ids.tsv  columns: node_id, unit_id, read_id
    The per-unit files in read_ids/ are retained as auxiliary references.
    """
    if not os.path.isdir(read_ids_dir):
        return

    fl_rows: List[tuple] = []
    sp_rows: List[tuple] = []

    for fname in sorted(os.listdir(read_ids_dir)):
        fpath = os.path.join(read_ids_dir, fname)
        if not os.path.isfile(fpath):
            continue
        if fname.endswith('_R_FL.txt'):
            uid = fname[:-9]  # strip '_R_FL.txt'
            node_id = uid.rsplit('_self_loop', 1)[0].rsplit('_node', 1)[0].rsplit('_junction', 1)[0]
            with open(fpath, 'r') as fh:
                for line in fh:
                    rid = line.strip()
                    if rid:
                        fl_rows.append((node_id, uid, rid))
        elif fname.endswith('_R_SP.txt'):
            uid = fname[:-9]  # strip '_R_SP.txt'
            node_id = uid.rsplit('_self_loop', 1)[0].rsplit('_node', 1)[0].rsplit('_junction', 1)[0]
            with open(fpath, 'r') as fh:
                for line in fh:
                    rid = line.strip()
                    if rid:
                        sp_rows.append((node_id, uid, rid))

    fl_out = os.path.join(output_dir, 'R_FL_read_ids.tsv')
    with open(fl_out, 'w') as fh:
        fh.write('node_id\tunit_id\tread_id\n')
        for row in fl_rows:
            fh.write('\t'.join(row) + '\n')

    sp_out = os.path.join(output_dir, 'R_SP_read_ids.tsv')
    with open(sp_out, 'w') as fh:
        fh.write('node_id\tunit_id\tread_id\n')
        for row in sp_rows:
            fh.write('\t'.join(row) + '\n')

    _l3_info(
        f"  Read IDs consolidated: {len(fl_rows)} R_FL entries → {fl_out}, "
        f"{len(sp_rows)} R_SP entries → {sp_out}"
    )


def _bait_mode_v43(old_mode: str) -> str:
    """Map internal bait_mode names to display terminology."""
    return {'core_only': 'node',   # legacy alias
            'node': 'node',
            'composite': 'path',
            'loop_junction': 'path link'}.get(old_mode, old_mode)


def _format_context(ctx: Optional[Dict]) -> str:
    if ctx is None:
        return '(none)'
    return f"{ctx['node']}{ctx.get('orient', '+')}@{ctx.get('anchor_len_actual', 0)}bp"


def _empty_row(unit: Dict) -> Dict:
    """Generate an empty row for a unit that failed BLAST."""
    bait_mode_v43 = _bait_mode_v43(unit['bait_mode'])
    return {
        'unit_id': unit['unit_id'],
        'unit_type': unit['unit_type'],
        'bait_mode': bait_mode_v43,
        'node_id': unit.get('node_id') or unit.get('core_node', ''),
        'node_length': 0,
        'upstream_context': _format_context(unit.get('upstream')),
        'downstream_context': _format_context(unit.get('downstream')),
        'bait_total_length': len(unit.get('bait_seq', '')),
        'bait_too_long_for_spanning': unit.get('bait_too_long_for_spanning', False),
        'n_R_FL': 0, 'n_R_SP': 0,
        'support_type': 'NA', 'n_support': 0,
        'support_threshold': 0,
        'verdict_support': 'WARN_NO_SUPPORT',
        'node_mean_depth': 0, 'upstream_anchor_depth': None,
        'downstream_anchor_depth': None,
        'node_coverage_pct': 0, 'node_min_window_depth': 0,
        'pident_median': None, 'high_pident_frac': None,
        'depth_vmr': None, 'zero_window_frac': None,
        'zero_window_count': 0, 'n_windows': 0,
        'window_mean_depth': 0, 'window_depth_sd': 0,
        'max_window_depth': 0, 'low_window_count': 0, 'low_window_frac': 0.0,
        'node_depth_sd': 0,
        'verdict_continuity': 'WARN_NO_ALIGNMENT',
        'continuity_grade': 'WARN',
        'diag_codes': 'WARN_NO_ALIGNMENT',
        'edge_ratio': None,
    }


def _build_hub_path_summary(units: List[Dict], node_rows: List[Dict]) -> List[Dict]:
    """Build per-Hub summary of path support.

    DEPRECATED (fix6.5 L3 viz v1.1): retained for backward compatibility;
    use L3_graph_synthesis.tsv and L3_assessment.tsv for authoritative data.
    """
    hub_nodes = set()
    for u in units:
        if u['unit_type'] == 'hub_path':
            hub_nodes.add(u.get('node_id') or u.get('core_node', ''))

    summaries = []
    for hub_node in sorted(hub_nodes):
        hub_units = [r for r in node_rows if r.get('unit_type') == 'hub_path'
                     and r.get('node_id') == hub_node]
        total = len(hub_units)
        supported = sum(1 for r in hub_units if r.get('continuity_grade') in ('PASS', 'PASS_WITH_WARNING'))
        unsupported = total - supported

        supported_ids = [r['unit_id'] for r in hub_units if r.get('continuity_grade') in ('PASS', 'PASS_WITH_WARNING')]
        unsupported_ids = [r['unit_id'] for r in hub_units if r.get('continuity_grade') not in ('PASS', 'PASS_WITH_WARNING')]

        summaries.append({
            'hub_node': hub_node,
            'total_paths': total,
            'supported_paths': supported,
            'unsupported_paths': unsupported,
            'path_ids_supported': ';'.join(supported_ids),
            'path_ids_unsupported': ';'.join(unsupported_ids),
        })

    return summaries


def _write_node_continuity_tsv(rows: List[Dict], path: str):
    """Write node_continuity.tsv (v4.3 format)."""
    if not rows:
        return

    columns = [
        'unit_id', 'bait_mode', 'node_id', 'node_length',
        'upstream_context', 'downstream_context', 'bait_total_length',
        'bait_too_long_for_spanning',
        'n_R_FL', 'n_R_SP', 'support_type', 'n_support',
        'support_threshold', 'verdict_support',
        'node_mean_depth', 'depth_ratio_to_median', 'depth_flag',
        'upstream_anchor_depth', 'downstream_anchor_depth',
        'node_coverage_pct', 'node_min_window_depth',
        'pident_median', 'high_pident_frac',
        'depth_vmr', 'zero_window_frac',
        'expected_zero_windows', 'q95_threshold', 'p_value',
        'edge_ratio', 'edge_class',
        'verdict_continuity',
        'continuity_grade', 'diag_codes',
    ]

    with open(path, 'w') as f:
        f.write('\t'.join(columns) + '\n')
        for row in rows:
            values = []
            for col in columns:
                v = row.get(col, '')
                if v is None:
                    v = 'NA'
                elif isinstance(v, bool):
                    v = str(v)
                elif isinstance(v, float):
                    v = f"{v:.4f}" if abs(v) < 1000 else f"{v:.1f}"
                else:
                    v = str(v)
                values.append(v)
            f.write('\t'.join(values) + '\n')

    _l3_info(f"  Written: {path} ({len(rows)} rows)")


def _write_hub_path_summary_tsv(rows: List[Dict], path: str):
    """Write hub_path_summary.tsv."""
    columns = [
        'hub_node', 'total_paths', 'supported_paths', 'unsupported_paths',
        'path_ids_supported', 'path_ids_unsupported',
    ]

    with open(path, 'w') as f:
        f.write('\t'.join(columns) + '\n')
        for row in rows:
            values = [str(row.get(col, '')) for col in columns]
            f.write('\t'.join(values) + '\n')

    _l3_info(f"  Written: {path} ({len(rows)} rows)")


def _write_l3_assessment_tsv(node_rows: List[Dict], path: str) -> None:
    """Write L3_assessment.tsv — main panel thin columns (fix6.4 Phase 2 + L3 viz v1.2)."""
    from . import l3_schema as _l3schema

    columns = _l3schema.L3_ASSESSMENT_COLUMNS
    with open(path, 'w', newline='', encoding='utf-8') as f:
        f.write('\t'.join(columns) + '\n')
        for r in node_rows:
            row_kind = 'node' if r.get('bait_mode') == 'node' else 'connection'
            het_summary = r.get('het_verdict', '') or ''
            vals = [
                str(r.get('unit_id', '')),
                str(r.get('bait_mode', '')),
                row_kind,
                str(r.get('node_id', '')),
                str(r.get('bait_total_length', '')),
                str(r.get('verdict_support', '')),
                str(r.get('verdict_continuity', '')),
                str(r.get('bse_continuity_proved', '')),
                str(r.get('bse_stop_reason', '')),
                str(r.get('n_bridge_u', '')),
                str(r.get('n_bridge_d', '')),
                str(r.get('bse_seam_u_proved', '')),
                str(r.get('bse_seam_d_proved', '')),
                str(r.get('evidence_source', '')),
                het_summary,
                str(r.get('l3_verdict', '')),
                str(r.get('continuity_grade', '')),
                str(r.get('path_class', '')),
                str(r.get('rollup_u_verdict', '')),
                str(r.get('rollup_d_verdict', '')),
                str(r.get('rollup_continuity_warn', '')),
                str(r.get('rollup_junctions_warn', '')),
            ]
            f.write('\t'.join(vals) + '\n')
    _l3_info(f"  L3 assessment: {path}")


def _write_l3_bait_metrics_json(node_rows: List[Dict],
                                 units: List[Dict],
                                 path: str,
                                 junction_margin: int = DEFAULT_JUNCTION_MARGIN) -> None:
    """Write l3_bait_metrics.json — per-unit nested D1/D2/Het (fix6.4 Phase 2).

    DEPRECATED (fix6.5 L3 viz v1.1): retained for backward compatibility;
    use L3_assessment.tsv + L3_graph_synthesis.tsv for authoritative data.
    """
    import json
    result = {}
    for r, unit in zip(node_rows, units):
        uid = r.get('unit_id', '')
        jz = (_junction_zones_for_unit(unit, junction_margin=junction_margin)
              if unit.get('bait_mode') != 'node' else (None, None))
        result[uid] = {
            'identity': {
                'bait_id': r.get('bait_id'),
                'unit_type': r.get('unit_type'),
                'bait_mode': r.get('bait_mode'),
                'node_id': r.get('node_id'),
                'bait_total_length': r.get('bait_total_length'),
            },
            'd1': {
                'n_R_FL': r.get('n_R_FL'),
                'n_R_SP': r.get('n_R_SP'),
                'node_mean_depth': r.get('node_mean_depth'),
                'node_depth_sd': r.get('node_depth_sd'),
                'support_threshold': r.get('support_threshold'),
                'support_ratio': r.get('support_ratio'),
                'verdict_support': r.get('verdict_support'),
            },
            'd2': {
                'n_windows': r.get('n_windows'),
                'window_mean_depth': r.get('window_mean_depth'),
                'window_depth_sd': r.get('window_depth_sd'),
                'depth_vmr': r.get('depth_vmr'),
                'zero_window_count': r.get('zero_window_count'),
                'low_window_count': r.get('low_window_count'),
                'zero_window_frac': r.get('zero_window_frac'),
                'low_window_frac': r.get('low_window_frac'),
                'continuity_score': r.get('continuity_score'),
                'verdict_continuity': r.get('verdict_continuity'),
                'zero_window_source_nodes': r.get('zero_window_source_nodes'),
            },
            'het': {
                'het_verdict': r.get('het_verdict'),
                'het_n_consistent_variants': r.get('het_n_consistent_variants'),
                'het_alt_support_frac': r.get('het_alt_support_frac'),
                'het_region_source_nodes': r.get('het_region_source_nodes'),
                'regions': r.get('het_regions', []),
            },
            'layout': unit.get('bait_layout', []),
            'junction': {
                'margin': junction_margin,
                'junc_u': list(jz[0]) if jz[0] else None,
                'junc_d': list(jz[1]) if jz[1] else None,
            } if any(jz) else None,
            'l3_verdict': r.get('l3_verdict'),
            'evidence_final': r.get('evidence_final'),
            'continuity_grade': r.get('continuity_grade'),
        }
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(result, f, indent=2, default=str)
    _l3_info(f"  L3 bait metrics JSON: {path}")


def _write_read_support_tsv(rows: List[Dict], path: str):
    """Write L3_read_support.tsv (Dimension 1).

    DEPRECATED: retained for Phase 2 transition; use L3_assessment.tsv + l3_bait_metrics.json.
    """
    if not rows:
        return
    columns = [
        'bait_id', 'unit_id', 'bait_mode', 'node_id', 'node_length',
        'bait_total_length', 'n_R_FL', 'n_R_SP',
        'node_mean_depth', 'node_depth_sd',
        'support_threshold', 'verdict_support', 'support_ratio',
    ]
    with open(path, 'w') as f:
        f.write('\t'.join(columns) + '\n')
        for row in rows:
            values = []
            for col in columns:
                v = row.get(col, '')
                if v is None:
                    v = 'NA'
                elif isinstance(v, float):
                    v = f"{v:.4f}" if col == 'support_ratio' else f"{v:.2f}"
                else:
                    v = str(v)
                values.append(v)
            f.write('\t'.join(values) + '\n')
    _l3_info(f"  Written: {path} ({len(rows)} rows)")


def _write_depth_continuity_tsv(rows: List[Dict], path: str):
    """Write L3_depth_continuity.tsv (Dimension 2).

    DEPRECATED: retained for Phase 2 transition; use L3_assessment.tsv + l3_bait_metrics.json.

    fix5 F8/二点六-C: columns ordered by processing sequence —
      identity -> window basics -> DESCRIPTIVE metrics (VMR / zero-low frac /
      continuity_score; edge_ratio -> edge_class are descriptive, not a verdict)
      -> `verdict_continuity` (D2 model judgement) -> `het_verdict` (alignment,
      only when D2=WARN triggered het) -> `l3_verdict` (rollup = reconcile, het
      senior when reads present).
    The descriptive `boundary_test` column is removed from this table (F7): the
    dome statistics move to the depth plot; they no longer drive a verdict.
    """
    if not rows:
        return

    # fix6.1b (T2/T7): edge_ratio/edge_class removed; neutral continuity words.
    columns = [
        'bait_id', 'unit_id', 'bait_mode', 'node_id', 'bait_total_length',
        'n_windows', 'window_depth',
        'depth_vmr', 'zero_window_count', 'zero_window_source_nodes',
        'low_window_count', 'zero_window_frac', 'low_window_frac',
        'continuity_score',
        'bse_continuity_proved', 'bse_overlap_bp', 'bse_n_intersection',
        'bse_n_support_meet', 'bse_stop_reason', 'bse_adjacent_paths_proved',
        'bse_seam_u_proved', 'bse_seam_d_proved', 'evidence_source',
        'continuity', 'window_heterogeneity', 'l3_verdict',
    ]
    with open(path, 'w') as f:
        f.write('\t'.join(columns) + '\n')
        for row in rows:
            values = []
            for col in columns:
                if col == 'window_depth':
                    mean_d = row.get('window_mean_depth', 0)
                    sd_d = row.get('window_depth_sd', 0)
                    if isinstance(mean_d, (int, float)) and isinstance(sd_d, (int, float)):
                        values.append(f"{mean_d:.2f} \u00b1 {sd_d:.2f}")
                    else:
                        values.append('')
                elif col == 'zero_window_source_nodes':
                    src = row.get('zero_window_source_nodes', '')
                    if isinstance(src, list):
                        values.append(','.join(src) if src else '')
                    else:
                        values.append(str(src) if src else '')
                elif col == 'boundary_test':
                    ez = row.get('expected_zero_windows')
                    q95 = row.get('q95_threshold')
                    pv = row.get('p_value')
                    if ez is not None:
                        parts = [f"exp={ez:.1f}"]
                        if q95 is not None:
                            parts.append(f"q95={q95:.1f}")
                        if pv is not None:
                            parts.append(f"p={pv:.2e}")
                        values.append(';'.join(parts))
                    else:
                        values.append('')
                elif col == 'continuity_score':
                    cs = row.get('continuity_score')
                    if cs is None:
                        zwf = row.get('zero_window_frac') or 0.0
                        lwf = row.get('low_window_frac') or 0.0
                        cs = max(0.0, 1.0 - zwf - 0.5 * lwf)
                    values.append(f"{cs:.4f}")
                elif col == 'continuity':
                    values.append(continuity_phenomenon_label(
                        row.get('verdict_continuity', '')))
                elif col in (
                    'bse_continuity_proved', 'bse_adjacent_paths_proved',
                ):
                    v = row.get(col, '')
                    if v is True or v is False:
                        values.append('True' if v else 'False')
                    elif str(v).lower() in ('true', '1', 'yes'):
                        values.append('True')
                    elif str(v).lower() in ('false', '0', 'no'):
                        values.append('False')
                    else:
                        values.append('')
                elif col.startswith('bse_'):
                    v = row.get(col, '')
                    if v is None or v == '':
                        values.append('')
                    elif isinstance(v, float):
                        values.append(f"{v:.4f}" if abs(v) < 1000 else f"{v:.1f}")
                    elif isinstance(v, bool):
                        values.append('True' if v else 'False')
                    else:
                        values.append(str(v))
                elif col == 'window_heterogeneity':
                    values.append(str(row.get('het_verdict', '') or ''))
                elif col == 'l3_verdict':
                    values.append(l3_verdict_display_label(
                        row.get('l3_verdict', '')))
                else:
                    v = row.get(col, '')
                    if v is None:
                        v = ''
                    elif isinstance(v, float):
                        v = f"{v:.4f}" if abs(v) < 1000 else f"{v:.1f}"
                    else:
                        v = str(v)
                    values.append(v)
            f.write('\t'.join(values) + '\n')
    _l3_info(f"  Written: {path} ({len(rows)} rows)")
