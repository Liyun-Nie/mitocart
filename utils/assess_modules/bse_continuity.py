"""BSE-MWT Continuity Assessment Module (fix6.5 P1 + r3 seam-centric).

P1 route: fixed bait, no dynamic extension, no incremental BLAST.
r3 (seam-centric): per-seam bridging read counts decide continuity_proved;
overlap/frontier/meet_* are diagnostic only.

References:
    - fix6.5_BSE_系统经理复函.md (review-r1, review-r2)
    - bse-mwt_architecture_execution_1cb1f81a.plan.md (v3 + r3)
"""
import csv
import logging
import os
from typing import Dict, List, Optional, Tuple

from .node_continuity import UNIFORMITY_WINDOW_SIZE, LOW_DEPTH_FRAC

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
BSE_MEET_READ_MIN_BP = 30
BSE_FRONTIER_GAP_BP = 100
HET_MIN_SPANNING = 2

# Phase B1: seam-centric stop_reason -> verdict_continuity (系统经理 §4.3)
_BSE_FAIL_VERDICT_MAP = {
    'seams_bridged': 'PASS_CONTINUOUS',
    'short_core_spanned': 'PASS_CONTINUOUS',
    'one_seam_gap': 'WARN_JUNCTION_GAP',
    'no_bridge': 'WARN_DISCONTINUITY',
}


def bse_fail_verdict(stop_reason: str) -> str:
    """Map BSE stop_reason to D2 verdict (r3 seam-centric word table)."""
    return _BSE_FAIL_VERDICT_MAP.get(stop_reason, 'WARN_DISCONTINUITY')


def apply_bse_verdict_to_node_row(row: Dict, bse_result: Dict) -> None:
    """Write BSE D2 verdict + diagnostic columns onto an eligible path/loop row."""
    proved = bool(bse_result.get('continuity_proved'))
    if proved:
        row['verdict_continuity'] = 'PASS_CONTINUOUS'
        row['bse_continuity_proved'] = True
    else:
        row['verdict_continuity'] = bse_fail_verdict(
            bse_result.get('stop_reason', ''))
        row['bse_continuity_proved'] = False
    row['bse_overlap_bp'] = bse_result.get('overlap_bp')
    row['bse_n_intersection'] = bse_result.get('n_intersection')
    row['bse_n_support_meet'] = bse_result.get('n_support_meet')
    row['bse_stop_reason'] = bse_result.get('stop_reason', '')


def annotate_node_bait_bse_adjacency(
    node_rows: List[Dict],
    bse_results: List[Dict],
) -> None:
    """Node bait rows: descriptive summary of adjacent path BSE continuity."""
    for row in node_rows:
        if row.get('bait_mode') != 'node':
            continue
        nid = row.get('node_id', '')
        if not nid:
            row['bse_adjacent_paths_proved'] = False
            continue
        proved_any = False
        for br in bse_results:
            if not br.get('continuity_proved'):
                continue
            if (br.get('hub_node') == nid
                    or br.get('u_node') == nid
                    or br.get('d_node') == nid):
                proved_any = True
                break
        row['bse_adjacent_paths_proved'] = proved_any


def vouch_simple_terminal_windows(
    node_rows: List[Dict],
    bse_results: List[Dict],
    node_info: Dict[str, Dict],
) -> None:
    """B3 (r4-3): seam-bridged vouching for Simple node terminal zero/low windows.

    For each Simple node bait, check if its left/right terminal bridge_bp zone
    is vouched by adjacent BSE seam_proved. If so, terminal WARN_ZERO/LOW windows
    in that zone are reclassified as boundary-explained (bse_seam_bridged),
    potentially upgrading the D2 verdict to PASS_CONTINUOUS.

    Only acts on node bait rows (bait_mode='node') for Simple-type nodes.
    Interior windows are never touched.
    """
    if not bse_results or not node_rows:
        return

    node_seam_map: Dict[str, Dict[str, bool]] = {}
    for br in bse_results:
        u_node = br.get('u_node', '')
        d_node = br.get('d_node', '')
        hub_node = br.get('hub_node', '')
        if u_node and br.get('seam_u_proved'):
            node_seam_map.setdefault(u_node, {})
            node_seam_map[u_node]['right_proved'] = True
        if d_node and br.get('seam_d_proved'):
            node_seam_map.setdefault(d_node, {})
            node_seam_map[d_node]['left_proved'] = True
        if u_node and br.get('seam_u_proved'):
            node_seam_map.setdefault(hub_node, {})
            node_seam_map[hub_node]['left_proved'] = True
        if d_node and br.get('seam_d_proved'):
            node_seam_map.setdefault(hub_node, {})
            node_seam_map[hub_node]['right_proved'] = True

    for row in node_rows:
        if row.get('bait_mode') != 'node':
            continue
        nid = row.get('node_id', '')
        ntype = node_info.get(nid, {}).get('type', '')
        if ntype != 'simple':
            row['bse_seam_u_proved'] = False
            row['bse_seam_d_proved'] = False
            continue

        seam_info = node_seam_map.get(nid, {})
        left_proved = seam_info.get('left_proved', False)
        right_proved = seam_info.get('right_proved', False)
        row['bse_seam_u_proved'] = left_proved
        row['bse_seam_d_proved'] = right_proved

        cur_verdict = row.get('verdict_continuity', '')
        if cur_verdict not in ('WARN_ZERO_WINDOWS', 'WARN_LOW_COVERAGE_WINDOWS'):
            continue

        bait_len = row.get('bait_total_length', 0) or 0
        if bait_len <= 0:
            continue
        bridge_bp = min(UNIFORMITY_WINDOW_SIZE, bait_len // 2)

        zero_frac = row.get('zero_window_frac', 0) or 0
        low_frac = row.get('low_window_frac', 0) or 0
        if zero_frac == 0 and low_frac == 0:
            continue

        left_zone_end = bridge_bp
        right_zone_start = bait_len - bridge_bp

        all_explained = True
        zero_src = row.get('zero_window_source_nodes')
        if isinstance(zero_src, str):
            zero_src = [s.strip() for s in zero_src.split(',') if s.strip()] if zero_src else []
        if zero_src is None:
            zero_src = []

        if zero_frac > 0 or low_frac > 0:
            left_boundary = left_proved
            right_boundary = right_proved
            if left_boundary and right_boundary:
                row['evidence_source'] = 'bse_seam_bridged'
                row['verdict_continuity'] = 'PASS_CONTINUOUS'
            elif left_boundary or right_boundary:
                if bait_len <= 2 * bridge_bp:
                    row['evidence_source'] = 'bse_seam_bridged'
                    row['verdict_continuity'] = 'PASS_CONTINUOUS'
                else:
                    pass
            else:
                all_explained = False


def classify_seam_topology(unit: Dict) -> str:
    """Classify unit seam topology for BSE routing (fix6.7 D-2).

    Returns one of: 'NONE', 'UNILATERAL', 'BILATERAL', 'LOOP'.
    """
    bm = unit.get('bait_mode', '')
    if bm == 'node':
        return 'NONE'
    if bm == 'loop_junction':
        return 'LOOP'
    if bm == 'composite':
        has_u = unit.get('upstream') is not None
        has_d = unit.get('downstream') is not None
        if has_u and has_d:
            return 'BILATERAL'
        if has_u or has_d:
            return 'UNILATERAL'
    return 'NONE'


def is_bse_eligible(unit: Dict) -> bool:
    """Unit-level BSE admission check (fix6.7: includes single-anchor composite)."""
    return classify_seam_topology(unit) != 'NONE'


# ---------------------------------------------------------------------------
# r3: Seam-centric bridging read counts
# ---------------------------------------------------------------------------
def _layout_seam_positions(
    layout: List[Tuple[str, int, int]],
    is_loop: bool,
) -> Tuple[int, int, int, int, int, int]:
    """Return (u_anchor_end, core_start, core_end, d_anchor_start, bait_len, loop_junction_pos).

    loop_junction_pos is core_start for composite; for loop it is tail|head junction.
    """
    u_anchor_end = 0
    core_start = 0
    core_end = 0
    d_anchor_start = 0
    bait_len = 0
    loop_junction_pos = 0

    for seg_name, seg_start, seg_end in layout:
        if seg_name == 'upstream_anchor':
            u_anchor_end = seg_end
        elif seg_name == 'node':
            core_start = seg_start
            core_end = seg_end
        elif seg_name == 'downstream_anchor':
            d_anchor_start = seg_start
            bait_len = seg_end
        elif seg_name == 'loop_tail':
            u_anchor_end = seg_end
            core_start = seg_end
            loop_junction_pos = seg_end
        elif seg_name == 'loop_head':
            core_end = seg_start
            d_anchor_start = seg_start
        bait_len = max(bait_len, seg_end)

    if is_loop and bait_len == 0:
        bait_len = max(seg_end for _, _, seg_end in layout)

    if not is_loop and core_end == 0:
        for seg_name, seg_start, seg_end in layout:
            if seg_name == 'node':
                core_start = seg_start
                core_end = seg_end
                bait_len = max(bait_len, seg_end)

    return (u_anchor_end, core_start, core_end, d_anchor_start, bait_len, loop_junction_pos)


def _node_len(gfa_sequences: Optional[Dict[str, str]], node_id: str) -> int:
    if not node_id:
        return UNIFORMITY_WINDOW_SIZE
    if gfa_sequences and node_id in gfa_sequences:
        return len(gfa_sequences[node_id])
    return UNIFORMITY_WINDOW_SIZE


def count_bridging_reads(
    classified_reads: List[Dict],
    seam_pos: int,
    bridge_bp: int,
    support_class: str,
    bait_len: int,
) -> int:
    """Count reads bridging seam_pos with >= bridge_bp covered on each side."""
    if bridge_bp <= 0 or bait_len <= 0:
        return 0

    left_lo = max(0, seam_pos - bridge_bp)
    right_hi = min(bait_len, seam_pos + bridge_bp)
    n_bridge = 0

    for r in classified_reads:
        if r.get('classification') == 'below_threshold':
            continue
        if support_class == 'R_FL' and not r.get('r_fl', False):
            continue
        if support_class == 'R_SP' and not r.get('r_sp', False):
            continue

        positions = r.get('bait_covered_positions', set())
        if not positions:
            continue

        left_cov = sum(1 for p in positions if left_lo <= p < seam_pos)
        right_cov = sum(1 for p in positions if seam_pos <= p < right_hi)
        if left_cov >= bridge_bp and right_cov >= bridge_bp:
            n_bridge += 1

    return n_bridge


# ---------------------------------------------------------------------------
# 1. Read-level Frontier Computation (diagnostic — r3)
# ---------------------------------------------------------------------------
def compute_frontiers_from_reads(
    classified_reads: List[Dict],
    layout: List[Tuple[str, int, int]],
    support_class: str,
) -> Tuple[int, int, int, int]:
    """Compute U/D frontiers from individual read bait_covered_positions.

    Distinguishes reads originating from U-anchor vs D-anchor side:
      Reads_U: positions overlap with upstream_anchor region [0, u_end)
      Reads_D: positions overlap with downstream_anchor region [d_start, bait_len)

    Returns:
        (frontier_u_bp, frontier_d_bp, overlap_bp, hub_len)
        frontier_u_bp: furthest penetration of U-side reads into node region
                       (relative to node left boundary)
        frontier_d_bp: furthest penetration of D-side reads into node region
                       (relative to node right boundary)
        overlap_bp: frontier_u + frontier_d - hub_len (negative = no meeting)
        hub_len: length of the node/core region
    """
    u_end = 0
    d_start = 0
    bait_len = 0
    for seg_name, seg_start, seg_end in layout:
        if seg_name == 'upstream_anchor':
            u_end = seg_end
        elif seg_name == 'node':
            u_end = seg_start
            d_start = seg_end
        elif seg_name == 'downstream_anchor':
            d_start = seg_start
            bait_len = seg_end
        bait_len = max(bait_len, seg_end)

    if u_end == 0 and d_start == 0:
        for seg_name, seg_start, seg_end in layout:
            if seg_name == 'node':
                d_start = seg_end
                bait_len = seg_end

    hub_len = d_start - u_end
    if hub_len <= 0:
        return (0, 0, 0, max(hub_len, 0))

    frontier_u = 0
    frontier_d = 0

    for r in classified_reads:
        if r.get('classification') == 'below_threshold':
            continue
        if support_class == 'R_FL' and not r.get('r_fl', False):
            continue
        if support_class == 'R_SP' and not r.get('r_sp', False):
            continue

        positions = r.get('bait_covered_positions', set())
        if not positions:
            continue

        touches_u = any(p < u_end for p in positions)
        touches_d = any(p >= d_start for p in positions)

        node_positions = sorted(p for p in positions if u_end <= p < d_start)
        if not node_positions:
            continue

        if touches_u:
            max_pos = _frontier_with_gap_tolerance(node_positions, forward=True)
            reach = max_pos - u_end + 1
            if reach > frontier_u:
                frontier_u = reach

        if touches_d:
            max_pos_from_right = _frontier_with_gap_tolerance(node_positions, forward=False)
            reach = d_start - max_pos_from_right
            if reach > frontier_d:
                frontier_d = reach

    overlap_bp = frontier_u + frontier_d - hub_len
    return (frontier_u, frontier_d, overlap_bp, hub_len)


def _frontier_with_gap_tolerance(sorted_positions: List[int], forward: bool) -> int:
    """Find furthest contiguous position tolerating gaps < BSE_FRONTIER_GAP_BP."""
    if not sorted_positions:
        return sorted_positions[0] if sorted_positions else 0

    if forward:
        frontier_pos = sorted_positions[0]
        prev = sorted_positions[0]
        for p in sorted_positions[1:]:
            if p - prev - 1 > BSE_FRONTIER_GAP_BP:
                break
            frontier_pos = p
            prev = p
        return frontier_pos
    else:
        positions_rev = sorted_positions[::-1]
        frontier_pos = positions_rev[0]
        prev = positions_rev[0]
        for p in positions_rev[1:]:
            if prev - p - 1 > BSE_FRONTIER_GAP_BP:
                break
            frontier_pos = p
            prev = p
        return frontier_pos


def _compute_loop_frontiers(
    classified_reads: List[Dict],
    layout: List[Tuple[str, int, int]],
    support_class: str,
    junction_pos: int,
) -> Tuple[int, int, int, int]:
    """Compute frontiers for loop_junction bait (tail|head meeting at junction_pos).

    For loop: tail reads approach junction from left, head reads from right.
    frontier_u = how far tail-side reads reach toward/past junction
    frontier_d = how far head-side reads reach toward/past junction
    """
    bait_len = max(seg_end for _, _, seg_end in layout)
    tail_region = range(0, junction_pos)
    head_region = range(junction_pos, bait_len)

    frontier_u = 0
    frontier_d = 0

    for r in classified_reads:
        if r.get('classification') == 'below_threshold':
            continue
        if support_class == 'R_FL' and not r.get('r_fl', False):
            continue
        if support_class == 'R_SP' and not r.get('r_sp', False):
            continue

        positions = r.get('bait_covered_positions', set())
        if not positions:
            continue

        touches_tail = any(p in tail_region for p in positions)
        touches_head = any(p in head_region for p in positions)

        if touches_tail:
            max_right = max((p for p in positions if p < bait_len), default=0)
            reach = max_right - junction_pos + 1 if max_right >= junction_pos else 0
            if reach <= 0:
                reach_to_junc = max((p for p in positions if p < junction_pos), default=-1)
                reach = reach_to_junc + 1 if reach_to_junc >= 0 else 0
            if reach > frontier_u:
                frontier_u = reach

        if touches_head:
            min_left = min((p for p in positions if p >= 0), default=bait_len)
            reach = junction_pos - min_left if min_left < junction_pos else 0
            if reach <= 0:
                reach_from_junc = min(
                    (p for p in positions if p >= junction_pos), default=bait_len)
                reach = bait_len - reach_from_junc if reach_from_junc < bait_len else 0
            if reach > frontier_d:
                frontier_d = reach

    span_len = bait_len
    overlap_bp = frontier_u + frontier_d - span_len
    return (frontier_u, frontier_d, overlap_bp, span_len)


# ---------------------------------------------------------------------------
# 2. Meeting Window Geometry
# ---------------------------------------------------------------------------
def compute_meeting_window(
    frontier_u_bp: int,
    frontier_d_bp: int,
    hub_len: int,
    u_end: int,
) -> Tuple[int, int, int]:
    """Compute W_meet coordinates in bait coordinate system.

    Returns:
        (meet_start_bait, meet_end_bait, overlap_bp)
    """
    overlap_bp = frontier_u_bp + frontier_d_bp - hub_len
    meet_start_hub = hub_len - frontier_d_bp
    meet_end_hub = frontier_u_bp
    meet_start_bait = u_end + max(0, meet_start_hub)
    meet_end_bait = u_end + min(hub_len, meet_end_hub)
    return (meet_start_bait, meet_end_bait, overlap_bp)


def compute_seam_window_bait(
    seam_pos_bait: int,
    bridge_bp: int,
    bait_len: int,
) -> Tuple[int, int]:
    """r4-1: W_seam(S) = [seam_pos - bridge_bp, seam_pos + bridge_bp] in bait coords."""
    if bridge_bp <= 0 or bait_len <= 0:
        return (0, 0)
    start = max(0, seam_pos_bait - bridge_bp)
    end = min(bait_len, seam_pos_bait + bridge_bp)
    if end <= start:
        return (0, 0)
    return (start, end)


# ---------------------------------------------------------------------------
# 3. Meeting Window Evaluation
# ---------------------------------------------------------------------------
def evaluate_meeting_window(
    classified_reads: List[Dict],
    layout: List[Tuple[str, int, int]],
    meet_start_bait: int,
    meet_end_bait: int,
    support_class: str,
    bait_too_long_for_spanning: bool,
) -> Dict:
    """Analyze read support within W_meet region.

    Returns dict with: n_support_meet, n_intersection, meet_depth_mean,
                       meet_zero_frac, meet_low_frac
    """
    u_end = 0
    d_start = 0
    bait_len = 0
    for seg_name, seg_start, seg_end in layout:
        if seg_name == 'upstream_anchor':
            u_end = seg_end
        elif seg_name == 'node':
            u_end = seg_start
            d_start = seg_end
        elif seg_name == 'downstream_anchor':
            bait_len = seg_end
        bait_len = max(bait_len, seg_end)

    meet_len = meet_end_bait - meet_start_bait
    if meet_len <= 0:
        return {
            'n_support_meet': 0, 'n_intersection': 0,
            'meet_depth_mean': 0.0, 'meet_zero_frac': 1.0, 'meet_low_frac': 1.0,
        }

    reads_u = set()
    reads_d = set()
    reads_meet = set()
    meet_depth = [0] * meet_len

    for r in classified_reads:
        if r.get('classification') == 'below_threshold':
            continue
        if support_class == 'R_FL' and not r.get('r_fl', False):
            continue
        if support_class == 'R_SP' and not r.get('r_sp', False):
            continue

        positions = r.get('bait_covered_positions', set())
        if not positions:
            continue

        rid = r['read_id']

        if any(p < u_end for p in positions):
            reads_u.add(rid)
        if any(p >= d_start for p in positions):
            reads_d.add(rid)

        meet_coverage = sum(1 for p in positions if meet_start_bait <= p < meet_end_bait)
        if meet_coverage >= BSE_MEET_READ_MIN_BP:
            reads_meet.add(rid)
            for p in positions:
                if meet_start_bait <= p < meet_end_bait:
                    meet_depth[p - meet_start_bait] += 1

    n_support_meet = len(reads_meet)
    n_intersection = len(reads_u & reads_d & reads_meet)

    meet_depth_mean = sum(meet_depth) / meet_len if meet_len > 0 else 0.0

    window_size = min(UNIFORMITY_WINDOW_SIZE, meet_len)
    if window_size <= 0:
        window_size = meet_len if meet_len > 0 else 1

    n_windows = max(1, meet_len // window_size)
    zero_count = 0
    low_count = 0
    overall_mean = meet_depth_mean

    low_thresh = overall_mean * LOW_DEPTH_FRAC if overall_mean > 0 else 0

    for i in range(n_windows):
        w_start = i * window_size
        w_end = min(w_start + window_size, meet_len)
        w_depth = meet_depth[w_start:w_end]
        w_mean = sum(w_depth) / len(w_depth) if w_depth else 0
        if w_mean == 0:
            zero_count += 1
        elif w_mean < low_thresh:
            low_count += 1

    meet_zero_frac = zero_count / n_windows if n_windows > 0 else 0.0
    meet_low_frac = (low_count + zero_count) / n_windows if n_windows > 0 else 0.0

    return {
        'n_support_meet': n_support_meet,
        'n_intersection': n_intersection,
        'meet_depth_mean': round(meet_depth_mean, 2),
        'meet_zero_frac': round(meet_zero_frac, 4),
        'meet_low_frac': round(meet_low_frac, 4),
    }


# ---------------------------------------------------------------------------
# 4. Single Unit BSE (P1: no extension loop; r3 seam-centric verdict)
# ---------------------------------------------------------------------------
def run_bse_for_unit(
    unit: Dict,
    depth_threshold: int,
    gfa_sequences: Optional[Dict[str, str]] = None,
    n50_read_len: int = 15000,
) -> Optional[Dict]:
    """Run BSE on a single unit (P1 route: fixed bait, no extension).

    r3: continuity_proved from per-seam bridging counts; meet/frontier diagnostic only.
    """
    if not is_bse_eligible(unit):
        return None

    classified_reads = unit.get('_classified_reads', [])
    layout = unit.get('bait_layout', [])
    bait_too_long = unit.get('bait_too_long_for_spanning', False)
    support_class = 'R_FL' if bait_too_long else 'R_SP'
    is_loop = unit.get('bait_mode') == 'loop_junction'

    (u_anchor_end, core_start, core_end, d_anchor_start,
     bait_len, loop_junction_pos) = _layout_seam_positions(layout, is_loop)

    if is_loop:
        tail_len = loop_junction_pos
        head_len = bait_len - d_anchor_start if d_anchor_start else bait_len - loop_junction_pos
        span_len = tail_len + head_len
        anchor_len_u = tail_len
        anchor_len_d = head_len
        bridge_u = min(UNIFORMITY_WINDOW_SIZE, tail_len) if tail_len > 0 else UNIFORMITY_WINDOW_SIZE
        bridge_d = min(UNIFORMITY_WINDOW_SIZE, head_len) if head_len > 0 else UNIFORMITY_WINDOW_SIZE
        seam_pos = loop_junction_pos
        n_bridge_u = count_bridging_reads(
            classified_reads, seam_pos, bridge_u, support_class, bait_len)
        n_bridge_d = count_bridging_reads(
            classified_reads, seam_pos, bridge_d, support_class, bait_len)
        frontier_u, frontier_d, overlap_bp, hub_len = _compute_loop_frontiers(
            classified_reads, layout, support_class, loop_junction_pos)
    else:
        _seam_topo = classify_seam_topology(unit)
        _has_u = unit.get('upstream') is not None
        _has_d = unit.get('downstream') is not None
        span_len = core_end - core_start
        if span_len <= 0:
            span_len = sum(seg_end - seg_start for seg_name, seg_start, seg_end in layout
                           if seg_name == 'node')
        anchor_len_u = u_anchor_end
        anchor_len_d = bait_len - d_anchor_start if d_anchor_start else 0
        u_node = unit.get('upstream', {}).get('node', '') if _has_u else ''
        d_node = unit.get('downstream', {}).get('node', '') if _has_d else ''
        if _has_u:
            bridge_u = min(UNIFORMITY_WINDOW_SIZE, _node_len(gfa_sequences, u_node))
            seam_u_pos = core_start
            n_bridge_u = count_bridging_reads(
                classified_reads, seam_u_pos, bridge_u, support_class, bait_len)
        else:
            bridge_u = 0
            seam_u_pos = core_start
            n_bridge_u = None
        if _has_d:
            bridge_d = min(UNIFORMITY_WINDOW_SIZE, _node_len(gfa_sequences, d_node))
            seam_d_pos = core_end
            n_bridge_d = count_bridging_reads(
                classified_reads, seam_d_pos, bridge_d, support_class, bait_len)
        else:
            bridge_d = 0
            seam_d_pos = core_end
            n_bridge_d = None
        frontier_u, frontier_d, overlap_bp, hub_len = compute_frontiers_from_reads(
            classified_reads, layout, support_class)

    meet_target = min(UNIFORMITY_WINDOW_SIZE, span_len) if span_len > 0 else UNIFORMITY_WINDOW_SIZE

    seam_u_proved = (n_bridge_u >= depth_threshold) if n_bridge_u is not None else None
    seam_d_proved = (n_bridge_d >= depth_threshold) if n_bridge_d is not None else None
    # Present-seam continuity (fix6.7 D-2)
    _present = [v for v in (seam_u_proved, seam_d_proved) if v is not None]
    continuity_proved = all(_present) if _present else False

    meet_start_bait = 0
    meet_end_bait = 0
    eval_result = {
        'n_support_meet': 0, 'n_intersection': 0,
        'meet_depth_mean': 0.0, 'meet_zero_frac': 0.0, 'meet_low_frac': 0.0,
    }
    if not is_loop and overlap_bp >= meet_target and hub_len > 0:
        meet_start_bait, meet_end_bait, _ = compute_meeting_window(
            frontier_u, frontier_d, hub_len, core_start)
        if meet_end_bait <= meet_start_bait:
            meet_start_bait = core_start
            meet_end_bait = core_end
        eval_result = evaluate_meeting_window(
            classified_reads, layout, meet_start_bait, meet_end_bait,
            support_class, bait_too_long)
    elif is_loop and span_len > 0:
        meet_start_bait = 0
        meet_end_bait = bait_len
        eval_result = evaluate_meeting_window(
            classified_reads, layout, meet_start_bait, meet_end_bait,
            support_class, bait_too_long)

    n_intersection = eval_result['n_intersection']
    repeat_resolved = (span_len <= n50_read_len) and (n_intersection >= 2)

    if continuity_proved:
        stop_reason = ('short_core_spanned'
                       if span_len < UNIFORMITY_WINDOW_SIZE else 'seams_bridged')
    elif any(v for v in (seam_u_proved, seam_d_proved) if v is not None):
        _n_present = sum(1 for v in (seam_u_proved, seam_d_proved) if v is not None)
        stop_reason = 'one_seam_gap' if _n_present == 2 else 'no_bridge'
    else:
        stop_reason = 'no_bridge'

    if is_loop:
        seam_u_pos_bait = loop_junction_pos
        seam_d_pos_bait = loop_junction_pos
    else:
        seam_u_pos_bait = core_start
        seam_d_pos_bait = core_end

    seam_u_start_bait, seam_u_end_bait = compute_seam_window_bait(
        seam_u_pos_bait, bridge_u, bait_len)
    seam_d_start_bait, seam_d_end_bait = compute_seam_window_bait(
        seam_d_pos_bait, bridge_d, bait_len)

    return {
        'unit_id': unit.get('unit_id', ''),
        'hub_node': unit.get('node_id', ''),
        # fix6.9 T3: tag self-loop (loop_junction) results so compute_junction_rollup
        # can emit a verdict for self-loops (which carry no separate neighbor).
        'is_self_loop': bool(is_loop),
        'u_node': unit.get('upstream', {}).get('node', '') if unit.get('upstream') else '',
        'u_orient': unit.get('upstream', {}).get('orient', '') if unit.get('upstream') else '',
        'd_node': unit.get('downstream', {}).get('node', '') if unit.get('downstream') else '',
        'd_orient': unit.get('downstream', {}).get('orient', '') if unit.get('downstream') else '',
        'anchor_len_u_bp': anchor_len_u,
        'anchor_len_d_bp': anchor_len_d,
        'span_len_bp': span_len,
        'n_bridge_u': n_bridge_u,
        'n_bridge_d': n_bridge_d,
        'bridge_u_bp': bridge_u,
        'bridge_d_bp': bridge_d,
        'seam_u_pos_bait': seam_u_pos_bait,
        'seam_d_pos_bait': seam_d_pos_bait,
        'seam_u_start_bp': seam_u_start_bait,
        'seam_u_end_bp': seam_u_end_bait,
        'seam_d_start_bp': seam_d_start_bait,
        'seam_d_end_bp': seam_d_end_bait,
        'seam_u_proved': seam_u_proved,
        'seam_d_proved': seam_d_proved,
        'repeat_resolved': repeat_resolved,
        'frontier_u_bp': frontier_u,
        'frontier_d_bp': frontier_d,
        'overlap_bp': overlap_bp,
        'meet_target_bp': meet_target,
        'meet_start_bp': meet_start_bait,
        'meet_end_bp': meet_end_bait,
        'meet_depth_mean': eval_result['meet_depth_mean'],
        'meet_zero_frac': eval_result.get('meet_zero_frac', 0.0),
        'meet_low_frac': eval_result.get('meet_low_frac', 0.0),
        'n_support_meet': eval_result['n_support_meet'],
        'n_intersection': n_intersection,
        'depth_threshold': depth_threshold,
        'support_class': support_class,
        'continuity_proved': continuity_proved,
        'stop_reason': stop_reason,
    }


# ---------------------------------------------------------------------------
# 5. Batch Runner
# ---------------------------------------------------------------------------
def run_bse_all_units(
    units: List[Dict],
    depth_threshold: int,
    gfa_sequences: Optional[Dict[str, str]] = None,
    n50_read_len: int = 15000,
) -> List[Optional[Dict]]:
    """Run BSE on all eligible units. Non-eligible units return None.

    P1 route: zero BLAST calls, consumes existing _classified_reads only.
    """
    results = []
    eligible_count = 0
    for unit in units:
        r = run_bse_for_unit(
            unit, depth_threshold,
            gfa_sequences=gfa_sequences,
            n50_read_len=n50_read_len,
        )
        results.append(r)
        if r is not None:
            eligible_count += 1

    logging.info(f"  BSE: {eligible_count} eligible units processed "
                 f"(of {len(units)} total)")
    return results


# ---------------------------------------------------------------------------
# A2: SFM Write (L3_spanning_frontier.tsv)
# ---------------------------------------------------------------------------
SFM_COLUMNS = [
    'unit_id', 'hub_node', 'u_node', 'u_orient', 'd_node', 'd_orient',
    'anchor_len_u_bp', 'anchor_len_d_bp', 'span_len_bp',
    'n_bridge_u', 'n_bridge_d', 'bridge_u_bp', 'bridge_d_bp',
    'seam_u_pos_bait', 'seam_d_pos_bait',
    'seam_u_start_bp', 'seam_u_end_bp', 'seam_d_start_bp', 'seam_d_end_bp',
    'seam_u_proved', 'seam_d_proved', 'repeat_resolved',
    'frontier_u_bp', 'frontier_d_bp', 'overlap_bp', 'meet_target_bp',
    'meet_start_bp', 'meet_end_bp', 'meet_depth_mean', 'meet_low_frac',
    'n_support_meet', 'n_intersection', 'depth_threshold', 'support_class',
    'continuity_proved', 'stop_reason',
]


def write_l3_spanning_frontier_tsv(bse_results: List[Dict], path: str) -> None:
    """Write L3/L3_spanning_frontier.tsv — one row per eligible unit."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=SFM_COLUMNS, delimiter='\t',
                                extrasaction='ignore')
        writer.writeheader()
        for row in bse_results:
            if row is not None:
                out = dict(row)
                for k in ('seam_u_proved', 'seam_d_proved', 'repeat_resolved',
                          'continuity_proved'):
                    if k in out:
                        out[k] = str(bool(out[k])).lower()
                writer.writerow(out)
    logging.info(f"  BSE SFM: wrote {len([r for r in bse_results if r])} rows → {path}")


# ---------------------------------------------------------------------------
# A5: Junction Rollup
# ---------------------------------------------------------------------------
JUNCTION_COLUMNS = [
    'junction_id', 'junction_type', 'hub_node', 'neighbor_node',
    'neighbor_orient', 'max_n_bridge', 'continuity_proved_any',
    'n_intersection_max', 'verdict',
]


def _max_n_bridge(*values) -> int:
    """Max over present-seam bridge counts; ignore None (fix6.7 absent side)."""
    nums = [v for v in values if v is not None]
    return max(nums, default=0)


def _present_max(values) -> Optional[int]:
    """fix6.9-post P1: max over present (non-None) bridge counts, or None when
    every contributing seam is absent. Distinguishes a *missing* side (None,
    fix6.7 absent seam) from a *present-but-zero* side (integer 0)."""
    nums = [v for v in values if v is not None]
    return max(nums) if nums else None


def _info_min_present(a: Optional[int], b: Optional[int]) -> int:
    """fix6.9-post P1: info-column max_n_bridge. A missing side (None) does NOT
    drag min() to 0 — it is excluded so the present side's spanning value shows;
    min() applies only when BOTH sides are present (so a present-but-zero side
    still yields 0). Display-only aggregation; verdict is driven by seam proofs
    and |G|/capture never read this column (P1 invariant)."""
    present = [v for v in (a, b) if v is not None]
    return min(present) if present else 0


def _rollup_hub_hub_junction(
    pair_key: Tuple[str, str],
    hub_node: str,
    nbr_node: str,
    nbr_orient: str,
    nbr_rows: List[Dict],
    rows_other_to_hub: List[Dict],
    hub_node_side: str,
) -> Dict:
    """Bidirectional hub↔hub rollup; verdict driven by seam_*_proved (A5-r3)."""
    # fix6.9-post P1: collect raw (possibly-None) bridge counts per side so a
    # missing seam stays distinguishable from a present-but-zero seam.
    if hub_node_side == 'u':
        hub_vals = [r['n_bridge_u'] for r in nbr_rows]
        nbr_vals = [r['n_bridge_d'] for r in nbr_rows]
        proved_this = any(r.get('seam_u_proved') for r in nbr_rows)
        for r in rows_other_to_hub:
            if r['u_node'] == hub_node:
                nbr_vals.append(r['n_bridge_u'])
            if r['d_node'] == hub_node:
                hub_vals.append(r['n_bridge_d'])
    else:
        hub_vals = [r['n_bridge_d'] for r in nbr_rows]
        nbr_vals = [r['n_bridge_u'] for r in nbr_rows]
        proved_this = any(r.get('seam_d_proved') for r in nbr_rows)
        for r in rows_other_to_hub:
            if r['u_node'] == hub_node:
                nbr_vals.append(r['n_bridge_u'])
            if r['d_node'] == hub_node:
                hub_vals.append(r['n_bridge_d'])

    bridge_into_hub = _present_max(hub_vals)
    bridge_into_nbr = _present_max(nbr_vals)

    proved_other = any(
        (r.get('seam_u_proved') if r['u_node'] == hub_node else r.get('seam_d_proved'))
        for r in rows_other_to_hub
    )
    n_int_max = max(
        (r['n_intersection'] for r in nbr_rows + rows_other_to_hub),
        default=0,
    )
    # fix6.7.2 672-T1 (D-672-1=proved_any): hub↔hub junctions are PROVED when
    # EITHER side's seam is bridged (proved_any), mirroring _rollup_hub_simple
    # _junction. The legacy AND (proved_both) over-flagged hubs whose single
    # spanning side was already strong (Arabidopsis edge_3|edge_5, max_n_bridge=26).
    proved_any = proved_this or proved_other
    verdict = 'PASS_JUNCTION' if proved_any else 'WARN_JUNCTION_GAP'
    # T-P1 (presentation, fix7.01 batch 1): info-column only — TRUE-MAX over
    # present-seam bridge counts (ignoring None absent sides). PM's second-round
    # review confirmed min-of-sides was wrong (hybrid edge_3|edge_5: into-hub=26,
    # toward-nbr=49 -> should show 49, not 26). verdict / |G| / capture never
    # read this column, so this is a zero-drift presentation change.
    max_n_bridge = _max_n_bridge(bridge_into_hub, bridge_into_nbr)

    return {
        'junction_id': f"{pair_key[0]}|{pair_key[1]}",
        'junction_type': 'hub_hub',
        'hub_node': hub_node,
        'neighbor_node': nbr_node,
        'neighbor_orient': nbr_orient,
        'max_n_bridge': max_n_bridge,
        'continuity_proved_any': proved_any,
        'n_intersection_max': n_int_max,
        'verdict': verdict,
    }


def _rollup_self_loop_junction(hub_node: str, rows: List[Dict]) -> Dict:
    """fix6.9 T3: rollup verdict for a self-loop node.

    A self-loop (loop_junction) unit carries no separate neighbor, so the legacy
    u_neighbors/d_neighbors aggregation never produced a junction row -> empty
    verdict (the himt/Arabidopsis ``edge_1|U / edge_1|D`` gap). Its present seams
    decide the verdict: both present seams proved -> PASS_JUNCTION, else
    WARN_JUNCTION_GAP. A2/A5 hub three-tier semantics are untouched.
    """
    seam_proved = []
    bridges = []
    n_ints = []
    for r in rows:
        for sk, bk in (('seam_u_proved', 'n_bridge_u'),
                       ('seam_d_proved', 'n_bridge_d')):
            sv = r.get(sk)
            if sv is not None:
                seam_proved.append(bool(sv))
            bv = r.get(bk)
            if bv is not None:
                bridges.append(bv)
        n_ints.append(r.get('n_intersection', 0))
    proved_all = bool(seam_proved) and all(seam_proved)
    verdict = 'PASS_JUNCTION' if proved_all else 'WARN_JUNCTION_GAP'
    return {
        'junction_id': f"{hub_node}|self_loop",
        'junction_type': 'self_loop',
        'hub_node': hub_node,
        'neighbor_node': hub_node,
        'neighbor_orient': '',
        'max_n_bridge': max(bridges, default=0),
        'continuity_proved_any': proved_all,
        'n_intersection_max': max(n_ints, default=0),
        'verdict': verdict,
    }


def _rollup_hub_simple_junction(
    hub_node: str,
    nbr_node: str,
    nbr_orient: str,
    nbr_rows: List[Dict],
    seam_key: str,
    bridge_key: str,
) -> Dict:
    """hub↔simple rollup; verdict driven by seam_*_proved (A5-r3)."""
    _bridges = [r[bridge_key] for r in nbr_rows if r.get(bridge_key) is not None]
    max_n_bridge = max(_bridges, default=0)
    proved_any = any(r.get(seam_key) is True for r in nbr_rows)
    n_int_max = max((r['n_intersection'] for r in nbr_rows), default=0)
    verdict = 'PASS_JUNCTION' if proved_any else 'WARN_JUNCTION_GAP'

    return {
        'junction_id': f"{hub_node}|{nbr_node}{nbr_orient}",
        'junction_type': 'hub_simple',
        'hub_node': hub_node,
        'neighbor_node': nbr_node,
        'neighbor_orient': nbr_orient,
        'max_n_bridge': max_n_bridge,
        'continuity_proved_any': proved_any,
        'n_intersection_max': n_int_max,
        'verdict': verdict,
    }


def compute_junction_rollup(
    bse_results: List[Dict],
    node_info: Dict[str, Dict],
) -> List[Dict]:
    """Aggregate junction continuity from SFM results.

    Two rollup modes:
      (1) hub↔simple: simple node link continuity (v2 logic)
      (2) hub↔hub: adjacent hubs, bidirectional aggregation (review-r2)
    """
    if not bse_results:
        return []

    junction_rows = []
    seen_hub_pairs = set()

    from collections import defaultdict
    by_hub = defaultdict(list)
    for r in bse_results:
        if r is None:
            continue
        by_hub[r['hub_node']].append(r)

    for hub_node, rows in by_hub.items():
        u_neighbors = defaultdict(list)
        d_neighbors = defaultdict(list)

        # fix6.7.2 672-T2 (D-672-2): only a *hub* iterating node may drive a
        # hub_hub aggregation. A non-hub bait (dangling / single-end / simple /
        # isolated) that happens to sit next to a hub must NOT emit a hub_hub
        # row — its real hub neighbour covers the physical junction via
        # _rollup_hub_simple_junction (single authoritative verdict; eliminates
        # the Capsicum edge_11|edge_9 vs edge_9|edge_11+ contradiction).
        iter_is_hub = node_info.get(hub_node, {}).get('type') == 'hub'

        # fix6.9 T3: self-loop units (no separate neighbor) get their own rollup
        # so they are never left with an empty verdict (semantic completeness).
        self_loop_rows = [r for r in rows if r.get('is_self_loop')]
        if self_loop_rows:
            junction_rows.append(
                _rollup_self_loop_junction(hub_node, self_loop_rows))

        for r in rows:
            if r['u_node']:
                key = (r['u_node'], r['u_orient'])
                u_neighbors[key].append(r)
            if r['d_node']:
                key = (r['d_node'], r['d_orient'])
                d_neighbors[key].append(r)

        for (nbr_node, nbr_orient), nbr_rows in u_neighbors.items():
            nbr_type = node_info.get(nbr_node, {}).get('type', 'simple')

            if nbr_type == 'hub':
                # 672-T2: non-hub iterating bait next to a hub emits nothing;
                # the hub side's hub_simple rollup is the authority.
                if not iter_is_hub:
                    continue
                pair_key = tuple(sorted([hub_node, nbr_node]))
                if pair_key in seen_hub_pairs:
                    continue
                seen_hub_pairs.add(pair_key)

                other_rows = by_hub.get(nbr_node, [])
                rows_other_to_hub = [
                    r for r in other_rows
                    if r['d_node'] == hub_node or r['u_node'] == hub_node
                ]

                junction_rows.append(_rollup_hub_hub_junction(
                    pair_key, hub_node, nbr_node, nbr_orient,
                    nbr_rows, rows_other_to_hub, 'u'))
            else:
                junction_rows.append(_rollup_hub_simple_junction(
                    hub_node, nbr_node, nbr_orient, nbr_rows,
                    'seam_u_proved', 'n_bridge_u'))

        for (nbr_node, nbr_orient), nbr_rows in d_neighbors.items():
            nbr_type = node_info.get(nbr_node, {}).get('type', 'simple')

            if nbr_type == 'hub':
                # 672-T2: non-hub iterating bait next to a hub emits nothing;
                # the hub side's hub_simple rollup is the authority.
                if not iter_is_hub:
                    continue
                pair_key = tuple(sorted([hub_node, nbr_node]))
                if pair_key in seen_hub_pairs:
                    continue
                seen_hub_pairs.add(pair_key)

                other_rows = by_hub.get(nbr_node, [])
                rows_other_to_hub = [
                    r for r in other_rows
                    if r['d_node'] == hub_node or r['u_node'] == hub_node
                ]

                junction_rows.append(_rollup_hub_hub_junction(
                    pair_key, hub_node, nbr_node, nbr_orient,
                    nbr_rows, rows_other_to_hub, 'd'))
            else:
                junction_rows.append(_rollup_hub_simple_junction(
                    hub_node, nbr_node, nbr_orient, nbr_rows,
                    'seam_d_proved', 'n_bridge_d'))

    return junction_rows


def write_l3_junction_continuity_tsv(junction_rows: List[Dict], path: str) -> None:
    """Write L3/L3_junction_continuity.tsv."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=JUNCTION_COLUMNS, delimiter='\t',
                                extrasaction='ignore')
        writer.writeheader()
        for row in junction_rows:
            writer.writerow(row)
    logging.info(f"  BSE Junction Rollup: wrote {len(junction_rows)} rows → {path}")


def plot_hub_bse_arms(hub_id: str, sfm_rows: List[Dict], output_svg: str) -> bool:
    """Render hub-centric multi-arm BSE summary SVG (fix6.5 B2-b).

    One horizontal bar per path bait through this hub; colour = continuity_proved.
    """
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        logging.debug("  matplotlib not available; skipping hub BSE arms plot")
        return False

    if not sfm_rows:
        return False

    rows = sorted(sfm_rows, key=lambda r: r.get('unit_id', ''))
    labels = []
    colors = []
    for r in rows:
        uid = r.get('unit_id', '')
        u_n = r.get('u_node', '') or '-'
        d_n = r.get('d_node', '') or '-'
        labels.append(f"{uid}\n{u_n} → {hub_id} → {d_n}")
        colors.append('#2E7D32' if r.get('continuity_proved') else '#EF6C00')

    n = len(rows)
    fig_h = max(2.5, 0.55 * n + 1.0)
    fig, ax = plt.subplots(figsize=(11, fig_h), dpi=100)
    y_pos = list(range(n))
    ax.barh(y_pos, [1.0] * n, color=colors, alpha=0.75, height=0.6)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlim(0, 1)
    ax.set_xticks([])
    ax.invert_yaxis()

    for i, r in enumerate(rows):
        proved = bool(r.get('continuity_proved'))
        status = 'PASS' if proved else r.get('stop_reason', 'FAIL')
        n_bu = r.get('n_bridge_u', 0)
        n_bd = r.get('n_bridge_d', 0)
        su_ok = r.get('seam_u_proved')
        sd_ok = r.get('seam_d_proved')
        ax.text(
            0.02, i,
            f"{status}  W_seam U/D={n_bu}/{n_bd}  "
            f"seam_u/d={su_ok}/{sd_ok}",
            va='center', ha='left', fontsize=7, color='#212121',
        )

    ax.set_title(f"Hub {hub_id} — BSE path arms ({n} baits)", fontsize=10)
    plt.tight_layout()
    os.makedirs(os.path.dirname(output_svg), exist_ok=True)
    fmt = 'svg' if output_svg.endswith('.svg') else 'png'
    plt.savefig(output_svg, format=fmt, dpi=300, bbox_inches='tight',
                facecolor='white')
    plt.close(fig)
    return True
