"""L3 field contract — canonical names, NA sentinels, column order (fix6.5 L3 viz v1.2).

Single source of truth for cross-module L3 field names.  Renderers and TSV
writers should read via ``canonical()`` to avoid key drift (根因 C).
"""

from typing import Any, Dict, List, Optional

# ---------------------------------------------------------------------------
# Deprecated alias map (v1.2: retain one version; remove in v1.3)
# ---------------------------------------------------------------------------

FIELD_ALIASES: Dict[str, str] = {
    'bse_n_bridge_u': 'n_bridge_u',
    'bse_n_bridge_d': 'n_bridge_d',
    'stop_reason': 'bse_stop_reason',
}

# ---------------------------------------------------------------------------
# NA sentinels
# ---------------------------------------------------------------------------

NA_LINK_BAIT = 'N/A (link bait)'

_NON_BSE_UNIT_TYPES = frozenset({
    'link_bait',
    'self_loop_junction',
})

# ---------------------------------------------------------------------------
# Column order constants
# ---------------------------------------------------------------------------

L3_ASSESSMENT_COLUMNS: List[str] = [
    'unit_id', 'bait_mode', 'row_kind', 'node_id',
    'bait_total_length', 'verdict_support', 'verdict_continuity',
    'bse_continuity_proved', 'bse_stop_reason',
    'n_bridge_u', 'n_bridge_d',
    'bse_seam_u_proved', 'bse_seam_d_proved', 'evidence_source',
    'window_heterogeneity_summary', 'l3_verdict', 'continuity_grade',
    'path_class', 'rollup_u_verdict', 'rollup_d_verdict',
    'rollup_continuity_warn', 'rollup_junctions_warn',
]

NODE_INTERIOR_COLUMNS: List[str] = [
    'node_id', 'graph_topology', 'node_length', 'n_R_FL', 'n_R_SP',
    'node_mean_depth', 'node_depth_sd', 'support_threshold',
    'verdict_support', 'support_ratio',
    'depth_vmr', 'zero_window_count', 'low_window_count',
    'zero_window_frac', 'low_window_frac', 'continuity_score',
    'zero_window_count_core', 'low_window_count_core',
    'verdict_continuity', 'het_verdict', 'continuity_grade',
]

PATH_JUNCTION_COLUMNS: List[str] = [
    'hub_node', 'link', 'junction_id', 'directed_segment',
    'unit_id', 'neighbor_node', 'n_bridge', 'seam_proved',
    'junction_proved', 'max_n_bridge', 'stop_reason',
    'path_class', 'verdict',
]

SYNTHESIS_COLUMNS: List[str] = [
    'node_id', 'node_type', 'node_verdict', 'continuity_grade',
    'rollup_continuity_warn', 'rollup_junctions_warn',
    'rollup_attribution_note', 'synthesis_display_verdict',
    'grade_driver',
    # P2-2 path evidence absorption (informational)
    'n_incident_paths', 'worst_path_class', 'best_n_bridge',
]

_PATH_CLASS_RANK = {
    'JUNCTION_GAP': 3,
    'MINORITY_REPEAT_PATH': 2,
    'ROUTING_OK': 1,
    '': 0,
}


def canonical(row: Dict, key: str, default: Any = '') -> Any:
    """Read *key* from *row*, resolving deprecated aliases."""
    if key in row and row[key] not in (None, ''):
        return row[key]
    for dep_key, canon_key in FIELD_ALIASES.items():
        if canon_key == key and dep_key in row and row[dep_key] not in (None, ''):
            return row[dep_key]
    if key in FIELD_ALIASES:
        alt = FIELD_ALIASES[key]
        if alt in row and row[alt] not in (None, ''):
            return row[alt]
    return row.get(key, default)


def is_non_bse_eligible_row(row: Dict) -> bool:
    """True for link / loop-junction baits."""
    if row.get('bait_mode') == 'node':
        return False
    ut = row.get('unit_type', '')
    if ut in _NON_BSE_UNIT_TYPES:
        return True
    return False


def bse_display(row: Dict, key: str, default: Any = '') -> Any:
    """Return BSE field value or NA sentinel for non-eligible rows."""
    if is_non_bse_eligible_row(row):
        return NA_LINK_BAIT
    val = canonical(row, key, default)
    return val if val != '' else default


def worst_path_class(classes: List[str]) -> str:
    """Pick the most severe path_class from a list."""
    if not classes:
        return ''
    return max(classes, key=lambda c: _PATH_CLASS_RANK.get(c, 0))


def best_n_bridge(paths: List[Dict]) -> int:
    """Max n_bridge across incident path rows (u and d seams)."""
    best = 0
    for p in paths:
        for k in ('n_bridge_u', 'n_bridge_d'):
            try:
                v = int(canonical(p, k, 0) or 0)
            except (TypeError, ValueError):
                v = 0
            best = max(best, v)
    return best
