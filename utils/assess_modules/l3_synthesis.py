"""L3 Graph Node Synthesis — rollup attribution engine (fix6.5 L3 viz v1.1).

Consumes:
  - node_rows (from assess_node_continuity)
  - junction_rows (from bse_continuity.compute_junction_rollup)
  - sfm_rows (from bse_continuity.run_bse_all_units, eligible only)

Produces:
  - L3_graph_synthesis.tsv (Table 3: per-node synthesis, informational in P1a)
  - Annotates node_rows with path_class / rollup xref columns
  - Annotates node_rows with synthesis-level fields

Module grade (P1a): NOT changed here.  I1 node-only remains in scoring.py /
graph_model.py.  Rollup attribution is informational only.
"""

import csv
import logging
import os
import re
from typing import Dict, List, Optional, Set, Tuple

from . import l3_schema as _schema

# Re-export for backward compatibility
SYNTHESIS_COLUMNS = _schema.SYNTHESIS_COLUMNS

# ---------------------------------------------------------------------------
# Natural node_id sort key
# ---------------------------------------------------------------------------

_EDGE_NUM_RE = re.compile(r'edge_(\d+)')


def natural_node_id_key(node_id: str) -> Tuple[int, str]:
    """Sort key: extract numeric suffix from 'edge_N', fall back to lexical."""
    m = _EDGE_NUM_RE.search(node_id)
    if m:
        return (int(m.group(1)), node_id)
    return (999999, node_id)


# ---------------------------------------------------------------------------
# Junction-incident lookup  (seam-keyed)
# ---------------------------------------------------------------------------

def _build_junction_index(junction_rows: List[Dict]) -> Dict[str, Dict]:
    """Index junction_rows by (hub_node, neighbor_node) unordered pair.

    Returns {junction_id: junction_row}.
    """
    idx: Dict[str, Dict] = {}
    for j in junction_rows:
        jid = j.get('junction_id', '')
        if jid:
            idx[jid] = j
    return idx


def _incident_junction_ids_for_path(sfm_row: Dict,
                                     junction_rows: List[Dict]) -> Tuple[Optional[str], Optional[str]]:
    """Find the two incident junction_ids for a path SFM row.

    A path unit `U -- [hub] -- D` has two seams:
      seam_u = junction between hub_node and u_node
      seam_d = junction between hub_node and d_node

    Junction IDs in junction_rows use the format:
      hub_simple: '{hub}|{neighbor}{orient}'  or  '{hub}|{neighbor}'
      hub_hub:    '{hubA}|{hubB}'  (sorted pair)
    """
    hub = sfm_row.get('hub_node', '')
    u_node = sfm_row.get('u_node', '')
    d_node = sfm_row.get('d_node', '')
    u_orient = sfm_row.get('u_orient', '')
    d_orient = sfm_row.get('d_orient', '')

    junction_by_pair: Dict[frozenset, str] = {}
    for j in junction_rows:
        jid = j.get('junction_id', '')
        h = j.get('hub_node', '')
        n = j.get('neighbor_node', '')
        junction_by_pair[frozenset([h, n])] = jid

    ju = junction_by_pair.get(frozenset([hub, u_node]))
    jd = junction_by_pair.get(frozenset([hub, d_node]))
    return ju, jd


# ---------------------------------------------------------------------------
# Path classification (seam-keyed, rollup-authoritative)
# ---------------------------------------------------------------------------

_WARN_STOP_REASONS = frozenset(['no_bridge', 'one_seam_gap'])


def classify_path(sfm_row: Dict,
                  junction_index: Dict[str, Dict],
                  junction_rows: List[Dict]) -> str:
    """Derive path_class for a single SFM path unit.

    Returns one of:
      'ROUTING_OK'             — seams_bridged / short_core_spanned
      'JUNCTION_GAP'           — stop_reason is warn AND at least one incident
                                 junction rollup is also WARN
      'MINORITY_REPEAT_PATH'   — stop_reason is warn BUT both incident junctions
                                 are PASS at rollup level (repeat cross-pair)
    """
    stop = sfm_row.get('stop_reason', '')
    if stop not in _WARN_STOP_REASONS:
        return 'ROUTING_OK'

    ju_id, jd_id = _incident_junction_ids_for_path(sfm_row, junction_rows)
    ju = junction_index.get(ju_id or '', {})
    jd = junction_index.get(jd_id or '', {})

    ju_pass = _is_truthy(ju.get('continuity_proved_any', False))
    jd_pass = _is_truthy(jd.get('continuity_proved_any', False))

    if ju_pass and jd_pass:
        return 'MINORITY_REPEAT_PATH'
    return 'JUNCTION_GAP'


def _is_truthy(val) -> bool:
    if isinstance(val, bool):
        return val
    if isinstance(val, str):
        return val.lower() in ('true', '1', 'yes')
    return bool(val)


# ---------------------------------------------------------------------------
# Rollup → node attribution (informational in P1a)
# ---------------------------------------------------------------------------

def build_node_rollup_attribution(
    junction_rows: List[Dict],
) -> Dict[str, Dict]:
    """For each graph node, compute rollup-based continuity attribution.

    Returns {node_id: {
        'rollup_continuity_warn': bool,
        'rollup_junctions_warn': [junction_id, ...],
        'rollup_attribution_note': str,
    }}
    """
    node_attr: Dict[str, Dict] = {}

    for j in junction_rows:
        proved = _is_truthy(j.get('continuity_proved_any', False))
        if proved:
            continue
        jid = j.get('junction_id', '')
        hub = j.get('hub_node', '')
        nbr = j.get('neighbor_node', '')
        for nid in (hub, nbr):
            if not nid:
                continue
            if nid not in node_attr:
                node_attr[nid] = {
                    'rollup_continuity_warn': True,
                    'rollup_junctions_warn': [],
                    'rollup_attribution_note': '',
                }
            if jid not in node_attr[nid]['rollup_junctions_warn']:
                node_attr[nid]['rollup_junctions_warn'].append(jid)

    for nid, attr in node_attr.items():
        jlist = ', '.join(attr['rollup_junctions_warn'])
        attr['rollup_attribution_note'] = f"junction WARN: {jlist}"

    return node_attr


# ---------------------------------------------------------------------------
# Synthesis builder (Table 3)
# ---------------------------------------------------------------------------

def _grade_driver(node_row: Dict, has_rollup_warn: bool) -> str:
    """Determine what drives the node's continuity_grade."""
    drivers = []
    vs = node_row.get('verdict_support', '')
    # 610-T-B-ripple: topology codes moved out of verdict_support into
    # graph_topology; a topology node still drives the 'support' axis label.
    gt = node_row.get('graph_topology', '')
    # L-A4: isolated/dangling remain topology drivers. Do not treat off_main/MAIN.
    if 'WARN' in vs or gt in ('dangling', 'isolated'):
        drivers.append('support')
    vc = node_row.get('verdict_continuity', '')
    if 'WARN' in vc:
        drivers.append('node_interior')
    het = node_row.get('het_verdict', '') or node_row.get('l3_verdict', '')
    if het in ('ALT_HAPLOTYPE_MINOR', 'ALT_HAPLOTYPE_MAJOR'):  # fix6.9 T1
        drivers.append('het')
    if has_rollup_warn:
        drivers.append('rollup_junction')
    return ';'.join(drivers) if drivers else 'clean'


def _path_summary(incident_paths: List[Dict], node_row: Dict) -> Dict:
    """Derive P2-2 path evidence summary fields (informational only)."""
    classes = [p.get('path_class', '') for p in incident_paths if p.get('path_class')]
    return {
        'n_incident_paths': len(incident_paths),
        'worst_path_class': _schema.worst_path_class(classes),
        'best_n_bridge': _schema.best_n_bridge(incident_paths),
    }


def _sanitize_graph_topology(gt: str) -> str:
    """L-A4: keep isolated/dangling; drop retired MAIN/OFF-MAIN tokens."""
    if gt in ('isolated', 'dangling'):
        return gt
    return ''


def _interior_from_node_row(nr: Dict, has_rollup_warn: bool) -> Dict:
    """Build interior sub-object from a node bait row."""
    gt = _sanitize_graph_topology(nr.get('graph_topology', ''))
    return {
        'unit_id': nr.get('unit_id', ''),
        'unit_type': nr.get('unit_type', ''),
        'graph_topology': gt,
        'node_length': nr.get('node_length', nr.get('bait_total_length', 0)),
        'bait_total_length': nr.get('bait_total_length', 0),
        'verdict_support': nr.get('verdict_support', ''),
        'verdict_continuity': nr.get('verdict_continuity', ''),
        'het_verdict': nr.get('het_verdict', '') or '',
        # fix6.9 T2/D4: surface node-level het frequency evidence for Table 1.
        'het_warn': nr.get('het_warn', False),
        'alt_haplotype_freq': nr.get('alt_haplotype_freq', 0.0),
        'single_site_max_alt_freq': nr.get('single_site_max_alt_freq', 0.0),
        'n_variant_sites': nr.get('n_variant_sites', 0),
        'alt_coherence': nr.get('alt_coherence', 0.0),
        'l3_verdict': nr.get('l3_verdict', '') or nr.get('verdict_continuity', ''),
        'continuity_grade': nr.get('continuity_grade', ''),
        'grade_driver': nr.get('grade_driver', '') or _grade_driver(nr, has_rollup_warn),
        'terminal_vouched': nr.get('evidence_source', '') == 'bse_seam_bridged',
        'rollup_continuity_warn': has_rollup_warn,
        'rollup_junctions_warn': nr.get('rollup_junctions_warn', ''),
        'rollup_attribution_note': '',
        'n_R_FL': nr.get('n_R_FL', ''),
        'n_R_SP': nr.get('n_R_SP', ''),
        'zero_window_count_core': nr.get('zero_window_count_core', ''),
        'low_window_count_core': nr.get('low_window_count_core', ''),
        'node_mean_depth': nr.get('node_mean_depth', 0),
        'node_depth_sd': nr.get('node_depth_sd', 0),
        'support_threshold': nr.get('support_threshold', 0),
        'support_ratio': nr.get('support_ratio', 0),
        'depth_vmr': nr.get('depth_vmr', ''),
        'zero_window_count': nr.get('zero_window_count', 0),
        'low_window_count': nr.get('low_window_count', 0),
        'zero_window_frac': nr.get('zero_window_frac', 0),
        'low_window_frac': nr.get('low_window_frac', 0),
        'continuity_score': nr.get('continuity_score', 0),
    }


def _incident_path_from_row(row: Dict, sfm: Optional[Dict] = None) -> Dict:
    """Build one incident_paths entry from an annotated connection row."""
    sfm = sfm or {}
    _su = sfm.get('seam_u_proved', '')
    _sd = sfm.get('seam_d_proved', '')

    def _seam_str(v):
        if v is None:
            return 'N/A'
        if isinstance(v, bool):
            return str(v).lower()
        s = str(v).strip().lower()
        return s if s else ''

    _nbu = _schema.canonical(row, 'n_bridge_u', sfm.get('n_bridge_u', ''))
    _nbd = _schema.canonical(row, 'n_bridge_d', sfm.get('n_bridge_d', ''))
    if sfm.get('n_bridge_u') is None:
        _nbu = None
    if sfm.get('n_bridge_d') is None:
        _nbd = None

    return {
        'unit_id': row.get('unit_id', ''),
        'node_id': row.get('node_id', ''),
        'unit_type': row.get('unit_type', ''),
        'verdict_support': row.get('verdict_support', ''),
        'verdict_continuity': row.get('verdict_continuity', ''),
        'n_bridge_u': _nbu,
        'n_bridge_d': _nbd,
        'stop_reason': _schema.canonical(row, 'bse_stop_reason', sfm.get('stop_reason', '')),
        'path_class': row.get('path_class', ''),
        'rollup_u_verdict': row.get('rollup_u_verdict', ''),
        'rollup_d_verdict': row.get('rollup_d_verdict', ''),
        'junction_id_u': row.get('junction_id_u', ''),
        'junction_id_d': row.get('junction_id_d', ''),
        'seam_u_proved': _seam_str(_su),
        'seam_d_proved': _seam_str(_sd),
        'u_node': sfm.get('u_node', ''),
        'd_node': sfm.get('d_node', ''),
        'u_orient': sfm.get('u_orient', ''),
        'd_orient': sfm.get('d_orient', ''),
        'hub_node': sfm.get('hub_node', row.get('node_id', '')),
    }


def _junctions_for_node(nid: str, junction_rows: List[Dict]) -> List[Dict]:
    """Junction rollup entries where *nid* is hub or neighbor."""
    out = []
    for j in junction_rows:
        hub = j.get('hub_node', '')
        nbr = j.get('neighbor_node', '')
        if nid not in (hub, nbr):
            continue
        out.append({
            'junction_id': j.get('junction_id', ''),
            'junction_type': j.get('junction_type', ''),
            'hub_node': hub,
            'neighbor_node': nbr,
            'neighbor_orient': j.get('neighbor_orient', ''),
            'verdict': j.get('verdict', ''),
            'continuity_proved_any': _is_truthy(j.get('continuity_proved_any', False)),
            'max_n_bridge': j.get('max_n_bridge', ''),
            'n_intersection_max': j.get('n_intersection_max', ''),
        })
    return out


def _het_regions_for_node(node_bait_row: Dict, het_rows: Optional[Dict],
                          incident_path_rows: Optional[List[Dict]] = None,
                          node_id: str = '') -> List[Dict]:
    """Het region summaries for a node bait (from het_results or row fields),
    plus any incident path/junction-bait het regions that trace back to this
    node via their own per-region het_region_source_nodes field (fix6.11 T-D4-a
    / T-P6: a WARN_JUNCTION_GAP seam's het evidence is now presented in the
    source node's Supplementary Appendix, not only in its own node-bait het).

    Matching is per-region (each region carries its own het_region_source_nodes),
    NOT bait-level aggregation — a path bait spanning several regions may trace
    each to a different node."""
    uid = node_bait_row.get('unit_id', '')
    if het_rows and uid in het_rows:
        own = list(het_rows[uid].get('regions', []))
    else:
        own = list(node_bait_row.get('het_regions', []) or [])

    traced: List[Dict] = []
    for pb in (incident_path_rows or []):
        p_uid = pb.get('unit_id', '')
        if het_rows and p_uid in het_rows:
            p_regions = het_rows[p_uid].get('regions', [])
        else:
            p_regions = pb.get('het_regions', []) or []
        for reg in p_regions:
            src = reg.get('het_region_source_nodes', '')
            srcs = ([s.strip() for s in src.split(',') if s.strip()]
                    if isinstance(src, str) else list(src or []))
            if node_id and node_id in srcs:
                tagged = dict(reg)
                tagged['_traced_from_bait'] = p_uid
                traced.append(tagged)
    return own + traced


def _index_path_baits_by_touched_nodes(node_rows: List[Dict]) -> Dict[str, List[Dict]]:
    """fix6.11 patch (T-D4-c): presentation-layer twin of
    node_diagnostics._index_path_baits_by_touched_nodes -- indexes path/
    junction bait rows by hub node plus any neighbor node a region traces to,
    for use as _het_regions_for_node's incident_path_rows. This is a SEPARATE
    index from by_node (this file, single-key, used only for Table 2/interior,
    semantics unchanged and unaffected by this function) -- do not merge the
    two."""
    out: Dict[str, List[Dict]] = {}
    for r in node_rows:
        if r.get('bait_mode') == 'node':
            continue
        owners = set()
        pnid = r.get('node_id', '')
        if pnid:
            owners.add(pnid)
        for reg in (r.get('het_regions', []) or []):
            src = reg.get('het_region_source_nodes', '')
            srcs = ([s.strip() for s in src.split(',') if s.strip()]
                    if isinstance(src, str) else list(src or []))
            owners.update(srcs)
        for nid in owners:
            out.setdefault(nid, []).append(r)
    return out


def build_per_node_synthesis(
    node_rows: List[Dict],
    junction_rows: List[Dict],
    sfm_rows: Optional[List[Dict]] = None,
    het_rows: Optional[Dict] = None,
    plots_dir: Optional[str] = None,
) -> Dict[str, Dict]:
    """Assemble per-node dossier objects for all renderers (fix6.5 L3 viz v1.4).

    Returns {node_id: PerNodeSynthesis dict}.  Informational only — must not
    alter module grade (I1 node-only).
    L-A4: no MAIN/OFF-MAIN / off_main_nodes argument. Isolated/dangling stay
    in graph_topology. Do not reintroduce component_id==0 as MAIN.
    """
    sfm_rows = sfm_rows or []
    sfm_by_uid = {s.get('unit_id', ''): s for s in sfm_rows}
    node_rollup = build_node_rollup_attribution(junction_rows)

    by_node: Dict[str, List[Dict]] = {}
    for r in node_rows:
        nid = r.get('node_id', '')
        if nid:
            by_node.setdefault(nid, []).append(r)

    # fix6.11 patch T-D4-c: separate multi-key index (hub + traced neighbors) for
    # het tracing only -- by_node above keeps its existing single-owner
    # semantics (interior/incident_paths/Table 2 must stay exactly hub-owned).
    het_incident_by_node = _index_path_baits_by_touched_nodes(node_rows)

    result: Dict[str, Dict] = {}
    for nid in sorted(by_node.keys(), key=natural_node_id_key):
        rows = by_node[nid]
        node_r = next((r for r in rows if r.get('bait_mode') == 'node'), None)
        if node_r is None:
            continue

        attr = node_rollup.get(nid, {})
        has_warn = attr.get('rollup_continuity_warn', False)
        interior = _interior_from_node_row(node_r, has_warn)
        interior['rollup_attribution_note'] = attr.get('rollup_attribution_note', '')

        incident_paths = []
        for r in rows:
            if r.get('bait_mode') == 'node':
                continue
            incident_paths.append(
                _incident_path_from_row(r, sfm_by_uid.get(r.get('unit_id', ''))))

        path_sum = _path_summary(incident_paths, node_r)
        depth_name = f'depth_plots/depth_node_{nid}.svg'
        if plots_dir:
            depth_path = os.path.join(plots_dir, f'depth_node_{nid}.svg')
            if not os.path.isfile(depth_path):
                depth_path = ''
        else:
            depth_path = depth_name

        result[nid] = {
            'node_id': nid,
            'interior': interior,
            'incident_paths': incident_paths,
            'junctions': _junctions_for_node(nid, junction_rows),
            'het_regions': _het_regions_for_node(
                node_r, het_rows,
                incident_path_rows=het_incident_by_node.get(nid, []),
                node_id=nid),
            'path_summary': path_sum,
            'figure_refs': {'depth': depth_path or depth_name},
        }

    return result


def per_node_to_synthesis_row(pns: Dict) -> Dict:
    """Flatten a PerNodeSynthesis object into an L3_graph_synthesis.tsv row."""
    interior = pns.get('interior', {})
    ps = pns.get('path_summary', {})
    nid = pns.get('node_id', '')
    return {
        'node_id': nid,
        'node_type': interior.get('unit_type', ''),
        'node_verdict': interior.get('l3_verdict', ''),
        'continuity_grade': interior.get('continuity_grade', ''),
        'rollup_continuity_warn': interior.get('rollup_continuity_warn', False),
        'rollup_junctions_warn': interior.get('rollup_junctions_warn', ''),
        'rollup_attribution_note': interior.get('rollup_attribution_note', ''),
        'synthesis_display_verdict': interior.get('l3_verdict', ''),
        'grade_driver': interior.get('grade_driver', ''),
        'n_incident_paths': ps.get('n_incident_paths', 0),
        'worst_path_class': ps.get('worst_path_class', ''),
        'best_n_bridge': ps.get('best_n_bridge', 0),
    }


def build_path_class_map(
    sfm_rows: List[Dict],
    junction_rows: List[Dict],
) -> Dict[str, str]:
    """Derive {unit_id: path_class} for all SFM path units."""
    junction_index = _build_junction_index(junction_rows)
    path_class_map: Dict[str, str] = {}
    for sfm in sfm_rows:
        uid = sfm.get('unit_id', '')
        path_class_map[uid] = classify_path(sfm, junction_index, junction_rows)
    return path_class_map


def build_l3_synthesis(
    node_rows: List[Dict],
    junction_rows: List[Dict],
    sfm_rows: List[Dict],
    *,
    already_annotated: bool = False,
) -> Tuple[List[Dict], Dict[str, str]]:
    """Build Table 3 synthesis rows + path_class map.

    When *already_annotated* is False (default), ``annotate_node_rows`` is
    invoked first so incident_paths carry n_bridge / path_class.

    Returns:
        (synthesis_rows, path_class_map)
    """
    path_class_map = build_path_class_map(sfm_rows, junction_rows)

    if not already_annotated:
        annotate_node_rows(node_rows, junction_rows, sfm_rows, path_class_map)

    per_node = build_per_node_synthesis(
        node_rows, junction_rows, sfm_rows, het_rows=None, plots_dir=None)

    synthesis_rows = [per_node_to_synthesis_row(per_node[nid])
                      for nid in sorted(per_node.keys(), key=natural_node_id_key)]

    return synthesis_rows, path_class_map


# ---------------------------------------------------------------------------
# Annotate node_rows with rollup / path_class fields (for extended TSV)
# ---------------------------------------------------------------------------

def annotate_node_rows(
    node_rows: List[Dict],
    junction_rows: List[Dict],
    sfm_rows: List[Dict],
    path_class_map: Dict[str, str],
) -> None:
    """Add path_class, n_bridge, rollup fields to path/connection rows.

    Also adds rollup attribution and grade_driver to node bait rows (informational).
    """
    junction_index = _build_junction_index(junction_rows)
    node_rollup = build_node_rollup_attribution(junction_rows)

    sfm_by_uid: Dict[str, Dict] = {}
    for sfm in sfm_rows:
        sfm_by_uid[sfm.get('unit_id', '')] = sfm

    for row in node_rows:
        uid = row.get('unit_id', '')
        bait_mode = row.get('bait_mode', '')

        if bait_mode == 'node':
            nid = row.get('node_id', '')
            attr = node_rollup.get(nid, {})
            has_warn = attr.get('rollup_continuity_warn', False)
            row['rollup_continuity_warn'] = has_warn
            row['rollup_junctions_warn'] = ', '.join(attr.get('rollup_junctions_warn', []))
            row['grade_driver'] = _grade_driver(row, has_warn)
        else:
            sfm = sfm_by_uid.get(uid, {})
            row['path_class'] = path_class_map.get(uid, '')
            row['n_bridge_u'] = sfm.get('n_bridge_u', '')
            row['n_bridge_d'] = sfm.get('n_bridge_d', '')

            ju_id, jd_id = _incident_junction_ids_for_path(sfm, junction_rows)
            ju = junction_index.get(ju_id or '', {})
            jd = junction_index.get(jd_id or '', {})
            row['rollup_u_verdict'] = ju.get('verdict', '')
            row['rollup_d_verdict'] = jd.get('verdict', '')
            row['junction_id_u'] = ju_id or ''
            row['junction_id_d'] = jd_id or ''


# ---------------------------------------------------------------------------
# Sort node_rows by natural node_id
# ---------------------------------------------------------------------------

def sort_node_rows(node_rows: List[Dict]) -> List[Dict]:
    """Sort node_rows by node_id (natural numeric), node bait before connections."""
    def _sort_key(r):
        nid = r.get('node_id', '')
        is_node = 0 if r.get('bait_mode') == 'node' else 1
        return (natural_node_id_key(nid), is_node, r.get('unit_id', ''))
    return sorted(node_rows, key=_sort_key)


# ---------------------------------------------------------------------------
# TSV writer — L3_graph_synthesis.tsv
# ---------------------------------------------------------------------------

def write_l3_graph_synthesis_tsv(synthesis_rows: List[Dict], path: str) -> None:
    """Write L3/L3_graph_synthesis.tsv — Table 3."""
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=SYNTHESIS_COLUMNS, delimiter='\t',
                                extrasaction='ignore')
        writer.writeheader()
        for row in synthesis_rows:
            writer.writerow(row)
    logging.info(f"  L3 synthesis: {path} ({len(synthesis_rows)} rows)")


def build_node_interior_rows(per_node_synthesis: Dict[str, Dict]) -> List[Dict]:
    """One row per node from per_node_synthesis interior (v1.3 canonical Table 1 source)."""
    rows: List[Dict] = []
    for nid in sorted(per_node_synthesis.keys(), key=natural_node_id_key):
        interior = per_node_synthesis[nid]['interior']
        rows.append({
            'node_id': nid,
            'graph_topology': interior.get('graph_topology', ''),
            'node_length': interior.get('node_length', interior.get('bait_total_length', 0)),
            'n_R_FL': interior.get('n_R_FL', ''),
            'n_R_SP': interior.get('n_R_SP', ''),
            'node_mean_depth': interior.get('node_mean_depth', ''),
            'node_depth_sd': interior.get('node_depth_sd', ''),
            'support_threshold': interior.get('support_threshold', ''),
            'verdict_support': interior.get('verdict_support', ''),
            'support_ratio': interior.get('support_ratio', ''),
            'depth_vmr': interior.get('depth_vmr', ''),
            'zero_window_count': interior.get('zero_window_count', ''),
            'low_window_count': interior.get('low_window_count', ''),
            'zero_window_frac': interior.get('zero_window_frac', ''),
            'low_window_frac': interior.get('low_window_frac', ''),
            'continuity_score': interior.get('continuity_score', ''),
            'zero_window_count_core': interior.get('zero_window_count_core', ''),
            'low_window_count_core': interior.get('low_window_count_core', ''),
            'verdict_continuity': interior.get('verdict_continuity', ''),
            'het_verdict': interior.get('het_verdict', '') or '',
            'continuity_grade': interior.get('continuity_grade', ''),
        })
    return rows


def _neighbor_at_junction(j: Dict, hub: str) -> str:
    if j.get('hub_node') == hub:
        return j.get('neighbor_node', '')
    if j.get('neighbor_node') == hub:
        return j.get('hub_node', '')
    return j.get('neighbor_node', '')


def _build_directed_segment(hub: str, p: Dict, side: str) -> str:
    """Format directed_segment string for a U or D sub-row."""
    u_node = p.get('u_node', '')
    d_node = p.get('d_node', '')
    u_orient = p.get('u_orient', '')
    d_orient = p.get('d_orient', '')
    if not u_node and not d_node:
        return 'N/A'
    if side == 'U':
        if not u_node:
            return 'N/A'
        return f'{u_node}{u_orient}\u2192{hub}+'
    else:
        if not d_node:
            return 'N/A'
        return f'{hub}+\u2192{d_node}{d_orient}'


def build_path_junction_rows(
    per_node_synthesis: Dict[str, Dict],
    junction_rows: Optional[List[Dict]] = None,
) -> List[Dict]:
    """Expand each incident path to U/D junction sub-rows (v1.4 Table 2 source)."""
    jct_index = _build_junction_index(junction_rows or [])
    out: List[Dict] = []
    for nid in sorted(per_node_synthesis.keys(), key=natural_node_id_key):
        pns = per_node_synthesis[nid]
        local_jcts = {j['junction_id']: j for j in pns.get('junctions', []) if j.get('junction_id')}

        for p in pns.get('incident_paths', []):
            uid = p.get('unit_id', '')
            hub = p.get('hub_node', '') or p.get('node_id', nid)
            sr = p.get('stop_reason', '')
            pc = p.get('path_class', '')

            for side, jid_key, n_bridge_key, rollup_key, link_label, seam_key in (
                ('U', 'junction_id_u', 'n_bridge_u', 'rollup_u_verdict', 'U->Hub', 'seam_u_proved'),
                ('D', 'junction_id_d', 'n_bridge_d', 'rollup_d_verdict', 'Hub->D', 'seam_d_proved'),
            ):
                jid = p.get(jid_key, '')
                rollup = p.get(rollup_key, '')
                j = jct_index.get(jid, {}) if jid else {}
                if not j and jid:
                    j = local_jcts.get(jid, {})
                if not jid and rollup:
                    for cand in local_jcts.values():
                        if cand.get('verdict', '') == rollup:
                            jid = cand.get('junction_id', '')
                            j = cand
                            break
                if not jid:
                    jid = f'{hub}|{side}'
                neighbor = _neighbor_at_junction(j, hub) if j else ''
                junction_proved = j.get('continuity_proved_any', '') if j else ''
                if isinstance(junction_proved, bool):
                    junction_proved = str(junction_proved).lower()
                max_nb = j.get('max_n_bridge', '') if j else ''
                verdict = j.get('verdict', rollup) if j else rollup
                seam_proved = p.get(seam_key, '')
                # fix6.9 T3 (semantic completeness): any junction sub-row whose
                # seam is not N/A must carry a verdict. Self-loop sub-rows
                # (edge_N|U / edge_N|D) previously fell through with an empty
                # verdict; derive it from the present seam (proved -> PASS_JUNCTION,
                # else WARN_JUNCTION_GAP), mirroring the rollup logic.
                if not verdict:
                    _sp = str(seam_proved).strip().lower()
                    if _sp in ('true', '1', 'yes'):
                        verdict = 'PASS_JUNCTION'
                    elif _sp in ('false', '0', 'no'):
                        verdict = 'WARN_JUNCTION_GAP'
                directed_seg = _build_directed_segment(hub, p, side)
                out.append({
                    'hub_node': hub,
                    'link': link_label,
                    'junction_id': jid,
                    'directed_segment': directed_seg,
                    'unit_id': uid,
                    'neighbor_node': neighbor,
                    'n_bridge': p.get(n_bridge_key, ''),
                    'seam_proved': seam_proved,
                    'junction_proved': junction_proved,
                    'max_n_bridge': max_nb,
                    'stop_reason': sr,
                    'path_class': pc,
                    'verdict': verdict,
                })
    return out


def write_l3_node_interior_tsv(
    per_node_synthesis: Dict[str, Dict],
    path: str,
) -> None:
    """Write L3_node_interior.tsv — v1.3 canonical Table 1 source."""
    rows = build_node_interior_rows(per_node_synthesis)
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(
            f, fieldnames=_schema.NODE_INTERIOR_COLUMNS, delimiter='\t',
            extrasaction='ignore')
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    logging.info(f"  L3 node interior: {path} ({len(rows)} rows)")


def write_l3_path_junction_tsv(
    per_node_synthesis: Dict[str, Dict],
    junction_rows: Optional[List[Dict]],
    path: str,
) -> None:
    """Write L3_path_junction.tsv — v1.3 canonical Table 2 source."""
    rows = build_path_junction_rows(per_node_synthesis, junction_rows)
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(
            f, fieldnames=_schema.PATH_JUNCTION_COLUMNS, delimiter='\t',
            extrasaction='ignore')
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    logging.info(f"  L3 path junction: {path} ({len(rows)} rows)")
