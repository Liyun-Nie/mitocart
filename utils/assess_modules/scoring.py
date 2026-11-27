#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Scoring Module for MitoCart assess graph v4.5

Implements the PASS / WARN / FAIL three-state grading model that the
FastQC-style report consumes.

Grading policy (fix6 F-L3-0):
    - L1 (topology): informational only (INFO), does not enter overall.
    - L2 (gene completeness): PASS / WARN / FAIL.
    - L3 (Node-Path Assessment): PASS / WARN only (capped).
    - L4 (Configuration Diversity): PASS / WARN only (capped).
    - L5 (Attribution): PASS / WARN / FAIL — the sole source of FAIL
      for detection-layer issues (e.g. LOCAL_MISASSEMBLY_STRONG -> FAIL).
    - The overall grade: worst(L2, L3, L4, L5).

Version: 4.7.0
Created: 2026-04-22
Updated: 2026-05-14
"""

from typing import Dict, List, Optional


# Numeric order of statuses for comparison
STATUS_ORDER = {'PASS': 0, 'INFO': 0, 'WARN': 1, 'FAIL': 2}


# ==============================================================================
# L1 — Topology (informational only, never FAIL)
# ==============================================================================

def grade_topology(metrics: dict) -> str:
    """
    Grade L1 topology metrics — always returns 'INFO' (informational only).

    L1 topology is purely informational and does not contribute to the
    overall grade. An open graph may be biologically valid (linear
    mitogenome, deliberate partial assembly).

    Args:
        metrics: Output of compute_graph_topology_metrics.

    Returns:
        'INFO'
    """
    return 'INFO'


def grade_depth_gc(depth_gc: dict) -> str:
    """
    Grade the mean_depth / GC module — PASS or WARN only.

    Always PASS when both values are well-defined and positive; WARN when
    mean_depth is 0 (no reads mapped) or GC is missing. Meant as a sanity
    indicator rather than a quality judgement.
    """
    try:
        mean_depth = float(depth_gc.get('mean_depth', 0.0))
        gc = depth_gc.get('gc_content')
    except (TypeError, ValueError):
        return 'WARN'
    if gc is None:
        return 'WARN'
    if mean_depth <= 0:
        return 'WARN'
    return 'PASS'


# ==============================================================================
# L2 — Gene completeness (can FAIL for severe gene loss)
# ==============================================================================

def grade_gene(gene_summary: Optional[dict]) -> str:
    """
    Grade L2 gene completeness — PASS, WARN, or FAIL (fix6 F-L2-1).

    FAIL when either:
      - more than half of the reference genes are missing, OR
      - complete_count / total_expected < 0.5 (fewer than half assembled
        completely — e.g. Brassica_rapa 15/33 = 45.5%).
    The two rules are independent; the more severe result wins.

    WARN when more than 3 core genes are missing — suggests assembly gaps in
    conserved regions that warrant attention.

    Args:
        gene_summary: dict produced by _parse_gene_tsv / _parse_gene_summary_txt.
            ``None`` when L2 was not executed.

    Returns:
        'PASS' | 'WARN' | 'FAIL'
    """
    if gene_summary is None:
        return 'PASS'

    missing_count = gene_summary.get('missing_count', 0)
    total_expected = gene_summary.get('total_expected', 0)
    complete_count = gene_summary.get('complete_count', 0)
    core_missing = gene_summary.get('core_missing') or []

    grade = 'PASS'

    if total_expected > 0 and missing_count > total_expected / 2:
        grade = 'FAIL'

    if total_expected > 0 and complete_count / total_expected < 0.5:
        grade = 'FAIL'

    if grade != 'FAIL' and len(core_missing) > 3:
        grade = 'WARN'

    return grade


# ==============================================================================
# Overall grade
# ==============================================================================

def _legacy_grade_node_path_assessment(node_rows: List[dict]) -> str:
    """Legacy grading for Node-Path Assessment (v4.3/v4.4.2 fallback, fix6 capped).

    Takes the worst continuity_grade across all assessment units, capped at
    WARN (fix6 F-L3-0: L3/L4 detection layers never FAIL; FAIL only via L5).
    Additionally, if any unit carries WARN_ISOLATED or WARN_DANGLING, the
    overall grade is at least WARN (they never force a FAIL on their own).
    """
    if not node_rows:
        return 'PASS'
    worst = 0
    has_structural_warn = False
    for r in node_rows:
        # fix6.4 D3: L3 grade = worst(node track only); path is informational
        if r.get('bait_mode') != 'node':
            continue
        g = r.get('continuity_grade', 'PASS')
        worst = max(worst, STATUS_ORDER.get(g, 0))
        # 610-T-B-ripple: structural topology now lives in graph_topology, not the
        # support verdict; isolated/dangling still force at least WARN here.
        gt = r.get('graph_topology', '')
        if gt in ('isolated', 'dangling'):
            has_structural_warn = True
    if has_structural_warn:
        worst = max(worst, STATUS_ORDER['WARN'])
    worst = min(worst, STATUS_ORDER['WARN'])
    _order_to_status = {0: 'PASS', 1: 'WARN', 2: 'FAIL'}
    return _order_to_status.get(worst, 'PASS')


def grade_l3_graph_quadrant(node_rows: List[dict],
                            graph_model=None) -> str:
    """Grade L3 Node-Path Assessment using graph-centric quadrant model (fix6 F-L3-0).

    L3/L4 are detection layers — capped at WARN. FAIL is only produced
    by L5 attribution engine.

    If graph_model is provided and has a node_grade dict, uses the worst
    grade from graph_model.node_grade.values(). Otherwise falls back to
    the legacy logic (worst continuity_grade across all units plus
    structural warn check).

    Args:
        node_rows: List of assessment unit result dicts.
        graph_model: Optional graph model object with node_grade attribute.

    Returns:
        'PASS' | 'WARN'
    """
    if graph_model is not None and hasattr(graph_model, 'node_grade'):
        node_grade_dict = graph_model.node_grade
        if node_grade_dict:
            worst = 0
            for g in node_grade_dict.values():
                worst = max(worst, STATUS_ORDER.get(g, 0))
            _order_to_status = {0: 'PASS', 1: 'WARN', 2: 'FAIL'}
            grade = _order_to_status.get(worst, 'PASS')
            return min(grade, 'WARN', key=lambda g: STATUS_ORDER.get(g, 0))

    grade = _legacy_grade_node_path_assessment(node_rows)
    return min(grade, 'WARN', key=lambda g: STATUS_ORDER.get(g, 0))


def compute_overall_grade(node_path_grade: str,
                          topology_grade: Optional[str] = None,
                          gene_grade: Optional[str] = None,
                          diversity_grade: Optional[str] = None,
                          diagnostics_grade: Optional[str] = None,
                          **_legacy_kwargs) -> str:
    """Combine layer grades into a single overall grade (fix6 F-L3-0).

    Overall = worst(L2 gene, L3 node-path, L4 diversity-completeness,
                    L5 attribution).
    L1 topology is informational only.

    fix6 F-L3-0: L3 and L4 are detection layers capped at WARN; FAIL is
    only produced by L5 attribution. The cap is enforced here as a safety
    net in addition to the per-layer cap in grade_l3_graph_quadrant.
    """
    _cap_warn = lambda g: min(g, 'WARN', key=lambda x: STATUS_ORDER.get(x, 0))
    candidates = [_cap_warn(node_path_grade)]
    if gene_grade is not None:
        candidates.append(gene_grade)
    if diversity_grade is not None:
        candidates.append(_cap_warn(diversity_grade))
    if diagnostics_grade is not None:
        candidates.append(diagnostics_grade)
    return max(candidates, key=lambda g: STATUS_ORDER.get(g, 0))


# ==============================================================================
# Warning collection for warnings.tsv
# ==============================================================================

def collect_summary(
    topology_status: str, topology_metrics: dict,
    depth_gc_status: str, depth_gc: dict,
    gene_status: str, gene_summary: Optional[dict],
    node_path_grade: str, node_continuity_rows: Optional[List[dict]] = None,
    overall_grade: str = 'PASS',
    l4_results: Optional[List[dict]] = None,
    free_node_results: Optional[List[dict]] = None,
    sanity_check_failed: bool = False,
    diversity_grade: Optional[str] = None,
    l5_results: Optional[List[dict]] = None,
    diagnostics_grade: Optional[str] = None,
    disposition_rows: Optional[List[dict]] = None,
) -> dict:
    """Build structured summary with natural-language conclusion (fix6 F-L6).

    fix7.01 T-P5-b: the L6 conclusion is now an objective, grade-word-free
    summary (no PASS/WARN/FAIL literals — CI-guarded by
    UT-P5-l6-no-grade-language). The L5 sentence consumes the authoritative
    three-axis ``disposition_rows`` (disposition_recommend / origin_sequence).
    """
    _l5_input = l5_results or l4_results
    _all_l5 = list(_l5_input or []) + list(free_node_results or [])
    _disp_rows = list(disposition_rows or [])
    l5_grade = diagnostics_grade or 'INFO'

    l4_diversity_grade = diversity_grade or 'PASS'

    layer_grades = [
        {'name': 'L1: Graph Overview', 'grade': topology_status},
        {'name': 'L2: Gene Completeness', 'grade': gene_status},
        {'name': 'L3: Node-Path Assessment', 'grade': node_path_grade},
        {'name': 'L4: Configuration Diversity', 'grade': l4_diversity_grade},
        {'name': 'L5: Diagnostics', 'grade': l5_grade},
    ]

    # Build natural-language conclusion paragraphs
    n_nodes = int(topology_metrics.get('contig_count', 0))
    n_hubs = int(topology_metrics.get('node_type_hub', 0))
    n_isolated = int(topology_metrics.get('isolated_nodes', 0))
    total_length = int(topology_metrics.get('total_length', 0))
    n_paths = sum(1 for r in (node_continuity_rows or [])
                  if r.get('bait_mode') == 'path')
    mean_depth = depth_gc.get('mean_depth', 0)
    gc_pct = depth_gc.get('gc_content')

    paragraphs = []

    if sanity_check_failed:
        # T-P5-b: grade-word-free (no "WARNING"/"FAILED" literals).
        paragraphs.append(
            'Caution: the reads-to-assembly sanity check did not succeed, '
            'indicating a potential mismatch between the input reads and the '
            'assembly graph; interpret all subsequent findings accordingly.')

    # L1 overview sentence
    _depth_str = f'{mean_depth:.1f}x' if mean_depth > 0 else 'unknown'
    _gc_str = f'{gc_pct:.2f}%' if gc_pct is not None else 'unknown'
    paragraphs.append(
        f'The assembly graph comprises {n_nodes} segment(s) totalling '
        f'{total_length:,} bp, with a mean sequencing depth of {_depth_str} '
        f'and a GC content of {_gc_str}. '
        f'The topology includes {n_hubs} hub node(s), {n_paths} path bait(s), '
        f'and {n_isolated} isolated node(s).')

    # L2 gene sentence (T-P5-b: objective, no "L2 grade: X").
    if gene_summary:
        complete = gene_summary.get('complete_count', 0)
        partial = gene_summary.get('partial_count', 0)
        missing = gene_summary.get('missing_count', 0)
        total_exp = gene_summary.get('total_expected', 0)
        low_q = gene_summary.get('low_quality_count', 0)
        _gene_parts = [f'{complete} complete']
        if partial > 0:
            _gene_parts.append(f'{partial} partial')
        if low_q > 0:
            _gene_parts.append(f'{low_q} low-quality')
        if missing > 0:
            _gene_parts.append(f'{missing} missing')
        paragraphs.append(
            f'Gene completeness analysis detected {", ".join(_gene_parts)} '
            f'across {total_exp} reference gene(s).')

    # L3 assessment sentence (T-P5-b: no PASS/WARN literals).
    _nr = node_continuity_rows or []
    n_total = len(_nr)
    n_pass = sum(1 for r in _nr if r.get('continuity_grade') == 'PASS')
    n_warn = sum(1 for r in _nr if r.get('continuity_grade') == 'WARN')
    if n_total > 0:
        _l3_sentence = (
            f'Node/junction continuity analysis evaluated {n_total} bait(s): '
            f'{n_pass} with continuous read support, {n_warn} flagged for '
            f'closer review.')
        warn_units = [r.get('unit_id', '?') for r in _nr
                      if r.get('continuity_grade') == 'WARN']
        if warn_units:
            _l3_sentence += (
                f' Flagged bait(s): {", ".join(warn_units[:5])}'
                + (f' (+{len(warn_units)-5} more)' if len(warn_units) > 5 else '')
                + '.')
        paragraphs.append(_l3_sentence)

    # L4 diversity sentence (T-P5-b: describe presence, not the grade word).
    if l4_diversity_grade not in ('PASS', 'NONE', None):
        paragraphs.append(
            'Configuration diversity analysis flagged one or more '
            'read-supported structural configurations that the assembly graph '
            'did not capture (see the L4 panel).')
    elif l4_diversity_grade == 'NONE':
        paragraphs.append(
            'Configuration diversity analysis is not applicable to this sample '
            '(no repeat units to evaluate).')
    else:
        paragraphs.append(
            'Configuration diversity analysis did not identify missing '
            'read-supported structural configurations.')

    # L5 diagnostics sentence: three-axis disposition_recommend / origin_sequence.
    if _disp_rows:
        def _disp_of(row):
            return row.get('disposition_recommend') or row.get('disposition') or ''
        _n_flag = sum(1 for r in _disp_rows
                      if _disp_of(r) in ('REVIEW', 'REMOVE'))
        _n_clear = sum(1 for r in _disp_rows if _disp_of(r) == 'KEEP')
        _attr_counts: Dict[str, int] = {}
        for r in _disp_rows:
            for a in str(r.get('origin_sequence') or '').split(';'):
                if a:
                    _attr_counts[a] = _attr_counts.get(a, 0) + 1
        _dom = ', '.join(f'{k}×{v}' for k, v in sorted(
            _attr_counts.items(), key=lambda kv: -kv[1])[:3])
        if _n_flag:
            paragraphs.append(
                f'Node-level diagnostic review flagged {_n_flag} node(s) for '
                f'further inspection'
                + (f' (dominant attribution: {_dom})' if _dom else '')
                + f'; {_n_clear} node(s) require no action.')
        else:
            paragraphs.append(
                f'Node-level diagnostic review found no node(s) requiring '
                f'action across {_n_clear} node(s) examined.')
    elif _all_l5:
        # Legacy fallback (callers that do not pass disposition_rows): keep a
        # neutral, grade-word-free phrasing of the old diag_label counts.
        _diag_labels: Dict[str, int] = {}
        for d in _all_l5:
            lbl = d.get('diag_label', 'UNKNOWN')
            if lbl not in ('PASS', 'UNKNOWN'):
                _diag_labels[lbl] = _diag_labels.get(lbl, 0) + 1
        if _diag_labels:
            _diag_parts = [f'{v} {k}' for k, v in sorted(_diag_labels.items())]
            paragraphs.append(
                f'Node-level diagnostic review noted: {", ".join(_diag_parts)}. '
                f'See the L5 panel for details.')

    # Overall conclusion (T-P5-b: single objective summary, no grade branching).
    paragraphs.append(
        'In summary, this assessment integrated gene completeness (L2), '
        'node/junction continuity (L3), configuration diversity (L4), and '
        'node-level diagnostics (L5) as described above; consult the '
        'corresponding panels for full evidentiary detail.')

    return {
        'overall_grade': overall_grade,
        'layer_grades': layer_grades,
        'conclusion_paragraphs': paragraphs,
        'l5_results': _all_l5,
        'disposition_rows': _disp_rows,
    }


def collect_warnings(topology_status: str, topology_metrics: dict,
                     depth_gc_status: str, depth_gc: dict,
                     gene_status: str, gene_summary: Optional[dict],
                     node_continuity_rows: Optional[List[dict]] = None,
                     sanity_check_failed: bool = False,
                     **_legacy_kwargs,
                     ) -> List[dict]:
    """Collect all-layer warnings into a flat list for warnings.tsv (v4.3).

    The returned rows have fixed columns:
        level (WARN/FAIL/INFO), layer (L1/L2/Node-Path), category, message
    """
    warnings: List[dict] = []

    if sanity_check_failed:
        warnings.append({
            'level': 'FAIL', 'layer': 'Node-Path', 'category': 'sanity_check',
            'message': 'Sample-level sanity check FAILED: reads-assembly mismatch detected. '
                       'Verify input data correspondence.'
        })

    if topology_status == 'WARN':
        hanging = int(topology_metrics.get('hanging_nodes', 0))
        isolated = int(topology_metrics.get('isolated_nodes', 0))
        if hanging > 0:
            warnings.append({
                'level': 'WARN', 'layer': 'L1', 'category': 'topology',
                'message': f'{hanging} hanging node(s) detected — graph is open; '
                           f'may be a linear genome or an incomplete assembly'
            })
        if isolated > 0:
            warnings.append({
                'level': 'WARN', 'layer': 'L1', 'category': 'topology',
                'message': f'{isolated} isolated node(s) detected — disconnected '
                           f'from the main component'
            })
        if hanging == 0 and isolated == 0 and not topology_metrics.get('is_closed', False):
            warnings.append({
                'level': 'WARN', 'layer': 'L1', 'category': 'topology',
                'message': 'graph not closed (is_closed=False)'
            })

    if depth_gc_status == 'WARN':
        md = float(depth_gc.get('mean_depth', 0.0) or 0.0)
        if md <= 0:
            warnings.append({
                'level': 'WARN', 'layer': 'L1', 'category': 'depth',
                'message': 'mean_depth is 0 (no dp/DP/RC depth tags found in GFA, or reads did not map)'
            })
        if depth_gc.get('gc_content') is None:
            warnings.append({
                'level': 'WARN', 'layer': 'L1', 'category': 'gc',
                'message': 'GC content unavailable'
            })

    if gene_summary is not None:
        core_missing = gene_summary.get('core_missing') or []
        core_partial = gene_summary.get('core_partial') or []
        missing_genes = gene_summary.get('missing_genes') or []
        partial_genes = gene_summary.get('partial_genes') or []
        missing_count = gene_summary.get('missing_count', 0)
        total_expected = gene_summary.get('total_expected', 0)

        if total_expected > 0 and missing_count > total_expected / 2:
            warnings.append({
                'level': 'FAIL', 'layer': 'L2', 'category': 'gene_loss',
                'message': f'{missing_count}/{total_expected} genes missing '
                           f'({missing_count/total_expected*100:.0f}%) — '
                           f'assembly is severely incomplete'
            })

        noncore_missing = [g for g in missing_genes if g not in set(core_missing)]
        if noncore_missing:
            genes_str = ', '.join(noncore_missing[:10])
            more = '' if len(noncore_missing) <= 10 else f' (+{len(noncore_missing)-10} more)'
            warnings.append({
                'level': 'INFO', 'layer': 'L2', 'category': 'noncore_absent',
                'message': f'{len(noncore_missing)} non-core gene(s) absent vs reference: '
                           f'{genes_str}{more}'
            })

        if core_partial:
            warnings.append({
                'level': 'WARN', 'layer': 'L2', 'category': 'core_partial',
                'message': f'{len(core_partial)} core gene(s) partially assembled: '
                           f'{", ".join(core_partial)}'
            })

        if core_missing:
            warnings.append({
                'level': 'WARN', 'layer': 'L2', 'category': 'core_missing',
                'message': f'{len(core_missing)} core gene(s) missing: '
                           f'{", ".join(core_missing)} — '
                           f'potential gene loss or assembly gap'
            })

        noncore_partial = [g for g in partial_genes if g not in set(core_partial)]
        if noncore_partial:
            genes_str = ', '.join(noncore_partial[:10])
            more = '' if len(noncore_partial) <= 10 else f' (+{len(noncore_partial)-10} more)'
            warnings.append({
                'level': 'INFO', 'layer': 'L2', 'category': 'noncore_partial',
                'message': f'{len(noncore_partial)} non-core gene(s) partial: '
                           f'{genes_str}{more}'
            })

        low_quality_genes = gene_summary.get('low_quality_genes') or []
        if low_quality_genes:
            genes_str = ', '.join(low_quality_genes[:10])
            more = '' if len(low_quality_genes) <= 10 else f' (+{len(low_quality_genes)-10} more)'
            warnings.append({
                'level': 'INFO', 'layer': 'L2', 'category': 'low_quality',
                'message': f'{len(low_quality_genes)} gene(s) low-quality only '
                           f'(both identity and coverage below threshold): '
                           f'{genes_str}{more}'
            })

    # Node-Path Assessment warnings
    if node_continuity_rows:
        for row in node_continuity_rows:
            grade = row.get('continuity_grade', '')
            if grade == 'FAIL':
                warnings.append({
                    'level': 'FAIL', 'layer': 'Node-Path', 'category': 'assessment',
                    'message': (
                        f"Unit {row.get('unit_id', '?')} ({row.get('bait_mode', '?')}): "
                        f"FAIL — {row.get('diag_codes', 'unknown')}"
                    )
                })
            elif grade == 'WARN':
                warnings.append({
                    'level': 'WARN', 'layer': 'Node-Path', 'category': 'assessment',
                    'message': (
                        f"Unit {row.get('unit_id', '?')} ({row.get('bait_mode', '?')}): "
                        f"WARN — {row.get('diag_codes', '')}"
                    )
                })

            depth_flag = row.get('depth_flag', '')
            if depth_flag in ('HIGH_DEPTH', 'LOW_DEPTH'):
                ratio = row.get('depth_ratio_to_median')
                warnings.append({
                    'level': 'WARN', 'layer': 'Node-Path', 'category': 'depth_anomaly',
                    'message': (
                        f"Unit {row.get('unit_id', '?')}: {depth_flag} "
                        f"(ratio={ratio:.2f}x vs graph median)"
                    ) if ratio else f"Unit {row.get('unit_id', '?')}: {depth_flag}"
                })

    return warnings


def write_warnings_tsv(warnings: List[dict], output_path: str) -> None:
    """Write the warnings list to a TSV with header level/layer/category/message."""
    header = ['level', 'layer', 'category', 'message']
    with open(output_path, 'w', encoding='utf-8') as fh:
        fh.write('\t'.join(header) + '\n')
        for w in warnings:
            fh.write('\t'.join(str(w.get(k, '')) for k in header) + '\n')


def write_overall_score_tsv(node_path_grade: str,
                            topology_status: str,
                            gene_status: str,
                            overall_grade: str,
                            output_path: str,
                            diversity_status: str = 'PASS',
                            diagnostics_status: str = 'INFO',
                            **_legacy_kwargs) -> None:
    """Write the per-module grades and the overall grade to TSV (v4.9 six-layer)."""
    header = ['module', 'layer', 'status', 'scoring']
    rows = [
        ('L1: Graph Overview',            'L1', topology_status,    'no'),
        ('L2: Gene Completeness',         'L2', gene_status,        'yes'),
        ('L3: Node-Path Assessment',      'L3', node_path_grade,    'yes'),
        ('L4: Configuration Diversity',   'L4', diversity_status,    'yes'),
        ('L5: Diagnostics',               'L5', diagnostics_status, 'no'),
        ('OVERALL',                       '-',  overall_grade,       'yes'),
    ]
    with open(output_path, 'w', encoding='utf-8') as fh:
        fh.write('\t'.join(header) + '\n')
        for r in rows:
            fh.write('\t'.join(r) + '\n')


__all__ = [
    'STATUS_ORDER',
    'grade_topology',
    'grade_depth_gc',
    'grade_gene',
    'grade_l3_graph_quadrant',
    'compute_overall_grade',
    'collect_summary',
    'collect_warnings',
    'write_warnings_tsv',
    'write_overall_score_tsv',
]
