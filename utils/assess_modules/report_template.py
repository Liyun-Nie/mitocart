#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
FastQC-style Report Generator for MitoCart assess graph v4.0

Generates three artefacts mirroring FastQC's standard output:

    assessment_report.html   — self-contained HTML (base64 PNGs, inline CSS)
    assess_data.txt          — FastQC-style ``>>Module\tstatus ... >>END_MODULE``
    summary.txt              — one-row-per-module status file for MultiQC

The HTML layout mirrors FastQC:
    - Fixed header banner (sample, version, timestamp)
    - Fixed left Summary navigation (click-to-anchor, PASS/WARN/FAIL icon)
    - Scrollable right main area with one card per module
    - Fixed footer ("Produced by MitoCart v{ver}")
    - An additional top-of-main "Overall Grade" banner (MitoCart-specific;
      FastQC has no overall grade).

The module has zero external dependencies beyond the Python standard library
and matplotlib (used elsewhere, but not here).

Version: 4.7.0
Created: 2026-04-22
"""

import base64
import html
import json
import logging
import os
import re
from datetime import datetime
from typing import Dict, List, Optional, Tuple

from .node_continuity import continuity_phenomenon_label, l3_verdict_display_label


# ==============================================================================
# Three-state status icons (base64-encoded 1x1 color pixels + CSS badge)
# ==============================================================================
#
# To keep the module self-contained we synthesise simple coloured-circle
# icons via inline SVG instead of shipping PNGs. SVG is compact, scales
# perfectly in browsers, and requires no build-time asset pipeline.

STATUS_COLOUR = {
    'PASS': '#4CAF50',
    'WARN': '#FF9800',
    'FAIL': '#F44336',
    'INFO': '#2196F3',
}


def _rollup_het_scalars(het_regions: List[dict]) -> Dict[str, str]:
    """fix6.1b (T3): pick the strongest het region for D2 main-table scalars."""
    if not het_regions:
        return {}
    best = het_regions[0]
    best_score = -1.0
    for hr in het_regions:
        try:
            score = abs(float(hr.get('delta_bic', 0) or 0))
        except (TypeError, ValueError):
            score = 0.0
        if score >= best_score:
            best_score = score
            best = hr
    _vsites = best.get('n_variant_sites', best.get('n_consistent_variants', ''))
    _nhaps = best.get('n_haplotypes', '')
    _altpct = best.get('alt_support_frac', '')
    _coher = best.get('alt_coherence', '')
    _dbic = best.get('delta_bic', '')
    return {
        'variant_sites': str(_vsites) if _vsites != '' else '—',
        'n_haps': str(_nhaps) if _nhaps != '' else '—',
        'alt_pct': str(_altpct) if _altpct != '' else '—',
        'coherence': str(_coher) if _coher != '' else '—',
        'delta_bic': str(_dbic) if _dbic != '' else '—',
    }


def _l3_support_status(verdict: str) -> str:
    return 'PASS' if 'PASS' in verdict else ('WARN' if 'WARN' in verdict else 'FAIL')


def _t2_verdict_color(verdict: str) -> str:
    """T-P2 (fix7.01 batch 1): Table 2 junction verdict cell colour.
    PASS_JUNCTION -> green, WARN_JUNCTION_GAP -> orange, else neutral grey.
    Own mapping (decoupled from path_class colour)."""
    if verdict == 'PASS_JUNCTION':
        return '#2E7D32'
    if verdict == 'WARN_JUNCTION_GAP':
        return '#EF6C00'
    return '#9ca3af'


def _supp_node_is_warn(interior: dict) -> bool:
    """T-P3 (fix7.01 batch 1): a node belongs in the Supplementary WARN group if
    its own continuity_grade is WARN OR any incident junction rollup is WARN
    (rollup_junctions_warn). Presentation grouping only — no TSV/grade change."""
    interior = interior or {}
    return (interior.get('continuity_grade') == 'WARN'
            or bool(interior.get('rollup_junctions_warn')))


def _het_display_compact(het_v: str, alt_freq=0.0, single_site_freq=0.0,
                         n_var=0) -> str:
    """fix6.9 T2/D4: compact Het cell — `ALT-MAJOR (55%)` / `ALT-MINOR (30%)` / `—`.

    Percentage source disambiguated by n_var: n_var>=2 -> mixture weight
    (alt_haplotype_freq); n_var==1 -> single_site_max_alt_freq.
    """
    try:
        f = float(alt_freq or 0.0)
        ssf = float(single_site_freq or 0.0)
        nv = int(n_var or 0)
    except (TypeError, ValueError):
        f, ssf, nv = 0.0, 0.0, 0
    eff = f if nv >= 2 else (ssf if nv == 1 else f)
    pct = round(eff * 100)
    if het_v == 'ALT_HAPLOTYPE_MAJOR':
        return f'ALT-MAJOR ({pct}%)'
    if het_v == 'ALT_HAPLOTYPE_MINOR':
        return f'ALT-MINOR ({pct}%)'
    return '—'


def _l3_row_het_summary(r: dict) -> str:
    """fix6.9 T2/D4: compact evidence-named het verdict + frequency."""
    return _het_display_compact(
        r.get('het_verdict', ''), r.get('alt_haplotype_freq', 0.0),
        r.get('single_site_max_alt_freq', 0.0), r.get('n_variant_sites', 0))


def _l3_row_het_warn(r: dict) -> bool:
    return r.get('het_verdict', '') in (
        'ALT_HAPLOTYPE_MINOR', 'ALT_HAPLOTYPE_MAJOR')


def _l3_row_d2_label(r: dict) -> str:
    verdict_c = r.get('verdict_continuity', r.get('verdict_C_uniform', ''))
    phen = continuity_phenomenon_label(verdict_c)
    if r.get('bait_mode') != 'node':
        phen += ' (junction)'
    return phen


def _l3_row_l3_display(r: dict) -> Tuple[str, str]:
    """Return (display label, PASS/WARN status) for L3 Verdict column."""
    _l3v_raw = r.get('l3_verdict', '') or r.get('verdict_continuity', '')
    _l3v = l3_verdict_display_label(_l3v_raw)
    _l3_status = 'PASS' if _l3v.startswith('PASS') else (
        'WARN' if _l3v.startswith('WARN') else 'PASS')
    return _l3v, _l3_status


def _render_l3_main_panel_row(r: dict, indent: bool = False,
                              node_suffix: str = '') -> str:
    """Emit one row for the fix6.4 Phase2 L3 Node Assessment main table."""
    bait_id = r.get('bait_id', '')
    uid = r.get('unit_id', '')
    row_kind = 'node' if r.get('bait_mode') == 'node' else 'connection'
    node_id = r.get('node_id', '')
    node_disp = f'{node_id}{node_suffix}' if node_suffix else str(node_id)
    bait_len = r.get('bait_total_length', 0)
    verdict = r.get('verdict_support', '')
    d1_status = _l3_support_status(verdict)
    d1_color = STATUS_COLOUR.get(d1_status, '#9E9E9E')
    _l3v, _l3_status = _l3_row_l3_display(r)
    _l3_color = STATUS_COLOUR.get(_l3_status, '#9E9E9E')
    pad = 'padding-left:24px;' if indent else ''
    bg = 'background:#f9fafb;' if row_kind == 'node' else ''
    return (
        f'<tr style="{pad}{bg}">'
        f'<td style="text-align:center;font-weight:bold;">{_escape(bait_id)}</td>'
        f'<td style="white-space:nowrap;">{_escape(uid)}</td>'
        f'<td style="white-space:nowrap;">{row_kind}</td>'
        f'<td style="white-space:nowrap;">{_escape(node_disp)}</td>'
        f'<td style="text-align:right;">{bait_len:,}</td>'
        f'<td style="color:{d1_color};font-weight:bold;">{_escape(verdict)}</td>'
        f'<td>{_escape(_l3_row_d2_label(r))}</td>'
        f'<td style="white-space:nowrap;">{_escape(_l3_row_het_summary(r))}</td>'
        f'<td style="color:{_l3_color};font-weight:bold;">{_escape(_l3v)}</td>'
        f'</tr>'
    )


def _render_d1_metrics_card(r: dict) -> str:
    n_fl = r.get('n_R_FL', r.get('n_support', 0))
    n_sp = r.get('n_R_SP', 0)
    mean_d = r.get('node_mean_depth', r.get('core_mean_depth', 0))
    sd_d = r.get('node_depth_sd', r.get('depth_sd', 0))
    depth_str = f'{mean_d:.1f} ± {sd_d:.1f}' if sd_d else f'{mean_d:.1f}'
    sup_thr = r.get('support_threshold', '')
    _sr = r.get('support_ratio')
    _sr_str = f'{_sr:.4f}' if _sr is not None else '—'
    verdict = r.get('verdict_support', '')
    v_status = _l3_support_status(verdict)
    v_color = STATUS_COLOUR.get(v_status, '#9E9E9E')
    return (
        '<div style="margin:4px 0;padding:6px 8px;background:#eff6ff;'
        'border:1px solid #bfdbfe;border-radius:4px;font-size:11px;">'
        '<strong style="color:#1e40af;">D1 Read Support</strong> '
        f'R_FL={n_fl} R_SP={n_sp} Mean Depth={depth_str} '
        f'Threshold={sup_thr} Support Ratio={_escape(_sr_str)} '
        f'<span style="color:{v_color};font-weight:bold;">'
        f'D1={_escape(verdict)}</span></div>'
    )


def _render_d2_metrics_card(r: dict) -> str:
    n_win = r.get('n_windows', 0)
    win_mean = r.get('window_mean_depth', 0)
    win_sd = r.get('window_depth_sd', 0)
    win_str = f'{win_mean:.1f} ± {win_sd:.1f}' if win_sd else f'{win_mean:.1f}'
    vmr = r.get('depth_vmr')
    vmr_str = f'{vmr:.4f}' if vmr is not None and vmr != float('inf') else 'NA'
    zero_win = r.get('zero_window_count', 0)
    elev_win = r.get('low_window_count', 0)
    _zwf = r.get('zero_window_frac')
    _zwf_str = f'{_zwf:.4f}' if _zwf is not None else '—'
    _lwf = r.get('low_window_frac')
    _lwf_str = f'{_lwf:.4f}' if _lwf is not None else '—'
    _cs = r.get('continuity_score')
    _cs_str = f'{_cs:.4f}' if _cs is not None else '—'
    phen = _l3_row_d2_label(r)
    junc_note = ''
    if r.get('bait_mode') != 'node':
        junc_note = ' junction only (margin=1000bp)'
    return (
        '<div style="margin:4px 0;padding:6px 8px;background:#f0fdf4;'
        'border:1px solid #bbf7d0;border-radius:4px;font-size:11px;">'
        '<strong style="color:#166534;">D2 Depth Continuity</strong> '
        f'Windows={n_win} Window Depth={win_str} VMR={_escape(vmr_str)} '
        f'Zero={zero_win} Low={elev_win} Zero Frac={_escape(_zwf_str)} '
        f'Low Frac={_escape(_lwf_str)} Score={_escape(_cs_str)} '
        f'Phenomenon={_escape(phen)}{junc_note}</div>'
    )


def _render_het_regions_block(r: dict) -> str:
    """Het sub-table + product links + decision tree (fix6.3 column set)."""
    het_regions = r.get('het_regions', [])
    if not het_regions:
        return ''
    parts = [
        '<div style="margin:6px 0 0;padding:6px 8px;background:#fefce8;'
        'border:1px solid #fde68a;border-radius:4px;font-size:11px;">'
        '<strong style="color:#92400e;">Window Heterogeneity Analysis</strong>'
        '<table style="width:100%;border-collapse:collapse;margin:4px 0;font-size:11px;">'
        '<thead><tr style="background:#fef3c7;">'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Region</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Position</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Length</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Type</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Reads</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">R_FL/R_SP</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">R_PL/R_LOCAL</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Variant Sites</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">#Haps</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Alt Freq</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Alt%</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Coherence</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">&Delta;BIC</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Verdict</th>'
        '<th style="padding:2px 4px;border:1px solid #fde68a;">Component</th>'
        '</tr></thead><tbody>',
    ]
    for hr in het_regions:
        _hv = hr.get('het_verdict', '')
        try:
            _reg_len = hr.get('region_len')
            if _reg_len in (None, ''):
                _reg_len = int(hr.get('end_bp', 0)) - int(hr.get('start_bp', 0))
        except (TypeError, ValueError):
            _reg_len = ''
        # fix6.9 T1: evidence-named het verdict colouring.
        _hv_color = ('#dc2626' if 'MAJOR' in _hv
                     else '#d97706' if 'MINOR' in _hv
                     else '#374151')
        _rfl = hr.get('n_R_FL', 0)
        _rsp = hr.get('n_R_SP', 0)
        _rpl = hr.get('n_R_PL', 0)
        _rloc = hr.get('n_R_LOCAL', 0)
        _total_reads = hr.get('n_aligned_reads', _rfl + _rsp + _rpl + _rloc)
        _gap_comp = hr.get('gap_layout_component', '')
        _vsites = hr.get('n_variant_sites', hr.get('n_consistent_variants', 0))
        _nhaps = hr.get('n_haplotypes', 1)
        _altfreq = hr.get('alt_haplotype_freq', '0.0000')
        _coher = hr.get('alt_coherence', '0.0000')
        _dbic = hr.get('delta_bic', '0.0000')
        parts.append(
            f'<tr>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'R{hr.get("region_id", "")}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;">'
            f'{hr.get("start_bp", "")}-{hr.get("end_bp", "")}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'{_reg_len}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;">'
            f'{_escape(str(hr.get("region_type", "")))}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'{_total_reads}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'{_rfl}/{_rsp}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'{_rpl}/{_rloc}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'{_vsites}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'{_nhaps}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'{_escape(str(_altfreq))}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'{hr.get("alt_support_frac", "0.0000")}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'{_escape(str(_coher))}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;text-align:center;">'
            f'{_escape(str(_dbic))}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;'
            f'font-weight:bold;color:{_hv_color};">'
            f'{_escape(_hv)}</td>'
            f'<td style="padding:2px 4px;border:1px solid #fde68a;font-size:10px;">'
            f'{_escape(_gap_comp)}</td>'
            f'</tr>'
        )
    parts.append('</tbody></table>')
    _prod_items = []
    _seen_prod = set()
    for hr in het_regions:
        for _lbl, _href in (hr.get('het_products') or []):
            if _href in _seen_prod:
                continue
            _seen_prod.add(_href)
            _rlabel = f'R{hr.get("region_id", "")} {_lbl}'
            _prod_items.append(
                f'<li style="margin:1px 0;"><a href="{_escape(_href)}">'
                f'{_escape(_rlabel)}</a></li>')
    if _prod_items:
        parts.append(
            '<details style="margin:4px 0 0;">'
            '<summary style="cursor:pointer;font-size:10px;color:#6b7280;">'
            'Het product files (base_freq / haplotype_reads / '
            'haplotype_fit / alt_consensus)</summary>'
            '<ul style="font-size:10px;color:#374151;margin:4px 0;'
            'padding-left:18px;">'
            + ''.join(_prod_items) +
            '</ul></details>'
        )
    parts.append(
        '<details style="margin:4px 0 0;">'
        '<summary style="cursor:pointer;font-size:10px;color:#6b7280;">'
        'Verdict Decision Tree</summary>'
        '<div style="font-size:10px;color:#374151;padding:4px 8px;'
        'background:#fffbeb;border-radius:3px;">'
        'fix6.9 T1 evidence naming (L3 Results layer; causation is L5 only). '
        'Alt-haplotype freq f, &Delta;BIC, D2 depth context; variants from a '
        'data-type-aware binomial test, second haplotype from a 2-component '
        'binomial mixture (Kass-Raftery &Delta;BIC).<br/>'
        '<b>ALT_HAPLOTYPE_MAJOR</b>: coherent second haplotype with '
        'f&ge;0.5 (or single-site max alt freq &ge;0.5). Worth noting '
        '(het_warn=true); L5 decides misassembly vs isoform.<br/>'
        '<b>ALT_HAPLOTYPE_MINOR</b>: 0.2&le;f&lt;0.5 (or single-site '
        '0.2&le;f&lt;0.5). Worth noting; L5 may classify as polymorphism '
        'or ambiguous.<br/>'
        '<b>NO_ALT_HAPLOTYPE</b>: reads adequate and no coherent second '
        'haplotype (&Delta;BIC&le;0) &mdash; benign at L3; the low window '
        'is coverage / boundary, not an alt haplotype signal.<br/>'
        '<b>NO_ALIGNED_READS</b>: BLAST returned no hits passing '
        'the alignment-length filter (undecided).<br/>'
        '<b>NO_DATA</b>: coverage insufficient / no read database '
        '(undecided).'
        '</div></details>'
    )
    parts.append('</div>')
    return ''.join(parts)


def _render_depth_plot_embed(uid: str, plots_dir: str, node_id: str = '') -> str:
    """Embed composite depth figure (depth_node_{node_id}.svg) or legacy per-unit fallback."""
    candidates = []
    if node_id:
        candidates.append(os.path.join(plots_dir, f'depth_node_{node_id}.svg'))
    safe_uid = str(uid).replace('/', '_').replace('\\', '_')
    candidates.append(os.path.join(plots_dir, f'{safe_uid}.svg'))
    candidates.append(os.path.join(plots_dir, f'{safe_uid}.png'))
    for path in candidates:
        if path and os.path.exists(path):
            if path.endswith('.svg'):
                _svg_inline = _embed_svg(path)
                if _svg_inline:
                    return f'<div class="figure-container">{_svg_inline}</div>'
            elif path.endswith('.png'):
                b64 = _embed_png_as_base64(path)
                if b64:
                    return (
                        f'<img src="data:image/png;base64,{b64}" '
                        f'alt="{_escape(uid or node_id)}" '
                        f'style="width:100%;max-width:800px;height:auto;"/>'
                    )
    label = node_id or uid
    return f'<p class="note">[depth plot unavailable for {_escape(label)}]</p>'


def _render_depth_bait_detail_card(r: dict, plots_dir: str) -> str:
    """Per-bait depth profile card: D1/D2 metrics + SVG + het sub-table."""
    uid = r.get('unit_id', '')
    kind = 'node' if r.get('bait_mode') == 'node' else 'connection'
    grade = r.get('continuity_grade', 'FAIL')
    v_status = 'PASS' if grade == 'PASS' else ('WARN' if grade == 'WARN' else 'FAIL')
    _l3v, _ = _l3_row_l3_display(r)
    parts = [
        f'<div style="margin:10px 0;padding:8px;border:1px solid #e5e7eb;border-radius:4px;">'
        f'<p style="margin:0 0 4px;font-size:13px;">'
        f'{_status_icon_svg(v_status)} '
        f'<strong>{_escape(uid)}</strong> '
        f'<span style="color:#6b7280;margin-left:6px;">row_kind={kind}</span> '
        f'<span style="color:{STATUS_COLOUR.get(v_status, "#9E9E9E")};margin-left:8px;">'
        f'[{_escape(_l3v)}]</span>'
        f'</p>',
        _render_d1_metrics_card(r),
        _render_d2_metrics_card(r),
        _render_depth_plot_embed(uid, plots_dir),
        _render_het_regions_block(r),
        '</div>',
    ]
    return ''.join(parts)


def _l5_ru_matrix_display(ru_phen: str, ru_id: str, attribution: str) -> str:
    """fix6.1b (T4): matrix L4-RU column — independent copy vs inherited CONFIG_LOSS."""
    if (ru_phen == 'CONFIG_LOSS' and ru_id
            and attribution in ('LOCAL_MISASSEMBLY_MODERATE',
                                'LOCAL_MISASSEMBLY_STRONG')):
        return f'—({ru_id} local-mis senior)'
    if ru_phen and ru_id:
        return f'{ru_phen}({ru_id})'
    return ru_phen or '—'

STATUS_GLYPH = {
    'PASS': '✓',
    'WARN': '!',
    'FAIL': '✗',
    'INFO': 'ℹ',
}


def _status_icon_svg(status: str) -> str:
    """Return an inline SVG badge for a PASS/WARN/FAIL status."""
    colour = STATUS_COLOUR.get(status, '#9E9E9E')
    glyph = STATUS_GLYPH.get(status, '?')
    return (
        f'<svg class="status-icon" viewBox="0 0 20 20" '
        f'xmlns="http://www.w3.org/2000/svg" aria-label="{status}">'
        f'<circle cx="10" cy="10" r="9" fill="{colour}"/>'
        f'<text x="10" y="14" font-family="sans-serif" font-size="12" '
        f'font-weight="bold" fill="white" text-anchor="middle">{glyph}</text>'
        f'</svg>'
    )


# ==============================================================================
# Image embedding
# ==============================================================================

def _embed_png_as_base64(png_path: str) -> Optional[str]:
    """Return an ``<img src="data:image/png;base64,...">``-ready string."""
    if not png_path or not os.path.exists(png_path):
        return None
    try:
        with open(png_path, 'rb') as fh:
            data = fh.read()
    except OSError:
        return None
    return base64.b64encode(data).decode('ascii')


def _embed_svg(svg_path: str) -> str:
    """Read SVG file and return inline HTML for embedding."""
    if not svg_path or not os.path.exists(svg_path):
        return ''
    try:
        with open(svg_path, 'r', encoding='utf-8') as fh:
            svg_content = fh.read()
        idx = svg_content.find('<svg')
        if idx >= 0:
            svg_content = svg_content[idx:]
        return f'<div class="graph-viz">{svg_content}</div>'
    except OSError:
        return ''


# ==============================================================================
# Low-level HTML helpers
# ==============================================================================

def _escape(value) -> str:
    if value is None:
        return ''
    return html.escape(str(value), quote=True)


def l5_detail_dom_id(node_id) -> str:
    """Stable L5 detail-row id. Never inject the raw node_id into a DOM id."""
    return 'l5d-' + str(node_id or '').encode('utf-8').hex()


def _render_kv_table(rows: List[Tuple[str, object]], caption: Optional[str] = None) -> str:
    """Render a 2-column key/value table."""
    parts = ['<table class="data-table">']
    if caption:
        parts.append(f'<caption>{_escape(caption)}</caption>')
    parts.append('<thead><tr><th>Measure</th><th>Value</th></tr></thead>')
    parts.append('<tbody>')
    for k, v in rows:
        parts.append(f'<tr><td>{_escape(k)}</td><td>{_escape(v)}</td></tr>')
    parts.append('</tbody></table>')
    return ''.join(parts)


def _render_data_table(headers: List[str], rows: List[List[object]],
                       row_grade_col: Optional[int] = None) -> str:
    """Render a multi-column table; when row_grade_col is set, stamp PASS/WARN/FAIL row colour."""
    parts = ['<table class="data-table">']
    parts.append('<thead><tr>')
    for h in headers:
        parts.append(f'<th>{_escape(h)}</th>')
    parts.append('</tr></thead><tbody>')
    for row in rows:
        cls = ''
        if row_grade_col is not None and 0 <= row_grade_col < len(row):
            status = str(row[row_grade_col])
            if status in STATUS_COLOUR:
                cls = f' class="row-{status}"'
        parts.append(f'<tr{cls}>')
        for cell in row:
            parts.append(f'<td>{_escape(cell)}</td>')
        parts.append('</tr>')
    parts.append('</tbody></table>')
    return ''.join(parts)


# ==============================================================================
# CSS
# ==============================================================================

_CSS = """
* { box-sizing: border-box; }
body { margin: 0; padding: 0; font-family: -apple-system, BlinkMacSystemFont,
       "Segoe UI", Roboto, sans-serif; color: #212121; background: #fafafa; }
.header { position: fixed; top: 0; left: 0; right: 0; height: 56px; background: #1f2937;
          color: white; display: flex; align-items: center; padding: 0 20px; z-index: 10;
          box-shadow: 0 2px 4px rgba(0,0,0,0.2); }
.header h1 { font-size: 18px; margin: 0; flex: 1; font-weight: 600; }
.header .sample { font-size: 14px; color: #d1d5db; }
.summary { position: fixed; top: 56px; bottom: 40px; left: 0; width: 280px;
           background: white; border-right: 1px solid #e5e7eb; overflow-y: auto;
           padding: 16px 0; }
.summary h2 { font-size: 13px; text-transform: uppercase; letter-spacing: 0.5px;
              color: #6b7280; margin: 0 20px 8px; }
.summary ul { list-style: none; padding: 0; margin: 0; }
.summary li { padding: 0; margin: 0; }
.summary a { display: flex; align-items: center; gap: 8px; padding: 8px 20px;
             color: #374151; text-decoration: none; font-size: 14px; border-left: 3px solid transparent; }
.summary a:hover { background: #f3f4f6; border-left-color: #1f2937; }
.status-icon { width: 18px; height: 18px; flex-shrink: 0; }
.main { margin-left: 280px; padding: 76px 24px 60px; min-height: calc(100vh - 96px); }
.overall-grade { padding: 14px 20px; border-radius: 8px; margin-bottom: 20px;
                 color: white; font-size: 16px; font-weight: 600; }
.overall-grade > div { display: flex; align-items: center; gap: 12px; }
.overall-grade.grade-PASS { background: #4CAF50; }
.overall-grade.grade-WARN { background: #FF9800; }
.overall-grade.grade-FAIL { background: #F44336; }
.module { background: white; border: 1px solid #e5e7eb; border-radius: 6px;
          margin-bottom: 20px; overflow: hidden; }
.module h2 { margin: 0; padding: 12px 18px; background: #f9fafb; border-bottom: 1px solid #e5e7eb;
             font-size: 16px; display: flex; align-items: center; gap: 10px; }
.module .body { padding: 16px 18px; }
.module .note { color: #6b7280; font-size: 13px; margin-bottom: 12px; }
.data-table { width: 100%; border-collapse: collapse; font-size: 13px; }
.data-table th { text-align: left; padding: 8px 10px; background: #f3f4f6; border-bottom: 2px solid #e5e7eb; }
.data-table td { padding: 6px 10px; border-bottom: 1px solid #f1f5f9; }
.data-table caption { text-align: left; padding: 4px 0; font-weight: 600; color: #374151; }
.data-table tr.row-PASS td { background: #f0fdf4; }
.data-table tr.row-WARN td { background: #fffbeb; }
.data-table tr.row-FAIL td { background: #fef2f2; }
.depth-grid { display: grid; grid-template-columns: 1fr; gap: 12px; }
.depth-grid .contig-block { border: 1px solid #e5e7eb; border-radius: 4px; padding: 8px; }
.depth-grid img { max-width: 100%; height: auto; display: block; }
.depth-grid .label { font-size: 13px; color: #374151; margin-bottom: 4px; font-weight: 600; }
.warnings-list { margin: 0; padding-left: 20px; }
.warnings-list li { margin-bottom: 6px; }
.figure-caption { font-size: 12px; color: #4a5568; margin-top: 6px; padding: 4px 0;
                  font-style: italic; line-height: 1.5; }
.table-note { font-size: 12px; color: #4a5568; margin-bottom: 8px; padding: 6px 0;
              line-height: 1.5; border-bottom: 1px solid #e5e7eb; }
.glossary-term { font-weight: 600; color: #1e40af; }
.glossary-def  { margin-left: 1em; margin-bottom: 6px; font-size: 13px; }
.pipeline-svg  { width: 100%; max-width: 780px; display: block; margin: 12px auto 20px; }
.ref-list { list-style: none; padding: 0; margin: 0; }
.ref-list li { padding: 6px 0; border-bottom: 1px solid #f1f5f9; font-size: 13px; }
.ref-list a { color: #1e40af; }
.graph-viz { margin: 12px 0; text-align: center; }
.graph-viz svg { max-width: 100%; height: auto; }
.figure-container { margin: 12px 0; text-align: center; }
.figure-container img, .figure-container svg { width: 100%; max-width: 800px; height: auto; display: block; margin: 0 auto; }
.module-body img, .module-body svg, details img, details svg { max-width: 100%; height: auto; }
.overall-grade.grade-INFO { background: #2196F3; }
.footer { position: fixed; bottom: 0; left: 0; right: 0; height: 40px; background: #1f2937;
          color: #d1d5db; display: flex; align-items: center; padding: 0 20px; z-index: 10;
          font-size: 13px; }
.l5-summary { margin: 0 0 12px; padding: 12px 14px; border: 1px solid #d1d5db;
              border-radius: 8px; background: #f8fafc; }
.l5-summary h3 { margin: 0 0 8px; font-size: 15px; font-weight: 600; color: #111827; }
.l5-counts { display: flex; flex-wrap: wrap; gap: 6px 16px; font-size: 13px; }
.l5-fact { font-size: 12px; color: #4b5563; margin-top: 6px; }
.l5-controls { margin: 10px 0; display: flex; flex-wrap: wrap; gap: 8px 12px;
               align-items: flex-end; font-size: 13px; }
.l5-controls label { display: flex; flex-direction: column; gap: 2px; font-size: 12px;
                     color: #4b5563; }
.l5-controls .l5-check { flex-direction: row; align-items: center; gap: 6px; }
.l5-controls input, .l5-controls select, .l5-controls button {
  font-size: 13px; padding: 4px 8px; border: 1px solid #d1d5db; border-radius: 4px;
  background: #fff; }
.l5-pager[hidden] { display: none !important; }
.disp-pill { display: inline-block; font-weight: 600; border: 1px solid #6b7280;
             border-radius: 4px; padding: 1px 7px; background: #fff; color: #111827; }
.disp-keep { border-style: dashed; }
.disp-review { background: #f3f4f6; }
.disp-remove { background: #e5e7eb; border-width: 2px; }
.l5-table-wrap { overflow-x: auto; }
.data-table.l5-table th, .data-table.l5-table td { vertical-align: top; }
@media (max-width: 800px) {
  .header { position: static; height: auto; min-height: 0; display: block;
            padding: 12px 16px; }
  .header h1 { display: block; margin: 0 0 4px; }
  .header .sample { display: block; max-width: 100%; overflow-wrap: anywhere;
                    word-break: break-word; }
  .summary { position: static; width: auto; height: auto; bottom: auto;
             border-right: none; border-bottom: 1px solid #e5e7eb;
             padding: 8px 0; }
  .main { margin-left: 0; padding: 14px 16px 16px; }
  .footer { position: static; height: auto; padding: 8px 16px; }
  .module .body { overflow-x: auto; }
  .l5-table-wrap { overflow-x: auto; }
  .data-table th, .data-table td { padding: 4px 6px; }
  body { overflow-x: hidden; }
}
@media print {
  .summary { position: static; width: auto; height: auto; }
  .main { margin-left: 0; }
  .header, .footer { position: static; }
  .l5-controls { display: none; }
}
"""


# ==============================================================================
# Module renderers
# ==============================================================================

def _render_module(anchor: str, title: str, status: str, body_html: str,
                   note: Optional[str] = None,
                   hide_status_badge: bool = False) -> str:
    # T-P5-a (fix7.01 batch 1): when hide_status_badge=True (L6 Summary), both
    # the coloured status icon and the [status] text badge are suppressed so the
    # panel carries no PASS/WARN/FAIL colour (PM: L6 is a summary, not a verdict).
    icon = '' if hide_status_badge else _status_icon_svg(status)
    _badge = '' if hide_status_badge else (
        f' <span style="margin-left:auto; color:{STATUS_COLOUR.get(status, "#666")}; '
        f'font-size:13px;">[{_escape(status)}]</span>')
    note_html = f'<p class="note">{_escape(note)}</p>' if note else ''
    return (
        f'<section class="module" id="{anchor}">'
        f'<h2>{icon} {_escape(title)}{_badge}</h2>'
        f'<div class="body">{note_html}{body_html}</div>'
        f'</section>'
    )


def _neutral_nav_mark() -> str:
    """Neutral left-nav marker that does not encode PASS/WARN/FAIL."""
    return (
        '<svg class="status-icon" viewBox="0 0 20 20" '
        'xmlns="http://www.w3.org/2000/svg" aria-hidden="true">'
        '<circle cx="10" cy="10" r="4" fill="#6b7280"/>'
        '</svg>'
    )


def _render_summary_nav(summary_items: List) -> str:
    """
    Render the fixed left navigation.

    Each item is (anchor, title, status) or
    (anchor, title, status, show_status_in_nav).
    """
    parts = ['<div class="summary"><h2>Summary</h2><ul>']
    for item in summary_items:
        if len(item) == 4:
            anchor, title, status, show_status = item
        else:
            anchor, title, status = item
            show_status = True
        icon = _status_icon_svg(status) if show_status else _neutral_nav_mark()
        parts.append(
            f'<li><a href="#{anchor}">{icon}<span>{_escape(title)}</span></a></li>'
        )
    parts.append('</ul></div>')
    return ''.join(parts)


# ==============================================================================
# Public API
# ==============================================================================

def generate_html_report(report_context: Dict, output_path: str) -> bool:
    """
    Render the FastQC-style HTML report.

    ``report_context`` is a dict produced by ``assess_graph.run_assess_graph``
    and carries every piece of information the template needs. Required keys:

        sample_name                : str
        version                    : str (e.g. '4.0.0')
        timestamp                  : ISO-8601 str
        overall_grade              : 'PASS'/'WARN'/'FAIL'
        modules                    : list[dict], see below

    Each module dict:
        id          : str (HTML anchor)
        title       : str (display name)
        status      : 'PASS'/'WARN'/'FAIL'
        body_html   : str (ready-to-insert HTML fragment)
        note        : Optional[str] (short caption under the title)

    Returns True on success.
    """
    sample_name = report_context.get('sample_name', 'sample')
    version = report_context.get('version', '4.0.0')
    timestamp = report_context.get('timestamp',
                                   datetime.now().strftime('%Y-%m-%d %H:%M:%S'))
    overall = report_context.get('overall_grade', 'PASS')
    modules = report_context.get('modules', [])
    banner_stats = report_context.get('banner_stats', {})

    summary_items = [
        (
            m['id'],
            m['title'],
            m['status'],
            bool(m.get('show_status_in_nav', True)),
        )
        for m in modules
    ]

    modules_html = []
    for m in modules:
        modules_html.append(
            _render_module(m['id'], m['title'], m['status'],
                           m.get('body_html', ''), m.get('note'),
                           hide_status_badge=bool(m.get('hide_status_badge', False)))
        )

    # Build key-metrics summary line
    if banner_stats:
        stats_parts = []
        if banner_stats.get('n_contigs'):
            stats_parts.append(f"{banner_stats['n_contigs']} contigs")
        if banner_stats.get('mean_coverage_pct'):
            stats_parts.append(f"{banner_stats['mean_coverage_pct']} avg coverage")
        if banner_stats.get('mean_depth_str'):
            stats_parts.append(f"{banner_stats['mean_depth_str']} mean depth")
        if banner_stats.get('node_path_str'):
            stats_parts.append(banner_stats['node_path_str'])
        if banner_stats.get('gene_str'):
            stats_parts.append(banner_stats['gene_str'])
        stats_line = (
            f'<div style="font-size:13px; font-weight:400; opacity:0.92; margin-top:4px;">'
            f'{" &nbsp;|&nbsp; ".join(_escape(s) for s in stats_parts)}</div>'
        ) if stats_parts else ''
    else:
        stats_line = ''

    # fix6.3 F5 (PM/advisor): L6 panel is summary-only (no layer grade table).
    # Retain this single top-of-report headline grade; authoritative grades also
    # in overall_score.tsv for batch aggregation.
    overall_banner = (
        f'<div class="overall-grade grade-{_escape(overall)}">'
        f'<div>'
        f'{_status_icon_svg(overall)}'
        f'<span>Overall Grade: <strong>{_escape(overall)}</strong></span>'
        f'</div>'
        f'{stats_line}'
        f'</div>'
    )

    html_doc = f"""<!DOCTYPE html>
<html lang="en"><head>
<meta charset="utf-8"/>
<title>MitoCart Assess Report — {_escape(sample_name)}</title>
<style>{_CSS}</style>
</head><body>
<header class="header">
  <h1>MitoCart Assess Report</h1>
  <span class="sample">Sample: <strong>{_escape(sample_name)}</strong></span>
</header>
{_render_summary_nav(summary_items)}
<main class="main">
  {overall_banner}
  {''.join(modules_html)}
</main>
<footer class="footer">
  <span>Produced by MitoCart v{_escape(version)} on {_escape(timestamp)}</span>
</footer>
</body></html>
"""

    try:
        with open(output_path, 'w', encoding='utf-8') as fh:
            fh.write(html_doc)
        return True
    except OSError:
        return False


def write_assess_data_txt(output_path: str, version: str,
                          data_modules: List[Dict]) -> bool:
    """
    Write the FastQC-style ``assess_data.txt``.

    Each entry in ``data_modules`` is:

        {
            'title'  : str,           # module display name
            'status' : str,           # PASS / WARN / FAIL
            'headers': List[str],     # optional column headers
            'rows'   : List[List]     # optional data rows
        }
    """
    try:
        with open(output_path, 'w', encoding='utf-8') as fh:
            fh.write(f'##MitoCart\t{version}\n')
            for m in data_modules:
                fh.write(f">>{m['title']}\t{m['status'].lower()}\n")
                headers = m.get('headers')
                if headers:
                    fh.write('#' + '\t'.join(str(h) for h in headers) + '\n')
                for row in m.get('rows', []):
                    fh.write('\t'.join('' if c is None else str(c) for c in row) + '\n')
                fh.write('>>END_MODULE\n')
        return True
    except OSError:
        return False


def write_summary_txt(output_path: str, sample_name: str,
                      summary_rows: List[Tuple[str, str]]) -> bool:
    """
    Write a one-row-per-module summary file (MultiQC-compatible).

    Each summary_row is (module_title, status).
    """
    try:
        with open(output_path, 'w', encoding='utf-8') as fh:
            for title, status in summary_rows:
                fh.write(f'{status}\t{title}\t{sample_name}\n')
        return True
    except OSError:
        return False


# ==============================================================================
# Body-html helpers (used by assess_graph to pre-render module bodies)
# ==============================================================================

def render_topology_body(metrics: dict, depth_gc: Optional[dict] = None,
                         gc_ref_stats: Optional[dict] = None,
                         graph_svg_path: Optional[str] = None) -> str:
    """Render L1: Graph Overview body (topology + depth/GC merged + topology graph)."""
    md = (depth_gc or {}).get('mean_depth', 0.0)
    sd = (depth_gc or {}).get('std_depth', 0.0)
    gc = (depth_gc or {}).get('gc_content')

    note = (
        '<p class="table-note">'
        '<strong>Table 1.</strong> L1 Graph Overview: topology metrics from GFA S/L lines '
        'plus depth and GC content. '
        '<em>Is closed</em>: no hanging nodes or isolated nodes. '
        '<em>Node types</em>: isolated (no links), dangling (1 link, one end open), '
        'simple (left_degree=1, right_degree=1), self_loop (circular, no external links), '
        'self_loop_simple (circular + 1 external link), hub (≥3 links or complex). '
        '<em>Mean depth ± SD</em>: length-weighted average ± standard deviation of per-segment '
        'depth tags (dp:f:, dp:i:, RC:i:/LN:i:). '
        '<em>GC content</em>: whole-graph GC percentage weighted by known bases. '
        'Node-level GC SD and family reference ranges are not shown in this report.'
        '</p>'
    )

    # Build node types summary: non-zero types sorted descending by count
    _type_keys = [
        ('isolated', metrics.get('node_type_isolated', 0)),
        ('dangling', metrics.get('node_type_dangling', 0)),
        ('simple', metrics.get('node_type_simple', 0)),
        ('self_loop', metrics.get('node_type_self_loop', 0)),
        ('self_loop_simple', metrics.get('node_type_self_loop_simple', 0)),
        ('hub', metrics.get('node_type_hub', 0)),
    ]
    _nonzero_types = [(t, c) for t, c in _type_keys if c > 0]
    _nonzero_types.sort(key=lambda x: x[1], reverse=True)
    node_types_str = ', '.join(f'{t}({c})' for t, c in _nonzero_types) if _nonzero_types else 'none'

    rows = [
        ('Contigs', metrics.get('contig_count', 0)),
        ('Links', metrics.get('link_count', 0)),
        ('Total length (bp)', metrics.get('total_length', 0)),
        ('N50 contig (bp)', metrics.get('N50_contig', 0)),
        ('Is closed', metrics.get('is_closed', False)),
        ('Node types', node_types_str),
        ('Connected components', metrics.get('connected_components', 0)),
    ]
    # L-A4: do not list Off-main / MAIN. Component gene-content facts (L-C)
    # are shown when present; cid 0 is not a main-graph proxy.
    _cc_counts = metrics.get('component_gene_content_counts') or {}
    if _cc_counts:
        _cc_disp = ', '.join(
            f'{k}={_cc_counts.get(k, 0)}'
            for k in ('MT_PT_DUAL', 'MT_ONLY', 'PT_ONLY', 'NO_GENE')
        )
        rows.append(
            ('Component gene content',
             f"{metrics.get('n_components', sum(_cc_counts.values()))} unique "
             f"({_cc_disp}); see L1/L1_node_components.tsv"))
    if depth_gc:
        if md and md > 0:
            mean_depth_str = f'{md:.2f} ± {sd:.2f}x'
        else:
            mean_depth_str = 'N/A (no depth tags in GFA — run assembler with depth output or provide --reads)'
        if gc is not None:
            gc_str = f'{gc:.2f}%'
        else:
            gc_str = 'N/A'
        rows.append(('Mean depth ± SD', mean_depth_str))
        rows.append(('GC content', gc_str))

    table_html = _render_kv_table(rows)

    graph_html = ''
    if graph_svg_path:
        _svg_content = _embed_svg(graph_svg_path)
        if _svg_content:
            graph_html = (
                '<details style="margin:8px 0;">'
                '<summary style="cursor:pointer;font-weight:bold;font-size:13px;color:#374151;">'
                'Graph Topology (Bandage)</summary>'
                '<div class="figure-container" style="padding:4px 0 8px;text-align:center;">'
                f'{_svg_content}'
                '</div></details>'
            )
    return note + table_html + graph_html


def render_gene_body(gene_summary: Optional[dict],
                     gene_svg_path: Optional[str] = None) -> str:
    """Render L2: Gene Completeness body with core-gene stats and heatmap."""
    if gene_summary is None:
        return (
            '<p class="note">Gene completeness assessment was not executed. '
            'Provide --taxon or --proteins to enable this layer.</p>'
        )
    total = gene_summary.get('total_expected', 0)
    complete = gene_summary.get('complete_count', 0)
    partial = gene_summary.get('partial_count', 0)
    low_quality = gene_summary.get('low_quality_count', 0)
    missing = gene_summary.get('missing_count', 0)
    core_total = gene_summary.get('core_total', 0)
    core_complete = gene_summary.get('core_complete', 0)
    core_missing = gene_summary.get('core_missing', [])
    core_partial = gene_summary.get('core_partial', [])

    default_ref = gene_summary.get('default_reference', False)
    default_note = (
        '<p class="note" style="color:#92400e; background:#fffbeb; padding:6px 10px; '
        'border-radius:4px; font-size:12px; margin-bottom:10px;">'
        'Using default reference: <strong>Oryza sativa</strong> protein set. '
        'Specify <code>--taxon</code> for taxon-specific gene completeness assessment.'
        '</p>'
    ) if default_ref else ''

    parts = []
    parts.append(default_note)

    # Table note (above table)
    core_gene_note = ''
    if missing > 0 and core_total > 0:
        core_gene_note = (
            f'Core gene set: {core_total} conserved angiosperm mitochondrial genes '
            '(present in &ge;80% of sampled angiosperms). '
        )
    summary_note = (
        '<p class="table-note">'
        '<strong>Table 2.</strong> L2 Gene completeness summary. '
        f'Reference protein set: {total} genes. '
        f'{core_gene_note}'
        '<em>Complete</em>: identity &ge;75% AND coverage &ge;80%. '
        '<em>Partial</em>: identity &ge;75% OR coverage &ge;80% (one threshold met, not both). '
        '<em>Low_quality</em>: identity &lt;75% AND coverage &lt;80%. '
        '<em>Missing</em>: no BLAST hit found.'
        '</p>'
    )

    # Summary key-value table
    rows = [
        ('Reference genes (total)', total),
        ('Genes complete', f'{complete} / {total}'),
        ('Genes partial', partial),
        ('Genes low_quality', low_quality),
        ('Genes missing', missing),
    ]
    parts.append(summary_note)
    parts.append(_render_kv_table(rows))

    # Heatmap image in collapsible section (SVG preferred, PNG fallback)
    heatmap_path = gene_summary.get('heatmap_path')
    _heatmap_content = ''
    if heatmap_path:
        _svg_hp = heatmap_path
        if not _svg_hp.endswith('.svg'):
            _svg_hp = os.path.splitext(heatmap_path)[0] + '.svg'
        _png_hp = os.path.splitext(_svg_hp)[0] + '.png'

        if os.path.exists(_svg_hp):
            _heatmap_content = _embed_svg(_svg_hp) or ''
        if not _heatmap_content and os.path.exists(_png_hp):
            _b64 = _embed_png_as_base64(_png_hp)
            if _b64:
                _heatmap_content = (
                    f'<img src="data:image/png;base64,{_b64}" '
                    f'style="width:100%;max-width:900px;height:auto;" alt="Gene Heatmap"/>'
                )
        elif not _heatmap_content and heatmap_path and os.path.exists(heatmap_path):
            import base64
            with open(heatmap_path, 'rb') as img_fh:
                b64 = base64.b64encode(img_fh.read()).decode('ascii')
            _heatmap_content = (
                f'<img src="data:image/png;base64,{b64}" '
                f'style="width:100%;max-width:900px;height:auto;" alt="Gene Heatmap"/>'
            )

    if _heatmap_content:
        parts.append(
            '<details style="margin:8px 0;">'
            '<summary style="cursor:pointer;font-weight:bold;font-size:13px;color:#374151;">'
            'Gene Completeness Heatmap</summary>'
            '<div class="figure-container" style="padding:4px 0 8px;text-align:center;">'
            f'{_heatmap_content}'
            '</div></details>'
        )

    # Simplified classification summary table
    # Prefer authoritative gene lists from gene_completeness_summary.txt (multi-exon aware).
    # Fall back to row-level TSV derivation if authoritative lists are unavailable.
    from collections import Counter
    gene_rows = gene_summary.get('gene_rows') or []

    auth_complete   = gene_summary.get('auth_complete_genes')  # list or None
    auth_partial    = gene_summary.get('auth_partial_genes')
    auth_low_quality = gene_summary.get('auth_low_quality_genes')
    auth_missing    = gene_summary.get('auth_missing_genes')

    if auth_complete is not None:
        # Use authoritative lists from summary.txt (correct multi-exon aggregation).
        # Compute copy counts from raw TSV rows using the authoritative classification.
        complete_set    = set(auth_complete)
        partial_set     = set(auth_partial or [])
        low_quality_set = set(auth_low_quality or [])
        missing_set     = set(auth_missing or [])

        complete_copy_count: Counter = Counter()
        partial_copy_count: Counter = Counter()
        lq_copy_count: Counter = Counter()
        for g in gene_rows:
            name   = g.get('gene', '')
            status = (g.get('status') or '').strip()
            if not name:
                continue
            if name in complete_set and status == 'Complete':
                complete_copy_count[name] += 1
            elif name in partial_set and status == 'Partial':
                partial_copy_count[name] += 1
            elif name in low_quality_set and status == 'Low_quality':
                lq_copy_count[name] += 1

        def _auth_gene_list(gene_list, copy_counter):
            genes = sorted(gene_list)
            if not genes:
                return 'none'
            parts_g = []
            for g in genes:
                c = copy_counter.get(g, 0)
                parts_g.append(f'{g}({c})' if c > 1 else g)
            return ', '.join(parts_g)

        complete_genes_list   = sorted(auth_complete)
        partial_genes_list    = sorted(auth_partial or [])
        low_quality_genes_list = sorted(auth_low_quality or [])
        missing_genes_list    = sorted(auth_missing or [])

        cls_table = (
            '<p class="table-note"><strong>Table 3.</strong> Gene classification detail. '
            'Classification criteria: '
            '<em>Complete</em>: identity &ge;75% AND coverage &ge;80%. '
            '<em>Partial</em>: identity &ge;75% OR coverage &ge;80% (one threshold met, not both). '
            '<em>Low_quality</em>: identity &lt;75% AND coverage &lt;80%. '
            '<em>Missing</em>: no BLAST hit found.</p>'
            '<table class="data-table" style="margin-top:10px;">'
            '<thead><tr><th>Classification</th><th>Genes</th></tr></thead>'
            '<tbody>'
            f'<tr><td><strong>Complete ({len(complete_genes_list)})</strong></td>'
            f'<td style="word-break:break-all;">'
            f'{_escape(_auth_gene_list(complete_genes_list, complete_copy_count))}</td></tr>'
            f'<tr><td><strong>Partial ({len(partial_genes_list)})</strong></td>'
            f'<td style="word-break:break-all;">'
            f'{_escape(_auth_gene_list(partial_genes_list, partial_copy_count))}</td></tr>'
            f'<tr><td><strong>Low_quality ({len(low_quality_genes_list)})</strong></td>'
            f'<td style="word-break:break-all;">'
            f'{_escape(_auth_gene_list(low_quality_genes_list, lq_copy_count))}</td></tr>'
            f'<tr><td><strong>Missing ({len(missing_genes_list)})</strong></td>'
            f'<td style="word-break:break-all;">'
            f'{_escape(", ".join(missing_genes_list) if missing_genes_list else "none")}</td></tr>'
            '</tbody></table>'
        )
        parts.append(cls_table)

    elif gene_rows:
        # Fallback: derive classification from raw TSV rows (no multi-exon aggregation)
        gene_best: dict = {}
        for g in gene_rows:
            name = g.get('gene', '')
            status = g.get('status', '')
            if not name:
                continue
            prev = gene_best.get(name, '')
            pri = {'Complete': 3, 'Partial': 2, 'Missing': 1, 'Low_quality': 1}
            if pri.get(status, 0) > pri.get(prev, 0):
                gene_best[name] = status

        gene_copies_best: Counter = Counter()
        for g in gene_rows:
            name = g.get('gene', '')
            status = g.get('status', '')
            if not name:
                continue
            best = gene_best.get(name, '')
            if status == best:
                gene_copies_best[name] += 1

        def _gene_list(status_key):
            genes = sorted(g for g, s in gene_best.items() if s == status_key)
            if not genes:
                return 'none'
            parts_g = []
            for g in genes:
                c = gene_copies_best[g]
                parts_g.append(f'{g}({c})' if c > 1 else g)
            return ', '.join(parts_g)

        complete_genes_fb = [g for g, s in gene_best.items() if s == 'Complete']
        partial_genes_fb = [g for g, s in gene_best.items() if s == 'Partial']
        lq_genes_fb = [g for g, s in gene_best.items() if s == 'Low_quality']
        missing_genes_list_fb = [g for g, s in gene_best.items() if s == 'Missing']

        cls_table = (
            '<p class="table-note"><strong>Table 3.</strong> Gene classification detail. '
            'Classification criteria: '
            '<em>Complete</em>: identity &ge;75% AND coverage &ge;80%. '
            '<em>Partial</em>: identity &ge;75% OR coverage &ge;80% (one threshold met, not both). '
            '<em>Low_quality</em>: identity &lt;75% AND coverage &lt;80%. '
            '<em>Missing</em>: no BLAST hit found.</p>'
            '<table class="data-table" style="margin-top:10px;">'
            '<thead><tr><th>Classification</th><th>Genes</th></tr></thead>'
            '<tbody>'
            f'<tr><td><strong>Complete ({len(complete_genes_fb)})</strong></td>'
            f'<td style="word-break:break-all;">{_escape(_gene_list("Complete"))}</td></tr>'
            f'<tr><td><strong>Partial ({len(partial_genes_fb)})</strong></td>'
            f'<td style="word-break:break-all;">{_escape(_gene_list("Partial"))}</td></tr>'
            f'<tr><td><strong>Low_quality ({len(lq_genes_fb)})</strong></td>'
            f'<td style="word-break:break-all;">{_escape(_gene_list("Low_quality"))}</td></tr>'
            f'<tr><td><strong>Missing ({len(missing_genes_list_fb)})</strong></td>'
            f'<td style="word-break:break-all;">{_escape(_gene_list("Missing"))}</td></tr>'
            '</tbody></table>'
        )
        parts.append(cls_table)

    # Gene distribution SVG (moved from L5)
    if gene_svg_path and os.path.isfile(gene_svg_path):
        _gsvg = _embed_svg(gene_svg_path)
        if _gsvg:
            parts.append(
                '<details style="margin:8px 0;">'
                '<summary style="cursor:pointer;font-weight:bold;font-size:13px;color:#374151;">'
                'Gene Distribution on Graph</summary>'
                '<div style="text-align:center;padding:8px 0;">'
                f'{_gsvg}'
                '</div></details>'
            )

    return '\n'.join(parts)


def _format_bait_label(r: dict) -> str:
    """Format a human-readable bait label for the assessment table.

    Length and mode information are shown in their own dedicated columns, so
    this label only contains the bait identity (node name or path description).
    """
    mode = r.get('bait_mode', 'node')
    core = r.get('node_id', r.get('core_node', ''))
    us = r.get('upstream_context', '(none)')
    ds = r.get('downstream_context', '(none)')

    if mode in ('node', 'path link', 'junction', 'loop_junction'):
        # Node name only; length is in the Bait Length column
        return _escape(core)
    else:
        # Path bait: show upstream -> core -> downstream
        us_label = us.split('@')[0] if us != '(none)' else '(none)'
        ds_label = ds.split('@')[0] if ds != '(none)' else '(none)'
        return f'{_escape(us_label)} &rarr; {_escape(core)} &rarr; {_escape(ds_label)}'


def _node_label(r: dict, hub_info: dict) -> str:
    """Format the Node column label with Hub/SelfLoop annotations."""
    core = r.get('node_id', r.get('core_node', ''))
    info = hub_info.get(core)
    if info:
        return f'{_escape(core)}<br/><span style="font-size:11px;color:#6b7280;">{_escape(info)}</span>'
    return _escape(core)


def _hub_conformer_summary(node_rows: List[dict]) -> str:
    """Generate Hub Node Conformer Summary text (v4.6.2).

    Lists all paths per hub node sorted by read support descending.
    Format: node_id (N paths): path1 (X reads), path2 (Y reads), ...
    """
    from collections import defaultdict
    hub_paths = defaultdict(list)
    for r in node_rows:
        if r.get('bait_mode') == 'path':
            hub_paths[r.get('node_id', r.get('core_node', ''))].append(r)

    if not hub_paths:
        return ''

    lines = ['<div style="background:#f8fafc;border:1px solid #e2e8f0;'
             'border-radius:4px;padding:10px;margin:10px 0;">',
             '<strong>Hub Node Path Summary:</strong><ul style="margin:4px 0 0;padding-left:18px;">']

    for node, paths in sorted(hub_paths.items()):
        sorted_paths = sorted(paths, key=lambda p: p.get('n_support', 0), reverse=True)
        n = len(sorted_paths)
        if n == 0:
            continue
        path_parts = []
        for p in sorted_paths:
            label = _format_bait_label(p)
            count = p.get('n_support', 0)
            path_parts.append(f'{label} ({count})')
        desc = ', '.join(path_parts)
        lines.append(f'<li><strong>{_escape(node)}</strong> ({n} paths): {desc}</li>')

    lines.append('</ul></div>')
    return '\n'.join(lines)


def render_node_path_assessment_body(node_rows: List[dict], plots_dir: str,
                                     quality_svg_path: Optional[str] = None,
                                     depth_clustering_png: Optional[str] = None,
                                     quadrant_svg_path: Optional[str] = None,
                                     per_node_synthesis: Optional[dict] = None) -> str:
    """Render L3: Node-Path Assessment panel (fix6.4 Phase2).

    Main panel: node_id-grouped table (D1/D2/Het/L3 Verdict, <=10 cols).
    Depth Profiles: per-node collapsible blocks with D1/D2 metric cards,
    depth SVG, and het sub-tables.
    Optional quadrant scatter and quality graph visualization.
    """
    if not node_rows:
        return '<p class="note">No node-path assessment data available.</p>'

    from collections import defaultdict, OrderedDict

    # Group rows by node_id, preserving order
    node_groups = OrderedDict()
    hub_info = {}
    for r in node_rows:
        core = r.get('node_id', r.get('core_node', ''))
        if core not in node_groups:
            node_groups[core] = []
        node_groups[core].append(r)

    # Determine node-type annotations for the Node column label
    for core, rows in node_groups.items():
        unit_types = set(r.get('unit_type', '') for r in rows)
        n_paths = sum(1 for r in rows if r.get('bait_mode') == 'path')
        has_self_loop = any(t in ('self_loop_node', 'self_loop_junction') for t in unit_types)
        if n_paths > 0 and has_self_loop:
            hub_info[core] = f'(Hub+SelfLoop, {n_paths}p)'
        elif n_paths > 0:
            hub_info[core] = f'(Hub, {n_paths}p)'
        elif has_self_loop:
            # Pure self_loop or self_loop_simple
            if any(t == 'self_loop_simple' or t == 'link_bait' for t in unit_types):
                hub_info[core] = '(SelfLoop+Link)'
            else:
                hub_info[core] = '(SelfLoop)'
        elif any(t == 'dangling' for t in unit_types):
            hub_info[core] = '(Dangling)'
        elif any(t == 'isolated' for t in unit_types):
            hub_info[core] = '(Isolated)'

    # Sort Hub path rows by n_support descending within each group
    for core in node_groups:
        node_groups[core].sort(
            key=lambda r: (
                0 if r.get('bait_mode') == 'node' else
                (1 if r.get('bait_mode') == 'path link' else 2),
                -r.get('n_support', 0)
            )
        )

    conformer_html = ''

    # Get threshold and the ratio that realized it. Default 0.20 matches an
    # omitted CLI argument. Per-bait support_ratio is a different field.
    thr = node_rows[0].get('support_threshold', 0) if node_rows else 0
    _ratio_raw = node_rows[0].get('support_threshold_ratio', 0.20) if node_rows else 0.20
    try:
        _ratio_value = float(_ratio_raw)
    except (TypeError, ValueError):
        _ratio_value = 0.20
    _ratio_pct = ('%d%%' % int(round(_ratio_value * 100))
                  if abs(_ratio_value * 100 - round(_ratio_value * 100)) < 1e-6
                  else '%.2f%%' % (_ratio_value * 100))

    # ---- Depth Clustering overview (OPT-1) ----
    clustering_html = ''
    clustering_html = ''
    if depth_clustering_png and os.path.exists(depth_clustering_png):
        if depth_clustering_png.endswith('.svg'):
            _dc_svg = _embed_svg(depth_clustering_png)
            if _dc_svg:
                clustering_html = (
                    '<details style="margin:8px 0;">'
                    '<summary style="cursor:pointer;font-weight:bold;font-size:13px;color:#374151;">'
                    'Depth Clustering</summary>'
                    '<div class="figure-container" style="padding:4px 0 8px;text-align:center;">'
                    f'{_dc_svg}'
                    '</div></details>'
                )
        else:
            _dc_b64 = _embed_png_as_base64(depth_clustering_png)
            if _dc_b64:
                clustering_html = (
                    '<details style="margin:8px 0;">'
                    '<summary style="cursor:pointer;font-weight:bold;font-size:13px;color:#374151;">'
                    'Depth Clustering</summary>'
                    '<div class="figure-container" style="padding:4px 0 8px;text-align:center;">'
                    f'<img src="data:image/png;base64,{_dc_b64}" '
                    'style="width:100%;max-width:800px;height:auto;" '
                    'alt="Depth Clustering"/>'
                    '</div></details>'
                )

    # ---- L3 three flat tables (fix6.5 L3 viz v1.1 P3 / v1.2 per-node model) ----
    from . import l3_schema as _l3schema
    from .l3_synthesis import natural_node_id_key as _nkey_tbl, per_node_to_synthesis_row

    if per_node_synthesis is None:
        from .l3_synthesis import build_per_node_synthesis
        per_node_synthesis = build_per_node_synthesis(node_rows, [], [])

    _sorted_nids = sorted(per_node_synthesis.keys(), key=_nkey_tbl)

    # BSE method banner + FAQ (v1.3)
    _banner = (
        '<div style="background:#e8f5e9;border:1px solid #c8e6c9;padding:8px 12px;'
        'border-radius:4px;margin:8px 0;font-size:12px;">'
        f'<strong>BSE r3/r4 seam-centric</strong> &mdash; '
        f'threshold = max(3, {_ratio_pct} &times; graph_median_depth) = <strong>{thr}</strong>. '
        'L3 module grade = worst(node bait continuity_grade); '
        'path/junction evidence is informational (P1a).'
        '<details style="margin-top:8px;">'
        '<summary style="cursor:pointer;font-weight:bold;color:#1B5E20;">'
        'BSE FAQ (7 questions)</summary>'
        '<ol style="margin:6px 0 0 18px;font-size:11px;line-height:1.45;color:#374151;">'
        '<li><strong>Anchor length?</strong> Fixed boundary_size=3000 bp; '
        'neighbors shorter than 3000 bp use full length (take_anchor).</li>'
        '<li><strong>Extension toward Hub?</strong> Composite bait = U_anchor (neighbor 3&prime; '
        '3000 bp) + hub core full length + D_anchor (neighbor 5&prime; 3000 bp); '
        'seam_u at U&harr;core, seam_d at core&harr;D.</li>'
        '<li><strong>Node vs Path?</strong> Node bait: D1+D2+Het on full length. '
        'Path composite: BSE seam bridging only; Table 2 shows BSE metrics (not D1/D2).</li>'
        '<li><strong>Why U/D &rarr; Hub?</strong> Bait is a path through the hub; '
        'seams are fixed at hub boundaries (r4 geometry).</li>'
        '<li><strong>Verdict mapping?</strong> seams_bridged &rarr; PASS_CONTINUOUS; '
        '<strong>short_core_spanned &rarr; PASS_CONTINUOUS</strong> (short core spanned by one read); '
        'one_seam_gap &rarr; WARN_JUNCTION_GAP; no_bridge &rarr; WARN_DISCONTINUITY.</li>'
        '<li><strong>stop_reason?</strong> Diagnostic label after scanning both seams: '
        'short core (&lt;500 bp) spanned &rarr; short_core_spanned; both proved &rarr; '
        'seams_bridged; one fail &rarr; one_seam_gap; both fail &rarr; no_bridge. '
        'Note: n_bridge may &ge; threshold yet still no_bridge when flank proof fails '
        '(edge_4 MINORITY 4/4 example).</li>'
        '<li><strong>Path Het?</strong> Not in v1.3; path continuity is BSE-only. '
        'Het-centric path evaluation deferred to fix6.6 RFC.</li>'
        '</ol></details>'
        '</div>'
    )

    # Table 1: Node Interior (v1.3.1: core-region metrics; D1 depth column; combined read counts)
    _t1_parts = [
        '<h4 style="font-size:13px;color:#1f2937;margin:12px 0 4px;">Table 1 &mdash; Node Interior (core region)</h4>',
        '<p style="font-size:11px;color:#6b7280;margin:0 0 6px;">'
        'Node-level continuity focuses on the <strong>core interior</strong>: all sliding windows '
        'except consecutive <code>low</code>/<code>zero</code> runs from each end (boundary taper). '
        'D2/Het/Grade are <strong>core-only</strong> verdicts (fix6.6); boundary continuity is assessed by BSE (Table 2). '
        'D1 is keyed on <code>node_mean_depth</code> vs support threshold '
        f'(thr={thr}).</p>',
        '<table class="data-table"><thead><tr>'
        '<th>Node</th><th>Type</th><th>Length</th>'
        '<th>n_R_FL/n_R_SP</th><th>mean_depth&plusmn;sd</th><th>D1</th>'
        '<th>zero_win<sub>core</sub></th><th>low_win<sub>core</sub></th><th>D2</th>'
        '<th>Het</th><th>n_var</th><th>Grade</th>'
        '</tr></thead><tbody>',
    ]
    _mono = '#1f2937'
    _warn_orange = '#EF6C00'

    def _t1_topo_warn(interior: dict) -> bool:
        """fix6.9-post P4: topology warn colouring from graph_topology (T-B).

        L-A4: isolated/dangling only. Do not colour MAIN/OFF-MAIN.
        """
        gt = interior.get('graph_topology', '')
        return gt in ('dangling', 'isolated')

    def _t1_d1_warn(d1: str) -> bool:
        return d1 in ('WARN_LOW_SUPPORT', 'WARN_NO_SUPPORT')

    def _t1_d2_warn(node_r: dict) -> bool:
        vc = node_r.get('verdict_continuity', '') or ''
        return 'WARN' in vc or 'SKIP' in vc

    for nid in _sorted_nids:
        interior = per_node_synthesis[nid]['interior']
        _nid = nid
        _utype = interior.get('unit_type', '')
        _blen = interior.get('bait_total_length', 0)
        _d1 = interior.get('verdict_support', '')
        _gt = interior.get('graph_topology', '')
        _type_color = _warn_orange if _gt in ('dangling', 'isolated') else _mono
        _nfl = interior.get('n_R_FL', '')
        _nsp = interior.get('n_R_SP', '')
        _rfl_nsp = f'{_nfl}/{_nsp}'
        _mean_d = interior.get('node_mean_depth', '')
        _sd_d = interior.get('node_depth_sd', '')
        if isinstance(_mean_d, (int, float)) and _mean_d != '':
            if isinstance(_sd_d, (int, float)):
                _depth_cell = f'{float(_mean_d):.2f} ± {float(_sd_d):.2f}'
            else:
                _depth_cell = f'{float(_mean_d):.2f}'
        else:
            _depth_cell = ''
        _zwc = interior.get('zero_window_count_core', '')
        _lwc = interior.get('low_window_count_core', '')
        node_r = {'verdict_support': _d1, 'verdict_continuity': interior.get('verdict_continuity', ''),
                  'l3_verdict': interior.get('l3_verdict', ''), 'het_verdict': interior.get('het_verdict', ''),
                  'alt_haplotype_freq': interior.get('alt_haplotype_freq', 0.0),
                  'single_site_max_alt_freq': interior.get('single_site_max_alt_freq', 0.0),
                  'n_variant_sites': interior.get('n_variant_sites', 0),
                  'bait_mode': 'node',
                  'evidence_source': 'bse_seam_bridged' if interior.get('terminal_vouched') else ''}
        _het = _l3_row_het_summary(node_r)
        # fix6.9 T2/D4: WARN-colour het cell; n_var = variant-site basis count.
        _het_color = '#B45309' if _l3_row_het_warn(node_r) else _mono
        _nvar = interior.get('n_variant_sites', 0) or 0
        _nvar_disp = str(_nvar) if (_nvar and int(_nvar) > 0) else '—'
        _grade = interior.get('continuity_grade', '')
        _gc = STATUS_COLOUR.get(_grade, '#9E9E9E')
        _d2_label = _l3_row_d2_label(node_r)
        if node_r.get('evidence_source') == 'bse_seam_bridged':
            _d2_label += ' (vouched)'
        _d1_color = _warn_orange if _t1_d1_warn(_d1) else _mono
        _d2_color = _warn_orange if _t1_d2_warn(node_r) else _mono
        _t1_parts.append(
            f'<tr style="background:#f9fafb;">'
            f'<td style="white-space:nowrap;font-weight:bold;">{_escape(_nid)}</td>'
            f'<td style="color:{_type_color};">{_escape(_utype)}</td>'
            f'<td style="text-align:right;">{_blen:,}</td>'
            f'<td style="text-align:center;">{_escape(_rfl_nsp)}</td>'
            f'<td style="text-align:right;font-size:11px;">{_escape(_depth_cell)}</td>'
            f'<td style="color:{_d1_color};">{_escape(_d1)}</td>'
            f'<td style="text-align:center;">{_escape(str(_zwc))}</td>'
            f'<td style="text-align:center;">{_escape(str(_lwc))}</td>'
            f'<td style="color:{_d2_color};">{_escape(_d2_label)}</td>'
            f'<td style="color:{_het_color};font-weight:{"bold" if _l3_row_het_warn(node_r) else "normal"};white-space:nowrap;">{_escape(_het)}</td>'
            f'<td style="text-align:center;">{_escape(_nvar_disp)}</td>'
            f'<td style="color:{_gc};font-weight:bold;">{_escape(_grade)}</td>'
            f'</tr>'
        )
    _t1_parts.append('</tbody></table>')

    # Table 2: Path / BSE (v1.3: junction dual-row via canonical builder)
    from .l3_synthesis import build_path_junction_rows as _pj_rows
    _junction_src = []
    for nid in _sorted_nids:
        _junction_src.extend(per_node_synthesis[nid].get('junctions', []))
    _pj_list = _pj_rows(per_node_synthesis, _junction_src)

    def _na_cell(val):
        if val is None:
            return 'N/A'
        return _escape(str(val)) if val != '' else ''

    _t2_parts = [
        '<h4 style="font-size:13px;color:#1f2937;margin:12px 0 4px;">Table 2 &mdash; Path / BSE (Junction)</h4>',
        '<table class="data-table"><thead>'
        '<tr>'
        '<th rowspan="2">hub_node</th><th rowspan="2">Unit</th>'
        '<th rowspan="2">link</th><th rowspan="2">directed_segment</th>'
        '<th colspan="2" style="text-align:center;border-bottom:1px solid #d1d5db;">seam</th>'
        '<th colspan="2" style="text-align:center;border-bottom:1px solid #d1d5db;">path</th>'
        '<th colspan="3" style="text-align:center;border-bottom:1px solid #d1d5db;">junction</th>'
        '</tr><tr>'
        '<th>n_bridge</th><th>seam_proved</th>'
        '<th>stop_reason</th><th>path_class</th>'
        '<th>max_n_bridge <span style="font-weight:normal;font-size:9px;">(info)</span></th>'
        '<th>junction_proved</th><th>verdict</th>'
        '</tr></thead><tbody>',
    ]
    _prev_hub = None
    _prev_uid = None
    for row in _pj_list:
        _hub = row.get('hub_node', '')
        _uid = row.get('unit_id', '')
        _pc = row.get('path_class', '')
        _pc_color = '#9ca3af'
        if _pc == 'MINORITY_REPEAT_PATH':
            _pc_color = '#7c3aed'
        elif _pc == 'JUNCTION_GAP':
            _pc_color = '#EF6C00'
        # T-P2 (fix7.01 batch 1): colour the verdict column (PM 2nd-round), via
        # the _t2_verdict_color helper (decoupled from path_class colour).
        _verdict_color = _t2_verdict_color(row.get('verdict', ''))

        _hub_cell = ''
        if _hub != _prev_hub:
            n_hub_rows = sum(1 for r in _pj_list if r.get('hub_node') == _hub)
            _hub_cell = (
                f'<td rowspan="{n_hub_rows}" style="white-space:nowrap;font-size:11px;'
                f'font-weight:bold;vertical-align:top;">{_escape(_hub)}</td>'
            )
            _prev_hub = _hub

        _uid_cell = ''
        if _uid != _prev_uid:
            n_sub = sum(1 for r in _pj_list if r.get('unit_id') == _uid)
            _uid_cell = (
                f'<td rowspan="{n_sub}" style="white-space:nowrap;font-size:11px;'
                f'vertical-align:top;">{_escape(_uid)}</td>'
            )
            _prev_uid = _uid

        _sr = row.get('stop_reason', '')
        _nb = row.get('n_bridge', '')
        _sp = row.get('seam_proved', '')
        _t2_parts.append(
            f'<tr>{_hub_cell}{_uid_cell}'
            f'<td style="font-size:10px;">{_escape(row.get("link",""))}</td>'
            f'<td style="font-size:10px;white-space:nowrap;">{_escape(row.get("directed_segment",""))}</td>'
            f'<td style="text-align:center;">{_na_cell(_nb)}</td>'
            f'<td style="text-align:center;font-size:10px;">{_na_cell(_sp)}</td>'
            f'<td style="font-size:11px;">{_escape(str(_sr))}</td>'
            f'<td style="color:{_pc_color};font-weight:bold;font-size:11px;">'
            f'{_escape(_pc)}</td>'
            f'<td style="text-align:center;">{_escape(str(row.get("max_n_bridge","")))}</td>'
            f'<td style="text-align:center;font-size:10px;">'
            f'{_escape(str(row.get("junction_proved","")))}</td>'
            f'<td style="color:{_verdict_color};font-weight:bold;font-size:11px;">'
            f'{_escape(row.get("verdict",""))}</td>'
            f'</tr>'
        )
    _t2_parts.append('</tbody></table>')
    _t2_parts.append(
        '<p style="font-size:11px;color:#6b7280;margin:4px 0 8px;">'
        '<strong>Legend (three-layer semantics):</strong><br>'
        '<strong>seam</strong> (per-path, per-side): <code>n_bridge</code> = bridging reads at this seam; '
        '<code>seam_proved</code> = n_bridge &ge; BSE depth_threshold + flank criterion. '
        'The bridging support pool is the <strong>high-quality R_FL / R_SP</strong> reads only '
        '(long bait &rarr; R_FL, short bait &rarr; R_SP; R_PL / R_LOCAL are excluded).<br>'
        '<strong>path</strong> (per-path, both sides): <code>stop_reason</code> = diagnostic after scanning '
        'present seams (seams_bridged / one_seam_gap / no_bridge / short_core_spanned); '
        '<code>path_class</code> = ROUTING_OK / JUNCTION_GAP / MINORITY_REPEAT_PATH.<br>'
        '<strong>junction</strong> (shared meeting point): <code>junction_proved</code> = seam proof '
        'aggregation (fix6.7.2 <code>proved_any</code>: hub&harr;hub passes when '
        '<strong>either</strong> side&rsquo;s seam is proved; hub&harr;simple / unilateral: any / single '
        'seam proved); <code>max_n_bridge</code> is informational only (does <strong>not</strong> drive '
        'junction_proved); <code>verdict</code> = PASS_JUNCTION / WARN_JUNCTION_GAP.<br>'
        '<em>Note:</em> a junction <code>verdict=PASS_JUNCTION</code> can coexist with an individual '
        'path showing <code>seam_proved=false</code> &mdash; a <code>MINORITY_REPEAT_PATH</code> '
        '(a minority repeat route) does not negate the main proved connection; read the per-path rows '
        'for detail rather than reading this as a contradiction.<br>'
        '<strong>Single-side link</strong> (dangling / self-loop): only one seam exists; '
        'the absent side shows N/A (= no junction at that end, not a bridge failure).'
        '</p>'
    )

    # Table 3 HTML removed — synthesis in Supplementary Materials (P2-2)

    main_panel_html = (
        _banner + '\n'
        + '\n'.join(_t1_parts) + '\n'
        + '\n'.join(_t2_parts)
    )

    # ---- Supplementary Materials (P1-3) ----
    from .l3_synthesis import natural_node_id_key as _nkey

    # T-P3 (fix7.01 batch 1): a node whose incident junction rollup is WARN is
    # also surfaced in the WARN folding box, even if its own continuity_grade is
    # PASS (hybrid edge_3/edge_5). Pure presentation grouping — no TSV/grade change.
    warn_nodes = [nid for nid in _sorted_nids
                  if _supp_node_is_warn(per_node_synthesis[nid]['interior'])]
    pass_nodes = [nid for nid in _sorted_nids if nid not in warn_nodes]

    def _path_class_color(pc):
        if pc == 'MINORITY_REPEAT_PATH':
            return '#7c3aed'
        if pc == 'JUNCTION_GAP':
            return '#EF6C00'
        return '#9ca3af'

    _APPENDIX_LETTERS = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'

    def _render_supplementary_dossier(nid, default_open=True):
        pns = per_node_synthesis[nid]
        interior = pns['interior']
        node_r = {'verdict_support': interior.get('verdict_support', ''),
                  'verdict_continuity': interior.get('verdict_continuity', ''),
                  'l3_verdict': interior.get('l3_verdict', ''),
                  'het_verdict': interior.get('het_verdict', ''),
                  'continuity_grade': interior.get('continuity_grade', ''),
                  'grade_driver': interior.get('grade_driver', '')}
        node_verdict, _ = _l3_row_l3_display(node_r)
        _grade = interior.get('continuity_grade', '')
        _driver = interior.get('grade_driver', '') or 'clean'
        n_paths = len(pns.get('incident_paths', []))
        label = (f"{nid} ({1 + n_paths} unit{'s' if n_paths else ''}) "
                 f"[Grade: {_grade} | verdict: {node_verdict} | driver: {_driver}]")
        _open_attr = ' open' if default_open else ''
        parts = [
            f'<details style="margin:4px 0 4px 16px;"{_open_attr}>'
            f'<summary style="cursor:pointer;font-size:12px;color:#374151;">'
            f'{_escape(label)}</summary><div style="padding:4px 0 8px;">',
        ]

        _app_idx = 0

        def _next_letter():
            nonlocal _app_idx
            letter = _APPENDIX_LETTERS[_app_idx] if _app_idx < len(_APPENDIX_LETTERS) else str(_app_idx + 1)
            _app_idx += 1
            return letter

        # Figure first (fix6.9-post P8: dual-bait data-source note — HTML only).
        parts.append(
            '<p style="font-size:10px;color:#6b7280;margin:4px 0;">'
            '<strong>Depth data sources:</strong> Table 1 Node Interior uses '
            '<strong>node bait</strong> (core-region D1/D2/Het); hub composite '
            'panels below use <strong>path bait</strong> composites (BSE seam '
            'bridging). Mean depth values are <em>not</em> directly comparable '
            'across these views. Support pool = high-quality R_FL / R_SP only '
            '(see Table 2 legend).</p>')
        parts.append(
            '<p style="font-size:11px;font-weight:bold;margin:6px 0 2px;">'
            'Figure — Composite depth</p>')
        parts.append(_render_depth_plot_embed(interior.get('unit_id', ''), plots_dir, node_id=nid))

        # Node interior (always present)
        _ltr = _next_letter()
        parts.extend([
            f'<p style="font-size:11px;font-weight:bold;margin:8px 0 2px;">Appendix {_ltr} — Node interior (full metrics)</p>',
            '<table class="data-table" style="font-size:11px;"><thead><tr>'
            '<th>metric</th><th>value</th><th>metric</th><th>value</th></tr></thead><tbody>',
            f'<tr><td>n_R_FL</td><td>{_escape(str(interior.get("n_R_FL","")))}</td>'
            f'<td>n_R_SP</td><td>{_escape(str(interior.get("n_R_SP","")))}</td></tr>',
            f'<tr><td>node_mean_depth</td><td>{_escape(str(interior.get("node_mean_depth","")))}</td>'
            f'<td>node_depth_sd</td><td>{_escape(str(interior.get("node_depth_sd","")))}</td></tr>',
            f'<tr><td>support_threshold</td><td>{_escape(str(interior.get("support_threshold","")))}</td>'
            f'<td>support_ratio</td><td>{_escape(str(interior.get("support_ratio","")))}</td></tr>',
            f'<tr><td>D1 (verdict_support)</td><td>{_escape(interior.get("verdict_support",""))}</td>'
            f'<td>D2 (verdict_continuity)</td><td>{_escape(interior.get("verdict_continuity",""))}</td></tr>',
            f'<tr><td>depth_vmr</td><td>{_escape(str(interior.get("depth_vmr","")))}</td>'
            f'<td>continuity_score</td><td>{_escape(str(interior.get("continuity_score","")))}</td></tr>',
            f'<tr><td>zero_window_count</td><td>{_escape(str(interior.get("zero_window_count","")))}</td>'
            f'<td>low_window_count</td><td>{_escape(str(interior.get("low_window_count","")))}</td></tr>',
            f'<tr><td>zero_win<sub>core</sub></td><td>{_escape(str(interior.get("zero_window_count_core","")))}</td>'
            f'<td>low_win<sub>core</sub></td><td>{_escape(str(interior.get("low_window_count_core","")))}</td></tr>',
            f'<tr><td>zero_window_frac</td><td>{_escape(str(interior.get("zero_window_frac","")))}</td>'
            f'<td>low_window_frac</td><td>{_escape(str(interior.get("low_window_frac","")))}</td></tr>',
            f'<tr><td>Het</td><td>{_escape(interior.get("het_verdict","") or "—")}</td>'
            f'<td>Grade</td><td>{_escape(_grade)}</td></tr>',
            '</tbody></table>',
        ])

        # Incident paths (only if any exist — dynamic numbering skips otherwise)
        paths = pns.get('incident_paths', [])
        if paths:
            _ltr = _next_letter()
            parts.append(
                f'<p style="font-size:11px;font-weight:bold;margin:8px 0 2px;">'
                f'Appendix {_ltr} — Incident paths</p>'
                '<table class="data-table" style="font-size:11px;"><thead><tr>'
                '<th>unit_id</th><th>n_bridge_u</th><th>n_bridge_d</th>'
                '<th>stop_reason</th><th>path_class</th></tr></thead><tbody>')
            for p in paths:
                pc = p.get('path_class', '')
                pc_c = _path_class_color(pc)
                _nbu_d = p.get('n_bridge_u', '')
                _nbd_d = p.get('n_bridge_d', '')
                parts.append(
                    f'<tr><td>{_escape(p.get("unit_id",""))}</td>'
                    f'<td>{"N/A" if _nbu_d is None else _escape(str(_nbu_d))}</td>'
                    f'<td>{"N/A" if _nbd_d is None else _escape(str(_nbd_d))}</td>'
                    f'<td>{_escape(str(p.get("stop_reason","")))}</td>'
                    f'<td style="color:{pc_c};font-weight:bold;">{_escape(pc)}</td></tr>')
            parts.append('</tbody></table>')
        juncs = pns.get('junctions', [])
        if juncs:
            _ltr = _next_letter()
            parts.append(
                f'<p style="font-size:11px;font-weight:bold;margin:8px 0 2px;">'
                f'Appendix {_ltr} — Junction rollup (full metrics)</p>'
                '<table class="data-table" style="font-size:11px;"><thead><tr>'
                '<th>junction_id</th><th>type</th><th>neighbor</th><th>orient</th>'
                '<th>max_n_bridge</th><th>n_intersection</th><th>junction_proved</th><th>verdict</th>'
                '</tr></thead><tbody>')
            for j in juncs:
                parts.append(
                    f'<tr><td>{_escape(j.get("junction_id",""))}</td>'
                    f'<td>{_escape(j.get("junction_type",""))}</td>'
                    f'<td>{_escape(j.get("neighbor_node",""))}</td>'
                    f'<td>{_escape(j.get("neighbor_orient",""))}</td>'
                    f'<td>{_escape(str(j.get("max_n_bridge","")))}</td>'
                    f'<td>{_escape(str(j.get("n_intersection_max","")))}</td>'
                    f'<td>{j.get("continuity_proved_any","")}</td>'
                    f'<td>{_escape(j.get("verdict",""))}</td></tr>')
            parts.append('</tbody></table>')
        het_regs = pns.get('het_regions', [])
        het_v = interior.get('het_verdict', '')
        _ltr = _next_letter()
        parts.append(
            f'<p style="font-size:11px;font-weight:bold;margin:8px 0 2px;">'
            f'Appendix {_ltr} — Heterogeneity</p>')
        # fix6.11 T-D4-a: also render when the node has NO own het verdict but
        # carries junction het regions traced back to it (else the whole Appendix
        # would be skipped and the traced evidence never shown).
        if (het_v and het_v not in ('CONSISTENT', '')) or het_regs:
            parts.append(
                f'<p style="font-size:11px;color:#6b7280;">Het verdict: {_escape(het_v)} '
                f'({len(het_regs)} region(s)):</p>')
            if het_regs:
                # fix6.9-post P2 (A-3 / L3-8): MOUNT the per-region detail (was only
                # a "see L3_heterogeneity/" pointer). Pure rendering — het verdict /
                # n_var values are unchanged (defensive .get over the region dicts).
                # fix6.11 T-D4-a: + a "source" column (node interior vs traced via
                # an incident junction/path bait).
                parts.append(
                    '<table class="data-table" style="font-size:10px;">'
                    '<thead><tr><th>#</th><th>region</th><th>n_var</th>'
                    '<th>alt_freq</th><th>verdict</th><th>source</th>'
                    '</tr></thead><tbody>')
                for _i, _hr in enumerate(het_regs, 1):
                    _start = _hr.get('start', _hr.get(
                        'window_start', _hr.get('win_start', '')))
                    _end = _hr.get('end', _hr.get(
                        'window_end', _hr.get('win_end', '')))
                    _region = (f'{_start}-{_end}'
                               if (_start != '' or _end != '')
                               else _hr.get('region', _hr.get('window', '')))
                    _nv = _hr.get('n_variant_sites', _hr.get('n_var', ''))
                    _af = _hr.get('alt_haplotype_freq', _hr.get('alt_freq', ''))
                    _vd = _hr.get('verdict', _hr.get('het_verdict', ''))
                    _src = _hr.get('_traced_from_bait', '')
                    _src_label = f'via {_src}' if _src else 'node interior'
                    parts.append(
                        f'<tr><td>{_i}</td><td>{_escape(str(_region))}</td>'
                        f'<td>{_escape(str(_nv))}</td><td>{_escape(str(_af))}</td>'
                        f'<td>{_escape(str(_vd))}</td>'
                        f'<td>{_escape(str(_src_label))}</td></tr>')
                parts.append('</tbody></table>')
            parts.append(
                '<p style="font-size:10px;color:#9ca3af;">Full per-window detail: '
                'see L3/L3_window_heterogeneity.tsv</p>')
        else:
            parts.append('<p style="font-size:11px;color:#9ca3af;">No het regions flagged.</p>')
        parts.append('</div></details>')
        return '\n'.join(parts)

    supp_parts = [
        '<h3 style="font-size:14px;color:#1f2937;margin:16px 0 8px;">'
        'Supplementary Materials</h3>',
    ]

    # Always-visible: Bandage L3 quality map
    if quality_svg_path:
        _qsvg = _embed_svg(quality_svg_path)
        if _qsvg:
            supp_parts.append(
                '<div style="margin:8px 0;text-align:center;">'
                f'{_qsvg}'
                '<p class="figure-caption">'
                '<strong>Figure.</strong> Graph colored by L3 node_verdict. '
                'PASS = green (#2E7D32), WARN = orange (#EF6C00).'
                '</p></div>'
            )

    if warn_nodes:
        supp_parts.append(
            '<details open style="margin:8px 0;">'
            '<summary style="cursor:pointer;font-weight:bold;font-size:13px;'
            f'color:#EF6C00;">{len(warn_nodes)} WARN node(s)</summary>'
            '<div style="padding:4px 0;">')
        for nid in warn_nodes:
            supp_parts.append(_render_supplementary_dossier(nid, default_open=True))
        supp_parts.append('</div></details>')

    if pass_nodes:
        supp_parts.append(
            '<details style="margin:8px 0;">'
            '<summary style="cursor:pointer;font-weight:bold;font-size:13px;'
            f'color:#2E7D32;">{len(pass_nodes)} PASS node(s)</summary>'
            '<div style="padding:4px 0;">')
        for nid in pass_nodes:
            supp_parts.append(_render_supplementary_dossier(nid, default_open=False))
        supp_parts.append('</div></details>')

    return (conformer_html
            + clustering_html
            + main_panel_html
            + '\n'.join(supp_parts))


def _l5_disp_of(row: dict) -> str:
    return str(row.get('disposition_recommend') or row.get('disposition') or 'KEEP')


def _l5_node_id_of(row: dict) -> str:
    return str(row.get('node_id') or row.get('node') or '')


def _count_split_field(rows: List[dict], key: str) -> dict:
    counts: dict = {}
    for row in rows:
        raw = row.get(key, '') or ''
        parts = [p for p in str(raw).split(';') if p]
        if not parts and key in ('identity_code', 'phenomenon_topology',
                                 'origin_inference_status'):
            continue
        if not parts:
            continue
        for p in parts:
            counts[p] = counts.get(p, 0) + 1
    return counts


def _l5_sort_key(row: dict):
    disp = _l5_disp_of(row)
    pri = str(row.get('review_priority') or '')
    if disp == 'REMOVE':
        group = 0
    elif disp == 'REVIEW' and pri == 'PRIMARY':
        group = 1
    elif disp == 'REVIEW':
        group = 2
    else:
        group = 3
    nid = _l5_node_id_of(row)
    m = re.search(r'(\d+)', nid)
    return (group, int(m.group(1)) if m else 10 ** 9, nid)


def _render_l5_disposition_headline(disposition_rows: List[dict],
                                    sample_grade: str = '',
                                    tsv_href: str = 'L5/L5_node_disposition.tsv'
                                    ) -> str:
    """Reader projection of the same L5Result rows used for the 35-column TSV.

    Does not recompute identity, three-axis tags, disposition, origin, or
    sample grade. sample_grade is unused in the visible banner (L-A5).
    """
    rows = list(disposition_rows or [])
    n_total = len(rows)
    n_remove = sum(1 for r in rows if _l5_disp_of(r) == 'REMOVE')
    n_review = sum(1 for r in rows if _l5_disp_of(r) == 'REVIEW')
    n_keep = sum(1 for r in rows if _l5_disp_of(r) == 'KEEP')
    id_counts = _count_split_field(rows, 'identity_code')
    topo_counts = _count_split_field(rows, 'phenomenon_topology')
    seq_counts = _count_split_field(rows, 'phenomenon_sequence')
    str_counts = _count_split_field(rows, 'phenomenon_structure')
    origin_counts = _count_split_field(rows, 'origin_sequence')
    n_unresolved = sum(
        1 for r in rows
        if _l5_disp_of(r) != 'KEEP'
        and str(r.get('origin_inference_status') or '') == 'ORIGIN_UNRESOLVED'
    )

    def _fmt_counts(d: dict) -> str:
        if not d:
            return 'none'
        return ', '.join(f'{k}={v}' for k, v in sorted(d.items(), key=lambda kv: (-kv[1], kv[0])))

    banner = (
        '<div class="l5-summary" id="l5-disposition-summary">'
        '<h3>Node disposition</h3>'
        f'<div class="l5-counts">'
        f'<span>{n_total} node(s)</span>'
        f'<span>REMOVE {n_remove}</span>'
        f'<span>REVIEW {n_review}</span>'
        f'<span>KEEP {n_keep}</span>'
        f'</div>'
        f'<div class="l5-fact">Identity: {_escape(_fmt_counts(id_counts))}</div>'
        f'<div class="l5-fact">Topology: {_escape(_fmt_counts(topo_counts))}</div>'
        f'<div class="l5-fact">Sequence: {_escape(_fmt_counts(seq_counts))}</div>'
        f'<div class="l5-fact">Structure: {_escape(_fmt_counts(str_counts))}</div>'
        f'<div class="l5-fact">Origin codes: {_escape(_fmt_counts(origin_counts))}; '
        f'unresolved={n_unresolved}</div>'
        f'<div class="l5-fact">Complete machine table: '
        f'<a href="{_escape(tsv_href)}">L5_node_disposition.tsv</a></div>'
        '</div>'
    )
    if not rows:
        return banner + '<p class="note">No node disposition rows.</p>'
    return banner


def render_l5_diagnostics_body(
    l4_results: Optional[List[dict]] = None,
    free_node_results: Optional[List[dict]] = None,
    quadrant_png_path: Optional[str] = None,
    repeat_svg_path: Optional[str] = None,
    gene_svg_path: Optional[str] = None,
    attribution_rows: Optional[List[dict]] = None,
    l4_only_rows: Optional[List[dict]] = None,
    disposition_rows: Optional[List[dict]] = None,
    sample_grade: str = 'PASS',
    tsv_href: str = 'L5/L5_node_disposition.tsv',
    page_size: int = 50,
) -> str:
    """L5 HTML is a reader projection of the same L5Result rows as the TSV."""
    rows = list(disposition_rows or [])
    headline = _render_l5_disposition_headline(rows, sample_grade, tsv_href=tsv_href)
    payload = []
    for r in sorted(rows, key=_l5_sort_key):
        payload.append({
            'node_id': _l5_node_id_of(r),
            'identity_code': r.get('identity_code', ''),
            'phenomenon_topology': r.get('phenomenon_topology', ''),
            'phenomenon_sequence': r.get('phenomenon_sequence', ''),
            'phenomenon_structure': r.get('phenomenon_structure', ''),
            'disposition_recommend': _l5_disp_of(r),
            'origin_sequence': r.get('origin_sequence', ''),
            'origin_inference_status': r.get('origin_inference_status', ''),
            'review_priority': r.get('review_priority', ''),
            'risk_annotation': r.get('risk_annotation', ''),
            'evidence_summary': r.get('evidence_summary', ''),
            'suggested_action': r.get('suggested_action', ''),
            'n_complete_mt_genes': r.get('n_complete_mt_genes', ''),
            'n_complete_pt_genes': r.get('n_complete_pt_genes', ''),
            'depth_ratio': r.get('depth_ratio', ''),
            'node_type': r.get('node_type', ''),
        })
    n_keep = sum(1 for r in payload if r['disposition_recommend'] == 'KEEP')
    visible = [r for r in payload if r['disposition_recommend'] != 'KEEP']
    first_page = visible[:page_size]
    n_static_pages = max(1, int((len(visible) + page_size - 1) / page_size)) if visible else 1

    def _cell(v: str) -> str:
        text = '' if v is None else str(v)
        if text in ('', '—', '-', 'NA', 'N/A', 'none'):
            return ''
        return _escape(text)

    def _disp_class(disp: str) -> str:
        return {
            'KEEP': 'disp-pill disp-keep',
            'REVIEW': 'disp-pill disp-review',
            'REMOVE': 'disp-pill disp-remove',
        }.get(disp, 'disp-pill')

    def _row_html(r: dict, detail: bool = False) -> str:
        disp = r['disposition_recommend']
        detail_id = l5_detail_dom_id(r['node_id'])
        compact = (
            f'<tr data-node="{_escape(r["node_id"])}" data-disp="{_escape(disp)}" '
            f'data-idcode="{_escape(r.get("identity_code", ""))}" '
            f'data-origin="{_escape(r.get("origin_sequence", ""))}" '
            f'data-seq="{_escape(r.get("phenomenon_sequence", ""))}" '
            f'data-str="{_escape(r.get("phenomenon_structure", ""))}" '
            f'data-topo="{_escape(r.get("phenomenon_topology", ""))}" '
            f'data-inf="{_escape(r.get("origin_inference_status", ""))}">'
            f'<td style="white-space:nowrap;font-weight:600;">{_escape(r["node_id"])}</td>'
            f'<td>{_cell(r.get("identity_code", ""))}</td>'
            f'<td>{_cell(r.get("phenomenon_topology", ""))}</td>'
            f'<td>{_cell(r.get("phenomenon_sequence", ""))}</td>'
            f'<td>{_cell(r.get("phenomenon_structure", ""))}</td>'
            f'<td><span class="{_disp_class(disp)}">{_escape(disp)}</span></td>'
            f'<td>{_cell(r.get("origin_sequence", ""))}</td>'
            f'<td>{_cell(r.get("origin_inference_status", ""))}</td>'
            f'<td><button type="button" class="l5-expand" data-target="{detail_id}" '
            f'aria-expanded="false">details</button></td>'
            f'</tr>'
        )
        extra = (
            f'<tr id="{detail_id}" class="l5-detail" hidden>'
            f'<td colspan="9" style="font-size:12px;background:#f8fafc;">'
            f'<div><strong>risk:</strong> {_cell(r.get("risk_annotation", ""))}</div>'
            f'<div><strong>evidence:</strong> {_cell(r.get("evidence_summary", ""))}</div>'
            f'<div><strong>action:</strong> {_cell(r.get("suggested_action", ""))}</div>'
            f'<div><strong>facts:</strong> type={_cell(str(r.get("node_type", "")))} '
            f'mt={_cell(str(r.get("n_complete_mt_genes", "")))} '
            f'pt={_cell(str(r.get("n_complete_pt_genes", "")))} '
            f'depth_ratio={_cell(str(r.get("depth_ratio", "")))}</div>'
            f'</td></tr>'
        )
        return compact + extra

    table_rows = ''.join(_row_html(r) for r in first_page)
    json_blob = json.dumps(payload, ensure_ascii=True).replace('<', r'\u003c')
    pager_hidden = ' hidden' if n_static_pages <= 1 else ''
    controls = f'''
<div class="l5-controls" role="region" aria-label="Node disposition filters">
  <label>Disposition
    <select id="l5-f-disp" aria-label="Filter by disposition">
      <option value="">all</option><option>REMOVE</option><option>REVIEW</option><option>KEEP</option>
    </select>
  </label>
  <label>Identity <input id="l5-f-id" size="12" aria-label="Filter by identity"/></label>
  <label>Topology <input id="l5-f-topo" size="14" aria-label="Filter by topology"/></label>
  <label>Sequence <input id="l5-f-seq" size="12" aria-label="Filter by sequence"/></label>
  <label>Structure <input id="l5-f-str" size="12" aria-label="Filter by structure"/></label>
  <label>Origin code <input id="l5-f-origin" size="16" aria-label="Filter by origin code"/></label>
  <label>Inference <input id="l5-f-inf" size="14" aria-label="Filter by inference status"/></label>
  <label>Node ID <input id="l5-f-node" size="12" aria-label="Filter by node id"/></label>
  <label class="l5-check"><input type="checkbox" id="l5-include-keep"/> Include KEEP</label>
  <span class="l5-pager"{pager_hidden} id="l5-pager">
    <span id="l5-page-info"></span>
    <button type="button" id="l5-prev">Prev</button>
    <button type="button" id="l5-next">Next</button>
  </span>
</div>
'''
    script = f'''
<script id="l5-data" type="application/json">{json_blob}</script>
<script>
(function() {{
  const PAGE = {int(page_size)};
  const dataEl = document.getElementById('l5-data');
  if (!dataEl) return;
  const data = JSON.parse(dataEl.textContent || '[]');
  let page = 0;
  const tbody = document.getElementById('l5-tbody');
  const info = document.getElementById('l5-page-info');
  const pager = document.getElementById('l5-pager');
  function esc(v) {{
    return String(v == null ? '' : v)
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;')
      .replace(/'/g, '&#39;');
  }}
  function cell(v) {{
    const s = String(v == null ? '' : v);
    if (!s || s === '—' || s === '-' || s === 'NA' || s === 'N/A' || s === 'none') return '';
    return esc(s);
  }}
  function dispClass(disp) {{
    if (disp === 'REMOVE') return 'disp-pill disp-remove';
    if (disp === 'REVIEW') return 'disp-pill disp-review';
    return 'disp-pill disp-keep';
  }}
  function detailDomId(nodeId) {{
    const s = String(nodeId == null ? '' : nodeId);
    const utf8 = unescape(encodeURIComponent(s));
    let hex = '';
    for (let i = 0; i < utf8.length; i++) {{
      hex += ('0' + utf8.charCodeAt(i).toString(16)).slice(-2);
    }}
    return 'l5d-' + hex;
  }}
  function rowHtml(r) {{
    const id = detailDomId(r.node_id);
    return '<tr data-node="'+esc(r.node_id)+'">'
      + '<td style="white-space:nowrap;font-weight:600;">'+esc(r.node_id)+'</td>'
      + '<td>'+cell(r.identity_code)+'</td>'
      + '<td>'+cell(r.phenomenon_topology)+'</td>'
      + '<td>'+cell(r.phenomenon_sequence)+'</td>'
      + '<td>'+cell(r.phenomenon_structure)+'</td>'
      + '<td><span class="'+dispClass(r.disposition_recommend)+'">'+esc(r.disposition_recommend)+'</span></td>'
      + '<td>'+cell(r.origin_sequence)+'</td>'
      + '<td>'+cell(r.origin_inference_status)+'</td>'
      + '<td><button type="button" class="l5-expand" data-target="'+esc(id)+'" aria-expanded="false">details</button></td></tr>'
      + '<tr id="'+esc(id)+'" class="l5-detail" hidden><td colspan="9" style="font-size:12px;background:#f8fafc;">'
      + '<div><strong>risk:</strong> '+cell(r.risk_annotation)+'</div>'
      + '<div><strong>evidence:</strong> '+esc(r.evidence_summary||'')+'</div>'
      + '<div><strong>action:</strong> '+esc(r.suggested_action||'')+'</div>'
      + '<div><strong>facts:</strong> type='+cell(r.node_type)+' mt='+cell(r.n_complete_mt_genes)+' pt='+cell(r.n_complete_pt_genes)+' depth_ratio='+cell(r.depth_ratio)+'</div>'
      + '</td></tr>';
  }}
  function includeKeep() {{
    const el = document.getElementById('l5-include-keep');
    return !!(el && el.checked);
  }}
  function filtered() {{
    const disp = (document.getElementById('l5-f-disp').value || '').toUpperCase();
    const idc = (document.getElementById('l5-f-id').value || '').toLowerCase();
    const topo = (document.getElementById('l5-f-topo').value || '').toLowerCase();
    const seq = (document.getElementById('l5-f-seq').value || '').toLowerCase();
    const stru = (document.getElementById('l5-f-str').value || '').toLowerCase();
    const origin = (document.getElementById('l5-f-origin').value || '').toLowerCase();
    const inf = (document.getElementById('l5-f-inf').value || '').toLowerCase();
    const nid = (document.getElementById('l5-f-node').value || '').toLowerCase();
    const showKeep = includeKeep();
    return data.filter(r => {{
      if (disp && r.disposition_recommend !== disp) return false;
      if (!disp && !showKeep && r.disposition_recommend === 'KEEP') return false;
      if (idc && String(r.identity_code||'').toLowerCase().indexOf(idc) < 0) return false;
      if (topo && String(r.phenomenon_topology||'').toLowerCase().indexOf(topo) < 0) return false;
      if (seq && String(r.phenomenon_sequence||'').toLowerCase().indexOf(seq) < 0) return false;
      if (stru && String(r.phenomenon_structure||'').toLowerCase().indexOf(stru) < 0) return false;
      if (origin && String(r.origin_sequence||'').toLowerCase().indexOf(origin) < 0) return false;
      if (inf && String(r.origin_inference_status||'').toLowerCase().indexOf(inf) < 0) return false;
      if (nid && String(r.node_id||'').toLowerCase().indexOf(nid) < 0) return false;
      return true;
    }});
  }}
  function render() {{
    const rows = filtered();
    const pages = Math.max(1, Math.ceil(rows.length / PAGE) || 1);
    if (page >= pages) page = pages - 1;
    if (page < 0) page = 0;
    const slice = rows.slice(page * PAGE, (page + 1) * PAGE);
    tbody.innerHTML = slice.map(rowHtml).join('') || '<tr><td colspan="9">No nodes on this page.</td></tr>';
    if (info) info.textContent = 'page ' + (page + 1) + '/' + pages + ' (' + rows.length + ' of ' + data.length + ' nodes)';
    if (pager) pager.hidden = pages <= 1;
  }}
  ['l5-f-disp','l5-f-id','l5-f-topo','l5-f-seq','l5-f-str','l5-f-origin','l5-f-inf','l5-f-node'].forEach(id => {{
    const el = document.getElementById(id);
    if (el) el.addEventListener('input', () => {{ page = 0; render(); }});
    if (el) el.addEventListener('change', () => {{ page = 0; render(); }});
  }});
  const keepBox = document.getElementById('l5-include-keep');
  if (keepBox) keepBox.addEventListener('change', () => {{ page = 0; render(); }});
  const prev = document.getElementById('l5-prev');
  const next = document.getElementById('l5-next');
  if (prev) prev.addEventListener('click', () => {{ page -= 1; render(); }});
  if (next) next.addEventListener('click', () => {{ page += 1; render(); }});
  tbody.addEventListener('click', ev => {{
    const btn = ev.target.closest('.l5-expand');
    if (!btn) return;
    const el = document.getElementById(btn.getAttribute('data-target'));
    if (el) {{
      el.hidden = !el.hidden;
      btn.setAttribute('aria-expanded', el.hidden ? 'false' : 'true');
    }}
  }});
  render();
}})();
</script>
<noscript>
  <p class="note">JavaScript is disabled. Node disposition counts above and the complete
  <a href="{_escape(tsv_href)}">L5_node_disposition.tsv</a> remain available.
  The static table shows the first page of non-KEEP nodes; KEEP nodes stay folded.</p>
</noscript>
'''
    table = (
        '<div class="l5-table-wrap"><table class="data-table l5-table" id="l5-table">'
        '<thead><tr>'
        '<th>Node</th><th>Identity</th><th>Topology</th><th>Sequence</th>'
        '<th>Structure</th><th>Disposition</th><th>Origin code</th>'
        '<th>Inference status</th><th></th>'
        '</tr></thead><tbody id="l5-tbody">'
        + table_rows +
        '</tbody></table></div>'
    )
    return headline + controls + table + script

    # --- Legacy three-panel flow below is retired (unreachable, kept out of the
    #     rendered report by the early return above). ---
    fail_labels = {
        'FALSE_CONNECTION', 'REPEAT_CHIMERIC',
        'MISASSEMBLY_CONFIRMED', 'MISASSEMBLY_LOW_SUPPORT',
    }
    warn_labels = {
        'LOW_FREQUENCY_CONFORMER', 'REPEAT_FALSE_POSITIVE', 'UNRELIABLE_PATH',
        'REPEAT_MISASSEMBLY_SUSPECT', 'BOUNDARY_EFFECT', 'DEPTH_ANOMALY',
        'MISASSEMBLY_SUSPECT', 'INHERITED_NODE_ANOMALY',
        'LOW_FREQ_DEPTH_GAP', 'WEAK_PATH_DEPTH_GAP', 'WEAK_CONNECTION',
        'DEPTH_HETEROGENEOUS', 'NODE_DEPTH_ANOMALY', 'ANOMALY_UNCLASSIFIED',
        'REPEAT_REDUNDANT', 'LOW_DEPTH_SUSPECT', 'PLASTID_CONTAMINATION',
        'UNKNOWN_ORIGIN', 'MOSTLY_REDUNDANT', 'COMPLEX_UNLINKED_MT',
        'UNIQUE_MT_FRAGMENT',
    }
    info_labels = {'UNIQUE_MT_FRAGMENT', 'COMPLEX_UNLINKED_MT', 'BOUNDARY_EFFECT'}

    def _severity_class(lbl):
        if lbl in fail_labels:
            return 'fail'
        if lbl in info_labels:
            return 'info'
        if lbl in warn_labels:
            return 'warn'
        return 'pass'

    all_rows = list(free_node_results) + list(l4_results)
    warn_rows = [r for r in all_rows if r.get('grade') != 'PASS' and r.get('diag_label', '') != 'PASS']
    n_total = len(all_rows)
    n_warn = len(warn_rows)

    # --- Quadrant counts ---
    q_counts = {}
    q_baits = {}
    for r in warn_rows:
        q = r.get('quadrant', 'Q1')
        q_counts[q] = q_counts.get(q, 0) + 1
        q_baits.setdefault(q, []).append(r)

    # --- Diagnosis bin counts ---
    diag_bins = {}
    for r in warn_rows:
        lbl = r.get('diag_label', 'UNKNOWN')
        diag_bins.setdefault(lbl, []).append(r)

    # --- Build CSS ---
    css = """
<style>
.l5-flow-container { display:flex; gap:14px; align-items:flex-start; margin:12px 0; flex-wrap:wrap; }
.flow-panel { border:1px solid #e5e7eb; border-radius:8px; padding:12px; background:#fafafa; min-width:200px; }
.flow-panel h4 { margin:0 0 8px; font-size:13px; color:#374151; border-bottom:1px solid #e5e7eb; padding-bottom:4px; }
.flow-input { flex:1; min-width:180px; }
.flow-logic { flex:1.5; min-width:260px; }
.flow-output { flex:1.2; min-width:220px; }
.q-block { margin:6px 0; padding:6px 10px; border-radius:4px; font-size:12px; }
.q-block.q3 { background:#fef2f2; border-left:3px solid #ef4444; }
.q-block.q4 { background:#fffbeb; border-left:3px solid #f59e0b; }
.q-block.q2 { background:#fefce8; border-left:3px solid #eab308; }
.rule-row { display:flex; align-items:center; gap:6px; margin:4px 0; padding:4px 6px; border-radius:4px; font-size:11px; }
.rule-row.active { background:#f0fdf4; border:1px solid #86efac; }
.rule-row.inactive { background:#f9fafb; color:#9ca3af; border:1px dashed #e5e7eb; }
.rule-quad { display:inline-block; padding:1px 5px; border-radius:3px; font-weight:bold; font-size:10px; color:#fff; min-width:22px; text-align:center; }
.rule-quad.q3 { background:#ef4444; } .rule-quad.q4 { background:#f59e0b; } .rule-quad.q2 { background:#eab308; }
.rule-quad.qany { background:#6b7280; }
.rule-arrow { color:#9ca3af; font-weight:bold; }
.rule-cond { flex:1; }
.rule-diag { font-weight:bold; white-space:nowrap; }
.rule-diag.fail { color:#dc2626; } .rule-diag.warn { color:#d97706; } .rule-diag.info { color:#2563eb; }
.diag-bin { margin:8px 0; }
.diag-bin summary { cursor:pointer; padding:6px 10px; border-radius:4px; font-size:12px; font-weight:bold; }
.diag-bin summary.fail { background:#fef2f2; border-left:3px solid #ef4444; color:#991b1b; }
.diag-bin summary.warn { background:#fffbeb; border-left:3px solid #f59e0b; color:#92400e; }
.diag-bin summary.info { background:#eff6ff; border-left:3px solid #3b82f6; color:#1e40af; }
.bin-meta { font-size:11px; color:#6b7280; margin:4px 0 4px 14px; }
.bin-table { width:100%; border-collapse:collapse; font-size:11px; margin:4px 0 0 14px; }
.bin-table th { background:#f3f4f6; padding:3px 6px; text-align:left; border:1px solid #e5e7eb; }
.bin-table td { padding:3px 6px; border:1px solid #e5e7eb; max-width:280px; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; }
</style>
"""

    parts = [css]

    # --- Three-column layout ---
    parts.append('<div class="l5-flow-container">')

    # === INPUT COLUMN ===
    parts.append('<div class="flow-panel flow-input">')
    parts.append('<h4>Input: WARN Baits</h4>')
    q_colors = {'Q3': 'q3', 'Q2': 'q2', 'Q4': 'q4'}
    q_descs = {
        'Q3': 'D1=WARN, D2=WARN',
        'Q2': 'D1=WARN, D2=PASS',
        'Q4': 'D1=PASS, D2=WARN',
    }
    for q in ('Q3', 'Q4', 'Q2'):
        cnt = q_counts.get(q, 0)
        if cnt == 0:
            continue
        parts.append(
            f'<div class="q-block {q_colors[q]}">'
            f'<strong>{q}</strong> ({cnt} bait{"s" if cnt > 1 else ""})<br/>'
            f'<span style="font-size:11px;color:#6b7280;">{q_descs[q]}</span>'
            f'</div>'
        )
    parts.append(
        f'<div style="margin-top:8px;font-size:11px;color:#6b7280;">'
        f'Total: {n_warn} WARN / {n_total} assessed</div>'
    )
    parts.append('</div>')

    # === LOGIC COLUMN ===
    parts.append('<div class="flow-panel flow-logic">')
    parts.append('<h4>Diagnostic Logic</h4>')

    # Define all rules
    all_rules = [
        ('S2', 'q3', 'No support (any D2)', 'FALSE_CONNECTION'),
        ('S1a', 'q2', 'Low support + sibling passes', 'LOW_FREQUENCY_CONFORMER'),
        ('S1b', 'q2', 'Low support + sibling has support', 'UNRELIABLE_PATH'),
        ('S1c', 'q2', 'Low support + all siblings low', 'REPEAT_MISASSEMBLY_SUSPECT'),
        ('S4a', 'q4', 'Supported + zeros at boundary', 'BOUNDARY_EFFECT'),
        ('S4b-i', 'q4', 'Supported + het=STRONG', 'MISASSEMBLY_CONFIRMED'),
        ('S4b-ii', 'q4', 'Supported + het=MODERATE', 'MISASSEMBLY_SUSPECT'),
        ('S4b-iii', 'q4', 'Supported + source node WARN', 'INHERITED_NODE_ANOMALY'),
        ('S4b-iv', 'q4', 'Supported + zero/low windows', 'DEPTH_ANOMALY'),
        ('S3a', 'qany', 'Supported + discontinuous + node issues', 'NODE_DEPTH_ANOMALY'),
        ('S3b', 'qany', 'Supported + discontinuous', 'DEPTH_HETEROGENEOUS'),
        ('S5a', 'q3', 'Low support + het=misassembly', 'MISASSEMBLY_LOW_SUPPORT'),
        ('S5b', 'q3', 'Low support + depth gap + sibling ok', 'LOW_FREQ_DEPTH_GAP'),
        ('S5c', 'q3', 'Low support + depth gap + all weak', 'WEAK_PATH_DEPTH_GAP'),
        ('S6', 'q3', 'Low support + discontinuous/insufficient', 'WEAK_CONNECTION'),
        ('PhA', 'qany', 'Free node: gene/depth/redundancy', 'PhA_MULTI'),
    ]

    triggered_labels = set(diag_bins.keys())
    phase_a_labels = {'REPEAT_REDUNDANT', 'MOSTLY_REDUNDANT', 'LOW_DEPTH_SUSPECT',
                      'PLASTID_CONTAMINATION', 'UNIQUE_MT_FRAGMENT', 'UNKNOWN_ORIGIN',
                      'COMPLEX_UNLINKED_MT'}

    for rule_id, q_class, cond_text, diag_out in all_rules:
        if diag_out == 'PhA_MULTI':
            is_active = bool(triggered_labels & phase_a_labels)
            diag_display = ', '.join(sorted(triggered_labels & phase_a_labels)) if is_active else 'PhA labels'
        else:
            is_active = diag_out in triggered_labels
            diag_display = diag_out

        active_cls = 'active' if is_active else 'inactive'
        sev_cls = _severity_class(diag_out) if diag_out != 'PhA_MULTI' else 'warn'
        cnt = 0
        if diag_out == 'PhA_MULTI':
            cnt = sum(len(diag_bins.get(l, [])) for l in phase_a_labels)
        else:
            cnt = len(diag_bins.get(diag_out, []))
        cnt_str = f' ({cnt})' if cnt > 0 else ''

        parts.append(
            f'<div class="rule-row {active_cls}">'
            f'<span class="rule-quad {q_class}">{rule_id}</span>'
            f'<span class="rule-arrow">&rarr;</span>'
            f'<span class="rule-cond">{_escape(cond_text)}</span>'
            f'<span class="rule-arrow">&rarr;</span>'
            f'<span class="rule-diag {sev_cls}">{_escape(diag_display)}{cnt_str}</span>'
            f'</div>'
        )
    parts.append('</div>')

    # === OUTPUT COLUMN ===
    parts.append('<div class="flow-panel flow-output">')
    parts.append('<h4>Diagnosis Categories</h4>')

    severity_order = {
        'MISASSEMBLY_CONFIRMED': 0, 'MISASSEMBLY_LOW_SUPPORT': 1,
        'FALSE_CONNECTION': 2, 'REPEAT_CHIMERIC': 3,
        'MISASSEMBLY_SUSPECT': 4, 'INHERITED_NODE_ANOMALY': 5,
        'DEPTH_ANOMALY': 6, 'WEAK_CONNECTION': 7,
        'WEAK_PATH_DEPTH_GAP': 8, 'LOW_FREQ_DEPTH_GAP': 9,
        'LOW_FREQUENCY_CONFORMER': 10, 'UNRELIABLE_PATH': 11,
        'REPEAT_MISASSEMBLY_SUSPECT': 12, 'NODE_DEPTH_ANOMALY': 13,
        'DEPTH_HETEROGENEOUS': 14, 'BOUNDARY_EFFECT': 15,
        'ANOMALY_UNCLASSIFIED': 16,
    }
    pha_order = 20

    sorted_bins = sorted(diag_bins.keys(),
                         key=lambda x: severity_order.get(x, pha_order))

    # Per-label detail columns
    detail_cols = {
        'FALSE_CONNECTION': ('Bait ID', 'Hub Node'),
        'DEPTH_ANOMALY': ('Bait ID', 'Zero Frac', 'Zero Sources'),
        'MISASSEMBLY_CONFIRMED': ('Bait ID', 'Zero Frac', 'Het Verdict'),
        'MISASSEMBLY_SUSPECT': ('Bait ID', 'Zero Frac', 'Het Verdict'),
        'MISASSEMBLY_LOW_SUPPORT': ('Bait ID', 'Support', 'Het Verdict'),
        'INHERITED_NODE_ANOMALY': ('Bait ID', 'Zero Frac', 'Source'),
        'BOUNDARY_EFFECT': ('Bait ID', 'Zero Frac'),
        'LOW_FREQUENCY_CONFORMER': ('Bait ID', 'Support', 'Frequency'),
        'REPEAT_MISASSEMBLY_SUSPECT': ('Bait ID', 'Support'),
        'UNRELIABLE_PATH': ('Bait ID', 'Support'),
        'WEAK_CONNECTION': ('Bait ID', 'Support'),
        'LOW_FREQ_DEPTH_GAP': ('Bait ID', 'Support', 'Zero Frac'),
        'WEAK_PATH_DEPTH_GAP': ('Bait ID', 'Support', 'Zero Frac'),
        'NODE_DEPTH_ANOMALY': ('Bait ID', 'VMR'),
        'DEPTH_HETEROGENEOUS': ('Bait ID', 'VMR'),
    }
    pha_cols = ('Node ID', 'Type', 'Depth Ratio')

    for lbl in sorted_bins:
        rows = diag_bins[lbl]
        sev = _severity_class(lbl)
        severity_tag = '[FAIL]' if sev == 'fail' else ('[INFO]' if sev == 'info' else '[WARN]')
        action = rows[0].get('suggested_action', '') if rows else ''

        parts.append(f'<details class="diag-bin">')
        parts.append(
            f'<summary class="{sev}">'
            f'{_escape(lbl)} {severity_tag} &mdash; {len(rows)} bait{"s" if len(rows) > 1 else ""}'
            f'</summary>'
        )
        evidence = rows[0].get('evidence_summary', '') if rows else ''
        if evidence:
            parts.append(
                f'<p class="bin-meta"><strong>Logic:</strong> {_escape(evidence)}</p>')
        if action:
            parts.append(f'<p class="bin-meta"><strong>Action:</strong> {_escape(action)}</p>')

        cols = detail_cols.get(lbl, pha_cols)
        parts.append('<table class="bin-table"><thead><tr>')
        for c in cols:
            parts.append(f'<th>{_escape(c)}</th>')
        parts.append('</tr></thead><tbody>')

        for r in rows:
            parts.append('<tr>')
            for c in cols:
                val = ''
                if c == 'Bait ID':
                    val = r.get('unit_id', r.get('bait_id', ''))
                elif c == 'Hub Node':
                    val = r.get('node_id', '')
                elif c == 'Node ID':
                    val = r.get('node_id', '')
                elif c == 'Zero Frac':
                    zf = r.get('zero_window_frac', 0) or 0
                    val = f'{float(zf):.4f}' if zf else '0.0000'
                elif c == 'Zero Sources':
                    val = str(r.get('zero_window_source_nodes', '') or '')
                elif c == 'Support':
                    val = str(r.get('n_support', ''))
                elif c == 'Het Verdict':
                    val = r.get('het_verdict', '')
                elif c == 'Source':
                    val = r.get('diagnosis_source', '')
                elif c == 'VMR':
                    vmr = r.get('depth_vmr')
                    val = f'{float(vmr):.2f}' if vmr not in (None, 'NA', '', float('inf')) else 'NA'
                elif c == 'Type':
                    val = r.get('node_type', r.get('unit_type', ''))
                elif c == 'Depth Ratio':
                    dr = r.get('depth_ratio')
                    val = f'{float(dr):.3f}' if dr not in (None, 'NA', '') else 'NA'
                elif c == 'Frequency':
                    ev = r.get('evidence_summary', '')
                    import re as _re
                    _m = _re.search(r'frequency\s*~\s*([\d.]+)', ev)
                    val = _m.group(1) if _m else ''
                parts.append(f'<td>{_escape(str(val))}</td>')
            parts.append('</tr>')

        parts.append('</tbody></table></details>')

    parts.append('</div>')  # close output panel
    parts.append('</div>')  # close flow container

    # fix5 T4-c: lead the panel with the attribution matrix, then the legacy flow.
    return _matrix_html + '\n'.join(parts)


_L5_ATTR_SEVERITY = {
    'UNSUPPORTED_SEGMENT': 'fail', 'STRUCTURAL_MISJOIN': 'fail',
    'LOCAL_MISASSEMBLY_STRONG': 'fail',
    'UNSUPPORTED_SEGMENT_TENTATIVE': 'warn', 'LOW_SUPPORT_COPY': 'warn',
    'STRUCTURAL_COLLAPSE_REPEAT': 'warn',
    'CONFIG_LOSS': 'warn', 'LOCAL_MISASSEMBLY_MODERATE': 'warn',
    'FALSE_CONNECTION': 'warn', 'UNCLASSIFIED': 'warn',
    'POLYMORPHISM_HETEROPLASMY': 'info', 'BENIGN_LOW_WINDOW': 'info',
    'INSUFFICIENT_EVIDENCE': 'info', 'OFF_MAIN_SEGMENT': 'info',
}


def _render_l5_attribution_matrix(attribution_rows: List[dict],
                                  l4_only_rows: List[dict]) -> str:
    """fix5 二点六-F: render the bait-driven Verdict Integration Matrix + the
    L4-only secondary table."""
    if not attribution_rows and not l4_only_rows:
        return ''

    css = """
<style>
.l5-matrix { width:100%; border-collapse:collapse; font-size:11px; margin:8px 0 14px; }
.l5-matrix th { background:#f3f4f6; padding:4px 7px; text-align:left; border:1px solid #e5e7eb; }
.l5-matrix td { padding:4px 7px; border:1px solid #e5e7eb; vertical-align:top; }
.l5-matrix tr.subrow td { background:#fcfcfd; color:#6b7280; }
.l5-attr { font-weight:bold; }
.l5-attr.fail { color:#dc2626; } .l5-attr.warn { color:#d97706; } .l5-attr.info { color:#2563eb; }
.l5-chain { font-family:ui-monospace,Menlo,monospace; font-size:10px; color:#4b5563; }
.l5-conf { font-size:10px; color:#6b7280; }
.l5-matrix-title { font-size:13px; font-weight:bold; color:#374151; margin:10px 0 4px; }
.l5-matrix-note { font-size:11px; color:#6b7280; margin:2px 0 6px; }
</style>
"""
    parts = [css]
    parts.append('<div class="l5-matrix-title">L5 System Attribution &mdash; '
                 'Verdict Integration Matrix</div>')
    parts.append('<p class="l5-matrix-note">Driver hierarchy: D1 + D2 primary; '
                 'Het / L4-RU / L2-node auxiliary. Attribution short-circuits in '
                 'consequence order (existence &rarr; structure &rarr; '
                 'local-sequence &rarr; benign &rarr; undecided).</p>')

    if attribution_rows:
        parts.append('<table class="l5-matrix"><thead><tr>'
                     '<th>Bait</th><th>Node</th><th>Q</th>'
                     '<th>D1 (support)</th><th>D2 (continuity)</th>'
                     '<th>Zero Source</th><th>Het Source</th><th>Het</th><th>L4-RU</th><th>L2-node</th>'
                     '<th>&rarr; L5 Attribution</th><th>Conf.</th></tr></thead><tbody>')
        for r in attribution_rows:
            attr = r.get('l5_attribution', '')
            sev = _L5_ATTR_SEVERITY.get(attr, 'warn')
            sub = ' subrow' if r.get('is_sub_row') else ''
            ru_disp = _l5_ru_matrix_display(
                r.get('ru_phenomenon', '') or '',
                r.get('ru_id', '') or '',
                attr)
            ncr = r.get('n_consistent_ru', 0)
            ru_ctx = f' <span class="l5-conf">+{ncr} CONSISTENT</span>' if ncr else ''
            _zw = str(r.get('zero_window_source_nodes', '') or '—') or '—'
            _hs = str(r.get('het_region_source_nodes', '') or '—') or '—'
            _d2v = str(r.get('d2_verdict', '') or '—')
            if _zw and _zw != '—':
                _d2v = f'{_d2v} (src:{_zw})'
            parts.append(
                f'<tr class="{sub.strip()}">'
                f'<td>{_escape(str(r.get("bait_id", "")))}</td>'
                f'<td>{_escape(str(r.get("node_id", "")))}</td>'
                f'<td>{_escape(str(r.get("quadrant", "")))}</td>'
                f'<td>{_escape(str(r.get("d1_verdict", "") or "—"))}</td>'
                f'<td>{_escape(_d2v)}</td>'
                f'<td>{_escape(_zw)}</td>'
                f'<td>{_escape(_hs)}</td>'
                f'<td>{_escape(str(r.get("het_verdict", "") or "N/A"))}</td>'
                f'<td>{_escape(ru_disp)}{ru_ctx}</td>'
                f'<td>{_escape(str(r.get("node_gene_verdict", "")))}</td>'
                f'<td class="l5-attr {sev}">{_escape(attr)}</td>'
                f'<td class="l5-conf">{_escape(str(r.get("confidence", "")))}</td>'
                f'</tr>'
            )
        parts.append('</tbody></table>')

    if l4_only_rows:
        parts.append('<div class="l5-matrix-title">L4-only: Completeness / '
                     'Structure Findings (healthy D1/D2 nodes)</div>')
        parts.append('<p class="l5-matrix-note">WARN repeat units on nodes with no '
                     'corresponding L3 WARN bait (matrix rows 2c collapsed-repeat / '
                     '3 configuration-loss).</p>')
        parts.append('<table class="l5-matrix"><thead><tr>'
                     '<th>RU</th><th>Nodes</th><th>L4-RU</th>'
                     '<th>Copy support</th><th>L2-node</th>'
                     '<th>&rarr; L5 Attribution</th><th>Conf.</th></tr></thead><tbody>')
        for r in l4_only_rows:
            attr = r.get('l5_attribution', '')
            sev = _L5_ATTR_SEVERITY.get(attr, 'warn')
            parts.append(
                f'<tr>'
                f'<td>{_escape(str(r.get("ru_id", "")))}</td>'
                f'<td>{_escape(str(r.get("ru_nodes", "")))}</td>'
                f'<td>{_escape(str(r.get("ru_phenomenon", "")))}</td>'
                f'<td>{_escape(str(r.get("copy_support_status", "") or "—"))}</td>'
                f'<td>{_escape(str(r.get("node_gene_verdict", "")))}</td>'
                f'<td class="l5-attr {sev}">{_escape(attr)}</td>'
                f'<td class="l5-conf">{_escape(str(r.get("confidence", "")))}</td>'
                f'</tr>'
            )
        parts.append('</tbody></table>')

    return '\n'.join(parts) + '\n'


def render_l4_diagnostics_body(*_args, **_kwargs) -> str:
    """Independent L4 renderer. Must not alias L5 after L-A5."""
    return (
        '<p class="note">L4 configuration diversity is rendered by '
        'render_l4_diversity_body; this diagnostics alias is no longer L5.</p>'
    )


def render_summary_body(summary_data: dict) -> str:
    """Render L6 Summary as natural-language conclusion (v4.9.1)."""
    if not summary_data:
        return '<p class="note">No summary data available.</p>'

    parts = []

    # fix6.3 F5: L6 is summary-only — grades live in overall_score.tsv only.

    # Natural-language conclusion paragraphs
    paragraphs = summary_data.get('conclusion_paragraphs', [])
    if paragraphs:
        parts.append(
            '<h3 style="font-size:14px;color:#1f2937;margin:16px 0 6px;">Conclusion</h3>')
        for p in paragraphs:
            parts.append(
                f'<p style="margin:6px 0;font-size:13px;line-height:1.6;">{_escape(p)}</p>')

    return '\n'.join(parts)


def render_glossary_body(support_threshold_ratio: float = 0.20) -> str:
    """Render the Glossary & Methods panel with SVG pipeline diagram and term definitions (fix6)."""

    pipeline_svg = '''<svg class="pipeline-svg" viewBox="0 0 760 470"
      xmlns="http://www.w3.org/2000/svg" font-family="sans-serif" font-size="12">

  <!-- Title -->
  <text x="380" y="22" text-anchor="middle" font-size="13" font-weight="bold" fill="#1f2937">MitoCart assess graph &#x2014; Node-Centric Assessment Architecture (fix6)</text>

  <!-- ===== L1 ===== -->
  <rect x="10" y="36" width="740" height="42" rx="5" fill="#f0f9ff" stroke="#0ea5e9" stroke-width="1.2"/>
  <text x="22" y="54" font-weight="bold" fill="#0369a1">L1: Graph Overview (informational)</text>
  <text x="22" y="68" fill="#374151">Topology + Mean depth &#xb1; SD + GC% &#x2014; does NOT enter overall grade</text>

  <!-- arrow -->
  <line x1="380" y1="78" x2="380" y2="90" stroke="#6b7280" stroke-width="1.5" marker-end="url(#arr)"/>

  <!-- ===== L2 ===== -->
  <rect x="10" y="90" width="740" height="42" rx="5" fill="#f0fdf4" stroke="#22c55e" stroke-width="1.2"/>
  <text x="22" y="108" font-weight="bold" fill="#15803d">L2: Gene Completeness (PASS / WARN / FAIL)</text>
  <text x="22" y="122" fill="#374151">tblastn &#x2192; Complete / Partial / Missing. FAIL: missing &gt; 50% OR complete &lt; 50%</text>

  <!-- arrow -->
  <line x1="380" y1="132" x2="380" y2="144" stroke="#6b7280" stroke-width="1.5" marker-end="url(#arr)"/>

  <!-- ===== L3 ===== -->
  <rect x="10" y="144" width="740" height="108" rx="5" fill="#fff7ed" stroke="#f97316" stroke-width="1.2"/>
  <text x="22" y="162" font-weight="bold" fill="#c2410c">L3: Node-Path Assessment (detection, capped PASS/WARN)</text>
  <text x="22" y="178" fill="#374151">D1: Read Support (effective reads vs __SUPPORT_THRESHOLD_PCT__ median depth threshold)</text>
  <text x="22" y="194" fill="#374151">D2: Depth Continuity (zero/low window presence; VMR descriptive only)</text>
  <text x="22" y="210" fill="#374151">Het: Haplotype mixture analysis (per-site composition + cross-site phasing)</text>
  <text x="22" y="228" fill="#374151">D2-final = reconcile(D2-model, Het); Het is senior when alignment evidence exists</text>
  <text x="22" y="244" fill="#374151">continuity_grade recalculated from l3_verdict (het-driven, capped WARN)</text>

  <!-- arrow -->
  <line x1="380" y1="252" x2="380" y2="264" stroke="#6b7280" stroke-width="1.5" marker-end="url(#arr)"/>

  <!-- ===== L4 ===== -->
  <rect x="10" y="264" width="740" height="48" rx="5" fill="#fef2f2" stroke="#ef4444" stroke-width="1.2"/>
  <text x="22" y="282" font-weight="bold" fill="#b91c1c">L4: Configuration Diversity (capped PASS/WARN)</text>
  <text x="22" y="300" fill="#374151">Phenomena: ALT_CONFIG / CONFIG_LOSS / CONSISTENT (neutral detection, not attribution)</text>

  <!-- arrow -->
  <line x1="380" y1="312" x2="380" y2="324" stroke="#6b7280" stroke-width="1.5" marker-end="url(#arr)"/>

  <!-- ===== L5 ===== -->
  <rect x="10" y="324" width="740" height="52" rx="5" fill="#faf5ff" stroke="#8b5cf6" stroke-width="1.2"/>
  <text x="22" y="342" font-weight="bold" fill="#6d28d9">L5: Verdict Integration Matrix (attribution + grading, PASS/WARN/FAIL)</text>
  <text x="22" y="358" fill="#374151">Tier 1: low-support/gene-absent segment | Tier 2: Structural misjoin | Tier 3: CONFIG_LOSS | Tier 4: Local misassembly</text>
  <text x="22" y="372" fill="#374151">FAIL only from L5 (e.g. UNSUPPORTED_SEGMENT, STRUCTURAL_MISJOIN, LOCAL_MISASSEMBLY_STRONG)</text>

  <!-- arrow to overall -->
  <line x1="380" y1="376" x2="380" y2="395" stroke="#6b7280" stroke-width="1.5" marker-end="url(#arr)"/>

  <!-- Overall grade -->
  <rect x="140" y="395" width="480" height="40" rx="5" fill="#1f2937"/>
  <text x="380" y="420" text-anchor="middle" fill="white" font-weight="bold">Overall Grade = worst(L2, L3, L4, L5)  &#x2014;  L3/L4 capped at WARN</text>

  <!-- arrowhead marker -->
  <defs>
    <marker id="arr" markerWidth="8" markerHeight="8" refX="4" refY="4" orient="auto">
      <path d="M0,0 L0,8 L8,4 z" fill="#6b7280"/>
    </marker>
  </defs>
</svg>'''

    terms_html = '''
<details style="margin:12px 0;"><summary style="cursor:pointer;font-weight:bold;font-size:14px;color:#1f2937;">
Pipeline Diagram &amp; Terminology</summary>
<div style="padding:6px 0;">

<h3 style="font-size:14px;color:#1f2937;margin:16px 0 8px">Node Types</h3>
<dl style="margin:0">
  <dt class="glossary-term">isolated</dt>
  <dd class="glossary-def">No self-loop, zero external GFA links. Both ends disconnected. Recorded in the <code>graph_topology</code> column as <code>isolated</code>; the read-support verdict keeps the D1 support fact (fix6.10 T-B — topology no longer overwrites support).</dd>
  <dt class="glossary-term">dangling</dt>
  <dd class="glossary-def">No self-loop, exactly one external GFA link. One end open (hanging port). Recorded in the <code>graph_topology</code> column as <code>dangling</code>; the read-support verdict keeps the D1 support fact (fix6.10 T-B).</dd>
  <dt class="glossary-term">simple</dt>
  <dd class="glossary-def">No self-loop, left_degree=1 and right_degree=1 (one connection at each end). Normal linear assembly segment.</dd>
  <dt class="glossary-term">self_loop</dt>
  <dd class="glossary-def">Self-loop only, no external links. Pure circular/closed node.</dd>
  <dt class="glossary-term">self_loop_simple</dt>
  <dd class="glossary-def">Self-loop plus exactly one external GFA link. Circular node with a single external connection.</dd>
  <dt class="glossary-term">hub</dt>
  <dd class="glossary-def">Two or more external links total (or self-loop with &ge;2 external links). Multi-path branching node representing structural heteroplasmy or junction.</dd>
</dl>

<h3 style="font-size:14px;color:#1f2937;margin:16px 0 8px">Bait Modes</h3>
<dl style="margin:0">
  <dt class="glossary-term">node</dt>
  <dd class="glossary-def">Bait = full contig sequence. Used for isolated, dangling, simple, and self-loop node assessment.</dd>
  <dt class="glossary-term">path</dt>
  <dd class="glossary-def">Bait = upstream_anchor + contig + downstream_anchor (composite). Used for Hub node paths to verify structural connectivity.</dd>
  <dt class="glossary-term">path link</dt>
  <dd class="glossary-def">Bait = contig_tail + contig_head (loop closure) or neighbor_anchor + contig (link boundary). Used for self-loop closure and dangling/self_loop_simple external link verification.</dd>
</dl>

<h3 style="font-size:14px;color:#1f2937;margin:16px 0 8px">Effective Read Classification</h3>
<dl style="margin:0">
  <dt class="glossary-term">R_FL (Read Full-Length)</dt>
  <dd class="glossary-def">read_cov_frac &ge; 0.98 AND pident &ge; 98%. The read&rsquo;s aligned region covers &ge;98% of the read length (the read is almost entirely consumed by the bait alignment). Used as support evidence for long node baits (&gt; N50).</dd>
  <dt class="glossary-term">R_SP (Read Spanning)</dt>
  <dd class="glossary-def">bait_cov_frac &ge; 0.98 AND pident &ge; 98%. The read covers &ge;98% of the bait end-to-end (the bait is almost entirely consumed by the alignment). Used as support evidence for short node baits, path baits, and path link baits.</dd>
  <dt class="glossary-term">R_PL (Read Partial-Length)</dt>
  <dd class="glossary-def">pident &ge; 98% but does not qualify as R_FL or R_SP. Contributes to &ldquo;Other reads&rdquo; in the depth plot for long baits.</dd>
  <dt class="glossary-term">R_LOCAL (Read Local)</dt>
  <dd class="glossary-def">pident &ge; 98% but coverage is local (neither R_FL, R_SP, nor R_PL). Contributes to &ldquo;Other reads&rdquo; in the depth plot for short baits. For short baits with R_SP=0, R_LOCAL provides diagnostic heterogeneity signal.</dd>
</dl>

<h3 style="font-size:14px;color:#1f2937;margin:16px 0 8px">Heterogeneity Analysis (fix6 F-L3-5: terminology)</h3>
<dl style="margin:0">
  <dt class="glossary-term">Region (window union)</dt>
  <dd class="glossary-def">Adjacent problem windows (zero/low depth, gap &le;2 windows) are merged into contiguous regions for targeted BLAST. Region length may not be an exact multiple of window size due to 50% overlap and end-of-bait extension. Each region carries <code>window_ids</code> (e.g. w3&ndash;w5) linking back to the D2 window table.</dd>
  <dt class="glossary-term">Per-site compositional heterogeneity (*_base_freq.tsv)</dt>
  <dd class="glossary-def">Per-position base frequencies within a region. Shows allele composition at each position but does NOT reconstruct cross-site haplotypes. Tier1+Tier2 reads contribute.</dd>
  <dt class="glossary-term">Haplotype mixture analysis (*_haplotype_reads.tsv)</dt>
  <dd class="glossary-def">Cross-site phased haplotype test: a 2-component binomial mixture (EM) over reads that co-cover &ge;2 variant sites. Per-read responsibilities, component rates (p0/p1), mixing weight (&pi;), and &Delta;BIC are persisted. Triggered only when |V| &ge; 2 phasing reads exist.</dd>
  <dt class="glossary-term">Tier1 reads</dt>
  <dd class="glossary-def">pident &ge; 98%. Clean support evidence for per-position base composition.</dd>
  <dt class="glossary-term">Tier2 reads (recovery band)</dt>
  <dd class="glossary-def">pident &isin; [90%, 98%) AND window coverage &ge; 90%. Divergent reads that are formal evidence for heterogeneity analysis. Captured to detect misassembly signals that pure &ge;98% reads miss.</dd>
</dl>

<h3 style="font-size:14px;color:#1f2937;margin:16px 0 8px">2-Dimension Assessment Framework</h3>
<dl style="margin:0">
  <dt class="glossary-term">Dimension 1: Read Support</dt>
  <dd class="glossary-def">Effective read count vs threshold = max(3, __SUPPORT_THRESHOLD_PCT__ &times; graph_median_depth). PASS &gt; threshold, WARN &ge; 1 but &lt; threshold, FAIL = 0. The ratio is support_threshold_ratio, not per-bait support_ratio.</dd>
  <dt class="glossary-term">Dimension 2: Depth Continuity</dt>
  <dd class="glossary-def">500 bp sliding windows (250 bp step). PASS: no zero windows (VMR is descriptive only, does not drive verdict). WARN: any zero windows present. VMR is retained as a depth-plot descriptor. fix6: WARN_DISCONTINUOUS (VMR-driven) and PASS_ELEVATED removed.</dd>
</dl>

<h3 style="font-size:14px;color:#1f2937;margin:16px 0 8px">Diagnostic Codes</h3>
<dl style="margin:0">
  <dt class="glossary-term">HIGH_DEPTH</dt>
  <dd class="glossary-def">Depth ratio &gt; 1.5x graph median. Suggests repeat region, plastid contamination, or unresolved duplication.</dd>
  <dt class="glossary-term">LOW_DEPTH</dt>
  <dd class="glossary-def">Depth ratio &lt; 0.5x graph median. Suggests nuclear contamination or random alignment artifact.</dd>
  <dt class="glossary-term">SUPPORT_WARN</dt>
  <dd class="glossary-def">Insufficient effective reads supporting this bait (fix6: L3 capped at WARN; FAIL via L5 only).</dd>
  <dt class="glossary-term">CONTINUITY_WARN</dt>
  <dd class="glossary-def">Zero or low-depth windows detected. Triggers het analysis for attribution (fix6: L3 capped at WARN).</dd>
  <dt class="glossary-term">graph_topology = isolated</dt>
  <dd class="glossary-def" style="color:#FF9800;">Node has no GFA connections (fix6.10 T-B: recorded in the graph_topology column, not the support verdict). Sent to L4 Phase A: classified by BLAST redundancy, depth ratio, and gene content.</dd>
  <dt class="glossary-term">graph_topology = dangling</dt>
  <dd class="glossary-def" style="color:#FF9800;">Node has exactly one GFA connection / hanging port (fix6.10 T-B: recorded in the graph_topology column, not the support verdict). Sent to L4 Phase A: free-node classification + junction reliability check.</dd>
  <dt class="glossary-term">REPEAT_REDUNDANT</dt>
  <dd class="glossary-def">Phase A: BLAST hit (identity &ge; 80%, align &ge; 100 bp) to a connected graph node. Likely a redundant repeat copy. Suggested removal.</dd>
  <dt class="glossary-term">LOW_DEPTH_SUSPECT</dt>
  <dd class="glossary-def">Phase A: depth_ratio &lt; 0.20 (below 20% of graph median). Insufficient depth for mt classification.</dd>
  <dt class="glossary-term">PLASTID_CONTAMINATION</dt>
  <dd class="glossary-def">Phase A: plastid gene(s) detected and no mt genes; elevated depth. Chloroplast-derived sequence.</dd>
  <dt class="glossary-term">UNIQUE_MT_FRAGMENT</dt>
  <dd class="glossary-def">Phase A: non-redundant node with mt gene content. Retain for assembly.</dd>
  <dt class="glossary-term">UNKNOWN_ORIGIN</dt>
  <dd class="glossary-def">Phase A: no diagnostic gene evidence; origin unclear. Manual review required.</dd>
  <dt class="glossary-term">FALSE_CONNECTION</dt>
  <dd class="glossary-def">Phase B S2: D1=FAIL + D2=INSUFFICIENT. Zero read evidence; assembly artifact path.</dd>
  <dt class="glossary-term">LOW_FREQUENCY_CONFORMER</dt>
  <dd class="glossary-def">Phase B S1: WARN_LOW + PASS with a passing sibling path. Low-frequency structural isomer; verify junction repeats.</dd>
  <dt class="glossary-term">UNRELIABLE_PATH</dt>
  <dd class="glossary-def">Phase B S1: WARN_LOW + PASS, no sibling path passes D1+D2. Connection relationship unreliable.</dd>
  <dt class="glossary-term">REPEAT_MISASSEMBLY_SUSPECT</dt>
  <dd class="glossary-def">Phase B S1: WARN_LOW + PASS, all siblings also low-support. Likely repeat-induced misassembly.</dd>
  <dt class="glossary-term">BOUNDARY_EFFECT (legacy)</dt>
  <dd class="glossary-def">Legacy Phase B label retained for supplementary detail; no longer a primary verdict (fix5 F7: benign-boundary now delegated to het=CONSISTENT).</dd>
  <dt class="glossary-term">DEPTH_ANOMALY</dt>
  <dd class="glossary-def">Phase B S4: PASS + FAIL, zero windows not limited to boundary. Possible repeat-induced chimera or structural discontinuity.</dd>
  <dt class="glossary-term">NODE_DEPTH_ANOMALY</dt>
  <dd class="glossary-def">Phase B S3: PASS + WARN, anomalous node(s) identified within the path that are the root cause of path-level WARN.</dd>
  <dt class="glossary-term">DEPTH_HETEROGENEOUS</dt>
  <dd class="glossary-def">Phase B S3: PASS + WARN, all constituent nodes individually normal. Path-level depth heterogeneity (repeat or SV boundary).</dd>
</dl>

<h3 style="font-size:14px;color:#1f2937;margin:16px 0 8px">Scoring Thresholds (fix6)</h3>
<ul style="font-size:13px;padding-left:18px">
  <li><strong>Unit grade</strong>: worst(D1, D2), then het-driven recalculation (capped WARN)</li>
  <li><strong>L3: Node-Path Assessment</strong>: worst of all unit grades (capped WARN)</li>
  <li><strong>L4: Configuration Diversity</strong>: WARN if CONFIG_LOSS present (capped WARN)</li>
  <li><strong>L5: Verdict Integration Matrix</strong>: worst attribution grade (can FAIL)</li>
  <li><strong>Overall</strong>: worst(L2, L3, L4, L5) &#x2014; L3/L4 never contribute FAIL</li>
</ul>

</div></details>'''

    # Insert SVG inside the details block (before the terminology section)
    terms_with_svg = terms_html.replace(
        '<div style="padding:6px 0;">',
        f'<div style="padding:6px 0;">{pipeline_svg}',
        1,
    )
    try:
        _gloss_ratio = float(support_threshold_ratio)
    except (TypeError, ValueError):
        _gloss_ratio = 0.20
    if abs(_gloss_ratio * 100 - round(_gloss_ratio * 100)) < 1e-6:
        _gloss_pct = '%d%%' % int(round(_gloss_ratio * 100))
    else:
        _gloss_pct = '%.2f%%' % (_gloss_ratio * 100)
    terms_with_svg = terms_with_svg.replace('__SUPPORT_THRESHOLD_PCT__', _gloss_pct)
    return terms_with_svg


def render_references_body() -> str:
    """Render the References panel (v4.5)."""
    refs = [
        (
            '[1] hifisr',
            'HiFi Structural Read classification &mdash; FL/Partial read classification concept.',
            'https://github.com/zouyinstein/hifisr',
            'GitHub: github.com/zouyinstein/hifisr',
        ),
        (
            '[2] BLAST+',
            'Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, Madden TL. '
            'BLAST+: architecture and applications. '
            '<em>BMC Bioinformatics</em>, 10:421, 2009.',
            'https://doi.org/10.1186/1471-2105-10-421',
            'doi:10.1186/1471-2105-10-421',
        ),
        (
            '[3] NumPy',
            'Harris CR, et al. Array programming with NumPy. '
            '<em>Nature</em>, 585, 357&ndash;362, 2020.',
            'https://doi.org/10.1038/s41586-020-2649-2',
            'doi:10.1038/s41586-020-2649-2',
        ),
        (
            '[4] Matplotlib',
            'Hunter JD. Matplotlib: A 2D Graphics Environment. '
            '<em>Computing in Science &amp; Engineering</em>, 9(3):90&ndash;95, 2007.',
            'https://doi.org/10.1109/MCSE.2007.55',
            'doi:10.1109/MCSE.2007.55',
        ),
    ]
    parts = ['<ul class="ref-list">']
    for label, desc, url, link_text in refs:
        parts.append(
            f'<li><strong>{_escape(label)}</strong> &mdash; '
            f'{desc} '
            f'<a href="{_escape(url)}" target="_blank" rel="noopener">{_escape(link_text)}</a>'
            f'</li>'
        )
    parts.append('</ul>')
    return ''.join(parts)


def render_l4_diversity_body(diversity_summary: Optional[dict],
                             l4_dir: Optional[str] = None,
                             repeat_svg_path: Optional[str] = None,
                             sample_name: Optional[str] = None) -> str:
    """Render L4: Configuration Diversity panel."""
    if not diversity_summary:
        return '<p class="note">No configuration diversity data available.</p>'

    n_ru = diversity_summary.get('n_repeat_units', 0)
    n_mis = diversity_summary.get('n_alt_config_signals',
                                  diversity_summary.get('n_misassembly_signals', 0))
    n_alt = diversity_summary.get('n_alternative_configurations', 0)
    ccr = diversity_summary.get('configuration_capture_rate',
                                diversity_summary.get('diversity_index', 0))
    n_g = diversity_summary.get('n_reliable_edges', 0)
    n_s = diversity_summary.get('n_missing_supported_connections', 0)
    n_edges_raw = diversity_summary.get('n_edges_raw', 0)
    n_orig = diversity_summary.get('n_original_supported', 0)
    n_swap = diversity_summary.get('n_swapped_supported', 0)
    n_tested = diversity_summary.get('n_configurations_tested', 0)
    n_supported = diversity_summary.get('n_configurations_supported', 0)

    parts = []
    _downgrade_reason = diversity_summary.get('downgrade_reason')
    _audit_status = diversity_summary.get('s_audit_status') or ''
    _audit_reason = diversity_summary.get('s_audit_reason') or ''
    if _downgrade_reason:
        _audit_note = ''
        if _audit_status == 'INCOMPLETE':
            _audit_note = (
                ' Breakpoint positions are not fully auditable (%s); '
                'the integer is diagnostic and capture_rate is not a '
                'manuscript value.'
                % _escape(_audit_reason or 'INCOMPLETE'))
        parts.append(
            '<p class="warn-banner" style="padding:10px 12px;border-left:4px solid '
            '#f59e0b;background:#fffbeb;color:#92400e;border-radius:4px;margin:8px 0;">'
            '<strong>L4 grade: WARN.</strong> ' + _downgrade_reason
            + _audit_note + '</p>'
        )
    _sample_badge = ''
    if sample_name:
        _sample_badge = (
            f'<span style="float:right;font-size:11px;color:#6b7280;">'
            f'Sample: <b>{_escape(sample_name)}</b></span>'
        )
    parts.append(
        '<p class="table-note">'
        f'{_sample_badge}'
        'Configuration diversity evaluates how completely the assembly graph captures '
        'repeat-mediated structural variants. It is read in two steps: '
        '(1) which repeats were identified, and (2) configuration integrity analysis '
        '(path reliability, missing configurations, capture rate).'
        '</p>'
    )

    # fix4: Step 1 — Repeat Identification (pure identification, no quality judgment)
    _ident_rows = [
        ('Repeat units (total)', n_ru),
    ]
    for _lbl, _key in [
            ('  Intra-node repeats', 'n_intra_node_repeats'),
            ('  Inter-node repeats', 'n_inter_node_repeats'),
            ('  Mixed repeats', 'n_mixed_repeats'),
            ('  Median repeat length (bp)', 'repeat_median_length'),
            ('  Max repeat length (bp)', 'repeat_max_length')]:
        if diversity_summary.get(_key) is not None:
            _ident_rows.append((_lbl, diversity_summary.get(_key)))
    parts.append(
        '<h3 style="font-size:14px;color:#1f2937;margin:16px 0 8px;">'
        '1. Repeat Identification</h3>')
    parts.append(_render_kv_table(_ident_rows))

    # fix4: Step 2 — Configuration Integrity Analysis
    parts.append(
        '<h3 style="font-size:14px;color:#1f2937;margin:16px 0 8px;">'
        '2. Configuration Integrity Analysis</h3>')
    parts.append(
        '<p class="table-note" style="font-size:11px;">'
        'Configuration capture rate = |G| / (|G| + |S|) is read inside the '
        'assessable repeats: units whose paths never reach T and that were '
        'seen only by window rescue stay in the unassessable list and do not '
        'enter |S|. Equivalence-folded baits are removed from |S|; the '
        'pre-fold count is kept for audit. The rate measures connection-'
        '<b>topology completeness</b>, not junction reliability (fix6.9 T13a/D6). '
        '|G| = GFA junctions the graph built whose spanning bridge-read support '
        '&ge; T (the <b>same</b> threshold T used for |S|; not D1/D2, not '
        'PASS_JUNCTION). |S| = read-supported recombination connections '
        '(swapped support &ge; T) the graph failed to capture. '
        '<b>L4 grade is driven independently by |S| + effective ALT_CONFIG</b>; '
        'capture_rate is a completeness display only; junction reliability '
        '(PASS/WARN_JUNCTION_GAP) is a separate axis shown below. '
        '</p>')

    # (a) Summary Table — one row per RU
    per_ru_list = diversity_summary.get('per_ru', [])
    n_confident_ru = diversity_summary.get('n_confident_repeat_units', 0)
    n_tentative_ru = diversity_summary.get('n_tentative_repeat_units', 0)
    if per_ru_list:
        # fix5 F2a: neutral phenomenon codes (ALT_CONFIG / LOW_SUPPORT /
        # ZERO_SUPPORT) replace the old MISASSEMBLY / UNSUPPORTED judgements.
        _cls_colors = {
            'CONSISTENT': '#dcfce7', 'CONFIG_LOSS': '#fef9c3',
            'ALT_CONFIG': '#ffedd5', 'LOW_SUPPORT': '#f3f4f6',
            'ZERO_SUPPORT': '#f3f4f6',
            'MISASSEMBLY': '#fee2e2', 'UNSUPPORTED': '#f3f4f6',
        }
        parts.append(
            '<table class="data-table" style="font-size:11px;margin:8px 0;">'
            '<thead><tr>'
            '<th>RU</th><th>Length</th><th>Copies</th><th>Type</th>'
            '<th>Orig (sup/total)</th><th>Swap (sup/total)</th>'
            '<th>RU Phenomenon</th><th title="counts toward |S| (swapped support '
            '&ge; T)">In |S|</th>'
            '<th style="color:#9ca3af;">Copy Support</th>'
            '<th title="RU detection quality (repeat-detection confidence) — '
            'distinct from the path-validation phenomenon at left." '
            'style="color:#9ca3af;">Detection (RU_Quality)</th>'
            '</tr></thead><tbody>')
        # fix6.9 T15: order RUs by severity so the RUs needing attention top.
        _ru_sev = {'CONFIG_LOSS': 0, 'ALT_CONFIG': 1, 'LOW_SUPPORT': 2,
                   'ZERO_SUPPORT': 3, 'CONSISTENT': 4}

        def _ru_sort_key(ru):
            _c = ru.get('ru_phenomenon', ru.get('classification', 'UNKNOWN'))
            _rid = str(ru.get('ru_id', ''))
            import re as _re
            _m = _re.search(r'(\d+)', _rid)
            return (_ru_sev.get(_c, 9), int(_m.group(1)) if _m else 10 ** 9, _rid)

        for ru in sorted(per_ru_list, key=_ru_sort_key):
            _cls = ru.get('ru_phenomenon', ru.get('classification', 'UNKNOWN'))
            _bg = _cls_colors.get(_cls, '#ffffff')
            _in_s = ('Y' if ru.get('counted_in_S', ru.get(
                'counted_in_capture_rate', False)) else 'N')
            parts.append(
                f'<tr style="background:{_bg};">'
                f'<td>{_escape(str(ru.get("ru_id", "")))}</td>'
                f'<td style="text-align:right;">{ru.get("consensus_length", "")}</td>'
                f'<td style="text-align:right;">{ru.get("n_copies", "")}</td>'
                f'<td>{_escape(str(ru.get("repeat_type", "")))}</td>'
                f'<td style="text-align:center;">'
                f'{ru.get("orig_supported", 0)}/{ru.get("orig_paths", 0)}</td>'
                f'<td style="text-align:center;">'
                f'{ru.get("swap_supported", 0)}/{ru.get("swap_paths", 0)}</td>'
                f'<td><b>{_escape(_cls)}</b></td>'
                f'<td style="text-align:center;">{_in_s}</td>'
                f'<td style="color:#9ca3af;">'
                f'{_escape(str(ru.get("copy_support_status", "") or "—"))}</td>'
                f'<td style="color:#9ca3af;">'
                f'{_escape(str(ru.get("confidence", "")))}</td>'
                f'</tr>')
        parts.append('</tbody></table>')
        parts.append(
            '<p class="table-note" style="font-size:10px;color:#6b7280;">'
            '<b>RU Phenomenon</b> (path validation, L4 reports only; L5 attributes): '
            'CONSISTENT / CONFIG_LOSS (completeness gap) / ALT_CONFIG (graph config '
            'unsupported, alternative supported) / LOW_SUPPORT (0&lt;support&lt;T) / '
            'ZERO_SUPPORT (==0). '
            '<b>Copy Support</b> = worst D1 verdict_support across all copy nodes '
            'within the RU (supply L5 low-support attribution context; does not drive L4 '
            'grading). '
            '<b>Detection (RU_Quality)</b> is the orthogonal '
            'repeat-detection confidence (fix5 F5: renamed from "Confidence" to remove '
            'the overlap with the path-validation result).</p>')
    else:
        parts.append(
            '<p class="table-note" style="font-size:11px;color:#6b7280;">'
            f'(Per-RU detail not available; Confident={n_confident_ru}, '
            f'Tentative={n_tentative_ru}. '
            f'Original paths supported: {n_orig}, '
            f'Swapped paths supported: {n_swap}.)</p>')

    # (b) Capture rate summary
    _denom = n_g + n_s
    _cap_status = diversity_summary.get('capture_rate_status')
    _cap_reason = diversity_summary.get('capture_rate_reason') or ''
    if isinstance(ccr, bool):
        ccr = None
    if _cap_status == 'UNDETERMINED' or (
            ccr is None and _cap_status != 'N/A'):
        _ccr_disp = 'UNDETERMINED (empty denominator; rate undefined)'
        if _cap_reason and _cap_reason not in _ccr_disp:
            _ccr_disp = 'UNDETERMINED (%s; rate undefined)' % _cap_reason
    elif _cap_status == 'N/A' or ccr == 'N/A':
        # fix6.1 (A3/B8): whole graph has no analyzable topology.
        _ccr_disp = 'N/A (no analyzable topology)'
    elif isinstance(ccr, (int, float)):
        _ccr_disp = (f'{ccr:.3f} = {n_g} / ({n_g} + {n_s})'
                     if _denom else f'{ccr:.3f}')
        if float(ccr) == 1.0 and _denom:
            _ccr_disp += ' (every read-supported connection is already in the graph)'
    else:
        _ccr_disp = str(_cap_status or ccr)
    if _audit_status == 'INCOMPLETE':
        _s_disp = '%s (diagnostic only; %s)' % (
            n_s, _audit_reason or 'audit incomplete')
    else:
        _s_disp = n_s
    _audit_disp = _audit_status or '—'
    if _audit_reason:
        _audit_disp = '%s (%s)' % (_audit_status, _audit_reason)
    # fix6.9 T15: |G| renamed to a completeness metric + denominator note; a
    # SEPARATE junction-reliability axis (n_pass/n_warn) is shown distinctly.
    _n_jpass = diversity_summary.get('n_junctions_pass', 0)
    _n_jwarn = diversity_summary.get('n_junctions_warn', 0)
    _summary_rows = [
        ('Configuration Capture Rate (completeness)', _ccr_disp),
        ('Captured supported junctions |G|',
         f'{n_g} of {n_edges_raw} distinct GFA junctions have spanning support &ge; T'),
        ('Missing supported connections |S|', _s_disp),
        ('|S| before bait-equivalence fold',
         diversity_summary.get('n_s_before_equivalence_collapse', n_s)),
        ('Unassessable repeat units (window rescue only)',
         diversity_summary.get('n_repeat_units_unassessable', 0)),
        ('|S| breakpoint audit', _audit_disp),
        ('Alternative-config signals (effective ALT_CONFIG)', n_mis),
        ('Junction reliability (separate axis, not in capture_rate)',
         f'n_pass={_n_jpass} / n_warn={_n_jwarn} '
         '(data source: L3 junction rollup verdict — PASS_JUNCTION / '
         'WARN_JUNCTION_GAP; WARN junctions are still captured in |G|)'),
    ]
    parts.append(_render_kv_table(_summary_rows))

    # (c) Collapsible detail for problem RUs only
    _problem_rus = [ru for ru in per_ru_list
                    if ru.get('ru_phenomenon', ru.get('classification')) not in ('CONSISTENT', None)]
    # fix5 F2a: phenomena ranked descriptively (L4 no longer judges severity;
    # L5 owns the misassembly attribution). ALT_CONFIG surfaced first as it is
    # the most actionable structural phenomenon.
    _severity_order = {'ALT_CONFIG': 0, 'CONFIG_LOSS': 1,
                       'LOW_SUPPORT': 2, 'ZERO_SUPPORT': 3,
                       'MISASSEMBLY': 0, 'UNSUPPORTED': 2}
    _problem_rus.sort(key=lambda r: _severity_order.get(
        r.get('ru_phenomenon', r.get('classification', '')), 9))
    _severity_css = {'ALT_CONFIG': 'warn', 'CONFIG_LOSS': 'warn',
                     'LOW_SUPPORT': 'info', 'ZERO_SUPPORT': 'info',
                     'MISASSEMBLY': 'warn', 'UNSUPPORTED': 'info'}
    for ru in _problem_rus:
        _cls = ru.get('ru_phenomenon', ru.get('classification', 'UNKNOWN'))
        _css = _severity_css.get(_cls, 'info')
        _ru_id = ru.get('ru_id', '?')
        _length = ru.get('consensus_length', '?')
        _rtype = ru.get('repeat_type', '?')
        _n_copies = ru.get('n_copies', '?')
        _copies_str = ru.get('copies_display', '')
        _best_orig = ru.get('best_orig_summary', '')
        _best_swap = ru.get('best_swap_summary', '')
        _recom_note = ru.get('recombination_note', '')
        _recommendation = ru.get('recommendation', '')
        parts.append(
            f'<details class="diag-bin" style="margin:6px 0;">'
            f'<summary class="{_css}" style="cursor:pointer;padding:6px 10px;'
            f'border-radius:4px;font-size:12px;">'
            f'<b>{_escape(_ru_id)}</b> &mdash; {_escape(_cls)} '
            f'({_length}bp, {_escape(str(_rtype))}, {_n_copies} copies)'
            f'</summary>'
            f'<div style="padding:8px 12px;font-size:11px;">')
        if _copies_str:
            parts.append(f'<p><b>Copy positions:</b> {_escape(_copies_str)}</p>')
        if _best_orig:
            parts.append(f'<p><b>Best original:</b> {_escape(_best_orig)}</p>')
        if _best_swap:
            parts.append(f'<p><b>Best swapped:</b> {_escape(_best_swap)}</p>')
        if _recom_note:
            parts.append(f'<p><b>Recombination:</b> {_escape(_recom_note)}</p>')
        if _recommendation:
            parts.append(f'<p style="color:#1e40af;"><b>Recommendation:</b> {_escape(_recommendation)}</p>')
        parts.append('</div></details>')

    # Repeat distribution SVG (moved from L5)
    if repeat_svg_path and os.path.isfile(repeat_svg_path):
        _rsvg = _embed_svg(repeat_svg_path)
        if _rsvg:
            parts.append(
                '<details style="margin:8px 0;">'
                '<summary style="cursor:pointer;font-weight:bold;font-size:13px;color:#374151;">'
                'Repeat Distribution on Graph</summary>'
                '<div style="text-align:center;padding:8px 0;">'
                f'{_rsvg}'
                '</div></details>'
            )

    return ''.join(parts)


def generate_help_html(output_path: str, sample_name: str = '',
                       support_threshold_ratio: float = 0.20) -> bool:
    """Generate standalone assess_help.html with glossary, methods, and formulas."""
    try:
        _help_ratio = float(support_threshold_ratio)
    except (TypeError, ValueError):
        _help_ratio = 0.20
    if abs(_help_ratio * 100 - round(_help_ratio * 100)) < 1e-6:
        _help_pct = '%d%%' % int(round(_help_ratio * 100))
    else:
        _help_pct = '%.2f%%' % (_help_ratio * 100)
    _help_factor = ('%.2f' % _help_ratio)
    html = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1.0"/>
<title>MitoCart Assess — Help &amp; Methods{(" — " + _escape(sample_name)) if sample_name else ""}</title>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
       max-width: 900px; margin: 0 auto; padding: 20px; color: #1f2937; line-height: 1.6; }}
h1 {{ font-size: 20px; border-bottom: 2px solid #2563eb; padding-bottom: 8px; }}
h2 {{ font-size: 16px; color: #1e40af; margin-top: 28px; }}
h3 {{ font-size: 14px; color: #374151; }}
table {{ border-collapse: collapse; width: 100%; margin: 8px 0; font-size: 13px; }}
th, td {{ border: 1px solid #d1d5db; padding: 6px 10px; text-align: left; }}
th {{ background: #f3f4f6; font-weight: 600; }}
.formula {{ background: #f8f9fa; border-left: 3px solid #2563eb; padding: 8px 14px;
            margin: 8px 0; font-family: "Cambria Math", "Times New Roman", serif;
            font-size: 14px; overflow-x: auto; }}
code {{ background: #f3f4f6; padding: 1px 4px; border-radius: 3px; font-size: 12px; }}
.note {{ font-size: 12px; color: #6b7280; }}
</style>
</head>
<body>
<h1>MitoCart Assess — Glossary &amp; Methods</h1>

<h2>1. Assessment Architecture (v4.9)</h2>
<table>
<tr><th>Layer</th><th>Name</th><th>Description</th></tr>
<tr><td>L1</td><td>Graph Overview</td><td>Topology metrics, depth, GC content from GFA</td></tr>
<tr><td>L2</td><td>Gene Completeness</td><td>tblastn vs reference protein set</td></tr>
<tr><td>L3</td><td>Node-Path Assessment</td><td>D1 Read Support + D2 Depth Continuity</td></tr>
<tr><td>L4</td><td>Configuration Diversity</td><td>Repeat-mediated recombination quantification</td></tr>
<tr><td>L5</td><td>Diagnostics</td><td>Quadrant classification + context-based diagnosis</td></tr>
<tr><td>L6</td><td>Summary</td><td>Overall grade, key findings, actions</td></tr>
</table>

<h2>2. L3 Dimension 1: Read Support</h2>
<h3>2.1 Support Threshold</h3>
<div class="formula">
threshold = max(3, &lfloor;{_help_factor} &times; graph_median_depth&rfloor;)
</div>
<p><code>graph_median_depth</code> is computed from nodes with &ge;3 detected genes (L2 gene-guided filtering).
The {_help_pct} factor (<code>support_threshold_ratio</code>) approximates the minimum expected full-length/spanning read count for a
correctly assembled region at the assembly's median coverage. The default ratio is 0.20.
This ratio is not the per-bait <code>support_ratio</code> (node mean depth / threshold).</p>

<h3>2.2 Support Ratio</h3>
<div class="formula">
support_ratio = node_mean_depth / threshold
</div>
<p>Reports how many times the minimum-depth threshold is met by the bait's mean
read depth. Mean depth is used (rather than the raw spanning read count, which
scales with bait length and sequencing yield) so the ratio is comparable across
baits. Values &ge;1.0 indicate the region reaches the expected coverage. The
PASS/WARN verdict itself is keyed on the spanning read count
<code>n_support = max(R_FL, R_SP)</code> versus the threshold.</p>

<h3>2.3 Verdict Rules</h3>
<table>
<tr><th>Verdict</th><th>Condition</th></tr>
<tr><td>PASS_SUPPORT</td><td>n_support &ge; threshold</td></tr>
<tr><td>WARN_LOW_SUPPORT</td><td>1 &le; n_support &lt; threshold</td></tr>
<tr><td>WARN_ISOLATED</td><td>Isolated node (no links)</td></tr>
<tr><td>FAIL_NO_SUPPORT</td><td>n_support = 0</td></tr>
</table>

<h2>3. L3 Dimension 2: Depth Continuity</h2>
<h3>3.1 Window-based Depth Profiling</h3>
<p>Bait sequences are divided into non-overlapping 500 bp windows (250 bp step, 50% overlap).
Per-window depth is computed from aligned reads (same type as D1).</p>

<h3>3.2 Variance-to-Mean Ratio (VMR)</h3>
<div class="formula">
VMR = Var(window_depths) / Mean(window_depths)
</div>
<p>VMR measures overdispersion. For Poisson-distributed coverage, VMR &approx; 1.
High VMR (&ge; 25) suggests chimeric assembly or structural variation.
The threshold of 25 is empirically derived: at typical plant mitochondrial coverage
(50–100×), a VMR of 25 corresponds to a coefficient of variation of ~50%,
which exceeds normal biological variation in correctly assembled contigs.</p>

<h3>3.3 Continuity Score</h3>
<div class="formula">
continuity_score = 1 &minus; zero_window_frac
</div>
<p>Where <code>zero_window_frac = zero_window_count / n_windows</code>.
A score of 1.0 indicates no zero-depth windows (perfect continuity).</p>

<h3>3.4 Boundary Zero-Window Test</h3>
<p>For hub-spanning paths, some zero-depth windows are expected at node boundaries
due to the read-length "dome" effect. A Poisson model estimates the expected number:</p>
<div class="formula">
&lambda; = n_ramp_windows &times; p<sub>zero</sub><br/>
p<sub>zero</sub> = exp(&minus;mean_depth &times; ramp_fraction)<br/>
ramp_fraction = estimated fraction of ramp region covered by each window
</div>
<p>The q95 Poisson threshold and p-value determine if observed zero windows
significantly exceed the null expectation.</p>

<h3>3.5 Edge Ratio</h3>
<div class="formula">
edge_ratio = observed_ramp_depth / expected_ramp_depth
</div>
<p>Based on the N50-read-length dome model: reads aligning to path boundaries
create a depth ramp proportional to read length. The expected ramp depth
is modeled as a triangular distribution over the first/last N50 bp of the bait.
Edge ratio &lt;0.5 (EDGE_DEPLETED) suggests the junction may not exist in the actual genome;
&gt;1.5 (EDGE_ELEVATED) suggests repeat-mediated coverage inflation.</p>

<h2>4. L4 Configuration Diversity</h2>
<h3>4.1 Configuration Capture Rate</h3>
<div class="formula">
configuration_capture_rate = |G| / (|G| + |S|)
</div>
<p>Link-level completeness metric (replaces the former path-count
<code>diversity_index</code>). <strong>|G|</strong> = GFA junctions the graph
built whose spanning bridge-read support reaches the same threshold T used for
|S| (not a D1-and-D2 unit gate, and not PASS_JUNCTION alone). A sufficiently
supported self-loop is one such junction. <strong>|S|</strong> = recombination
breakpoint position pairs (link level) that the graph did not capture; pairs are
not collapsed to one count per repeat unit. T = max(3, {_help_pct} &times;
graph_median_depth), using <code>support_threshold_ratio</code> (default 0.20). An analyzable graph with |G|+|S| = 0 is
<code>UNDETERMINED</code> (empty denominator). A graph with no analyzable
topology remains <code>N/A</code>. These two states are not numeric rates.
Quadrant labels below describe path support; they do not replace the link-level counts:</p>
<ul>
<li><strong>ALT_CONFIG</strong> (original support &lt; T, swapped &ge; T): the
graph configuration is unsupported while an alternative is supported. fix5 (A0):
this is a <em>neutral phenomenon</em> reported by L4 only — the misassembly
judgement and any downgrade are owned by L5 attribution, not L4.</li>
<li><strong>CONFIG_LOSS</strong> (original &ge; T and swapped &ge; T): the graph
captured one real configuration but missed another &rarr; counts toward |S|
(fix6.9 T13b/D7: no longer filtered by copy-node D1 support). L4 grade = WARN
when |S| &gt; 0 <em>or</em> effective ALT_CONFIG &gt; 0 (read-vs-graph only;
low-support copies are surfaced by L5, not swallowed by L4).</li>
<li><strong>CONSISTENT</strong> (original &ge; T, swapped &lt; T): only the graph
configuration is supported. It does not add an |S| breakpoint pair. |G| is
counted from built GFA junctions with spanning support, not from this label.</li>
<li><strong>LOW_SUPPORT</strong> (0 &lt; max(orig,swap) &lt; T) /
<strong>ZERO_SUPPORT</strong> (both == 0): fix5 F2a split of the former
UNSUPPORTED, aligned with L3 WARN_LOW_SUPPORT / WARN_NO_SUPPORT. Neutral
phenomena for L5 to attribute.</li>
</ul>
<p>When the denominator is positive and |S| is zero, every counted read-supported
connection is already represented in the graph. Per-RU original/swapped support
is the maximum <code>Support_Count</code> across that RU's original/swapped
validation paths.</p>

<h2>5. Scoring System</h2>
<h3>5.1 Per-Bait Scores</h3>
<table>
<tr><th>Score</th><th>Formula</th><th>Range</th></tr>
<tr><td>support_ratio</td><td>node_mean_depth / threshold</td><td>[0, &infin;)</td></tr>
<tr><td>continuity_score</td><td>1 &minus; zero_window_frac</td><td>[0, 1]</td></tr>
</table>

<h3>5.2 Per-Graph Aggregates</h3>
<table>
<tr><th>Metric</th><th>Description</th></tr>
<tr><td>mean_support_ratio</td><td>Mean of all bait support_ratio values</td></tr>
<tr><td>mean_continuity_score</td><td>Mean of all bait continuity_score values</td></tr>
<tr><td>pass_length_bp</td><td>Total length of PASS-verdict baits</td></tr>
<tr><td>total_assessed_length_bp</td><td>Total length of all assessed baits</td></tr>
</table>

<h2>6. Overall Grading</h2>
<table>
<tr><th>Grade</th><th>Condition</th></tr>
<tr><td>PASS</td><td>All layers PASS</td></tr>
<tr><td>WARN</td><td>Any layer WARN, none FAIL</td></tr>
<tr><td>FAIL</td><td>Any layer FAIL</td></tr>
</table>

<p class="note" style="margin-top:24px;">
Generated by MitoCart Assess v4.9.
See <a href="https://github.com/zouyinstein/MitoCart" target="_blank">MitoCart GitHub</a> for source code.
</p>
</body>
</html>'''

    try:
        with open(output_path, 'w', encoding='utf-8') as f:
            f.write(html)
        logging.info(f"  Help documentation: {output_path}")
        return True
    except Exception as e:
        logging.warning(f"  Failed to write help HTML: {e}")
        return False


__all__ = [
    'STATUS_COLOUR',
    'STATUS_GLYPH',
    'generate_html_report',
    'generate_help_html',
    'write_assess_data_txt',
    'write_summary_txt',
    'render_topology_body',
    'render_node_path_assessment_body',
    'render_gene_body',
    'render_l4_diversity_body',
    'render_l4_diagnostics_body',
    'render_summary_body',
    'render_glossary_body',
    'render_references_body',
]
