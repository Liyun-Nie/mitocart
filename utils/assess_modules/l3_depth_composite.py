"""Per-node composite depth figures (fix6.5 L3 viz v1.2 P1-4/P1-5).

Coding authority: docs/fix6.5_L3_Visualization_Depth_Composite_Spec.md
"""

import logging
import os
from typing import Dict, List, Optional, Tuple

import numpy as np

from . import l3_schema as _schema

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False

UNIFORMITY_WINDOW_SIZE = 500
UNIFORMITY_STEP_SIZE = 250

_WARN_STOP = frozenset({'no_bridge', 'one_seam_gap'})
_WARN_PATH_CLASS = frozenset({'JUNCTION_GAP', 'MINORITY_REPEAT_PATH'})
_PATH_CLASS_COLOR = {
    'JUNCTION_GAP': '#EF6C00',
    'MINORITY_REPEAT_PATH': '#7c3aed',
    'ROUTING_OK': '#9ca3af',
}
_SELF_LOOP_TYPES = frozenset({
    'self_loop_node', 'self_loop_junction', 'loop_junction',
})
_MAX_WARN_CURVES = 6


def _make_windows(bait_len: int,
                  window_size: int = UNIFORMITY_WINDOW_SIZE,
                  step_size: int = UNIFORMITY_STEP_SIZE) -> List[Tuple[int, int]]:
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


def _core_segment(layout: List) -> Tuple[int, int]:
    for name, start, end in layout:
        if name in ('node', 'core'):
            return int(start), int(end)
    if layout:
        return 0, int(layout[-1][2])
    return 0, 0


def _anchor_extents(layout: List) -> Tuple[int, int]:
    up = down = 0
    for name, start, end in layout:
        if name == 'upstream_anchor':
            up = max(up, int(end) - int(start))
        elif name == 'downstream_anchor':
            down = max(down, int(end) - int(start))
    return up, down


def _support_depth_array(unit: Dict, key: str = '_support_depth') -> np.ndarray:
    depth = unit.get(key)
    if depth is None:
        return np.array([], dtype=np.int32)
    return np.asarray(depth, dtype=np.int32)


def _layered_depths(unit: Dict) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (fl, sp, total) depth arrays; fall back to effective depth if missing."""
    fl = _support_depth_array(unit, '_support_depth_fl')
    sp = _support_depth_array(unit, '_support_depth_sp')
    total = _support_depth_array(unit, '_support_depth_total')
    eff = _support_depth_array(unit, '_support_depth')
    if len(total) == 0 and len(eff) > 0:
        total = eff
    return fl, sp, total


def _plot_core_layers(
    ax,
    unit: Dict,
    layout: List,
    *,
    linewidth: float = 2.0,
    alpha: float = 1.0,
    zorder: int = 5,
    label_prefix: str = '',
    configure_axes: bool = True,
    x_min: Optional[float] = None,
    x_max: Optional[float] = None,
) -> Tuple[List[float], List[float], int, int]:
    """Plot R_FL/R_SP/total on core axis; return core curve xs/ys for envelope use."""
    fl, sp, total = _layered_depths(unit)
    ref = total if len(total) else (fl if len(fl) else sp)
    if len(ref) == 0:
        return [], [], 0, 0

    c_s, c_e = _core_segment(layout)
    up_ext, down_ext = _anchor_extents(layout)
    if configure_axes:
        x_lo = -float(up_ext) if x_min is None else x_min
        x_hi = float((c_e - c_s) + down_ext) if x_max is None else x_max
        ax.set_xlim(x_lo, x_hi)
        if up_ext > 0:
            ax.axvspan(x_lo, 0, color='#E0E0E0', alpha=0.45, zorder=0)
        if down_ext > 0:
            ax.axvspan(float(c_e - c_s), x_hi, color='#E0E0E0', alpha=0.45, zorder=0)
        ax.axvline(0, color='#424242', linewidth=0.8, linestyle='--', alpha=0.6)
        ax.axvline(c_e - c_s, color='#424242', linewidth=0.8, linestyle='--', alpha=0.6)

    def _curve(arr: np.ndarray, color: str, label: str, lw: float, ls: str = '-'):
        xs, ys, _, _ = _depth_curve_core_axis(arr, layout)
        if xs:
            ax.plot(xs, ys, color=color, linewidth=lw, linestyle=ls, alpha=alpha,
                    label=f'{label_prefix}{label}', zorder=zorder)

    if len(total):
        xs_t, ys_t, _, _ = _depth_curve_core_axis(total, layout)
        if xs_t:
            ax.fill_between(xs_t, ys_t, color='#BDBDBD', alpha=0.25, zorder=1,
                            label=f'{label_prefix}total (all support)')
    if len(fl):
        _curve(fl, '#1565C0', 'R_FL', linewidth * 0.85)
    if len(sp):
        _curve(sp, '#00838F', 'R_SP', linewidth * 0.85, ls='-')
    elif len(total) == 0 and len(fl):
        xs, ys, _, _ = _depth_curve_core_axis(fl, layout)
        return xs, ys, c_s, c_e - c_s
    xs, ys, _, L_core = _depth_curve_core_axis(ref, layout)
    return xs, ys, c_s, L_core


def _depth_curve_core_axis(
    depth: np.ndarray,
    layout: List,
    window: int = UNIFORMITY_WINDOW_SIZE,
    step: int = UNIFORMITY_STEP_SIZE,
) -> Tuple[List[float], List[float], int, int]:
    """Return (xs_core, ys, c_s, L_core) smoothed support depth on core axis."""
    n = len(depth)
    if n == 0:
        return [], [], 0, 0
    c_s, c_e = _core_segment(layout)
    L_core = max(c_e - c_s, 0)

    win_intervals = _make_windows(n, window, step)
    xs_bait = [(ws + we) // 2 for ws, we in win_intervals]
    ys = [float(np.mean(depth[ws:we])) if we > ws else 0.0 for ws, we in win_intervals]
    xs_core = [float(x - c_s) for x in xs_bait]
    return xs_core, ys, c_s, L_core


def _is_warn_path(path_info: Dict, bse: Optional[Dict]) -> bool:
    pc = path_info.get('path_class', '')
    if pc in _WARN_PATH_CLASS:
        return True
    stop = _schema.canonical(path_info, 'bse_stop_reason', '')
    if not stop and bse:
        stop = bse.get('stop_reason', '')
    if stop in _WARN_STOP:
        return True
    if bse and not bse.get('continuity_proved', False):
        if stop in _WARN_STOP or stop not in ('seams_bridged', 'short_core_spanned', ''):
            return pc != 'ROUTING_OK' or stop in _WARN_STOP
    return False


def _path_severity(path_info: Dict, bse: Optional[Dict]) -> Tuple[int, int]:
    """Sort key: higher = more severe (show first)."""
    pc = path_info.get('path_class', '')
    rank = {'JUNCTION_GAP': 3, 'MINORITY_REPEAT_PATH': 2, 'ROUTING_OK': 1}.get(pc, 0)
    n_br = 999
    if bse:
        n_br = min(int(bse.get('n_bridge_u') or 999), int(bse.get('n_bridge_d') or 999))
    else:
        try:
            n_br = min(int(path_info.get('n_bridge_u') or 999),
                       int(path_info.get('n_bridge_d') or 999))
        except (TypeError, ValueError):
            pass
    return (rank, -n_br)


def _seam_spans_core(bse: Dict, layout: List, bait_len: int) -> Tuple[Tuple[int, int], Tuple[int, int]]:
    """Map u/d W_seam spans to core-axis coordinates."""
    c_s, c_e = _core_segment(layout)
    L_core = c_e - c_s

    def _span(u_or_d: str) -> Tuple[int, int]:
        sk, ek = f'seam_{u_or_d}_start_bp', f'seam_{u_or_d}_end_bp'
        ws = int(bse.get(sk) or 0)
        we = int(bse.get(ek) or 0)
        if we <= ws:
            pos_key = f'seam_{u_or_d}_pos_bait'
            bridge_key = f'bridge_{u_or_d}_bp'
            seam_pos = int(bse.get(pos_key) or 0)
            bridge_bp = int(bse.get(bridge_key) or UNIFORMITY_WINDOW_SIZE)
            if seam_pos <= 0 and u_or_d == 'u':
                seam_pos = c_s
            if seam_pos <= 0 and u_or_d == 'd':
                seam_pos = c_e
            ws = max(0, seam_pos - bridge_bp)
            we = min(bait_len, seam_pos + bridge_bp)
        x0 = float(ws - c_s)
        x1 = float(we - c_s)
        return x0, x1

    return _span('u'), _span('d')


def _topology_mode(pns: Dict) -> str:
    interior = pns.get('interior', {})
    utype = interior.get('unit_type', '')
    n_paths = len(pns.get('incident_paths', []))
    if utype in _SELF_LOOP_TYPES:
        return 'self_loop'
    if n_paths == 0:
        return 'simple'
    if utype in ('dangling', 'dangling_link') or utype == 'link_bait':
        return 'dangling'
    return 'hub'


def _pass_envelope(
    curves: List[Tuple[List[float], List[float]]],
) -> Tuple[List[float], List[float], List[float]]:
    """Min/max PASS depth envelope on a common core-x grid.

    PASS paths may have different bait/window counts; align via interpolation
    instead of stacking into a rectangular numpy array.
    """
    valid = [(list(xs), list(ys)) for xs, ys in curves if xs and ys]
    if not valid:
        return [], [], []
    if len(valid) == 1:
        xs, ys = valid[0]
        return xs, list(ys), list(ys)

    xs_out: List[float] = []
    env_min: List[float] = []
    env_max: List[float] = []
    all_x = sorted({x for xs, _ in valid for x in xs})
    for x in all_x:
        vals: List[float] = []
        for xs, ys in valid:
            if len(xs) == 1:
                if xs[0] == x:
                    vals.append(float(ys[0]))
                continue
            x_lo, x_hi = min(xs), max(xs)
            if x_lo <= x <= x_hi:
                vals.append(float(np.interp(x, xs, ys)))
        if vals:
            xs_out.append(x)
            env_min.append(min(vals))
            env_max.append(max(vals))
    return xs_out, env_min, env_max


def _call_plot_unit_depth(unit: Dict, bse: Optional[Dict], output_svg: str,
                          ax=None, save: bool = True) -> bool:
    """Delegate to node_continuity.plot_unit_depth (old-style per-bait)."""
    from .node_continuity import plot_unit_depth
    depth = _support_depth_array(unit)
    if len(depth) == 0:
        return False
    ok, _ = plot_unit_depth(
        unit_id=unit.get('unit_id', ''),
        depth=depth,
        layout=unit.get('bait_layout', []),
        output_png=output_svg,
        classified_reads=unit.get('_classified_reads'),
        bait_len=len(unit.get('bait_seq', '') or depth),
        bait_mode=unit.get('bait_mode', 'node'),
        bait_too_long=unit.get('bait_too_long_for_spanning', False),
        bse_result=bse,
        save_figure=save,
        ax=ax,
    )
    return ok


def plot_node_composite_depth(
    node_id: str,
    pns: Dict,
    units_by_uid: Dict[str, Dict],
    bse_by_uid: Dict[str, Dict],
    output_svg: str,
    depth_threshold: int = 3,
) -> bool:
    """Render depth_node_{node_id}.svg — v1.5 per-bait composite."""
    if not HAS_MATPLOTLIB:
        logging.debug("  matplotlib unavailable; skip composite depth for %s", node_id)
        return False

    mode = _topology_mode(pns)
    interior = pns.get('interior', {})
    node_uid = interior.get('unit_id', '')
    node_unit = units_by_uid.get(node_uid)

    if mode == 'self_loop':
        if not node_unit:
            return _write_placeholder(output_svg, node_id, 'no node bait')
        return _plot_self_loop_per_bait(
            node_id, pns, node_unit, units_by_uid, bse_by_uid, output_svg)

    if mode in ('simple', 'dangling') or not pns.get('incident_paths'):
        if not node_unit:
            return _write_placeholder(output_svg, node_id, 'no node bait')
        depth = _support_depth_array(node_unit)
        if len(depth) == 0:
            return _write_placeholder(output_svg, node_id, 'no depth data')
        bse = bse_by_uid.get(node_uid)
        return _plot_simple_per_bait(node_id, node_unit, bse, output_svg)

    return _plot_hub_per_bait(
        node_id, pns, node_unit, units_by_uid, bse_by_uid, output_svg, depth_threshold)


def _plot_simple_per_bait(node_id: str, node_unit: Dict,
                          bse: Optional[Dict], output_svg: str) -> bool:
    """Single-grid per-bait depth plot for simple/dangling/isolated."""
    ok = _call_plot_unit_depth(node_unit, bse, output_svg, ax=None, save=True)
    if not ok:
        return _write_placeholder(output_svg, node_id, 'plot_unit_depth failed')
    return True


def _find_self_loop_junction_unit(
    node_id: str,
    pns: Dict,
    units_by_uid: Dict[str, Dict],
) -> Tuple[Optional[str], Optional[Dict]]:
    """Locate the loop_junction bait unit for a self-loop node (fix6.9-post P3)."""
    candidates = [f'{node_id}_self_loop_junction']
    for p in pns.get('incident_paths', []):
        uid = p.get('unit_id', '')
        if uid and uid not in candidates:
            candidates.append(uid)
    for uid in candidates:
        u = units_by_uid.get(uid)
        if not u:
            continue
        if (u.get('bait_mode') == 'loop_junction'
                or u.get('unit_type') == 'self_loop_junction'):
            return uid, u
    return None, None


def _plot_self_loop_per_bait(
    node_id: str,
    pns: Dict,
    node_unit: Dict,
    units_by_uid: Dict[str, Dict],
    bse_by_uid: Dict[str, Dict],
    output_svg: str,
) -> bool:
    """fix6.9-post P3: self-loop nodes get node bait + loop-junction bait panels."""
    node_uid = node_unit.get('unit_id', '')
    node_bse = bse_by_uid.get(node_uid)
    loop_uid, loop_unit = _find_self_loop_junction_unit(
        node_id, pns, units_by_uid)

    if not loop_unit:
        return _plot_simple_per_bait(node_id, node_unit, node_bse, output_svg)

    loop_bse = bse_by_uid.get(loop_uid or '')
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), dpi=100)
    node_ok = _call_plot_unit_depth(
        node_unit, node_bse, output_svg, ax=axes[0], save=False)
    loop_ok = _call_plot_unit_depth(
        loop_unit, loop_bse, output_svg, ax=axes[1], save=False)
    if not node_ok and not loop_ok:
        plt.close(fig)
        return _write_placeholder(output_svg, node_id, 'plot_unit_depth failed')
    nlen = node_unit.get('bait_total_length') or len(
        node_unit.get('bait_seq', '') or _support_depth_array(node_unit))
    axes[0].set_title(
        f'{node_uid}\n[node bait — core D1/D2/Het; L={nlen} bp]', fontsize=8)
    axes[1].set_title(
        f'{loop_uid}\n[loop junction bait — BSE seam bridging]', fontsize=8)
    fig.tight_layout()
    fig.savefig(output_svg, format='svg', bbox_inches='tight')
    plt.close(fig)
    return True


def _hub_grid_plan(n_paths: int, top_k: int = 3):
    """Return (n_rows, n_cols, n_show, has_fold) for unique-path elastic layout."""
    if n_paths <= 1:
        return 1, 1, n_paths, False
    if n_paths == 2:
        return 2, 1, 2, False
    if n_paths == 3:
        return 3, 1, 3, False
    if n_paths == 4:
        return 2, 2, 4, False
    return 2, 2, top_k, True


def _plot_hub_per_bait(
    node_id: str,
    pns: Dict,
    node_unit: Optional[Dict],
    units_by_uid: Dict[str, Dict],
    bse_by_uid: Dict[str, Dict],
    output_svg: str,
    depth_threshold: int,
) -> bool:
    """v1.5.1 Hub: unique-path elastic grid (no U/D row duplication).

    Paths sorted by severity (WARN first), laid out via _hub_grid_plan.
    Excess PASS paths folded into a single summary cell.
    """
    incident = pns.get('incident_paths', [])
    if not node_unit:
        return _write_placeholder(output_svg, node_id, 'missing node bait unit')

    _TOP_N = 3

    incident_sorted = sorted(
        incident,
        key=lambda p: _path_severity(p, bse_by_uid.get(p.get('unit_id', ''))),
        reverse=True,
    )

    n_rows, n_cols, n_show, has_fold = _hub_grid_plan(len(incident_sorted), _TOP_N)

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(6 * n_cols, 3.5 * n_rows),
                             dpi=100, squeeze=False)

    total_cells = n_rows * n_cols
    for cell_idx in range(total_cells):
        row_idx = cell_idx // n_cols
        col_idx = cell_idx % n_cols
        ax = axes[row_idx][col_idx]

        if cell_idx < n_show:
            p = incident_sorted[cell_idx]
            uid = p.get('unit_id', '')
            bse_r = bse_by_uid.get(uid)
            u = units_by_uid.get(uid)
            if u:
                _call_plot_unit_depth(u, bse_r, output_svg, ax=ax, save=False)
                pc = p.get('path_class', '')
                ax.set_title(f'{uid}\n[{pc}]', fontsize=7)
            else:
                ax.text(0.5, 0.5, f'{uid}\n(no unit data)', ha='center', va='center',
                        fontsize=8, color='#9E9E9E')
                ax.set_xticks([])
                ax.set_yticks([])
        elif has_fold and cell_idx == n_show:
            n_folded = len(incident_sorted) - n_show
            ax.text(0.5, 0.5, f'+{n_folded} PASS\npaths',
                    ha='center', va='center', fontsize=10, color='#2E7D32')
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_frame_on(False)
        else:
            ax.axis('off')

    fig.suptitle(f'depth_node_{node_id}  [Hub | paths={len(incident)}]', fontsize=11)
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    os.makedirs(os.path.dirname(output_svg) or '.', exist_ok=True)
    plt.savefig(output_svg, format='svg', dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    return True


def _fine_depth_curve(depth: np.ndarray, layout: List,
                      window: int = 200, step: int = 100,
                      ) -> Tuple[List[float], List[float], List[float], List[float], int, int]:
    """Compute fine-window mean + min/max envelope on core axis."""
    n = len(depth)
    if n == 0:
        return [], [], [], [], 0, 0
    c_s, c_e = _core_segment(layout)
    L_core = max(c_e - c_s, 0)
    wins = _make_windows(n, window, step)
    xs, ys_mean, ys_min, ys_max = [], [], [], []
    for ws, we in wins:
        seg = depth[ws:we]
        if len(seg) == 0:
            continue
        xs.append(float((ws + we) // 2 - c_s))
        ys_mean.append(float(np.mean(seg)))
        ys_min.append(float(np.min(seg)))
        ys_max.append(float(np.max(seg)))
    return xs, ys_mean, ys_min, ys_max, c_s, L_core


def _plot_simple(node_id: str, unit: Dict, depth: np.ndarray,
                 output_svg: str, title_suffix: str = '',
                 pns: Optional[Dict] = None,
                 depth_threshold: int = 3) -> bool:
    layout = unit.get('bait_layout', [])
    interior = (pns or {}).get('interior', {})

    bait_len = len(depth)
    win = max(100, min(200, bait_len // 10)) if bait_len > 400 else max(50, bait_len // 5)
    stp = max(50, win // 2)
    xs, ys_mean, ys_min, ys_max, c_s, L_core = _fine_depth_curve(
        depth, layout, window=win, step=stp)
    if not xs:
        return _write_placeholder(output_svg, node_id, 'empty depth curve')

    fig, ax = plt.subplots(figsize=(12, 3.8), dpi=100)

    # Layered depth curves (Total/R_FL/R_SP)
    fl, sp, total = _layered_depths(unit)
    c_s2, c_e2 = _core_segment(layout)
    up_ext, down_ext = _anchor_extents(layout)
    x_lo = -float(up_ext)
    x_hi = float(L_core + down_ext)
    ax.set_xlim(x_lo, x_hi)
    if up_ext > 0:
        ax.axvspan(x_lo, 0, color='#E0E0E0', alpha=0.45, zorder=0)
    if down_ext > 0:
        ax.axvspan(float(L_core), x_hi, color='#E0E0E0', alpha=0.45, zorder=0)

    # min/max envelope
    ax.fill_between(xs, ys_min, ys_max, color='#BDBDBD', alpha=0.25, zorder=1,
                    label='min/max envelope')

    # Fine-window layered curves
    def _fine_layer(arr, color, label, lw=1.8, ls='-'):
        if len(arr) == 0:
            return
        lxs, lm, _, _, _, _ = _fine_depth_curve(arr, layout, window=win, step=stp)
        if lxs:
            ax.plot(lxs, lm, color=color, linewidth=lw, linestyle=ls, alpha=0.9,
                    label=label, zorder=5)

    if len(total):
        ax.plot(xs, ys_mean, color='#757575', linewidth=2.0, alpha=0.7,
                label='Total', zorder=4)
    if len(fl):
        _fine_layer(fl, '#1565C0', 'R_FL')
    if len(sp):
        _fine_layer(sp, '#00838F', 'R_SP')

    # support_threshold dashed line
    s_thr = interior.get('support_threshold', 0)
    if s_thr and float(s_thr) > 0:
        ax.axhline(float(s_thr), color='#D32F2F', linewidth=1.0, linestyle='--',
                   alpha=0.7, zorder=6, label=f'threshold={s_thr}')

    # Core / taper shading approximation from bait_layout
    bl = unit.get('bait_layout', [])
    for seg_name, seg_s, seg_e in bl:
        sx = float(int(seg_s) - c_s2)
        ex = float(int(seg_e) - c_s2)
        if seg_name in ('node', 'core'):
            ax.axvspan(sx, ex, color='#E8F5E9', alpha=0.15, zorder=0)
        elif 'taper' in seg_name.lower() or 'boundary' in seg_name.lower():
            ax.axvspan(sx, ex, color='#FFF3E0', alpha=0.2, zorder=0)

    ax.axvline(0, color='#424242', linewidth=0.8, linestyle='--', alpha=0.6)
    if L_core > 0:
        ax.axvline(L_core, color='#424242', linewidth=0.8, linestyle='--', alpha=0.6)

    # zero/low core tick marks
    zwc = interior.get('zero_window_count_core', '')
    lwc = interior.get('low_window_count_core', '')
    tick_parts = []
    if zwc not in ('', None):
        tick_parts.append(f'zero_core={zwc}')
    if lwc not in ('', None):
        tick_parts.append(f'low_core={lwc}')
    if tick_parts:
        ax.text(0.01, 0.96, '  '.join(tick_parts), transform=ax.transAxes,
                fontsize=7, color='#C62828', va='top', zorder=10,
                bbox=dict(boxstyle='round,pad=0.2', facecolor='#FFEBEE', alpha=0.7))

    # Verdict badge (upper-left)
    badge_parts = []
    mean_d = interior.get('node_mean_depth', '')
    sd_d = interior.get('node_depth_sd', '')
    if mean_d not in ('', None):
        try:
            badge_parts.append(f'{float(mean_d):.1f}\u00b1{float(sd_d or 0):.1f}')
        except (TypeError, ValueError):
            pass
    d1 = interior.get('verdict_support', '')
    if d1:
        badge_parts.append(f'D1:{d1}')
    vc = interior.get('verdict_continuity', '')
    if vc:
        badge_parts.append(f'D2:{vc}')
    het = interior.get('het_verdict', '')
    if het:
        badge_parts.append(f'Het:{het}')
    grade = interior.get('continuity_grade', '')
    if grade:
        badge_parts.append(f'Grade:{grade}')
    if badge_parts:
        ax.text(0.99, 0.96, ' | '.join(badge_parts), transform=ax.transAxes,
                fontsize=6.5, ha='right', va='top', zorder=10,
                bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='#9E9E9E',
                          alpha=0.85))

    ax.set_ylim(bottom=0)
    title = f'depth_node_{node_id}'
    if title_suffix:
        title += f'  [{title_suffix}]'
    ax.set_title(title, fontsize=10)
    ax.set_xlabel('core axis (bp): anchors = grey bands')
    ax.set_ylabel('support depth')
    ax.legend(loc='upper right', fontsize=7, framealpha=0.85)
    ax.grid(True, linestyle=':', alpha=0.4)
    plt.tight_layout()
    os.makedirs(os.path.dirname(output_svg) or '.', exist_ok=True)
    plt.savefig(output_svg, format='svg', dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    return True


def _plot_hub_composite(
    node_id: str,
    pns: Dict,
    node_unit: Optional[Dict],
    units_by_uid: Dict[str, Dict],
    bse_by_uid: Dict[str, Dict],
    output_svg: str,
    depth_threshold: int,
) -> bool:
    """v1.4 Hub dual-panel: upper = interior depth, lower = BSE bridge track."""
    incident = pns.get('incident_paths', [])
    interior = pns.get('interior', {})
    if not node_unit:
        return _write_placeholder(output_svg, node_id, 'missing node bait unit')

    node_layout = node_unit.get('bait_layout', [])
    c_s, c_e = _core_segment(node_layout)
    L_core = c_e - c_s

    # Sort paths by severity
    path_bse = []
    for p in incident:
        uid = p.get('unit_id', '')
        bse = bse_by_uid.get(uid)
        path_bse.append((p, bse))
    path_bse.sort(key=lambda t: _path_severity(t[0], t[1]), reverse=True)

    n_paths = len(path_bse)
    track_height = max(2.0, min(0.6 * n_paths + 0.8, 5.0))
    fig_height = 4.0 + track_height
    fig = plt.figure(figsize=(13, fig_height), dpi=100, constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[4, track_height], hspace=0.08)
    ax_top = fig.add_subplot(gs[0])
    ax_bot = fig.add_subplot(gs[1], sharex=ax_top)

    # ---- Upper panel: interior depth (W8 style) ----
    depth_arr = _support_depth_array(node_unit)
    bait_len = len(depth_arr) if len(depth_arr) else 0
    win = max(100, min(200, bait_len // 10)) if bait_len > 400 else max(50, max(bait_len // 5, 1))
    stp = max(50, win // 2)
    xs, ys_mean, ys_min, ys_max, _, _ = _fine_depth_curve(
        depth_arr, node_layout, window=win, step=stp)

    up_ext, down_ext = _anchor_extents(node_layout)
    x_lo = -float(up_ext)
    x_hi = float(L_core + down_ext) if L_core > 0 else float(max(bait_len, 100))

    if xs:
        ax_top.fill_between(xs, ys_min, ys_max, color='#BDBDBD', alpha=0.25, zorder=1,
                            label='min/max envelope')
    fl, sp, total = _layered_depths(node_unit)
    if len(total) and xs:
        ax_top.plot(xs, ys_mean, color='#757575', linewidth=2.0, alpha=0.7,
                    label='Total', zorder=4)
    if len(fl):
        lxs, lm, _, _, _, _ = _fine_depth_curve(fl, node_layout, window=win, step=stp)
        if lxs:
            ax_top.plot(lxs, lm, color='#1565C0', linewidth=1.8, alpha=0.9,
                        label='R_FL', zorder=5)
    if len(sp):
        lxs, lm, _, _, _, _ = _fine_depth_curve(sp, node_layout, window=win, step=stp)
        if lxs:
            ax_top.plot(lxs, lm, color='#00838F', linewidth=1.8, alpha=0.9,
                        label='R_SP', zorder=5)

    s_thr = interior.get('support_threshold', 0)
    if s_thr and float(s_thr) > 0:
        ax_top.axhline(float(s_thr), color='#D32F2F', linewidth=1.0, linestyle='--',
                       alpha=0.7, zorder=6, label=f'threshold={s_thr}')

    if up_ext > 0:
        ax_top.axvspan(x_lo, 0, color='#E0E0E0', alpha=0.35, zorder=0)
    if down_ext > 0:
        ax_top.axvspan(float(L_core), x_hi, color='#E0E0E0', alpha=0.35, zorder=0)
    ax_top.axvline(0, color='#424242', linewidth=0.8, linestyle='--', alpha=0.6)
    if L_core > 0:
        ax_top.axvline(L_core, color='#424242', linewidth=0.8, linestyle='--', alpha=0.6)
    ax_top.set_xlim(x_lo, x_hi)
    ax_top.set_ylim(bottom=0)

    # Verdict badge
    badge_parts = []
    mean_d = interior.get('node_mean_depth', '')
    sd_d = interior.get('node_depth_sd', '')
    if mean_d not in ('', None):
        try:
            badge_parts.append(f'{float(mean_d):.1f}\u00b1{float(sd_d or 0):.1f}')
        except (TypeError, ValueError):
            pass
    d1 = interior.get('verdict_support', '')
    if d1:
        badge_parts.append(f'D1:{d1}')
    grade = interior.get('continuity_grade', '')
    if grade:
        badge_parts.append(f'Grade:{grade}')
    if badge_parts:
        ax_top.text(0.99, 0.96, ' | '.join(badge_parts), transform=ax_top.transAxes,
                    fontsize=6.5, ha='right', va='top', zorder=10,
                    bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
                              edgecolor='#9E9E9E', alpha=0.85))

    hub_tag = f'Hub | paths={n_paths}'
    ax_top.set_title(f'depth_node_{node_id}  [{hub_tag}]', fontsize=10)
    ax_top.set_ylabel('support depth')
    ax_top.legend(loc='upper right', fontsize=6, framealpha=0.85)
    ax_top.grid(True, linestyle=':', alpha=0.35)
    plt.setp(ax_top.get_xticklabels(), visible=False)

    # ---- Lower panel: BSE bridge track ----
    if n_paths == 0:
        ax_bot.text(0.5, 0.5, 'no incident paths', ha='center', va='center',
                    fontsize=9, color='#9E9E9E')
        ax_bot.set_yticks([])
    else:
        y_labels = []
        for i, (p, bse) in enumerate(path_bse):
            uid = p.get('unit_id', '')
            pc = p.get('path_class', 'ROUTING_OK') or 'ROUTING_OK'
            pc_color = _PATH_CLASS_COLOR.get(pc, '#9ca3af')
            u_unit = units_by_uid.get(uid)
            bait_l = len(u_unit.get('bait_seq', '')) if u_unit else 0
            y_center = n_paths - 1 - i

            if bse:
                (su0, su1), (sd0, sd1) = _seam_spans_core(
                    bse, u_unit.get('bait_layout', []) if u_unit else node_layout, bait_l)
                n_bu = int(_schema.canonical(p, 'n_bridge_u', bse.get('n_bridge_u', 0)) or 0)
                n_bd = int(_schema.canonical(p, 'n_bridge_d', bse.get('n_bridge_d', 0)) or 0)
                u_ok = bool(bse.get('seam_u_proved'))
                d_ok = bool(bse.get('seam_d_proved'))
                bar_max = max(depth_threshold, 1)
                h_u = min(n_bu / bar_max, 2.0) * 0.35
                h_d = min(n_bd / bar_max, 2.0) * 0.35

                # U-seam bar
                if su1 > su0:
                    fill_c = '#2E7D32' if u_ok else '#C62828'
                    ax_bot.barh(y_center + 0.15, su1 - su0, left=su0, height=h_u,
                                color=fill_c, edgecolor=pc_color, linewidth=1.2,
                                alpha=0.85, zorder=5)
                    u_node = p.get('u_node', '')
                    u_orient = p.get('u_orient', '')
                    if u_node:
                        ax_bot.text(su0 - 2, y_center + 0.15,
                                    f'{u_node}{u_orient}',
                                    fontsize=5.5, ha='right', va='center',
                                    color='#424242', zorder=6)

                # D-seam bar
                if sd1 > sd0:
                    fill_c = '#2E7D32' if d_ok else '#C62828'
                    ax_bot.barh(y_center - 0.15, sd1 - sd0, left=sd0, height=h_d,
                                color=fill_c, edgecolor=pc_color, linewidth=1.2,
                                alpha=0.85, zorder=5)
                    d_node = p.get('d_node', '')
                    d_orient = p.get('d_orient', '')
                    if d_node:
                        ax_bot.text(sd1 + 2, y_center - 0.15,
                                    f'{d_node}{d_orient}',
                                    fontsize=5.5, ha='left', va='center',
                                    color='#424242', zorder=6)

            y_labels.append(uid)

        # Threshold reference line
        if depth_threshold > 0:
            ax_bot.axvline(0, color='#424242', linewidth=0.6, linestyle='--', alpha=0.4)
            if L_core > 0:
                ax_bot.axvline(L_core, color='#424242', linewidth=0.6, linestyle='--', alpha=0.4)

        ax_bot.set_yticks(list(range(n_paths)))
        ax_bot.set_yticklabels(list(reversed(y_labels)), fontsize=6)
        ax_bot.set_ylim(-0.6, n_paths - 0.4)

        # Color legend for bridge track
        from matplotlib.patches import Patch
        legend_elems = [
            Patch(facecolor='#2E7D32', edgecolor='none', label='seam proved'),
            Patch(facecolor='#C62828', edgecolor='none', label='seam not proved'),
        ]
        for pc_name, pc_c in [('JUNCTION_GAP', '#EF6C00'),
                               ('MINORITY_REPEAT', '#7c3aed'),
                               ('ROUTING_OK', '#9ca3af')]:
            legend_elems.append(
                Patch(facecolor='none', edgecolor=pc_c, linewidth=1.5, label=pc_name))
        ax_bot.legend(handles=legend_elems, loc='lower right', fontsize=5.5,
                      framealpha=0.85, ncol=2)

    ax_bot.set_xlabel('core axis (bp)')
    ax_bot.set_ylabel('BSE bridge track', fontsize=8)
    ax_bot.grid(True, axis='x', linestyle=':', alpha=0.3)

    os.makedirs(os.path.dirname(output_svg) or '.', exist_ok=True)
    plt.savefig(output_svg, format='svg', dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    return True


def _write_placeholder(output_svg: str, node_id: str, reason: str) -> bool:
    if not HAS_MATPLOTLIB:
        return False
    fig, ax = plt.subplots(figsize=(8, 1.5), dpi=100)
    ax.axis('off')
    ax.text(0.5, 0.5, f'depth figure unavailable for {node_id}\n({reason})',
            ha='center', va='center', fontsize=10, color='#616161')
    os.makedirs(os.path.dirname(output_svg) or '.', exist_ok=True)
    plt.savefig(output_svg, format='svg', bbox_inches='tight', facecolor='white')
    plt.close(fig)
    return True


def plot_all_composite_depths(
    per_node_synthesis: Dict[str, Dict],
    units_by_uid: Dict[str, Dict],
    bse_by_uid: Dict[str, Dict],
    plots_dir: str,
    depth_threshold: int = 3,
    cleanup_legacy: bool = True,
) -> None:
    """Generate depth_node_{id}.svg for every node; optionally remove legacy per-unit SVGs."""
    os.makedirs(plots_dir, exist_ok=True)
    n_ok = 0
    for nid, pns in per_node_synthesis.items():
        out = os.path.join(plots_dir, f'depth_node_{nid}.svg')
        try:
            if plot_node_composite_depth(nid, pns, units_by_uid, bse_by_uid, out, depth_threshold):
                n_ok += 1
        except Exception as exc:
            logging.warning("  Composite depth plot failed for %s: %s", nid, exc)
            _write_placeholder(out, nid, str(exc))
        pns.setdefault('figure_refs', {})['depth'] = out

    if cleanup_legacy:
        _cleanup_legacy_plots(plots_dir, per_node_synthesis)

    logging.info(f"  Composite depth plots: {n_ok}/{len(per_node_synthesis)} nodes in {plots_dir}")


def _cleanup_legacy_plots(plots_dir: str, per_node_synthesis: Dict[str, Dict]) -> None:
    """Remove per-unit and hub_bse_arms SVGs (B-Q2)."""
    keep = {f'depth_node_{nid}.svg' for nid in per_node_synthesis}
    for fname in os.listdir(plots_dir):
        if not fname.endswith('.svg'):
            continue
        if fname in keep:
            continue
        if fname.startswith('hub_') and fname.endswith('_bse_arms.svg'):
            try:
                os.remove(os.path.join(plots_dir, fname))
            except OSError:
                pass
            continue
        if fname.startswith('depth_node_'):
            continue
        try:
            os.remove(os.path.join(plots_dir, fname))
        except OSError:
            pass
