#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Graph Assessment Module for MitoCart — one-click L1–L5 orchestrator

``assess graph`` is the single user entry point for assembly-graph quality
assessment. Node types remain isolated, dangling, simple, self_loop,
self_loop_simple, and hub.

Layer architecture:
    L1 : topology, component facts, unique-fraction table, whole-graph GC%
    L2 : gene completeness and plastid evidence
    L3 : node-path assessment (requires --reads)
    L4 : configuration diversity (requires --reads); N/A when no repeat units
    L5 : native three-axis node disposition (Identity / Topology / Sequence /
         Structure / Origin)
    L6 : summary panel in the HTML report (no separate L6 product files)

Default user outputs live under graph_assess/ as recorded in
output_manifest.json. BLAST dumps, window details, depth plots, read IDs
and applicable L4 phase trees stay in native L1–L5 directories.
``--keep-audit`` is accepted for CLI compatibility and does not create
graph_assess/audit/.
"""

import os
import re
import csv
import json
import random
import shutil
import logging
import subprocess
import tempfile
import time
from collections import defaultdict
from datetime import datetime
from typing import Dict, List, Optional, Tuple

from ..common import (
    validate_file_exists,
    get_graph_stats,
    get_script_dir,
    parse_gfa,
    find_best_match_plastid_protein,
    canonical_junction_key,
)
from .assess_gene import (
    IDENTITY_THRESHOLD as PT_IDENTITY_THRESHOLD,
    COVERAGE_THRESHOLD as PT_COVERAGE_THRESHOLD,
    extract_gene_name,
    calculate_aggregated_coverage,
)

from . import assess_segment
from . import graph_model as gm_module
from . import l1_components
from . import l5_threelayer
from . import node_continuity
from . import node_diagnostics
from . import scoring
from . import report_template
from .. import __version__


# ==============================================================================
# Layer 1 — Topology metrics (port-based) and depth/GC features
# ==============================================================================

def compute_graph_topology_metrics(gfa_file: str) -> dict:
    """
    Parse a GFA file and compute 9 topology metrics using the port model.

    Every segment has a left (5') and a right (3') port; hanging ports flag
    a potentially open end. A graph is "closed" when no hanging ports and no
    isolated nodes exist.

    Args:
        gfa_file: Path to GFA.

    Returns:
        dict with keys: contig_count, link_count, raw_link_record_count,
        total_length, N50_contig, connected_components, is_closed,
        hanging_nodes, isolated_nodes, self_loop_count, plus the internal
        key '_hanging_details'.

        ``link_count`` is the number of physical connections after
        reverse-complement canonicalization (the same key as L4 ``|G|``).
        ``raw_link_record_count`` is the GFA L-line count. Ports, components,
        closure, and ``self_loop_count`` still walk every directional record.
    """
    segments: Dict[str, int] = {}
    links: List[Tuple[str, str, str, str]] = []

    with open(gfa_file, 'r') as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            fields = line.split('\t')
            if fields[0] == 'S' and len(fields) >= 2:
                seg_id = fields[1]
                seq = fields[2] if len(fields) >= 3 else '*'
                seg_len = len(seq) if seq != '*' else 0
                for fld in fields[3:]:
                    if fld.startswith('LN:i:'):
                        try:
                            seg_len = int(fld.split(':')[2])
                        except ValueError:
                            pass
                        break
                segments[seg_id] = seg_len
            elif fields[0] == 'L' and len(fields) >= 5:
                links.append((fields[1], fields[2], fields[3], fields[4]))

    segment_count = len(segments)
    raw_link_record_count = len(links)
    link_count = len({
        canonical_junction_key(fn, fo, tn, to)
        for fn, fo, tn, to in links
    })
    total_length = sum(segments.values())

    lengths_sorted = sorted(segments.values(), reverse=True)
    n50 = 0
    if total_length > 0:
        cumsum = 0
        half = total_length / 2
        for length in lengths_sorted:
            cumsum += length
            if cumsum >= half:
                n50 = length
                break

    left_port: Dict[str, int] = defaultdict(int)
    right_port: Dict[str, int] = defaultdict(int)
    adjacency: Dict[str, set] = defaultdict(set)
    self_loop_count = 0

    for from_seg, from_orient, to_seg, to_orient in links:
        if from_seg == to_seg:
            self_loop_count += 1
        adjacency[from_seg].add(to_seg)
        adjacency[to_seg].add(from_seg)

        if from_orient == '+':
            right_port[from_seg] += 1
        else:
            left_port[from_seg] += 1
        if to_orient == '+':
            left_port[to_seg] += 1
        else:
            right_port[to_seg] += 1

    visited = set()
    components = 0
    for seg_id in segments:
        if seg_id not in visited:
            components += 1
            queue = [seg_id]
            visited.add(seg_id)
            while queue:
                node = queue.pop(0)
                for neighbor in adjacency.get(node, set()):
                    if neighbor not in visited and neighbor in segments:
                        visited.add(neighbor)
                        queue.append(neighbor)

    # L-A4 / D4: do not identify a largest-bp "main" CC or flag the rest as
    # OFF-MAIN. Connected-component count stays; per-node component facts live
    # in L1/L1_node_components.tsv after L2. Do not restore MAIN via
    # component_id==0 or largest-bp. Isolated/dangling remain node-type facts.
    # Native L5 OFF_MAIN disposition codes are unchanged until L-D/L-A5.

    isolated_nodes = 0
    hanging_ports_count = 0
    hanging_details: List[Tuple[str, str]] = []
    for seg_id in sorted(segments):
        lp = left_port.get(seg_id, 0)
        rp = right_port.get(seg_id, 0)
        if lp + rp == 0:
            isolated_nodes += 1
        elif lp == 0 or rp == 0:
            hanging_ports_count += 1
            side = "5' open" if lp == 0 else "3' open"
            hanging_details.append((seg_id, side))

    is_closed = (hanging_ports_count == 0 and isolated_nodes == 0)

    return {
        'contig_count': segment_count,
        'link_count': link_count,
        'raw_link_record_count': raw_link_record_count,
        'total_length': total_length,
        'N50_contig': n50,
        'connected_components': components,
        'is_closed': is_closed,
        'hanging_nodes': hanging_ports_count,
        'isolated_nodes': isolated_nodes,
        'self_loop_count': self_loop_count,
        '_hanging_details': hanging_details,
    }


def compute_depth_and_gc(gfa_file: str, gfa_sequences: Dict[str, str]) -> dict:
    """
    Parse S-line depth tags and compute length-weighted mean depth + SD + GC%.

    Supports multiple GFA tag formats in priority order:
      1. dp:f: / DP:f: (float depth, standard GFA)
      2. dp:i: / DP:i: (integer depth, mitosnake / TIPP / himt)
      3. RC:i: + LN:i: fallback (PMAT: depth approx = RC / LN)

    Returns:
        dict with keys 'mean_depth', 'std_depth', 'gc_content', 'gc_std',
        and 'depth_tag_source' (str: 'dp:f', 'dp:i', 'RC/LN', or 'none').
    """
    depths: Dict[str, Optional[float]] = {}
    depth_tag_source = 'none'
    with open(gfa_file, 'r') as fh:
        for line in fh:
            if not line.startswith('S\t'):
                continue
            fields = line.rstrip('\n').split('\t')
            seg_id = fields[1]
            dp: Optional[float] = None
            rc_val: Optional[int] = None
            ln_val: Optional[int] = None
            for fld in fields[2:]:
                if fld.startswith('DP:f:') or fld.startswith('dp:f:'):
                    try:
                        dp = float(fld.split(':')[2])
                        depth_tag_source = 'dp:f'
                    except ValueError:
                        pass
                elif fld.startswith('DP:i:') or fld.startswith('dp:i:'):
                    try:
                        dp = float(fld.split(':')[2])
                        if depth_tag_source == 'none':
                            depth_tag_source = 'dp:i'
                    except ValueError:
                        pass
                elif fld.startswith('RC:i:'):
                    try:
                        rc_val = int(fld.split(':')[2])
                    except ValueError:
                        pass
                elif fld.startswith('LN:i:'):
                    try:
                        ln_val = int(fld.split(':')[2])
                    except ValueError:
                        pass
            if dp is None and rc_val is not None and ln_val is not None and ln_val > 0:
                dp = rc_val / ln_val
                if depth_tag_source == 'none':
                    depth_tag_source = 'RC/LN'
            depths[seg_id] = dp

    total_len = 0
    weighted_sum = 0.0
    any_dp = False
    dp_values: List[float] = []
    for seg_id, seq in gfa_sequences.items():
        seg_len = len(seq)
        total_len += seg_len
        dp = depths.get(seg_id)
        if dp is not None:
            any_dp = True
            weighted_sum += dp * seg_len
            dp_values.append(dp)
    mean_depth = (weighted_sum / total_len) if (any_dp and total_len > 0) else 0.0

    # Standard deviation across per-segment depths
    import math as _math
    if len(dp_values) > 1:
        variance = sum((d - mean_depth) ** 2 for d in dp_values) / len(dp_values)
        std_depth = _math.sqrt(variance)
    elif len(dp_values) == 1:
        std_depth = 0.0
    else:
        std_depth = 0.0

    if total_len > 0:
        gc_bases = 0
        n_known = 0
        per_contig_gc: List[float] = []
        for seq in gfa_sequences.values():
            contig_gc = 0
            contig_known = 0
            for b in seq:
                if b in 'GgCc':
                    gc_bases += 1
                    n_known += 1
                    contig_gc += 1
                    contig_known += 1
                elif b in 'AaTtUu':
                    n_known += 1
                    contig_known += 1
            if contig_known > 0:
                per_contig_gc.append(contig_gc * 100.0 / contig_known)
        gc_content = (gc_bases * 100.0 / n_known) if n_known > 0 else None
        if len(per_contig_gc) > 1:
            gc_mean_pc = sum(per_contig_gc) / len(per_contig_gc)
            gc_std = _math.sqrt(sum((v - gc_mean_pc) ** 2 for v in per_contig_gc) / len(per_contig_gc))
        elif len(per_contig_gc) == 1:
            gc_std = 0.0
        else:
            gc_std = 0.0
    else:
        gc_content = None
        gc_std = 0.0

    return {
        'mean_depth': mean_depth,
        'std_depth': std_depth,
        'gc_content': gc_content,
        'gc_std': gc_std,
        'depth_tag_source': depth_tag_source,
    }


METRICS_HEADER = [
    'sample', 'contig_count', 'link_count', 'total_length', 'N50_contig',
    'connected_components', 'is_closed', 'hanging_nodes', 'isolated_nodes',
    'self_loop_count', 'raw_link_record_count',
    'node_isolated', 'node_dangling', 'node_simple',
    'node_self_loop', 'node_self_loop_simple', 'node_hub',
    'mean_depth', 'gc_content', 'gc_ref_range', 'gc_ref_family', 'gc_ref_n'
]


def write_metrics_tsv(metrics: dict, depth_gc: dict, output_path: str,
                      sample_name: Optional[str] = None,
                      gc_ref_stats: Optional[dict] = None) -> None:
    """Write topology + depth/GC metrics to TSV."""
    with open(output_path, 'w') as fh:
        fh.write('\t'.join(METRICS_HEADER) + '\n')
        gc = depth_gc.get('gc_content')
        if gc_ref_stats and 'mean_gc' in gc_ref_stats:
            _rm = gc_ref_stats['mean_gc']
            _rs = gc_ref_stats.get('std_gc', 0.0)
            gc_ref_range = f"{_rm - 2*_rs:.2f}~{_rm + 2*_rs:.2f}"
            gc_ref_family = gc_ref_stats.get('scope', '')
            gc_ref_n = gc_ref_stats.get('n', 0)
        else:
            gc_ref_range = 'NA'
            gc_ref_family = 'NA'
            gc_ref_n = 'NA'
        row = [
            sample_name or '',
            metrics['contig_count'],
            metrics['link_count'],
            metrics['total_length'],
            metrics['N50_contig'],
            metrics['connected_components'],
            metrics['is_closed'],
            metrics['hanging_nodes'],
            metrics['isolated_nodes'],
            metrics['self_loop_count'],
            metrics.get('raw_link_record_count', metrics.get('link_count', 0)),
            metrics.get('node_type_isolated', 0),
            metrics.get('node_type_dangling', 0),
            metrics.get('node_type_simple', 0),
            metrics.get('node_type_self_loop', 0),
            metrics.get('node_type_self_loop_simple', 0),
            metrics.get('node_type_hub', 0),
            f"{depth_gc.get('mean_depth', 0.0):.2f}",
            f"{gc:.2f}" if gc is not None else 'NA',
            gc_ref_range,
            gc_ref_family,
            gc_ref_n,
        ]
        fh.write('\t'.join(str(v) for v in row) + '\n')


# ==============================================================================
# Reference lookup (Layer 3 helper)
# ==============================================================================

# ==============================================================================
# Layer 3 helper — parse gene_completeness.tsv into a summary dict
# ==============================================================================

def _parse_gene_tsv(tsv_path: str) -> dict:
    """
    Convert gene_completeness.tsv into a lightweight summary dict that
    scoring.grade_gene() and report_template.render_gene_body() can consume.

    Includes core-gene statistics when the ``is_core`` column is present.
    """
    gene_rows: List[dict] = []
    seen_genes: Dict[str, str] = {}  # gene -> best classification
    gene_is_core: Dict[str, bool] = {}
    per_contig_genes: Dict[str, Dict[str, List[str]]] = {}
    priority = {'Complete': 4, 'Partial': 3, 'Low_quality': 2, 'Missing': 1}

    if not os.path.exists(tsv_path):
        return {
            'total_expected': 0, 'complete_count': 0,
            'partial_count': 0, 'low_quality_count': 0, 'missing_count': 0,
            'missing_genes': [], 'partial_genes': [], 'low_quality_genes': [],
            'gene_rows': [],
            'core_total': 0, 'core_complete': 0,
            'core_missing': [], 'core_partial': [],
            'per_contig_genes': {},
        }

    with open(tsv_path, 'r', newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        for row in reader:
            gene = row.get('gene_name', '')
            cls = row.get('classification', '').strip().capitalize()
            node = row.get('node', '')
            if not gene:
                continue
            prev = seen_genes.get(gene)
            if prev is None or priority.get(cls, 0) > priority.get(prev, 0):
                seen_genes[gene] = cls
            is_core = row.get('is_core', '').strip().lower() == 'true'
            gene_is_core[gene] = is_core
            gene_rows.append({
                'gene': gene,
                'status': cls,
                'length_aligned': row.get('align_len', ''),
                'identity': row.get('identity', ''),
                'is_core': is_core,
            })
            if node and node != '-' and cls in ('Complete', 'Partial'):
                if node not in per_contig_genes:
                    # fix6.9 T7-①: track complete vs partial mt genes per node so
                    # GENE_* / existence judgements (T5) only count complete genes.
                    per_contig_genes[node] = {
                        'mt_genes': [], 'pt_genes': [],
                        'mt_genes_complete': [], 'mt_genes_partial': [],
                    }
                per_contig_genes[node]['mt_genes'].append(gene)
                if cls == 'Complete':
                    per_contig_genes[node]['mt_genes_complete'].append(gene)
                elif cls == 'Partial':
                    per_contig_genes[node]['mt_genes_partial'].append(gene)

    complete = [g for g, c in seen_genes.items() if c == 'Complete']
    partial = [g for g, c in seen_genes.items() if c == 'Partial']
    low_quality = [g for g, c in seen_genes.items() if c == 'Low_quality']
    missing = [g for g, c in seen_genes.items() if c == 'Missing']

    core_genes_in_ref = {g for g, ic in gene_is_core.items() if ic}
    core_complete = sorted(g for g in complete if g in core_genes_in_ref)
    core_partial  = sorted(g for g in partial  if g in core_genes_in_ref)
    core_missing  = sorted(g for g in missing  if g in core_genes_in_ref)

    return {
        'total_expected': len(seen_genes),
        'complete_count': len(complete),
        'partial_count': len(partial),
        'low_quality_count': len(low_quality),
        'missing_count': len(missing),
        'missing_genes': sorted(missing),
        'partial_genes': sorted(partial),
        'low_quality_genes': sorted(low_quality),
        'gene_rows': gene_rows,
        'core_total': len(core_genes_in_ref),
        'core_complete': len(core_complete),
        'core_missing': core_missing,
        'core_partial': core_partial,
        'per_contig_genes': per_contig_genes,
    }


# ==============================================================================
# fix6.9 T7-①/T7-② / T11 — per-node gene evidence (L2_node_gene_evidence.tsv)
# ==============================================================================

L2_NODE_GENE_EVIDENCE_COLUMNS = [
    'node', 'n_complete_mt', 'n_partial_mt', 'n_complete_pt',
    'mt_genes_complete', 'pt_genes',
]


def build_node_gene_evidence(per_contig_genes: Optional[dict],
                             pt_per_node: Optional[dict] = None) -> dict:
    """fix6.9 T7-①/T7-②: per-node gene evidence dict (the §2A/§3b authority).

    Returns {node: {n_complete_mt, n_partial_mt, n_complete_pt,
                    mt_genes_complete:[...], mt_genes_partial:[...],
                    pt_genes:[...]}}. ``pt_per_node`` (optional, from the guarded
    plastid tblastn) supplies {node: {pt_genes:[...], n_complete_pt:int}}; absent
    -> no pt evidence (PLASTID_CONTAMINATION simply does not fire; pilot N/A).
    """
    out: dict = {}
    pt_per_node = pt_per_node or {}
    for node, d in (per_contig_genes or {}).items():
        if not node or not isinstance(d, dict):
            continue
        complete = list(d.get('mt_genes_complete', []) or [])
        partial = list(d.get('mt_genes_partial', []) or [])
        # Back-compat: if the complete/partial split is absent (old callers),
        # treat every listed mt gene as complete so behaviour is unchanged.
        if not complete and not partial and d.get('mt_genes'):
            complete = list(d.get('mt_genes') or [])
        out[node] = {
            'n_complete_mt': len(complete),
            'n_partial_mt': len(partial),
            'n_complete_pt': 0,
            'mt_genes_complete': sorted(complete),
            'mt_genes_partial': sorted(partial),
            'pt_genes': [],
        }
    for node, pd in pt_per_node.items():
        if not node:
            continue
        rec = out.setdefault(node, {
            'n_complete_mt': 0, 'n_partial_mt': 0, 'n_complete_pt': 0,
            'mt_genes_complete': [], 'mt_genes_partial': [], 'pt_genes': [],
        })
        _pt = list(pd.get('pt_genes', []) or [])
        rec['pt_genes'] = sorted(_pt)
        rec['n_complete_pt'] = int(pd.get('n_complete_pt', len(_pt)) or 0)
    return out


def write_node_gene_evidence_tsv(node_gene_evidence: dict, path: str) -> None:
    """Write the fix6.9 T11 L2_node_gene_evidence.tsv (one row per node)."""
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(L2_NODE_GENE_EVIDENCE_COLUMNS) + '\n')
        for node in sorted(node_gene_evidence.keys()):
            rec = node_gene_evidence[node]
            row = [
                node,
                rec.get('n_complete_mt', 0),
                rec.get('n_partial_mt', 0),
                rec.get('n_complete_pt', 0),
                ';'.join(rec.get('mt_genes_complete', []) or []),
                ';'.join(rec.get('pt_genes', []) or []),
            ]
            f.write('\t'.join(str(v) for v in row) + '\n')
    logging.info(f'  Written: {path} ({len(node_gene_evidence)} node rows)')


# Auditable plastid-detection statuses. Failure must not be indistinguishable
# from "tblastn ran and found zero complete genes".
PT_DETECT_OK = 'ok'
PT_DETECT_NO_INPUT = 'no_input'
PT_DETECT_DB_UNAVAILABLE = 'db_unavailable'
PT_DETECT_BLAST_UNAVAILABLE = 'blast_unavailable'
PT_DETECT_BLAST_FAILED = 'blast_failed'

# Plastid trans-spliced / multi-exon genes (start with rps12; expandable).
MULTI_EXON_PT_GENES = frozenset({'rps12'})
DEFAULT_PLASTID_PROTEIN_FA = 'Arabidopsis_thaliana_AA.fa'
PLASTID_TBLASTN_OUTFMT = (
    '6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore'
)
L2_PLASTID_STATUS_FILENAME = 'L2_plastid_detection_status.txt'


class PlastidDetectionResult:
    """Result of per-node plastid tblastn. ``status`` is the audit channel."""

    __slots__ = ('per_node', 'status', 'message', 'pt_db', 'match_info')

    def __init__(self, per_node=None, status=PT_DETECT_OK, message='',
                 pt_db=None, match_info=None):
        self.per_node = per_node if per_node is not None else {}
        self.status = status
        self.message = message or ''
        self.pt_db = pt_db
        self.match_info = match_info or {}

    @property
    def ok(self) -> bool:
        return self.status == PT_DETECT_OK


def _safe_sidecar_pt_db(pt_db: Optional[str]) -> str:
    """Sidecar ``pt_db`` is a reproducible filename, never a host path."""
    if not pt_db:
        return ''
    return os.path.basename(str(pt_db).replace('\\', '/'))


def _redact_abs_paths(text: str) -> str:
    """Replace absolute filesystem paths with their basename (sidecar-safe)."""
    if not text:
        return ''
    pattern = re.compile(r'(?:[A-Za-z]:[\\/]|/)[^\s]+')

    def _repl(match):
        token = match.group(0).rstrip('.,;:')
        name = os.path.basename(token.replace('\\', '/').rstrip('/'))
        return name or 'path'

    return pattern.sub(_repl, text)


def write_plastid_detection_status(result: 'PlastidDetectionResult',
                                   path: str) -> None:
    """Write a one-record status sidecar next to L2 TSV (not a new architecture)."""
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    n_hit = sum(
        1 for rec in (result.per_node or {}).values()
        if int(rec.get('n_complete_pt', 0) or 0) > 0
    )
    match_level = (result.match_info or {}).get('level', '')
    lines = [
        f'status={result.status}',
        f'message={_redact_abs_paths(result.message)}',
        f'pt_db={_safe_sidecar_pt_db(result.pt_db)}',
        f'match_level={match_level}',
        f'n_nodes={len(result.per_node or {})}',
        f'n_complete_pt_nodes={n_hit}',
    ]
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(lines) + '\n')


def _normalize_plastid_taxon(species: Optional[str]) -> str:
    if not species:
        return ''
    token = str(species).strip()
    if token.endswith('_hybrid_assembly'):
        token = token[:-len('_hybrid_assembly')]
    return token.replace('_', ' ')


def resolve_plastid_protein_fasta(
    species: Optional[str], db_path: Optional[str],
) -> Tuple[Optional[str], Optional[dict]]:
    """Resolve a plastid protein FASTA path from the public DB matcher.

    ``find_best_match_plastid_protein`` returns ``(path, match_info)``. Callers
    must unpack that tuple; treating it as a path is the L-A1 D1 root cause.
    When no taxon match exists, fall back to Arabidopsis thaliana plastid AA.
    """
    if not db_path:
        return None, None
    taxon = _normalize_plastid_taxon(species)
    # Seed only for this lookup (matches the accepted patch) and restore so
    # later L3/L4 callers do not inherit a mutated global RNG.
    rng_state = random.getstate()
    try:
        random.seed(0)
        pt_db, match_info = find_best_match_plastid_protein(taxon, db_path)
    finally:
        random.setstate(rng_state)
    if pt_db and os.path.isfile(pt_db):
        return pt_db, match_info
    fallback = os.path.join(
        db_path, 'protein_db', 'plastids', DEFAULT_PLASTID_PROTEIN_FA)
    if os.path.isfile(fallback):
        return fallback, {'level': 'default', 'match': 'Arabidopsis_thaliana'}
    return None, None


def _empty_pt_node_record() -> dict:
    return {'pt_genes': [], 'n_complete_pt': 0}


def _classify_plastid_hits_for_node(hits: List[dict]) -> Tuple[set, set]:
    """Return (complete_genes, partial_genes) for one node.

    Mirrors the accepted downstream plastid annotator: identity AND coverage
    at the mt-symmetric thresholds; same-gene hits are not double-counted;
    rps12 (and other MULTI_EXON_PT_GENES) may be completed by aggregated
    coverage of identity-passing HSPs.
    """
    by_gene: dict = defaultdict(list)
    for hit in hits:
        by_gene[hit['gene_name']].append(hit)

    complete: set = set()
    partial: set = set()
    for gene_name, gene_hits in by_gene.items():
        qlen = gene_hits[0]['qlen']
        high = [h for h in gene_hits if h['cls'] in ('complete', 'partial')]
        complete_hits = [h for h in high if h['cls'] == 'complete']
        if complete_hits:
            complete.add(gene_name)
            continue
        if gene_name in MULTI_EXON_PT_GENES:
            eligible = [
                h for h in high if h['identity'] >= PT_IDENTITY_THRESHOLD]
            if eligible:
                intervals = [[h['qstart'], h['qend']] for h in eligible]
                agg_cov = calculate_aggregated_coverage(intervals, qlen)
                if agg_cov > PT_COVERAGE_THRESHOLD:
                    complete.add(gene_name)
                else:
                    partial.add(gene_name)
                continue
        if high:
            partial.add(gene_name)
    return complete, partial


def _parse_plastid_tblastn_hits(blast_text: str) -> dict:
    """Parse tblastn outfmt 11-column rows into {node: [hit dict, ...]}."""
    hits_by_node: dict = defaultdict(list)
    for line in (blast_text or '').splitlines():
        parts = line.strip().split('\t')
        if len(parts) < 11:
            continue
        try:
            identity = float(parts[2])
            align_len = int(parts[3])
            qlen = int(parts[4])
            coverage = (align_len / qlen) if qlen > 0 else 0.0
            qstart = int(parts[5])
            qend = int(parts[6])
        except (TypeError, ValueError):
            continue
        if identity >= PT_IDENTITY_THRESHOLD and coverage >= PT_COVERAGE_THRESHOLD:
            cls = 'complete'
        elif identity >= PT_IDENTITY_THRESHOLD or coverage >= PT_COVERAGE_THRESHOLD:
            cls = 'partial'
        else:
            cls = 'low_quality'
        hits_by_node[parts[1]].append({
            'gene_name': extract_gene_name(parts[0]),
            'identity': identity,
            'coverage': coverage,
            'qlen': qlen,
            'qstart': qstart,
            'qend': qend,
            'cls': cls,
        })
    return hits_by_node


def _write_l5_sample_diagnosis(path: str, sample: str,
                               disp_rows: list, overall_grade: str) -> None:
    """Sample-level L5 aggregate from three-axis L5Result rows. Hard-fails."""
    results = []
    for row in disp_rows:
        if isinstance(row, l5_threelayer.L5Result):
            results.append(row)
        else:
            results.append(l5_threelayer.L5Result(
                tool=str(row.get('tool', '')),
                species=str(row.get('species', '')),
                node_id=str(row.get('node_id') or row.get('node') or ''),
                disposition_recommend=str(
                    row.get('disposition_recommend') or row.get('disposition') or 'KEEP'
                ),
                origin_sequence=str(row.get('origin_sequence') or ''),
            ))
    l5_threelayer.write_l5_sample_diagnosis(results, path, sample, overall_grade)


def detect_plastid_genes_per_node(
    gfa_sequences: Optional[dict],
    species: Optional[str],
    db_path: Optional[str],
    work_dir: Optional[str] = None,
    evalue: float = 1e-6,
    threads: int = 4,
) -> PlastidDetectionResult:
    """Per-node plastid (chloroplast) tblastn for L2 ``n_complete_pt`` / ``pt_genes``.

    Uses the same identity/coverage definition as mitochondrial gene assessment
    (75% identity, 80% coverage), extracts core gene names, deduplicates
    same-gene hits, and aggregates ``rps12`` exon coverage.

    Returns a ``PlastidDetectionResult``. Infrastructure failure (missing DB,
    missing tblastn, non-zero BLAST exit) sets ``status`` other than ``ok`` and
    leaves ``per_node`` empty — it is not reported as a successful zero-hit
    scan. Never raises.
    """
    def _fail(status: str, message: str, **kwargs) -> PlastidDetectionResult:
        logging.warning('  plastid detection %s: %s', status, message)
        return PlastidDetectionResult(status=status, message=message, **kwargs)

    if not gfa_sequences:
        return _fail(PT_DETECT_NO_INPUT, 'no GFA sequences supplied')
    if not db_path:
        return _fail(PT_DETECT_DB_UNAVAILABLE, 'plastid database path not provided')

    try:
        pt_db, match_info = resolve_plastid_protein_fasta(species, db_path)
    except Exception as exc:
        return _fail(
            PT_DETECT_DB_UNAVAILABLE,
            f'plastid DB lookup raised: {exc}')
    if not pt_db or not os.path.isfile(pt_db):
        return _fail(
            PT_DETECT_DB_UNAVAILABLE,
            f'no plastid protein FASTA for taxon={species!r}')

    if shutil.which('tblastn') is None:
        return _fail(
            PT_DETECT_BLAST_UNAVAILABLE,
            'tblastn not found on PATH',
            pt_db=pt_db, match_info=match_info)

    own_tmp = work_dir is None
    tmp = work_dir or tempfile.mkdtemp(prefix='pt_blast_')
    try:
        os.makedirs(tmp, exist_ok=True)
        nodes_fa = os.path.join(tmp, 'pt_nodes.fasta')
        with open(nodes_fa, 'w', encoding='utf-8') as fh:
            for nid, seq in gfa_sequences.items():
                if seq:
                    fh.write(f'>{nid}\n{seq}\n')
        if os.path.getsize(nodes_fa) == 0:
            empty = {nid: _empty_pt_node_record() for nid in gfa_sequences}
            return PlastidDetectionResult(
                per_node=empty, status=PT_DETECT_OK,
                message='no non-empty node sequences to search',
                pt_db=pt_db, match_info=match_info)

        cmd = [
            'tblastn', '-query', pt_db, '-subject', nodes_fa,
            '-outfmt', PLASTID_TBLASTN_OUTFMT,
            '-evalue', str(evalue),
            '-num_threads', str(int(threads) if threads else 1),
        ]
        completed = subprocess.run(
            cmd, capture_output=True, text=True)
        if completed.returncode != 0:
            err = (completed.stderr or completed.stdout or '').strip()[:300]
            return _fail(
                PT_DETECT_BLAST_FAILED,
                f'tblastn exit {completed.returncode}: {err}',
                pt_db=pt_db, match_info=match_info)
        blast_out = os.path.join(tmp, 'pt_hits.tsv')
        with open(blast_out, 'w', encoding='utf-8') as fh:
            fh.write(completed.stdout or '')

        hits_by_node = _parse_plastid_tblastn_hits(completed.stdout or '')
        per_node: dict = {}
        for nid in gfa_sequences:
            complete, _partial = _classify_plastid_hits_for_node(
                hits_by_node.get(nid, []))
            per_node[nid] = {
                'pt_genes': sorted(complete),
                'n_complete_pt': len(complete),
            }
        n_hit = sum(1 for rec in per_node.values() if rec['n_complete_pt'] > 0)
        match_level = (match_info or {}).get('level', '?')
        logging.info(
            '  plastid tblastn ok: db=%s match=%s nodes_with_complete_pt=%d/%d',
            os.path.basename(pt_db), match_level, n_hit, len(per_node))
        return PlastidDetectionResult(
            per_node=per_node, status=PT_DETECT_OK,
            message='plastid tblastn completed',
            pt_db=pt_db, match_info=match_info)
    except Exception as exc:
        return _fail(
            PT_DETECT_BLAST_FAILED,
            f'plastid tblastn raised: {exc}',
            pt_db=pt_db, match_info=match_info)
    finally:
        if own_tmp:
            shutil.rmtree(tmp, ignore_errors=True)


def run_l2_node_gene_evidence(
    gfa_sequences: Optional[dict],
    taxon: Optional[str],
    db_path: Optional[str],
    l2_dir: str,
    per_contig_genes: Optional[dict] = None,
    work_dir: Optional[str] = None,
    threads: int = 4,
    evalue: float = 1e-6,
) -> Tuple[dict, PlastidDetectionResult]:
    """L2 lifecycle: plastid tblastn + status sidecar + L2_node_gene_evidence.tsv.

    Independent of L3 ``node_rows`` / ``--reads``. Missing mt ``gene_summary``
    or taxon is recorded in the status sidecar / logs; the TSV is still written.
    Never raises.
    """
    if not taxon:
        logging.info(
            '  L2 plastid: no taxon; DB matcher may use Arabidopsis fallback')
    if not per_contig_genes:
        logging.info(
            '  L2 node gene evidence: no mt gene_summary; mt columns empty')

    pt_result = PlastidDetectionResult(
        status=PT_DETECT_NO_INPUT,
        message='plastid detection not executed')
    pt_per_node: dict = {}
    try:
        pt_result = detect_plastid_genes_per_node(
            gfa_sequences, taxon, db_path, work_dir=work_dir,
            threads=threads, evalue=evalue)
        if pt_result.ok:
            pt_per_node = pt_result.per_node
        else:
            logging.warning(
                '  plastid genes not applied to L2 TSV (%s): %s',
                pt_result.status, pt_result.message)
    except Exception:
        logging.exception('  pt per-node detection failed (non-fatal)')
        pt_result = PlastidDetectionResult(
            status=PT_DETECT_BLAST_FAILED,
            message='detect_plastid_genes_per_node raised')
        pt_per_node = {}

    os.makedirs(l2_dir or '.', exist_ok=True)
    try:
        write_plastid_detection_status(
            pt_result, os.path.join(l2_dir, L2_PLASTID_STATUS_FILENAME))
    except Exception:
        logging.exception(
            '  L2_plastid_detection_status write failed (non-fatal)')

    evidence = build_node_gene_evidence(per_contig_genes, pt_per_node)
    try:
        write_node_gene_evidence_tsv(
            evidence, os.path.join(l2_dir, 'L2_node_gene_evidence.tsv'))
    except Exception:
        logging.exception(
            '  L2_node_gene_evidence write failed (non-fatal)')
    return evidence, pt_result


_GENE_NAME_RE = re.compile(r'^[a-z][a-zA-Z0-9_]*$')


def _is_valid_gene_name(text: str) -> bool:
    """Return True if text looks like a gene identifier (lowercase alphanumeric/underscore)."""
    return bool(_GENE_NAME_RE.match(text))


def _parse_gene_summary_txt(summary_path: str) -> Optional[dict]:
    """Parse gene_completeness_summary.txt for authoritative gene counts.

    The summary file contains aggregated results including multi-exon gene
    assembly logic that the raw TSV doesn't capture.
    Supports 4-state classification: Complete / Partial / Low_quality / Missing.

    Lines beginning with '  - ' that are classification criteria descriptions
    (e.g. 'Identity >=75% but Coverage <80%, OR') are filtered out by
    validating that the extracted token matches the gene name pattern.
    """
    if not os.path.exists(summary_path):
        return None

    counts = {'complete': 0, 'partial': 0, 'low_quality': 0, 'missing': 0}
    complete_genes = []
    partial_genes = []
    low_quality_genes = []
    missing_genes = []

    try:
        with open(summary_path, 'r') as fh:
            section = None
            for raw_line in fh:
                line = raw_line.strip()
                if '- Complete:' in line:
                    try:
                        counts['complete'] = int(line.split(':')[1].strip())
                    except (ValueError, IndexError):
                        pass
                elif '- Partial Only:' in line:
                    try:
                        counts['partial'] = int(line.split(':')[1].strip())
                    except (ValueError, IndexError):
                        pass
                elif '- Low_quality Only:' in line:
                    try:
                        counts['low_quality'] = int(line.split(':')[1].strip())
                    except (ValueError, IndexError):
                        pass
                elif 'Missing Genes:' in line and '(' in line:
                    try:
                        counts['missing'] = int(line.split('(')[0].split(':')[-1].strip())
                    except (ValueError, IndexError):
                        pass

                if 'Individually complete genes' in line:
                    section = 'individual_complete'
                elif 'Multi-exon genes completed' in line:
                    section = 'aggregated_complete'
                elif 'Partial Genes' in line and 'Analysis' in line:
                    section = 'partial'
                elif 'Low_quality Genes' in line and 'Analysis' in line:
                    section = 'low_quality'
                elif 'Missing Genes' in line and 'Analysis' in line:
                    section = 'missing'
                elif line.startswith('##'):
                    section = None

                if section in ('individual_complete', 'aggregated_complete') and raw_line.startswith('  - '):
                    gene_text = raw_line.strip().lstrip('- ').strip()
                    if section == 'individual_complete':
                        for g in gene_text.split(', '):
                            g = g.strip()
                            if g and _is_valid_gene_name(g):
                                complete_genes.append(g)
                    else:
                        gene_name = gene_text.split('(')[0].strip() if '(' in gene_text else gene_text.strip()
                        if gene_name and _is_valid_gene_name(gene_name):
                            complete_genes.append(gene_name)
                elif section == 'partial' and raw_line.startswith('  - '):
                    gene_text = raw_line.strip().lstrip('- ').strip()
                    gene_name = gene_text.split('(')[0].strip() if '(' in gene_text else gene_text.strip()
                    if gene_name and _is_valid_gene_name(gene_name):
                        partial_genes.append(gene_name)
                elif section == 'low_quality' and raw_line.startswith('  - '):
                    gene_text = raw_line.strip().lstrip('- ').strip()
                    gene_name = gene_text.split('(')[0].strip() if '(' in gene_text else gene_text.strip()
                    if gene_name and _is_valid_gene_name(gene_name):
                        low_quality_genes.append(gene_name)
                elif section == 'missing' and raw_line.startswith('  - '):
                    gene_text = raw_line.strip().lstrip('- ').strip()
                    for g in gene_text.split(', '):
                        g = g.strip()
                        if g and g != 'None' and _is_valid_gene_name(g):
                            missing_genes.append(g)
    except Exception:
        return None

    return {
        'complete_count': counts['complete'],
        'partial_count': counts['partial'],
        'low_quality_count': counts['low_quality'],
        'missing_count': counts['missing'],
        'complete_genes': complete_genes,
        'partial_genes': partial_genes,
        'low_quality_genes': low_quality_genes,
        'missing_genes': missing_genes,
    }


def _write_gene_coordinates(gene_tsv: str, output_path: str) -> None:
    """Extract gene coordinate ranges from gene_completeness.tsv and write to TSV."""
    if not os.path.exists(gene_tsv):
        return
    rows = []
    try:
        with open(gene_tsv, 'r', newline='') as fh:
            reader = csv.DictReader(fh, delimiter='\t')
            for row in reader:
                gene = row.get('gene_name', '')
                cls = row.get('classification', '')
                node = row.get('node', '')
                sstart = row.get('sstart', '')
                send = row.get('send', '')
                if gene and node and node != '-' and cls != 'missing':
                    rows.append({
                        'gene_name': gene, 'classification': cls,
                        'node': node, 'sstart': sstart, 'send': send,
                    })
    except Exception:
        return
    if not rows:
        return
    header = ['gene_name', 'classification', 'node', 'sstart', 'send']
    with open(output_path, 'w') as fh:
        fh.write('\t'.join(header) + '\n')
        for r in rows:
            fh.write('\t'.join(str(r.get(k, '')) for k in header) + '\n')
    logging.info(f"  Written: {output_path} ({len(rows)} rows)")


def _load_gene_coordinates_for_plots(gene_coord_tsv: str) -> Dict[str, List[Dict]]:
    """Load gene_coordinates.tsv into {node_id: [{start, gene}, ...]} for depth plot annotation."""
    result: Dict[str, List[Dict]] = {}
    if not os.path.exists(gene_coord_tsv):
        return result
    try:
        with open(gene_coord_tsv, 'r', newline='') as fh:
            reader = csv.DictReader(fh, delimiter='\t')
            for row in reader:
                node = row.get('node', '')
                gene = row.get('gene_name', '')
                sstart = row.get('sstart', '')
                if node and gene and sstart:
                    try:
                        start = int(sstart)
                    except (ValueError, TypeError):
                        continue
                    result.setdefault(node, []).append({'start': start, 'gene': gene})
    except Exception:
        pass
    return result


def _load_refseq_gc_stats(refseq_tsv: str, taxon: Optional[str] = None) -> dict:
    """
    Load GC% statistics from refseq_db.tsv and resolve to **family-level**.

    Resolution hierarchy for *taxon* input:
      1. If *taxon* matches the Family column directly → use that family
      2. If *taxon* matches the Genus column → look up its family → use that
      3. If *taxon* contains a space (binomial) → extract genus → look up family
      4. Family n < 3 → fall back to global (all RefSeq)
      5. No taxon provided → global

    Genus-level statistics are intentionally skipped; family is the standard
    comparative scope in plant mitochondrial genomics.

    Returns:
        dict with 'mean_gc', 'std_gc', 'n', 'scope' (str label).
        Returns empty dict if file missing or no gc_pct column.
    """
    import math as _math

    if not os.path.exists(refseq_tsv):
        return {}

    try:
        with open(refseq_tsv, 'r') as fh:
            header_line = fh.readline().rstrip('\n').split('\t')
            if 'gc_pct' not in header_line:
                return {}
            gc_idx     = header_line.index('gc_pct')
            genus_idx  = header_line.index('Genus')  if 'Genus'  in header_line else -1
            family_idx = header_line.index('Family') if 'Family' in header_line else -1

            all_rows: List[tuple] = []
            for line in fh:
                fields = line.rstrip('\n').split('\t')
                if len(fields) <= gc_idx:
                    continue
                try:
                    gc = float(fields[gc_idx])
                except ValueError:
                    continue
                row_genus  = fields[genus_idx].strip()  if genus_idx  >= 0 and genus_idx  < len(fields) else ''
                row_family = fields[family_idx].strip() if family_idx >= 0 and family_idx < len(fields) else ''
                all_rows.append((gc, row_genus, row_family))

    except Exception:
        return {}

    if not all_rows:
        return {}

    def _stats(vals, scope):
        if not vals:
            return {}
        n = len(vals)
        mean = sum(vals) / n
        std = _math.sqrt(sum((v - mean) ** 2 for v in vals) / n) if n > 1 else 0.0
        return {'mean_gc': round(mean, 2), 'std_gc': round(std, 2), 'n': n, 'scope': scope}

    gc_vals = [r[0] for r in all_rows]

    if taxon:
        target_family = None
        taxon_lc = taxon.strip().lower()

        # 1) Direct Family match
        family_set = {r[2] for r in all_rows if r[2]}
        for fam in family_set:
            if fam.lower() == taxon_lc:
                target_family = fam
                break

        # 2) Genus match → resolve to family
        if target_family is None:
            genus_token = taxon.split()[0] if ' ' in taxon else taxon
            for _gc, rg, rf in all_rows:
                if rg.lower() == genus_token.lower() and rf:
                    target_family = rf
                    break

        if target_family:
            family_gc_vals = [r[0] for r in all_rows
                             if r[2].lower() == target_family.lower()]
            if len(family_gc_vals) >= 3:
                return _stats(family_gc_vals, f'family={target_family}')

    return _stats(gc_vals, 'global (all RefSeq)')


# ==============================================================================
def _extract_ru_key(row: Dict) -> str:
    """Resolve the repeat-unit id for a path_validation_summary row.

    The RU id lives in the ``Full_Path`` column (``... -> RU3 -> ...``), NOT in
    ``Path_ID`` (which is ``path_<n>``). Parsing ``Path_ID`` collapses every row
    into a single 'unknown' RU (latent bug that made the old per-RU diversity
    degenerate to the global ratio). Parse Full_Path first, then fall back.
    """
    for _key in ('Full_Path', 'full_path'):
        _fp = row.get(_key, '') or ''
        _m = re.search(r'(RU\d+)', _fp)
        if _m:
            return _m.group(1)
    for _key in ('Path_ID', 'path_id'):
        _pid = row.get(_key, '') or ''
        _m = re.search(r'(RU\d+)', _pid)
        if _m:
            return _m.group(1)
    return row.get('RU_ID', row.get('ru_id', 'unknown'))


def _flip_orient(o: str) -> str:
    return '-' if o == '+' else '+'


def _junction_key(fn: str, fo: str, tn: str, to: str):
    """Canonical key for a directed GFA junction (rc.3-P0.2, 3(2)).

    Delegates to ``canonical_junction_key`` so L1 ``link_count`` and L4 ``|G|``
    collapse the same reverse-complement pair. A GFA L line and its
    reverse-complement traversal are one physical connection; a different
    endpoint orientation stays a different key.
    """
    return canonical_junction_key(fn, fo, tn, to)


def _unit_covered_junctions(unit_id: str, node_names) -> set:
    """Return the directed GFA junctions an L3 unit covers (rc.3-P0.2).

    unit_id formats (orientation labels correct after T1b):
      path_<U><o>_<node><o>_<D><o>  -> covers U->node and node->D junctions
      link_<U><o>_to_<node><o>      -> covers U->node junction
      link_<node><o>_to_<D><o>      -> covers node->D junction
      node / isolated / dangling baits -> no junction
    Junction keys carry endpoint orientation but are canonicalized so a link and
    its reverse-complement collapse, matching the GFA L-line vocabulary.
    """
    if not node_names or not unit_id:
        return set()
    if not (unit_id.startswith('path_') or unit_id.startswith('link_')):
        return set()
    _names_sorted = sorted(node_names, key=len, reverse=True)
    _pat = '(' + '|'.join(re.escape(n) for n in _names_sorted) + r')([+-])'
    _seq = [(m.group(1), m.group(2)) for m in re.finditer(_pat, unit_id)]
    _jset = set()
    for (_an, _ao), (_bn, _bo) in zip(_seq, _seq[1:]):
        _jset.add(_junction_key(_an, _ao, _bn, _bo))
    return _jset


def _path_records_self_loop(path, junctions, hub):
    """True when this incident path is the existing self-loop junction.

    Empty ``u_node``/``d_node`` alone is not enough: a loop closure is recognized
    from the loop-junction unit, an explicit flag, or the rolled-up self-loop
    junction already attached to this hub.
    """
    flag = path.get('is_self_loop')
    if flag is True or flag == 1:
        return True
    if isinstance(flag, str) and flag.strip().lower() in ('1', 'true'):
        return True
    uid = str(path.get('unit_id') or '')
    ut = str(path.get('unit_type') or '')
    if ut == 'self_loop_junction' or uid.endswith('_self_loop_junction'):
        return True
    for j in junctions or []:
        jhub = j.get('hub_node') or hub
        if jhub != hub:
            continue
        if j.get('junction_type') == 'self_loop':
            return True
        jid = str(j.get('junction_id') or '')
        if jid == '%s|self_loop' % hub or jid.endswith('|self_loop'):
            return True
    return False


def _vocab_self_loop_key(hub, u_orient, d_orient, vocab):
    """Canonical GFA self-loop key for ``hub``, or None if it is not unique.

    Prefer the key ``_junction_key`` already produces from the path orientations
    (empty orientations follow the existing ``+`` default). A single remaining
    vocab self-loop is used only when it is the only physical key. Several
    keys whose preferred orientation is absent are ambiguous: return None
    rather than picking a direction.
    """
    if not hub or not vocab:
        return None
    keys = [k for k in vocab if len(k) >= 4 and k[0] == hub and k[2] == hub]
    if not keys:
        return None
    preferred = _junction_key(hub, u_orient or '+', hub, d_orient or '+')
    if preferred in vocab:
        return preferred
    if len(keys) == 1:
        return keys[0]
    return None


def _compute_reliable_edges(per_node_synthesis, gfa_links, support_threshold):
    """fix6.9 T13a/D6: |G| = built GFA junctions with spanning support >= T.

    Re-wired to the **latest L3 junction layer** (not the retired D1∩D2 unit
    gate, which conflated node-interior continuity with junction existence). A
    GFA junction counts toward ``|G|`` (completeness numerator) iff the graph
    built it AND its spanning bridge-read support reaches the **same**
    ``support_threshold`` T that ``|S|`` uses (D6: same yardstick so
    capture_rate = |G|/(|G|+|S|) compares like with like). ``WARN_JUNCTION_GAP``
    junctions with support >= T still count — their weak reliability is a
    *separate* axis (n_pass/n_warn), not a completeness gap.

    Per-junction directed keys + per-seam spanning support are reconstructed from
    the BSE incident paths (which carry u/d node+orient and n_bridge_u/d), keyed
    with the same ``_junction_key`` (reverse-complement canonical) as ``vocab``.

    Returns (G_set, vocab_set, n_junctions_pass, n_junctions_warn).
    """
    _vocab = set()
    for _lk in (gfa_links or []):
        if len(_lk) >= 4:
            _fn, _fo, _tn, _to = _lk[0], _lk[1], _lk[2], _lk[3]
            _vocab.add(_junction_key(_fn, _fo, _tn, _to))

    # Per-junction max spanning support, orientation-safe from incident paths.
    _support: Dict[tuple, int] = {}

    def _bump(key, val):
        if key is None or val is None:
            return
        try:
            v = int(val)
        except (TypeError, ValueError):
            return
        if key not in _support or v > _support[key]:
            _support[key] = v

    _pass_keys: set = set()
    _warn_keys: set = set()
    for _nid, _pns in (per_node_synthesis or {}).items():
        for _p in _pns.get('incident_paths', []) or []:
            _hub = _p.get('hub_node', '') or _nid
            _un = _p.get('u_node', '')
            _dn = _p.get('d_node', '')
            _uo = _p.get('u_orient', '') or '+'
            _do = _p.get('d_orient', '') or '+'
            if _un:
                _bump(_junction_key(_un, _uo, _hub, '+'), _p.get('n_bridge_u'))
            if _dn:
                _bump(_junction_key(_hub, '+', _dn, _do), _p.get('n_bridge_d'))
            # P2 L-A8a: a true self-loop has empty neighbor fields, so the two
            # branches above never fire. Credit the one canonical vocab key
            # when both seam counts are the same physical loop; _bump keeps the
            # max, and the vocab filter below still requires support >= T.
            if (not _un and not _dn
                    and _path_records_self_loop(
                        _p, _pns.get('junctions'), _hub)):
                _sl_key = _vocab_self_loop_key(_hub, _uo, _do, _vocab)
                if _sl_key is not None:
                    _bump(_sl_key, _p.get('n_bridge_u'))
                    _bump(_sl_key, _p.get('n_bridge_d'))
        # Reliability axis (independent of capture_rate): junction verdicts.
        for _j in _pns.get('junctions', []) or []:
            _v = _j.get('verdict', '')
            _jid = _j.get('junction_id', '')
            if not _jid:
                continue
            if _v == 'PASS_JUNCTION':
                _pass_keys.add(_jid)
            elif _v == 'WARN_JUNCTION_GAP':
                _warn_keys.add(_jid)

    _g_set = {k for k, v in _support.items()
              if v >= support_threshold and k in _vocab}
    return _g_set, _vocab, len(_pass_keys), len(_warn_keys)


def _build_l4_downgrade_reason(l4_summary: dict) -> str:
    """fix6.1b (T1 / L4-H1b): pair-level |S| headline; per-RU CONFIG_LOSS as footnote.

    Headline counts missing configurations at recombination-pair granularity
    (``n_missing_supported_connections``), not ``len(config_loss_rus)``, so the
    L4 banner stays consistent with capture_rate = |G|/(|G|+|S|).
    """
    n_s = int(l4_summary.get('n_missing_supported_connections', 0) or 0)
    cl_rus = (l4_summary.get('config_loss_rus_effective', [])
              or l4_summary.get('config_loss_rus', []) or [])
    if n_s <= 0 and not cl_rus:
        return ''
    parts: List[str] = []
    if n_s > 0:
        noun = 'configuration' if n_s == 1 else 'configurations'
        parts.append(
            f"{n_s} missing {noun} at recombination-pair level (|S|={n_s})")
    if cl_rus:
        ru_list = ', '.join(cl_rus)
        if n_s > 0 and len(cl_rus) > n_s:
            parts.append(
                f"affected repeat-unit phenomena: {ru_list} "
                f"(same block; |S|={n_s} pair-level count)")
        else:
            parts.append(f"affected repeat units: {ru_list}")
    return (
        '; '.join(parts)
        + ': a read-supported alternative configuration exists that the '
        'graph did not capture (completeness gap).'
    )


_NODE_ORIENT_RE = re.compile(r'^(.+)([+-])$')
_INCOMPLETE_PAIR_REASONS = frozenset({
    'SOURCE_EVENT_UNAVAILABLE',
    'PARENTAL_PAIR_UNRESOLVED',
    'BREAKPOINT_COORDINATE_MISSING',
    'INCOMPLETE_BLOCK_BREAKPOINT_UNRESOLVED',
})


def _parse_oriented_node(token):
    """Return ``(node, orient)`` when ``token`` is ``name+`` or ``name-``."""
    if token is None:
        return None
    text = str(token).strip()
    match = _NODE_ORIENT_RE.match(text)
    if not match or not match.group(1):
        return None
    return match.group(1), match.group(2)


def _absolute_coordinate(value):
    if value is None or isinstance(value, bool):
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _pair_geometry_issue(pair):
    """Missing node+orient or a non-integer absolute coordinate.

    A real coordinate of 0 is allowed. Block-anchor 0,0 records are rejected
    earlier as normalization instructions.
    """
    up = pair.get('upstream') or []
    dn = pair.get('downstream') or []
    if len(up) < 1 or len(dn) < 1:
        return 'PARENTAL_PAIR_UNRESOLVED'
    if (_parse_oriented_node(up[0]) is None
            or _parse_oriented_node(dn[0]) is None):
        return 'PARENTAL_PAIR_UNRESOLVED'
    if len(up) < 2 or len(dn) < 2:
        return 'BREAKPOINT_COORDINATE_MISSING'
    if (_absolute_coordinate(up[1]) is None
            or _absolute_coordinate(dn[1]) is None):
        return 'BREAKPOINT_COORDINATE_MISSING'
    return None


def _is_block_key(key):
    return ' -> ' in str(key or '')


def _iter_recomb_matrix_pairs(recomb_rus, ru_summary):
    """Yield atomic recombinant pairs, then block pairs.

    Atomic membership still follows the recombinant RU list.
    ``absorbed_by_block`` does not drop an atomic pair. A block pair is a
    second |S| candidate only when ``_assess_pair_for_s`` accepts it; window
    rescue and 0,0 anchors are rejected there.
    """
    if not ru_summary:
        return
    _recomb = {str(item) for item in (recomb_rus or [])}
    block_items = []
    for _key, _rec in ru_summary.items():
        if not _rec:
            continue
        _key_s = str(_key)
        _is_block = _rec.get('level') == 'block' or _is_block_key(_key_s)
        if _is_block:
            block_items.append((_key_s, _rec))
            continue
        if _key_s not in _recomb:
            continue
        for _pair in (_rec.get('paired_split_matrix', []) or []):
            yield _key_s, _pair
    for _key_s, _rec in block_items:
        for _pair in (_rec.get('paired_split_matrix', []) or []):
            yield _key_s, _pair


def _pair_position_signature(pair):
    _up = pair.get('upstream', []) or []
    _dn = pair.get('downstream', []) or []
    return (
        _up[0] if len(_up) > 0 else None,
        _up[1] if len(_up) > 1 else None,
        _dn[0] if len(_dn) > 0 else None,
        _dn[1] if len(_dn) > 1 else None,
    )


def _is_normalization_instruction(pair):
    """True for graph-normalizer split instructions that are not |S| evidence.

    Block rescue can still emit an anchor pair so Reconstruct receives a split
    instruction. That record is not a breakpoint position pair.
    """
    if not isinstance(pair, dict):
        return False
    if pair.get('normalization_only') is True or pair.get('assess_countable') is False:
        return True
    _origin = str(pair.get('coordinate_origin') or pair.get('pair_origin') or '')
    if _origin in ('block_anchor_fallback', 'block_window_rescue'):
        return True
    _role = str(pair.get('instruction_role') or pair.get('pair_role') or '')
    return _role in ('normalization', 'graph_normalizer')


def _event_parent_from_full_path(full_path):
    """Immediate upstream flank of one path: ``(node+orient, N_IU position)``.

    The flank is the last ``N_IU`` token in the upstream section. A later
    original path counts for a breakpoint pair only when this parent matches
    the pair. Another original path in the same RU does not.
    """
    text = full_path or ''
    head = text.split('->', 1)[0]
    matches = list(re.finditer(r'([^\s()]+)\.N_IU\[(\d+)bp\]', head))
    if not matches:
        return None
    found = matches[-1]
    return found.group(1), int(found.group(2))


def _canonical_block_id(text):
    """Forward/reverse block sequences share one id. Member order is kept."""
    parts = [item.strip() for item in re.split(r'\s*->\s*', str(text or ''))]
    parts = [item for item in parts if item]
    if len(parts) < 2:
        return None
    forward = tuple(parts)
    chosen = min(forward, tuple(reversed(forward)))
    return ' -> '.join(chosen)


def _block_id_from_full_path(full_path):
    """Bracketed block token, for example ``[RU3 -> RU1 -> RU2]``."""
    match = re.search(r'\[(RU\d+(?:\s*->\s*RU\d+)+)\]', full_path or '')
    if not match:
        return None
    return _canonical_block_id(match.group(1))


def _build_original_event_index(rows):
    """Original-path support keyed by ``(ru, upstream node, upstream pos)``.

    The stored support is the maximum among original paths that share that
    exact upstream parent. It is not the maximum over the whole RU.
    """
    index = {}
    for row in rows or []:
        if not isinstance(row, dict):
            continue
        ptype = str(row.get('Type', row.get('type', '')) or '').lower()
        if 'original' not in ptype:
            continue
        parent = _event_parent_from_full_path(
            row.get('Full_Path', row.get('full_path', '')))
        if parent is None:
            continue
        try:
            sup = int(row.get(
                'Support_Count',
                row.get('support_count', row.get('n_support', 0))))
        except (TypeError, ValueError):
            continue
        pid = str(row.get('Path_ID', row.get('path_id', '')) or '')
        full_path = row.get('Full_Path', row.get('full_path', ''))
        block_id = _block_id_from_full_path(full_path)
        # A block path is not evidence for its first member RU.
        unit_id = block_id or _extract_ru_key(row)
        key = (unit_id, parent[0], parent[1])
        rec = index.get(key)
        if rec is None:
            index[key] = {
                'support': sup,
                'event_ids': [pid] if pid else [],
            }
            continue
        if sup > rec['support']:
            rec['support'] = sup
        if pid and pid not in rec['event_ids']:
            rec['event_ids'].append(pid)
    return index


def _pair_upstream_event(pair):
    up = pair.get('upstream') or []
    if len(up) < 2 or up[0] in (None, ''):
        return None
    try:
        pos = int(up[1])
    except (TypeError, ValueError):
        return None
    return str(up[0]), pos


def _explicit_original_context(pair):
    """Pair-local original record used only when no path table was loaded.

    The ids must name original paths and must not be the swapped source event.
    A bare support number is not accepted.
    """
    raw_ids = pair.get('original_event_ids')
    if raw_ids is None:
        raw_ids = pair.get('original_event_id')
    if isinstance(raw_ids, str):
        ids = [item for item in raw_ids.split(';') if item]
    elif isinstance(raw_ids, (list, tuple)):
        ids = [str(item) for item in raw_ids if item not in (None, '')]
    else:
        ids = []
    swapped = set(_pair_source_event_ids(pair))
    ids = [item for item in ids if item not in swapped]
    sup = pair.get('original_support', None)
    if sup is None or isinstance(sup, bool) or not ids:
        return None
    try:
        sup_n = int(sup)
    except (TypeError, ValueError):
        return None
    return {'support': sup_n, 'event_ids': ids}


def _original_context_for_pair(pair, ru_key, original_index):
    """Original paths of this pair's own upstream parent.

    When ``original_index`` is a dict, it is the only proof. A missing key is
    unproven; the pair's own ``original_support`` field is not a substitute,
    and the RU-wide original maximum is not consulted. A block key is not one
    event parent, so it is not split into member RUs.
    """
    if original_index is not None:
        if ru_key is None:
            return None
        event = _pair_upstream_event(pair)
        if event is None:
            return None
        unit_id = str(ru_key)
        if _is_block_key(unit_id):
            unit_id = _canonical_block_id(unit_id) or unit_id
        return original_index.get((unit_id, event[0], event[1]))
    return _explicit_original_context(pair)


def _original_reaches_threshold(ctx, threshold):
    if not isinstance(ctx, dict):
        return False
    try:
        orig = int(ctx.get('support'))
    except (TypeError, ValueError):
        return False
    ids = [str(item) for item in (ctx.get('event_ids') or []) if str(item)]
    return bool(ids) and orig >= threshold


def _assess_pair_for_s(pair, support_threshold, ru_key, original_index,
                       explained_junctions=None):
    """Return ``(rejection, original_context)``. ``rejection is None`` means eligible.

    Eligible atomic pairs have swapped read support >= T, a non-empty source
    event, a parental node plus orientation, real absolute coordinates, and an
    original path of the same RU and same upstream parent at support >= T.
    Support below T, bait-not-applicable, normalization instructions, original
    mismatch, and ALT_CONFIG (original < T) are exclusions. They are not audit
    gaps. A pair that reaches T but lacks a source event, parental node and
    orientation, or a real absolute coordinate is an incomplete-audit reason.
    """
    if not isinstance(pair, dict) or _is_normalization_instruction(pair):
        return 'NORMALIZATION_ONLY', None
    try:
        threshold = int(support_threshold)
    except (TypeError, ValueError):
        threshold = 0
    evd = _read_evidence_fields(pair, support_threshold)
    etype = evd.get('evidence_type')
    if etype == 'topology_only':
        return 'TOPOLOGY_ONLY_NOT_READ_SUPPORT', None
    if etype == 'missing_read_support':
        return 'BAIT_NOT_APPLICABLE', None
    if etype == 'below_threshold':
        if evd.get('support') == 0:
            return 'SWAPPED_ZERO_SUPPORT', None
        return 'SWAPPED_BELOW_THRESHOLD', None
    if etype == 'missing_source_event':
        return 'SOURCE_EVENT_UNAVAILABLE', None
    if etype != 'read_support':
        return evd.get('evidence_reason') or 'BAIT_NOT_APPLICABLE', None
    is_block = _is_block_key(ru_key)
    geometry = _pair_geometry_issue(pair)
    if is_block and geometry:
        # Missing coordinates are an audit gap only when the spanning pair
        # and its own original parent both already reach T.
        ctx = _original_context_for_pair(pair, ru_key, original_index)
        if _original_reaches_threshold(ctx, threshold):
            return 'INCOMPLETE_BLOCK_BREAKPOINT_UNRESOLVED', None
        if not isinstance(ctx, dict):
            return 'ORIGINAL_CONTEXT_MISSING', None
        return 'ORIGINAL_SUPPORT_BELOW_T', None
    if geometry:
        return geometry, None
    ctx = _original_context_for_pair(pair, ru_key, original_index)
    if not isinstance(ctx, dict):
        return 'ORIGINAL_CONTEXT_MISSING', None
    try:
        orig = int(ctx.get('support'))
    except (TypeError, ValueError):
        return 'ORIGINAL_CONTEXT_MISSING', None
    ids = [str(item) for item in (ctx.get('event_ids') or []) if str(item)]
    if not ids:
        return 'ORIGINAL_CONTEXT_MISSING', None
    if orig < threshold:
        return 'ORIGINAL_SUPPORT_BELOW_T', None
    if _is_block_key(ru_key) and explained_junctions:
        up = pair.get('upstream') or []
        dn = pair.get('downstream') or []
        parsed_u = _parse_oriented_node(up[0] if up else None)
        parsed_d = _parse_oriented_node(dn[0] if dn else None)
        if parsed_u and parsed_d:
            junction = _junction_key(parsed_u[0], parsed_u[1], parsed_d[0], parsed_d[1])
            if junction in explained_junctions:
                return 'BLOCK_NO_NOVEL_BREAKPOINT', None
    return None, {'support': orig, 'event_ids': ids}


def _pair_eligible_for_s(pair, support_threshold, ru_key=None, original_index=None,
                         explained_junctions=None):
    """Shared |S| predicate for the count, the audit, and pair-node attribution."""
    rejection, _ctx = _assess_pair_for_s(
        pair, support_threshold, ru_key, original_index, explained_junctions)
    return rejection is None


def _raw_breakpoint_signature_count(recomb_rus, ru_summary) -> int:
    """How many position signatures the matrix holds before the |S| predicate."""
    _seen = set()
    for _key, _pair in _iter_recomb_matrix_pairs(recomb_rus, ru_summary):
        _seen.add(_pair_position_signature(_pair))
    return len(_seen)


def _count_recombination_breakpoint_pairs(
        recomb_rus, ru_summary, support_threshold, original_index=None,
        explained_junctions=None) -> int:
    """Count deduplicated recombination breakpoint pairs that enter |S|.

    Each eligible pair in ``paired_split_matrix`` is one missing connection.
    Pairs are deduplicated by (upstream_node, upstream_pos, downstream_node,
    downstream_pos). The same ``_assess_pair_for_s`` predicate feeds the
    audit, so the integer and the audit rows are the same set. Eligibility
    requires the swapped path and the original path of the same upstream
    parent to both reach T.

    A qualified block pair is counted on the same quad as an atomic pair and
    does not add a second count. A block junction already in |G| is not |S|.
    ``absorbed_by_block`` does not hide the atomic pair.
    """
    _seen = set()
    for _key, _pair in _iter_recomb_matrix_pairs(recomb_rus, ru_summary):
        if not _pair_eligible_for_s(
                _pair, support_threshold, _key, original_index,
                explained_junctions):
            continue
        _seen.add(_pair_position_signature(_pair))
    return len(_seen)


def _ineligible_pair_reasons(recomb_rus, ru_summary, support_threshold, original_index,
                            explained_junctions=None):
    """Rejection reasons for matrix pairs that do not enter |S|.

    Normalization instructions are omitted. The remaining reasons explain an
    empty eligible set without treating it as an empty denominator.
    """
    reasons = []
    for _key, _pair in _iter_recomb_matrix_pairs(recomb_rus, ru_summary):
        rejection, _ctx = _assess_pair_for_s(
            _pair, support_threshold, _key, original_index, explained_junctions)
        if rejection in (None, 'NORMALIZATION_ONLY', 'normalization_instruction'):
            continue
        if rejection not in reasons:
            reasons.append(rejection)
    return reasons


def _pair_source_event_ids(pair):
    raw = pair.get('source_event_ids')
    if raw is None:
        raw = pair.get('source_event_id')
    if raw is None:
        return []
    if isinstance(raw, (list, tuple)):
        return [str(x) for x in raw if x not in (None, '')]
    text = str(raw).strip()
    return [text] if text else []


def _read_evidence_fields(pair, support_threshold):
    """Classify whether a counted pair has read support reaching T.

    ``support`` 0 is not filled in as read evidence. Topology-only Known
    Recombination Pairs stay explicit and do not count as support >= T.
    """
    events = _pair_source_event_ids(pair)
    declared = str(pair.get('evidence_type') or '')
    sup = pair.get('support', None)
    topology = (
        declared == 'topology_only'
        or any(ev == 'known_recomb_pair' for ev in events))
    if topology:
        return {
            'support': None,
            'evidence_type': 'topology_only',
            'evidence_reason': 'TOPOLOGY_ONLY_NOT_READ_SUPPORT',
            'source_event_ids': list(events),
            'inclusion_status': 'included_audit_incomplete',
            'inclusion_reason': 'TOPOLOGY_ONLY_NOT_READ_SUPPORT',
        }
    sup_n = None
    if sup is not None and not isinstance(sup, bool):
        try:
            sup_n = int(sup)
        except (TypeError, ValueError):
            sup_n = None
    if sup_n is None:
        return {
            'support': None,
            'evidence_type': 'missing_read_support',
            'evidence_reason': 'READ_SUPPORT_UNAVAILABLE',
            'source_event_ids': list(events),
            'inclusion_status': 'included_audit_incomplete',
            'inclusion_reason': 'READ_SUPPORT_UNAVAILABLE',
        }
    try:
        threshold = int(support_threshold)
    except (TypeError, ValueError):
        threshold = 0
    if sup_n < threshold:
        return {
            'support': sup_n,
            'evidence_type': 'below_threshold',
            'evidence_reason': 'READ_SUPPORT_BELOW_T',
            'source_event_ids': list(events),
            'inclusion_status': 'included_audit_incomplete',
            'inclusion_reason': 'READ_SUPPORT_BELOW_T',
        }
    if not events:
        return {
            'support': sup_n,
            'evidence_type': 'missing_source_event',
            'evidence_reason': 'SOURCE_EVENT_UNAVAILABLE',
            'source_event_ids': [],
            'inclusion_status': 'included_audit_incomplete',
            'inclusion_reason': 'SOURCE_EVENT_UNAVAILABLE',
        }
    return {
        'support': sup_n,
        'evidence_type': 'read_support',
        'evidence_reason': '',
        'source_event_ids': list(events),
        'inclusion_status': 'included',
        'inclusion_reason': 'breakpoint_pair_in_counted_S',
    }


def _collect_s_breakpoint_audit(
        recomb_rus, ru_summary, support_threshold, original_index=None,
        explained_junctions=None):
    """Position pairs that actually enter the |S| breakpoint count.

    Same recombinant membership, eligibility predicate, and
    (node, pos, node, pos) dedup as ``_count_recombination_breakpoint_pairs``.
    Support below T, an original parent below T, an unproven original parent,
    topology-only pairs, and normalization instructions are omitted here
    rather than carried as extra audit rows.
    Duplicate eligible signatures stay one row.
    """
    if not ru_summary:
        return []
    _by_sig = {}
    _order = []
    for _key, _pair in _iter_recomb_matrix_pairs(recomb_rus, ru_summary):
        _rejection, _orig = _assess_pair_for_s(
            _pair, support_threshold, _key, original_index, explained_junctions)
        if _rejection is not None:
            continue
        _un, _up_pos, _dn_n, _dn_pos = _pair_position_signature(_pair)
        _sig = (_un, _up_pos, _dn_n, _dn_pos)
        _evd = _read_evidence_fields(_pair, support_threshold)
        if _sig not in _by_sig:
            _order.append(_sig)
            _by_sig[_sig] = {
                'upstream_node': _un,
                'upstream_pos': _up_pos,
                'downstream_node': _dn_n,
                'downstream_pos': _dn_pos,
                'ru_or_block_key': str(_key),
                'ru_or_block_keys': [str(_key)],
                'support': _evd['support'],
                'support_threshold': support_threshold,
                'inclusion_status': _evd['inclusion_status'],
                'inclusion_reason': _evd['inclusion_reason'],
                'source_event_ids': list(_evd['source_event_ids']),
                'count_unit': 'position_pair',
                'evidence_type': _evd['evidence_type'],
                'evidence_reason': _evd['evidence_reason'],
                'original_support': _orig['support'],
                'original_event_ids': list(_orig['event_ids']),
                'evidence_level': 'block' if _is_block_key(_key) else 'atomic',
            }
            continue
        _row = _by_sig[_sig]
        _k = str(_key)
        if _k not in _row['ru_or_block_keys']:
            _row['ru_or_block_keys'].append(_k)
            _row['ru_or_block_key'] = ';'.join(_row['ru_or_block_keys'])
        _new_ok = _evd['evidence_type'] == 'read_support'
        _old_ok = _row.get('evidence_type') == 'read_support'
        if not _is_block_key(_key):
            _row['evidence_level'] = 'atomic'
        if _new_ok and not _old_ok:
            _row['support'] = _evd['support']
            _row['evidence_type'] = _evd['evidence_type']
            _row['evidence_reason'] = _evd['evidence_reason']
            _row['inclusion_status'] = _evd['inclusion_status']
            _row['inclusion_reason'] = _evd['inclusion_reason']
            _row['source_event_ids'] = list(_evd['source_event_ids'])
        elif _new_ok and _old_ok:
            if _row['support'] is None or _evd['support'] > _row['support']:
                _row['support'] = _evd['support']
            for _ev in _evd['source_event_ids']:
                if _ev not in _row['source_event_ids']:
                    _row['source_event_ids'].append(_ev)
            if _orig['support'] > (_row.get('original_support') or 0):
                _row['original_support'] = _orig['support']
            for _ev in _orig['event_ids']:
                if _ev not in _row['original_event_ids']:
                    _row['original_event_ids'].append(_ev)
    return [_by_sig[_sig] for _sig in _order]


_S_BREAKPOINT_COLUMNS = [
    'upstream_node', 'upstream_pos', 'downstream_node', 'downstream_pos',
    'ru_or_block_key', 'support', 'support_threshold', 'inclusion_status',
    'inclusion_reason', 'source_event_ids', 'count_unit',
    'evidence_type', 'evidence_reason', 'evidence_level',
    'original_path_id', 'original_support',
    'swapped_original_shared_read_count', 'swapped_original_read_reason',
    'swapped_original_bait_identical', 'swapped_original_bait_reason',
    'equivalence_status', 'equivalence_original_path_id',
    'equivalence_pident', 'equivalence_query_coverage',
    'equivalence_subject_coverage',
]

_CAPTURE_STATUS_COLUMNS = [
    'capture_rate_status', 'capture_rate_reason', 'configuration_capture_rate',
    'n_reliable_edges', 'n_missing_supported_connections', 'support_threshold',
    'support_threshold_ratio', 'graph_median_depth',
    's_count_unit', 's_breakpoint_pair_basis',
    's_audit_status', 's_audit_reason',
]


def _format_capture_rate_for_log(summary):
    """Machine status for logs and HTML notes. Never formats None as 1.000."""
    if not summary:
        return 'N/A'
    ccr = summary.get('configuration_capture_rate', None)
    if isinstance(ccr, bool):
        ccr = None
    if isinstance(ccr, (int, float)):
        return '%.3f' % ccr
    status = summary.get('capture_rate_status')
    reason = summary.get('capture_rate_reason') or ''
    audit_reason = summary.get('s_audit_reason') or ''
    if status:
        parts = [str(status)]
        if reason:
            parts.append(str(reason))
        if audit_reason and audit_reason not in parts:
            parts.append(str(audit_reason))
        return ' '.join(parts)
    if ccr is None:
        return 'UNDETERMINED'
    return str(ccr)


def _write_l4_capture_audit(l4_dir, summary):
    """Write capture-status and |S| position-pair TSVs, including empty tables."""
    os.makedirs(l4_dir, exist_ok=True)
    status_path = os.path.join(l4_dir, 'L4_capture_status.tsv')
    rate = summary.get('configuration_capture_rate', None)
    if isinstance(rate, bool) or rate is None:
        rate_cell = ''
    else:
        rate_cell = rate
    status_row = {
        'capture_rate_status': summary.get('capture_rate_status', ''),
        'capture_rate_reason': summary.get('capture_rate_reason', ''),
        'configuration_capture_rate': rate_cell,
        'n_reliable_edges': summary.get('n_reliable_edges', 0),
        'n_missing_supported_connections': summary.get(
            'n_missing_supported_connections', 0),
        'support_threshold': summary.get('support_threshold', ''),
        'support_threshold_ratio': summary.get('support_threshold_ratio', ''),
        'graph_median_depth': summary.get('graph_median_depth', ''),
        's_count_unit': summary.get('s_count_unit', 'position_pair'),
        's_breakpoint_pair_basis': summary.get(
            's_breakpoint_pair_basis', 'empty'),
        's_audit_status': summary.get('s_audit_status', ''),
        's_audit_reason': summary.get('s_audit_reason', ''),
    }
    with open(status_path, 'w', newline='', encoding='utf-8') as _sf:
        _writer = csv.DictWriter(
            _sf, fieldnames=_CAPTURE_STATUS_COLUMNS, delimiter='\t',
            extrasaction='ignore')
        _writer.writeheader()
        _writer.writerow(status_row)

    pairs_path = os.path.join(l4_dir, 'L4_s_breakpoint_pairs.tsv')
    with open(pairs_path, 'w', newline='', encoding='utf-8') as _pf:
        _writer = csv.DictWriter(
            _pf, fieldnames=_S_BREAKPOINT_COLUMNS, delimiter='\t',
            extrasaction='ignore')
        _writer.writeheader()
        for _row in summary.get('s_breakpoint_pairs') or []:
            _out = dict(_row)
            _events = _out.get('source_event_ids') or []
            if isinstance(_events, (list, tuple)):
                _out['source_event_ids'] = ';'.join(str(x) for x in _events)
            if _out.get('support') is None:
                _out['support'] = ''
            _writer.writerow(_out)
    return status_path, pairs_path


def _collect_missing_supported_pair_nodes(
        recomb_rus, ru_summary, support_threshold, original_index=None,
        explained_junctions=None):
    """fix6.9 §3b.2: endpoint nodes of |S| missing-supported breakpoint pairs.

    Returns (pair_list, endpoint_node_set) where pair_list is a deduplicated list
    of (upstream_node, downstream_node) and endpoint_node_set is the union of
    both endpoints. Used by the §2A node-level CONFIG_OR_JUNCTION_GAP keying so a
    sample's |S| is attributed only to the nodes that actually own a missing
    connection (never broadcast sample-level ``|S|>0`` to every node).

    Endpoints come from the same eligible pairs as the |S| count.
    """
    pairs: List[tuple] = []
    nodes: set = set()
    if not ru_summary:
        return pairs, nodes
    _seen = set()
    for _key, _pair in _iter_recomb_matrix_pairs(recomb_rus, ru_summary):
        if not _pair_eligible_for_s(
                _pair, support_threshold, _key, original_index,
                explained_junctions):
            continue
        _un, _up_pos, _dn_n, _dn_pos = _pair_position_signature(_pair)
        _sig = (_un, _dn_n)
        if _sig in _seen:
            continue
        _seen.add(_sig)
        pairs.append((_un, _dn_n))
        if _un:
            nodes.add(_un)
        if _dn_n:
            nodes.add(_dn_n)
    return pairs, nodes


def _build_l4_diversity_summary(l4_dir: str,
                                node_rows: Optional[List[Dict]] = None,
                                support_threshold: int = 1,
                                split_pts: Optional[dict] = None,
                                ru_summary: Optional[dict] = None,
                                gfa_links: Optional[list] = None,
                                repeat_stats: Optional[dict] = None,
                                no_analyzable_topology: bool = False,
                                skipped_linear: Optional[list] = None,
                                per_node_synthesis: Optional[dict] = None,
                                support_threshold_ratio: float = 0.20,
                                graph_median_depth: Optional[float] = None,
                                gfa_sequences: Optional[dict] = None,
                                data_type: Optional[str] = None,
                                repeat_clusters: Optional[list] = None,
                                boundary_size: int = 3000,
                                equivalence_aligner=None,
                                equivalence_evidence_dir: Optional[str] = None,
                                ) -> Optional[dict]:
    """Build diversity summary with quality confidence from L3 cross-validation.

    fix6.9 T13a/T13b: configuration capture rate = |G| / (|G| + |S|), where
    |G| = GFA junctions the graph built whose spanning bridge-read support
    reaches the same ``support_threshold`` T as |S| (not D1∩D2, not
    PASS_JUNCTION-only). |S| = missing breakpoint position pairs whose swapped
    path and the original path of the same upstream parent both reach T.
    CONFIG_LOSS / ALT_CONFIG remain per-RU observation codes. An RU-wide
    original maximum does not prove a specific pair.
    """
    summary = {
        'n_repeat_units': 0,
        'n_configurations_tested': 0,
        'n_configurations_supported': 0,
        'n_recombination_events': 0,
        'n_misassembly_signals': 0,
        'n_alt_config_signals': 0,
        'n_alternative_configurations': 0,
        'configuration_capture_rate': 1.0,
        'capture_rate_status': 'MEASURED',
        'capture_rate_reason': '',
        's_breakpoint_pairs': [],
        's_count_unit': 'position_pair',
        's_breakpoint_pair_basis': 'empty',
        's_audit_status': 'NOT_APPLICABLE',
        's_audit_reason': '',
        'n_reliable_edges': 0,
        'n_edges_raw': 0,
        'n_missing_supported_connections': 0,
        'support_threshold': support_threshold,
        'support_threshold_ratio': support_threshold_ratio,
        'graph_median_depth': graph_median_depth,
        'diversity_index': 0.0,
        'n_confident_repeat_units': 0,
        'n_tentative_repeat_units': 0,
        'confident_diversity_index': 0.0,
        'quality_caveat': None,
        # fix6.1 (B8): set when the graph has no analyzable (circular/linked)
        # topology after isolated-linear exclusion (e.g. an all-linear genome).
        'no_analyzable_topology': bool(no_analyzable_topology),
        'skipped_linear_components': list(skipped_linear or []),
    }

    # Build Node Quality Map from L3 results (bait-level -> node-level)
    _node_quality: Dict[str, str] = {}
    # fix5 F3: per-node D1 read-support verdict, transparently passed through to
    # each RU copy as a *phenomenon* (no L4 judgement); L5 consumes it for
    # low-support attribution. Severity order: WARN_NO_SUPPORT > WARN_LOW_SUPPORT > PASS.
    _node_support_verdict: Dict[str, str] = {}
    _supp_sev = {'WARN_NO_SUPPORT': 3, 'WARN_LOW_SUPPORT': 2,
                 'PASS_SUPPORT': 1}
    for r in (node_rows or []):
        nid = r.get('node_id', '')
        vs = r.get('verdict_support', '')
        vc = r.get('verdict_continuity', '')
        if r.get('bait_mode') == 'node' and nid and vs:
            if _supp_sev.get(vs, 0) > _supp_sev.get(
                    _node_support_verdict.get(nid, ''), 0):
                _node_support_verdict[nid] = vs
        _is_warn = ('WARN' in vs or 'WARN' in vc or 'FAIL' in vs or 'FAIL' in vc)

        if r.get('bait_mode') == 'node' and nid:
            if _is_warn:
                _node_quality[nid] = 'WARN'
            else:
                _node_quality.setdefault(nid, 'PASS')
        elif r.get('bait_mode') in ('composite', 'path') and _is_warn:
            # D2 WARN: attribute to specific nodes via zero_window_source_nodes
            _zwsn = r.get('zero_window_source_nodes', [])
            if isinstance(_zwsn, str):
                _zwsn = [s.strip() for s in _zwsn.split(',') if s.strip()]
            if _zwsn and 'WARN' in vc:
                for _zn in _zwsn:
                    _node_quality[_zn] = 'WARN'
            # D1 WARN: attribute to hub node if path-level support issue
            if 'WARN' in vs and nid:
                _node_quality.setdefault(nid, 'WARN')

    repeat_clusters_path = os.path.join(l4_dir, 'assess_repeat_clusters.json')
    if not os.path.isfile(repeat_clusters_path):
        repeat_clusters_path = os.path.join(
            l4_dir, 'phase1-4_feature_extraction', 'repeat_clusters.json')
    _ru_node_map: Dict[str, List[str]] = {}
    if os.path.isfile(repeat_clusters_path):
        try:
            with open(repeat_clusters_path) as f:
                rc = json.load(f)
            if isinstance(rc, dict):
                clusters = rc.get('clusters', rc.get('repeat_units', []))
                summary['n_repeat_units'] = len(clusters)
                for cl in clusters:
                    if isinstance(cl, dict):
                        cl_id = cl.get('cluster_id', cl.get('unit_id', ''))
                        nodes = cl.get('nodes', [])
                        _ru_node_map[cl_id] = [n.get('node', n) if isinstance(n, dict) else str(n) for n in nodes]
            elif isinstance(rc, list):
                summary['n_repeat_units'] = len(rc)
                for cl in rc:
                    if isinstance(cl, dict):
                        cl_id = cl.get('cluster_id', cl.get('unit_id', ''))
                        nodes = cl.get('nodes', [])
                        _ru_node_map[cl_id] = [n.get('node', n) if isinstance(n, dict) else str(n) for n in nodes]
        except Exception:
            pass

    # Annotate node annotations JSON for per-node RU quality
    ann_path = os.path.join(l4_dir, 'assess_node_annotations.json')
    if not os.path.isfile(ann_path):
        ann_path = os.path.join(
            l4_dir, 'phase1-4_feature_extraction', 'node_annotations.json')
    if os.path.isfile(ann_path) and not _ru_node_map:
        try:
            with open(ann_path) as f:
                ann_data = json.load(f)
            for nid, anno in ann_data.items():
                for ru in anno.get('repeat_units', []):
                    ru_id = ru.get('unit_id', '') if isinstance(ru, dict) else str(ru)
                    if ru_id:
                        _ru_node_map.setdefault(ru_id, []).append(nid)
        except Exception:
            pass

    # Classify repeat units by node quality
    n_confident = 0
    n_tentative = 0
    for ru_id, ru_nodes in _ru_node_map.items():
        node_quals = [_node_quality.get(n, 'PASS') for n in ru_nodes]
        if all(q == 'PASS' for q in node_quals):
            n_confident += 1
        else:
            n_tentative += 1
    if not _ru_node_map and summary['n_repeat_units'] > 0:
        n_confident = summary['n_repeat_units']
    summary['n_confident_repeat_units'] = n_confident
    summary['n_tentative_repeat_units'] = n_tentative

    validation_path = os.path.join(l4_dir, 'assess_path_validation_summary.tsv')
    if not os.path.isfile(validation_path):
        validation_path = os.path.join(
            l4_dir, 'phase7_path_validation', 'path_validation_summary.tsv')
    _path_rows = None
    if os.path.isfile(validation_path):
        try:
            import csv as _csv_l4
            with open(validation_path) as f:
                reader = _csv_l4.DictReader(f, delimiter='\t')
                rows = list(reader)
            _path_rows = rows
            summary['n_configurations_tested'] = len(rows)
            # rc.3-T2: unified threshold T (was hardcoded _min_sup = 1).
            _min_sup = support_threshold
            supported = sum(1 for r in rows
                            if int(r.get('Support_Count', r.get('support_count', r.get('n_support', 0)))) >= _min_sup)
            summary['n_configurations_supported'] = supported
            if summary['n_configurations_tested'] > 0:
                summary['path_support_rate'] = round(
                    supported / summary['n_configurations_tested'], 4)

            # Per-RU max original/swapped support (RU resolved from Full_Path).
            from collections import defaultdict as _dd_l4
            _ru_orig_max: Dict[str, int] = _dd_l4(int)
            _ru_swap_max: Dict[str, int] = _dd_l4(int)
            _n_orig_supported = 0
            _n_swap_supported = 0
            for r in rows:
                _sup = int(r.get('Support_Count', r.get('support_count', r.get('n_support', 0))))
                _ptype = r.get('Type', r.get('type', 'original')).lower()
                _ru_key = _extract_ru_key(r)
                if 'swap' in _ptype:
                    if _sup >= _min_sup:
                        _n_swap_supported += 1
                    if _sup > _ru_swap_max[_ru_key]:
                        _ru_swap_max[_ru_key] = _sup
                else:
                    if _sup >= _min_sup:
                        _n_orig_supported += 1
                    if _sup > _ru_orig_max[_ru_key]:
                        _ru_orig_max[_ru_key] = _sup

            summary['n_original_supported'] = _n_orig_supported
            summary['n_swapped_supported'] = _n_swap_supported

            # fix5 F2a/A0: four-quadrant calculation retained, but emitting
            # NEUTRAL standardized phenomenon codes (the misassembly *judgement*
            # and downgrade ownership move to L5). U-RU-D single-molecule spanning
            # architecture (98%/90%/10kb) is unchanged.
            #   orig<T & swap>=T  -> ALT_CONFIG   (graph config unsupported, swap
            #                                      supported -> wrong-config suspect)
            #   orig>=T & swap>=T -> CONFIG_LOSS  (graph missed an alternative)
            #   orig>=T & swap<T  -> CONSISTENT   (only graph config supported)
            #   0<max<T           -> LOW_SUPPORT  (region exists, spanning evidence
            #                                      insufficient; aligns L3 WARN_LOW)
            #   max==0            -> ZERO_SUPPORT (aligns L3 WARN_NO_SUPPORT)
            _T = support_threshold
            _alt_config_rus = []
            _config_loss_rus = []
            _consistent_rus = []
            _low_support_rus = []
            _zero_support_rus = []
            for _rk in (set(_ru_orig_max) | set(_ru_swap_max)):
                _o = _ru_orig_max.get(_rk, 0)
                _s = _ru_swap_max.get(_rk, 0)
                if _o < _T and _s >= _T:
                    _alt_config_rus.append(_rk)
                elif _o >= _T and _s >= _T:
                    _config_loss_rus.append(_rk)
                elif _o >= _T and _s < _T:
                    _consistent_rus.append(_rk)
                elif max(_o, _s) > 0:
                    _low_support_rus.append(_rk)
                else:
                    _zero_support_rus.append(_rk)
            # n_misassembly_signals is retained as a backward-compat alias for the
            # ALT_CONFIG count (observability only); it NO LONGER drives the L4
            # grade — see A0 (L5 owns the downgrade).
            summary['n_alt_config_signals'] = len(_alt_config_rus)
            summary['n_misassembly_signals'] = len(_alt_config_rus)
            summary['n_alternative_configurations'] = len(_config_loss_rus)
            summary['alt_config_rus'] = sorted(_alt_config_rus)
            summary['misassembly_rus'] = sorted(_alt_config_rus)  # compat alias
            summary['config_loss_rus'] = sorted(_config_loss_rus)
            summary['low_support_rus'] = sorted(_low_support_rus)
            summary['zero_support_rus'] = sorted(_zero_support_rus)
            summary['unsupported_rus'] = sorted(_low_support_rus + _zero_support_rus)
            summary['n_recombination_events'] = (
                len(_alt_config_rus) + len(_config_loss_rus))

            # fix5 F2a: standardized ru_phenomenon code per RU.
            _cls_map = {}
            for rk in _alt_config_rus:
                _cls_map[rk] = 'ALT_CONFIG'
            for rk in _config_loss_rus:
                _cls_map[rk] = 'CONFIG_LOSS'
            for rk in _consistent_rus:
                _cls_map[rk] = 'CONSISTENT'
            for rk in _low_support_rus:
                _cls_map[rk] = 'LOW_SUPPORT'
            for rk in _zero_support_rus:
                _cls_map[rk] = 'ZERO_SUPPORT'

            # fix6.3 (F3+F6): exclude RUs whose copy nodes traverse unreliable
            # read-support paths from |S|/cr/L4 grade (ASSESS-only; reconstruct unchanged).
            def _ru_copy_support(rk):
                sv = [_node_support_verdict.get(n, '')
                      for n in _ru_node_map.get(rk, [])
                      if _node_support_verdict.get(n, '')]
                return (max(sv, key=lambda v: _supp_sev.get(v, 0))
                        if sv else '')

            def _ru_recomb_reliable(rk):
                # fix6.9 T13b/D7: REMOVE the D1 (node-interior) reliability filter
                # from |S|/capture/L4-grade. |S| now counts every swapped-support
                # >= T CONFIG_LOSS/ALT_CONFIG breakpoint (completeness, same T as
                # |G|); low-support copies are no longer swallowed by L4 — they are
                # surfaced by L5 §2A Tier3 (LOW_SUPPORT_COPY -> REVIEW). Kept as a
                # function (returns True) so downstream 'effective' lists/columns
                # stay structurally intact.
                return True

            _eff_config_loss = [rk for rk in _config_loss_rus
                                if _ru_recomb_reliable(rk)]
            _eff_alt_config = [rk for rk in _alt_config_rus
                               if _ru_recomb_reliable(rk)]
            summary['config_loss_rus_effective'] = sorted(_eff_config_loss)
            summary['n_alternative_configurations_effective'] = len(_eff_config_loss)
            summary['alt_config_rus_effective'] = sorted(_eff_alt_config)
            summary['unreliable_recomb_rus'] = sorted(
                (set(_config_loss_rus) | set(_alt_config_rus))
                - set(_eff_config_loss) - set(_eff_alt_config))

            # Build per-RU path counts
            _ru_orig_count = _dd_l4(int)
            _ru_swap_count = _dd_l4(int)
            _ru_orig_sup_count = _dd_l4(int)
            _ru_swap_sup_count = _dd_l4(int)
            _ru_best_orig_path = {}
            _ru_best_swap_path = {}
            for r in rows:
                _sup = int(r.get('Support_Count', r.get('support_count', r.get('n_support', 0))))
                _ptype = r.get('Type', r.get('type', 'original')).lower()
                _rk = _extract_ru_key(r)
                _path_id = r.get('Path_ID', r.get('path_id', ''))
                _full_path = r.get('Full_Path', r.get('full_path', ''))
                if 'swap' in _ptype:
                    _ru_swap_count[_rk] += 1
                    if _sup >= _min_sup:
                        _ru_swap_sup_count[_rk] += 1
                    if _sup > _ru_best_swap_path.get(_rk, (0, '', ''))[0]:
                        _ru_best_swap_path[_rk] = (_sup, _path_id, _full_path)
                else:
                    _ru_orig_count[_rk] += 1
                    if _sup >= _min_sup:
                        _ru_orig_sup_count[_rk] += 1
                    if _sup > _ru_best_orig_path.get(_rk, (0, '', ''))[0]:
                        _ru_best_orig_path[_rk] = (_sup, _path_id, _full_path)

            # Load repeat_clusters for copy positions
            _ru_copies_info = {}
            if os.path.isfile(repeat_clusters_path):
                try:
                    with open(repeat_clusters_path) as f:
                        rc_data = json.load(f)
                    _clusters = rc_data if isinstance(rc_data, list) else rc_data.get('clusters', rc_data.get('repeat_units', []))
                    for cl in _clusters:
                        if isinstance(cl, dict):
                            cl_id = cl.get('cluster_id', cl.get('unit_id', ''))
                            _regions = cl.get('regions', [])
                            _display_parts = []
                            for reg in _regions:
                                if isinstance(reg, dict):
                                    _display_parts.append(reg.get('display', f"{reg.get('node', '?')}[{reg.get('start', '?')}:{reg.get('end', '?')}]"))
                            _ru_copies_info[cl_id] = {
                                'n_copies': len(_regions) if _regions else len(cl.get('nodes', [])),
                                'copies_display': ', '.join(_display_parts),
                                'consensus_length': cl.get('consensus_length', 0),
                                'repeat_type': cl.get('type', 'unknown'),
                            }
                except Exception:
                    pass

            per_ru_list = []
            for _rk in sorted(set(_ru_orig_max) | set(_ru_swap_max)):
                _cls = _cls_map.get(_rk, 'UNKNOWN')
                _ci = _ru_copies_info.get(_rk, {})
                _node_quals = [_node_quality.get(n, 'PASS') for n in _ru_node_map.get(_rk, [])]
                _confidence = 'Confident' if all(q == 'PASS' for q in _node_quals) else 'Tentative'
                _bo = _ru_best_orig_path.get(_rk, (0, '', ''))
                _bs = _ru_best_swap_path.get(_rk, (0, '', ''))
                # fix5 F3: pass through the worst per-node D1 support verdict of
                # the RU copy nodes as a phenomenon (no judgement here; L5 uses it
                # for low-support attribution).
                _copy_supports = [_node_support_verdict.get(n, '')
                                  for n in _ru_node_map.get(_rk, [])
                                  if _node_support_verdict.get(n, '')]
                _copy_support_status = ''
                if _copy_supports:
                    _copy_support_status = max(
                        _copy_supports, key=lambda v: _supp_sev.get(v, 0))
                _recom_note = ''
                _recommendation = ''
                if _cls == 'CONFIG_LOSS':
                    _recom_note = f'Swapped path supported ({_bs[0]} reads >= threshold {_min_sup}); graph missing alternative configuration.'
                    _recommendation = f'Consider recovering alternative path for {_rk}.'
                elif _cls == 'ALT_CONFIG':
                    _recom_note = f'Graph configuration unsupported (max {_ru_orig_max.get(_rk, 0)} reads < threshold {_min_sup}) but an alternative configuration has {_bs[0]} reads (phenomenon only; see L5 for attribution).'
                    _recommendation = f'{_rk} alternative-configuration phenomenon; L5 attributes (low-support / structural).'
                elif _cls in ('LOW_SUPPORT', 'ZERO_SUPPORT'):
                    _recom_note = f'Neither graph nor alternative configuration reaches the spanning threshold ({_min_sup} reads): {_cls}.'

                _recomb_reliable = _ru_recomb_reliable(_rk)
                _counted_in_cr = (
                    _recomb_reliable and _cls in ('CONFIG_LOSS', 'ALT_CONFIG'))
                _excluded_reason = ''
                if _cls in ('CONFIG_LOSS', 'ALT_CONFIG') and not _recomb_reliable:
                    _excluded_reason = (
                        f'UNRELIABLE_COPY: copy_support={_copy_support_status}')
                    if _confidence == 'Tentative':
                        _excluded_reason += '; detection=Tentative'

                per_ru_list.append({
                    'ru_id': _rk,
                    'consensus_length': _ci.get('consensus_length', 0),
                    'n_copies': _ci.get('n_copies', len(_ru_node_map.get(_rk, []))),
                    'copies_display': _ci.get('copies_display', ''),
                    'repeat_type': _ci.get('repeat_type', 'unknown'),
                    'orig_paths': _ru_orig_count.get(_rk, 0),
                    'orig_supported': _ru_orig_sup_count.get(_rk, 0),
                    'orig_max_support': _ru_orig_max.get(_rk, 0),
                    'swap_paths': _ru_swap_count.get(_rk, 0),
                    'swap_supported': _ru_swap_sup_count.get(_rk, 0),
                    'swap_max_support': _ru_swap_max.get(_rk, 0),
                    'classification': _cls,
                    'ru_phenomenon': _cls,
                    'ru_nodes': sorted(_ru_node_map.get(_rk, [])),
                    'copy_support_status': _copy_support_status,
                    'confidence': _confidence,
                    'has_recombination': _counted_in_cr,
                    'counted_in_capture_rate': _counted_in_cr,
                    'counted_in_S': _counted_in_cr,  # fix6.9 §3b.2 alias
                    'excluded_reason': _excluded_reason,
                    'best_orig_summary': f'{_bo[1]} (support={_bo[0]})' if _bo[0] > 0 else 'none',
                    'best_swap_summary': f'{_bs[1]} (support={_bs[0]})' if _bs[0] > 0 else 'none',
                    'recombination_note': _recom_note,
                    'recommendation': _recommendation,
                })
            summary['per_ru'] = per_ru_list
        except Exception:
            pass

    # |G| (built junctions with spanning support >= T; fix6.9 T13a/D6) and |S|
    # (missing-but-supported connections): configuration_capture_rate =
    # |G| / (|G| + |S|).
    # rc.3-P0.2 (|S| precision): |S| = number of recombination breakpoint PAIRS
    # the graph fails to capture (= links that should be added), counted from
    # ru_summary[ru]['paired_split_matrix'] over the recombinant RUs and
    # deduplicated by (upstream_node, upstream_pos, downstream_node,
    # downstream_pos). A single RU may mediate multiple recombinations, so the
    # legacy "1 per RU" count under-reported |S|; the breakpoint-pair count is
    # the precise number of connections to add (no actual grafting needed).
    # MISASSEMBLY and CONFIG_LOSS junctions are recombinant connections absent
    # from the graph, so S ∩ G = ∅ by construction (G = existing GFA links).
    _g_set, _vocab, _n_jct_pass, _n_jct_warn = _compute_reliable_edges(
        per_node_synthesis, gfa_links, support_threshold)
    summary['n_edges_raw'] = len(_vocab)
    summary['n_reliable_edges'] = len(_g_set)
    # fix6.9 T13a: junction reliability axis (independent of capture_rate).
    summary['n_junctions_pass'] = _n_jct_pass
    summary['n_junctions_warn'] = _n_jct_warn
    _abs_G = len(_g_set)

    if 'config_loss_rus_effective' in summary:
        _recomb_rus = (summary.get('alt_config_rus_effective', [])
                       + summary.get('config_loss_rus_effective', []))
    else:
        _recomb_rus = (summary.get('misassembly_rus', [])
                       + summary.get('config_loss_rus', []))
    # Path-table index is the original-side proof. It is None only when no
    # path table was loaded; a loaded table with no matching parent is an
    # empty dict and does not fall through to a pair-stamped support value.
    _original_by_event = (
        _build_original_event_index(_path_rows)
        if _path_rows is not None else None)
    _raw_S_signatures = _raw_breakpoint_signature_count(_recomb_rus, ru_summary)
    _abs_S_pairs = _count_recombination_breakpoint_pairs(
        _recomb_rus, ru_summary, support_threshold, _original_by_event, _g_set)
    # fix6.9 §3b.2: expose |S| breakpoint-pair endpoint nodes for the §2A
    # node-level CONFIG_OR_JUNCTION_GAP keying (no sample-level |S|>0 broadcast).
    _s_pairs, _s_pair_nodes = _collect_missing_supported_pair_nodes(
        _recomb_rus, ru_summary, support_threshold, _original_by_event, _g_set)
    summary['missing_supported_pairs'] = [
        [str(_u or ''), str(_d or '')] for (_u, _d) in _s_pairs]
    summary['missing_supported_pair_nodes'] = sorted(
        n for n in _s_pair_nodes if n)
    # Per-RU CONFIG_LOSS/ALT_CONFIG counts are diagnostic only. They do not
    # enter |G| or |S|, and ALT_CONFIG alone does not make the audit incomplete.
    if 'config_loss_rus_effective' in summary:
        _abs_S_ru = (len(summary.get('alt_config_rus_effective', []))
                     + summary.get('n_alternative_configurations_effective', 0))
    else:
        _abs_S_ru = (summary['n_misassembly_signals']
                     + summary['n_alternative_configurations'])
    _abs_S = _abs_S_pairs
    summary['n_missing_supported_connections'] = _abs_S
    summary['n_missing_connections_per_ru'] = _abs_S_ru
    summary['n_missing_connections_breakpoint_pairs'] = _abs_S_pairs
    summary['s_breakpoint_pairs'] = _collect_s_breakpoint_audit(
        _recomb_rus, ru_summary, support_threshold, _original_by_event, _g_set)
    summary['s_count_unit'] = 'position_pair'
    _audit_rows = summary['s_breakpoint_pairs']
    _exclusions = []
    _gaps = []
    _atomic_pair_count = 0
    _included_sigs = []
    for _key, _pair in _iter_recomb_matrix_pairs(_recomb_rus, ru_summary):
        _atomic_pair_count += 1
        _rejection, _ctx = _assess_pair_for_s(
            _pair, support_threshold, _key, _original_by_event, _g_set)
        if _rejection is None:
            _included_sigs.append(_pair_position_signature(_pair))
            continue
        if _rejection in _INCOMPLETE_PAIR_REASONS:
            if _rejection not in _gaps:
                _gaps.append(_rejection)
        elif _rejection not in ('NORMALIZATION_ONLY', 'normalization_instruction'):
            if _rejection not in _exclusions:
                _exclusions.append(_rejection)
    if len(_included_sigs) > len(set(_included_sigs)):
        if 'ATOMIC_PAIR_DUPLICATE' not in _exclusions:
            _exclusions.append('ATOMIC_PAIR_DUPLICATE')
    _config_loss = set(
        summary.get('config_loss_rus_effective')
        or summary.get('config_loss_rus')
        or [])
    if _atomic_pair_count == 0 and _config_loss:
        _matrix_missing = True
        for _ru in _config_loss:
            _rec = (ru_summary or {}).get(_ru) or {}
            if _rec.get('paired_split_matrix'):
                _matrix_missing = False
                break
        if _matrix_missing and 'BREAKPOINT_COORDINATE_MISSING' not in _gaps:
            _block_has_coordinates = False
            for _rec in (ru_summary or {}).values():
                if _rec.get('level') != 'block':
                    continue
                for _pair in _rec.get('paired_split_matrix') or []:
                    if _is_normalization_instruction(_pair):
                        continue
                    if _pair_geometry_issue(_pair) is None:
                        _block_has_coordinates = True
                        break
            # A block with real coordinates is assessed as its own pair, so the
            # empty atomic matrix is not also a missing-coordinate audit gap.
            if not _block_has_coordinates:
                _gaps.append('BREAKPOINT_COORDINATE_MISSING')
    _before_s, _collapsed_s, _eq_gaps, _aligner_meta = _apply_bait_equivalence(
        summary.get('s_breakpoint_pairs'), l4_dir, data_type, gfa_sequences,
        repeat_clusters, boundary_size, aligner=equivalence_aligner,
        evidence_dir=equivalence_evidence_dir)
    summary['n_s_before_equivalence_collapse'] = _before_s
    summary['n_equivalence_collapsed'] = _collapsed_s
    if _aligner_meta:
        summary['bait_equivalence_aligner'] = _aligner_meta
    _included_rows = [
        _row for _row in (summary.get('s_breakpoint_pairs') or [])
        if _row.get('inclusion_status') == 'included']
    _abs_S_pairs = len(_included_rows)
    _abs_S = _abs_S_pairs
    summary['n_missing_supported_connections'] = _abs_S
    summary['n_missing_connections_breakpoint_pairs'] = _abs_S_pairs
    summary['missing_supported_pairs'] = [
        [str(_row.get('upstream_node') or ''), str(_row.get('downstream_node') or '')]
        for _row in _included_rows]
    summary['missing_supported_pair_nodes'] = sorted({
        str(_token) for _row in _included_rows
        for _token in (_row.get('upstream_node'), _row.get('downstream_node'))
        if _token
    })
    for _gap in _eq_gaps:
        if _gap not in _gaps:
            _gaps.append(_gap)
    if _collapsed_s and 'SWAPPED_BAIT_EQUIVALENT_TO_ORIGINAL' not in _exclusions:
        _exclusions.append('SWAPPED_BAIT_EQUIVALENT_TO_ORIGINAL')
    _included_block_keys = set()
    for _row in _included_rows:
        for _key in str(_row.get('ru_or_block_key') or '').split(';'):
            if _is_block_key(_key):
                _included_block_keys.add(_key)
    for _key, _rec in (ru_summary or {}).items():
        if not _rec:
            continue
        if _rec.get('level') != 'block' and not _is_block_key(_key):
            continue
        if str(_key) in _included_block_keys:
            continue
        _own_unresolved = False
        for _pair in _rec.get('paired_split_matrix') or []:
            _rejection, _ctx = _assess_pair_for_s(
                _pair, support_threshold, _key, _original_by_event, _g_set)
            if _rejection == 'INCOMPLETE_BLOCK_BREAKPOINT_UNRESOLVED':
                _own_unresolved = True
                break
        if _own_unresolved:
            continue
        if _rec.get('path_supported') or _rec.get('paired_split_matrix'):
            if 'BLOCK_NO_NOVEL_BREAKPOINT' not in _exclusions:
                _exclusions.append('BLOCK_NO_NOVEL_BREAKPOINT')
    if _abs_S_pairs > 0 and len(_included_rows) != _abs_S_pairs:
        if 'BREAKPOINT_PAIR_COUNT_MISMATCH' not in _gaps:
            _gaps.append('BREAKPOINT_PAIR_COUNT_MISMATCH')
    summary['s_exclusion_reasons'] = _exclusions
    if _gaps:
        summary['s_breakpoint_pair_basis'] = (
            'paired_split_matrix' if _abs_S_pairs > 0
            else 'no_eligible_position_pair')
        summary['s_audit_status'] = 'INCOMPLETE'
        summary['s_audit_reason'] = ';'.join(_gaps)
    elif _abs_S_pairs > 0:
        summary['s_breakpoint_pair_basis'] = 'paired_split_matrix'
        summary['s_audit_status'] = 'COMPLETE'
        summary['s_audit_reason'] = ''
    elif _atomic_pair_count > 0 or _raw_S_signatures > 0 or _exclusions:
        summary['s_breakpoint_pair_basis'] = 'no_eligible_position_pair'
        summary['s_audit_status'] = 'COMPLETE'
        summary['s_audit_reason'] = ''
    else:
        summary['s_breakpoint_pair_basis'] = 'empty'
        summary['s_audit_status'] = 'NOT_APPLICABLE'
        summary['s_audit_reason'] = ''
    _audit_incomplete = summary['s_audit_status'] == 'INCOMPLETE'
    if no_analyzable_topology:
        # fix6.1 (A3/B8): no analyzable (circular/linked) topology -> capture rate
        # is undefined, report 'N/A' instead of a misleading 0.0/1.0.
        # P2 L-A8b keeps this distinct from an analyzable empty denominator.
        _capture = 'N/A'
        summary['capture_rate_status'] = 'N/A'
        summary['capture_rate_reason'] = 'NO_ANALYZABLE_TOPOLOGY'
    elif _audit_incomplete:
        # Position pairs that enter |S| are not auditable. Keep the integer
        # only as a diagnostic and do not emit a manuscript capture rate.
        _capture = None
        summary['capture_rate_status'] = 'UNDETERMINED'
        summary['capture_rate_reason'] = 'S_BREAKPOINT_AUDIT_INCOMPLETE'
    elif _abs_G + _abs_S > 0:
        _capture = round(_abs_G / (_abs_G + _abs_S), 4)
        summary['capture_rate_status'] = 'MEASURED'
        summary['capture_rate_reason'] = ''
    else:
        # P2 L-A8b: analyzable graph with |G|+|S|=0 is not complete capture.
        _capture = None
        summary['capture_rate_status'] = 'UNDETERMINED'
        summary['capture_rate_reason'] = 'EMPTY_DENOMINATOR'
    summary['configuration_capture_rate'] = _capture
    # internal compat key; non-numeric states stay non-numeric
    summary['diversity_index'] = _capture

    # Confident diversity index. Skip when the rate is not a number so N/A
    # and UNDETERMINED cannot be multiplied.
    total_ru = summary['n_repeat_units']
    _div = summary.get('diversity_index')
    if isinstance(_div, bool) or not isinstance(_div, (int, float)):
        summary['confident_diversity_index'] = None
    elif total_ru > 0 and n_confident > 0 and summary.get('path_support_rate', 0) > 0:
        confident_ratio = n_confident / total_ru
        summary['confident_diversity_index'] = round(
            _div * confident_ratio, 4)
    if total_ru > 0 and n_tentative / total_ru > 0.5:
        summary['quality_caveat'] = (
            f"Warning: {n_tentative}/{total_ru} repeat units are located on nodes with "
            "quality issues (WARN/FAIL). Diversity metrics may not accurately reflect "
            "true configuration diversity."
        )

    # rc.3-P1 (panel reorder): repeat identification breakdown for the report's
    # "1. Repeat identification" section (mirrors the Phase 1-5 statistics log).
    if repeat_stats:
        summary['n_intra_node_repeats'] = repeat_stats.get('intra_node_repeats')
        summary['n_inter_node_repeats'] = repeat_stats.get('inter_node_repeats')
        summary['n_mixed_repeats'] = repeat_stats.get('mixed_repeats')
        _len_dist = repeat_stats.get('length_distribution', {}) or {}
        _len_stat = _len_dist.get('statistics', {}) or {}
        if _len_stat:
            summary['repeat_median_length'] = _len_stat.get('median')
            summary['repeat_max_length'] = _len_stat.get('max')

    _unassessable = _collect_unassessable_repeat_units(
        ru_summary, support_threshold, l4_dir)
    summary['n_repeat_units_unassessable'] = len(_unassessable)
    summary['unassessable_repeat_units'] = _unassessable
    _annotate_breakpoint_distinguishability(summary.get('s_breakpoint_pairs'), l4_dir)
    return summary if summary['n_repeat_units'] > 0 else None


def _load_path_read_ids(l4_dir):
    """Full read lists from the unified state. The Phase 7 TSV column is truncated."""
    if not l4_dir:
        return None
    candidates = [
        os.path.join(l4_dir, 'phase8_final_output', 'final_unified_state.json'),
        os.path.join(l4_dir, 'assess_final_unified_state.json'),
    ]
    found = None
    for path in candidates:
        if not os.path.isfile(path):
            continue
        try:
            with open(path, encoding='utf-8') as handle:
                data = json.load(handle)
        except (OSError, ValueError):
            continue
        found = {} if found is None else found
        for pid, rec in (data.get('paths') or {}).items():
            validation = (rec or {}).get('validation') or {}
            raw = validation.get('read_ids')
            if isinstance(raw, list):
                found[str(pid)] = [str(item) for item in raw if item not in (None, '')]
    return found


def _load_bait_sequences(l4_dir):
    """Reuse Phase 7 bait FASTA. Do not rebuild bait sequence from path text."""
    if not l4_dir:
        return None
    folders = [l4_dir, os.path.join(l4_dir, 'phase7_path_validation')]
    paths = []
    for folder in folders:
        if not os.path.isdir(folder):
            continue
        for name in os.listdir(folder):
            if name.endswith('.fasta') and 'bait' in name:
                paths.append(os.path.join(folder, name))
    if not paths:
        return None
    sequences = {}
    for path in paths:
        current = None
        chunks = []
        try:
            handle = open(path, encoding='utf-8')
        except OSError:
            continue
        with handle:
            for line in handle:
                text = line.strip()
                if not text:
                    continue
                if text.startswith('>'):
                    if current:
                        sequences.setdefault(current, ''.join(chunks))
                    header = text[1:].split()[0]
                    match = re.match(r'(path_\d+)', header)
                    current = match.group(1) if match else header
                    chunks = []
                else:
                    chunks.append(text)
            if current:
                sequences.setdefault(current, ''.join(chunks))
    return sequences


def _shared_read_count(swapped_ids, original_ids, read_index):
    if read_index is None:
        return 'NA', 'READ_LIST_UNAVAILABLE'
    swapped = set()
    original = set()
    for pid in swapped_ids:
        reads = read_index.get(str(pid))
        if reads is None:
            return 'NA', 'READ_LIST_UNAVAILABLE'
        swapped.update(reads)
    for pid in original_ids:
        reads = read_index.get(str(pid))
        if reads is None:
            return 'NA', 'READ_LIST_UNAVAILABLE'
        original.update(reads)
    return str(len(swapped & original)), ''


def _bait_identity(swapped_ids, original_ids, sequences):
    if sequences is None:
        return 'NA', 'BAIT_SEQUENCE_UNAVAILABLE'
    compared = False
    identical = True
    for swapped in swapped_ids:
        for original in original_ids:
            left = sequences.get(str(swapped))
            right = sequences.get(str(original))
            if left is None or right is None:
                continue
            compared = True
            if left != right:
                identical = False
    if not compared:
        return 'NA', 'BAIT_SEQUENCE_UNAVAILABLE'
    return ('true' if identical else 'false'), ''


def _pident_threshold_for(data_type):
    """Phase 7 identity gate. HiFi 98, CLR 95, ONT 93. The constants stay put."""
    from .node_continuity import DEFAULT_MIN_PIDENT, PIDENT_BY_DATA_TYPE
    key = str(data_type or 'hifi').strip().lower()
    return float(PIDENT_BY_DATA_TYPE.get(key, DEFAULT_MIN_PIDENT))


def _revcomp_dna(seq):
    table = str.maketrans('ACGTNacgtn', 'TGCANTGCAN')
    return seq.translate(table)[::-1]


# asm20 reports alignments out to about 5% divergence, which covers the HiFi
# 98% gate. The preset does not decide equivalence; the PAF identity column does.
_MINIMAP2_PRESET = 'asm20'
_MINIMAP2_COMMAND_TEMPLATE = (
    'minimap2 -c -x asm20 --secondary=no <original.fa> <swapped.fa>')
_ALIGNER_UNAVAILABLE = 'BAIT_EQUIVALENCE_ALIGNER_UNAVAILABLE'
_ALIGNER_FAILED = 'BAIT_EQUIVALENCE_ALIGNER_FAILED'


def _write_one_fasta(path, name, sequence):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as handle:
        handle.write('>%s\n%s\n' % (name, sequence or ''))


def _paf_primary_records(paf_text):
    """Primary PAF rows (``tp:A:P``). Other rows are not a judgment."""
    records = []
    for line in (paf_text or '').splitlines():
        if not line or line.startswith('#'):
            continue
        parts = line.split('\t')
        if len(parts) < 12:
            continue
        tags = {}
        for tag in parts[12:]:
            bits = tag.split(':', 2)
            if len(bits) == 3:
                tags[bits[0]] = bits[2]
        if tags.get('tp') != 'P':
            continue
        try:
            qlen = int(parts[1])
            qstart = int(parts[2])
            qend = int(parts[3])
            tlen = int(parts[6])
            tstart = int(parts[7])
            tend = int(parts[8])
            matches = int(parts[9])
            block = int(parts[10])
        except ValueError:
            continue
        if qlen <= 0 or tlen <= 0 or block <= 0:
            continue
        records.append({
            'strand': parts[4],
            'pident': 100.0 * matches / float(block),
            'query_coverage': (qend - qstart) / float(qlen),
            'subject_coverage': (tend - tstart) / float(tlen),
        })
    return records


def _judgment_from_paf(paf_text, min_pident, min_coverage):
    """One primary record must clear identity and both coverages.

    A split alignment whose pieces each fall short of 90% stays in |S|.
    An empty PAF is a completed comparison with no equivalence, not an
    aligner failure.
    """
    chosen = None
    passed = False
    for record in _paf_primary_records(paf_text):
        record_pass = (
            record['pident'] >= min_pident
            and record['query_coverage'] >= min_coverage
            and record['subject_coverage'] >= min_coverage)
        if record_pass:
            if not passed or record['pident'] > chosen['pident']:
                chosen = record
                passed = True
        elif not passed and (
                chosen is None or record['pident'] > chosen['pident']):
            chosen = record
    if chosen is None:
        return {
            'passed': False,
            'aligner_failed': False,
            'reason': '',
            'pident': '',
            'query_coverage': '',
            'subject_coverage': '',
            'strand': '',
        }
    return {
        'passed': passed,
        'aligner_failed': False,
        'reason': '',
        'pident': round(chosen['pident'], 4),
        'query_coverage': round(chosen['query_coverage'], 4),
        'subject_coverage': round(chosen['subject_coverage'], 4),
        'strand': chosen['strand'],
    }


def _minimap2_version(executable):
    try:
        proc = subprocess.run(
            [executable, '--version'],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True, timeout=30)
    except (OSError, subprocess.TimeoutExpired):
        return ''
    text = (proc.stdout or proc.stderr or '').strip().splitlines()
    return text[0] if text else ''


def _minimap2_align(original_seq, swapped_seq, evidence_dir=None, executable=None):
    """Run ``minimap2 -c -x asm20 --secondary=no`` and return its PAF.

    ``original.fa`` is the target. ``swapped.fa`` is the query. minimap2
    reports the reverse strand itself. A missing binary or a non-zero exit
    is not a sequence judgment.
    """
    exe = executable if executable else shutil.which('minimap2')
    base = {
        'name': 'minimap2',
        'version': '',
        'preset': _MINIMAP2_PRESET,
        'command': '',
        'elapsed_seconds': '',
        'paf': '',
    }
    if not exe or not os.path.isfile(exe):
        base['ok'] = False
        base['reason'] = _ALIGNER_UNAVAILABLE
        return base
    base['version'] = _minimap2_version(exe)
    cleanup = None
    work = evidence_dir
    if not work:
        work = tempfile.mkdtemp(prefix='bait_eq_')
        cleanup = work
    original_fa = os.path.join(work, 'original.fa')
    swapped_fa = os.path.join(work, 'swapped.fa')
    if not os.path.isfile(original_fa):
        _write_one_fasta(original_fa, 'original', original_seq)
    if not os.path.isfile(swapped_fa):
        _write_one_fasta(swapped_fa, 'swapped', swapped_seq)
    command = [
        exe, '-c', '-x', _MINIMAP2_PRESET, '--secondary=no',
        original_fa, swapped_fa,
    ]
    base['command'] = ' '.join(command)
    started = time.perf_counter()
    try:
        proc = subprocess.run(
            command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True, timeout=120)
    except (OSError, subprocess.TimeoutExpired) as exc:
        base['ok'] = False
        base['reason'] = _ALIGNER_FAILED
        base['elapsed_seconds'] = round(time.perf_counter() - started, 4)
        base['error'] = str(exc)
        return base
    finally:
        if cleanup:
            shutil.rmtree(cleanup, ignore_errors=True)
    base['elapsed_seconds'] = round(time.perf_counter() - started, 4)
    base['paf'] = proc.stdout or ''
    if proc.returncode != 0:
        base['ok'] = False
        base['reason'] = _ALIGNER_FAILED
        base['error'] = (proc.stderr or '')[:500]
        return base
    base['ok'] = True
    base['reason'] = ''
    return base


def _bait_equivalence(swapped_seq, original_seq, min_pident, min_coverage,
                      aligner=None, evidence_dir=None):
    """Judge one swapped bait against one original bait.

    The default aligner is minimap2. Tests may pass a callable with the
    same return shape. The identity and coverage gates are unchanged.
    """
    if evidence_dir:
        os.makedirs(evidence_dir, exist_ok=True)
        _write_one_fasta(
            os.path.join(evidence_dir, 'original.fa'), 'original', original_seq)
        _write_one_fasta(
            os.path.join(evidence_dir, 'swapped.fa'), 'swapped', swapped_seq)
    runner = aligner or _minimap2_align
    outcome = runner(original_seq, swapped_seq, evidence_dir)
    if not isinstance(outcome, dict):
        outcome = {'ok': False, 'reason': _ALIGNER_FAILED, 'paf': ''}
    if evidence_dir and outcome.get('paf') is not None:
        paf_path = os.path.join(evidence_dir, 'alignment.paf')
        with open(paf_path, 'w', encoding='utf-8', newline='\n') as handle:
            handle.write(outcome.get('paf') or '')
            if outcome.get('paf') and not str(outcome.get('paf')).endswith('\n'):
                handle.write('\n')
    if not outcome.get('ok'):
        return {
            'passed': False,
            'aligner_failed': True,
            'reason': outcome.get('reason') or _ALIGNER_FAILED,
            'pident': '',
            'query_coverage': '',
            'subject_coverage': '',
            'strand': '',
            'aligner': outcome,
        }
    judgment = _judgment_from_paf(
        outcome.get('paf') or '', min_pident, min_coverage)
    judgment['aligner'] = outcome
    return judgment


def _phase7_detail_paths(l4_dir):
    if not l4_dir:
        return {}
    path = os.path.join(l4_dir, 'phase7_path_validation', 'path_validation_details.json')
    if not os.path.isfile(path):
        return {}
    try:
        with open(path, encoding='utf-8') as handle:
            payload = json.load(handle)
    except (OSError, ValueError):
        return {}
    paths = payload.get('paths') if isinstance(payload, dict) else None
    return paths if isinstance(paths, dict) else {}


def _load_repeat_cluster_list(l4_dir, provided):
    if provided:
        clusters = list(provided)
    else:
        clusters = []
        if l4_dir:
            path = os.path.join(l4_dir, 'assess_repeat_clusters.json')
            if os.path.isfile(path):
                try:
                    with open(path, encoding='utf-8') as handle:
                        payload = json.load(handle)
                except (OSError, ValueError):
                    payload = []
                if isinstance(payload, list):
                    clusters = payload
                elif isinstance(payload, dict):
                    clusters = payload.get('clusters') or payload.get('repeat_units') or []
    normalized = []
    for cluster in clusters or []:
        if not isinstance(cluster, dict):
            continue
        item = dict(cluster)
        if not item.get('unit_id'):
            item['unit_id'] = item.get('cluster_id') or item.get('ru_id') or ''
        normalized.append(item)
    return normalized


def _path_dict_for_bait_builder(detail):
    """Fill the fields ``construct_syntenic_full_bait`` already reads.

    The Phase 7 composition is U_ext + N_IU + unit + N_ID + D_ext. Parsing
    the saved full-path string only recovers those lengths and node names.
    """
    text = ''
    metadata = detail.get('metadata') or {}
    if isinstance(metadata, dict):
        text = metadata.get('full_path_str') or ''
    structure = detail.get('structure') or {}
    units = list(structure.get('units') or [])
    bracket = re.search(r'\[(RU\d+(?:\s*->\s*RU\d+)+)\]', text or '')
    if bracket:
        units = [part.strip() for part in bracket.group(1).split('->')]
    elif not units:
        single = re.search(r'->\s*(RU\d+)\s*->', text or '')
        if single:
            units = [single.group(1)]
    iu = re.search(r'(edge_\d+)([+-])\.N_IU\[(\d+)bp\]', text or '')
    idm = re.search(r'(edge_\d+)([+-])\.N_ID\[(\d+)bp\]', text or '')
    upstream = re.search(r'U\((edge_\d+)([+-])', text or '')
    downstream_section = re.search(r'D\(([^)]*)\)', text or '')
    downstream_edges = []
    if downstream_section:
        downstream_edges = re.findall(r'(edge_\d+)([+-])', downstream_section.group(1))
    path = {
        'type': 'block_path',
        'path_id': detail.get('path_id'),
        'unit_sequence': units,
        'physical_locations': (detail.get('block_structure') or {}).get(
            'physical_locations') or [],
    }
    if upstream:
        path['upstream_node'] = upstream.group(1)
        path['upstream_orient'] = upstream.group(2)
    elif structure.get('upstream_node'):
        path['upstream_node'] = structure.get('upstream_node')
        path['upstream_orient'] = structure.get('upstream_orient') or '+'
    if downstream_edges:
        path['downstream_node'] = downstream_edges[-1][0]
        path['downstream_orient'] = downstream_edges[-1][1]
    elif structure.get('downstream_node'):
        path['downstream_node'] = structure.get('downstream_node')
        path['downstream_orient'] = structure.get('downstream_orient') or '+'
    if iu:
        path['U_source_node'] = iu.group(1)
        path['U_source_orient'] = iu.group(2)
        path['U_source_N_IU_len'] = int(iu.group(3))
    if idm:
        path['D_source_node'] = idm.group(1)
        path['D_source_orient'] = idm.group(2)
        path['D_source_N_ID_len'] = int(idm.group(3))
    return path


def _reconstruct_missing_baits(l4_dir, missing_ids, gfa_sequences, repeat_clusters,
                               boundary_size):
    """Rebuild only the baits Phase 7 did not leave in a FASTA.

    Uses ``construct_syntenic_full_bait`` / ``construct_full_bait_unified``.
    No second bait grammar is introduced.
    """
    if not missing_ids or not gfa_sequences:
        return {}
    from ..reconstruct_modules.path_validator import (
        construct_full_bait_unified,
        construct_syntenic_full_bait,
    )
    details = _phase7_detail_paths(l4_dir)
    clusters = _load_repeat_cluster_list(l4_dir, repeat_clusters)
    rebuilt = {}
    for pid in missing_ids:
        detail = details.get(pid)
        if not isinstance(detail, dict):
            continue
        path = _path_dict_for_bait_builder(detail)
        try:
            if path.get('U_source_N_IU_len') or path.get('D_source_N_ID_len') or (
                    len(path.get('unit_sequence') or []) > 1):
                sequence, _meta = construct_syntenic_full_bait(
                    path, gfa_sequences, clusters, boundary_size)
            else:
                sequence, _meta = construct_full_bait_unified(
                    path, gfa_sequences, clusters, boundary_size)
        except Exception:
            continue
        if sequence:
            rebuilt[str(pid)] = sequence
    return rebuilt


def _bait_sequences_for_ids(l4_dir, path_ids, gfa_sequences, repeat_clusters,
                            boundary_size):
    loaded = _load_bait_sequences(l4_dir) or {}
    missing = [pid for pid in path_ids if pid and pid not in loaded]
    if missing:
        loaded.update(_reconstruct_missing_baits(
            l4_dir, missing, gfa_sequences, repeat_clusters, boundary_size))
    return loaded


def _safe_evidence_token(text):
    return re.sub(r'[^A-Za-z0-9_.+-]+', '_', str(text or 'na'))[:80]


def _metric_sort_key(metrics):
    try:
        return float(metrics.get('pident'))
    except (TypeError, ValueError):
        return -1.0


def _mark_equivalence_unresolved(row, reason):
    row['inclusion_status'] = 'included_audit_incomplete'
    row['inclusion_reason'] = reason
    row['equivalence_status'] = reason
    row['equivalence_original_path_id'] = ''
    row['equivalence_pident'] = ''
    row['equivalence_query_coverage'] = ''
    row['equivalence_subject_coverage'] = ''


def _apply_bait_equivalence(pairs, l4_dir, data_type, gfa_sequences,
                            repeat_clusters, boundary_size, aligner=None,
                            evidence_dir=None):
    """Fold eligible pairs whose swapped bait matches a qualified original.

    This runs after the seven eligibility rules. It does not look at read IDs.
    A missing bait, or a minimap2 binary that is missing or fails, is neither
    equivalent nor different: the audit stays open. Samples with no eligible
    pair never call the aligner.
    """
    from ..reconstruct_modules.path_validator import MIN_COVERAGE_RATIO
    rows = list(pairs or [])
    pending = [row for row in rows if row.get('inclusion_status') == 'included']
    before = len(pending)
    if not pending:
        return before, 0, [], None
    min_pident = _pident_threshold_for(data_type)
    wanted = []
    for row in pending:
        wanted.extend(_id_list(row.get('source_event_ids')))
        wanted.extend(_id_list(row.get('original_event_ids')))
    sequences = _bait_sequences_for_ids(
        l4_dir, wanted, gfa_sequences, repeat_clusters, boundary_size)
    root = evidence_dir or (
        os.path.join(l4_dir, 's_pair_bait_equivalence') if l4_dir else None)
    collapsed = 0
    gaps = []
    comparisons = []
    aligner_name = 'minimap2'
    aligner_version = ''
    for index, row in enumerate(pending, start=1):
        swapped_ids = _id_list(row.get('source_event_ids'))
        original_ids = _id_list(row.get('original_event_ids'))
        comparable = False
        best_pass = None
        best_fail = None
        aligner_reason = ''
        for swapped_id in swapped_ids:
            swapped_seq = sequences.get(swapped_id)
            if not swapped_seq:
                continue
            for original_id in original_ids:
                original_seq = sequences.get(original_id)
                if not original_seq:
                    continue
                comparable = True
                pair_dir = None
                if root:
                    pair_dir = os.path.join(
                        root, '%03d_%s_vs_%s' % (
                            index,
                            _safe_evidence_token(swapped_id),
                            _safe_evidence_token(original_id)))
                metrics = _bait_equivalence(
                    swapped_seq, original_seq, min_pident, MIN_COVERAGE_RATIO,
                    aligner=aligner, evidence_dir=pair_dir)
                info = metrics.get('aligner') or {}
                if info.get('name'):
                    aligner_name = info.get('name')
                if info.get('version'):
                    aligner_version = info.get('version')
                comparisons.append({
                    'pair_index': index,
                    'swapped_path_id': swapped_id,
                    'original_path_id': original_id,
                    'command': info.get('command') or '',
                    'elapsed_seconds': info.get('elapsed_seconds', ''),
                    'reason': info.get('reason') or metrics.get('reason') or '',
                    'pident': metrics.get('pident', ''),
                    'query_coverage': metrics.get('query_coverage', ''),
                    'subject_coverage': metrics.get('subject_coverage', ''),
                    'strand': metrics.get('strand', ''),
                    'evidence_dir': pair_dir or '',
                })
                if metrics.get('aligner_failed'):
                    aligner_reason = metrics.get('reason') or _ALIGNER_FAILED
                    continue
                metrics['original_path_id'] = original_id
                if metrics.get('passed'):
                    if best_pass is None or _metric_sort_key(metrics) > _metric_sort_key(best_pass):
                        best_pass = metrics
                elif best_fail is None or _metric_sort_key(metrics) > _metric_sort_key(best_fail):
                    best_fail = metrics
        if not comparable:
            if 'BAIT_SEQUENCE_UNAVAILABLE' not in gaps:
                gaps.append('BAIT_SEQUENCE_UNAVAILABLE')
            _mark_equivalence_unresolved(row, 'BAIT_SEQUENCE_UNAVAILABLE')
            continue
        if best_pass is not None:
            collapsed += 1
            row['inclusion_status'] = 'excluded'
            row['inclusion_reason'] = 'SWAPPED_BAIT_EQUIVALENT_TO_ORIGINAL'
            row['equivalence_status'] = 'equivalent'
            row['equivalence_original_path_id'] = best_pass['original_path_id']
            row['equivalence_pident'] = best_pass['pident']
            row['equivalence_query_coverage'] = best_pass['query_coverage']
            row['equivalence_subject_coverage'] = best_pass['subject_coverage']
            continue
        if aligner_reason:
            if aligner_reason not in gaps:
                gaps.append(aligner_reason)
            _mark_equivalence_unresolved(row, aligner_reason)
            continue
        chosen = best_fail or {}
        row['equivalence_status'] = 'not_equivalent'
        row['equivalence_original_path_id'] = chosen.get('original_path_id', '')
        row['equivalence_pident'] = chosen.get('pident', '')
        row['equivalence_query_coverage'] = chosen.get('query_coverage', '')
        row['equivalence_subject_coverage'] = chosen.get('subject_coverage', '')
    meta = None
    if comparisons or any(
            gap in gaps for gap in (_ALIGNER_UNAVAILABLE, _ALIGNER_FAILED)):
        meta = {
            'name': aligner_name,
            'version': aligner_version,
            'preset': _MINIMAP2_PRESET,
            'command_template': _MINIMAP2_COMMAND_TEMPLATE,
            'commands': [item['command'] for item in comparisons if item.get('command')],
            'elapsed_seconds': [
                item['elapsed_seconds'] for item in comparisons
                if item.get('elapsed_seconds') not in ('', None)],
            'comparisons': comparisons,
        }
        if root:
            os.makedirs(root, exist_ok=True)
            with open(os.path.join(root, 'manifest.json'), 'w', encoding='utf-8') as handle:
                json.dump(meta, handle, indent=2, sort_keys=True)
                handle.write('\n')
    return before, collapsed, gaps, meta


def _id_list(value):
    if isinstance(value, str):
        return [item for item in value.split(';') if item]
    return [str(item) for item in (value or []) if str(item)]


def _collect_unassessable_repeat_units(ru_summary, support_threshold, l4_dir):
    """Units whose every candidate path is below T and that only window rescue saw.

    They stay out of |S| and do not change the sample capture status.
    """
    try:
        threshold = int(support_threshold)
    except (TypeError, ValueError):
        threshold = 0
    lengths = {}
    for cluster in _load_repeat_cluster_list(l4_dir, None):
        uid = str(cluster.get('unit_id') or '')
        if uid:
            lengths[uid] = cluster.get('consensus_length') or cluster.get('length') or ''
    items = []
    for key, rec in (ru_summary or {}).items():
        if not rec:
            continue
        level = 'block' if rec.get('level') == 'block' or _is_block_key(key) else 'atomic'
        strategy = rec.get('evidence_strategy') or ''
        rescue = rec.get('rescue_evidence') or []
        window_only = strategy == 'blast_depth' or any(
            (item or {}).get('strategy') == 'window_rescue' for item in rescue)
        if level == 'block' and strategy == 'blast_depth':
            window_only = True
        if not window_only:
            continue
        spans = []
        if rec.get('support_max') is not None:
            try:
                spans.append(int(rec.get('support_max')))
            except (TypeError, ValueError):
                pass
        for path in rec.get('paths') or []:
            raw = path.get('support_count', path.get('support'))
            try:
                spans.append(int(raw or 0))
            except (TypeError, ValueError):
                continue
        if spans and max(spans) >= threshold:
            continue
        unit_id = str(key)
        bait_length = lengths.get(unit_id, '')
        if bait_length in ('', None):
            bait_length = rec.get('consensus_length') or rec.get('bait_length') or ''
        items.append({
            'unit_id': unit_id,
            'level': level,
            'bait_length': bait_length,
            'reason': 'REPEAT_UNIT_UNASSESSABLE_NO_SPANNING_READS',
        })
    _fill_unassessable_from_phase7(items, l4_dir, threshold, lengths)
    return items


def _phase7_validation_rows(l4_dir):
    for parts in (
            ('assess_path_validation_summary.tsv',),
            ('phase7_path_validation', 'path_validation_summary.tsv')):
        path = os.path.join(l4_dir, *parts)
        if not os.path.isfile(path):
            continue
        try:
            with open(path, newline='', encoding='utf-8') as handle:
                return list(csv.DictReader(handle, delimiter='\t'))
        except (OSError, csv.Error):
            return []
    return []


def _unit_from_full_path(full_path):
    block = _block_id_from_full_path(full_path)
    if block:
        return block, 'block'
    match = re.search(r'->\s*(RU\d+)\s*->', full_path or '')
    if match:
        return match.group(1), 'atomic'
    return None, None


def _optional_int(value):
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return None


def _repeat_body_length(row):
    """Repeat body length written in the Phase 7 bait composition."""
    text = row.get('Full_Bait_Composition') or ''
    match = re.search(r'\[(?:RU\d+(?:\s*->\s*RU\d+)+)\]\[(\d+)bp\]', text)
    if match:
        return int(match.group(1))
    match = re.search(r'(?:^|\+)\s*RU\[(\d+)bp\]', text)
    if match:
        return int(match.group(1))
    return ''


def _fill_unassessable_from_phase7(items, l4_dir, threshold, lengths):
    """Disclose units that Phase 7 could score only by window rescue.

    Spanning ``Support_Count`` is the count. A numeric
    ``Rescue_Window_Min_Support`` means window rescue was the assessment
    channel. ``N/A (bait<10kb)`` is not that channel. A passing rescue
    depth does not put the unit into |S| and does not change capture status.
    """
    grouped = {}
    for row in _phase7_validation_rows(l4_dir):
        unit_id, level = _unit_from_full_path(row.get('Full_Path') or '')
        if not unit_id:
            continue
        bucket = grouped.setdefault(unit_id, {
            'level': level,
            'supports': [],
            'rescue': False,
            'body': '',
        })
        support = _optional_int(row.get(
            'Support_Count', row.get('support_count', '')))
        if support is not None:
            bucket['supports'].append(support)
        if _optional_int(row.get('Rescue_Window_Min_Support')) is not None:
            bucket['rescue'] = True
        if bucket['body'] in ('', None):
            bucket['body'] = _repeat_body_length(row)
    known = {item['unit_id']: item for item in items}
    for unit_id, bucket in grouped.items():
        supports = bucket['supports']
        window_only = bool(supports) and max(supports) < threshold and bucket['rescue']
        bait_length = lengths.get(unit_id, '')
        if bait_length in ('', None):
            bait_length = bucket['body']
        if unit_id in known:
            if known[unit_id].get('bait_length') in ('', None) and bait_length not in ('', None):
                known[unit_id]['bait_length'] = bait_length
            continue
        if not window_only:
            continue
        items.append({
            'unit_id': unit_id,
            'level': bucket['level'],
            'bait_length': bait_length if bait_length not in (None,) else '',
            'reason': 'REPEAT_UNIT_UNASSESSABLE_NO_SPANNING_READS',
        })


def _annotate_breakpoint_distinguishability(pairs, l4_dir):
    """Audit-only columns. They do not change inclusion, |S|, capture, or audit."""
    if not pairs:
        return
    read_index = _load_path_read_ids(l4_dir)
    sequences = _load_bait_sequences(l4_dir)
    for row in pairs:
        originals = row.get('original_event_ids') or []
        if isinstance(originals, str):
            originals = [item for item in originals.split(';') if item]
        swapped = row.get('source_event_ids') or []
        if isinstance(swapped, str):
            swapped = [item for item in swapped.split(';') if item]
        row['original_path_id'] = ';'.join(str(item) for item in originals)
        count, count_reason = _shared_read_count(swapped, originals, read_index)
        same, bait_reason = _bait_identity(swapped, originals, sequences)
        row['swapped_original_shared_read_count'] = count
        row['swapped_original_read_reason'] = count_reason
        row['swapped_original_bait_identical'] = same
        row['swapped_original_bait_reason'] = bait_reason


def _resolve_support_threshold_ratio(value):
    """Return ``(ratio, error)``. Omitted values are the default 0.20.

    Legal range is ``0 < ratio <= 1``. Non-numeric and out-of-range values
    are hard failures. This field is not the per-bait L3 ``support_ratio``.
    """
    if value is None or value == '':
        return node_continuity.DEFAULT_SUPPORT_THRESHOLD_RATIO, ''
    if isinstance(value, bool):
        return None, (
            'support_threshold_ratio must be a float in (0, 1], got %r' % (value,))
    try:
        ratio = float(value)
    except (TypeError, ValueError):
        return None, (
            'support_threshold_ratio must be a float in (0, 1], got %r' % (value,))
    if not (0 < ratio <= 1):
        return None, (
            'support_threshold_ratio must satisfy 0 < ratio <= 1, got %s' % (ratio,))
    return ratio, ''


def _product_index_lines(output_dir, l4_dir, html_path, summary_path, assess_data_path):
    """Existing user-report paths, then existing L4 diagnostic paths."""
    user_rows = []
    evidence_rows = []

    def _add(bucket, label, path):
        if path and os.path.isfile(path):
            bucket.append('%s=%s' % (label, path))

    _add(user_rows, 'html', html_path)
    _add(user_rows, 'summary', summary_path)
    _add(user_rows, 'assess_data', assess_data_path)
    _add(evidence_rows, 'l3_detailed_log', os.path.join(output_dir, 'L3', 'l3_detailed.log'))
    _add(evidence_rows, 'l4_detailed_log', os.path.join(l4_dir, 'l4_detailed.log'))
    _add(evidence_rows, 'pair_tsv', os.path.join(l4_dir, 'L4_s_breakpoint_pairs.tsv'))
    _add(evidence_rows, 'bait_equivalence_manifest', os.path.join(
        l4_dir, 's_pair_bait_equivalence', 'manifest.json'))
    _add(evidence_rows, 'manifest', os.path.join(output_dir, 'output_manifest.json'))
    return (
        'user_reports %s' % (' '.join(user_rows) or '(none)'),
        'l4_diagnostic_evidence %s' % (' '.join(evidence_rows) or '(none)'),
    )


def _log_product_index(output_dir, l4_dir, html_path, summary_path, assess_data_path):
    """Log only paths that exist, split into user reports and L4 evidence."""
    user_line, evidence_line = _product_index_lines(
        output_dir, l4_dir, html_path, summary_path, assess_data_path)
    logging.info('[PRODUCTS] %s', user_line)
    logging.info('[PRODUCTS] %s', evidence_line)


# Main orchestrator
# ==============================================================================

def run_assess_graph(args) -> bool:
    """
    One-click orchestrator for ``python MitoCart.py assess graph``.

    Args:
        args: argparse.Namespace (see create_assess_parser in MitoCart.py).

    Returns:
        True when all enabled layers finished successfully; False otherwise.
    """
    # ----- Output directory & logging -----
    if args.output.endswith(('.svg', '.png', '.html')):
        output_dir = os.path.dirname(args.output) or '.'
    else:
        output_dir = os.path.join(args.output, 'graph_assess')
    os.makedirs(output_dir, exist_ok=True)
    l1_dir = os.path.join(output_dir, 'L1')
    l2_dir = os.path.join(output_dir, 'L2')
    l3_dir = os.path.join(output_dir, 'L3')
    l4_dir = os.path.join(output_dir, 'L4')   # Configuration Diversity
    l5_dir = os.path.join(output_dir, 'L5')   # Diagnostics (was L4)
    # T12: l6_dir removed — no files are written to L6/; summary outputs go to
    # the output_dir root (assessment_report.html, overall_score.tsv, etc.).
    for _d in (l1_dir, l2_dir, l3_dir, l4_dir, l5_dir):
        os.makedirs(_d, exist_ok=True)
    plots_dir = os.path.join(l3_dir, 'depth_plots')
    os.makedirs(plots_dir, exist_ok=True)

    log_file = os.path.join(output_dir, 'mitocart_graph_assess.log')
    # Reset root handlers manually so callers that re-enter this function
    # (e.g. Layer 3 calling assess_gene's own basicConfig) still honour our
    # configuration. Using manual reset keeps compatibility with Python 3.7
    # (where logging.basicConfig does not accept the `force` kwarg).
    root_logger = logging.getLogger()
    for _h in list(root_logger.handlers):
        root_logger.removeHandler(_h)
    root_logger.setLevel(logging.INFO)
    _fmt = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s')
    _fh = logging.FileHandler(log_file, mode='w')
    _fh.setFormatter(_fmt)
    root_logger.addHandler(_fh)
    _sh = logging.StreamHandler()
    _sh.setFormatter(_fmt)
    root_logger.addHandler(_sh)

    sample_name = l5_threelayer.canonical_sample_id(
        args.gfa, getattr(args, 'sample_id', '') or '')
    candidate_commit = l5_threelayer.resolve_candidate_commit(
        getattr(args, 'candidate_commit', '') or '')
    keep_audit = bool(getattr(args, 'keep_audit', False))
    if keep_audit:
        logging.info(
            "  --keep-audit accepted for CLI compatibility; "
            "graph_assess/audit/ is not created"
        )

    try:
        _db_id_hdr, _db_sha_hdr = l5_threelayer.builtin_database_identity()
    except Exception:
        _db_id_hdr, _db_sha_hdr = '', ''

    logging.info("=" * 70)
    logging.info("MitoCart Graph Assessment v%s", __version__)
    logging.info("  version=%s", __version__)
    logging.info("  commit=%s", candidate_commit or "(empty)")
    logging.info("  database=%s", _db_id_hdr or "(unresolved)")
    if _db_sha_hdr:
        logging.info("  database_manifest_sha256=%s", _db_sha_hdr)
    logging.info("  sample_id=%s", sample_name or "(empty)")
    logging.info("  input=%s", args.gfa)
    logging.info("  output=%s", output_dir)
    logging.info("  keep_audit=%s", keep_audit)
    support_threshold_ratio, _ratio_error = _resolve_support_threshold_ratio(
        getattr(args, 'support_threshold_ratio', None))
    if _ratio_error:
        logging.error(_ratio_error)
        return False
    logging.info("  support_threshold_ratio=%s", support_threshold_ratio)
    logging.info("Layer order: L1 STARTED/OK, L2, L3, L4, L5, then products/overall")
    _dt_label = getattr(args, 'data_type', 'hifi') or 'hifi'
    _pident_label = {'hifi': '98%', 'clr': '95%', 'ont': '93%'}.get(_dt_label.lower(), '98%')
    logging.info("  Data type: %s (pident >= %s)", _dt_label, _pident_label)
    logging.info("=" * 70)

    if not validate_file_exists(args.gfa, "GFA file"):
        logging.error("[ERROR] GFA file validation failed")
        return False

    if not sample_name:
        logging.error("[ERROR] canonical sample_id is empty")
        return False
    if not candidate_commit:
        logging.error(
            "[ERROR] candidate_commit is empty; pass --candidate-commit, or "
            "run from a git checkout / install package that records build metadata"
        )
        return False

    data_type = getattr(args, 'data_type', None)
    if data_type:
        logging.debug(
            "Data type %s pident %s",
            data_type, node_continuity.get_min_pident(data_type),
        )

    # GFA preprocessing skipped (v4.8.2).
    # Linear-chain merging should be done beforehand via: MitoCart preprocess bandage
    effective_gfa = args.gfa

    # ----- GFA parse (single pass) -----
    logging.debug("Parsing GFA (single pass)")
    gfa_sequences, gfa_links_raw = parse_gfa(effective_gfa)
    if gfa_sequences is None:
        logging.error("✗ Failed to parse GFA")
        return False
    nodes, edges = get_graph_stats(effective_gfa)
    logging.info(f"  Nodes (S lines): {nodes}")
    logging.info(f"  Edges (L lines): {edges}")

    # ----- L1 — topology + depth/GC -----
    logging.info("[L1] STARTED Graph Overview")
    metrics = compute_graph_topology_metrics(effective_gfa)
    depth_gc = compute_depth_and_gc(effective_gfa, gfa_sequences)

    # Add 6-type node classification counts to L1 metrics
    _node_info_l1 = node_continuity.classify_nodes(gfa_sequences, gfa_links_raw if gfa_links_raw else [])
    from collections import Counter as _TypeCounter
    _type_counts = _TypeCounter(v['type'] for v in _node_info_l1.values())
    metrics['node_type_isolated']         = _type_counts.get('isolated', 0)
    metrics['node_type_dangling']         = _type_counts.get('dangling', 0)
    metrics['node_type_simple']           = _type_counts.get('simple', 0)
    metrics['node_type_self_loop']        = _type_counts.get('self_loop', 0)
    metrics['node_type_self_loop_simple'] = _type_counts.get('self_loop_simple', 0)
    metrics['node_type_hub']              = _type_counts.get('hub', 0)

    logging.info(f"  Contigs={metrics['contig_count']} "
                 f"Links={metrics['link_count']} "
                 f"Self-loops={metrics['self_loop_count']}")
    logging.info(f"  Total length={metrics['total_length']:,} bp  "
                 f"N50={metrics['N50_contig']:,} bp")
    logging.info(f"  Components={metrics['connected_components']}  "
                 f"Is closed={metrics['is_closed']}  "
                 f"Hanging={metrics['hanging_nodes']}  "
                 f"Isolated={metrics['isolated_nodes']}")
    logging.info(f"  Node types: isolated={metrics['node_type_isolated']}  "
                 f"dangling={metrics['node_type_dangling']}  "
                 f"simple={metrics['node_type_simple']}  "
                 f"self_loop={metrics['node_type_self_loop']}  "
                 f"self_loop_simple={metrics['node_type_self_loop_simple']}  "
                 f"hub={metrics['node_type_hub']}")
    gc_val = depth_gc.get('gc_content')
    gc_str = f"{gc_val:.2f}%" if gc_val is not None else 'NA'
    _dp_src = depth_gc.get('depth_tag_source', 'none')
    logging.info(
        "  Mean depth (%s)=%.2f  gc_content_whole_graph_known_base_weighted=%s",
        _dp_src, depth_gc['mean_depth'], gc_str,
    )
    logging.info("[L1] OK")

    # ----- Build GraphModel (L1 -> L3 bridge) -----
    graph_model = gm_module.GraphModel.from_gfa(
        effective_gfa, node_info=_node_info_l1, gfa_sequences=gfa_sequences
    )
    graph_model.topology = metrics
    logging.info(f"  GraphModel: {len(graph_model.nodes)} nodes, {len(graph_model.edges)} edges")

    # T13: write l1_summary.json early (right after L1 metrics are computed)
    # so it survives even if a later stage crashes.
    _l1_nodes_list = []
    for _nid, _seq in gfa_sequences.items():
        _ni = _node_info_l1.get(_nid, {})
        _l1_nodes_list.append({
            'node_id': _nid,
            'length': len(_seq),
            'type': _ni.get('type', 'unknown'),
        })
    _l1_json = {
        'n_nodes': metrics.get('contig_count', 0),
        'n_edges': metrics.get('link_count', 0),
        'raw_link_record_count': metrics.get('raw_link_record_count', 0),
        'total_length': metrics.get('total_length', 0),
        'hub_count': metrics.get('node_type_hub', 0),
        'isolated_count': metrics.get('node_type_isolated', 0),
        'mean_depth': depth_gc.get('mean_depth'),
        'std_depth': depth_gc.get('std_depth'),
        'gc_content': depth_gc.get('gc_content'),
        'nodes': _l1_nodes_list,
    }
    with open(os.path.join(l1_dir, 'l1_summary.json'), 'w') as _jf:
        json.dump(_l1_json, _jf, indent=2)

    # T5: generate Bandage graph visualization early so it is available for
    # the L1 topology panel in the report.
    l1_graph_svg = None
    if getattr(args, 'bandage_image', False):
        l1_graph_svg = _generate_bandage_image(effective_gfa, output_dir)

    # ----- Prepare scratch work dir -----
    # Always create the scratch directory inside the output directory (or the
    # user-supplied --work-dir if provided), so that temporary files stay on the
    # same partition as the results and never land in the system /tmp which may
    # be a small RAM-backed tmpfs on servers.
    cache_root = getattr(args, 'work_dir', None) or output_dir
    os.makedirs(cache_root, exist_ok=True)
    work_dir = tempfile.mkdtemp(prefix='mitocart_assess_graph_', dir=cache_root)
    logging.info(f"  Work dir (scratch): {work_dir}")

    # Track results for scoring / reporting
    node_rows: List[dict] = []
    per_node_synthesis: Optional[Dict] = None
    l3_graph_median_depth: float = 0.0
    _pre_repeat_clusters: Dict = {}
    _pre_node_annotations: Dict = {}
    _pre_mtpt_regions: Dict = {}
    sanity_passed: bool = True
    gene_summary: Optional[dict] = None
    overall_status: bool = True
    reads_prep_done: bool = False
    _node_gene_evidence: dict = {}
    _gene_per_contig = None

    try:
        reads_file = getattr(args, 'reads', None)
        reads_available = bool(reads_file) and os.path.exists(reads_file)

        # ----- L2 — gene completeness (defaults to Oryza sativa if no --taxon) -----
        # L2 is executed here (before read evidence prep) because gene assessment
        # is independent of reads. Log header appears first so the log order reads
        # L1 → L2 → L3 → L4 → Summary.
        taxon = getattr(args, 'taxon', None) or getattr(args, 'species', None)
        proteins = getattr(args, 'proteins', None)
        _default_species_used = False
        logging.info("[L2] STARTED Gene Completeness")
        if not taxon and not proteins:
            _script_dir = get_script_dir()
            _oryza_path = os.path.join(
                os.path.dirname(_script_dir), 'database', 'protein_db',
                'mitochondria', 'Oryza_sativa_Japonica_Group_AA.fa'
            )
            if os.path.exists(_oryza_path):
                proteins = _oryza_path
                _default_species_used = True
                logging.info(
                    "  No --taxon specified; using built-in Oryza sativa protein "
                    "reference. Specify --taxon for taxon-specific assessment."
                )
            else:
                logging.info("[L2] SKIPPED gene completeness (no --taxon/--proteins)")
        if taxon or proteins:
            try:
                from . import assess_gene as _assess_gene_mod

                gene_out_dir = l2_dir
                os.makedirs(gene_out_dir, exist_ok=True)

                class _GeneArgs:
                    pass
                gargs = _GeneArgs()
                gargs.gfa = effective_gfa
                gargs.output = gene_out_dir
                gargs.taxon = taxon
                gargs.proteins = proteins
                gargs.threads = int(getattr(args, 'threads', 1))
                gargs.evalue = 1e-6

                _assess_gene_mod.run_assess_gene_completeness(gargs)

                # Files are written directly to gene_out_dir (= l2_dir), no subdirectory
                gene_tsv = os.path.join(gene_out_dir, 'gene_completeness.tsv')
                gene_summary = _parse_gene_tsv(gene_tsv)

                _summary_txt = os.path.join(gene_out_dir, 'gene_completeness_summary.txt')
                _auth_counts = _parse_gene_summary_txt(_summary_txt)
                if _auth_counts:
                    gene_summary['complete_count'] = _auth_counts['complete_count']
                    gene_summary['partial_count'] = _auth_counts['partial_count']
                    gene_summary['low_quality_count'] = _auth_counts.get('low_quality_count', 0)
                    gene_summary['missing_count'] = _auth_counts['missing_count']
                    if _auth_counts['missing_genes']:
                        gene_summary['missing_genes'] = _auth_counts['missing_genes']
                    gene_summary['auth_complete_genes'] = _auth_counts.get('complete_genes', [])
                    gene_summary['auth_partial_genes'] = _auth_counts.get('partial_genes', [])
                    gene_summary['auth_low_quality_genes'] = _auth_counts.get('low_quality_genes', [])
                    gene_summary['auth_missing_genes'] = _auth_counts.get('missing_genes', [])

                gene_summary['default_reference'] = _default_species_used

                _heatmap_dst = os.path.join(l2_dir, 'gene_heatmap.svg')
                if os.path.exists(_heatmap_dst):
                    gene_summary['heatmap_path'] = _heatmap_dst

                _write_gene_coordinates(gene_tsv, os.path.join(l2_dir, 'gene_coordinates.tsv'))

                # Build per_node_genes (classified) and full gene_coordinates from TSV
                _per_node_genes_classified = {}
                _gene_coord_records = []
                _gene_coord_path = os.path.join(l2_dir, 'gene_coordinates.tsv')
                if os.path.isfile(_gene_coord_path):
                    try:
                        with open(_gene_coord_path, encoding='utf-8') as _gcf:
                            _gc_reader = csv.DictReader(_gcf, delimiter='\t')
                            for _gc_row in _gc_reader:
                                _gn = _gc_row.get('gene_name', '').strip()
                                _nd = _gc_row.get('node', '').strip()
                                _cl = _gc_row.get('classification', '').strip()
                                _ss = _gc_row.get('sstart', '').strip()
                                _se = _gc_row.get('send', '').strip()
                                if _gn and _nd:
                                    _per_node_genes_classified.setdefault(_nd, {}).setdefault(_cl or 'unknown', []).append(_gn)
                                    _gene_coord_records.append({
                                        'gene': _gn, 'classification': _cl,
                                        'node': _nd, 'start': int(_ss) if _ss.isdigit() else _ss,
                                        'end': int(_se) if _se.isdigit() else _se,
                                    })
                    except Exception:
                        pass

                _l2_json = {
                    'grade': scoring.grade_gene(gene_summary),
                    'complete_count': gene_summary.get('complete_count', 0),
                    'partial_count': gene_summary.get('partial_count', 0),
                    'low_quality_count': gene_summary.get('low_quality_count', 0),
                    'missing_count': gene_summary.get('missing_count', 0),
                    'total_expected': gene_summary.get('total_expected', 0),
                    'core_complete': gene_summary.get('core_complete', 0),
                    'core_total': gene_summary.get('core_total', 0),
                    'default_reference': gene_summary.get('default_reference', False),
                    'per_node_genes': _per_node_genes_classified,
                    'gene_coordinates': _gene_coord_records,
                }
                with open(os.path.join(l2_dir, 'l2_gene_summary.json'), 'w') as _jf:
                    json.dump(_l2_json, _jf, indent=2)

                logging.info(
                    f"  Gene completeness: "
                    f"complete={gene_summary['complete_count']}, "
                    f"partial={gene_summary['partial_count']}, "
                    f"low_quality={gene_summary.get('low_quality_count', 0)}, "
                    f"missing={gene_summary['missing_count']}, "
                    f"core={gene_summary.get('core_complete', 0)}/"
                    f"{gene_summary.get('core_total', 0)}"
                )
            except Exception as exc:
                logging.error(f"  ✗ L2 (gene) failed: {exc}")
                gene_summary = None

        # L-A1: plastid tblastn + L2_node_gene_evidence.tsv belong to L2 and
        # must run even when --reads / L3 node_rows are absent. L5 later
        # consumes `_node_gene_evidence` and must not re-run tblastn.
        if gene_summary is not None:
            _gene_per_contig = gene_summary.get('per_contig_genes')
        logging.debug("L2 plastid gene annotation")
        _pt_db_dir = os.path.join(
            os.path.dirname(get_script_dir()), 'database')
        _node_gene_evidence, _pt_result = run_l2_node_gene_evidence(
            gfa_sequences, taxon, _pt_db_dir, l2_dir,
            per_contig_genes=_gene_per_contig,
            work_dir=work_dir,
            threads=int(getattr(args, 'threads', 4)))
        _complete_mt_gene_counts_for_l3 = {
            n: ev.get('n_complete_mt', 0)
            for n, ev in _node_gene_evidence.items()}

        # L-C: persist unambiguous connected-component facts after L2 gene
        # annotation. Numbering is (-size, first node id); cid 0 is not MAIN.
        # component_depth_ratio is intentionally omitted (needs L3 median).
        _l1_comp_by_node: Dict[str, dict] = {}
        _l1_comp_gene_content: Dict[str, str] = {}
        if gfa_sequences:
            _l1_adj = l1_components.adjacency_from_links(
                gfa_links_raw if gfa_links_raw else [])
            _l1_gene_by_node = {
                n: (
                    int(ev.get('n_complete_mt', 0) or 0),
                    int(ev.get('n_complete_pt', 0) or 0),
                )
                for n, ev in _node_gene_evidence.items()
            }
            for _nid in gfa_sequences:
                _l1_gene_by_node.setdefault(_nid, (0, 0))
            _l1_length = {
                n: (len(seq) if seq and seq != '*' else 0)
                for n, seq in gfa_sequences.items()
            }
            try:
                _l1_comp_by_node = l1_components.build_components_for_sample(
                    list(gfa_sequences.keys()),
                    _l1_adj,
                    _l1_gene_by_node,
                    {},
                    _l1_length,
                    gfa_segment_ids=set(gfa_sequences),
                    seq_by_node=gfa_sequences,
                    strict_gfa=True,
                )
            except ValueError as exc:
                logging.error("  ✗ L1 component facts failed: %s", exc)
                _l1_comp_by_node = {}
            if _l1_comp_by_node:
                l1_components.write_l1_node_components_tsv(
                    _l1_comp_by_node,
                    os.path.join(l1_dir, 'L1_node_components.tsv'))
                _l1_comp_gene_content = l1_components.gene_content_by_node(
                    _l1_comp_by_node)
                _l1_counts = l1_components.summarize_component_gene_content(
                    _l1_comp_by_node)
                metrics['n_components'] = sum(_l1_counts.values())
                metrics['component_gene_content_counts'] = _l1_counts
                metrics['_component_gene_content_by_node'] = _l1_comp_gene_content
                logging.info(
                    "  L1 components: %d unique "
                    "(MT_PT_DUAL=%d MT_ONLY=%d PT_ONLY=%d NO_GENE=%d)",
                    metrics['n_components'],
                    _l1_counts['MT_PT_DUAL'],
                    _l1_counts['MT_ONLY'],
                    _l1_counts['PT_ONLY'],
                    _l1_counts['NO_GENE'],
                )

        logging.info("[L2] OK")

        # T14: load GC reference range + write graph_metrics.tsv early (right after L2)
        _script_dir_for_gc = get_script_dir()
        _refseq_tsv = os.path.join(
            os.path.dirname(_script_dir_for_gc), 'database', 'refseq_db.tsv'
        )
        gc_ref_stats = _load_refseq_gc_stats(_refseq_tsv, taxon)
        _gc_stats = gc_ref_stats

        write_metrics_tsv(metrics, depth_gc,
                          os.path.join(l1_dir, 'graph_metrics.tsv'),
                          sample_name=sample_name,
                          gc_ref_stats=gc_ref_stats)

        # ----- L3/L4 — read-evidence (requires --reads) -----
        if reads_available:
            logging.debug("Preparing read evidence for L3")
            reads_fa = os.path.join(work_dir, 'reads.fasta')

            # Length-only filtering: retain reads >= min_read_len, no minimap2.
            # --no-prefilter skips even length filtering (use all reads).
            if not getattr(args, 'no_prefilter', False):
                logging.info(
                    f"  Filtering reads by length (min_read_len=10000)..."
                )
                prefilter_ok, _read_length_array = assess_segment.filter_reads_by_length(
                    reads_file, reads_fa,
                    min_read_len=10000,
                )
                if not prefilter_ok:
                    logging.warning("  Length filter yielded no reads; falling back to full conversion")
                    prefilter_ok = assess_segment.convert_reads_to_fasta(reads_file, reads_fa)
            else:
                logging.info(f"  --no-prefilter: converting all reads to FASTA (no length filter)")
                prefilter_ok = assess_segment.convert_reads_to_fasta(reads_file, reads_fa)

            if not prefilter_ok:
                logging.error("  ✗ Failed to prepare reads FASTA")
                overall_status = False
            else:
                reads_db = os.path.join(work_dir, 'reads_db')
                logging.info(f"  Building BLAST DB from reads...")
                if not assess_segment.build_reads_blast_db(reads_fa, reads_db):
                    logging.error("  ✗ Failed to build reads BLAST DB")
                    overall_status = False
                else:
                    reads_prep_done = True
                    read_lengths = assess_segment.get_read_lengths(reads_fa)
                    logging.info(f"  Indexed {len(read_lengths):,} reads")

                    # Sample-level sanity check: verify reads-assembly compatibility
                    sanity_passed, sanity_stats = assess_segment.sample_sanity_check(
                        read_lengths=list(read_lengths.values()),
                        gfa_sequences=gfa_sequences,
                    )
                    if not sanity_passed:
                        logging.warning(
                            "  ⚠ Sample-level sanity check FAILED — "
                            "skipping L3 Node-Path Assessment. "
                            "Results would not be meaningful with mismatched data."
                        )
                        overall_status = False
                        # Write a sanity failure notice to warnings
                        sanity_warn_path = os.path.join(output_dir, 'sanity_check_failure.txt')
                        with open(sanity_warn_path, 'w') as f:
                            f.write("SAMPLE-LEVEL SANITY CHECK FAILED\n")
                            f.write("=" * 50 + "\n")
                            f.write(f"Expected mean depth: {sanity_stats['expected_mean_depth']:.2f}x\n")
                            f.write(f"Total read bases: {sanity_stats['total_read_bases']:,}\n")
                            f.write(f"Total assembly size: {sanity_stats['total_assembly_size']:,} bp\n")
                            f.write("\nThis indicates a severe reads-assembly mismatch.\n")
                            f.write("Please verify:\n")
                            f.write("  (1) Reads file corresponds to this sample\n")
                            f.write("  (2) Assembly was built from these reads\n")
                            f.write("  (3) Species/taxon is correct\n")
                        # Skip L3 — jump to final scoring
                        reads_prep_done = False

                if not reads_prep_done:
                    logging.info("[L3] SKIPPED reads not prepared")

                if reads_prep_done:
                    # F1/F3 removed in v4.9.1 — repeat identification now runs
                    # exclusively in L4 (Configuration Diversity) via reconstruct_modules

                    _gene_coord_tsv = os.path.join(l2_dir, 'gene_coordinates.tsv')
                    _pre_gene_coords = _load_gene_coordinates_for_plots(_gene_coord_tsv)

                    logging.info("[L3] STARTED Node-Path Assessment")

                    blast_evidence_dir = os.path.join(l3_dir, 'blast_evidence')
                    os.makedirs(blast_evidence_dir, exist_ok=True)

                    _gene_coord_for_l3 = os.path.join(l2_dir, 'gene_coordinates.tsv')
                    _l3_log_path = os.path.join(l3_dir, 'l3_detailed.log')
                    _l3_detail = logging.getLogger('mitocart.l3.detail')
                    _l3_fh = logging.FileHandler(_l3_log_path, mode='w', encoding='utf-8')
                    _l3_fh.setLevel(logging.DEBUG)
                    _l3_fh.setFormatter(logging.Formatter(
                        '%(asctime)s - %(levelname)s - %(message)s'))
                    _l3_detail.setLevel(logging.DEBUG)
                    _l3_detail.propagate = False
                    _l3_detail.addHandler(_l3_fh)
                    try:
                        node_rows, hub_summary, _junction_rows, l3_graph_median_depth, per_node_synthesis = (
                        node_continuity.assess_node_continuity(
                        gfa_sequences=gfa_sequences,
                        gfa_links=gfa_links_raw if gfa_links_raw else [],
                        reads_db=reads_db,
                        read_lengths=read_lengths,
                        output_dir=l3_dir,
                        work_dir=os.path.join(work_dir, 'node_continuity'),
                        boundary_size=int(getattr(args, 'boundary_size', 3000)),
                        threads=int(getattr(args, 'threads', 4)),
                        blast_evidence_dir=blast_evidence_dir,
                        plots_dir=plots_dir,
                        data_type=getattr(args, 'data_type', None),
                        gene_coordinates_path=_gene_coord_for_l3 if os.path.isfile(_gene_coord_for_l3) else None,
                        component_gene_content_by_node=(
                            metrics.get('_component_gene_content_by_node') or None),
                        junction_margin=int(getattr(
                            args, 'junction_margin',
                            node_continuity.DEFAULT_JUNCTION_MARGIN)),
                        # D-701-5 (fix7.01 T-D3-a): strict complete-mt counts.
                        complete_mt_gene_counts=(
                            _complete_mt_gene_counts_for_l3 or None),
                        support_threshold_ratio=support_threshold_ratio,
                    )
                        )
                    finally:
                        _l3_detail.removeHandler(_l3_fh)
                        _l3_fh.close()
                        _l3_detail.propagate = True
                    logging.info("[L3] OK")
                    _l3_support_threshold = node_continuity.compute_support_threshold(
                        l3_graph_median_depth, support_threshold_ratio)
                    logging.info(
                        "  support_threshold_ratio=%s graph_median_depth=%s "
                        "support_threshold=%s",
                        support_threshold_ratio,
                        l3_graph_median_depth,
                        _l3_support_threshold,
                    )
        else:
            logging.info("[L3] SKIPPED no --reads provided")

        # ----- L4: Configuration Diversity (reconstruct_modules Phase 1-7) -----
        l4_diversity_summary = None
        if reads_prep_done and node_rows:
            logging.info("[L4] STARTED Configuration Diversity")

            # P2-UX: L4 narration uses a named logger. INFO does not propagate
            # to the main logger, and main handler levels are not changed.
            _l4_log_path = os.path.join(l4_dir, 'l4_detailed.log')
            _l4_detail = logging.getLogger('mitocart.l4.detail')
            _l4_fh = logging.FileHandler(_l4_log_path, mode='w', encoding='utf-8')
            _l4_fh.setLevel(logging.DEBUG)
            _l4_fh.setFormatter(logging.Formatter(
                '%(asctime)s - %(levelname)s - %(message)s'))
            _l4_detail.setLevel(logging.DEBUG)
            _l4_detail.propagate = False
            _l4_detail.addHandler(_l4_fh)
            _l4_layer_status = None
            try:
                from ..reconstruct_modules import repeat_processor as _rp_mod

                _l4_work_dir = os.path.join(work_dir, 'reconstruct')
                os.makedirs(_l4_work_dir, exist_ok=True)

                _l4_support_threshold = node_continuity.compute_support_threshold(
                    l3_graph_median_depth, support_threshold_ratio)
                _reads_fasta = os.path.join(work_dir, 'reads.fasta')
                _l4_threads = int(getattr(args, 'threads', 4))
                _l4_min_identity = node_continuity.get_min_pident(
                    getattr(args, 'data_type', None))

                _tmp_gfa = os.path.join(_l4_work_dir, '_l4_input.gfa')
                with open(_tmp_gfa, 'w') as _gf:
                    for _nid, _seq in gfa_sequences.items():
                        _gf.write(f"S\t{_nid}\t{_seq}\n")
                    for _link in (gfa_links_raw or []):
                        if len(_link) >= 4:
                            _gf.write(f"L\t{_link[0]}\t{_link[1]}\t{_link[2]}\t{_link[3]}\t0M\n")

                # fix6.1 (B8): classify topology up front. Isolated linear segments
                # (single node, no self-loop) are excluded from repeat/recombination
                # analysis (PM directive 2026-06-07). If NO analyzable (circular or
                # linked multi-node) component remains (e.g. an all-linear genome
                # like Amborella's edge_1), skip Phase 1-8 entirely and report the
                # L4 capture rate as 'N/A' instead of crashing on an empty graph or
                # emitting degenerate repeat units. reconstruct main flow and L4
                # share common.identify_orphan_nodes, so the exclusion itself is
                # centralized in common.classify_components.
                from .. import common as _common_mod
                _l4_topo = _common_mod.classify_components(
                    gfa_sequences, gfa_links_raw or [])
                _l4_no_analyzable = not _l4_topo.get('has_analyzable', False)
                _l4_skipped_linear = _l4_topo.get('skipped_linear', [])

                _p15_result = {}
                if _l4_no_analyzable:
                    logging.warning(
                        "  L4: no analyzable (circular/linked) topology after "
                        "isolated-linear exclusion; skipping repeat/recombination "
                        f"analysis (deferred). Skipped linear isolates: "
                        f"{[n for n, _ in _l4_skipped_linear]}")
                else:
                    logging.info("  Phase 1-5: Repeat identification + path hypotheses...")
                    _p15_result = _rp_mod.run_phase_1_to_5(
                        gfa_path=_tmp_gfa,
                        reads_path=_reads_fasta if os.path.isfile(_reads_fasta) else '',
                        output_dir=l4_dir,
                        prefix='assess',
                        threads=_l4_threads,
                        min_identity=_l4_min_identity / 100.0 if _l4_min_identity > 1 else _l4_min_identity,
                        keep_intermediate=True,
                        scratch_dir=_l4_work_dir,
                    )
                if _p15_result:
                    _pre_repeat_clusters = _p15_result.get('repeat_clusters', _pre_repeat_clusters)
                    _pre_node_annotations = _p15_result.get('annotated_nodes', _pre_node_annotations)

                logging.info("  Phase 6-7: Topology + path validation (if available)...")
                _candidate_syntenic_paths = []
                try:
                    from ..reconstruct_modules import topology_builder as _tb_mod
                    _detailed_paths_json = os.path.join(l4_dir, 'assess_detailed_paths.json')
                    if os.path.isfile(_detailed_paths_json):
                        _rc_list = _p15_result.get('repeat_clusters', [])
                        _ann_nodes = _p15_result.get('gfa_sequences', gfa_sequences)
                        _candidate_syntenic_paths = _tb_mod.run_phase_6_refactored(
                            annotated_nodes=_ann_nodes,
                            detailed_paths_json=_detailed_paths_json,
                            repeat_clusters=_rc_list if isinstance(_rc_list, list) else [],
                            gfa_links=gfa_links_raw if gfa_links_raw else [],
                            gfa_sequences=gfa_sequences,
                        )
                        if not isinstance(_candidate_syntenic_paths, list):
                            _candidate_syntenic_paths = []
                        logging.info(f"  Phase 6: {len(_candidate_syntenic_paths)} syntenic candidate paths")
                except Exception as _e6:
                    logging.warning(f"  Phase 6 skipped: {_e6}")

                try:
                    from ..reconstruct_modules import path_validator as _pv_mod
                    _cand_atomic = _p15_result.get('candidate_atomic_paths', [])
                    _rc_list_p7 = _p15_result.get('repeat_clusters', [])
                    if (_cand_atomic or _candidate_syntenic_paths) and os.path.isfile(_reads_fasta):
                        _pv_mod.validate_paths_unified(
                            candidate_atomic_paths=_cand_atomic,
                            candidate_block_paths=_candidate_syntenic_paths,
                            gfa_sequences=gfa_sequences,
                            reads_path=_reads_fasta,
                            output_dir=l4_dir,
                            prefix='assess',
                            threads=_l4_threads,
                            repeat_clusters=_rc_list_p7 if isinstance(_rc_list_p7, list) else None,
                            min_support=_l4_support_threshold,
                            # fix5 F2b: pass the data-type-adaptive identity floor
                            # (hifi 98 / clr 95 / ont 93). Previously omitted, so L4
                            # path validation always fell back to the 98% default and
                            # systematically discarded legitimate ONT/CLR reads.
                            min_pident=_l4_min_identity,
                        )
                except Exception as _e7:
                    logging.warning(f"  Phase 7 skipped: {_e7}")

                # Phase 8 Step 0+1: Data Unification + Path Analysis (v4.9.1)
                _l4_recomb_events = 0
                _split_pts = None
                _ru_summary = None
                try:
                    from ..reconstruct_modules import data_manager as _dm_mod
                    from ..reconstruct_modules import path_reconstructor as _pr_mod

                    _p7_summary = os.path.join(l4_dir, 'assess_path_validation_summary.tsv')
                    _p7_details = os.path.join(l4_dir, 'assess_detailed_paths.json')

                    if os.path.isfile(_p7_summary) and os.path.isfile(_p7_details):
                        logging.info("  Phase 8 Step 0: Data Unification...")
                        _state_mgr = _dm_mod.DataManager(l4_dir, 'assess')
                        try:
                            _unified_temp = _state_mgr.load_and_unify()
                            _unified_json = os.path.join(l4_dir, 'assess_final_unified_state.json')
                            _state_mgr.export_unified_state(_unified_temp, _unified_json)
                            _unified_state = _state_mgr.load_from_unified_json(_unified_json)

                            logging.info("  Phase 8 Step 1: Path Analysis...")
                            _reconstructor = _pr_mod.PathReconstructor(
                                validation_summary_file=_p7_summary,
                                detailed_paths_file=_p7_details,
                                unified_state=_unified_state,
                                nesting_map=_unified_state.nesting_map,
                                min_support=_l4_support_threshold,
                                output_dir=l4_dir,
                                prefix='assess',
                            )
                            _reconstructor.load_data()
                            _events, _ru_summary, _split_pts = _reconstructor.run_two_level_analysis()
                            # rc.3-P0.2 (3(1)): len(_events) is the legacy
                            # block-path event list and is structurally always 0
                            # here (Phase 8 Step 2 is not run in Assess). The
                            # authoritative recombination count is derived later
                            # in _build_l4_diversity_summary from the per-RU
                            # four-quadrant classification of
                            # path_validation_summary. Log the actual Phase 8
                            # detections (split points / recombination RUs) so
                            # the log no longer contradicts the report.
                            _n_split_nodes = len(_split_pts) if _split_pts else 0
                            _n_recomb_rus = len(_ru_summary) if _ru_summary else 0
                            logging.info(
                                f"  Phase 8 Step 1: {_n_recomb_rus} recombination RU(s), "
                                f"{_n_split_nodes} node(s) with split points "
                                f"(authoritative event count computed in L4 diversity summary)")
                        except (FileNotFoundError, ValueError) as _e_step0:
                            logging.warning(f"  Phase 8 Step 0 failed: {_e_step0}")
                    else:
                        logging.info("  Phase 8 skipped: Phase 7 output not found")
                except ImportError as _imp8:
                    logging.warning(f"  Phase 8 skipped (import): {_imp8}")
                except Exception as _e8:
                    logging.warning(f"  Phase 8 failed: {_e8}")

                # Build diversity summary BEFORE organizing output directories
                # (OutputManager moves files into phase subdirectories)
                # rc.3-T2: pass unified threshold T + Phase 8 outputs + GFA links;
                # n_recombination_events is now derived from the four-quadrant
                # classification (no longer overwritten by len(_events), which was
                # always 0 and produced the "Diversity Detected but events=0" bug).
                # rc.3-P1: repeat identification stats for the L4 panel's
                # "1. Repeat identification" section (intra/inter/mixed + length).
                _l4_repeat_stats = None
                try:
                    _rc_for_stats = (_p15_result or {}).get('repeat_clusters', [])
                    if _rc_for_stats:
                        _l4_repeat_stats = _rp_mod.analyze_repeat_cluster_stats(
                            _rc_for_stats)
                except Exception as _e_rs:
                    logging.warning(f"  Repeat stats unavailable: {_e_rs}")

                l4_diversity_summary = _build_l4_diversity_summary(
                    l4_dir,
                    node_rows=node_rows,
                    support_threshold=_l4_support_threshold,
                    split_pts=_split_pts,
                    ru_summary=_ru_summary,
                    gfa_links=gfa_links_raw,
                    repeat_stats=_l4_repeat_stats,
                    no_analyzable_topology=_l4_no_analyzable,
                    skipped_linear=_l4_skipped_linear,
                    per_node_synthesis=per_node_synthesis,
                    support_threshold_ratio=support_threshold_ratio,
                    graph_median_depth=l3_graph_median_depth,
                    gfa_sequences=gfa_sequences,
                    data_type=getattr(args, 'data_type', None) or 'hifi',
                    repeat_clusters=_rc_for_stats,
                    boundary_size=int(getattr(args, 'boundary_size', 3000)),
                )
                if l4_diversity_summary is None:
                    # fix6.10 610-T-E (D-610-2): no repeat units -> drop a minimal
                    # not_applicable marker so downstream sees L4 = NONE explicitly.
                    try:
                        os.makedirs(l4_dir, exist_ok=True)
                        with open(os.path.join(
                                l4_dir, 'l4_diversity_summary.json'), 'w') as _jf:
                            json.dump({'n_repeat_units': 0,
                                       'not_applicable': True,
                                       'diversity_grade': 'NONE'}, _jf, indent=2)
                    except OSError:
                        logging.warning("  Could not write not_applicable L4 json")
                if l4_diversity_summary:
                    with open(os.path.join(l4_dir, 'l4_diversity_summary.json'), 'w') as _jf:
                        json.dump(l4_diversity_summary, _jf, indent=2)
                    _write_l4_capture_audit(l4_dir, l4_diversity_summary)

                    # fix4: write L4_diversity_summary.tsv (per-RU, top-level)
                    _per_ru = l4_diversity_summary.get('per_ru', [])
                    if _per_ru:
                        _tsv_path = os.path.join(l4_dir, 'L4_diversity_summary.tsv')
                        _tsv_cols = [
                            'RU_id', 'consensus_length', 'copies', 'repeat_type',
                            'n_copies', 'orig_paths', 'orig_supported',
                            'orig_max_support', 'swap_paths', 'swap_supported',
                            'swap_max_support', 'classification', 'confidence',
                            'has_recombination', 'recombination_note',
                        ]
                        with open(_tsv_path, 'w') as _tf:
                            _tf.write('\t'.join(_tsv_cols) + '\n')
                            for _ru in _per_ru:
                                _vals = [
                                    str(_ru.get('ru_id', '')),
                                    str(_ru.get('consensus_length', '')),
                                    str(_ru.get('copies_display', '')),
                                    str(_ru.get('repeat_type', '')),
                                    str(_ru.get('n_copies', '')),
                                    str(_ru.get('orig_paths', '')),
                                    str(_ru.get('orig_supported', '')),
                                    str(_ru.get('orig_max_support', '')),
                                    str(_ru.get('swap_paths', '')),
                                    str(_ru.get('swap_supported', '')),
                                    str(_ru.get('swap_max_support', '')),
                                    str(_ru.get('classification', '')),
                                    str(_ru.get('confidence', '')),
                                    str(_ru.get('has_recombination', '')),
                                    str(_ru.get('recombination_note', '')),
                                ]
                                _tf.write('\t'.join(_vals) + '\n')
                        logging.info(f"  L4 per-RU TSV: {_tsv_path} ({len(_per_ru)} rows)")

                    _ccr_log_str = _format_capture_rate_for_log(l4_diversity_summary)
                    _n_s_log = l4_diversity_summary.get(
                        'n_missing_supported_connections', 0)
                    _s_audit_log = l4_diversity_summary.get('s_audit_status') or ''
                    _s_audit_reason_log = l4_diversity_summary.get('s_audit_reason') or ''
                    _cap_status_log = l4_diversity_summary.get('capture_rate_status') or ''
                    _cap_reason_log = l4_diversity_summary.get('capture_rate_reason') or ''
                    _reason_log = _cap_reason_log or _s_audit_reason_log or 'NONE'
                    _pairs_log = os.path.join(l4_dir, 'L4_s_breakpoint_pairs.tsv')
                    _l4_line = (
                        "[L4] status=%s reason=%s T=%s |G|=%s |S|=%s "
                        "|S|_before=%s unassessable=%s "
                        "capture=%s audit=%s detail_log=%s pair_tsv=%s"
                        % (
                            _cap_status_log,
                            _reason_log,
                            l4_diversity_summary.get('support_threshold'),
                            l4_diversity_summary.get('n_reliable_edges', 0),
                            _n_s_log,
                            l4_diversity_summary.get(
                                'n_s_before_equivalence_collapse', _n_s_log),
                            l4_diversity_summary.get(
                                'n_repeat_units_unassessable', 0),
                            _ccr_log_str,
                            (_s_audit_log + (
                                ('/' + _s_audit_reason_log) if _s_audit_reason_log else '')),
                            _l4_log_path,
                            _pairs_log,
                        ))
                    if _s_audit_log == 'INCOMPLETE':
                        logging.warning(_l4_line)
                    else:
                        logging.info(_l4_line)
                    _l4_detail.info(_l4_line)
                    _l4_layer_status = "OK"
                else:
                    _l4_layer_status = "NOT_APPLICABLE no repeat units detected"

                # Organize L4 output into phase-based subdirectories
                try:
                    from ..output_manager import OutputManager
                    _om = OutputManager(l4_dir, prefix='assess')
                    _om.organize_output_directory()
                except Exception as _e_om:
                    logging.warning(f"  L4 output organization skipped: {_e_om}")
                l5_threelayer.ensure_l4_repeat_clusters_at_root(l4_dir)

            except ImportError as _imp:
                logging.warning("[L4] WARN skipped (import): %s", _imp)
                _l4_layer_status = "WARN import"
            except Exception as _e4:
                logging.warning("[L4] WARN failed: %s", _e4)
                import traceback
                logging.debug(traceback.format_exc())
                _l4_layer_status = "WARN failed"
            finally:
                _l4_detail.removeHandler(_l4_fh)
                _l4_fh.close()
                _l4_detail.propagate = True
            if _l4_layer_status == "OK":
                logging.info("[L4] OK")
            elif _l4_layer_status and _l4_layer_status.startswith("NOT_APPLICABLE"):
                logging.info("[L4] %s", _l4_layer_status)
            elif _l4_layer_status and _l4_layer_status.startswith("WARN"):
                logging.warning("[L4] %s", _l4_layer_status)
        elif reads_prep_done:
            logging.info("[L4] NOT_APPLICABLE no assessment units")
        else:
            logging.info("[L4] SKIPPED no reads")

        # ----- Cross-layer Scoring & Grading (runs after L4, before L5) -----
        logging.debug("Cross-layer scoring")
        topology_status = scoring.grade_topology(metrics)
        depth_gc_status = scoring.grade_depth_gc(depth_gc)
        gene_status = scoring.grade_gene(gene_summary)

        if reads_prep_done:
            graph_model.attribute_blame(node_rows)
            node_path_grade = scoring.grade_l3_graph_quadrant(node_rows, graph_model=graph_model)
        elif reads_available:
            node_path_grade = 'WARN'
            logging.warning("  Node-Path Assessment not executed (BLAST DB build failed); grading as WARN")
        else:
            node_path_grade = 'PASS'

        # fix5 F2a/A0 (supersedes rc.3-T3): L4 reports phenomena only and grades
        # configuration *completeness*. The misassembly/wrong-config judgement and
        # any overall downgrade now belong to L5 (detection vs attribution).
        #   L4 WARN  <- CONFIG_LOSS present (a real, read-supported alternative the
        #               graph failed to capture = a completeness gap).
        #   ALT_CONFIG / LOW_SUPPORT / ZERO_SUPPORT are neutral phenomena and do
        #   NOT downgrade L4; L5 attributes them.
        # fix6 F-L3-0 confirmed: L4 never assigns FAIL — only PASS or WARN
        # (CONFIG_LOSS). FAIL is exclusively produced by L5 attribution.
        # fix6.10 610-T-E (D-610-2): no repeat units -> L4 is NOT APPLICABLE
        # (_build_l4_diversity_summary returns None). Display NONE and EXCLUDE L4
        # from the overall worst-of (pass diversity_grade=None below, never the
        # bare string 'NONE'), so a no-RU sample is not silently treated as PASS.
        _diversity_grade = 'NONE' if l4_diversity_summary is None else 'PASS'
        _diversity_downgrade_reason = ''
        if l4_diversity_summary and (
                l4_diversity_summary.get('n_missing_supported_connections', 0) > 0
                or l4_diversity_summary.get(
                    'n_alternative_configurations_effective', 0) > 0):
            _diversity_grade = 'WARN'
            _diversity_downgrade_reason = _build_l4_downgrade_reason(
                l4_diversity_summary)
            l4_diversity_summary['diversity_grade'] = 'WARN'
            l4_diversity_summary['downgrade_reason'] = _diversity_downgrade_reason
            logging.warning(f"  L4 completeness: WARN — {_diversity_downgrade_reason}")
        # T-E: the value handed to scoring.compute_overall_grade — None drops L4
        # from worst-of (NONE display is for the report only).
        _diversity_grade_overall = (None if _diversity_grade == 'NONE'
                                    else _diversity_grade)

        # fix5 A0: preliminary overall = worst(L1..L4). L5 attribution is folded
        # into the final overall grade after L5 runs (see write below).
        if reads_prep_done:
            overall_grade = scoring.compute_overall_grade(
                node_path_grade,
                topology_grade=topology_status,
                gene_grade=gene_status,
                diversity_grade=_diversity_grade_overall,
            )
        elif reads_available:
            overall_grade = 'WARN'
        else:
            overall_grade = 'PASS' if (topology_status in ('PASS', 'INFO') and
                                       gene_status == 'PASS') else 'WARN'

        logging.debug("L1 topology=%s depth_gc=%s L2=%s L3=%s",
                      topology_status, depth_gc_status, gene_status, node_path_grade)

        warnings = scoring.collect_warnings(
            topology_status, metrics,
            depth_gc_status, depth_gc,
            gene_status, gene_summary,
            node_continuity_rows=node_rows or None,
            sanity_check_failed=not sanity_passed,
        )
        scoring.write_warnings_tsv(
            warnings, os.path.join(output_dir, 'warnings.tsv')
        )
        _overall_score_path = os.path.join(output_dir, 'overall_score.tsv')
        # T15: defer writing until after L5 diagnostics (single write with full status)

        # repeat_clusters and node_annotations now come from L4 Phase 1-5
        repeat_clusters = _pre_repeat_clusters if reads_prep_done else {}
        node_annotations = _pre_node_annotations if reads_prep_done else {}
        mtpt_regions = {}

        # L5 Diagnostics (native three-axis disposition)
        free_node_results: List[dict] = []
        l5_results: List[dict] = []
        unified_l5_results: List[dict] = []
        l5_matrix_rows: List[dict] = []
        l5_l4only_rows: List[dict] = []
        _l5_attr_grade: str = 'PASS'
        _l5_disp_rows: List[dict] = []      # fix6.9 §2A authoritative disposition
        _l5_disp_grade: str = 'PASS'        # fix6.9 §2A sample grade (overall driver)
        _quadrant_svg = ''  # v1.4: stop writing quadrant_scatter.svg (report never references it)
        _graph_med = l3_graph_median_depth if reads_prep_done else 0.0
        if node_rows:
            logging.info("[L5] STARTED Diagnostics")

            _l4_ru_nodes = set()
            if l4_diversity_summary and l4_diversity_summary.get('n_repeat_units', 0) > 0:
                _rc_path = os.path.join(l4_dir, 'assess_repeat_clusters.json')
                if not os.path.isfile(_rc_path):
                    _rc_path = os.path.join(l4_dir, 'phase1-4_feature_extraction', 'repeat_clusters.json')
                if os.path.isfile(_rc_path):
                    try:
                        with open(_rc_path) as _rcf:
                            _rc_data = json.load(_rcf)
                        _clusters = _rc_data.get('clusters', _rc_data.get('repeat_units', []))  \
                            if isinstance(_rc_data, dict) else _rc_data
                        for cl in _clusters:
                            if isinstance(cl, dict):
                                for n in cl.get('nodes', []):
                                    _n_name = n.get('node', n) if isinstance(n, dict) else str(n)
                                    _l4_ru_nodes.add(_n_name)
                    except Exception:
                        pass

            unified_l5_results, free_node_results, l5_results = (
                node_diagnostics.run_unified_l5_diagnostics(
                    node_rows=node_rows,
                    node_annotations=node_annotations if node_annotations else None,
                    graph_median_depth=_graph_med,
                    gene_assess_results=_gene_per_contig,
                    gfa_sequences=gfa_sequences,
                    work_dir=work_dir,
                    l4_ru_nodes=_l4_ru_nodes if _l4_ru_nodes else None,
                )
            )
            node_diagnostics.write_l1_unique_fraction_tsv(
                free_node_results,
                os.path.join(l1_dir, 'L1_node_unique_fraction.tsv'),
            )

            # fix5 T4/T4-c/T4-d/A0: L5 system attribution + grading engine.
            # Build per-node L2 gene context, then run the Verdict Integration
            # Matrix (二点六-D) over the WARN baits + L4 RU phenomena to produce
            # the bait-driven attribution table, the L4-only secondary table, and
            # the L5 attribution grade that feeds the overall grade.
            _node_gene_verdict = node_diagnostics.compute_node_gene_verdict(
                _gene_per_contig)
            _l4_per_ru = (l4_diversity_summary or {}).get('per_ru', []) or []
            (l5_matrix_rows, l5_l4only_rows, _l5_attr_grade) = (
                node_diagnostics.build_l5_attribution_matrix(
                    unified_l5_results, _l4_per_ru, _node_gene_verdict))
            # fix6.10 610-T-G (R5/L5-6): the bait×RU attribution matrix is an
            # appendix ONLY and must never reach an authoritative product. Its
            # legacy codes (OFF_MAIN_SEGMENT / LOCAL_MISASSEMBLY_STRONG / …) are
            # retired from the TSV product path here (l5_attribution_matrix.tsv no
            # longer written); the in-memory rows survive solely for the HTML
            # appendix, which fix6.9-post P6 removes. CI: UT-610-TG-no-legacy-codes
            # asserts overall_score.tsv / L5_node_disposition.tsv carry no old code.

            # fix6.9 T7-③: adjacency warnings (consumed by §2A Tier5). Contaminant
            # nodes = pt-only nodes (complete pt >=1, complete mt ==0).
            _contam_nodes = {
                n for n, ev in _node_gene_evidence.items()
                if ev.get('n_complete_pt', 0) >= 1
                and ev.get('n_complete_mt', 0) == 0}
            _warn_adjacent_map = node_diagnostics.build_adjacency_warnings(
                gfa_links_raw, free_node_results,
                contaminant_nodes=_contam_nodes)

            # L-D: three-axis native L5. File-backed adapter is the authority;
            # missing inputs, fingerprint issues, or writer failures are fatal.
            # builtin_database_identity hashes only the small committed
            # database manifest, not the 353MB tree.
            try:
                _db_id, _db_inv_sha = l5_threelayer.builtin_database_identity()
                _l5_bundle = l5_threelayer.run_native_l5(
                    sample_dir=output_dir,
                    taxon=taxon or sample_name,
                    tool_label=l5_threelayer.PRODUCT_TOOL_LABEL,
                    gfa_path=effective_gfa,
                    output_dir=l5_dir,
                    candidate_commit=candidate_commit,
                    parameters={
                        'support_threshold_ratio': support_threshold_ratio,
                        'graph_median_depth': _graph_med,
                        'support_threshold': (l4_diversity_summary or {}).get(
                            'support_threshold',
                            node_continuity.compute_support_threshold(
                                _graph_med, support_threshold_ratio)),
                        'data_type': getattr(args, 'data_type', None) or 'hifi',
                        'boundary_size': int(getattr(args, 'boundary_size', 3000)),
                        'junction_margin': int(getattr(args, 'junction_margin', 1000)),
                        'threads': int(getattr(args, 'threads', 4)),
                    },
                    database_id=_db_id,
                    database_manifest_sha256=_db_inv_sha,
                    sample_name=sample_name,
                    require_commit=True,
                )
                _l5_results = _l5_bundle['results']
                _l5_disp_grade = _l5_bundle['sample_grade']
                _l5_disp_rows = [r.to_html_row() for r in _l5_results]
            except Exception as exc:
                logging.exception("  L5_node_disposition generation failed")
                raise l5_threelayer.L5ContractError(
                    f"L5 generation failed: {exc}"
                ) from exc

            # v4.9.1: Plot uses L3 bait rows directly (not L5 node aggregation)
            # Map verdict_support/verdict_continuity -> d1_verdict/d2_verdict
            for _br in node_rows:
                _vs = _br.get('verdict_support', '')
                _vc = _br.get('verdict_continuity', '')
                _br['d1_verdict'] = 'WARN' if 'WARN' in _vs else ('FAIL' if 'FAIL' in _vs else 'PASS')
                _br['d2_verdict'] = 'WARN' if 'WARN' in _vc else ('FAIL' if 'FAIL' in _vc else 'PASS')
            # v1.4: quadrant_scatter.svg no longer written (report never references it)
            # node_diagnostics.render_quadrant_plot({}, _quadrant_svg, unit_rows=node_rows)

        _blast_repeat_svg: Optional[str] = None
        _blast_gene_svg: Optional[str] = None
        if getattr(args, 'bandage_image', False) and node_rows:
            _gene_coord_tsv_l2 = os.path.join(l2_dir, 'gene_coordinates.tsv')
            _blast_repeat_svg, _blast_gene_svg = _generate_bandage_blast_images(
                gfa_path=effective_gfa,
                output_dir=output_dir,
                node_annotations=_pre_node_annotations if _pre_node_annotations else None,
                gene_coordinates_tsv=_gene_coord_tsv_l2 if os.path.isfile(_gene_coord_tsv_l2) else None,
                gfa_sequences=gfa_sequences,
                work_dir=work_dir,
            )

        # Build overall banner summary line
        n_segs = metrics.get('contig_count', 0)
        node_type_rows = [r for r in node_rows if r.get('bait_mode') == 'node']
        mean_cov_pct = (
            sum(r.get('node_coverage_pct', 0) for r in node_type_rows) / len(node_type_rows)
            if node_type_rows else None
        )
        mean_dep = depth_gc.get('mean_depth', 0.0)
        std_dep  = depth_gc.get('std_depth', 0.0)
        gene_str = (
            f"{gene_summary['complete_count']}/{gene_summary['total_expected']} genes"
            if gene_summary else 'N/A'
        )
        banner_stats = {
            'n_contigs':        n_segs,
            'mean_coverage_pct': f"{mean_cov_pct:.1f}%" if mean_cov_pct is not None else 'N/A',
            'mean_depth_str':    f"{mean_dep:.1f} ± {std_dep:.1f}x",
            'node_path_str':     f"Node-Path: {node_path_grade}",
            'gene_str':          gene_str,
        }

        # ----- FastQC-style report assembly (L1 -> L2 -> L3 -> L4 order) -----
        logging.debug("Generating HTML report")

        # L1: Graph Overview (topology + depth/GC merged + topology graph)
        modules: List[dict] = [
            {
                'id': 'm-topology',
                'title': 'L1: Graph Overview',
                'status': topology_status,
                'note': '',
                'body_html': report_template.render_topology_body(
                    metrics, depth_gc=depth_gc, gc_ref_stats=gc_ref_stats,
                    graph_svg_path=l1_graph_svg),
            },
        ]

        # L2: Gene Completeness
        modules.append({
            'id': 'm-gene',
            'title': 'L2: Gene Completeness',
            'status': gene_status,
            'note': '',
            'body_html': report_template.render_gene_body(
                gene_summary, gene_svg_path=_blast_gene_svg),
        })

        if reads_available:
            # L3 Bandage quality map (fix6.5 L3 viz v1.1 P2)
            l3_graph_svg = None
            if getattr(args, 'bandage_image', False) and node_rows:
                l3_graph_svg = _generate_bandage_l3_quality(
                    gfa_path=effective_gfa,
                    l3_dir=os.path.join(output_dir, 'L3'),
                    node_rows=node_rows,
                    per_node_synthesis=per_node_synthesis,
                )

            # L3: Node-Path Assessment (v4.5: two-dimension framework + graph coloring)
            modules.append({
                'id': 'm-node-path',
                'title': 'L3: Node-Path Assessment',
                'status': node_path_grade,
                'note': '',
                'body_html': report_template.render_node_path_assessment_body(
                    node_rows, plots_dir, quality_svg_path=l3_graph_svg,
                    depth_clustering_png=None,
                    quadrant_svg_path=_quadrant_svg if os.path.isfile(_quadrant_svg) else None,
                    per_node_synthesis=per_node_synthesis),
            })

        # L4: Configuration Diversity
        if l4_diversity_summary:
            _n_ru = l4_diversity_summary.get('n_repeat_units', 0)
            _ccr_str = _format_capture_rate_for_log(l4_diversity_summary)
            _n_mis = l4_diversity_summary.get('n_misassembly_signals', 0)
            _s_audit = l4_diversity_summary.get('s_audit_status') or ''
            _l4_note = (f"{_n_ru} repeat unit(s), capture_rate={_ccr_str}, "
                        f"s_audit={_s_audit}, "
                        f"{_n_mis} misassembly signal(s)")
            if l4_diversity_summary.get('downgrade_reason'):
                _l4_note += f" — WARN: {l4_diversity_summary['downgrade_reason']}"
            modules.append({
                'id': 'm-l4-diversity',
                'title': 'L4: Configuration Diversity',
                'status': _diversity_grade,
                'note': _l4_note,
                'body_html': report_template.render_l4_diversity_body(
                    l4_diversity_summary, l4_dir,
                    repeat_svg_path=_blast_repeat_svg,
                    sample_name=sample_name),
            })
        elif reads_prep_done:
            modules.append({
                'id': 'm-l4-diversity',
                'title': 'L4: Configuration Diversity',
                'status': 'NOT_APPLICABLE',
                'note': 'Not applicable — no repeat units detected',
                'hide_status_badge': True,
                'show_status_in_nav': False,
                'body_html': (
                    '<p class="note">Configuration diversity is not applicable '
                    'for this sample (no repeat units / no recombination analysis).</p>'
                ),
            })

        # L5: Diagnostics (was L4)
        if unified_l5_results:
            _l5_status = _l5_disp_grade
            _l5_attr_counts: dict = {}
            for _r in _l5_disp_rows:
                for _code in str(_r.get('origin_sequence') or '').split(';'):
                    if _code:
                        _l5_attr_counts[_code] = _l5_attr_counts.get(_code, 0) + 1
            _l5_note = (', '.join(f'{k}={v}' for k, v in sorted(_l5_attr_counts.items()))
                        if _l5_attr_counts else '')
            modules.append({
                'id': 'm-l5-diag',
                'title': 'L5: Diagnostics',
                'status': _l5_status,
                'note': _l5_note,
                'hide_status_badge': True,
                'show_status_in_nav': False,
                'body_html': report_template.render_l5_diagnostics_body(
                    disposition_rows=_l5_disp_rows,
                    tsv_href='L5/L5_node_disposition.tsv'),
            })
            _final_l5_status = _l5_status
        elif node_rows:
            modules.append({
                'id': 'm-l5-diag',
                'title': 'L5: Diagnostics',
                'status': 'PASS',
                'note': 'No anomalous nodes or assessment units',
                'body_html': '<p class="note">All nodes and assessment units passed — no anomalies requiring diagnosis.</p>',
            })
            _final_l5_status = 'PASS'
        else:
            _final_l5_status = 'PASS'

        # fix5 A0: fold the L5 attribution grade into the overall grade.
        # overall = worst(L1, L2, L3, L4-completeness, L5-attribution). Only when
        # reads were processed (otherwise L5 did not run meaningfully).
        if reads_prep_done:
            overall_grade = scoring.compute_overall_grade(
                node_path_grade,
                topology_grade=topology_status,
                gene_grade=gene_status,
                diversity_grade=_diversity_grade_overall,
                diagnostics_grade=_final_l5_status,
            )
        if node_rows:
            logging.info("[L5] OK status=%s", _final_l5_status)
        else:
            logging.info("[L5] SKIPPED no node-path assessment")

        # T15: single write of overall_score.tsv with complete status (including L5)
        scoring.write_overall_score_tsv(
            node_path_grade, topology_status, gene_status,
            overall_grade, _overall_score_path,
            diversity_status=_diversity_grade,
            diagnostics_status=_final_l5_status,
        )

        # L6: Summary panel
        # T-P5-b (fix7.01 batch 1): feed the authoritative fix6.10 v3.1
        # disposition rows (L5_node_disposition) so the L6 summary reflects the
        # current architecture's disposition/primary_attribution, not the legacy
        # diag_label vocabulary.
        summary_data = scoring.collect_summary(
            topology_status, metrics,
            depth_gc_status, depth_gc,
            gene_status, gene_summary,
            node_path_grade, node_rows,
            overall_grade=overall_grade,
            l4_results=l5_results,
            free_node_results=free_node_results,
            sanity_check_failed=not sanity_passed,
            diversity_grade=_diversity_grade,
            disposition_rows=_l5_disp_rows,
        )
        modules.append({
            'id': 'm-summary',
            'title': 'L6: Summary',
            'status': overall_grade,
            'note': '',
            'body_html': report_template.render_summary_body(summary_data),
            # L-A5: L5/L6 panels keep machine status but do not display
            # PASS/WARN/FAIL badges or nav colours.
            'hide_status_badge': True,
            'show_status_in_nav': False,
        })

        report_context = {
            'sample_name': sample_name,
            'version': __version__,
            'timestamp': datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
            'overall_grade': overall_grade,
            'banner_stats': banner_stats,
            'modules': modules,
        }
        html_path = os.path.join(output_dir, 'assessment_report.html')
        report_template.generate_html_report(report_context, html_path)
        l5_threelayer.finalize_user_outputs(output_dir, keep_audit=keep_audit)
        l5_threelayer.cleanup_internal_scratch(output_dir, work_dir=work_dir)

        help_html_path = os.path.join(output_dir, 'assess_help.html')
        report_template.generate_help_html(
            help_html_path, sample_name=sample_name,
            support_threshold_ratio=support_threshold_ratio)
        logging.debug("HTML report %s", html_path)

        # ----- assess_data.txt & summary.txt -----
        gc_cell = depth_gc.get('gc_content')
        # Header already says (%); the cell keeps two decimals and no second sign.
        gc_cell_str = f'{gc_cell:.2f}' if gc_cell is not None else 'NA'
        mean_dep_str = f"{depth_gc.get('mean_depth', 0.0):.2f} ± {depth_gc.get('std_depth', 0.0):.2f}"
        data_modules = [
            {
                'title': 'L1: Graph Overview',
                'status': topology_status,
                'headers': ['Measure', 'Value'],
                'rows': [
                    ['Contigs', metrics['contig_count']],
                    ['Links', metrics['link_count']],
                    ['Total length (bp)', metrics['total_length']],
                    ['N50 contig (bp)', metrics['N50_contig']],
                    ['Is closed', metrics['is_closed']],
                    ['Hanging nodes (dangling)', metrics['hanging_nodes']],
                    ['Isolated nodes', metrics['isolated_nodes']],
                    ['Node type: isolated', metrics.get('node_type_isolated', 0)],
                    ['Node type: dangling', metrics.get('node_type_dangling', 0)],
                    ['Node type: simple', metrics.get('node_type_simple', 0)],
                    ['Node type: self_loop', metrics.get('node_type_self_loop', 0)],
                    ['Node type: self_loop_simple', metrics.get('node_type_self_loop_simple', 0)],
                    ['Node type: hub', metrics.get('node_type_hub', 0)],
                    ['Mean depth (GFA tag)', mean_dep_str],
                    ['GC content (%)', gc_cell_str],
                ],
            },
        ]
        if gene_summary is not None:
            data_modules.append({
                'title': 'L2: Gene Completeness',
                'status': gene_status,
                'headers': ['Gene', 'Status', 'Length_aligned', 'Identity'],
                'rows': [
                    [g['gene'], g['status'], g['length_aligned'], g['identity']]
                    for g in gene_summary.get('gene_rows', [])
                ],
            })
        if reads_available:
            data_modules.append({
                'title': 'L3: Node-Path Assessment',
                'status': node_path_grade,
                'headers': ['Unit_ID', 'Mode', 'Node_ID', 'Node_Length', 'R_FL', 'R_SP',
                            'N_Support', 'Threshold', 'Support_Verdict',
                            'VMR', 'Continuity_Verdict', 'Grade'],
                'rows': [
                    [r.get('unit_id', ''), r.get('bait_mode', ''),
                     r.get('node_id', ''),
                     r.get('node_length', r.get('bait_total_length', 0)),
                     r.get('n_R_FL', 0), r.get('n_R_SP', 0),
                     r.get('n_support', 0),
                     r.get('support_threshold', 0),
                     r.get('verdict_support', ''),
                     f"{r.get('depth_vmr', 0):.2f}" if r.get('depth_vmr') is not None and r.get('depth_vmr') != float('inf') else 'NA',
                     r.get('verdict_continuity', ''),
                     r.get('continuity_grade', '')]
                    for r in node_rows
                ],
            })
        if warnings:
            data_modules.append({
                'title': 'Summary',
                'status': overall_grade,
                'headers': ['Level', 'Layer', 'Category', 'Message'],
                'rows': [
                    [w['level'], w['layer'], w['category'], w['message']]
                    for w in warnings
                ],
            })

        report_template.write_assess_data_txt(
            os.path.join(output_dir, 'assess_data.txt'),
            __version__, data_modules
        )

        # P4-2: L1/assess_data.txt removed (redundant copy of root assess_data.txt)

        summary_rows = [
            (m['title'], m['status'])
            for m in modules
            if m['id'] not in ('m-warnings', 'm-summary', 'm-glossary')
        ]
        summary_rows.append(('OVERALL', overall_grade))
        report_template.write_summary_txt(
            os.path.join(output_dir, 'summary.txt'),
            sample_name, summary_rows
        )

        logging.debug("wrote assess_data.txt summary.txt warnings.tsv overall_score.tsv")
        _run_provenance = {
            'support_threshold_ratio': support_threshold_ratio,
            'graph_median_depth': l3_graph_median_depth if reads_prep_done else None,
            'support_threshold': (
                (l4_diversity_summary or {}).get('support_threshold')
                if l4_diversity_summary else
                (node_continuity.compute_support_threshold(
                    l3_graph_median_depth, support_threshold_ratio)
                 if reads_prep_done else None)
            ),
            'candidate_commit': candidate_commit,
            'database_manifest_sha256': _db_sha_hdr,
            'gfa': getattr(args, 'gfa', ''),
            'reads': getattr(args, 'reads', '') or '',
            'data_type': getattr(args, 'data_type', None) or 'hifi',
            'boundary_size': int(getattr(args, 'boundary_size', 3000)),
            'junction_margin': int(getattr(args, 'junction_margin', 1000)),
            'threads': int(getattr(args, 'threads', 4)),
        }
        l5_threelayer.write_output_manifest(
            output_dir,
            sample_id=sample_name,
            candidate_commit=candidate_commit,
            keep_audit=keep_audit,
            provenance=_run_provenance,
        )
        _user_products, _evidence_products = _product_index_lines(
            output_dir, l4_dir, html_path,
            os.path.join(output_dir, 'summary.txt'),
            os.path.join(output_dir, 'assess_data.txt'),
        )
        logging.info("[PRODUCTS] %s", _user_products)
        logging.info("[PRODUCTS] %s", _evidence_products)
        logging.info("[OVERALL] %s", overall_grade)
        logging.info("[END]")
        return overall_status
    finally:
        if os.path.isdir(work_dir):
            shutil.rmtree(work_dir, ignore_errors=True)


def _prepare_repeat_query_fasta(node_annotations: Dict, gfa_sequences: Dict, output_fasta: str) -> bool:
    """Extract repeat unit regions from GFA sequences into a FASTA file for Bandage BLAST.

    Supports two annotation formats:
    - v1.0 dict format: repeat_units = [{"unit_id": "RU0", "start": 0, "end": 6589, ...}, ...]
    - Legacy format: repeat_units = ["RU0", ...] with separate regions/repeat_regions field
    """
    entries = []
    for nid, anno in node_annotations.items():
        seq = gfa_sequences.get(nid, '')
        if not seq:
            continue
        for ru in anno.get('repeat_units', []):
            if isinstance(ru, dict):
                start = ru.get('start', 0)
                end = ru.get('end', 0)
                ru_id = ru.get('unit_id', ru.get('cluster_id', 'RU'))
                if 0 <= start < end <= len(seq) and (end - start) >= 100:
                    entries.append((f"{ru_id}_{nid}_{start}_{end}", seq[start:end]))
            elif isinstance(ru, str):
                regions = anno.get('regions', anno.get('repeat_regions', []))
                for i, (start, end) in enumerate(regions):
                    if 0 <= start < end <= len(seq) and (end - start) >= 100:
                        entries.append((f"{ru}_{nid}_{start}_{end}", seq[start:end]))
    if not entries:
        return False
    with open(output_fasta, 'w') as f:
        for name, seq in entries:
            f.write(f">{name}\n{seq}\n")
    return True


def _prepare_gene_query_fasta(gene_coordinates_tsv: str, gfa_sequences: Dict, output_fasta: str) -> bool:
    """Extract gene regions from GFA sequences into a FASTA file for Bandage BLAST."""
    entries = []
    if not os.path.isfile(gene_coordinates_tsv):
        return False
    with open(gene_coordinates_tsv, 'r') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            node = row.get('node', row.get('contig', ''))
            gene = row.get('gene', row.get('gene_name', ''))
            start = int(row.get('start', row.get('q_start', row.get('sstart', 0))))
            end = int(row.get('end', row.get('q_end', row.get('send', 0))))
            seq = gfa_sequences.get(node, '')
            if seq and 0 <= start < end <= len(seq) and gene:
                gene_seq = seq[start:end]
                if len(gene_seq) >= 50:
                    entries.append((f"{gene}_{node}", gene_seq))
    if not entries:
        return False
    with open(output_fasta, 'w') as f:
        for name, seq in entries:
            f.write(f">{name}\n{seq}\n")
    return True


def _generate_bandage_blast_images(gfa_path: str, output_dir: str,
                                    node_annotations: Optional[Dict] = None,
                                    gene_coordinates_tsv: Optional[str] = None,
                                    gfa_sequences: Optional[Dict] = None,
                                    work_dir: Optional[str] = None) -> Tuple[Optional[str], Optional[str]]:
    """Generate two Bandage BLAST visualization SVGs: repeats and genes."""
    bandage_exe = os.environ.get('BANDAGE_PATH') or shutil.which('Bandage')
    if not bandage_exe or not os.path.isfile(bandage_exe):
        if not shutil.which('Bandage'):
            logging.warning("  Bandage not found; skipping BLAST visualization")
            return None, None
        bandage_exe = 'Bandage'

    l2_dir = os.path.join(output_dir, 'L2')
    l4_dir = os.path.join(output_dir, 'L4')
    os.makedirs(l2_dir, exist_ok=True)
    os.makedirs(l4_dir, exist_ok=True)
    query_dir = work_dir if work_dir else output_dir
    os.makedirs(query_dir, exist_ok=True)

    repeat_svg = None
    gene_svg = None

    if node_annotations and gfa_sequences:
        repeat_fasta = os.path.join(query_dir, 'repeat_query.fasta')
        if _prepare_repeat_query_fasta(node_annotations, gfa_sequences, repeat_fasta):
            repeat_svg_path = os.path.join(l4_dir, 'bandage_repeats.svg')
            cmd = [bandage_exe, 'image', gfa_path, repeat_svg_path,
                   '--query', repeat_fasta,
                   '--colour', 'blastsolid',
                   '--height', '2000', '--width', '2000']
            try:
                subprocess.run(cmd, check=True, capture_output=True, timeout=120)
                repeat_svg = repeat_svg_path
                logging.info(f"  Bandage repeat map: {repeat_svg_path}")
            except Exception as e:
                logging.warning(f"  Bandage repeat map failed: {e}")

    if gene_coordinates_tsv and gfa_sequences:
        gene_fasta = os.path.join(query_dir, 'gene_query.fasta')
        if _prepare_gene_query_fasta(gene_coordinates_tsv, gfa_sequences, gene_fasta):
            gene_svg_path = os.path.join(l2_dir, 'bandage_genes.svg')
            cmd = [bandage_exe, 'image', gfa_path, gene_svg_path,
                   '--query', gene_fasta,
                   '--colour', 'blastsolid',
                   '--height', '2000', '--width', '2000']
            try:
                subprocess.run(cmd, check=True, capture_output=True, timeout=120)
                gene_svg = gene_svg_path
                logging.info(f"  Bandage gene map: {gene_svg_path}")
            except Exception as e:
                logging.warning(f"  Bandage gene map failed: {e}")

    return repeat_svg, gene_svg


def _write_l3_node_colors_csv(l3_dir: str, node_rows: List[Dict],
                               per_node_synthesis: Optional[Dict] = None) -> str:
    """Write l3_node_colors.csv for Bandage --colours.

    Color source: node_verdict (Het senior) from per_node_synthesis interior
    or node-bait rows.  PASS = #2E7D32; WARN = #EF6C00.
    L-A4: no OFF-MAIN colour. Isolated/dangling already surface as WARN.
    """
    csv_path = os.path.join(l3_dir, 'l3_node_colors.csv')
    os.makedirs(l3_dir, exist_ok=True)

    _PASS_COLOR = '#2E7D32'
    _WARN_COLOR = '#EF6C00'

    with open(csv_path, 'w', newline='', encoding='utf-8') as f:
        f.write('Name,Colour\n')
        if per_node_synthesis:
            for nid, pns in sorted(per_node_synthesis.items()):
                interior = pns.get('interior', {})
                grade = interior.get('continuity_grade', 'PASS')
                color = _WARN_COLOR if grade == 'WARN' else _PASS_COLOR
                f.write(f'{nid},{color}\n')
        else:
            for r in node_rows:
                if r.get('bait_mode') != 'node':
                    continue
                nid = r.get('node_id', '')
                grade = r.get('continuity_grade', 'PASS')
                color = _WARN_COLOR if grade == 'WARN' else _PASS_COLOR
                f.write(f'{nid},{color}\n')
    logging.info(f"  L3 node colors CSV: {csv_path}")
    return csv_path


def _generate_bandage_l3_quality(gfa_path: str, l3_dir: str,
                                  node_rows: List[Dict],
                                  per_node_synthesis: Optional[Dict] = None) -> Optional[str]:
    """Generate Bandage L3 quality SVG with node-verdict coloring."""
    bandage_exe = os.environ.get('BANDAGE_PATH') or shutil.which('Bandage')
    if not bandage_exe or not os.path.isfile(bandage_exe):
        if not shutil.which('Bandage'):
            logging.warning("  Bandage not found; L3 quality map skipped")
            csv_path = _write_l3_node_colors_csv(l3_dir, node_rows, per_node_synthesis)
            return None
        bandage_exe = 'Bandage'

    csv_path = _write_l3_node_colors_csv(l3_dir, node_rows, per_node_synthesis)
    svg_path = os.path.join(l3_dir, 'bandage_l3_quality.svg')

    cmd = [bandage_exe, 'image', gfa_path, svg_path,
           '--colours', csv_path,
           '--height', '2000', '--width', '2000',
           '--names', '--lengths']
    try:
        subprocess.run(cmd, check=True, capture_output=True, timeout=120)
        logging.info(f"  Bandage L3 quality map: {svg_path}")
        return svg_path
    except subprocess.CalledProcessError as e:
        logging.warning(f"  Bandage L3 quality map failed: {e}")
        return None
    except Exception as e:
        logging.warning(f"  Bandage L3 quality map failed: {e}")
        return None


def _generate_bandage_image(gfa_path: str, output_dir: str,
                             node_quadrants: Optional[Dict] = None) -> Optional[str]:
    """Call Bandage CLI to generate SVG visualization.

    If node_quadrants provided, also generates a color CSV for annotated visualization.
    Looks for Bandage in BANDAGE_PATH env var first, then falls back to PATH.
    """
    bandage_exe = os.environ.get('BANDAGE_PATH') or shutil.which('Bandage')
    if not bandage_exe or not os.path.isfile(bandage_exe):
        if not shutil.which('Bandage'):
            logging.warning("  Bandage not found (set BANDAGE_PATH or add to PATH); skipped")
            return None
        bandage_exe = 'Bandage'

    l1_dir = os.path.join(output_dir, 'L1')
    os.makedirs(l1_dir, exist_ok=True)
    svg_path = os.path.join(l1_dir, 'bandage_graph.svg')

    cmd = [bandage_exe, 'image', gfa_path, svg_path,
           '--height', '2000', '--width', '2000',
           '--names', '--lengths', '--depth']
    try:
        subprocess.run(cmd, check=True, capture_output=True)
        logging.info(f"  Bandage graph image: {svg_path}")
        return svg_path
    except subprocess.CalledProcessError as e:
        logging.warning(f"  Bandage image generation failed: {e}")
        return None
    except Exception as e:
        logging.warning(f"  Bandage image generation failed: {e}")
        return None
