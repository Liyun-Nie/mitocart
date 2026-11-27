#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Node Diagnostics Module for MitoCart v4.7

Implements a two-phase L4 diagnostics framework:

  Phase A — Free-node diagnosis (isolated + dangling unified)
    classify_free_nodes(): BLAST-based redundancy check (80% identity, 100bp aligned),
    depth_ratio alignment with L3 thresholds (LOW=0.20, HIGH=5.00), and dangling
    junction reliability analysis.

  Phase B — Main-graph D1xD2 scenario diagnosis
    diagnose_graph_anomalies(): holistic evaluation of WARN/FAIL units using all
    path D1/D2 context.  Four empirically-observed scenarios:
      S1 WARN_LOW + PASS  -> check hub path reliability + repeat false-positive
      S2 FAIL   + INSUFF  -> FALSE_CONNECTION (zero evidence)
      S3 PASS   + WARN    -> drill down to node-level D1/D2 in path
      S4 PASS   + FAIL    -> boundary-effect tolerance + repeat chimera check

Version: 4.7.0
Updated: 2026-05-14
"""

import logging
import os
import subprocess
import tempfile
from collections import defaultdict
from types import SimpleNamespace
from typing import Dict, List, Optional, Tuple

import numpy as np

# fix6.10 610-v3-C / D-610-10: BSE bridge window (same source as
# count_bridging_reads' default bridge_bp) drives the "evaluable" length floor.
from .node_continuity import UNIFORMITY_WINDOW_SIZE


# ---------------------------------------------------------------------------
# Phase A thresholds (aligned with L3)
# ---------------------------------------------------------------------------
DEPTH_RATIO_SUSPECT_LOW  = 0.20   # aligned with L3: 20% * graph_median_depth
DEPTH_RATIO_SUSPECT_HIGH = 5.00   # 500% * graph_median_depth (provisional)

# BLAST thresholds for Phase A sequence redundancy check
BLAST_IDENTITY_THRESHOLD  = 80.0  # percent (captures divergent paralog/foreign-like partial homology)
BLAST_ALIGN_LEN_THRESHOLD = 100   # bp

# unique_fraction audit channel (does not change numeric BLAST/k-mer behaviour)
UF_METHOD_BLAST = 'blast'
UF_METHOD_KMER = 'kmer'
UF_METHOD_NONE = 'none'
UF_STATUS_OK = 'ok'
UF_STATUS_BLAST_UNAVAILABLE = 'blast_unavailable'
UF_STATUS_MAKEBLASTDB_FAILED = 'makeblastdb_failed'
UF_STATUS_BLASTN_FAILED = 'blastn_failed'
UF_STATUS_SKIPPED = 'skipped'


def _record_uf_audit(
    audit: Optional[Dict[str, str]],
    method: str,
    status: str,
) -> None:
    """Fill the optional unique_fraction method/status channel in place."""
    if audit is None:
        return
    audit['method'] = method
    audit['status'] = status


# ---------------------------------------------------------------------------
# Phase A: Free-node diagnosis
# ---------------------------------------------------------------------------

def classify_free_nodes(
    gfa_sequences: Dict[str, str],
    node_rows: List[Dict],
    graph_median_depth: float,
    gene_assess_results: Optional[Dict] = None,
    work_dir: Optional[str] = None,
) -> List[Dict]:
    """
    Classify isolated and dangling nodes (Phase A).

    Decision tree:
      E2: BLAST self-alignment — if isolated node sequence hits any connected
          node with identity >= 80% and aligned_len >= 100bp -> REPEAT_REDUNDANT
      E1: depth_ratio outside [0.20, 5.00] -> LOW_DEPTH_SUSPECT or HIGH_DEPTH_SUSPECT
          (HIGH continues to E3 for plastid check)
      E3: gene content — mt genes -> UNIQUE_MT_FRAGMENT; pt-only -> PLASTID_CONTAMINATION
          no genes -> UNKNOWN_ORIGIN

    For dangling nodes with a 'dangling_link' bait in node_rows, the junction
    D1/D2 verdict is additionally evaluated and stored in the result.

    Args:
        gfa_sequences:        {node_id: sequence}
        node_rows:            Output rows from assess_node_continuity
        graph_median_depth:   Graph-wide median depth (for depth_ratio threshold)
        gene_assess_results:  {node_id: {mt_genes: [...], pt_genes: [...]}}
        work_dir:             Scratch directory for BLAST; uses tempfile if None

    Returns:
        List of diagnosis dicts (one per isolated/dangling node).
    """
    # Classify nodes into isolated/dangling/connected
    # 610-T-B-ripple: read topology from the dedicated graph_topology column
    # (no longer from the support verdict, which now holds only the support fact).
    node_type_map: Dict[str, str] = {}  # node_id -> 'isolated'/'dangling'/'connected'
    for row in node_rows:
        nid = row.get('node_id', '')
        gt = row.get('graph_topology', '')
        if not nid or nid in node_type_map:
            continue
        if gt == 'isolated':
            node_type_map[nid] = 'isolated'
        elif gt == 'dangling':
            node_type_map[nid] = 'dangling'
        else:
            node_type_map[nid] = 'connected'

    free_nodes = {nid: t for nid, t in node_type_map.items()
                  if t in ('isolated', 'dangling')}
    connected_nodes = [nid for nid, t in node_type_map.items() if t == 'connected']

    if not free_nodes:
        return []

    # Aggregate per-node metrics from node_rows (use node bait rows only)
    node_metrics: Dict[str, Dict] = {}
    for row in node_rows:
        nid = row.get('node_id', '')
        bm = row.get('bait_mode', '')
        if not nid or bm != 'node':
            continue
        node_metrics[nid] = {
            'depth_ratio': row.get('depth_ratio_to_median'),
            'n_R_FL': row.get('n_R_FL', 0),
            'n_R_SP': row.get('n_R_SP', 0),
            'node_mean_depth': row.get('node_mean_depth', 0),
        }

    # Collect dangling_link bait rows for junction reliability
    dangling_link_rows: Dict[str, Dict] = {}
    for row in node_rows:
        nid = row.get('node_id', '')
        bm = row.get('bait_mode', '')
        if nid in free_nodes and bm == 'path link':
            dangling_link_rows[nid] = row

    # Run BLAST self-alignment for redundancy check (E2) — returns unique fractions
    uf_audit: Dict[str, str] = {}
    unique_fractions: Dict[str, float] = _blast_redundancy_check(
        gfa_sequences, free_nodes, connected_nodes, work_dir, audit=uf_audit
    )
    uf_method = uf_audit.get('method', UF_METHOD_NONE)
    uf_status = uf_audit.get('status', UF_STATUS_SKIPPED)

    results = []

    for nid, node_type in free_nodes.items():
        seq = gfa_sequences.get(nid, '')
        metrics = node_metrics.get(nid, {})
        depth_ratio = metrics.get('depth_ratio')
        dr_str = f"{depth_ratio:.3f}" if depth_ratio is not None else 'NA'

        mt_genes = (gene_assess_results or {}).get(nid, {}).get('mt_genes', [])
        pt_genes = (gene_assess_results or {}).get(nid, {}).get('pt_genes', [])
        has_mt = len(mt_genes) > 0
        has_pt = len(pt_genes) > 0

        # --- E2: unique_fraction criterion ---
        unique_frac = unique_fractions.get(nid, 1.0)
        # COMPLEX_UNLINKED_MT: large node with mt genes and non-trivial unique content
        if len(seq) > 50000 and has_mt and unique_frac >= 0.10:
            diag_label = 'COMPLEX_UNLINKED_MT'
            evidence = (f"Large isolated node ({len(seq):,}bp) with mt gene(s): "
                        f"{', '.join(mt_genes[:3])}. unique_fraction={unique_frac:.2f}. "
                        f"depth_ratio={dr_str}. Likely unlinked complex mitochondrial region.")
            suggested_action = "Retain; large unique MT fragment. Investigate graph connectivity."
        elif unique_frac == 0.0:
            diag_label = 'REPEAT_REDUNDANT'
            evidence = (f"Completely covered by connected nodes. unique_fraction=0.00. "
                        f"depth_ratio={dr_str}. Safe to remove.")
            suggested_action = "Remove; fully redundant copy with no unique sequence."
        elif unique_frac < 0.10:
            diag_label = 'MOSTLY_REDUNDANT'
            evidence = (f"unique_fraction={unique_frac:.2f} (< 10% unique sequence). "
                        f"Mostly redundant with connected nodes. depth_ratio={dr_str}.")
            suggested_action = "Review unique regions before removal."
        # --- E1: depth_ratio LOW ---
        elif depth_ratio is not None and depth_ratio < DEPTH_RATIO_SUSPECT_LOW:
            diag_label = 'LOW_DEPTH_SUSPECT'
            evidence = (f"depth_ratio={dr_str} < {DEPTH_RATIO_SUSPECT_LOW} "
                        f"(< 20% of graph median). Depth too low for mitochondrial origin.")
            suggested_action = "Remove; insufficient depth for mt classification."
        # --- E1: depth_ratio HIGH + E3 ---
        elif depth_ratio is not None and depth_ratio > DEPTH_RATIO_SUSPECT_HIGH:
            if has_pt and not has_mt:
                diag_label = 'PLASTID_CONTAMINATION'
                evidence = (f"depth_ratio={dr_str} > {DEPTH_RATIO_SUSPECT_HIGH} "
                            f"(> 500% of graph median) AND plastid gene(s) detected: "
                            f"{', '.join(pt_genes[:3])}. No mt genes found.")
                suggested_action = "Remove; plastid-derived sequence (MTPT/chloroplast contamination)."
            else:
                # High depth but no clear plastid evidence -> check mt genes
                if has_mt:
                    diag_label = 'UNIQUE_MT_FRAGMENT'
                    evidence = (f"depth_ratio={dr_str} (elevated), mt gene(s): "
                                f"{', '.join(mt_genes[:3])}. High depth may reflect repeat region.")
                    suggested_action = "Retain; mt gene content confirmed. Inspect for repeat duplication."
                else:
                    diag_label = 'UNKNOWN_ORIGIN'
                    evidence = (f"depth_ratio={dr_str} (elevated), no diagnostic gene hits. "
                                "Origin unclear; may be repeat region or unresolved duplication.")
                    suggested_action = "Manual review required."
        # --- E3: gene content (normal depth range) ---
        else:
            if has_mt:
                diag_label = 'UNIQUE_MT_FRAGMENT'
                evidence = (f"Non-redundant isolated/dangling node with mt gene(s): "
                            f"{', '.join(mt_genes[:3])}. depth_ratio={dr_str}.")
                suggested_action = "Retain; unique mitochondrial sequence."
            elif has_pt and not has_mt:
                diag_label = 'PLASTID_CONTAMINATION'
                evidence = (f"Plastid gene(s): {', '.join(pt_genes[:3])}; no mt genes. "
                            f"depth_ratio={dr_str}.")
                suggested_action = "Remove; plastid-derived sequence."
            else:
                diag_label = 'UNKNOWN_ORIGIN'
                evidence = (f"No diagnostic gene hits. depth_ratio={dr_str}. "
                            "Cannot determine origin from available evidence.")
                suggested_action = "Manual review required. Check gene content and graph context."

        row_out: Dict = {
            'node_id': nid,
            'node_type': node_type,
            'node_length': len(seq),
            'diag_label': diag_label,
            'depth_ratio': dr_str,
            'unique_fraction': unique_frac,
            'unique_fraction_method': uf_method,
            'unique_fraction_status': uf_status,
            'mt_genes': ';'.join(mt_genes),
            'pt_genes': ';'.join(pt_genes),
            'blast_redundant': unique_frac < 1.0,
            'evidence_summary': evidence,
            'suggested_action': suggested_action,
        }

        # Additional dangling junction analysis
        if node_type == 'dangling' and nid in dangling_link_rows:
            jrow = dangling_link_rows[nid]
            jvs = jrow.get('verdict_support', '')
            jvc = jrow.get('verdict_continuity', '')
            junction_reliable = ('PASS' in jvs or 'WARN' in jvs) and 'FAIL' not in jvc
            row_out['junction_verdict_support'] = jvs
            row_out['junction_verdict_continuity'] = jvc
            row_out['junction_reliable'] = junction_reliable
            if not junction_reliable:
                row_out['junction_note'] = (
                    f"Junction link D1={jvs}, D2={jvc}: unreliable. "
                    "Treat as free (isolated) node for diagnostic purposes."
                )
            else:
                row_out['junction_note'] = (
                    f"Junction link D1={jvs}, D2={jvc}: passes. "
                    "Verify junction is not a repeat-induced false positive "
                    "(check sibling neighbor for shared repeats at junction boundary)."
                )

        results.append(row_out)

    if results:
        counts = defaultdict(int)
        for r in results:
            counts[r['diag_label']] += 1
        logging.info(
            "  Phase A free-node diagnostics: %d node(s)",
            len(results),
        )
        logging.debug(
            "  Phase A free-node diagnostics: %d node(s) — %s",
            len(results),
            ', '.join(f'{k}={v}' for k, v in sorted(counts.items()))
        )

    return results


def build_adjacency_warnings(
    gfa_links: Optional[List],
    free_node_results: Optional[List[Dict]] = None,
    contaminant_nodes: Optional[set] = None,
) -> Dict[str, str]:
    """fix6.9 T7-③: propagate adjacency warnings to connected nodes.

    A connected node that is graph-adjacent to a dangling / REPEAT_REDUNDANT /
    PLASTID_CONTAMINATION node gets ``WARN_ADJACENT_TO_FREE`` or
    ``WARN_ADJACENT_TO_CONTAMINANT`` (contaminant takes priority). Consumed by the
    §2A Tier5 ``warn_adjacent`` factor. Returns {node_id: warn_code}.
    """
    adj: Dict[str, set] = defaultdict(set)
    for lk in (gfa_links or []):
        if len(lk) >= 4:
            fn, tn = lk[0], lk[2]
            if fn and tn:
                adj[fn].add(tn)
                adj[tn].add(fn)

    problem: Dict[str, str] = {}  # node -> 'CONTAMINANT' | 'FREE'
    for fr in (free_node_results or []):
        nid = fr.get('node_id', '')
        if not nid:
            continue
        diag = fr.get('diag_label', '')
        ntype = fr.get('node_type', '')
        if diag == 'PLASTID_CONTAMINATION':
            problem[nid] = 'CONTAMINANT'
        elif diag == 'REPEAT_REDUNDANT' or ntype == 'dangling':
            problem.setdefault(nid, 'FREE')
    for nid in (contaminant_nodes or set()):
        if nid:
            problem[nid] = 'CONTAMINANT'

    warn: Dict[str, str] = {}
    for prob_node, kind in problem.items():
        code = ('WARN_ADJACENT_TO_CONTAMINANT' if kind == 'CONTAMINANT'
                else 'WARN_ADJACENT_TO_FREE')
        for nb in adj.get(prob_node, ()):  # connected neighbours only
            if nb in problem:
                continue  # neighbour is itself a problem node; not "adjacent-to"
            if warn.get(nb) == 'WARN_ADJACENT_TO_CONTAMINANT':
                continue  # contaminant warning already dominates
            warn[nb] = code
    return warn


def _blast_redundancy_check(
    gfa_sequences: Dict[str, str],
    free_nodes: Dict[str, str],
    connected_nodes: List[str],
    work_dir: Optional[str],
    audit: Optional[Dict[str, str]] = None,
) -> Dict[str, float]:
    """
    Run blastn of free-node sequences against connected-node sequences.

    Returns {node_id: unique_fraction} where unique_fraction is the fraction
    of the node's sequence NOT covered by any BLAST hit to connected nodes.
    Nodes with no hits get unique_fraction=1.0.

    Optional ``audit`` is filled in-place with ``method`` and ``status`` so
    BLAST vs k-mer fallback is recorded without changing the numeric return.
    """
    if not free_nodes or not connected_nodes:
        _record_uf_audit(audit, UF_METHOD_NONE, UF_STATUS_SKIPPED)
        return {}

    # Check that BLAST is available
    try:
        subprocess.run(['blastn', '-version'], capture_output=True, check=True)
        subprocess.run(['makeblastdb', '-version'], capture_output=True, check=True)
    except (FileNotFoundError, subprocess.CalledProcessError):
        logging.warning(
            "  Phase A: BLAST not available, falling back to k-mer overlap for redundancy check."
        )
        _record_uf_audit(audit, UF_METHOD_KMER, UF_STATUS_BLAST_UNAVAILABLE)
        return _kmer_redundancy_fallback(gfa_sequences, free_nodes, connected_nodes)

    use_tmp = work_dir is None
    tmp_obj = tempfile.mkdtemp(prefix='mitocart_phaseA_') if use_tmp else None
    blast_dir = tmp_obj if use_tmp else work_dir
    os.makedirs(blast_dir, exist_ok=True)

    try:
        # Write connected-node sequences as the BLAST database
        db_fasta = os.path.join(blast_dir, 'connected_nodes.fasta')
        with open(db_fasta, 'w') as f:
            for nid in connected_nodes:
                seq = gfa_sequences.get(nid, '')
                if seq:
                    f.write(f'>{nid}\n{seq}\n')

        db_path = os.path.join(blast_dir, 'connected_db')
        result = subprocess.run(
            ['makeblastdb', '-in', db_fasta, '-dbtype', 'nucl', '-out', db_path],
            capture_output=True, text=True
        )
        if result.returncode != 0:
            logging.warning(f"  Phase A: makeblastdb failed: {result.stderr[:200]}")
            _record_uf_audit(audit, UF_METHOD_KMER, UF_STATUS_MAKEBLASTDB_FAILED)
            return _kmer_redundancy_fallback(gfa_sequences, free_nodes, connected_nodes)

        # Write free-node query FASTA
        query_fasta = os.path.join(blast_dir, 'free_nodes.fasta')
        with open(query_fasta, 'w') as f:
            for nid in free_nodes:
                seq = gfa_sequences.get(nid, '')
                if seq:
                    f.write(f'>{nid}\n{seq}\n')

        blast_out = os.path.join(blast_dir, 'free_vs_connected.blast')
        result = subprocess.run(
            ['blastn', '-task', 'blastn',
             '-query', query_fasta,
             '-db', db_path,
             '-out', blast_out,
             '-outfmt', '6 qseqid sseqid pident length qstart qend',
             '-evalue', '1e-6',
             '-word_size', '11',
             '-dust', 'no',
             '-max_target_seqs', '10'],
            capture_output=True, text=True
        )
        if result.returncode != 0:
            logging.warning(f"  Phase A: blastn failed: {result.stderr[:200]}")
            _record_uf_audit(audit, UF_METHOD_KMER, UF_STATUS_BLASTN_FAILED)
            return _kmer_redundancy_fallback(gfa_sequences, free_nodes, connected_nodes)

        # Build coverage sets per query node using qstart/qend positions
        covered_positions: Dict[str, set] = {}
        if os.path.exists(blast_out):
            with open(blast_out) as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) < 6:
                        continue
                    qid = parts[0]
                    try:
                        pident = float(parts[2])
                        align_len = int(parts[3])
                        qstart = int(parts[4])
                        qend = int(parts[5])
                    except ValueError:
                        continue
                    if pident >= BLAST_IDENTITY_THRESHOLD and align_len >= BLAST_ALIGN_LEN_THRESHOLD:
                        if qid not in covered_positions:
                            covered_positions[qid] = set()
                        qs = min(qstart, qend) - 1  # convert to 0-indexed
                        qe = max(qstart, qend)
                        covered_positions[qid].update(range(qs, qe))
                        logging.debug(
                            f"  Phase A BLAST: {qid} hits connected graph "
                            f"(pident={pident:.1f}%, len={align_len}bp)"
                        )

        # Compute unique_fraction for each free node
        unique_fracs: Dict[str, float] = {}
        for nid in free_nodes:
            seq_len = len(gfa_sequences.get(nid, ''))
            if seq_len == 0:
                unique_fracs[nid] = 1.0
                continue
            covered = covered_positions.get(nid, set())
            covered_len = len(covered)
            unique_fracs[nid] = 1.0 - min(covered_len / seq_len, 1.0)
        _record_uf_audit(audit, UF_METHOD_BLAST, UF_STATUS_OK)
        return unique_fracs

    finally:
        if use_tmp and tmp_obj and os.path.isdir(tmp_obj):
            import shutil
            shutil.rmtree(tmp_obj, ignore_errors=True)


def _kmer_redundancy_fallback(
    gfa_sequences: Dict[str, str],
    free_nodes: Dict[str, str],
    connected_nodes: List[str],
    kmer_size: int = 31,
    overlap_threshold: float = 0.80,
) -> Dict[str, float]:
    """Fallback k-mer overlap when BLAST is unavailable. Returns {node_id: unique_fraction}."""
    connected_kmers: set = set()
    for nid in connected_nodes:
        seq = gfa_sequences.get(nid, '').upper()
        for i in range(len(seq) - kmer_size + 1):
            connected_kmers.add(seq[i:i + kmer_size])

    unique_fracs: Dict[str, float] = {}
    for nid in free_nodes:
        seq = gfa_sequences.get(nid, '').upper()
        if len(seq) < kmer_size:
            unique_fracs[nid] = 1.0
            continue
        n = len(seq) - kmer_size + 1
        shared = sum(1 for i in range(n) if seq[i:i + kmer_size] in connected_kmers)
        shared_frac = shared / n if n > 0 else 0.0
        unique_fracs[nid] = 1.0 - min(shared_frac, 1.0)
    return unique_fracs


# ---------------------------------------------------------------------------
# Phase B: Main-graph D1xD2 scenario diagnosis
# ---------------------------------------------------------------------------

def diagnose_graph_anomalies(
    node_rows: List[Dict],
    graph_median_depth: float,
) -> List[Dict]:
    """
    Diagnose anomalous assessment units in the main graph (Phase B).

    Applies holistic evaluation: for each WARN/FAIL unit, collects D1/D2 context
    from ALL paths that share the same hub node before making a diagnosis.

    Scenarios (empirically observed in 508 L3 rows across Oryza v14 + Pilot):
      S1: D1=WARN_LOW_SUPPORT  + D2=PASS_CONTINUOUS
          -> check: (a) does any sibling path pass D1/D2? (b) junction repeat?
          -> LOW_FREQUENCY_CONFORMER / REPEAT_FALSE_POSITIVE / UNRELIABLE_PATH
      S2: D1=WARN_NO_SUPPORT   (any D2)
          -> FALSE_CONNECTION (zero evidence path)
      S3: (legacy, fix6 retired WARN_DISCONTINUOUS — kept for residual data)
          -> drill into sibling nodes; NODE_DEPTH_ANOMALY or DEPTH_HETEROGENEOUS
      S4: D1=PASS_SUPPORT      + D2=WARN_ZERO_WINDOWS
          -> boundary-zero tolerance (< 3 anchor zeros) -> BOUNDARY_EFFECT
          -> otherwise: check repeat -> REPEAT_CHIMERIC or DEPTH_ANOMALY

    Args:
        node_rows:          Output of assess_node_continuity (all rows)
        graph_median_depth: Graph-wide median depth

    Returns:
        List of diagnostic dicts.
    """
    if not node_rows or graph_median_depth <= 0:
        return []

    _diag_ratio = node_rows[0].get('support_threshold_ratio', 0.20)
    threshold = node_rows[0].get(
        'support_threshold',
        max(3, int(float(graph_median_depth) * float(_diag_ratio))))

    # Build hub sibling map: hub_node_id -> list of all path rows for that hub
    hub_path_rows: Dict[str, List[Dict]] = defaultdict(list)
    for row in node_rows:
        if row.get('unit_type') == 'hub_path':
            hub_id = row.get('node_id', '')
            if hub_id:
                hub_path_rows[hub_id].append(row)

    # Build node verdict lookup for cross-referencing (node-type rows only)
    _node_verdict_map: Dict[str, Dict] = {}
    for row in node_rows:
        if row.get('bait_mode') == 'node':
            nid = row.get('node_id', '')
            if nid:
                _node_verdict_map[nid] = {
                    'verdict_support': row.get('verdict_support', ''),
                    'verdict_continuity': row.get('verdict_continuity', ''),
                    'bait_id': row.get('bait_id', ''),
                    'unit_id': row.get('unit_id', ''),
                }

    results = []

    for row in node_rows:
        verdict_s = row.get('verdict_support', '')
        verdict_c = row.get('verdict_continuity', '')
        unit_type = row.get('unit_type', '')
        n_support = row.get('n_support', 0)
        zero_frac = row.get('zero_window_frac', 0) or 0
        upstream_anchor = row.get('upstream_anchor_depth', None)
        downstream_anchor = row.get('downstream_anchor_depth', None)

        # Skip structural topology (isolated/dangling/off-main) — handled by
        # Phase A / L5. 610-T-B-ripple: read the dedicated graph_topology column
        # instead of the support verdict (which now carries only the support fact).
        if row.get('graph_topology', '') in ('isolated', 'dangling', 'off_main'):
            continue

        # Determine if this unit needs Phase B diagnosis
        # fix6 F-L3-7: WARN_DISCONTINUOUS retired; kept in list for residual data
        needs_diag = (
            'WARN' in verdict_s or
            verdict_c in ('WARN_ZERO_WINDOWS', 'WARN_DISCONTINUOUS',
                          'WARN_INSUFFICIENT_COVERAGE', 'WARN_BOUNDARY_PARTIAL',
                          'WARN_LOW_COVERAGE_WINDOWS')
        )
        if not needs_diag:
            continue

        # ----- S2: WARN_NO_SUPPORT (any D2) -> FALSE_CONNECTION -----
        if verdict_s == 'WARN_NO_SUPPORT':
            results.append(_build_phase_b_row(
                row, 'FALSE_CONNECTION', threshold,
                evidence=(
                    f"D1={verdict_s}, D2={verdict_c}. Zero read support and zero depth coverage. "
                    "Assembly algorithm introduced a link with no read evidence spanning this path. "
                    "Typical cause: graph assembler forced a connection without read support, "
                    "or GFA preprocessing error (verify preprocessed.gfa integrity)."
                ),
                action="Verify GFA preprocessing. If intact, remove this path/link; it is unsupported.",
            ))
            continue

        # ----- S1: WARN_LOW_SUPPORT + PASS_CONTINUOUS -----
        if verdict_s == 'WARN_LOW_SUPPORT' and verdict_c == 'PASS_CONTINUOUS':
            hub_id = row.get('node_id', '')
            siblings = hub_path_rows.get(hub_id, [])

            # Check if any sibling path passes D1 and D2
            sibling_passes = [
                s for s in siblings
                if s.get('unit_id') != row.get('unit_id')
                and s.get('verdict_support') == 'PASS_SUPPORT'
                and s.get('verdict_continuity') == 'PASS_CONTINUOUS'
            ]
            max_sib_support = max(
                (s.get('n_support', 0) for s in siblings if s.get('unit_id') != row.get('unit_id')),
                default=0
            )

            if sibling_passes:
                # Hub path has a reliable sibling -> this path is a low-frequency variant
                # (could also be repeat false-positive; flag for manual repeat check)
                freq = n_support / (max_sib_support + n_support) if (max_sib_support + n_support) > 0 else 0
                results.append(_build_phase_b_row(
                    row, 'LOW_FREQUENCY_CONFORMER', threshold,
                    evidence=(
                        f"D1={verdict_s}, D2={verdict_c}. n_support={n_support} "
                        f"(threshold={threshold:.0f}). Sibling path(s) pass D1/D2 "
                        f"(max_sibling_support={max_sib_support:.0f}). "
                        f"Path frequency ~{freq:.2f}. "
                        "Could be low-frequency conformer OR repeat-induced false positive at junction."
                    ),
                    action=(
                        "Verify: (1) junction boundary does not share repeats with sibling path "
                        "junctions (BLAST junction regions vs sibling). "
                        "(2) If repeat confirmed -> REPEAT_FALSE_POSITIVE; "
                        "if no repeat -> LOW_FREQUENCY_CONFORMER is valid."
                    ),
                    extra={'max_sibling_support': max_sib_support, 'n_siblings': len(siblings)}
                ))
            elif max_sib_support >= threshold:
                # Sibling has support but doesn't pass continuity check
                results.append(_build_phase_b_row(
                    row, 'UNRELIABLE_PATH', threshold,
                    evidence=(
                        f"D1={verdict_s}, D2={verdict_c}. n_support={n_support} "
                        f"(threshold={threshold:.0f}). No sibling path passes both D1 and D2. "
                        "Connection relationship is unreliable."
                    ),
                    action="Flag for manual inspection. Verify hub node integrity.",
                    extra={'max_sibling_support': max_sib_support, 'n_siblings': len(siblings)}
                ))
            else:
                # All siblings also low-support -> likely repeat-induced misassembly
                results.append(_build_phase_b_row(
                    row, 'REPEAT_MISASSEMBLY_SUSPECT', threshold,
                    evidence=(
                        f"D1={verdict_s}, D2={verdict_c}. n_support={n_support} "
                        f"(threshold={threshold:.0f}). All siblings also have low support "
                        f"(max={max_sib_support:.0f}). "
                        "Likely repeat-sequence-induced misassembly path. "
                        "Not confirmed as low-frequency conformer."
                    ),
                    action=(
                        "Inspect node for repeat content. Check if mt gene content supports "
                        "this node. If no mt evidence, consider as misassembled."
                    ),
                    extra={'max_sibling_support': max_sib_support, 'n_siblings': len(siblings)}
                ))
            continue

        # ----- S4: PASS_SUPPORT + WARN_ZERO/LOW_WINDOWS -----
        if verdict_s == 'PASS_SUPPORT' and verdict_c in ('WARN_ZERO_WINDOWS', 'WARN_LOW_COVERAGE_WINDOWS'):
            up_near_zero = (upstream_anchor is not None and
                            upstream_anchor != 'NA' and
                            float(upstream_anchor) < 1.0)
            down_near_zero = (downstream_anchor is not None and
                              downstream_anchor != 'NA' and
                              float(downstream_anchor) < 1.0)
            is_boundary_effect = (up_near_zero or down_near_zero) and zero_frac < 0.05

            # Format anchor depths to 4 decimal places
            _up_str = f"{float(upstream_anchor):.4f}" if upstream_anchor not in (None, 'NA') else 'NA'
            _dn_str = f"{float(downstream_anchor):.4f}" if downstream_anchor not in (None, 'NA') else 'NA'

            # Zero window source node attribution
            _zw_src_raw = row.get('zero_window_source_nodes', [])
            _zw_src = [s.strip() for s in _zw_src_raw.split(',') if s.strip()] if isinstance(_zw_src_raw, str) else (_zw_src_raw or [])
            _zw_src_text = f"Zero window source: {', '.join(_zw_src)}." if _zw_src else ''

            # Cross-reference source nodes with node-level verdicts
            _related_warns = []
            for _src_nid in _zw_src:
                _nv = _node_verdict_map.get(_src_nid)
                if _nv and ('WARN' in _nv.get('verdict_support', '') or 'WARN' in _nv.get('verdict_continuity', '')):
                    _related_warns.append(
                        f"Source node {_src_nid} is independently diagnosed as WARN "
                        f"({_nv.get('bait_id', '')}, D1={_nv['verdict_support']})."
                    )
            _related_text = ' '.join(_related_warns) if _related_warns else ''
            _attribution = ''
            if _related_text:
                _attribution = f" {_related_text} Path depth anomaly is attributable to this problematic constituent node."

            if is_boundary_effect:
                results.append(_build_phase_b_row(
                    row, 'BOUNDARY_EFFECT', threshold,
                    evidence=(
                        f"D1={verdict_s}, D2={verdict_c}. n_support={n_support}, "
                        f"zero_window_frac={zero_frac:.4f}. {_zw_src_text} "
                        f"upstream_anchor_depth={_up_str}, downstream_anchor_depth={_dn_str}. "
                        "Zero windows concentrated at path boundary (anchor region near 0). "
                        "Consistent with boundary truncation effect — tolerable."
                    ),
                    action="No action required. Boundary zero windows within tolerance.",
                ))
            else:
                _het = row.get('het_verdict', '')
                # fix6.9 T1/T12: het is now a DESCRIPTIVE verdict; this Phase-B
                # (appendix) note only records that an alternative-haplotype window
                # is present — causation (misassembly/config/polymorphism) is the
                # L5 §2A engine's call (L5_node_disposition), not Phase B.
                if _het == 'ALT_HAPLOTYPE_MAJOR':
                    results.append(_build_phase_b_row(
                        row, 'ALT_HAPLOTYPE_WINDOW', threshold,
                        evidence=(
                            f"D1={verdict_s}, D2={verdict_c}. n_support={n_support}, "
                            f"zero_window_frac={zero_frac:.4f}. {_zw_src_text} "
                            f"Het verdict: ALT_HAPLOTYPE_MAJOR (alt freq >= 0.5). "
                            "See L5 node disposition for causal attribution."
                            f"{_attribution}"
                        ),
                        action="See L5 disposition (LOCAL_MISASSEMBLY / ALT_CONFIG / HET_AMBIGUOUS).",
                    ))
                elif _het == 'ALT_HAPLOTYPE_MINOR':
                    results.append(_build_phase_b_row(
                        row, 'ALT_HAPLOTYPE_WINDOW', threshold,
                        evidence=(
                            f"D1={verdict_s}, D2={verdict_c}. n_support={n_support}, "
                            f"zero_window_frac={zero_frac:.4f}. {_zw_src_text} "
                            f"Het verdict: ALT_HAPLOTYPE_MINOR (0.2 <= alt freq < 0.5). "
                            "See L5 node disposition for causal attribution."
                            f"{_attribution}"
                        ),
                        action="See L5 disposition (ALT_CONFIG / POLYMORPHISM / HET_AMBIGUOUS).",
                    ))
                elif _related_warns:
                    results.append(_build_phase_b_row(
                        row, 'INHERITED_NODE_ANOMALY', threshold,
                        evidence=(
                            f"D1={verdict_s}, D2={verdict_c}. n_support={n_support}, "
                            f"zero_window_frac={zero_frac:.4f}. {_zw_src_text} "
                            f"upstream_anchor_depth={_up_str}, downstream_anchor_depth={_dn_str}. "
                            f"{_related_text} "
                            "Depth anomaly inherited from problematic constituent node."
                        ),
                        action="Diagnose the source node first; path anomaly is secondary.",
                    ))
                else:
                    results.append(_build_phase_b_row(
                        row, 'DEPTH_ANOMALY', threshold,
                        evidence=(
                            f"D1={verdict_s}, D2={verdict_c}. n_support={n_support}, "
                            f"zero_window_frac={zero_frac:.4f}. {_zw_src_text} "
                            f"upstream_anchor_depth={_up_str}, downstream_anchor_depth={_dn_str}. "
                            "Significant zero-depth windows not limited to boundary. "
                            "Possible repeat-induced chimeric assembly or depth discontinuity."
                            f"{_attribution}"
                        ),
                        action=(
                            "Inspect depth plot. Check whether zero windows overlap with "
                            "sibling path junctions containing shared repeats. "
                            "If repeat confirmed -> REPEAT_CHIMERIC; else manual review."
                        ),
                    ))
            continue

        # ----- S3: PASS_SUPPORT + WARN_DISCONTINUOUS -----
        if verdict_s == 'PASS_SUPPORT' and verdict_c == 'WARN_DISCONTINUOUS':
            # Drill down into sibling node bait rows to locate the anomalous node
            hub_id = row.get('node_id', '')
            sibling_node_issues = []
            for srow in node_rows:
                if srow.get('unit_type') == 'hub_path':
                    continue
                snid = srow.get('node_id', '')
                # Check if this node participates in the same hub path
                # (approximation: look for nodes linked by unit_id prefix)
                svs = srow.get('verdict_support', '')
                svc = srow.get('verdict_continuity', '')
                if ('WARN' in svs or 'WARN' in svc):
                    if snid and snid != hub_id:
                        sibling_node_issues.append(
                            f"{snid}(D1={svs},D2={svc})"
                        )

            vmr = row.get('depth_vmr') or 0
            if sibling_node_issues:
                results.append(_build_phase_b_row(
                    row, 'NODE_DEPTH_ANOMALY', threshold,
                    evidence=(
                        f"D1={verdict_s}, D2={verdict_c}. VMR={vmr:.1f}. "
                        f"Path-level depth discontinuity. Related node anomalies: "
                        f"{'; '.join(sibling_node_issues[:5])}. "
                        "The path-level WARN may originate from a specific node's poor D1/D2."
                    ),
                    action=(
                        "Inspect individual node D1/D2 results. The anomalous node "
                        "within this path is the root cause of path-level WARN."
                    ),
                ))
            else:
                results.append(_build_phase_b_row(
                    row, 'DEPTH_HETEROGENEOUS', threshold,
                    evidence=(
                        f"D1={verdict_s}, D2={verdict_c}. VMR={vmr:.1f}. "
                        "Path has adequate read support but elevated depth variance. "
                        "Possible repeat region, structural variant boundary, or "
                        "multi-copy sequence with diverged copies."
                    ),
                    action="Low severity. Review VMR and depth plot for structural context.",
                ))
            continue

        # ----- S5: WARN_LOW_SUPPORT + WARN_ZERO/LOW_WINDOWS -----
        if verdict_s == 'WARN_LOW_SUPPORT' and verdict_c in ('WARN_ZERO_WINDOWS', 'WARN_LOW_COVERAGE_WINDOWS'):
            _het = row.get('het_verdict', '')
            if _het in ('ALT_HAPLOTYPE_MAJOR', 'ALT_HAPLOTYPE_MINOR'):
                results.append(_build_phase_b_row(
                    row, 'MISASSEMBLY_LOW_SUPPORT', threshold,
                    evidence=(
                        f"D1={verdict_s}, D2={verdict_c}. n_support={n_support} "
                        f"(threshold={threshold:.0f}). Het verdict: {_het}. "
                        "Low read support combined with base frequency evidence of assembly error."
                    ),
                    action="Assembly error likely. Remove or replace this path.",
                ))
            else:
                hub_id = row.get('node_id', '')
                siblings = hub_path_rows.get(hub_id, [])
                sibling_passes = [
                    s for s in siblings
                    if s.get('unit_id') != row.get('unit_id')
                    and s.get('verdict_support') == 'PASS_SUPPORT'
                    and s.get('verdict_continuity') == 'PASS_CONTINUOUS'
                ]
                if sibling_passes:
                    results.append(_build_phase_b_row(
                        row, 'LOW_FREQ_DEPTH_GAP', threshold,
                        evidence=(
                            f"D1={verdict_s}, D2={verdict_c}. n_support={n_support} "
                            f"(threshold={threshold:.0f}). Sibling path passes D1/D2. "
                            "Low-frequency conformer with depth gaps; may be structural variant."
                        ),
                        action="Low priority. Verify if junction is repeat-mediated.",
                    ))
                else:
                    results.append(_build_phase_b_row(
                        row, 'WEAK_PATH_DEPTH_GAP', threshold,
                        evidence=(
                            f"D1={verdict_s}, D2={verdict_c}. n_support={n_support} "
                            f"(threshold={threshold:.0f}). No sibling passes D1/D2. "
                            "Weak support combined with depth discontinuity."
                        ),
                        action="Inspect depth plot. Likely unreliable path.",
                    ))
            continue

        # ----- S6: WARN_LOW_SUPPORT + WARN_DISCONTINUOUS/INSUFFICIENT/BOUNDARY_PARTIAL -----
        if verdict_s == 'WARN_LOW_SUPPORT' and verdict_c in (
                'WARN_DISCONTINUOUS', 'WARN_INSUFFICIENT_COVERAGE', 'WARN_BOUNDARY_PARTIAL'):
            results.append(_build_phase_b_row(
                row, 'WEAK_CONNECTION', threshold,
                evidence=(
                    f"D1={verdict_s}, D2={verdict_c}. n_support={n_support} "
                    f"(threshold={threshold:.0f}). "
                    "Low support combined with depth discontinuity or insufficient coverage."
                ),
                action="Flag for manual review. Likely unreliable connection.",
            ))
            continue

        # ----- Catch-all for other combinations -----
        results.append(_build_phase_b_row(
            row, 'ANOMALY_UNCLASSIFIED', threshold,
            evidence=(
                f"D1={verdict_s}, D2={verdict_c}. "
                f"n_support={n_support}, zero_frac={zero_frac:.4f}. "
                "Does not match any of the standard S1–S6 diagnostic scenarios."
            ),
            action="Manual review required.",
        ))

    if results:
        counts: Dict[str, int] = defaultdict(int)
        for r in results:
            counts[r['diag_label']] += 1
        logging.info(
            "  Phase B graph anomaly diagnostics: %d unit(s)",
            len(results),
        )
        logging.debug(
            "  Phase B graph anomaly diagnostics: %d unit(s) — %s",
            len(results),
            ', '.join(f'{k}={v}' for k, v in sorted(counts.items())),
        )

    return results


def _build_phase_b_row(
    row: Dict, label: str, threshold: float,
    evidence: str, action: str,
    extra: Optional[Dict] = None,
) -> Dict:
    """Build a standardised Phase B diagnostic row."""
    base = {
        'node_id': row.get('node_id', ''),
        'unit_id': row.get('unit_id', ''),
        'unit_type': row.get('unit_type', ''),
        'bait_mode': row.get('bait_mode', ''),
        'diag_label': label,
        'n_support': row.get('n_support', 0),
        'support_threshold': round(threshold, 1),
        'verdict_support': row.get('verdict_support', ''),
        'verdict_continuity': row.get('verdict_continuity', ''),
        'zero_window_frac': row.get('zero_window_frac', 0),
        'depth_vmr': row.get('depth_vmr'),
        'depth_ratio': row.get('depth_ratio_to_median'),
        'upstream_anchor_depth': row.get('upstream_anchor_depth'),
        'downstream_anchor_depth': row.get('downstream_anchor_depth'),
        'evidence_summary': evidence,
        'suggested_action': action,
    }
    if extra:
        base.update(extra)
    return base


def write_l4_diagnostics_tsv(results: List[Dict], output_path: str) -> None:
    """Write L4_unit_diagnostics.tsv (Phase B diagnostic output)."""
    columns = [
        'node_id', 'unit_id', 'unit_type', 'bait_mode',
        'diag_label',
        'n_support', 'support_threshold', 'verdict_support', 'verdict_continuity',
        'zero_window_frac', 'depth_vmr', 'depth_ratio',
        'upstream_anchor_depth', 'downstream_anchor_depth',
        'max_sibling_support', 'n_siblings',
        'evidence_summary', 'suggested_action',
    ]
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(columns) + '\n')
        for row in results:
            values = []
            for col in columns:
                v = row.get(col, '')
                if v is None:
                    v = 'NA'
                elif isinstance(v, float):
                    if v == float('inf'):
                        v = 'inf'
                    else:
                        v = f'{v:.4f}' if abs(v) < 1000 else f'{v:.1f}'
                else:
                    v = str(v)
                values.append(v)
            f.write('\t'.join(values) + '\n')
    logging.info(f'  Written: {output_path} ({len(results)} rows)')


L1_UNIQUE_FRACTION_COLS = [
    'node_id', 'node_type', 'node_length',
    'unique_fraction', 'unique_fraction_method', 'unique_fraction_status',
    'depth_ratio',
]


def write_l1_unique_fraction_tsv(results: List[Dict], output_path: str) -> None:
    """Write L-A2 unique-fraction facts as an L1 machine table.

    This is the semantic home of UF. The historical L5/node_diagnostics.tsv
    path is an identity/audit artefact, not a 35-column projection.
    """
    os.makedirs(os.path.dirname(output_path) or '.', exist_ok=True)
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(L1_UNIQUE_FRACTION_COLS) + '\n')
        for row in results:
            values = []
            for col in L1_UNIQUE_FRACTION_COLS:
                v = row.get(col, '')
                if v is None:
                    values.append('')
                elif col == 'unique_fraction' and isinstance(v, float):
                    values.append(str(v))
                else:
                    values.append(str(v))
            f.write('\t'.join(values) + '\n')
    logging.info('  Written: %s (%d rows)', output_path, len(results))


def write_node_diagnostics_tsv(results: List[Dict], output_path: str) -> None:
    """Write node_diagnostics.tsv (Phase A free-node output).

    Always writes a header, including when ``results`` is empty. unique_fraction
    is emitted at full float precision; method/status record BLAST vs k-mer.
    """
    columns = [
        'node_id', 'node_type', 'node_length', 'diag_label',
        'depth_ratio', 'unique_fraction', 'unique_fraction_method',
        'unique_fraction_status', 'mt_genes', 'pt_genes', 'blast_redundant',
        'junction_verdict_support', 'junction_verdict_continuity',
        'junction_reliable', 'junction_note',
        'evidence_summary', 'suggested_action',
    ]
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(columns) + '\n')
        for row in results:
            values = []
            for col in columns:
                v = row.get(col, '')
                if v is None:
                    values.append('')
                elif col == 'unique_fraction' and isinstance(v, float):
                    values.append(str(v))
                else:
                    values.append(str(v))
            f.write('\t'.join(values) + '\n')
    logging.info(f'  Written: {output_path} ({len(results)} rows)')


# ---------------------------------------------------------------------------
# Unified L4 Diagnostic Framework (R2)
# ---------------------------------------------------------------------------

def run_unified_l5_diagnostics(
    node_rows: List[Dict],
    node_annotations: Optional[Dict] = None,
    graph_median_depth: float = 0.0,
    gene_assess_results: Optional[Dict] = None,
    gfa_sequences: Optional[Dict] = None,
    work_dir: Optional[str] = None,
    l4_ru_nodes: Optional[set] = None,
) -> Tuple[List[Dict], List[Dict], List[Dict]]:
    """Run unified L5 diagnostics: quadrant classification + context diagnosis.

    Layer 1: Every node gets Q1/Q2/Q3/Q4 based on D1/D2
        Q1: D1 PASS, D2 PASS
        Q2: D1 WARN, D2 PASS
        Q3: D1 WARN, D2 WARN
        Q4: D1 PASS, D2 WARN

    Layer 2: Context diagnosis for Q2/Q3/Q4 nodes.

    Isolated/dangling nodes always get WARN D1 (Q2 or Q3).

    Args:
        l4_ru_nodes: Set of node IDs that carry repeat units (from L4).

    Returns:
        (unified_rows, free_node_results, phase_b_results)
    """
    if not node_rows:
        return ([], [], [])

    # Step 1: Compute per-node D1/D2 from node_rows
    node_d1: Dict[str, str] = {}
    node_d2: Dict[str, str] = {}
    node_grades: Dict[str, str] = {}
    node_types: Dict[str, str] = {}
    node_lengths: Dict[str, int] = {}

    node_edge_ratios: Dict[str, float] = {}
    node_edge_classes: Dict[str, str] = {}

    for row in node_rows:
        nid = row.get('node_id', '')
        if not nid:
            continue
        vs = row.get('verdict_support', '')
        vc = row.get('verdict_continuity', '')
        utype = row.get('unit_type', '')

        # D1 summary
        if 'WARN' in vs or 'FAIL' in vs or 'NO_SUPPORT' in vs or 'NO_ALIGNMENT' in vs:
            node_d1[nid] = 'WARN'
        else:
            node_d1.setdefault(nid, 'PASS')

        # D2 summary (fix6: WARN_DISCONTINUOUS retired but kept for residual data)
        if vc in ('WARN_ZERO_WINDOWS', 'WARN_DISCONTINUOUS',
                  'WARN_INSUFFICIENT_COVERAGE', 'WARN_BOUNDARY_PARTIAL',
                  'WARN_LOW_COVERAGE_WINDOWS'):
            node_d2[nid] = 'WARN'
        else:
            node_d2.setdefault(nid, 'PASS')

        node_types.setdefault(nid, utype)
        node_lengths[nid] = row.get('node_length', node_lengths.get(nid, 0))

        er = row.get('edge_ratio')
        if er is not None and nid not in node_edge_ratios:
            node_edge_ratios[nid] = er
        ec = row.get('edge_class', '')
        if ec and nid not in node_edge_classes:
            node_edge_classes[nid] = ec

    # Step 2: Assign quadrant
    quadrant_order = {'Q3': 0, 'Q2': 1, 'Q4': 1, 'Q1': 2}
    all_nodes = set(list(node_d1.keys()) + list(node_d2.keys()))
    node_quadrants: Dict[str, str] = {}
    for nid in all_nodes:
        d1 = node_d1.get(nid, 'PASS')
        d2 = node_d2.get(nid, 'PASS')
        if d1 == 'WARN' and d2 == 'WARN':
            q = 'Q3'
        elif d1 == 'WARN' and d2 == 'PASS':
            q = 'Q2'
        elif d1 == 'PASS' and d2 == 'WARN':
            q = 'Q4'
        else:
            q = 'Q1'
        node_quadrants[nid] = q

    # Step 3: Run Phase A for free nodes
    free_diag_map: Dict[str, Dict] = {}
    free_results: List[Dict] = []
    if gfa_sequences:
        free_results = classify_free_nodes(
            gfa_sequences=gfa_sequences,
            node_rows=node_rows,
            graph_median_depth=graph_median_depth,
            gene_assess_results=gene_assess_results,
            work_dir=work_dir,
        )
        for r in free_results:
            free_diag_map[r['node_id']] = r

    # Step 4: Run Phase B for main-graph anomalies
    # Key by unit_id to preserve all per-unit diagnoses; aggregate per-node
    phase_b_map: Dict[str, Dict] = {}
    phase_b_by_node: Dict[str, List[Dict]] = defaultdict(list)
    phase_b_results: List[Dict] = []
    if graph_median_depth > 0:
        phase_b_results = diagnose_graph_anomalies(
            node_rows=node_rows,
            graph_median_depth=graph_median_depth,
        )
        for r in phase_b_results:
            uid = r.get('unit_id', '')
            nid = r.get('node_id', '')
            if uid:
                phase_b_map[uid] = r
            if nid:
                phase_b_by_node[nid].append(r)

    # Step 5: Build unified rows (bait-level, v4.9.1)
    unified: List[Dict] = []
    for row in node_rows:
        uid = row.get('unit_id', '')
        nid = row.get('node_id', '')
        bait_mode = row.get('bait_mode', 'node')

        vs = row.get('verdict_support', '')
        vc = row.get('verdict_continuity', '')
        d1 = 'WARN' if ('WARN' in vs or 'FAIL' in vs or 'NO_SUPPORT' in vs or 'NO_ALIGNMENT' in vs) else 'PASS'
        # fix6 F-L3-7: PASS_ELEVATED retired; kept for residual data compatibility
        d2 = 'WARN' if ('WARN' in vc and vc not in ('PASS_CONTINUOUS', 'PASS_ELEVATED', 'SKIP_TOO_SHORT')) else 'PASS'

        if d1 == 'WARN' and d2 == 'WARN':
            q = 'Q3'
        elif d1 == 'WARN':
            q = 'Q2'
        elif d2 == 'WARN':
            q = 'Q4'
        else:
            q = 'Q1'

        grade = 'WARN' if q in ('Q2', 'Q3', 'Q4') else 'PASS'

        diag_label = 'PASS'
        evidence = ''
        action = ''
        if nid in free_diag_map:
            diag_label = free_diag_map[nid].get('diag_label', 'UNKNOWN')
            evidence = free_diag_map[nid].get('evidence_summary', '')
            action = free_diag_map[nid].get('suggested_action', '')
        elif grade == 'PASS':
            diag_label = 'PASS'
            evidence = f'D1={vs}, D2={vc}. Bait fully supported.'
            action = 'No action required.'
        elif uid in phase_b_map:
            diag_label = phase_b_map[uid].get('diag_label', 'UNKNOWN')
            evidence = phase_b_map[uid].get('evidence_summary', '')
            action = phase_b_map[uid].get('suggested_action', '')
        elif nid in phase_b_by_node:
            _pb_entries = phase_b_by_node[nid]
            _severity = {
                         'MISASSEMBLY_CONFIRMED': 0, 'MISASSEMBLY_LOW_SUPPORT': 0,
                         'FALSE_CONNECTION': 1, 'REPEAT_CHIMERIC': 1,
                         'MISASSEMBLY_SUSPECT': 2, 'INHERITED_NODE_ANOMALY': 3,
                         'DEPTH_ANOMALY': 3, 'WEAK_CONNECTION': 4,
                         'WEAK_PATH_DEPTH_GAP': 4, 'LOW_FREQ_DEPTH_GAP': 5,
                         'LOW_FREQUENCY_CONFORMER': 5}
            _pb_best = min(_pb_entries,
                           key=lambda r: _severity.get(r.get('diag_label', ''), 99))
            diag_label = _pb_best.get('diag_label', 'UNKNOWN')
            evidence = _pb_best.get('evidence_summary', '')
            action = _pb_best.get('suggested_action', '')

        if nid in free_diag_map:
            uf_raw = free_diag_map[nid].get('unique_fraction')
            if uf_raw is None or uf_raw == '':
                uf_str = 'NA'
            elif isinstance(uf_raw, float):
                uf_str = str(uf_raw)
            else:
                uf_str = str(uf_raw)
        else:
            uf_str = 'NA'

        er_val = row.get('edge_ratio')
        er_str = f'{er_val:.3f}' if er_val is not None else 'NA'
        ec_str = row.get('edge_class', '') or node_edge_classes.get(nid, 'NA')

        n_sup = row.get('n_support', '')
        zf_raw = row.get('zero_window_frac', 0) or 0
        vmr_raw = row.get('depth_vmr', '')
        dr_raw = row.get('depth_ratio_to_median', row.get('depth_ratio', ''))

        _l4_nodes = l4_ru_nodes or set()
        if grade == 'PASS':
            _diag_source = ''
        elif nid and nid in _l4_nodes:
            _diag_source = 'L3_L4_CORROBORATED'
        else:
            _diag_source = 'L3_ONLY'

        unified.append({
            'bait_id': row.get('bait_id', ''),
            'unit_id': uid,
            'node_id': nid,
            'bait_mode': bait_mode,
            'node_type': row.get('unit_type', ''),
            'node_length': row.get('node_length', 0),
            'quadrant': q,
            'verdict_support': vs,
            'verdict_continuity': vc,
            'd1_verdict': d1,
            'd2_verdict': d2,
            'grade': grade,
            'diag_label': diag_label,
            'diagnosis_source': _diag_source,
            'n_support': n_sup,
            'support_threshold': row.get('support_threshold', ''),
            'zero_window_frac': zf_raw,
            # fix6.1 (A2 / L5-H3): carry the L3-derived problem-node mapping
            # through to the L5 attribution matrix evidence chain.
            'zero_window_source_nodes': row.get('zero_window_source_nodes', ''),
            # fix6.9 T6c: transcribe het source nodes so het evidence keys back to
            # the owning node for the T12 classify_het / T4 disposition.
            'het_region_source_nodes': row.get('het_region_source_nodes', ''),
            'het_verdict': row.get('het_verdict', ''),
            'depth_vmr': vmr_raw,
            'depth_ratio': dr_raw,
            'unique_fraction': uf_str,
            'edge_ratio': er_str,
            'edge_class': ec_str,
            'evidence_summary': evidence,
            'suggested_action': action,
        })

    # Sort by quadrant priority
    unified.sort(key=lambda r: quadrant_order.get(r['quadrant'], 99))

    logging.info("  Unified L5 diagnostics: %d baits", len(unified))
    logging.debug(
        "  Unified L5 diagnostics: %d baits — %s",
        len(unified),
        ", ".join(
            "%s=%d" % (q, sum(1 for r in unified if r["quadrant"] == q))
            for q in ("Q1", "Q2", "Q3", "Q4")
        ),
    )
    return unified, free_results, phase_b_results


def write_unified_l5_tsv(results: List[Dict], output_path: str) -> None:
    """Write unified L5 diagnostics to TSV (bait-level, v1.0.0-beta.2).

    Only non-PASS baits are written to keep the diagnostic output concise.

    fix6.1 (A6): this is a SUPPLEMENTARY, NON-AUTHORITATIVE diagnostic dump
    (legacy Phase B labels incl. BOUNDARY_EFFECT). The authoritative L5
    attribution and grade come from ``l5_attribution_matrix.tsv`` (the Verdict
    Integration Matrix). Where the two disagree (e.g. unified BOUNDARY_EFFECT
    vs matrix LOCAL_MISASSEMBLY_MODERATE), the matrix wins. Downstream
    aggregation must consume the matrix, not this file (see A13).
    """
    columns = [
        'bait_id', 'unit_id', 'node_id', 'bait_mode', 'node_type', 'node_length',
        'quadrant', 'verdict_support', 'verdict_continuity',
        'd1_verdict', 'd2_verdict', 'grade', 'diag_label', 'diagnosis_source',
        'n_support', 'support_threshold', 'zero_window_frac',
        'het_verdict',
        'depth_vmr', 'depth_ratio',
        'unique_fraction', 'edge_ratio', 'edge_class',
        'evidence_summary', 'suggested_action',
    ]
    diag_rows = [r for r in results if r.get('grade') != 'PASS']
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(columns) + '\n')
        for row in diag_rows:
            values = [str(row.get(col, '')) for col in columns]
            f.write('\t'.join(values) + '\n')
    logging.info(f'  Written: {output_path} ({len(diag_rows)} diagnostic rows, {len(results) - len(diag_rows)} PASS filtered) '
                 f'[supplementary/non-authoritative; authoritative L5 = l5_attribution_matrix.tsv]')


# ---------------------------------------------------------------------------
# fix5 T4 / 二点六: L5 system attribution + grading engine
#
# Consumes L3 window signals (D1/D2/het), L4 RU phenomena (ru_phenomenon /
# copy_support_status) and per-node L2 gene context (node_gene_verdict), and runs
# the Verdict Integration Matrix (二点六-D) with the fixed driver hierarchy
# (二点六-0): L2-graph FAIL hard short-circuit (handled upstream in scoring) >
# D1+D2 primary drivers > Het/L4-RU/L2-node auxiliary drivers. Attribution
# short-circuits in consequence order (existence -> structure -> local-sequence ->
# benign -> undecided), which de-duplicates naturally.
# ---------------------------------------------------------------------------

# Severity rank used to fold the per-bait L5 attribution grades into one L5 grade.
_L5_GRADE_ORDER = {'PASS': 0, 'INFO': 0, 'WARN': 1, 'FAIL': 2}

# Matrix attribution code -> (overall grade contribution, consequence tier).
_L5_ATTRIBUTION_GRADE = {
    'UNSUPPORTED_SEGMENT': 'FAIL',
    'UNSUPPORTED_SEGMENT_TENTATIVE': 'WARN',
    'LOW_SUPPORT_COPY': 'WARN',
    'STRUCTURAL_MISJOIN': 'FAIL',
    'STRUCTURAL_COLLAPSE_REPEAT': 'WARN',
    'CONFIG_LOSS': 'WARN',
    'LOCAL_MISASSEMBLY_STRONG': 'FAIL',
    'LOCAL_MISASSEMBLY_MODERATE': 'WARN',
    'POLYMORPHISM_HETEROPLASMY': 'INFO',
    'BENIGN_LOW_WINDOW': 'INFO',
    'INSUFFICIENT_EVIDENCE': 'INFO',
    'FALSE_CONNECTION': 'WARN',
    'OFF_MAIN_SEGMENT': 'INFO',
    'UNCLASSIFIED': 'WARN',
}


def compute_node_gene_verdict(
    gene_assess_results: Optional[Dict],
) -> Dict[str, str]:
    """fix5 T4-d: fold the per-node gene map into a node_gene_verdict.

    GENE_RICH (>=2 mt genes) / GENE_SPARSE (==1) / GENE_ABSENT (0). Used as the
    matrix L2-node auxiliary axis (NOT the graph-level L2 grade hard short-circuit
    — see 二点六-0.4). Nodes absent from the map default to GENE_ABSENT.

    fix6.9 T5/D5: only **complete** mt genes count toward GENE_* (partial genes no
    longer pad the count); node legitimacy = >=1 complete mt gene. Reads the
    per-node ``mt_genes_complete`` split (T7-①); falls back to ``mt_genes`` for
    legacy callers that did not populate the split.
    """
    out: Dict[str, str] = {}
    for nid, d in (gene_assess_results or {}).items():
        if not isinstance(d, dict):
            continue
        complete = d.get('mt_genes_complete')
        if complete is None:
            complete = d.get('mt_genes', [])  # back-compat (pre-T7-① callers)
        n_mt = len(complete or [])
        if n_mt >= 2:
            out[nid] = 'GENE_RICH'
        elif n_mt == 1:
            out[nid] = 'GENE_SPARSE'
        else:
            out[nid] = 'GENE_ABSENT'
    return out


# ===========================================================================
# fix6.9 §2A — L5 integration & disposition engine (the SINGLE authority).
#
# §2.0 code map: classify_node_disposition (+ _collect_node_evidence) is the
# ONLY disposition/grade authority; _l5_attribute below is demoted to the
# bait×RU matrix *appendix* (the "why" detail) and no longer drives grade.
# ===========================================================================

# §2A canonical disposition + primary_attribution codes.
L5_DISPOSITIONS = ('KEEP', 'REVIEW', 'REMOVE_CANDIDATE')
# fix6.10 v3 (ADR §4.4 / merged §3.4): the full primary_attribution alphabet the
# severity short-circuit can emit (documentation-grouped by severity).
L5_PRIMARY_ATTRIBUTIONS = (
    # severity 1 — REMOVE_CANDIDATE (UNEVALUABLE_SHORT is the D-610-10 CHECK guard)
    'REPEAT_REDUNDANT', 'FALSE_CONNECTION', 'UNEVALUABLE_SHORT',
    'PLASTID_CONTAMINATION', 'EXISTENCE_FAILURE',
    # severity 2 — CHECK·graph
    'CONFIG_OR_JUNCTION_GAP', 'OFF_MAIN', 'DANGLING', 'ISOLATED',
    'LOW_SUPPORT', 'LOW_SUPPORT_COPY', 'PLASTID_SUSPECT', 'DUAL_HIT',
    # severity 3 — CHECK·locus
    'LOCAL_MISASSEMBLY', 'ALT_CONFIG', 'HET_AMBIGUOUS',
    # severity 4 — CHECK·adjacency
    'WARN_ADJACENT',
    # severity 5 — KEEP
    'OFF_MAIN_RETAINED', 'SPACER', 'BENIGN_LOW_WINDOW', 'POLYMORPHISM', '—',
)

# fix6.10 610-T-D (§3.4): per-primary executable checklist (22 entries; covers the
# full §3.1 primary set). Rendered verbatim in the L5 headline "Suggested action"
# column / action list. [R]=REMOVE_CANDIDATE [C]=CHECK(REVIEW) [K]=KEEP.
L5_SUGGESTED_ACTION = {
    # --- [R] REMOVE_CANDIDATE ---
    'REPEAT_REDUNDANT': (
        'Redundant repeat copy (unique_fraction=0); safe to de-duplicate — keep '
        'one representative copy.'),
    'FALSE_CONNECTION': (
        'D1-unsupported false connection; verify preprocessed.gfa integrity, then '
        'delete this unsupported link if the GFA is intact.'),
    'UNEVALUABLE_SHORT': (
        'Very short node (core swallowed by taper / <3 windows; NO_SUPPORT is a '
        'bait-length artefact). DO NOT auto-remove — manually inspect R_LOCAL and '
        'the GFA to decide keep/remove (D-610-10).'),
    'PLASTID_CONTAMINATION': (
        'pt-only node in a WARN/off-main context; judged plastid contamination — '
        'remove this node.'),
    'EXISTENCE_FAILURE': (
        'No mt, low support, discontinuous and non-benign het; node existence is '
        'not supported — remove.'),
    # --- [C] CHECK (persisted as REVIEW) ---
    'CONFIG_OR_JUNCTION_GAP': (
        'Prove the seam/junction with R_FL/R_SP; check the hub-side routing (align '
        'with fix6.7.2); L4 only records primary- vs alt-configuration loss.'),
    'OFF_MAIN': (
        'Non-self-consistent off-main segment; check whether it is a complete / '
        'unannotated copy — merge or drop manually as needed.'),
    'DANGLING': (
        'Single open end (one hanging port); check whether a missing link should '
        'be added, or it is a genuine linear terminus.'),
    'ISOLATED': (
        'Both ends disconnected (isolated segment); check whether it is an '
        'independent molecule or an assembly fragment.'),
    'LOW_SUPPORT': (
        'D1 below threshold; add coverage / inspect depth — distinguish a real '
        'low-coverage region from assembly noise.'),
    'LOW_SUPPORT_COPY': (
        'L4 recombination copy with low support; confirm whether this alt-config '
        'copy truly exists (R_FL/R_SP).'),
    'PLASTID_SUSPECT': (
        'pt-only in a clean context; confirm plastid origin before deciding '
        'keep/remove.'),
    'DUAL_HIT': (
        'Carries complete mt AND pt genes; check for a chimera or shared homology '
        'region — do not silently keep.'),
    'LOCAL_MISASSEMBLY': (
        'Inspect the breakpoint in IGV; judge whether it is a chimeric link / '
        'local misassembly.'),
    'ALT_CONFIG': (
        'Alternative configuration detected; check whether the multi-configuration '
        'evidence is consistent.'),
    'HET_AMBIGUOUS': (
        'Ambiguous het signal; manually review read support and variant sites.'),
    'WARN_ADJACENT': (
        'Adjacent node carries a warning; review the neighbouring region jointly.'),
    # --- [K] KEEP ---
    'OFF_MAIN_RETAINED': (
        'Self-consistent real mt copy outside the main graph (e.g. a self-loop '
        'ring); no action — record in the report.'),
    'SPACER': 'Clean in-main spacer (no mt/pt genes); keep.',
    'BENIGN_LOW_WINDOW': 'Low window but read-consistent; benign — keep.',
    'POLYMORPHISM': 'Polymorphism rather than misassembly; keep (informative).',
    '—': 'NONE_INFORMATIVE',
}

# alt_coherence threshold for the T12-E4 "clean bipartition" polymorphism factor.
_ALT_COHERENCE_HIGH = 0.8


def classify_het(n) -> str:
    """fix6.9 T12/§4: L5 het causation subprogram (evidence -> attribution code).

    Returns one of BENIGN / ALT_CONFIG / LOCAL_MISASSEMBLY / POLYMORPHISM /
    HET_AMBIGUOUS. Input ``n`` = collected node evidence (SimpleNamespace).

    Evidence (all from existing layers, zero new maths):
      E1 = het region overlaps an L4 RU copy span      (n.het_in_ru_span)
      E2 = locus has a swapped path support >= T        (n.has_supported_swapped_path)
      E3 = D2 zero / discontinuous (real depth gap)      (n.d2_zero_or_discont)
      E4 = alt_coherence high (clean read bipartition)   (n.alt_coherence_high)

    Decision table (short-circuit, priority 2 > 3 > 4 > 5):
      1. het == NO_ALT_HAPLOTYPE                 -> BENIGN
      2. E1 ∧ E2                                  -> ALT_CONFIG
      3. ¬E2 ∧ E3                                 -> LOCAL_MISASSEMBLY
      4. ¬E1 ∧ ¬E2 ∧ ¬E3 ∧ E4 ∧ MINOR            -> POLYMORPHISM
      5. otherwise                                -> HET_AMBIGUOUS
    MAJOR never reaches rule 4 (rule 4 is MINOR-only) -> MAJOR without structure
    falls to HET_AMBIGUOUS ("prefer REVIEW").
    """
    het = getattr(n, 'het_verdict', '') or ''
    if het in ('NO_ALT_HAPLOTYPE', 'NO_DATA', 'NO_ALIGNED_READS', ''):
        return 'BENIGN'
    # Explicit het guard (engineer task §4): rules 2-5 imply het is ALT_*.
    if het not in ('ALT_HAPLOTYPE_MINOR', 'ALT_HAPLOTYPE_MAJOR'):
        return 'HET_AMBIGUOUS'

    E1 = bool(getattr(n, 'het_in_ru_span', False))
    E2 = bool(getattr(n, 'has_supported_swapped_path', False))
    E3 = bool(getattr(n, 'd2_zero_or_discont', False))
    E4 = bool(getattr(n, 'alt_coherence_high', False))
    is_minor = (het == 'ALT_HAPLOTYPE_MINOR')

    if E1 and E2:
        return 'ALT_CONFIG'
    if (not E2) and E3:
        return 'LOCAL_MISASSEMBLY'
    if (not E1) and (not E2) and (not E3) and E4 and is_minor:
        return 'POLYMORPHISM'
    return 'HET_AMBIGUOUS'


def node_in_missing_supported_pair(n) -> bool:
    """fix6.9 §3b.2: node-level |S| keying (NEVER sample-level |S|>0 broadcast).

    True iff this node OWNS a counted |S| connection: it sits in a CONFIG_LOSS/
    ALT_CONFIG RU that is counted in |S| (swapped support >= T), or it is an
    endpoint of a |S| missing-supported breakpoint pair.
    """
    for ru in getattr(n, 'l4_rus', []) or []:
        if ru.get('counted_in_S') and ru.get('classification') in (
                'CONFIG_LOSS', 'ALT_CONFIG'):
            return True
    node = getattr(n, 'node', '')
    for pair in getattr(n, 'sample_missing_S_pairs', []) or []:
        if node and node in (pair[0], pair[1]):
            return True
    return False


def _l5_evidence_summary(n, attribution: str) -> str:
    """fix6.10 610-T-C: one biological sentence per primary, written by the hit
    severity tier (the HTML "Key evidence" renders this verbatim — no second
    implementation). Slots come from the collected node evidence. The banned
    template phrase "off-main free segment" is never emitted (R3)."""
    mt = getattr(n, 'n_complete_mt_genes', 0)
    pt = getattr(n, 'n_complete_pt_genes', 0)
    het = getattr(n, 'het_verdict', '') or 'N/A'
    af = getattr(n, 'alt_haplotype_freq', 0.0) or 0.0
    nv = getattr(n, 'n_variant_sites', 0) or 0
    d1 = getattr(n, 'd1', '') or 'N/A'
    d2 = getattr(n, 'd2_verdict', '') or 'N/A'
    nlen = getattr(n, 'node_length', 0) or 0
    uf = getattr(n, 'unique_fraction', None)
    uf_s = 'NA' if uf is None else f'{uf:.2f}'  # main-graph nodes -> NA (assumed unique)
    topo = getattr(n, 'graph_topology', '') or 'main'
    junction = ('junction WARN' if getattr(n, 'rollup_junctions_warn', False)
                else 'no junction WARN')
    owns_S = ('owns a counted |S| connection'
              if node_in_missing_supported_pair(n) else 'no |S| connection')
    m = {
        'REPEAT_REDUNDANT': (
            f'unique_fraction={uf_s} -> fully redundant repeat copy; collapse to '
            f'one representative.'),
        'FALSE_CONNECTION': (
            f'D1={d1} ∧ node_length={nlen}bp (evaluable) ∧ {mt} complete mt genes '
            f'-> read-unsupported false connection.'
            + (' The sample-level L2 gene-completeness is FAIL (fragmented/'
               'duplicated partial genes are consistent with a NUMT), reinforcing '
               'that this node is not a reliable mitochondrial connection.'
               if getattr(n, 'sample_l2_grade', '') == 'FAIL' else '')),
        'UNEVALUABLE_SHORT': (
            f'D1={d1} but node_length={nlen}bp / D2={d2} (core swallowed by taper) '
            f'-> too short to evaluate; NO_SUPPORT is a bait-length artefact, kept '
            f'for manual review (D-610-10).'),
        'PLASTID_CONTAMINATION': (
            f'{pt} complete pt genes, {mt} complete mt, context={topo}/{junction} '
            f'-> plastid contamination.'),
        'EXISTENCE_FAILURE': (
            f'{mt} complete mt ∧ D1={d1} ∧ D2 discontinuous ∧ het={het} -> node '
            f'existence not supported.'),
        'CONFIG_OR_JUNCTION_GAP': (
            f'{junction}; node {owns_S} -> configuration/junction gap; prove the '
            f'seam with R_FL/R_SP.'),
        'OFF_MAIN': (
            f'off-main segment, not self-consistent (D1={d1}, D2={d2}, '
            f'unique={uf_s}), {mt} complete mt genes -> review whether it is a '
            f'real unannotated copy.'),
        'DANGLING': (
            f'dangling (one open end), D1={d1}, {mt} complete mt genes -> review '
            f'the missing link vs a genuine linear terminus.'),
        'ISOLATED': (
            f'isolated (both ends open), D1={d1}, {mt} complete mt genes -> review '
            f'whether it is an independent molecule or a fragment.'),
        'LOW_SUPPORT': (
            f'D1={d1} (below threshold), {mt} complete mt genes -> inspect depth / '
            f'add coverage to confirm a real low-coverage region.'),
        'LOW_SUPPORT_COPY': (
            f'D1={d1} ∧ L4 recombination copy with low support -> confirm the '
            f'alt-config copy (R_FL/R_SP).'),
        'PLASTID_SUSPECT': (
            f'{pt} complete pt genes, {mt} complete mt, clean context -> suspected '
            f'plastid; confirm origin before keep/remove.'),
        'DUAL_HIT': (
            f'{mt} complete mt AND {pt} complete pt genes -> chimera / shared '
            f'homology region; do not silently keep.'),
        'LOCAL_MISASSEMBLY': (
            f'het {het} (alt={af:.2f}, n_var={nv}) ∧ no supported alt path ∧ D2 '
            f'discontinuous -> local misassembly.'),
        'ALT_CONFIG': (
            f'het {het} ∧ supported alternative configuration (support>=T) -> '
            f'structural isoform.'),
        'HET_AMBIGUOUS': (
            f'het {het} (alt={af:.2f}, n_var={nv}) but evidence insufficient -> '
            f'manual review.'),
        'WARN_ADJACENT': (
            f'adjacent to {getattr(n, "warn_adjacent", "") or "free/contaminant"} '
            f'node -> review the neighbourhood.'),
        'OFF_MAIN_RETAINED': (
            f'off-main closed segment with {mt} complete mt genes, unique={uf_s}, '
            f'{junction} -> real mt copy outside the main graph; retained.'),
        'SPACER': (
            f'main-graph spacer, {mt} complete mt / {pt} complete pt genes, '
            f'D1={d1}, D2 continuous -> clean spacer; kept.'),
        'BENIGN_LOW_WINDOW': (
            f'D2={d2} low/zero window but reads consistent (het={het}) -> benign '
            f'low window; kept.'),
        'POLYMORPHISM': (
            f'MINOR polymorphism (alt={af:.2f}, high coherence, n_var={nv}) -> '
            f'informative; kept.'),
        '—': (
            f'D1={d1}, D2 continuous, {mt} complete mt genes, no WARN evidence -> '
            f'clean main-graph node; kept.'),
    }
    _summary = m.get(attribution, '')
    # fix6.11 T-D4-b: annotate the evidence source when a junction-relevant
    # attribution was decided from het evidence traced from an incident bait
    # (rather than this node's own core), so PM/users see where it came from.
    _traced = getattr(n, 'het_traced_from_junction_bait', '')
    if _traced and attribution in (
            'CONFIG_OR_JUNCTION_GAP', 'LOCAL_MISASSEMBLY', 'ALT_CONFIG'):
        _summary += f' (het evidence traced from junction bait {_traced}).'
    return _summary


def _topo_attr(n) -> str:
    """fix6.10 §3.1: topology attribution with tie-break off_main > dangling >
    isolated (so an isolated node is never mislabelled DANGLING)."""
    if getattr(n, 'off_main', False):
        return 'OFF_MAIN'
    if getattr(n, 'dangling', False):
        return 'DANGLING'
    return 'ISOLATED'


def collect_secondary_warns(n) -> List[str]:
    """fix6.10 v3-B / D-610-8: scan every axis and list the non-clean facts as
    short biological phrases. DISPLAY-ONLY — never changes the terminal/primary
    (the severity short-circuit owns the disposition). This is the corroborating
    "why else" column written verbatim to L5_node_disposition.tsv.secondary_warns.
    """
    out: List[str] = []
    if getattr(n, 'off_main', False):
        out.append('off_main: segment outside the main (largest-bp) component')
    if getattr(n, 'dangling', False):
        out.append('dangling: one graph end is open (hanging port)')
    if getattr(n, 'isolated', False):
        out.append('isolated: both graph ends disconnected')
    if getattr(n, 'rollup_junctions_warn', False):
        out.append('junction: an incident junction rollup is WARN')
    if node_in_missing_supported_pair(n):
        out.append('|S|: node owns a counted missing-supported connection')
    if getattr(n, 'd1', '') == 'LOW_SUPPORT':
        out.append('low_support: D1 read support below threshold')
    if getattr(n, 'low_support_copy_with_recomb', False):
        out.append('low_support_copy: L4 recombination copy with low support')
    het = getattr(n, 'het_verdict', '') or ''
    if het in ('ALT_HAPLOTYPE_MINOR', 'ALT_HAPLOTYPE_MAJOR'):
        out.append(f'het: {het} alt-haplotype signal present')
    if getattr(n, 'warn_adjacent', ''):
        out.append(f'adjacent: flagged ({n.warn_adjacent})')
    return out


def classify_node_disposition(n) -> Tuple[str, str, str, list]:
    """fix6.10 v3 (ADR §9 / merged §3.1): the SINGLE per-node disposition
    authority. Deterministic severity short-circuit::

        REMOVE > CHECK·graph > CHECK·locus > CHECK·adjacency > KEEP

    Returns (disposition, primary_attribution, evidence_summary, secondary_warns).
    Every CHECK persists as the string 'REVIEW' (CHECK is an internal alias only;
    L5_DISPOSITIONS = KEEP/REVIEW/REMOVE_CANDIDATE). All criteria are node-level —
    NEVER a sample-level |S|>0 broadcast (see node_in_missing_supported_pair).
    No v2 manifold; ``_l5_attribute`` no longer drives disposition/grade.
    """
    sec = collect_secondary_warns(n)

    def _ret(disp, attr):
        return disp, attr, _l5_evidence_summary(n, attr), sec

    # --- identity valves (L2, only ever escalate) ---
    mt = getattr(n, 'n_complete_mt_genes', 0)
    pt = getattr(n, 'n_complete_pt_genes', 0)
    I1 = mt >= 1 and pt == 0
    I2 = pt >= 1 and mt == 0
    I3 = mt == 0 and pt == 0
    I4 = mt >= 1 and pt >= 1

    d1 = getattr(n, 'd1', '') or ''
    het_verdict = getattr(n, 'het_verdict', '') or ''
    uf = getattr(n, 'unique_fraction', None)
    is_redundant = (uf == 0)            # None -> not redundant (main-graph node)
    unique_present = (uf != 0)          # None or >0 -> unique sequence present
    off_topo = bool(getattr(n, 'off_main', False) or getattr(n, 'dangling', False)
                    or getattr(n, 'isolated', False))
    # self-consistency gate = pure L3 support/continuity/uniqueness (NO mt — mt is
    # an identity valve; ADR §7 T-A revision / 610-T-A merged here).
    self_contained = (d1 == 'PASS_SUPPORT' and getattr(n, 'd2_continuous', False)
                      and unique_present)
    junction_warn = bool(getattr(n, 'rollup_junctions_warn', False)
                         or node_in_missing_supported_pair(n))
    clean_ctx = (self_contained and not junction_warn
                 and not off_topo and not getattr(n, 'warn_adjacent', ''))
    # fix6.11 T-D4-b: classify_het is computed ONCE, up-front — n already carries
    # the traced-junction-het merge result (from _collect_node_evidence). The
    # SEV2 junction_warn branch consults it to give a more specific attribution
    # than the CONFIG_OR_JUNCTION_GAP fallback; SEV3 reuses the same value.
    het = classify_het(n)

    # ===== severity 1 REMOVE =====
    if is_redundant:
        return _ret('REMOVE_CANDIDATE', 'REPEAT_REDUNDANT')
    if d1 == 'NO_SUPPORT':                       # D-610-6, identity-agnostic
        # D-610-10 guard (v1.5 simplified, fix7.01 T-D2-a / D-701-3): a too-short
        # node's NO_SUPPORT is a bait-length artefact (too few windows to draw a
        # confident conclusion). node_length is the single, sufficient sample-size
        # gate — the old `d2_verdict in _D2_UNEVALUABLE_CODES` OR branch was
        # removed because WARN_INSUFFICIENT_CORE fires whenever ALL windows are
        # zero/low regardless of node length, which wrongly protected long,
        # fully-zero-depth nodes (e.g. a 326kb node with 1306/1306 zero windows)
        # as "too short to evaluate". A long all-zero node is the strongest
        # "no support at all" evidence, not an unevaluable one.
        if getattr(n, 'node_length', 0) < MIN_EVALUABLE_BP:
            return _ret(CHECK, 'UNEVALUABLE_SHORT')
        return _ret('REMOVE_CANDIDATE', 'FALSE_CONNECTION')
    if I2 and not clean_ctx:                      # D-610-5 (WARN/off-main context)
        return _ret('REMOVE_CANDIDATE', 'PLASTID_CONTAMINATION')
    if (mt == 0 and d1 == 'LOW_SUPPORT'
            and getattr(n, 'd2_discontinuous', False)
            and het_verdict not in BENIGN_HET):
        return _ret('REMOVE_CANDIDATE', 'EXISTENCE_FAILURE')

    # ===== severity 2 CHECK·graph (★ MUST precede KEEP — fix R-1) =====
    # fix6.11 T-D4-b: inside the junction_warn branch, first try the (possibly
    # traced) het to give a more specific attribution; only fall back to the
    # coarse CONFIG_OR_JUNCTION_GAP when het cannot explain it. The branch's
    # position in the short-circuit chain is UNCHANGED (still first in SEV2).
    if junction_warn:
        if het == 'LOCAL_MISASSEMBLY':
            return _ret(CHECK, 'LOCAL_MISASSEMBLY')
        if het == 'ALT_CONFIG':
            return _ret(CHECK, 'ALT_CONFIG')
        return _ret(CHECK, 'CONFIG_OR_JUNCTION_GAP')
    if off_topo and not (self_contained and I1):  # off-main exempt only if 自洽∧I1
        return _ret(CHECK, _topo_attr(n))          # OFF_MAIN / DANGLING / ISOLATED
    if d1 == 'LOW_SUPPORT':                        # R-3
        return _ret(CHECK, 'LOW_SUPPORT_COPY'
                    if getattr(n, 'low_support_copy_with_recomb', False)
                    else 'LOW_SUPPORT')
    if I2 or I4:                                   # clean-context pt identity
        return _ret(CHECK, 'PLASTID_SUSPECT' if I2 else 'DUAL_HIT')

    # ===== severity 3 CHECK·locus (het computed up-front; junction_warn=False
    #       here, so no double short-circuit) =====
    if het == 'LOCAL_MISASSEMBLY':
        return _ret(CHECK, 'LOCAL_MISASSEMBLY')
    if het == 'ALT_CONFIG':
        return _ret(CHECK, 'ALT_CONFIG')
    if het == 'HET_AMBIGUOUS':
        return _ret(CHECK, 'HET_AMBIGUOUS')

    # ===== severity 4 CHECK·adjacency =====
    if getattr(n, 'warn_adjacent', ''):
        return _ret(CHECK, 'WARN_ADJACENT')

    # ===== severity 5 KEEP (fall-through: every CHECK axis was clean) =====
    if het == 'POLYMORPHISM':
        return _ret('KEEP', 'POLYMORPHISM')
    if getattr(n, 'benign_low_window', False):
        return _ret('KEEP', 'BENIGN_LOW_WINDOW')
    if getattr(n, 'off_main', False) and I1:
        return _ret('KEEP', 'OFF_MAIN_RETAINED')
    if I3 and not off_topo:
        return _ret('KEEP', 'SPACER')
    return _ret('KEEP', '—')


def aggregate_sample_grade(dispositions: List[str]) -> str:
    """Sample grade by three-axis disposition aggregation (KEEP/REVIEW/REMOVE)."""
    from .l5_threelayer import aggregate_sample_grade as _agg
    return _agg(dispositions)


def _l5_attribute(d1v: str, d2v: str, het: str,
                  ru_phen: str, gene_v: str) -> Tuple[str, str, int]:
    """Run the Verdict Integration Matrix (二点六-D) for one node/bait.

    Returns (attribution_code, grade, n_corroborating_axes). Short-circuits in
    consequence order so the first matching tier wins (natural de-duplication).
    The graph-level L2=FAIL hard short-circuit is applied upstream in scoring and
    is intentionally NOT re-evaluated here.
    """
    d1v = d1v or ''
    d2v = d2v or ''
    het = het or ''
    ru_phen = ru_phen or ''
    gene_v = gene_v or 'GENE_ABSENT'

    d1_warn_supp = d1v in ('WARN_LOW_SUPPORT', 'WARN_NO_SUPPORT')
    # fix6.9 T1/B4: consume the evidence-named het vocabulary. This appendix-only
    # routine maps ALT_HAPLOTYPE_MAJOR/MINOR to its display tiers; the authority
    # for disposition/grade is classify_node_disposition (§2.0), not this.
    het_strong = het == 'ALT_HAPLOTYPE_MAJOR'
    het_mod = het == 'ALT_HAPLOTYPE_MINOR'
    het_mis = het_strong or het_mod
    d2_warn = ('WARN' in d2v) or het_mis
    het_undecided = het in ('NO_DATA', 'NO_ALIGNED_READS', '')
    gene_absent = gene_v == 'GENE_ABSENT'

    def _n_axes(*flags) -> int:
        return sum(1 for f in flags if f)

    # --- Tier 0: off-main connected component (structural context, benign) ---
    # fix6.1b (F1): WARN_OFF_MAIN must not fall through to UNCLASSIFIED.
    if d1v == 'WARN_OFF_MAIN':
        return ('OFF_MAIN_SEGMENT', _L5_ATTRIBUTION_GRADE['OFF_MAIN_SEGMENT'], 0)

    # --- Tier 1: low-support / gene-absent segment (evidence-based) ---
    if d1_warn_supp and d2_warn and het_mis and gene_absent:
        return ('UNSUPPORTED_SEGMENT', _L5_ATTRIBUTION_GRADE['UNSUPPORTED_SEGMENT'],
                _n_axes(d1_warn_supp, d2_warn, het_mis, gene_absent))
    # --- Tier 1t: tentative (reads insufficient; F9) ---
    if d1_warn_supp and d2_warn and het_undecided and gene_absent:
        return ('UNSUPPORTED_SEGMENT_TENTATIVE',
                _L5_ATTRIBUTION_GRADE['UNSUPPORTED_SEGMENT_TENTATIVE'],
                _n_axes(d1_warn_supp, d2_warn, gene_absent))
    # --- Tier 2: structural misjoin (junction) ---
    if d2_warn and het_mis and ru_phen == 'ALT_CONFIG':
        return ('STRUCTURAL_MISJOIN', _L5_ATTRIBUTION_GRADE['STRUCTURAL_MISJOIN'],
                _n_axes(d2_warn, het_mis, True))
    # --- Tier 2c: collapsed repeat (driven by L4 ALT_CONFIG; D2 elevated only
    #     descriptive, het may be untriggered) ---
    if ru_phen == 'ALT_CONFIG':
        return ('STRUCTURAL_COLLAPSE_REPEAT',
                _L5_ATTRIBUTION_GRADE['STRUCTURAL_COLLAPSE_REPEAT'],
                _n_axes(True, het_mis))
    # --- Tier 3: configuration loss (completeness gap) ---
    # fix6.9 B4/§2.0/T12: the legacy "local het senior" deferral (the
    # ``not (het_mis and d2_warn)`` precedence) is REMOVED — causation ordering is
    # now decided once, in classify_node_disposition (§2A short-circuit), not here.
    if ru_phen == 'CONFIG_LOSS':
        # fix6.1b (T6 / A4): low-support copy nodes (low D1 + gene-absent) present
        # as LOW_SUPPORT_COPY (REVIEW), never as UNSUPPORTED/REMOVE (T6a/D4).
        if d1_warn_supp and gene_absent:
            return ('LOW_SUPPORT_COPY', _L5_ATTRIBUTION_GRADE['LOW_SUPPORT_COPY'],
                    _n_axes(d1_warn_supp, True))
        return ('CONFIG_LOSS', _L5_ATTRIBUTION_GRADE['CONFIG_LOSS'],
                _n_axes(True))
    # --- Tier 4: local misassembly (wrong base; dominant alt) ---
    if het_strong and d2_warn:
        return ('LOCAL_MISASSEMBLY_STRONG',
                _L5_ATTRIBUTION_GRADE['LOCAL_MISASSEMBLY_STRONG'],
                _n_axes(d2_warn, True))
    if het_mod and d2_warn:
        return ('LOCAL_MISASSEMBLY_MODERATE',
                _L5_ATTRIBUTION_GRADE['LOCAL_MISASSEMBLY_MODERATE'],
                _n_axes(d2_warn, True))
    # --- Tier 5: true polymorphism / heteroplasmy (benign) ---
    if het == 'POLYMORPHISM':
        return ('POLYMORPHISM_HETEROPLASMY',
                _L5_ATTRIBUTION_GRADE['POLYMORPHISM_HETEROPLASMY'],
                _n_axes(True))
    # --- Tier 6: benign low window (assembly confirmed by consistent reads) ---
    if het == 'CONSISTENT':
        return ('BENIGN_LOW_WINDOW', _L5_ATTRIBUTION_GRADE['BENIGN_LOW_WINDOW'],
                _n_axes(True))
    # --- Tier 7: undecided (reads insufficient at a D2 WARN) ---
    if het_undecided and d2_warn:
        return ('INSUFFICIENT_EVIDENCE',
                _L5_ATTRIBUTION_GRADE['INSUFFICIENT_EVIDENCE'], 0)
    # --- Fallback: read-unsupported connection with no het evidence ---
    if d1v == 'WARN_NO_SUPPORT':
        return ('FALSE_CONNECTION', _L5_ATTRIBUTION_GRADE['FALSE_CONNECTION'],
                _n_axes(True))
    return ('UNCLASSIFIED', _L5_ATTRIBUTION_GRADE['UNCLASSIFIED'], 0)


def _l5_confidence_label(n_axes: int) -> str:
    if n_axes >= 3:
        return 'high'
    if n_axes == 2:
        return 'medium'
    return 'low'


def build_l5_attribution_matrix(
    unified_rows: List[Dict],
    l4_per_ru: Optional[List[Dict]] = None,
    node_gene_verdict: Optional[Dict[str, str]] = None,
) -> Tuple[List[Dict], List[Dict], str]:
    """fix5 T4/T4-c + fix6.9 §2.0: bait×RU attribution matrix (appendix only).

    Returns (main_rows, l4_only_rows, l5_grade).

    main_rows: one row per L3 WARN bait (Q2/Q3/Q4), bait-driven (二点六-F main
        table). hub baits spanning multiple RUs fold CONSISTENT RUs into a context
        count and only surface overlapping WARN RUs; >1 WARN RU expands to
        per-WARN-RU sub-rows.
    l4_only_rows: WARN RUs that sit on D1/D2-healthy nodes (no WARN bait to hang
        off) -> the L4-only completeness/structure secondary table (matrix 2c/3).
    l5_grade: worst attribution grade across both tables (legacy A0 rollup).
        fix6.9: **not** the overall/sample driver — ``assess_graph`` uses
        ``build_l5_node_disposition`` / ``_l5_disp_grade`` instead (§2.0).
    """
    node_gene_verdict = node_gene_verdict or {}
    l4_per_ru = l4_per_ru or []

    # node -> list of (ru_phenomenon, ru_id) for WARN (non-CONSISTENT) RUs.
    _warn_ru_by_node: Dict[str, List[Tuple[str, str]]] = defaultdict(list)
    for ru in l4_per_ru:
        phen = ru.get('ru_phenomenon', ru.get('classification', ''))
        if phen and phen != 'CONSISTENT':
            for n in ru.get('ru_nodes', []) or []:
                _warn_ru_by_node[n].append((phen, ru.get('ru_id', '')))

    warn_rows = [r for r in unified_rows if r.get('grade') != 'PASS']
    warn_bait_nodes = {r.get('node_id', '') for r in warn_rows if r.get('node_id')}

    main_rows: List[Dict] = []
    _consumed_ru_ids: set = set()

    for r in warn_rows:
        nid = r.get('node_id', '')
        d1v = r.get('verdict_support', '')
        d2v = r.get('verdict_continuity', '')
        het = r.get('het_verdict', '')
        gene_v = node_gene_verdict.get(nid, 'GENE_ABSENT')

        overlap_warn = _warn_ru_by_node.get(nid, [])
        n_consistent_ru = sum(
            1 for ru in l4_per_ru
            if nid in (ru.get('ru_nodes', []) or [])
            and ru.get('ru_phenomenon', ru.get('classification', '')) == 'CONSISTENT'
        )

        if len(overlap_warn) <= 1:
            ru_phen = overlap_warn[0][0] if overlap_warn else ''
            ru_id = overlap_warn[0][1] if overlap_warn else ''
            if ru_id:
                _consumed_ru_ids.add(ru_id)
            attribution, grade, n_axes = _l5_attribute(
                d1v, d2v, het, ru_phen, gene_v)
            main_rows.append(_build_l5_matrix_row(
                r, gene_v, ru_phen, ru_id, n_consistent_ru,
                attribution, grade, n_axes))
        else:
            # >1 WARN RU on this bait -> expand to per-WARN-RU sub-rows.
            for phen, ru_id in overlap_warn:
                _consumed_ru_ids.add(ru_id)
                attribution, grade, n_axes = _l5_attribute(
                    d1v, d2v, het, phen, gene_v)
                main_rows.append(_build_l5_matrix_row(
                    r, gene_v, phen, ru_id, n_consistent_ru,
                    attribution, grade, n_axes, sub_row=True))

    # L4-only secondary table: WARN RUs whose nodes carry no WARN bait.
    l4_only_rows: List[Dict] = []
    for ru in l4_per_ru:
        phen = ru.get('ru_phenomenon', ru.get('classification', ''))
        if not phen or phen == 'CONSISTENT':
            continue
        ru_id = ru.get('ru_id', '')
        if ru_id in _consumed_ru_ids:
            continue
        ru_nodes = ru.get('ru_nodes', []) or []
        if any(n in warn_bait_nodes for n in ru_nodes):
            continue
        gene_vs = [node_gene_verdict.get(n, 'GENE_ABSENT') for n in ru_nodes]
        gene_v = 'GENE_RICH' if 'GENE_RICH' in gene_vs else (
            'GENE_SPARSE' if 'GENE_SPARSE' in gene_vs else 'GENE_ABSENT')
        attribution, grade, n_axes = _l5_attribute(
            'PASS_SUPPORT', 'PASS_CONTINUOUS', '', phen, gene_v)
        l4_only_rows.append({
            'ru_id': ru_id,
            'ru_nodes': ','.join(ru_nodes),
            'copy_support_status': ru.get('copy_support_status', ''),
            'ru_phenomenon': phen,
            'node_gene_verdict': gene_v,
            'l5_attribution': attribution,
            'grade': grade,
            'confidence': _l5_confidence_label(n_axes),
            'evidence_chain': (f"L4-RU:{phen} → L2-node:{gene_v} "
                               f"→ L5:{attribution}"),
        })

    # fix6.9: het ALT_HAPLOTYPE_* baits are no longer required to enter this
    # (appendix) matrix — the §2A node disposition engine consumes het_verdict
    # directly from the node-interior row, so het-only nodes are caught by the
    # authoritative L5_node_disposition table regardless of this bait×RU matrix.

    # L5 grade = worst attribution across both tables (appendix only; NOT the
    # overall-grade driver — see assess_graph _l5_disp_grade / §2.0).
    l5_grade = 'PASS'
    for row in main_rows + l4_only_rows:
        g = row.get('grade', 'PASS')
        if _L5_GRADE_ORDER.get(g, 0) > _L5_GRADE_ORDER.get(l5_grade, 0):
            l5_grade = g
    if l5_grade == 'INFO':
        l5_grade = 'PASS'

    logging.info(
        "  L5 attribution: %d bait row(s), %d L4-only row(s); L5 grade=%s",
        len(main_rows), len(l4_only_rows), l5_grade)
    return main_rows, l4_only_rows, l5_grade


def _l5_ru_phenomenon_display(ru_phen: str, ru_id: str, attribution: str) -> str:
    """fix6.1b (T4): hide inherited CONFIG_LOSS when local het attribution wins."""
    if (ru_phen == 'CONFIG_LOSS' and ru_id
            and attribution in ('LOCAL_MISASSEMBLY_MODERATE',
                                'LOCAL_MISASSEMBLY_STRONG')):
        return f'—({ru_id} local-mis senior)'
    if ru_phen and ru_id:
        return f'{ru_phen}({ru_id})'
    return ru_phen or '—'


def _build_l5_matrix_row(r: Dict, gene_v: str, ru_phen: str, ru_id: str,
                         n_consistent_ru: int, attribution: str, grade: str,
                         n_axes: int, sub_row: bool = False) -> Dict:
    """Assemble one bait-driven L5 matrix row + its evidence chain string."""
    d1v = r.get('verdict_support', '') or '—'
    d2v = r.get('verdict_continuity', '') or '—'
    het = r.get('het_verdict', '') or 'N/A'
    # fix6.1 (A2 / L5-H3): surface the real problem node behind a hub-path bait.
    # zero_window_source_nodes (from L3 _derive_zero_window_sources) maps a bait's
    # zero-coverage windows back to the actual upstream/hub/downstream node that
    # produced them, so the evidence chain points at the true culprit rather than
    # only the bait's own node.
    _zw_raw = r.get('zero_window_source_nodes', '')
    if isinstance(_zw_raw, (list, tuple, set)):
        _zw = ','.join(str(x) for x in _zw_raw if x)
    else:
        _zw = str(_zw_raw or '')
    _hs_raw = r.get('het_region_source_nodes', '')
    if isinstance(_hs_raw, (list, tuple, set)):
        _hs = ','.join(str(x) for x in _hs_raw if x)
    else:
        _hs = str(_hs_raw or '')
    _d2_disp = f"{d2v} (src:{_zw})" if _zw else d2v
    ru_disp = _l5_ru_phenomenon_display(ru_phen, ru_id, attribution)
    chain = (f"L2:{gene_v} → D1:{d1v} → D2:{_d2_disp} → Het:{het} "
             f"→ L4:{ru_disp} → L5:{attribution}")
    return {
        'bait_id': r.get('bait_id', ''),
        'node_id': r.get('node_id', ''),
        'quadrant': r.get('quadrant', ''),
        'd1_verdict': r.get('verdict_support', ''),
        'd2_verdict': r.get('verdict_continuity', ''),
        'het_verdict': r.get('het_verdict', ''),
        'ru_phenomenon': ru_phen,
        'ru_id': ru_id,
        'n_consistent_ru': n_consistent_ru,
        'node_gene_verdict': gene_v,
        'zero_window_source_nodes': _zw,
        'het_region_source_nodes': _hs,
        'l5_attribution': attribution,
        'grade': grade,
        'confidence': _l5_confidence_label(n_axes),
        'is_sub_row': sub_row,
        'evidence_chain': chain,
    }


def write_l5_attribution_tsv(main_rows: List[Dict], l4_only_rows: List[Dict],
                             output_path: str) -> None:
    """Write the L5 attribution matrix (main + L4-only) to a single TSV."""
    columns = [
        'table', 'bait_id', 'node_id', 'ru_id', 'quadrant',
        'd1_verdict', 'd2_verdict', 'het_verdict', 'ru_phenomenon',
        'node_gene_verdict', 'n_consistent_ru',
        # fix6.1 (A2 / L5-H3): real problem node behind hub-path zero windows.
        'zero_window_source_nodes', 'het_region_source_nodes',
        'l5_attribution', 'grade', 'confidence', 'evidence_chain',
    ]
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(columns) + '\n')
        for row in main_rows:
            row = {**row, 'table': 'bait'}
            f.write('\t'.join(str(row.get(c, '')) for c in columns) + '\n')
        for row in l4_only_rows:
            row = {**row, 'table': 'l4_only'}
            f.write('\t'.join(str(row.get(c, '')) for c in columns) + '\n')
    logging.info(
        f'  Written: {output_path} '
        f'({len(main_rows)} bait + {len(l4_only_rows)} L4-only rows)')


# ---------------------------------------------------------------------------
# fix6.3 F4/T5: node-level L5 verdict table (one row per graph node)
# ---------------------------------------------------------------------------

# L-D: authoritative per-node table is the V5 35-column contract.
from .l5_threelayer import V5_LONG_COLS as L5_NODE_DISPOSITION_COLUMNS  # noqa: E402

# Node-interior D2 codes that count as a real depth gap (zero/discontinuous).
# Deliberately EXCLUDES WARN_JUNCTION_GAP (a junction-layer code, not interior).
_D2_DISCONT_CODES = (
    'WARN_ZERO_WINDOWS', 'WARN_DISCONTINUOUS', 'WARN_LOW_COVERAGE_WINDOWS',
    'WARN_INSUFFICIENT_COVERAGE', 'WARN_BOUNDARY_PARTIAL', 'EDGE_DEPLETED',
)

# fix6.10 v3 (ADR §9 / merged §3.1): canonical severity-resolution constants.
# CHECK is an internal readability alias; it ALWAYS persists as the string
# 'REVIEW' (L5_DISPOSITIONS = KEEP/REVIEW/REMOVE_CANDIDATE; aggregate_sample_grade
# only honours 'REVIEW'). NEVER introduce a 'CHECK' enum value.
CHECK = 'REVIEW'

# het verdicts that are NOT an alt-haplotype signal (existence-failure exemption).
BENIGN_HET = frozenset({'NO_ALT_HAPLOTYPE', 'NO_DATA', 'NO_ALIGNED_READS', ''})

# D-610-10: a node shorter than this cannot be fairly evaluated (its core window
# is swallowed by the boundary taper). MIN_EVALUABLE_BP = 2 * the BSE bridge
# window (UNIFORMITY_WINDOW_SIZE); taken from BSE config, never hard-coded.
MIN_EVALUABLE_BP = 2 * UNIFORMITY_WINDOW_SIZE

# 610-v3-C: normalise the T-B-clean support verdict into the §3.1 d1 vocabulary
# (PASS_SUPPORT / LOW_SUPPORT / NO_SUPPORT). Topology no longer overwrites it.
_D1_NORMALIZE = {
    'PASS_SUPPORT': 'PASS_SUPPORT',
    'WARN_LOW_SUPPORT': 'LOW_SUPPORT',
    'WARN_NO_SUPPORT': 'NO_SUPPORT',
}


def _l5_join_sources(raw) -> str:
    """Normalise a source-node field (list/set/str) into a comma string."""
    if isinstance(raw, (list, tuple, set)):
        return ','.join(str(x) for x in raw if x)
    return str(raw or '')


def _collect_node_evidence(nid, node_bait, gene_ev, free_diag, pns, rus,
                           off_main_set, warn_adjacent, missing_S_pairs,
                           support_threshold, sample_l2_grade='',
                           incident_path_baits=None):
    """fix6.9 §3b.1: single-entry per-node evidence collector for the §2A engine.

    Pulls every ``n.*`` factor from its authoritative source (L2 gene evidence,
    L3 node-interior bait row, L3 window het, per_node_synthesis rollup, L4
    per-RU, T7-③ adjacency, |S| keying) into one SimpleNamespace, then
    classify_node_disposition(n) consumes it. Keeps fields from scattering.
    """
    nb = node_bait or {}
    interior = (pns or {}).get('interior', {})
    psum = (pns or {}).get('path_summary', {})

    d1v = nb.get('verdict_support', '') or ''
    d2v = nb.get('verdict_continuity', '') or ''
    het = nb.get('het_verdict', '') or ''

    # fix6.11 T-D4-b (D-701-1): if this node has incident junction/path baits whose
    # het evidence traces back to this node (per-region het_region_source_nodes,
    # matched EXACTLY — no permissive fallback, unlike the L3 presentation-layer
    # _het_applies_to_bait), and that traced het is MORE severe than this node's
    # own node-bait het, adopt the traced evidence for verdict purposes. E1-E3
    # (het_in_ru_span / has_supported_swapped_path / d2_zero_or_discont) stay
    # node-own — they describe this node's structural context, independent of
    # which bait's reads produced the winning het signal. Matched per-region
    # (NOT bait-level aggregation) so a multi-region bait tracing to different
    # nodes routes each region's evidence to the right node.
    _HET_SEV = {'ALT_HAPLOTYPE_MAJOR': 4, 'ALT_HAPLOTYPE_MINOR': 3,
                'NO_ALT_HAPLOTYPE': 1, 'NO_DATA': 0, 'NO_ALIGNED_READS': 0, '': 0}
    alt_freq = float(nb.get('alt_haplotype_freq', 0.0) or 0.0)
    n_var = int(nb.get('n_variant_sites', 0) or 0)
    alt_coh = float(nb.get('alt_coherence', 0.0) or 0.0)
    het_traced_from = ''
    for _pb in (incident_path_baits or []):
        _p_uid = _pb.get('unit_id', '') or ''
        for _reg in (_pb.get('het_regions', []) or []):
            _p_het = _reg.get('het_verdict', '') or ''
            if _HET_SEV.get(_p_het, 0) <= _HET_SEV.get(het, 0):
                continue
            _src = _reg.get('het_region_source_nodes', '')
            _srcs = ([s.strip() for s in _src.split(',') if s.strip()]
                     if isinstance(_src, str) else list(_src or []))
            if nid not in _srcs:
                continue
            het = _p_het
            alt_freq = float(_reg.get('alt_haplotype_freq', 0.0) or 0.0)
            n_var = int(_reg.get('n_variant_sites', 0) or 0)
            alt_coh = float(_reg.get('alt_coherence', 0.0) or 0.0)
            het_traced_from = _p_uid

    # unique_fraction (free/isolated nodes only -> numeric; else None).
    # Do not use ``or 'nan'``: a true 0.0 machine value is valid and must
    # survive (REPEAT_REDUNDANT / unique_fraction == 0 gate).
    uf = None
    if free_diag is not None:
        raw_uf = free_diag.get('unique_fraction', '')
        if raw_uf is None or raw_uf == '':
            uf = None
        else:
            try:
                uf = float(raw_uf)
            except (TypeError, ValueError):
                uf = None
            if uf is not None and uf != uf:  # NaN
                uf = None

    rus = rus or []
    has_recomb_ru = any(
        ru.get('classification', ru.get('ru_phenomenon', '')) in (
            'CONFIG_LOSS', 'ALT_CONFIG') for ru in rus)
    has_counted_S = any(
        ru.get('counted_in_S') and ru.get(
            'classification', ru.get('ru_phenomenon', '')) in (
            'CONFIG_LOSS', 'ALT_CONFIG') for ru in rus)
    low_support_copy = any(
        ru.get('classification', ru.get('ru_phenomenon', '')) in (
            'CONFIG_LOSS', 'ALT_CONFIG')
        and ru.get('copy_support_status', '') in (
            'WARN_LOW_SUPPORT', 'WARN_NO_SUPPORT')
        for ru in rus)

    is_off_main = bool(
        (nid in off_main_set) or (free_diag is not None)
        or interior.get('graph') == 'off_main'
        or psum.get('off_main_flag'))

    # 610-v3-C: topology (T-B graph_topology column) -> mutually-exclusive bools
    # with tie-break off_main > dangling > isolated (matches §3.2 / _topo_attr).
    graph_topology = (nb.get('graph_topology', '')
                      or interior.get('graph_topology', '') or '')
    dangling = (graph_topology == 'dangling') and not is_off_main
    isolated = (graph_topology == 'isolated') and not is_off_main and not dangling

    # 610-v3-C: normalise the T-B-clean support verdict into the §3.1 d1 alphabet
    # (replaces the d1_verdict-with-override read the legacy engine relied on).
    d1_norm = _D1_NORMALIZE.get(d1v, d1v)
    d2_discont = d2v in _D2_DISCONT_CODES
    # benign low/zero window with read-consistent het -> KEEP (位点级良性低窗).
    benign_low_window = d2_discont and (het in BENIGN_HET)
    # node bait length (D-610-10 short-node guard).
    node_length = int(nb.get('node_length', 0) or 0)

    return SimpleNamespace(
        node=nid,
        n_complete_mt_genes=int((gene_ev or {}).get('n_complete_mt', 0) or 0),
        n_complete_pt_genes=int((gene_ev or {}).get('n_complete_pt', 0) or 0),
        # fix6.11 T-D4-b: het + its freq/n_var/coherence are the (possibly)
        # traced-junction-merged values computed above; het_traced_from_junction
        # _bait records the source bait for the evidence-summary annotation.
        het_verdict=het,
        alt_haplotype_freq=alt_freq,
        n_variant_sites=n_var,
        alt_coherence=alt_coh,
        alt_coherence_high=(alt_coh >= _ALT_COHERENCE_HIGH),
        het_traced_from_junction_bait=het_traced_from,
        # 610-v3-C: §3.1 normalised D1 + topology fields.
        d1=d1_norm,
        d1_verdict=d1v,
        d2_verdict=d2v,
        d1_low_support=d1v in ('WARN_LOW_SUPPORT', 'WARN_NO_SUPPORT'),
        d2_discontinuous=d2_discont,
        d2_continuous=not d2_discont,
        d2_zero_or_discont=d2_discont,
        benign_low_window=benign_low_window,
        node_length=node_length,
        graph_topology=graph_topology,
        dangling=dangling,
        isolated=isolated,
        het_in_ru_span=has_recomb_ru,
        has_supported_swapped_path=has_counted_S,
        low_support_copy_with_recomb=low_support_copy,
        unique_fraction=uf,
        rollup_continuity_warn=bool(interior.get('rollup_continuity_warn')),
        rollup_junctions_warn=bool(interior.get('rollup_junctions_warn')),
        worst_path_class=psum.get('worst_path_class', '') or '',
        best_n_bridge=psum.get('best_n_bridge', 0),
        off_main=is_off_main,
        is_closed=bool(nb.get('is_closed', interior.get('is_closed', False))),
        warn_adjacent=warn_adjacent or '',
        l4_rus=rus,
        sample_missing_S_pairs=missing_S_pairs or [],
        free_diag=free_diag,
        # T-D2-b (fix7.01): sample-level L2 grade for the FALSE_CONNECTION
        # evidence chain (NUMT corroboration when the whole assembly's gene
        # completeness is FAIL). Node-level classification is unaffected.
        sample_l2_grade=sample_l2_grade or '',
    )


def _index_path_baits_by_touched_nodes(node_rows: Optional[List[Dict]]
                                       ) -> Dict[str, List[Dict]]:
    """fix6.11 patch (T-D4-c): index path/junction bait rows by every node they
    can supply het evidence for -- their own hub node (node_id) AND any
    neighbor node named in a per-region het_region_source_nodes. Mirrors the
    hub-or-neighbor bidirectional matching _junctions_for_node
    (l3_synthesis.py:308-315) already uses for junction_rows, generalised from
    a fixed 2-element set to an N-element set (hub + however many neighbors
    the bait's regions trace to).

    _collect_node_evidence still matches per-region on
    het_region_source_nodes == nid downstream, so registering the same bait
    row under multiple node keys here is safe -- it only widens the candidate
    pool and never changes which regions a given node actually adopts.
    Regression context: with the old single-key (node_id-only) grouping, het
    evidence tracing to a neighbor node (rather than the bait's own hub) was
    silently dropped at candidate-set construction time. Real-data instance:
    Arabidopsis_thaliana_hybrid_assembly's path_edge_4-_edge_3+_edge_5+
    (hub=edge_3, region1 traces to neighbor edge_4).
    """
    out: Dict[str, List[Dict]] = defaultdict(list)
    for r in node_rows or []:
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
            out[nid].append(r)
    return out


def build_l5_node_disposition(
    node_rows: List[Dict],
    l4_per_ru: Optional[List[Dict]] = None,
    node_gene_evidence: Optional[Dict[str, Dict]] = None,
    per_node_synthesis: Optional[Dict[str, Dict]] = None,
    free_node_results: Optional[List[Dict]] = None,
    off_main_nodes: Optional[List[str]] = None,
    warn_adjacent_map: Optional[Dict[str, str]] = None,
    missing_supported_pairs: Optional[List] = None,
    support_threshold: int = 1,
    sample_l2_grade: str = '',
) -> Tuple[List[Dict], str]:
    """fix6.9 T4/T9/§2A: the SINGLE authoritative per-node disposition builder.

    Refactor of the retired ``build_l5_node_verdict``. For every graph node it
    collects L1-L4 + synthesis-rollup evidence (T9/B5: per_node_synthesis is the
    node-axis authority), runs the §2A biological short-circuit
    (classify_node_disposition), and emits one row per node. Returns
    (rows, sample_grade) where sample_grade = disposition aggregation (T4).
    """
    l4_per_ru = l4_per_ru or []
    node_gene_evidence = node_gene_evidence or {}
    per_node_synthesis = per_node_synthesis or {}
    off_main_set = set(off_main_nodes or [])
    warn_adjacent_map = warn_adjacent_map or {}
    missing_pairs = [tuple(p) for p in (missing_supported_pairs or [])]

    free_diag: Dict[str, Dict] = {}
    free_ids: set = set()
    for fr in (free_node_results or []):
        nid = fr.get('node_id', '')
        if nid:
            free_ids.add(nid)
            free_diag[nid] = fr

    node_bait: Dict[str, Dict] = {}
    for r in node_rows or []:
        if r.get('bait_mode') != 'node':
            continue
        nid = r.get('node_id', '')
        if nid and nid not in node_bait:
            node_bait[nid] = r

    # fix6.11 T-D4-b + patch T-D4-c: incident (non-node) path/junction baits
    # indexed by every node they can supply het evidence for (hub node_id AND
    # any neighbor named in a per-region het_region_source_nodes), so
    # _collect_node_evidence can merge junction het regions that trace back to
    # a node even when that node is a neighbor, not the bait's own hub.
    # r['het_regions'] is already attached per bait row (node_continuity).
    path_baits_by_node = _index_path_baits_by_touched_nodes(node_rows)

    ru_by_node: Dict[str, List[Dict]] = defaultdict(list)
    for ru in l4_per_ru:
        for n in (ru.get('ru_nodes', []) or []):
            ru_by_node[n].append(ru)

    node_ids = set(node_bait) | off_main_set | free_ids
    node_ids |= {n for ru in l4_per_ru for n in (ru.get('ru_nodes', []) or [])}
    node_ids |= set(node_gene_evidence.keys())
    node_ids |= set(per_node_synthesis.keys())
    node_ids = {n for n in node_ids if n}

    from . import l5_threelayer
    rows: List[Dict] = []
    dispositions: List[str] = []
    for nid in sorted(node_ids, key=natural_node_id_key):
        n = _collect_node_evidence(
            nid, node_bait.get(nid, {}), node_gene_evidence.get(nid, {}),
            free_diag.get(nid), per_node_synthesis.get(nid, {}),
            ru_by_node.get(nid, []), off_main_set,
            warn_adjacent_map.get(nid, ''), missing_pairs, support_threshold,
            sample_l2_grade=sample_l2_grade,
            incident_path_baits=path_baits_by_node.get(nid, []))
        n.node_id = nid
        n.node_type = getattr(n, 'node_type', '') or getattr(n, 'graph_topology', '') or ''
        n.identity_code = l5_threelayer.identity_code(
            int(getattr(n, 'n_complete_mt_genes', 0) or 0),
            int(getattr(n, 'n_complete_pt_genes', 0) or 0),
        )
        n.junction_warn = bool(getattr(n, 'rollup_junctions_warn', False))
        rus = getattr(n, 'l4_rus', None) or []
        n.ru_config_classes = [
            ru.get('classification') for ru in rus
            if ru.get('counted_in_S') and ru.get('classification') in ('CONFIG_LOSS', 'ALT_CONFIG')
        ]
        unique_present = getattr(n, 'unique_fraction', None) != 0
        n.self_contained = (
            getattr(n, 'd1', '') == 'PASS_SUPPORT'
            and not getattr(n, 'd2_discontinuous', False)
            and unique_present
        )
        classified = l5_threelayer.classify_node(n)
        disp = classified['disposition_recommend']
        dispositions.append(disp)
        result = l5_threelayer.L5Result(
            tool='',
            species='',
            node_id=nid,
            sample_l2_grade=getattr(n, 'sample_l2_grade', '') or '',
            node_type=classified['node_type'],
            n_complete_mt_genes=classified['n_complete_mt_genes'],
            n_complete_pt_genes=classified['n_complete_pt_genes'],
            node_length_bp=getattr(n, 'node_length', 0) or 0,
            identity_code=classified['identity_code'],
            depth_ratio=l5_threelayer.format_depth_ratio(classified.get('depth_ratio')),
            phenomenon_topology=classified['phenomenon_topology'],
            phenomenon_sequence=classified['phenomenon_sequence'],
            phenomenon_structure=classified['phenomenon_structure'],
            disposition_recommend=disp,
            risk_annotation=classified['risk_annotation'],
            origin_sequence=classified['origin_sequence'],
            origin_inference_status=classified['origin_inference_status'],
            origin_evidence_tier=l5_threelayer.origin_evidence_tier(
                classified['origin_sequence'], classified['phenomenon_sequence'],
                classified.get('depth_ratio')),
            evidence_summary=l5_threelayer.evidence_summary_from_result(classified, n),
            suggested_action=l5_threelayer.suggested_action_from_result(classified),
            t_disposition=classified['t_disposition'],
            s_disposition=classified['s_disposition'],
        )
        row = result.to_html_row()
        row['node'] = nid
        rows.append(row)

    sample_grade = aggregate_sample_grade(dispositions)
    _counts = {d: dispositions.count(d) for d in set(dispositions)}
    logging.info(
        "  L5 node disposition: %d node(s) — %s; sample_grade=%s",
        len(rows), ', '.join(f'{k}={v}' for k, v in sorted(_counts.items())),
        sample_grade)
    return rows, sample_grade


def natural_node_id_key(node_id: str):
    """Natural sort key for node ids (edge_2 before edge_10)."""
    import re as _re
    m = _re.search(r'(\d+)', str(node_id))
    return (int(m.group(1)) if m else 10 ** 9, str(node_id))


def write_l5_node_disposition_tsv(rows: List[Dict], output_path: str) -> None:
    """Write the authoritative 35-column L5_node_disposition.tsv."""
    from . import l5_threelayer
    results = []
    for row in rows:
        if isinstance(row, l5_threelayer.L5Result):
            results.append(row)
            continue
        kwargs = {k: row.get(k, '') for k in l5_threelayer.V5_LONG_COLS}
        kwargs['node_id'] = row.get('node_id') or row.get('node') or ''
        kwargs['n_complete_mt_genes'] = int(row.get('n_complete_mt_genes') or 0)
        kwargs['n_complete_pt_genes'] = int(row.get('n_complete_pt_genes') or 0)
        results.append(l5_threelayer.L5Result(**kwargs))
    l5_threelayer.write_l5_node_disposition_tsv(results, output_path)


def write_l5_node_verdict_deprecated_stub(output_path: str) -> None:
    """fix6.9 §2.0/D2: L5_node_verdict.tsv is DEPRECATED (superseded by
    L5_node_disposition.tsv). Write a header-only deprecation stub so any stale
    downstream reader gets no rows and a clear pointer (file kept this round;
    physical removal is deferred to T10 post-pilot housekeeping)."""
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write('# DEPRECATED fix6.9: superseded by L5_node_disposition.tsv '
                '(do not consume this file)\n')
    logging.info(f'  Written: {output_path} (DEPRECATED stub)')


# ---------------------------------------------------------------------------
# R3: L4 Quadrant Scatter Chart Visualization
# ---------------------------------------------------------------------------

def render_quadrant_plot(node_quadrants: Dict[str, Dict], output_path: str,
                         unit_rows: Optional[List[Dict]] = None) -> List[Dict]:
    """Render publication-quality 2D quadrant scatter plot.

    Design v4.9:
      - SVG output (with PNG fallback)
      - Square markers for node baits, triangle markers for path baits
      - Green/orange/red for PASS/WARN/FAIL (no Q1-Q4 labels)
      - Numbered labels only for WARN/FAIL points; PASS points unlabelled
      - Legend outside the plot area (right side)
      - Returns lookup table: [{number, unit_id, bait_mode, d1_verdict, d2_verdict}]
    """
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
    except ImportError:
        logging.warning("  R3: matplotlib not available; skipping quadrant plot")
        return []

    if not node_quadrants and not unit_rows:
        return []

    PASS_COLOR = '#2e7d32'
    WARN_COLOR = '#e65100'
    FAIL_COLOR = '#c62828'

    def _verdict_color(d1v: str, d2v: str) -> str:
        d1_pass = 'PASS' in (d1v or '').upper()
        d2_pass = 'PASS' in (d2v or '').upper()
        if d1_pass and d2_pass:
            return PASS_COLOR
        d1_fail = 'FAIL' in (d1v or '').upper()
        d2_fail = 'FAIL' in (d2v or '').upper()
        if d1_fail or d2_fail:
            return FAIL_COLOR
        return WARN_COLOR

    def _overall_status(d1v: str, d2v: str) -> str:
        d1_pass = 'PASS' in (d1v or '').upper()
        d2_pass = 'PASS' in (d2v or '').upper()
        if d1_pass and d2_pass:
            return 'PASS'
        d1_fail = 'FAIL' in (d1v or '').upper()
        d2_fail = 'FAIL' in (d2v or '').upper()
        if d1_fail or d2_fail:
            return 'FAIL'
        return 'WARN'

    fig, ax = plt.subplots(figsize=(7, 6), dpi=300, facecolor='white')
    ax.set_facecolor('white')

    lookup_table: List[Dict] = []
    label_counter = 0

    if unit_rows:
        points = []
        for idx, row in enumerate(unit_rows, 1):
            uid = row.get('unit_id', '')
            nid = row.get('node_id', '')
            n_sup = row.get('n_support', 0) or 0
            thr = row.get('support_threshold', 1) or 1
            zf = row.get('zero_window_frac', 0) or 0
            lwf = row.get('low_window_frac', 0) or 0
            bait_mode = row.get('bait_mode', 'node')
            d1v = row.get('d1_verdict', 'PASS')
            d2v = row.get('d2_verdict', 'PASS')
            bait_id = row.get('bait_id', f'#{idx}')

            x_val = min(n_sup / max(thr, 1), 5.0)
            y_val = row.get('continuity_score', max(0.0, 1.0 - zf - 0.5 * lwf))

            points.append({
                'uid': uid, 'nid': nid, 'x': x_val, 'y': y_val,
                'bait_mode': bait_mode, 'd1v': d1v, 'd2v': d2v,
                'bait_id': bait_id, 'idx': idx,
            })

            lookup_table.append({
                'number': bait_id,
                'unit_id': uid,
                'node_id': nid,
                'bait_mode': bait_mode,
                'support_ratio': round(x_val, 3),
                'continuity_score': round(y_val, 3),
                'd1_verdict': d1v,
                'd2_verdict': d2v,
            })

        ax.axhline(1.0, color='#9E9E9E', linewidth=0.8, linestyle='--', alpha=0.5)
        ax.axvline(1.0, color='#9E9E9E', linewidth=0.8, linestyle='--', alpha=0.5)

        max_x = max((p['x'] for p in points), default=5.0)
        x_lim = max(5.0, max_x + 0.5)

        coord_groups = {}
        for p in points:
            key = (round(p['x'], 4), round(p['y'], 4))
            coord_groups.setdefault(key, []).append(p)

        _lbl_positions: List[tuple] = []
        for (gx, gy), group in coord_groups.items():
            worst_d1v = group[0]['d1v']
            worst_d2v = group[0]['d2v']
            for p in group:
                if _overall_status(p['d1v'], p['d2v']) == 'FAIL':
                    worst_d1v, worst_d2v = p['d1v'], p['d2v']
                    break
                if _overall_status(p['d1v'], p['d2v']) == 'WARN':
                    worst_d1v, worst_d2v = p['d1v'], p['d2v']

            color = _verdict_color(worst_d1v, worst_d2v)
            is_path = any(p['bait_mode'] in ('path', 'hub_path', 'junction') for p in group)
            marker = '^' if is_path else 's'
            size = 50 if is_path else 70

            ax.scatter(gx, gy, s=size, c=color, marker=marker,
                       alpha=0.80, edgecolors='#424242', linewidths=0.6, zorder=5)

            label_text = ','.join(str(p['bait_id']) for p in group)
            _lbl_positions.append((gx, gy, label_text))

        _used_offsets: List[tuple] = []
        for (lx, ly, ltxt) in _lbl_positions:
            oy = 6
            for (ux, uy) in _used_offsets:
                if abs(lx - ux) < 0.3 and abs(ly + oy / 72 - uy) < 0.04:
                    oy += 10
            ax.annotate(ltxt, (lx, ly),
                        fontsize=7, fontweight='bold', color='#212121',
                        ha='center', va='bottom', xytext=(0, oy),
                        textcoords='offset points', zorder=7)
            _used_offsets.append((lx, ly + oy / 72))

        max_y = max((p['y'] for p in points), default=1.0)
        y_upper = max(1.10, max_y + 0.10)
        ax.set_xlim(-0.1, x_lim)
        ax.set_ylim(-0.05, y_upper)
        ax.set_xlabel('Support Ratio (n_support / threshold)', fontsize=11,
                       fontfamily='sans-serif')
        ax.set_ylabel('Continuity Score (1 − zero_window_frac)', fontsize=11,
                       fontfamily='sans-serif')
    else:
        ax.axhline(0.5, color='#9E9E9E', linewidth=0.8, linestyle='--', alpha=0.5)
        ax.axvline(0.5, color='#9E9E9E', linewidth=0.8, linestyle='--', alpha=0.5)

        import random
        for nid, info in node_quadrants.items():
            d1 = info.get('d1_verdict', 'PASS')
            d2 = info.get('d2_verdict', 'PASS')
            ntype = info.get('node_type', 'simple')
            color = _verdict_color(d1, d2)
            status = _overall_status(d1, d2)

            x = 0.75 if 'PASS' in d1.upper() else 0.25
            y = 0.75 if 'PASS' in d2.upper() else 0.25
            x += random.uniform(-0.08, 0.08)
            y += random.uniform(-0.08, 0.08)

            ax.scatter(x, y, s=70, c=color, marker='s', alpha=0.80,
                       edgecolors='#424242', linewidths=0.6, zorder=5)

            if status != 'PASS':
                label_counter += 1
                ax.annotate(str(label_counter), (x, y), fontsize=7,
                            fontweight='bold', color='#212121',
                            ha='center', va='bottom', xytext=(0, 6),
                            textcoords='offset points', zorder=7)
                lookup_table.append({
                    'number': label_counter,
                    'unit_id': nid,
                    'node_id': nid,
                    'bait_mode': 'node',
                    'd1_verdict': d1,
                    'd2_verdict': d2,
                })

        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xlabel('D1 Read Support', fontsize=11, fontfamily='sans-serif')
        ax.set_ylabel('D2 Depth Continuity', fontsize=11, fontfamily='sans-serif')

    ax.set_title('L5 Assessment Overview', fontsize=13, fontweight='bold',
                 fontfamily='sans-serif')
    ax.tick_params(labelsize=9)
    for spine in ax.spines.values():
        spine.set_linewidth(0.6)
    ax.grid(False)

    _present_statuses = set()
    _has_node_marker = False
    _has_path_marker = False
    for entry in lookup_table:
        s = _overall_status(entry.get('d1_verdict', ''), entry.get('d2_verdict', ''))
        _present_statuses.add(s)
        if entry.get('bait_mode', 'node') in ('path', 'hub_path', 'junction'):
            _has_path_marker = True
        else:
            _has_node_marker = True

    legend_handles = []
    if _has_node_marker:
        legend_handles.append(
            Line2D([0], [0], marker='s', color='w', markerfacecolor='#9E9E9E',
                   markeredgecolor='#424242', markersize=8, label='Node bait'))
    if _has_path_marker:
        legend_handles.append(
            Line2D([0], [0], marker='^', color='w', markerfacecolor='#9E9E9E',
                   markeredgecolor='#424242', markersize=8, label='Path bait'))
    if 'PASS' in _present_statuses:
        legend_handles.append(
            Line2D([0], [0], marker='o', color='w', markerfacecolor=PASS_COLOR,
                   markeredgecolor='none', markersize=8, label='PASS'))
    if 'WARN' in _present_statuses:
        legend_handles.append(
            Line2D([0], [0], marker='o', color='w', markerfacecolor=WARN_COLOR,
                   markeredgecolor='none', markersize=8, label='WARN'))
    if 'FAIL' in _present_statuses:
        legend_handles.append(
            Line2D([0], [0], marker='o', color='w', markerfacecolor=FAIL_COLOR,
                   markeredgecolor='none', markersize=8, label='FAIL'))

    if legend_handles:
        ax.legend(handles=legend_handles, fontsize=8, loc='center left',
                  bbox_to_anchor=(1.02, 0.5), framealpha=0.9, edgecolor='#e0e0e0',
                  borderaxespad=0)

    os.makedirs(os.path.dirname(output_path) or '.', exist_ok=True)
    plt.tight_layout(rect=[0, 0, 0.82, 1])

    svg_path = output_path
    if not svg_path.endswith('.svg'):
        svg_path = os.path.splitext(output_path)[0] + '.svg'
    try:
        plt.savefig(svg_path, format='svg', bbox_inches='tight', facecolor='white')
    except Exception:
        pass

    plt.close(fig)

    if lookup_table:
        tsv_path = os.path.join(os.path.dirname(output_path), 'quadrant_lookup.tsv')
        with open(tsv_path, 'w') as f:
            f.write('number\tunit_id\tnode_id\tbait_mode\tsupport_ratio\tcontinuity_score\td1_verdict\td2_verdict\n')
            for row in lookup_table:
                f.write('\t'.join(str(row.get(c, '')) for c in
                    ['number', 'unit_id', 'node_id', 'bait_mode',
                     'support_ratio', 'continuity_score', 'd1_verdict', 'd2_verdict']) + '\n')

    return lookup_table


# Backward-compatible aliases (L4->L5 rename)
run_unified_l4_diagnostics = run_unified_l5_diagnostics
write_unified_l4_tsv = write_unified_l5_tsv
