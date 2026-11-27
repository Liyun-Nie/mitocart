#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Link Validator Module for MitoCart v4.0

This module implements the path/link layer validation used by
``assess graph``. It is the direct successor of the legacy ``assess_path``
module, but with all Hub-First logic removed — link-level Full-Bait
validation (A_tail + B_head) is the single, universal strategy.

Link assessment architecture (Hotfix 8):
    Full-Bait is treated as a virtual contig, reusing the same FL/Partial
    classification framework as the segment layer (assess_segment.py).
    FL criterion uses bait_cov_frac (fraction of bait covered by read)
    rather than read_cov_frac, since bait (<=10kb) is typically shorter
    than HiFi reads (~15kb).

    FL:     pident >= 98% AND bait_cov_frac >= 0.98
    Partial: pident >= 98% AND bait_cov_frac < 0.98
    FL-95:  95% <= pident < 98% (diagnostic)
    FL-90:  90% <= pident < 95% (diagnostic)

    support_count = number of FL reads per bait.

Retained public API:
    - get_blast_parameters()
    - generate_link_paths()
    - _get_oriented_sequence()
    - construct_link_full_bait()
    - validate_link_paths_with_blast()
    - detect_sibling_homology()
    - detect_repeat_ambiguous_links()

Version: 2.0 (Hotfix 8)
Created: 2026-04-22 (extracted from assess_path.py)
Updated: 2026-04-29
"""

import os
import logging
import subprocess
from collections import defaultdict
from itertools import combinations

from ..common import reverse_complement
from ..path_utils import merge_continuous_alignments
from .assess_segment import (
    _filter_by_pident,
    classify_reads_for_bait,
    compute_depth_array,
    summarize_depth,
    parse_contig_blast,
)


# ==============================================================================
# BLAST parameter management
# ==============================================================================

def get_blast_parameters(custom_evalue=None):
    """
    Return BLAST parameters used for link-level validation.

    Python-side filtering is applied downstream, so BLAST is run with
    permissive parameters (1e-6 by default, word size 11).

    Args:
        custom_evalue: Optional E-value override.

    Returns:
        dict with keys 'evalue' and 'word_size'.
    """
    params = {'evalue': '1e-6', 'word_size': '11'}
    if custom_evalue is not None:
        params['evalue'] = str(custom_evalue)
    return params


# ==============================================================================
# Link path generation and bait construction
# ==============================================================================

def generate_link_paths(gfa_links):
    """
    Build one validation entry per GFA link.

    Every link in the GFA is emitted as an independent validation target,
    covering the whole graph topology regardless of hub structure.
    Self-loops (from_node == to_node with same orientation) are flagged so
    that construct_link_full_bait can use a larger boundary size.

    Args:
        gfa_links: Link tuples from parse_gfa, shape
            [(from_node, from_orient, to_node, to_orient, overlap), ...].

    Returns:
        List of dicts with from/to node info and a unique path_id.
        Each dict also carries is_self_loop (bool).
    """
    paths = []
    for link in gfa_links:
        from_node, from_orient, to_node, to_orient, _overlap = link
        is_self_loop = (from_node == to_node and from_orient == to_orient)
        paths.append({
            'path_type': 'link',
            'from_node': from_node,
            'from_orient': from_orient,
            'to_node': to_node,
            'to_orient': to_orient,
            'is_self_loop': is_self_loop,
            'path_id': f"link_{from_node}_{from_orient}_{to_node}_{to_orient}"
        })
    return paths


def _get_oriented_sequence(node_id, orient, gfa_sequences):
    """Return the sequence for *node_id* in the requested orientation."""
    seq = gfa_sequences.get(node_id, '')
    if orient == '-':
        return reverse_complement(seq)
    return seq


SELF_LOOP_BOUNDARY_SIZE = 5000   # larger boundary for circular junctions


def construct_link_full_bait(link_info, gfa_sequences, boundary_size=3000):
    """
    Build a Full Bait for a single GFA link: A_tail + B_head.

    For self-loop links (from_node == to_node, same orientation) the default
    boundary_size is overridden by SELF_LOOP_BOUNDARY_SIZE (5000 bp) to give
    reads a larger landing zone at the circularization junction.

    Args:
        link_info:     A single entry from generate_link_paths.
        gfa_sequences: {node_id: sequence} from parse_gfa.
        boundary_size: Anchor size in bp for non-self-loop links (default 3000).

    Returns:
        Tuple (full_bait_str, a_tail_len, b_head_len).
    """
    if link_info.get('is_self_loop'):
        boundary_size = SELF_LOOP_BOUNDARY_SIZE

    from_seq = _get_oriented_sequence(
        link_info['from_node'], link_info['from_orient'], gfa_sequences)
    to_seq = _get_oriented_sequence(
        link_info['to_node'], link_info['to_orient'], gfa_sequences)

    a_tail = from_seq[-boundary_size:] if len(from_seq) > boundary_size else from_seq
    b_head = to_seq[:boundary_size] if len(to_seq) > boundary_size else to_seq

    return a_tail + b_head, len(a_tail), len(b_head)


# ==============================================================================
# BLAST-based link validation
# ==============================================================================

def validate_link_paths_with_blast(link_paths, gfa_sequences, reads_file,
                                   work_dir, boundary_size=3000,
                                   custom_evalue=None, keep_temp_files=False,
                                   min_identity=98.0,
                                   reads_db=None, num_threads=4,
                                   fl_threshold=0.98):
    """
    Validate every GFA link with a Full-Bait FL/Partial classification strategy.

    Each Full-Bait (A_tail + B_head, <=10kb) is treated as a virtual contig
    and assessed using the same FL/Partial/FL-95/FL-90 framework as the segment
    layer.  FL criterion uses bait_cov_frac (fraction of bait covered by read)
    so that reads which fully span the junction are always classified as FL,
    regardless of read length.

    Args:
        link_paths:      Output of generate_link_paths.
        gfa_sequences:   Node sequences from GFA.
        reads_file:      Path to long reads FASTA (fall-back; unused when
                          reads_db is provided).
        work_dir:        Scratch directory for BLAST / temporary files.
        boundary_size:   Anchor size for bait construction (default 3000).
        custom_evalue:   Optional BLAST E-value override (default: 1e-10).
        keep_temp_files: Retain intermediates for debugging.
        min_identity:    FL pident threshold (default 98.0%).
        reads_db:        Pre-built BLAST database of reads.
        num_threads:     BLAST threads.
        fl_threshold:    bait_cov_frac threshold for FL classification (0.98).

    Returns:
        List of per-link result dicts including FL/Partial counts and depth arrays.
    """
    os.makedirs(work_dir, exist_ok=True)

    blast_params = get_blast_parameters(custom_evalue)
    if custom_evalue is None:
        blast_params['evalue'] = '1e-10'

    logging.info(f"  Validating {len(link_paths)} links with Full-Bait FL/Partial strategy...")
    logging.info(f"    BLAST params: E-value={blast_params['evalue']}, "
                 f"word_size={blast_params['word_size']}")
    logging.info(f"    FL threshold: pident>={min_identity}%, bait_cov_frac>={fl_threshold:.0%}")
    logging.info(f"    Diagnostic layers: FL-95 (95-98%), FL-90 (90-95%)")

    # Reads database: reuse shared one if provided, else build locally.
    owns_reads_db = False
    if reads_db is None:
        reads_db = os.path.join(work_dir, "reads_db")
        logging.info("    Creating BLAST database from reads...")
        try:
            subprocess.run(
                ['makeblastdb', '-in', reads_file, '-dbtype', 'nucl',
                 '-out', reads_db],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        except subprocess.CalledProcessError as e:
            logging.error(f"    makeblastdb failed: {e}")
            return []
        owns_reads_db = True

    # Batch all baits into one FASTA and build a bait DB.
    batch_fasta = os.path.join(work_dir, "link_baits.fa")
    bait_meta = {}
    bait_seqs = {}
    with open(batch_fasta, 'w') as fh:
        for lp in link_paths:
            bait_seq, a_len, b_len = construct_link_full_bait(
                lp, gfa_sequences, boundary_size)
            if not bait_seq:
                continue
            fh.write(f">{lp['path_id']}\n{bait_seq}\n")
            bait_meta[lp['path_id']] = (a_len, b_len)
            bait_seqs[lp['path_id']] = bait_seq

    bait_db = os.path.join(work_dir, "bait_db")
    try:
        subprocess.run(
            ['makeblastdb', '-in', batch_fasta, '-dbtype', 'nucl',
             '-out', bait_db],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    except subprocess.CalledProcessError as e:
        logging.error(f"    makeblastdb (baits) failed: {e}")
        return []

    # Run BLAST: reads as query, baits as subject (efficient for many baits).
    # Include qlen for read_length computation, sstart/send for bait-coord depth.
    blast_output = os.path.join(work_dir, "link_baits.blast.tsv")
    blast_cmd = [
        'blastn', '-task', 'blastn',
        '-query', reads_file,
        '-db', bait_db,
        '-outfmt', '6 qseqid sseqid pident length qlen slen qstart qend sstart send',
        '-evalue', blast_params['evalue'],
        '-num_threads', str(num_threads),
        '-out', blast_output
    ]

    logging.info("    Running BLAST (reads vs bait db)...")
    try:
        subprocess.run(blast_cmd, stderr=subprocess.DEVNULL, check=True)
    except subprocess.CalledProcessError as e:
        logging.error(f"    BLAST failed: {e}")
        return []

    # Parse hits grouped by bait — retain all HSPs >= 90% floor.
    # Structure: bait_id -> {read_id: [(bait_qstart, bait_qend, read_sstart, read_send, pident), ...]}
    bait_per_read_all = defaultdict(lambda: defaultdict(list))
    read_lengths_map = {}
    if os.path.exists(blast_output) and os.path.getsize(blast_output) > 0:
        with open(blast_output, 'r') as fh:
            for line in fh:
                fields = line.strip().split('\t')
                if len(fields) < 10:
                    continue
                read_id  = fields[0]
                bait_id  = fields[1]
                try:
                    pident   = float(fields[2])
                    qlen     = int(fields[4])   # read length
                    qstart   = int(fields[6])
                    qend     = int(fields[7])
                    sstart   = int(fields[8])   # bait coordinate start
                    send     = int(fields[9])   # bait coordinate end
                except ValueError:
                    continue
                if pident < 90.0:
                    continue
                read_lengths_map[read_id] = qlen
                # Store as (bait_qstart, bait_qend, read_sstart, read_send, pident)
                # Note: for bait_cov_frac we need bait coords as 'query' in classify_reads_for_bait
                bait_per_read_all[bait_id][read_id].append(
                    (sstart, send, qstart, qend, pident)
                )

    validation_results = []
    for lp in link_paths:
        pid = lp['path_id']
        a_len, b_len = bait_meta.get(pid, (0, 0))
        bait_len = a_len + b_len

        per_read_all = bait_per_read_all.get(pid, {})
        n_raw_reads = len(per_read_all)

        if n_raw_reads == 0:
            logging.info(
                f"    Link {lp['from_node']}{lp['from_orient']} -> "
                f"{lp['to_node']}{lp['to_orient']}: 0 BLAST hits"
                + (' [self-loop]' if lp.get('is_self_loop') else '')
            )
        
        # FL classification: bait_cov_frac >= fl_threshold, pident >= min_identity
        fl_reads_dict  = _filter_by_pident_5tuples(per_read_all, min_identity)
        fl95_reads_dict = _filter_by_pident_5tuples_range(per_read_all, 95.0, min_identity)
        fl90_reads_dict = _filter_by_pident_5tuples_range(per_read_all, 90.0, 95.0)

        fl_reads, partial_reads = classify_reads_for_bait(
            fl_reads_dict, read_lengths_map, bait_len, fl_threshold=fl_threshold)

        depth_fl      = compute_depth_array(fl_reads,      bait_len)
        depth_partial = compute_depth_array(partial_reads, bait_len)

        fl95_fl, fl95_par = classify_reads_for_bait(
            fl95_reads_dict, read_lengths_map, bait_len)
        fl90_fl, fl90_par = classify_reads_for_bait(
            fl90_reads_dict, read_lengths_map, bait_len)
        depth_fl95 = compute_depth_array(fl95_fl + fl95_par, bait_len)
        depth_fl90 = compute_depth_array(fl90_fl + fl90_par, bait_len)

        support_count = len(fl_reads)
        n_partial     = len(partial_reads)

        depth_combined = [a + b for a, b in zip(depth_fl, depth_partial)]
        stats = summarize_depth(depth_combined)

        is_self_loop = lp.get('is_self_loop', False)

        if n_raw_reads > 0:
            avg_bait_cov = (
                sum(r['contig_cov_frac'] for r in fl_reads + partial_reads) /
                (len(fl_reads) + len(partial_reads))
                if (fl_reads or partial_reads) else 0.0
            )
            logging.info(
                f"    Link {lp['from_node']}{lp['from_orient']} -> "
                f"{lp['to_node']}{lp['to_orient']}: "
                f"{n_raw_reads} reads | FL={support_count} Partial={n_partial} "
                f"avg_bait_cov={avg_bait_cov:.2f} depth={stats['mean_depth']:.1f}x"
                + (' [self-loop]' if is_self_loop else '')
            )

        logging.info(
            f"      -> support={support_count} FL reads"
            + (' (SUPPORTED)' if support_count > 0 else ' (UNSUPPORTED)')
        )
        if is_self_loop and support_count == 0:
            logging.info(
                f"      Diagnosis: self-loop with support=0. "
                f"Possible causes: (1) junction-spanning reads filtered in "
                f"prefilter step, (2) bait={bait_len}bp too short for read "
                f"length distribution, (3) breakpoint in low-coverage region."
            )

        validation_results.append({
            'path_id':       pid,
            'from_node':     lp['from_node'],
            'from_orient':   lp['from_orient'],
            'to_node':       lp['to_node'],
            'to_orient':     lp['to_orient'],
            'bait_length':   bait_len,
            'a_tail_length': a_len,
            'b_head_length': b_len,
            'junction_pos':  a_len,
            'support_count': support_count,
            'n_partial':     n_partial,
            'support_reads': set(r['read_id'] for r in fl_reads),
            'is_supported':  support_count > 0,
            'is_self_loop':  is_self_loop,
            'mean_depth':    stats['mean_depth'],
            'coverage_pct':  stats['coverage_pct'],
            'depth_fl':      depth_fl,
            'depth_partial': depth_partial,
            'depth_fl95':    depth_fl95,
            'depth_fl90':    depth_fl90,
        })

    # Clean up shared files.
    if not keep_temp_files:
        for path in [batch_fasta, blast_output]:
            if os.path.exists(path):
                os.remove(path)
        for ext in ['.nhr', '.nin', '.nsq', '.ndb', '.not', '.ntf', '.nto']:
            db_file = f"{bait_db}{ext}"
            if os.path.exists(db_file):
                os.remove(db_file)
            if owns_reads_db:
                db_file2 = f"{reads_db}{ext}"
                if os.path.exists(db_file2):
                    os.remove(db_file2)

    total_links  = len(validation_results)
    supported    = sum(1 for r in validation_results if r['is_supported'])
    self_loops   = sum(1 for r in validation_results if r.get('is_self_loop'))
    sl_supported = sum(1 for r in validation_results
                       if r.get('is_self_loop') and r['is_supported'])
    logging.info(
        f"    Validated {total_links} links; supported: {supported}/{total_links} "
        f"(FL criterion: pident>={min_identity}%, bait_cov>={fl_threshold:.0%})"
    )
    if self_loops > 0:
        logging.info(
            f"      Self-loops: {sl_supported}/{self_loops} supported "
            f"(boundary=5000bp)"
        )

    return validation_results


# ==============================================================================
# Internal helpers for FL-layered parsing of bait BLAST output
# ==============================================================================

def _filter_by_pident_5tuples(
    per_read_5: dict, min_pident: float
) -> dict:
    """Filter bait hit 5-tuples to pident >= min_pident, strip pident column."""
    result = defaultdict(list)
    for read_id, hsps in per_read_5.items():
        for bstart, bend, rstart, rend, pident in hsps:
            if pident >= min_pident:
                result[read_id].append((bstart, bend, rstart, rend))
    return result


def _filter_by_pident_5tuples_range(
    per_read_5: dict, lo: float, hi: float
) -> dict:
    """Filter bait hit 5-tuples to lo <= pident < hi, strip pident column."""
    result = defaultdict(list)
    for read_id, hsps in per_read_5.items():
        for bstart, bend, rstart, rend, pident in hsps:
            if lo <= pident < hi:
                result[read_id].append((bstart, bend, rstart, rend))
    return result


# ==============================================================================
# Sibling homology and repeat-ambiguity detection (Sprint 30 carry-over)
# ==============================================================================

def detect_sibling_homology(validation_results, gfa_sequences, work_dir,
                            boundary_size=3000,
                            min_homology_identity=99.0,
                            min_homology_length=500):
    """
    Detect B_head homology between sibling links.

    Sibling links share the same (from_node, from_orient) but differ in
    (to_node, to_orient). When two siblings' B_head regions are highly
    homologous, reads supporting one may be mis-counted as supporting the
    other, producing false-positive link support.

    Args:
        validation_results:      Output of validate_link_paths_with_blast.
        gfa_sequences:           Node sequences from GFA.
        work_dir:                Scratch directory.
        boundary_size:           Anchor size for B_head extraction.
        min_homology_identity:   Identity threshold to call homology (99%).
        min_homology_length:     Minimum aligned length (500bp).

    Returns:
        Mapping (path_id_1, path_id_2) -> dict with 'identity',
        'alignment_length', 'homologous'.
    """
    sibling_groups = defaultdict(list)
    for r in validation_results:
        key = (r['from_node'], r['from_orient'])
        sibling_groups[key].append(r)

    homology_map = {}
    sib_dir = os.path.join(work_dir, 'sibling_homology')
    os.makedirs(sib_dir, exist_ok=True)

    for group_key, siblings in sibling_groups.items():
        if len(siblings) < 2:
            continue

        b_head_seqs = {}
        for sib in siblings:
            to_seq = _get_oriented_sequence(
                sib['to_node'], sib['to_orient'], gfa_sequences)
            b_head = to_seq[:boundary_size] if len(to_seq) > boundary_size else to_seq
            if b_head:
                b_head_seqs[sib['path_id']] = b_head

        if len(b_head_seqs) < 2:
            continue

        for pid_a, pid_b in combinations(sorted(b_head_seqs.keys()), 2):
            query_fa = os.path.join(sib_dir, f"{pid_a}_vs_{pid_b}_q.fa")
            subject_fa = os.path.join(sib_dir, f"{pid_a}_vs_{pid_b}_s.fa")
            blast_out = os.path.join(sib_dir, f"{pid_a}_vs_{pid_b}.blast")

            with open(query_fa, 'w') as fh:
                fh.write(f">{pid_a}\n{b_head_seqs[pid_a]}\n")
            with open(subject_fa, 'w') as fh:
                fh.write(f">{pid_b}\n{b_head_seqs[pid_b]}\n")

            try:
                subprocess.run(
                    ['makeblastdb', '-in', subject_fa, '-dbtype', 'nucl',
                     '-out', subject_fa + '_db'],
                    stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                    check=True)
                subprocess.run(
                    ['blastn', '-task', 'blastn',
                     '-query', query_fa, '-db', subject_fa + '_db',
                     '-outfmt', '6 qseqid sseqid pident length',
                     '-evalue', '1e-10', '-out', blast_out],
                    stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                    check=True)
            except subprocess.CalledProcessError:
                homology_map[(pid_a, pid_b)] = {
                    'identity': 0, 'alignment_length': 0, 'homologous': False}
                continue

            best_identity = 0.0
            best_length = 0
            if os.path.exists(blast_out) and os.path.getsize(blast_out) > 0:
                with open(blast_out) as fh:
                    for line in fh:
                        parts = line.strip().split('\t')
                        if len(parts) < 4:
                            continue
                        try:
                            pident = float(parts[2])
                            aln_len = int(parts[3])
                        except ValueError:
                            continue
                        if aln_len > best_length:
                            best_identity = pident
                            best_length = aln_len

            is_homologous = (best_identity >= min_homology_identity and
                             best_length >= min_homology_length)
            homology_map[(pid_a, pid_b)] = {
                'identity': best_identity,
                'alignment_length': best_length,
                'homologous': is_homologous,
            }

            if is_homologous:
                logging.info(
                    f"    Sibling homology detected: {pid_a} <-> {pid_b} "
                    f"(identity={best_identity:.1f}%, length={best_length}bp)")

    return homology_map


def detect_repeat_ambiguous_links(validation_results, homology_map,
                                  min_containment_ratio=0.8):
    """
    Flag links whose read support may be inflated by repeat-induced ambiguity.

    For every sibling pair with B_head homology, the read sets are compared.
    When the smaller set is largely contained within the larger one
    (containment ratio >= threshold), the weaker link is marked as
    `repeat_ambiguous=True` and assigned a `unique_support` count reflecting
    only its exclusive reads.

    Mutates *validation_results* in place.
    """
    results_by_pid = {r['path_id']: r for r in validation_results}

    for r in validation_results:
        r.setdefault('unique_support', r['support_count'])
        r.setdefault('repeat_ambiguous', False)
        r.setdefault('sibling_overlap', '')

    for (pid_a, pid_b), info in homology_map.items():
        if not info.get('homologous'):
            continue

        ra = results_by_pid.get(pid_a)
        rb = results_by_pid.get(pid_b)
        if ra is None or rb is None:
            continue

        reads_a = ra.get('support_reads', set())
        reads_b = rb.get('support_reads', set())
        if not reads_a and not reads_b:
            continue

        overlap = reads_a & reads_b
        if not overlap:
            continue

        cont_a = len(overlap) / len(reads_a) if reads_a else 0
        cont_b = len(overlap) / len(reads_b) if reads_b else 0

        if cont_a >= min_containment_ratio or cont_b >= min_containment_ratio:
            if ra['support_count'] <= rb['support_count']:
                weaker, stronger = ra, rb
            else:
                weaker, stronger = rb, ra

            unique = (weaker.get('support_reads', set())
                      - stronger.get('support_reads', set()))
            weaker['unique_support'] = len(unique)
            weaker['repeat_ambiguous'] = True
            weaker['sibling_overlap'] = (
                f"{stronger['from_node']}{stronger['from_orient']}"
                f"{stronger['to_node']}{stronger['to_orient']}"
                f":{max(cont_a, cont_b):.2f}")

            logging.info(
                f"    Repeat-ambiguous: {weaker['from_node']}{weaker['from_orient']}->"
                f"{weaker['to_node']}{weaker['to_orient']} "
                f"(support={weaker['support_count']} -> unique={weaker['unique_support']}, "
                f"overlap with {stronger['to_node']}{stronger['to_orient']})")


__all__ = [
    'get_blast_parameters',
    'generate_link_paths',
    '_get_oriented_sequence',
    'construct_link_full_bait',
    'validate_link_paths_with_blast',
    'detect_sibling_homology',
    'detect_repeat_ambiguous_links',
]
