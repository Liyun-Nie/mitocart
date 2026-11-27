#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Path Validator Module - Phase 7 (Unified Validation & Frequency Calculation)
Sprint 5 Architecture (5+1 Modular Design)

This module provides unified path validation and frequency calculation for both
atomic paths and block paths using the "gold standard" direct validation approach.

Phases:
    Phase 7 Step 1: Full Bait Construction (Atomic + Block)
    Phase 7 Step 2: Unified Path Validation (BLAST mapping)
    Phase 7 Step 3: Block-Priority Frequency Calculation

Design Philosophy:
    - Gold standard validation: Direct read mapping to full-length baits
    - Block priority: Block paths take precedence over atomic paths
    - Frequency conservation: Ensure total frequency ≈ 100% per RU

Version: 1.0 (Sprint 5 - 5+1 Architecture)
Created: 2025-12-25
"""

import gzip
import logging
import os
import subprocess
import tempfile
from typing import Dict, List, Tuple, Set

# ==============================================================================
# Validation thresholds
# ==============================================================================

# ✨ Sprint 40 O-3: per-run de-duplication set for the very noisy
# ``[physical-block-seq] ...`` DEBUG log emitted by
# ``construct_syntenic_full_bait``. Under DEBUG level, HP436 was printing
# the same ``RU0 -> RU2 [orient=Forward] => edge_2+[3199:3427]`` line 9
# times (once per candidate path with identical canonical block). The set
# is keyed by ``(canonical_sig_str, physical_span_key)``
# and reset at the start of each ``validate_paths_unified`` call.
_PHYSICAL_BLOCK_SEQ_LOG_SEEN: Set[Tuple] = set()


def _reset_physical_block_seq_dedupe() -> None:
    _PHYSICAL_BLOCK_SEQ_LOG_SEEN.clear()


DEFAULT_MIN_PIDENT = 98.0  # default minimum percent-identity for a read-to-bait hit
MIN_COVERAGE_RATIO = 0.9   # minimum alignment-length / subject-length ratio
MIN_READ_LENGTH = 10000    # minimum read length (10kb) for path validation filtering

# Sprint 38.6 P-3: bait-length threshold for window rescue. Short baits
# (< 10kb) cannot reliably benefit from window rescue because sequencing
# reads already cover them end-to-end; forcing a 5kb window over a 6kb bait
# adds noise instead of rescuing real recombination evidence.
RESCUE_MIN_BAIT_LENGTH = 10000

# ==============================================================================
# Reads format conversion utility
# ==============================================================================

def _prepare_reads_for_blast(reads_path: str, work_dir: str, prefix: str) -> str:
    """
    Ensure reads are in plain FASTA format required by blastn -query.

    blastn does not accept FASTQ or gzip-compressed input. This function
    detects the file format by suffix and converts as needed, writing the
    result to work_dir. If the input is already plain FASTA it is returned
    unchanged (no copy is made).

    Supported formats:
        .fa / .fasta              -> returned as-is
        .fa.gz / .fasta.gz        -> gunzip to plain FASTA
        .fq / .fastq              -> FASTQ -> FASTA (4-line iteration)
        .fq.gz / .fastq.gz        -> gunzip + FASTQ -> FASTA

    Args:
        reads_path: Path to the input reads file.
        work_dir:   Directory for temporary converted file.
        prefix:     Sample prefix used to name the converted file.

    Returns:
        Path to a plain FASTA file suitable for blastn -query.
    """
    name = reads_path.lower()

    # Already plain FASTA - return as-is
    if name.endswith('.fa') or name.endswith('.fasta'):
        return reads_path

    out_fasta = os.path.join(work_dir, f"{prefix}_reads_for_blast.fa")

    # gzip-compressed FASTA
    if name.endswith('.fa.gz') or name.endswith('.fasta.gz'):
        logging.info(f"  Decompressing gzip FASTA reads -> {out_fasta}")
        with gzip.open(reads_path, 'rt', encoding='utf-8', errors='replace') as src, \
             open(out_fasta, 'w') as dst:
            for line in src:
                dst.write(line)
        return out_fasta

    # FASTQ (plain or gzip-compressed)
    is_gz = name.endswith('.gz')
    is_fastq = (name.endswith('.fq') or name.endswith('.fastq') or
                name.endswith('.fq.gz') or name.endswith('.fastq.gz'))

    if is_fastq:
        fmt = 'gzip FASTQ' if is_gz else 'plain FASTQ'
        logging.info(f"  Converting {fmt} reads to FASTA -> {out_fasta}")
        open_fn = gzip.open if is_gz else open
        kwargs = {'mode': 'rt', 'encoding': 'utf-8', 'errors': 'replace'} if is_gz \
                 else {'mode': 'r'}
        with open_fn(reads_path, **kwargs) as src, open(out_fasta, 'w') as dst:
            while True:
                header = src.readline()
                if not header:
                    break
                seq = src.readline()
                src.readline()   # '+'
                src.readline()   # quality
                if header.startswith('@'):
                    dst.write('>' + header[1:])
                    dst.write(seq)
        return out_fasta

    # Unknown extension - pass through and let blastn report the error
    logging.warning(f"  Unrecognised reads format: {reads_path}; passing to blastn directly")
    return reads_path


# ==============================================================================
# Sprint 6 Fix v14.9: DNA Sequence Utilities
# ==============================================================================

# Translation table for reverse complement
translation_table = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

def reverse_complement(seq: str) -> str:
    """
    Return the reverse complement of a DNA sequence.
    
    Args:
        seq: DNA sequence string
    
    Returns:
        Reverse complement of the input sequence
    """
    return seq.translate(translation_table)[::-1]

def get_sequence_with_orient(node: str, orient: str, gfa_sequences: Dict[str, str]) -> str:
    """
    Get node sequence respecting orientation.
    
    Args:
        node: Node name (e.g., 'edge_12')
        orient: '+' or '-'
        gfa_sequences: GFA sequence dict (may contain dict or str values)
    
    Returns:
        Oriented sequence (reverse complement if orient == '-')
    """
    # Handle dict structure in gfa_sequences (Sprint 6 Fix v14.4 compatibility)
    node_data = gfa_sequences.get(node, '')
    if isinstance(node_data, dict):
        seq = node_data.get('sequence', '')
    else:
        seq = node_data
        
    if orient == '-':
        return reverse_complement(seq)
    return seq


def _get_raw_node_sequence(node: str, gfa_sequences: Dict[str, str]) -> str:
    """Return the raw (+strand) sequence for a node, compatible with dict/str GFA entries."""
    node_data = gfa_sequences.get(node, '')
    if isinstance(node_data, dict):
        return node_data.get('sequence', '')
    return node_data


def extract_block_seq_from_physical_locations(
    path: Dict,
    gfa_sequences: Dict[str, str],
) -> Tuple[str, List[int], List[str]]:
    """
    Sprint 38.6 P-1: build a block sequence directly from real node coordinates.

    Rationale:
        The legacy path (concatenating per-unit consensus) loses information
        about physical overlaps between adjacent RUs on the same node. When
        two RUs overlap (e.g. HP436 RU0 and RU2 both cover edge_2[3199:3427]),
        the concatenated bait injects extra copies and flanking gaps that no
        real read can align against. Extracting the underlying contiguous
        node sequence [min(start), max(end)) yields a bait that matches the
        actual genomic segment supporting the syntenic path.

    Rules (walking physical_locations in order):
        - Grouping: keep adjacent units together while they share the same
          ``node`` and ``orient`` AND their coordinates are either overlapping
          (``next.start < cur.end``) or immediately adjacent
          (``0 <= next.start - cur.end <= MAX_UNIT_GAP``). The emitted segment
          spans ``[group_start, group_end)`` on the node (always on +strand
          coordinates, honoring the group's orient for RC).
        - Split conditions: different node, different orient, reverse-ordered
          coordinates (``next.start < group_start``), or gap larger than
          ``MAX_UNIT_GAP`` (30bp, matching Phase 2 max_gap).
        - For each emitted segment, the +strand slice is
          ``raw_seq[group_start:group_end]``; if orient == '-', reverse
          complement is taken.

    Returns:
        (block_seq, per_segment_lengths, diagnostic_notes). ``block_seq`` is
        empty when physical_locations are missing/incomplete, letting the
        caller fall back to consensus stitching.
    """
    MAX_UNIT_GAP = 30

    block_structure = path.get('block_structure') or {}
    locations = block_structure.get('physical_locations') or []
    if not locations:
        return "", [], []

    required_keys = ('node', 'start', 'end')
    for loc in locations:
        if any(k not in loc for k in required_keys):
            return "", [], []
        if 'orient' not in loc:
            # Orient is mandatory for strand-aware extraction; without it we
            # cannot safely reverse-complement the fused segment.
            return "", [], []

    segments: List[Dict] = []
    cur: Dict = {
        'node': locations[0]['node'],
        'orient': locations[0]['orient'],
        'start': locations[0]['start'],
        'end': locations[0]['end'],
        'unit_ids': [locations[0].get('unit_id', '')],
    }
    for nxt in locations[1:]:
        same_node = (nxt['node'] == cur['node'] and nxt['orient'] == cur['orient'])
        if same_node and nxt['start'] >= cur['start']:
            gap = nxt['start'] - cur['end']
            if gap <= MAX_UNIT_GAP:
                cur['end'] = max(cur['end'], nxt['end'])
                cur['unit_ids'].append(nxt.get('unit_id', ''))
                continue
        segments.append(cur)
        cur = {
            'node': nxt['node'],
            'orient': nxt['orient'],
            'start': nxt['start'],
            'end': nxt['end'],
            'unit_ids': [nxt.get('unit_id', '')],
        }
    segments.append(cur)

    block_parts: List[str] = []
    seg_lengths: List[int] = []
    notes: List[str] = []
    for seg in segments:
        raw = _get_raw_node_sequence(seg['node'], gfa_sequences)
        if not raw:
            return "", [], []
        s, e = seg['start'], seg['end']
        if s < 0 or e > len(raw) or s >= e:
            return "", [], []
        piece = raw[s:e]
        if seg['orient'] == '-':
            piece = reverse_complement(piece)
        block_parts.append(piece)
        seg_lengths.append(len(piece))
        merged_tag = '+'.join(uid for uid in seg['unit_ids'] if uid)
        notes.append(f"{seg['node']}{seg['orient']}[{s}:{e}]={merged_tag}({len(piece)}bp)")

    return ''.join(block_parts), seg_lengths, notes

# ==============================================================================
# Phase 7 Step 1: Full Bait Construction
# ==============================================================================

def construct_syntenic_full_bait(
    path: Dict,
    gfa_sequences: Dict[str, str],
    repeat_clusters: List[Dict],
    boundary_size: int = 3000
) -> Tuple[str, Dict]:
    """
    Construct Syntenic Block Full Bait (Sprint 7 Fix v20 - Fix Block Bait missing intermediate sequence issue)
    
    Core improvements:
    - Explicitly extract N_IU and N_ID connection sequences, solve Block Bait missing intermediate sequence issue
    - Block internal RU uses forward consensus (or correctly extract based on strand)
    - Fixed coordinate usage error when extracting negative strand RU sequences (use strand_start/end)
    
    Bait structure:
        Full_Bait = U_anchor + N_IU + (RU_A + RU_B + ...) + N_ID + D_anchor
    
    Args:
        path: Syntenic Block path object
        gfa_sequences: GFA node sequences
        repeat_clusters: Repeat Unit information
        boundary_size: Boundary region size (default 3000bp)
    
    Returns:
        tuple: (full_bait, metadata)
    """
    # Sprint 7: unified terminology
    unit_sequence = path.get('unit_sequence', [])
    
    # 1. Parse Upstream Info (compatible with nested structure from Phase 6)
    if 'upstream' in path and isinstance(path['upstream'], dict):
        u_node = path['upstream']['node']
        u_orient = path['upstream'].get('orient', '+')
    else:
        u_node = path.get('upstream_node', '')
        u_orient = path.get('upstream_orient', '+')
    
    # 2. Parse Downstream Info
    if 'downstream' in path and isinstance(path['downstream'], dict):
        d_node = path['downstream']['node']
        d_orient = path['downstream'].get('orient', '+')
    else:
        d_node = path.get('downstream_node', '')
        d_orient = path.get('downstream_orient', '+')
    
    # 3. Extract Upstream Boundary (U_ext + N_IU, total = boundary_size)
    # Sprint 7 Fix v20.2: Fix N_IU extraction logic (N_IU located at Oriented Node head)
    
    # 3a. Extract N_IU (Internal Upstream Sequence, priority component)
    n_iu_seq = ""
    n_iu_len = path.get('U_source_N_IU_len', 0)
    u_source_node = path.get('U_source_node', '')
    u_source_orient = path.get('U_source_orient', '+')
    
    if n_iu_len > 0 and u_source_node:
        full_src = get_sequence_with_orient(u_source_node, u_source_orient, gfa_sequences)
        # N_IU located before RU, i.e., at Oriented Node head (Head)
        if len(full_src) >= n_iu_len:
            raw_n_iu = full_src[:n_iu_len]
            # If N_IU is too long, keep part near RU (i.e., tail of N_IU)
            if len(raw_n_iu) >= boundary_size:
                n_iu_seq = raw_n_iu[-boundary_size:]
            else:
                n_iu_seq = raw_n_iu
        else:
            logging.warning(f"    ⚠️  N_IU length mismatch: expected {n_iu_len}, available {len(full_src)}")
            n_iu_seq = full_src
    
    # 3b. Extract U_ext (Upstream Extension from different node)
    # Calculate length needed to supplement from U_node
    u_ext_needed = boundary_size - len(n_iu_seq)
    u_ext_seq = ""
    u_ext_len = 0
    
    if u_ext_needed > 0:
        u_full_seq = get_sequence_with_orient(u_node, u_orient, gfa_sequences)
        if len(u_full_seq) >= u_ext_needed:
            u_ext_seq = u_full_seq[-u_ext_needed:]  # Take 3' end
            u_ext_len = u_ext_needed
        else:
            u_ext_seq = u_full_seq
            u_ext_len = len(u_full_seq)
    
    # 3c. Assemble upstream boundary: U_ext + N_IU
    u_anchor = u_ext_seq + n_iu_seq
    u_anchor_len = len(u_anchor)
    
    # 4. Assemble Syntenic Block Sequence
    # Sprint 38.6 P-1: Prefer extracting the contiguous genomic sequence that
    # underlies the block's physical instance. When adjacent RUs overlap on
    # the same node (e.g. HP436 [RU0 -> RU2] where RU0@edge_2[3199:3342] and
    # RU2@edge_2[3249:3427] physically overlap), concatenating per-unit
    # consensus produces a synthetic bait that no real read can align
    # against. Using the real node slice [min(start), max(end)) yields a
    # bait matching the actual genomic segment.
    block_extraction_mode = 'consensus'
    block_extraction_notes: List[str] = []
    block_seq, unit_lengths, block_extraction_notes = extract_block_seq_from_physical_locations(
        path, gfa_sequences
    )
    if block_seq:
        block_extraction_mode = 'physical'
    else:
        unit_map = {ru.get('unit_id', ''): ru for ru in repeat_clusters}
        block_seq = ""
        unit_lengths = []

        for unit_id in unit_sequence:
            if unit_id not in unit_map:
                logging.warning(f"    ⚠️  Repeat Unit {unit_id} not found in repeat_clusters, skipping")
                continue

            unit = unit_map[unit_id]

            # Use consensus sequence (forward orientation as confirmed by user)
            unit_seq = unit.get('consensus_sequence', '')

            if not unit_seq:
                # Sprint 7 Fix v19.1: Fallback logic considers orientation
                regions = unit.get('units', unit.get('regions', []))
                if regions:
                    first_region = regions[0]
                    node = first_region.get('node', '')
                    strand = first_region.get('strand', '+')

                    # 🔑 Key fix: Select correct coordinates based on strand
                    if strand == '+':
                        start = first_region.get('start', 0)
                        end = first_region.get('end', 0)
                    else:
                        start = first_region.get('strand_start', 0)
                        end = first_region.get('strand_end', 0)

                    if node in gfa_sequences:
                        node_data = gfa_sequences[node]
                        if isinstance(node_data, dict):
                            node_seq = node_data.get('sequence', '')
                        else:
                            node_seq = node_data

                        if start < len(node_seq) and end <= len(node_seq):
                            unit_seq = node_seq[start:end]
                            if strand == '-':
                                unit_seq = reverse_complement(unit_seq)
                        else:
                            logging.warning(
                                f"    ⚠️  Coordinates out of bounds for {unit_id}: "
                                f"{node}[{start}:{end}] (len={len(node_seq)})"
                            )

            if unit_seq:
                block_seq += unit_seq
                unit_lengths.append(len(unit_seq))
            else:
                logging.warning(f"    ⚠️  Could not extract sequence for Repeat Unit {unit_id}")

    # Sprint 41 F-5: After strand-direction sort (F-1), block_seq from
    # physical_locations is always on the same strand as the U/D anchors.
    # The old R-5 instance_orient reverse-complement is no longer needed.

    block_length = len(block_seq)
    if block_extraction_mode == 'physical':
        sig_str = ' -> '.join(unit_sequence) if unit_sequence else 'N/A'
        span_key = ' | '.join(block_extraction_notes)
        dedupe_key = (sig_str, span_key)
        if dedupe_key not in _PHYSICAL_BLOCK_SEQ_LOG_SEEN:
            _PHYSICAL_BLOCK_SEQ_LOG_SEEN.add(dedupe_key)
            logging.debug(
                "    [physical-block-seq] %s => %s (block=%dbp)",
                sig_str,
                span_key,
                block_length,
            )
    
    # 5. Extract Downstream Boundary (N_ID + D_ext, total = boundary_size)
    # Sprint 7 Fix v20.2: Fix N_ID extraction logic (N_ID located at Oriented Node tail)
    
    # 5a. Extract N_ID (Internal Downstream Sequence, priority component)
    n_id_seq = ""
    n_id_len = path.get('D_source_N_ID_len', 0)
    d_source_node = path.get('D_source_node', '')
    d_source_orient = path.get('D_source_orient', '+')
    
    if n_id_len > 0 and d_source_node:
        full_src = get_sequence_with_orient(d_source_node, d_source_orient, gfa_sequences)
        # N_ID located after RU, i.e., at Oriented Node tail (Tail)
        if len(full_src) >= n_id_len:
            raw_n_id = full_src[-n_id_len:]
            # If N_ID is too long, keep part near RU (i.e., head of N_ID)
            if len(raw_n_id) >= boundary_size:
                n_id_seq = raw_n_id[:boundary_size]
            else:
                n_id_seq = raw_n_id
        else:
            logging.warning(f"    ⚠️  N_ID length mismatch: expected {n_id_len}, available {len(full_src)}")
            n_id_seq = full_src
    
    # 5b. Extract D_ext (Downstream Extension from different node)
    # Calculate length needed to supplement from D_node
    d_ext_needed = boundary_size - len(n_id_seq)
    d_ext_seq = ""
    d_ext_len = 0
    
    if d_ext_needed > 0:
        d_full_seq = get_sequence_with_orient(d_node, d_orient, gfa_sequences)
        if len(d_full_seq) >= d_ext_needed:
            d_ext_seq = d_full_seq[:d_ext_needed]  # Take 5' end
            d_ext_len = d_ext_needed
        else:
            d_ext_seq = d_full_seq
            d_ext_len = len(d_full_seq)
    
    # 5c. Assemble downstream boundary: N_ID + D_ext
    d_anchor = n_id_seq + d_ext_seq
    d_anchor_len = len(d_anchor)
    
    # 6. Assemble Full Bait
    # Sprint 7 Fix v20.1: u_anchor already contains (u_ext + n_iu), d_anchor already contains (n_id + d_ext)
    full_bait = u_anchor + block_seq + d_anchor
    
    # 7. Build Metadata
    # Sprint 7 Fix v20.1: Use composition format consistent with Atomic Path
    unit_str = ' -> '.join(unit_sequence) if unit_sequence else 'N/A'
    
    # Calculate actual length used for each part
    n_iu_in_anchor = len(n_iu_seq)
    u_ext_in_anchor = u_ext_len
    n_id_in_anchor = len(n_id_seq)
    d_ext_in_anchor = d_ext_len
    
    metadata = {
        'upstream_node': u_node,
        'upstream_orient': u_orient,
        'downstream_node': d_node,
        'downstream_orient': d_orient,
        'unit_sequence': unit_sequence,
        'upstream_boundary': u_anchor_len,
        'block_length': block_length,
        'unit_lengths': unit_lengths,
        'downstream_boundary': d_anchor_len,
        'total_length': len(full_bait),
        'block_extraction_mode': block_extraction_mode,
        'block_extraction_notes': block_extraction_notes,
        'composition': (
            f"U_ext[last {u_ext_in_anchor}bp] + "
            f"N_IU[all {n_iu_in_anchor}bp] + "
            f"[{unit_str}][{block_length}bp] + "
            f"N_ID[all {n_id_in_anchor}bp] + "
            f"D_ext[first {d_ext_in_anchor}bp]"
        )
    }

    return (full_bait, metadata)


def construct_atomic_full_bait(
    path: Dict,
    gfa_sequences: Dict[str, str],
    repeat_clusters: List[Dict],
    boundary_size: int = 3000
) -> Tuple[str, Dict]:
    """
    Construct Full Bait for Atomic Path (Sprint 6 Fix v14.9).
    
    Strategy:
    1. Priority 1: Use Phase 5 prebuilt sequences (upstream_seq, unit_seq, downstream_seq)
    2. Priority 2: Extract from GFA with proper orientation handling
    """
    # Priority 1: Use prebuilt sequences from Phase 5
    if all(k in path for k in ['upstream_seq', 'unit_seq', 'downstream_seq']):
        u_seq = path['upstream_seq']
        c_seq = path['unit_seq']
        d_seq = path['downstream_seq']
        
        # Extract boundary anchors
        if len(u_seq) >= boundary_size:
            u_anchor = u_seq[-boundary_size:]  # Take 3' end
            u_anchor_len = boundary_size
        else:
            u_anchor = u_seq
            u_anchor_len = len(u_seq)
        
        if len(d_seq) >= boundary_size:
            d_anchor = d_seq[:boundary_size]  # Take 5' end
            d_anchor_len = boundary_size
        else:
            d_anchor = d_seq
            d_anchor_len = len(d_seq)
        
        full_bait = u_anchor + c_seq + d_anchor
        
        # Calculate lengths for composition string
        u_anchor_len = len(u_anchor)
        c_len = len(c_seq)
        d_anchor_len = len(d_anchor)
        
        # Sprint 7 Fix v17.3: Detailed composition string with precise length breakdown
        if 'U_source_N_IU_len' in path:
            # Extract detailed length information from Phase 5 metadata
            u_ext_len = path.get('U_ext_len', 0)
            n_iu_len = path.get('U_source_N_IU_len', 0)
            n_id_len = path.get('D_source_N_ID_len', 0)
            d_ext_len = path.get('D_ext_len', 0)
            
            # Calculate actual anchor lengths (may be truncated by boundary_size)
            total_u = u_ext_len + n_iu_len
            total_d = n_id_len + d_ext_len
            
            # Calculate each component's length in the anchor
            if total_u <= boundary_size:
                u_ext_in_anchor = u_ext_len
                n_iu_in_anchor = n_iu_len
            else:
                # Truncated: prioritize N_IU (closer to RU)
                if n_iu_len >= boundary_size:
                    u_ext_in_anchor = 0
                    n_iu_in_anchor = boundary_size
                else:
                    n_iu_in_anchor = n_iu_len
                    u_ext_in_anchor = boundary_size - n_iu_len
            
            if total_d <= boundary_size:
                n_id_in_anchor = n_id_len
                d_ext_in_anchor = d_ext_len
            else:
                # Truncated: prioritize N_ID (closer to RU)
                if n_id_len >= boundary_size:
                    n_id_in_anchor = boundary_size
                    d_ext_in_anchor = 0
                else:
                    n_id_in_anchor = n_id_len
                    d_ext_in_anchor = boundary_size - n_id_len
            
            # Build detailed composition string (Gold Standard format)
            composition = (
                f"U_ext[last {u_ext_in_anchor}bp] + "
                f"N_IU[all {n_iu_in_anchor}bp] + "
                f"RU[{c_len}bp] + "
                f"N_ID[all {n_id_in_anchor}bp] + "
                f"D_ext[first {d_ext_in_anchor}bp]"
            )
        else:
            # Fallback: generic format
            composition = f"U[{u_anchor_len}bp] + RU[{c_len}bp] + D[{d_anchor_len}bp]"

        metadata = {
            'source': 'phase5_prebuilt',
            'upstream_boundary': u_anchor_len,
            'cluster_length': len(c_seq),
            'downstream_boundary': d_anchor_len,
            'total_length': len(full_bait),
            'composition': composition  # Added field
        }
        
        return full_bait, metadata
    
    # Priority 2: Extract from GFA with orientation
    # Parse upstream info (compatible with both flat and nested structures)
    if 'upstream' in path and isinstance(path['upstream'], dict):
        u_node = path['upstream']['node']
        u_orient = path['upstream'].get('orient', '+')
    else:
        u_node = path.get('upstream_node', '')
        u_orient = path.get('upstream_orient', '+')
    
    # Parse downstream info
    if 'downstream' in path and isinstance(path['downstream'], dict):
        d_node = path['downstream']['node']
        d_orient = path['downstream'].get('orient', '+')
    else:
        d_node = path.get('downstream_node', '')
        d_orient = path.get('downstream_orient', '+')
    
    # Sprint 7: unified terminology
    unit_id = path.get('unit_id', '')
    
    # Extract Upstream Anchor (with orientation)
    u_full_seq = get_sequence_with_orient(u_node, u_orient, gfa_sequences)
    if len(u_full_seq) >= boundary_size:
        u_anchor = u_full_seq[-boundary_size:]
        u_anchor_len = boundary_size
    else:
        u_anchor = u_full_seq
        u_anchor_len = len(u_full_seq)
    
    # Extract Unit Sequence
    # Sprint 7: unified terminology
    unit_map = {rc.get('unit_id', ''): rc for rc in repeat_clusters}
    unit = unit_map.get(unit_id)
    c_seq = unit.get('consensus_sequence', '') if unit else ''
    
    if not c_seq:
        logging.warning(f"    ⚠️  Could not extract sequence for Unit {unit_id}")
    
    # Extract Downstream Anchor (with orientation)
    d_full_seq = get_sequence_with_orient(d_node, d_orient, gfa_sequences)
    if len(d_full_seq) >= boundary_size:
        d_anchor = d_full_seq[:boundary_size]
        d_anchor_len = boundary_size
    else:
        d_anchor = d_full_seq
        d_anchor_len = len(d_full_seq)
    
    full_bait = u_anchor + c_seq + d_anchor
    
    metadata = {
        'source': 'gfa_extraction',
        'upstream_node': u_node,
        'upstream_orient': u_orient,
        'downstream_node': d_node,
        'downstream_orient': d_orient,
        'upstream_boundary': u_anchor_len,
        'cluster_length': len(c_seq),
        'downstream_boundary': d_anchor_len,
        'total_length': len(full_bait),
        'composition': f"U({u_node}{u_orient})[{u_anchor_len}bp] + {unit_id}[{len(c_seq)}bp] + D({d_node}{d_orient})[{d_anchor_len}bp]"
    }
    
    return full_bait, metadata


def construct_full_bait_unified(
    path: Dict,
    gfa_sequences: Dict[str, str],
    repeat_clusters: List[Dict],
    boundary_size: int = 3000
) -> Tuple[str, Dict]:
    """
    Unified Full Bait construction (Sprint 6 Phase 7 Step 1 - Unified interface, terminology update)
    
    Call corresponding construction function based on path type:
    - atomic_path: Call construct_atomic_full_bait()
    - syntenic_path/block_path: Call construct_syntenic_full_bait()
    
    Args:
        path: Path object (atomic or syntenic/block)
        gfa_sequences: GFA node sequences
        repeat_clusters: RepeatCluster clustering information
        boundary_size: Boundary region size
    
    Returns:
        tuple: (full_bait, metadata)
    """
    path_type = path.get('type', 'atomic_path')
    
    if path_type in ['block_path', 'syntenic_path']:
        # Syntenic Block path: U + (RC_A + RC_B + ...) + D
        return construct_syntenic_full_bait(path, gfa_sequences, repeat_clusters, boundary_size)
    else:
        # Atomic path: U + RU + D
        return construct_atomic_full_bait(path, gfa_sequences, repeat_clusters, boundary_size)


# ==============================================================================
# Phase 7 Step 2: Unified Path Validation
# ==============================================================================

def compute_window_rescue_depths(
    blast_output: str,
    path_metadata: Dict,
    all_candidate_paths: List[Dict],
    path_support: Dict,
    window_size: int = 5000,
    step_size: int = 500,
    rescue_pident: float = 95.0,
) -> Tuple[Dict[str, Tuple[int, int]], Dict[str, str], List[Dict]]:
    """
    Sprint 38.6 P-3: Sliding-window rescue depth computation for Phase 7.

    Scope change vs Sprint 38.5:
      - No ``_is_original`` filter: ``original`` and ``swapped`` paths are
        treated equivalently since both represent physically distinct
        concatenations of anchors and RUs whose support must be judged
        against the read evidence.
      - Only one skip reason remains: ``short_bait`` (bait < 10kb). Any
        Support=0 path with bait >= 10kb is rescued.

    For every triggered path we iterate windows over
    ``[0, bait_length - window_size]`` stepped by ``step_size``. A read
    (qseqid) counts as a supporter for window ``w`` iff the **union** of
    its HSPs clipped to ``[win_start, win_end]`` covers
    ``>= MIN_COVERAGE_RATIO * window_size`` bases after the per-HSP
    filter ``pident >= rescue_pident`` and ``length >= 0.2 * window_size``
    (Sprint 39 R-6: previously a single HSP was required to fully contain
    the window, which penalised reads that BLAST fragmented across
    repeat/flank boundaries — producing the systematic min=0 anomaly on
    HP436 flank-only windows). Per-window depth is the number of distinct
    supporter qseqids; ``min_support`` and ``max_support`` are reported
    per path.

    Returns:
        Tuple of three objects:
        - ``path_rescue``: path_id -> (min_support, max_support) for paths
          that were triggered (regardless of whether they received support).
        - ``rescue_skip_reasons``: path_id -> reason string ``'short_bait'``
          for Support=0 paths skipped because bait < RESCUE_MIN_BAIT_LENGTH.
        - ``window_details``: list of per-window records
          ``{path_id, path_type, window_idx, win_start, win_end, depth,
          supporters}`` suitable for writing a detailed TSV. Only paths that
          were actually evaluated contribute rows; supporters are kept as a
          list of qseqids (deduped, sorted) so the caller can truncate for
          display.
    """
    def _path_type_tag(path_obj: Dict) -> str:
        pt = path_obj.get('path_type')
        if pt in ('original', 'swapped'):
            return pt
        if path_obj.get('is_swapped'):
            return 'swapped'
        name = path_obj.get('path_name', '') or ''
        if 'swap_' in name.lower():
            return 'swapped'
        return 'original'

    type_by_pid: Dict[str, str] = {}
    trigger_ids: List[str] = []
    rescue_skip_reasons: Dict[str, str] = {}

    for path in all_candidate_paths:
        pid = path.get('path_id')
        if not pid:
            continue
        if len(path_support.get(pid, set())) > 0:
            continue
        type_by_pid[pid] = _path_type_tag(path)
        meta = path_metadata.get(pid, {})
        bait_length = meta.get('bait_length', 0)
        if bait_length < RESCUE_MIN_BAIT_LENGTH:
            rescue_skip_reasons[pid] = 'short_bait'
            continue
        trigger_ids.append(pid)

    logging.info(
        f"  Window rescue: window={window_size}bp, step={step_size}bp, "
        f"pident>={rescue_pident}, coverage>={MIN_COVERAGE_RATIO}*window "
        f"({int(MIN_COVERAGE_RATIO * window_size)}bp), "
        f"bait_min={RESCUE_MIN_BAIT_LENGTH}bp"
    )
    n_trigger = len(trigger_ids)
    n_orig_trigger = sum(1 for pid in trigger_ids if type_by_pid.get(pid) == 'original')
    n_swap_trigger = n_trigger - n_orig_trigger
    n_short_bait = sum(1 for r in rescue_skip_reasons.values() if r == 'short_bait')
    logging.info(
        f"  Rescue triggered: {n_trigger} paths (original={n_orig_trigger}, "
        f"swapped={n_swap_trigger}); Short-bait skipped: {n_short_bait} paths"
    )

    if not trigger_ids:
        return {}, rescue_skip_reasons, []

    trigger_set = set(trigger_ids)
    hits_by_path: Dict[str, List[Tuple[str, float, int, int, int]]] = {
        pid: [] for pid in trigger_ids
    }

    # Sprint 39 R-6: collect ALL qualifying HSPs per (pid, qseqid) so we can
    # later decide per window whether the union of a read's HSPs covers
    # enough of the window. Previously we dropped every HSP shorter than
    # 0.9*window and only counted distinct qseqids whose single HSP fully
    # contained the window. On real mitochondrial repeats BLAST tends to
    # split a long read into multiple shorter HSPs around repeat/flank
    # boundaries — those shorter HSPs were discarded, producing the
    # min_support=0 anomalies observed on HP436 path_94 flank windows.
    MIN_HSP_LEN = max(1, int(0.2 * window_size))
    try:
        with open(blast_output, 'r') as fh:
            for line in fh:
                if not line or line.startswith('#'):
                    continue
                fields = line.rstrip('\n').split('\t')
                if len(fields) < 10:
                    continue
                pid = fields[1]
                if pid not in trigger_set:
                    continue
                try:
                    pident = float(fields[2])
                    length = int(fields[3])
                    sstart = int(fields[8])
                    send = int(fields[9])
                except ValueError:
                    continue
                if pident < rescue_pident:
                    continue
                if length < MIN_HSP_LEN:
                    continue
                qseqid = fields[0]
                s_lo, s_hi = (sstart, send) if sstart <= send else (send, sstart)
                hits_by_path[pid].append((qseqid, pident, length, s_lo, s_hi))
    except FileNotFoundError:
        logging.warning(
            f"  Window rescue: BLAST output not found at {blast_output}; rescue skipped."
        )
        return {}, rescue_skip_reasons, []

    path_rescue: Dict[str, Tuple[int, int]] = {}
    window_details: List[Dict] = []

    for pid in trigger_ids:
        meta = path_metadata.get(pid, {})
        bait_length = meta.get('bait_length', 0)
        hits = hits_by_path.get(pid, [])
        ptype = type_by_pid.get(pid, 'original')

        if not hits:
            logging.info(
                f"    [{ptype}] {pid}: bait={bait_length}bp, 0 qualifying hit "
                f"— min_support=0 max_support=0"
            )
            path_rescue[pid] = (0, 0)
            max_start = bait_length - window_size
            n_windows = max_start // step_size + 1 if max_start >= 0 else 0
            for w_idx in range(n_windows):
                win_start = w_idx * step_size
                window_details.append({
                    'path_id': pid,
                    'path_type': ptype,
                    'window_idx': w_idx,
                    'win_start': win_start,
                    'win_end': win_start + window_size,
                    'depth': 0,
                    'supporters': [],
                })
            continue

        max_start = bait_length - window_size
        n_windows = max_start // step_size + 1 if max_start >= 0 else 0
        if n_windows <= 0:
            logging.info(
                f"    [{ptype}] {pid}: bait={bait_length}bp yields no full window — "
                f"rescue not applicable"
            )
            continue

        # Sprint 39 R-6: pre-index HSPs by qseqid so we can compute a
        # per-read union-coverage per window.
        hsps_by_q: Dict[str, List[Tuple[int, int]]] = {}
        for (qseqid, _, _, s_lo, s_hi) in hits:
            hsps_by_q.setdefault(qseqid, []).append((s_lo, s_hi))

        cover_threshold = MIN_COVERAGE_RATIO * window_size

        min_support_val = None
        max_support_val = 0
        min_win_idx = -1
        zero_depth_windows: List[int] = []
        per_window_depths: List[int] = []
        for w_idx in range(n_windows):
            win_start = w_idx * step_size
            win_end = win_start + window_size
            supporter_set: Set[str] = set()
            for qseqid, hsp_list in hsps_by_q.items():
                clipped: List[Tuple[int, int]] = []
                for (s_lo, s_hi) in hsp_list:
                    lo = max(s_lo, win_start)
                    hi = min(s_hi, win_end)
                    if lo < hi:
                        clipped.append((lo, hi))
                if not clipped:
                    continue
                clipped.sort()
                merged_lo, merged_hi = clipped[0]
                covered = 0
                for (lo, hi) in clipped[1:]:
                    if lo <= merged_hi:
                        if hi > merged_hi:
                            merged_hi = hi
                    else:
                        covered += merged_hi - merged_lo
                        merged_lo, merged_hi = lo, hi
                covered += merged_hi - merged_lo
                if covered >= cover_threshold:
                    supporter_set.add(qseqid)
            depth = len(supporter_set)
            per_window_depths.append(depth)
            if depth == 0:
                zero_depth_windows.append(w_idx)
            if min_support_val is None or depth < min_support_val:
                min_support_val = depth
                min_win_idx = w_idx
            if depth > max_support_val:
                max_support_val = depth
            window_details.append({
                'path_id': pid,
                'path_type': ptype,
                'window_idx': w_idx,
                'win_start': win_start,
                'win_end': win_end,
                'depth': depth,
                'supporters': sorted(supporter_set),
            })

        if min_support_val is None:
            min_support_val = 0
        path_rescue[pid] = (min_support_val, max_support_val)
        logging.info(
            f"    [{ptype}] {pid}: bait={bait_length}bp, windows={n_windows} "
            f"(hits={len(hits)}) → min_support={min_support_val} "
            f"(@win_idx={min_win_idx}) max_support={max_support_val}"
        )
        # Sprint 39 R-6 diagnostic: expose which windows dropped to 0 so we
        # can tell whether min=0 is caused by RU-internal windows, flank
        # boundary effects, or a real absence of cross-block long reads.
        if min_support_val == 0 and max_support_val > 0:
            preview = zero_depth_windows[:10]
            extra = len(zero_depth_windows) - len(preview)
            suffix = f" (+{extra} more)" if extra > 0 else ''
            logging.info(
                f"      R-6 diag: {len(zero_depth_windows)}/{n_windows} "
                f"windows have depth=0; zero_idx_preview={preview}{suffix}"
            )
            # Emit a compact depth profile for the first 20 windows to
            # make the spatial distribution readable in the log.
            profile = per_window_depths[:20]
            profile_suffix = (
                f" ... (+{len(per_window_depths) - 20} more)"
                if len(per_window_depths) > 20 else ''
            )
            logging.info(
                f"      R-6 diag: depth_profile[:20]={profile}{profile_suffix}"
            )

    return path_rescue, rescue_skip_reasons, window_details


def save_window_rescue_details(
    window_details: List[Dict],
    output_path: str,
    supporters_preview_max: int = 5,
) -> int:
    """
    Sprint 38.6 P-3c: persist per-window rescue depth details to a TSV file.

    Columns: Path_ID | Path_Type | Window_Idx | Window_Start | Window_End
             | Depth | Supporters_Preview

    ``Supporters_Preview`` shows up to ``supporters_preview_max`` qseqids,
    truncated with a trailing ``, ...(+N more)`` marker when the window has
    more supporters than the preview cap.

    Returns the number of rows written. Safe to call with empty input.
    """
    if not window_details:
        return 0

    try:
        os.makedirs(os.path.dirname(output_path), exist_ok=True)
    except OSError:
        pass

    rows_written = 0
    with open(output_path, 'w') as fh:
        fh.write(
            "Path_ID\tPath_Type\tWindow_Idx\tWindow_Start\tWindow_End\t"
            "Depth\tSupporters_Preview\n"
        )
        for row in window_details:
            supporters = row.get('supporters') or []
            if len(supporters) > supporters_preview_max:
                head = supporters[:supporters_preview_max]
                preview = ', '.join(head) + f", ...(+{len(supporters) - supporters_preview_max} more)"
            else:
                preview = ', '.join(supporters) if supporters else ''
            fh.write(
                f"{row['path_id']}\t{row.get('path_type', '')}\t"
                f"{row['window_idx']}\t{row['win_start']}\t{row['win_end']}\t"
                f"{row['depth']}\t{preview}\n"
            )
            rows_written += 1

    logging.info(
        f"  Window details saved: {output_path} ({rows_written} rows)"
    )
    return rows_written


def validate_paths_unified(
    candidate_atomic_paths: List[Dict],
    candidate_block_paths: List[Dict],
    gfa_sequences: Dict[str, str],
    reads_path: str,
    output_dir: str,
    prefix: str,
    threads: int = 4,
    repeat_clusters: List[Dict] = None,
    boundary_size: int = 3000,
    min_support: int = 1,
    min_pident: float = DEFAULT_MIN_PIDENT,
    rescue_window_size: int = 5000,
    rescue_step_size: int = 500,
    rescue_pident: float = 95.0
) -> List[Dict]:
    """
    Unified path validation (Sprint 7 Fix v16 - Add min_support filtering)
    
    Core concept:
    - Use same validation process for Atomic and Block paths
    - Build Full Bait → BLAST mapping → Parse results
    - Gold standard validation: Direct read mapping, avoid evidence aggregation
    - Apply minimum support threshold filtering
    
    Args:
        candidate_atomic_paths: Atomic path candidates
        candidate_block_paths: Block path candidates
        gfa_sequences: GFA node sequences
        reads_path: Reads FASTA file path
        output_dir: Output directory
        prefix: Output file prefix
        threads: BLAST thread count
        repeat_clusters: RU clustering information
        boundary_size: Boundary region size
        min_support: Minimum support threshold (default 1)
        min_pident: Minimum percent-identity for read-to-bait hit (0-100, default 98.0)
    
    Returns:
        validated_paths: List of validated paths
    """
    logging.info(f"\nStep 1: Full Bait Construction & Path Validation")
    logging.info(f"  Strategy: Gold standard direct validation")
    logging.info(f"  Min pident threshold: {min_pident}%")
    logging.info(f"  Min coverage ratio: {MIN_COVERAGE_RATIO}")
    logging.info(f"  Min read length: {MIN_READ_LENGTH}bp")
    
    # ✨ Sprint 40 O-3: reset the per-run de-duplication set so the
    # [physical-block-seq] DEBUG trace only prints once per (canonical
    # block) instead of once per candidate path.
    _reset_physical_block_seq_dedupe()

    # Merge all candidate paths
    all_candidate_paths = candidate_atomic_paths + candidate_block_paths

    logging.info(f"  Total paths to validate: {len(all_candidate_paths)} ({len(candidate_atomic_paths)} atomic + {len(candidate_block_paths)} block)")
    
    if not all_candidate_paths:
        logging.warning("  ⚠️  No candidate paths to validate")
        return []
    
    logging.info("")
    
    # Build Full Baits and execute BLAST
    bait_fasta = os.path.join(output_dir, f"{prefix}_full_baits.fasta")
    # Sprint 8 Fix v7.3: New independent baits output file for manual verification
    baits_output_file = os.path.join(output_dir, f"{prefix}_path_validation_baits.fasta")
    path_metadata = {}
    
    with open(bait_fasta, 'w') as f, open(baits_output_file, 'w') as baits_f:
        for i, path in enumerate(all_candidate_paths, 1):
            path_id = f"path_{i}"
            path['path_id'] = path_id
            
            # Build Full Bait
            bait, metadata = construct_full_bait_unified(
                path, gfa_sequences, repeat_clusters, boundary_size
            )
            
            # Write FASTA (original logic)
            f.write(f">{path_id}\n{bait}\n")
            
            # Sprint 8 Fix v7.3: Also write to baits output file (with length information)
            baits_f.write(f">{path_id}_len{len(bait)}\n{bait}\n")
            
            # Save metadata
            path_metadata[path_id] = {
                'path': path,
                'bait_metadata': metadata,
                'bait_length': len(bait),
                'bait_sequence': bait
            }
    
    # Sprint 8 Fix v7.3: Add log prompt
    logging.info(f"  ✓ Full bait sequences saved to: {baits_output_file}")
    
    # Create BLAST database
    db_path = os.path.join(output_dir, f"{prefix}_baits_db")
    makeblastdb_cmd = [
        "makeblastdb",
        "-in", bait_fasta,
        "-dbtype", "nucl",
        "-out", db_path
    ]
    
    # Sprint 8 Fix v6.1: Prevent pipe deadlock - redirect output to log file
    makeblastdb_log = os.path.join(output_dir, f"{prefix}_makeblastdb.log")
    with open(makeblastdb_log, 'w') as log_f:
        result = subprocess.run(makeblastdb_cmd, stdout=log_f, stderr=subprocess.STDOUT)
    
    if result.returncode != 0:
        logging.error(f"  ✗ Failed to create BLAST database")
        logging.error(f"  Check log: {makeblastdb_log}")
        return []
    
    # Convert reads to plain FASTA if needed (blastn does not accept FASTQ / gzip)
    reads_for_blast = _prepare_reads_for_blast(reads_path, output_dir, prefix)

    # BLAST mapping
    blast_output = os.path.join(output_dir, f"{prefix}_path_validation.blast")
    blastn_cmd = [
        "blastn",
        "-query", reads_for_blast,
        "-db", db_path,
        "-out", blast_output,
        "-outfmt", "6 qseqid sseqid pident length qlen slen qstart qend sstart send",
        "-num_threads", str(threads),
        "-evalue", "1e-10"
    ]
    
    # Sprint 8 Fix v6.1: Prevent pipe deadlock - redirect stderr to log file
    blast_log = os.path.join(output_dir, f"{prefix}_blastn.log")
    logging.info(f"  Running BLAST alignment (this may take several minutes)...")
    logging.info(f"  BLAST log: {blast_log}")
    
    with open(blast_log, 'w') as log_f:
        result = subprocess.run(blastn_cmd, stdout=subprocess.DEVNULL, stderr=log_f)
    
    if result.returncode != 0:
        logging.error(f"  ✗ Failed to run BLAST alignment")
        logging.error(f"  Check log: {blast_log}")
        return []
    
    logging.info(f"  ✓ BLAST alignment completed")
    
    # Sprint 7 Fix v19: Add header and sort by path ID
    try:
        # Read and parse BLAST results
        blast_lines = []
        with open(blast_output, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                fields = line.strip().split('\t')
                if len(fields) >= 10:
                    blast_lines.append((fields[1], line))  # (path_id, line)
        
        # Sort by path ID (extract number from "path_N")
        def extract_path_num(path_id):
            try:
                return int(path_id.split('_')[1])
            except:
                return 0
        
        blast_lines.sort(key=lambda x: extract_path_num(x[0]))
        
        # Write sorted results with header
        with open(blast_output, 'w') as f:
            # Write header
            f.write("# BLAST Results - Path Validation (Sorted by Path ID)\n")
            f.write("# Query: Read ID, Subject: Bait ID (Path ID)\n")
            f.write("# Columns: qseqid, sseqid, pident, length, qlen, slen, qstart, qend, sstart, send\n")
            for _, line in blast_lines:
                f.write(line)
        logging.info(f"  ✓ BLAST output saved with header: {blast_output}")
    except Exception as e:
        logging.warning(f"  ⚠️  Failed to add header and sort BLAST output: {e}")
    
    # Parse BLAST results with filtering statistics
    path_support = {}  # {path_id: set(read_ids)}
    total_hits = 0
    filtered_by_pident = 0
    filtered_by_coverage = 0
    filtered_by_read_length = 0
    passed_hits = 0
    
    with open(blast_output, 'r') as f:
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) < 10:
                continue
            
            total_hits += 1
            read_id = fields[0]
            path_id = fields[1]
            pident = float(fields[2])
            length = int(fields[3])
            qlen = int(fields[4])
            slen = int(fields[5])
            
            if pident < min_pident:
                filtered_by_pident += 1
                continue
            if length < MIN_COVERAGE_RATIO * slen:
                filtered_by_coverage += 1
                continue
            if qlen < MIN_READ_LENGTH:
                filtered_by_read_length += 1
                continue
            
            passed_hits += 1
            if path_id not in path_support:
                path_support[path_id] = set()
            path_support[path_id].add(read_id)
    
    logging.info(f"  BLAST filtering statistics:")
    logging.info(f"    Total hits: {total_hits}")
    logging.info(f"    Filtered by identity (< {min_pident}%): {filtered_by_pident}")
    logging.info(f"    Filtered by coverage (< {MIN_COVERAGE_RATIO}): {filtered_by_coverage}")
    logging.info(f"    Filtered by read length (< {MIN_READ_LENGTH}bp): {filtered_by_read_length}")
    logging.info(f"    Passed hits: {passed_hits}")

    # Q-43-2: Log rescue trigger conditions so TSV consumers can understand
    # the Rescue_Window_Min/Max_Support column semantics at a glance.
    logging.info(
        f"  [Phase 7 Window Rescue] Trigger conditions: "
        f"Support_Count == 0 AND Bait_Length >= {RESCUE_MIN_BAIT_LENGTH}bp. "
        f"Short-bait paths (< {RESCUE_MIN_BAIT_LENGTH}bp) are marked "
        f"'N/A (bait<10kb)' in the TSV; paths with Support > 0 leave rescue "
        f"columns blank (rescue not needed). Swapped paths with Support=0 are "
        f"evaluated equally — absence of rescue support for a swapped path is "
        f"expected and does not indicate an error."
    )

    # Sprint 38.6 P-3: compute sliding-window rescue depths for BOTH original
    # and swapped paths whose Support_Count == 0 AND bait >= RESCUE_MIN_BAIT_LENGTH.
    # This lives in Phase 7 so path_validation_summary.tsv carries the rescue
    # evidence (+ window details TSV) and Phase 8 only consumes it.
    path_rescue, rescue_skip_reasons, window_details = compute_window_rescue_depths(
        blast_output=blast_output,
        path_metadata=path_metadata,
        all_candidate_paths=all_candidate_paths,
        path_support=path_support,
        window_size=rescue_window_size,
        step_size=rescue_step_size,
        rescue_pident=rescue_pident,
    )

    # Persist window-level rescue details for audit / Phase 8 traceability.
    window_details_path = os.path.join(output_dir, 'path_window_rescue_details.tsv')
    if window_details:
        save_window_rescue_details(window_details, window_details_path)
    else:
        logging.info(
            "  Window details: no triggered path produced window rows; "
            "details TSV not written"
        )

    # Output detailed validation information for each path
    validated_paths = []
    failed_paths = []
    
    for i, (path_id, metadata) in enumerate(path_metadata.items(), 1):
        path = metadata['path']
        bait_meta = metadata['bait_metadata']
        support_reads = path_support.get(path_id, set())
        support_count = len(support_reads)
        
        # Get path name
        path_name = path.get('path_name', path_id)
        
        # Output path validation information
        logging.info(f"  Validating path {i}/{len(all_candidate_paths)}: {path_name}")
        
        # Build complete path description
        path_type = path.get('type', 'atomic_path')
        if path_type in ['block_path', 'syntenic_path']:
            # Sprint 7 Fix v17.3: Use Phase 6 prebuilt structure_display for consistency
            if 'structure_display' in path:
                full_path_str = path['structure_display']
                logging.info(f"    Full path: {full_path_str}")
                # ✨ Fix v8.6: Store full_path to path object
                path['full_path'] = full_path_str
            else:
                # Fallback: simplified format
                unit_seq = path.get('unit_sequence', [])
                unit_str = ' -> '.join(unit_seq)
                upstream_info = path.get('upstream', {})
                downstream_info = path.get('downstream', {})
                if isinstance(upstream_info, dict):
                    u_node = upstream_info.get('node', '')
                    u_orient = upstream_info.get('orient', '+')
                else:
                    u_node = path.get('upstream_node', '')
                    u_orient = path.get('upstream_orient', '+')
                if isinstance(downstream_info, dict):
                    d_node = downstream_info.get('node', '')
                    d_orient = downstream_info.get('orient', '+')
                else:
                    d_node = path.get('downstream_node', '')
                    d_orient = path.get('downstream_orient', '+')
                full_path_str = f"U({u_node}{u_orient}) -> [{unit_str}] -> D({d_node}{d_orient})"
                logging.info(f"    Full path: {full_path_str}")
                # ✨ Fix v8.6: Even fallback format is stored
                path['full_path'] = full_path_str
        else:
            # Sprint 7: unified terminology
            # Fetch detailed lengths and sources
            u_node = path.get('upstream_node', 'NA')
            u_orient = path.get('upstream_orient', '+')
            # Sprint 7: unified terminology
            unit_id = path.get('unit_id', 'N/A')
            d_node = path.get('downstream_node', 'NA')
            d_orient = path.get('downstream_orient', '+')

            # Detailed metrics
            u_ext_len = path.get('U_ext_len', 'NA')
            n_iu_len = path.get('U_source_N_IU_len', 'NA')
            u_source_node = path.get('U_source_node', 'NA')
            u_source_orient = path.get('U_source_orient', '')
            u_source = f"{u_source_node}{u_source_orient}"
            
            n_id_len = path.get('D_source_N_ID_len', 'NA')
            d_ext_len = path.get('D_ext_len', 'NA')
            d_source_node = path.get('D_source_node', 'NA')
            d_source_orient = path.get('D_source_orient', '')
            d_source = f"{d_source_node}{d_source_orient}"

            # Construct the detailed string
            # Format: U(edge_12-[38969bp] + edge_1+.N_IU[1122bp]) -> RU0 -> D(edge_1+.N_ID[987bp] + edge_8-[3733bp])
            full_path_str = f"U({u_node}{u_orient}[{u_ext_len}bp] + {u_source}.N_IU[{n_iu_len}bp]) -> {unit_id} -> D({d_source}.N_ID[{n_id_len}bp] + {d_node}{d_orient}[{d_ext_len}bp])"
            logging.info(f"    Full path: {full_path_str}")
            
            # ✨ Fix v8.6: Store full_path to path object, for Phase 8 use
            path['full_path'] = full_path_str
        
        # Bait construction information
        logging.info(f"    Full bait construction:")
        if 'composition' in bait_meta:
            logging.info(f"      Composition: {bait_meta['composition']}")
        logging.info(f"      Total length: {metadata['bait_length']}bp")
        
        # BLAST results
        logging.info(f"    BLAST results:")
        logging.info(f"      Full bait support: {support_count} reads")
        if support_count > 0:
            # Show first 3 reads
            sample_reads = list(support_reads)[:3]
            if support_count <= 3:
                logging.info(f"      Sample reads: {', '.join(sample_reads)}")
            else:
                logging.info(f"      Sample reads: {', '.join(sample_reads)}")
                logging.info(f"      ... and {support_count - 3} more")
        
        # Update path validation status (Sprint 7 Fix v16: Apply min_support threshold)
        path['is_validated'] = support_count >= min_support
        path['support'] = support_count
        path['supporting_reads'] = support_reads
        
        if path['is_validated']:
            logging.info(f"    ✓ Path validated: {path_name} (support={support_count} >= {min_support})")
            validated_paths.append(path)
        else:
            if support_count > 0:
                logging.debug(f"    ✗ Path failed validation: {path_name} (support={support_count} < {min_support})")
            else:
                logging.debug(f"    ✗ Path failed validation: {path_name} (no support)")
            failed_paths.append(path)
        
        logging.info("")
    
    # Validation completion summary
    logging.info(f"  ✓ Validation complete: {len(validated_paths)}/{len(all_candidate_paths)} paths validated ({len(validated_paths)/len(all_candidate_paths)*100:.1f}%)")
    logging.info("")
    
    # Sprint 7 Fix v15: Save detailed validation summary
    save_path_validation_summary(
        all_candidate_paths, path_metadata, path_support, output_dir, prefix,
        path_rescue=path_rescue,
        rescue_skip_reasons=rescue_skip_reasons,
    )
    
    # Sprint 8 Refactor: Export complete JSON data (solve Read ID truncation issue)
    save_path_validation_details_json(
        all_candidate_paths, path_metadata, path_support, output_dir, prefix
    )
    
    return validated_paths


# ==============================================================================
# Phase 7 Step 3: Validation Results Summary
# ==============================================================================

def log_validation_summary(
    all_candidate_paths: List[Dict],
    validated_paths: List[Dict]
):
    """
    Output Phase 7 Step 2 validation results summary table (Sprint 7 Fix v15)
    
    Simplified version, does not include frequency calculation
    
    Args:
        all_candidate_paths: All candidate paths
        validated_paths: Validated paths
    """
    logging.info(f"\nStep 2: Validation Results Summary")
    logging.info("="*70)
    
    # Statistics
    total = len(all_candidate_paths)
    validated = len(validated_paths)
    failed = total - validated
    
    logging.info(f"\nValidation Statistics:")
    logging.info(f"  Total Paths: {total}")
    logging.info(f"  Validated: {validated} ({validated/total*100:.1f}%)")
    logging.info(f"  Failed: {failed} ({failed/total*100:.1f}%)")
    
    # Statistics by type
    atomic_total = len([p for p in all_candidate_paths if p.get('type') == 'atomic_path'])
    atomic_validated = len([p for p in validated_paths if p.get('type') == 'atomic_path'])
    
    block_total = len([p for p in all_candidate_paths if p.get('type') in ['block_path', 'syntenic_path']])
    block_validated = len([p for p in validated_paths if p.get('type') in ['block_path', 'syntenic_path']])
    
    if atomic_total > 0:
        logging.info(f"  Atomic Paths: {atomic_validated}/{atomic_total} ({atomic_validated/atomic_total*100:.1f}%)")
    if block_total > 0:
        logging.info(f"  Block Paths: {block_validated}/{block_total} ({block_validated/block_total*100:.1f}%)")
    
    # Detailed table - show first 30 paths
    logging.info(f"\nDetailed Results (showing first 30 paths):")
    logging.info(f"  | {'Path ID':<32} | {'Type':<9} | {'Support':<7} | {'Status':<10} |")
    logging.info(f"  |{'-'*34}|{'-'*11}|{'-'*9}|{'-'*12}|")
    
    for i, path in enumerate(all_candidate_paths[:30], 1):
        path_id = path.get('path_id', 'N/A')
        if len(path_id) > 32:
            path_id = path_id[:29] + '...'
        
        # Sprint 7 Fix v18.3: Keep completely consistent with save_path_validation_summary
        path_name = path.get('path_name', path_id)
        p_type_raw = path.get('type', 'atomic_path')
        
        # 1. Prefer using is_swapped field
        if path.get('is_swapped', False):
            path_type = 'swapped'
        # 2. Check path_type field
        elif path.get('path_type') == 'swapped':
            path_type = 'swapped'
        elif path.get('path_type') == 'original':
            path_type = 'original'
        # 3. Judge from path_name
        elif 'swap_' in path_name.lower():
            path_type = 'swapped'
        elif 'orig_' in path_name.lower() or 'original_' in path_name.lower():
            path_type = 'original'
        # 4. Infer from path_type (atomic/syntenic default original)
        elif p_type_raw == 'atomic_path':
            path_type = 'original'
        elif p_type_raw in ['block_path', 'syntenic_path']:
            path_type = 'original'
        else:
            path_type = 'unknown'
        
        support = path.get('support', 0)
        status = "✓ Pass" if path.get('is_validated') else "✗ Fail"
        
        logging.info(f"  | {path_id:<32} | {path_type:<9} | {support:<7} | {status:<10} |")
    
    if len(all_candidate_paths) > 30:
        logging.info(f"  ... and {len(all_candidate_paths) - 30} more paths")
    
    logging.info("")


def save_path_validation_summary(
    all_candidate_paths: List[Dict],
    path_metadata: Dict,
    path_support: Dict,
    output_dir: str,
    prefix: str,
    path_rescue: Dict[str, Tuple[int, int]] = None,
    rescue_skip_reasons: Dict[str, str] = None,
):
    """
    Generate detailed path validation summary file (Sprint 7 Fix v19 + Sprint 38.6 P-3).

    Output columns (9):
    - Path_ID
    - Full_Path
    - Full_Bait_Composition
    - Type
    - Bait_Length
    - Support_Count
    - Rescue_Window_Min_Support
    - Rescue_Window_Max_Support
    - Supported_Read_IDs

    Rescue column semantics (Sprint 38.6 P-3):
    - Support>0: both rescue columns render as empty strings (rescue
      irrelevant because the path already has direct support).
    - Support==0 AND bait<RESCUE_MIN_BAIT_LENGTH: both columns fill
      ``N/A (bait<10kb)`` to make skipped paths auditable.
    - Support==0 AND bait>=RESCUE_MIN_BAIT_LENGTH: numeric
      ``(min_support, max_support)`` from ``path_rescue``.

    Args:
        all_candidate_paths: All candidate paths.
        path_metadata: Path metadata dictionary.
        path_support: Path support dictionary.
        output_dir: Output directory.
        prefix: Output file prefix.
        path_rescue: path_id -> (min_support, max_support). Absent entries
            mean the path was not evaluated (either Support>0 or skipped).
        rescue_skip_reasons: path_id -> reason string (e.g. ``short_bait``)
            populated by ``compute_window_rescue_depths`` for Support=0 paths
            that did not meet the bait-length trigger. Used to choose the
            ``N/A (...)`` label.
    """
    if path_rescue is None:
        path_rescue = {}
    if rescue_skip_reasons is None:
        rescue_skip_reasons = {}
    output_file = os.path.join(output_dir, f"{prefix}_path_validation_summary.tsv")
    
    try:
        with open(output_file, 'w') as f:
            # Sprint 38.5 P-3: 9-column header (added rescue min/max columns).
            f.write(
                "Path_ID\tFull_Path\tFull_Bait_Composition\tType\tBait_Length\t"
                "Support_Count\tRescue_Window_Min_Support\tRescue_Window_Max_Support\t"
                "Supported_Read_IDs\n"
            )
            
            for path in all_candidate_paths:
                path_id = path.get('path_id', 'N/A')
                
                # Get path metadata
                meta = path_metadata.get(path_id, {})
                bait_meta = meta.get('bait_metadata', {})
                bait_length = meta.get('bait_length', 0)
                
                # Determine path type (Sprint 7 Fix v16: Use path_name and is_swapped fields)
                path_type = path.get('type', 'atomic_path')
                path_name = path.get('path_name', path_id)
                
                # Sprint 7 Fix v18: Improved Type identification logic
                # 1. Prefer using is_swapped field
                if path.get('is_swapped', False):
                    path_type_str = 'swapped'
                # 2. Check path_type field
                elif path.get('path_type') == 'swapped':
                    path_type_str = 'swapped'
                elif path.get('path_type') == 'original':
                    path_type_str = 'original'
                # 3. Judge from path_name
                elif 'swap_' in path_name.lower():
                    path_type_str = 'swapped'
                elif 'orig_' in path_name.lower() or 'original_' in path_name.lower():
                    path_type_str = 'original'
                # 4. Infer from path_type (atomic default original)
                elif path_type == 'atomic_path':
                    path_type_str = 'original'  # atomic path defaults to original
                elif path_type in ['block_path', 'syntenic_path']:
                    path_type_str = 'original'  # syntenic path defaults to original
                else:
                    path_type_str = 'unknown'
                
                # Sprint 7 Fix v19: Build complete Full_Path and Full_Bait_Composition
                # Extract detailed information from bait_metadata
                full_path = 'N/A'
                full_bait_composition = bait_meta.get('composition', 'N/A')
                
                if path_type in ['block_path', 'syntenic_path']:
                    # Syntenic Path: Use structure_display or build from metadata
                    if 'structure_display' in path:
                        full_path = path['structure_display']
                    else:
                        # Build from metadata
                        unit_seq = path.get('unit_sequence', [])
                        unit_str = ' -> '.join(unit_seq) if unit_seq else 'N/A'
                        u_node = path.get('upstream_node', '')
                        u_orient = path.get('upstream_orient', '+')
                        d_node = path.get('downstream_node', '')
                        d_orient = path.get('downstream_orient', '+')
                        full_path = f"U({u_node}{u_orient}) -> [{unit_str}] -> D({d_node}{d_orient})"
                else:
                    # Atomic Path: Build detailed Full Path from metadata
                    # Sprint 7 Fix v20.3: Unified use of detailed format (consistent with log)
                    unit_id = path.get('unit_id', 'N/A')
                    
                    # Upstream Details
                    u_node = path.get('upstream_node', 'N/A')
                    u_orient = path.get('upstream_orient', '+')
                    u_ext_len = path.get('U_ext_len', 0)
                    n_iu_len = path.get('U_source_N_IU_len', 0)
                    u_source_node = path.get('U_source_node', '')
                    u_source_orient = path.get('U_source_orient', '')
                    u_source = f"{u_source_node}{u_source_orient}" if u_source_node else "Unknown"
                    
                    # Downstream Details
                    d_node = path.get('downstream_node', 'N/A')
                    d_orient = path.get('downstream_orient', '+')
                    d_ext_len = path.get('D_ext_len', 0)
                    n_id_len = path.get('D_source_N_ID_len', 0)
                    d_source_node = path.get('D_source_node', '')
                    d_source_orient = path.get('D_source_orient', '')
                    d_source = f"{d_source_node}{d_source_orient}" if d_source_node else "Unknown"
                    
                    # Build Full Path (detailed format)
                    full_path = f"U({u_node}{u_orient}[{u_ext_len}bp] + {u_source}.N_IU[{n_iu_len}bp]) -> {unit_id} -> D({d_source}.N_ID[{n_id_len}bp] + {d_node}{d_orient}[{d_ext_len}bp])"
                
                # Get support information
                support_reads = path_support.get(path_id, set())
                support_count = len(support_reads)
                
                # Get first 10 read IDs
                read_ids_list = list(support_reads)[:10]
                read_ids_str = ','.join(read_ids_list) if read_ids_list else 'None'
                if len(support_reads) > 10:
                    read_ids_str += f',... (+{len(support_reads) - 10} more)'
                
                # Sprint 38.6 P-3: rescue columns semantics
                #   Support>0                  -> '' '' (rescue irrelevant)
                #   Support==0, bait<10kb      -> 'N/A (bait<10kb)'
                #   Support==0, rescued        -> numeric min/max
                if support_count > 0:
                    rescue_min_str = ''
                    rescue_max_str = ''
                else:
                    rescue_tuple = path_rescue.get(path_id)
                    if rescue_tuple is not None:
                        rescue_min_str = str(rescue_tuple[0])
                        rescue_max_str = str(rescue_tuple[1])
                    else:
                        skip_reason = rescue_skip_reasons.get(path_id)
                        if skip_reason == 'short_bait':
                            label = 'N/A (bait<10kb)'
                        elif skip_reason:
                            label = f'N/A ({skip_reason})'
                        else:
                            label = ''
                        rescue_min_str = label
                        rescue_max_str = label

                f.write(
                    f"{path_id}\t{full_path}\t{full_bait_composition}\t{path_type_str}\t"
                    f"{bait_length}\t{support_count}\t{rescue_min_str}\t{rescue_max_str}\t"
                    f"{read_ids_str}\n"
                )
        
        logging.info(f"  ✓ Path validation summary saved to: {output_file}")
    except Exception as e:
        logging.error(f"  ✗ Failed to save path validation summary: {e}")


def save_path_validation_details_json(
    all_candidate_paths: List[Dict],
    path_metadata: Dict,
    path_support: Dict,
    output_dir: str,
    prefix: str
):
    """
    Export complete path validation data (JSON format, no Read ID truncation)
    
    Sprint 8 Refactor: Resolve Jaccard calculation precision issue caused by Read ID truncation in Phase 8
    
    Output file: {prefix}_path_validation_details.json
    
    Data structure:
    {
      "metadata": {
        "version": "1.0",
        "format": "path_validation_details",
        "total_paths": 105,
        "validated_paths": 100
      },
      "paths": {
        "path_1": {
          "path_id": "path_1",
          "type": "atomic_path" | "block_path",
          "structure": {
            "upstream_node": "edge_12",
            "upstream_orient": "-",
            "downstream_node": "edge_8",
            "downstream_orient": "-",
            "units": ["RU0"]  # Atomic: single element, Block: multiple elements
          },
          "validation": {
            "is_validated": true,
            "support_count": 25,
            "read_ids": ["read_1", "read_2", ...]  # Complete list, no truncation
          },
          "metadata": {
            "full_path_str": "U(...) -> RU0 -> D(...)",
            "config_type": "original" | "swapped"
          }
        }
      }
    }
    
    Args:
        all_candidate_paths: All candidate paths
        path_metadata: Path metadata dictionary
        path_support: Path support dictionary {path_id: set(read_ids)}
        output_dir: Output directory
        prefix: Output file prefix
    """
    import json
    
    output_file = os.path.join(output_dir, f"{prefix}_path_validation_details.json")
    
    try:
        export_data = {
            "metadata": {
                # ✨ Sprint 40 O-2 (v1.1): path_validation_details.json now
                # round-trips Phase 6 auxiliary-block provenance
                # (path_subtype, parent_signature). Readers built for
                # v1.0 keep working because the new fields are additive.
                "version": "1.1",
                "format": "path_validation_details",
                "total_paths": len(all_candidate_paths),
                "validated_paths": len([p for p in all_candidate_paths if p.get('is_validated', False)])
            },
            "paths": {}
        }
        
        for path in all_candidate_paths:
            path_id = path.get('path_id', 'unknown')
            
            # Extract complete Read IDs (key: no truncation)
            support_reads = path_support.get(path_id, set())
            
            # Determine path type
            is_block = bool(path.get('unit_sequence'))
            path_type = "block_path" if is_block else "atomic_path"
            
            # Extract units (unified format)
            if is_block:
                units = path.get('unit_sequence', [])
            else:
                unit_id = path.get('unit_id', '')
                units = [unit_id] if unit_id else []
            
            # ✨ FIX v7.4: Correct config_type inference logic
            # Use the same logic as save_path_validation_summary
            path_name = path.get('path_name', path_id)
            
            # 1. Prioritize is_swapped field
            if path.get('is_swapped', False):
                config_type = 'swapped'
            # 2. Check path_type field
            elif path.get('path_type') == 'swapped':
                config_type = 'swapped'
            elif path.get('path_type') == 'original':
                config_type = 'original'
            # 3. Determine from path_name
            elif 'swap_' in path_name.lower():
                config_type = 'swapped'
            elif 'orig_' in path_name.lower() or 'original_' in path_name.lower():
                config_type = 'original'
            # 4. Infer from path_type (atomic defaults to original)
            elif path_type == 'atomic_path':
                config_type = 'original'  # atomic path defaults to original
            elif path_type in ['block_path', 'syntenic_path']:
                config_type = 'original'  # syntenic path defaults to original
            else:
                config_type = 'unknown'
            
            # ✨ FIX v7.5: Extract ru_copy_info from Phase 5
            ru_copy_info = path.get('ru_copy_info', {})
            
            # If Phase 5 didn't provide it (backward compatibility), try basic inference
            if not ru_copy_info:
                ru_copy_info = {
                    'ru_id': path.get('unit_id', ''),
                    'copy_used_for_upstream': path.get('U_source_node', path.get('upstream_node', '')),
                    'copy_used_for_downstream': path.get('D_source_node', path.get('downstream_node', '')),
                    'is_swapped': (config_type == 'swapped'),
                    'parental_pair': None  # Cannot infer reliably without Phase 5 data
                }
            
            # Build export object
            path_entry = {
                "path_id": path_id,
                "type": path_type,
                "structure": {
                    "upstream_node": path.get('upstream_node', ''),
                    "upstream_orient": path.get('upstream_orient', '+'),
                    "downstream_node": path.get('downstream_node', ''),
                    "downstream_orient": path.get('downstream_orient', '+'),
                    "units": units
                },
                "validation": {
                    "is_validated": path.get('is_validated', False),
                    "support_count": len(support_reads),
                    "read_ids": sorted(list(support_reads))  # Complete list, sorted for diff
                },
                "ru_copy_info": ru_copy_info,  # ✅ FIX v7.5: Preserve original info from Phase 5
                "metadata": {
                    "full_path_str": path.get('full_path', ''),
                    "config_type": config_type  # ✅ Fix: Ensure it's explicitly 'original' or 'swapped'
                }
            }
            
            # ✨ Phase 8 Fix: Preserve block_structure if available
            if 'block_structure' in path:
                path_entry['block_structure'] = path['block_structure']

            # Sprint 40 O-2: Propagate auxiliary-block provenance fields.
            path_subtype = path.get('path_subtype')
            if path_subtype:
                path_entry['path_subtype'] = path_subtype
            parent_signature = path.get('parent_signature')
            if parent_signature is not None:
                if isinstance(parent_signature, tuple):
                    path_entry['parent_signature'] = list(parent_signature)
                elif isinstance(parent_signature, list):
                    path_entry['parent_signature'] = [
                        list(entry) if isinstance(entry, tuple) else entry
                        for entry in parent_signature
                    ]
                else:
                    path_entry['parent_signature'] = parent_signature

            export_data["paths"][path_id] = path_entry
        
        # Write JSON file
        with open(output_file, 'w', encoding='utf-8') as f:
            json.dump(export_data, f, indent=2, ensure_ascii=False)
        
        logging.info(f"  ✓ Path validation details (JSON) saved to: {output_file}")
        logging.info(f"    File size: {os.path.getsize(output_file) / 1024:.1f} KB")
    except Exception as e:
        logging.error(f"  ✗ Failed to save path validation details (JSON): {e}")


# ==============================================================================
# Module Information
# ==============================================================================

__all__ = [
    'construct_syntenic_full_bait',
    'construct_atomic_full_bait',
    'construct_full_bait_unified',
    'validate_paths_unified',
    'save_path_validation_summary',
    'save_path_validation_details_json',  # Sprint 8 Refactor
    'compute_window_rescue_depths',       # Sprint 38.6 P-3
    'save_window_rescue_details',         # Sprint 38.6 P-3c
    'extract_block_seq_from_physical_locations',  # Sprint 38.6 P-1b
]

__version__ = '1.0.0'
__author__ = 'MitoCart Development Team'
__description__ = 'Path Validator Module - Phase 7 (Sprint 5 - 5+1 Architecture)'

