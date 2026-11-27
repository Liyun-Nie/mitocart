#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Segment Assessment Module for MitoCart v4.8.1

Read preparation utilities for the Node-Centric assessment pipeline:
    - convert_reads_to_fasta(): Convert FASTQ/FASTA (optionally gzipped)
    - filter_reads_by_length(): Length filter (min_read_len >= 10000)
    - build_reads_blast_db(): Build BLAST nucleotide database
    - sample_sanity_check(): Verify read set is sufficient for assessment
    - get_read_lengths(): Extract read lengths from FASTA

Per-contig BLAST assessment pipeline was removed in v4.8.1 (replaced by
node-centric assessment in node_continuity.py).

Version: 4.8.1
Created: 2026-04-22
Updated: 2026-05-21
"""

import os
import gzip
import logging
import subprocess
from typing import Dict, List, Optional, Tuple


# ==============================================================================
# Reads preparation
# ==============================================================================

def convert_reads_to_fasta(reads_file: str, output_fasta: str) -> bool:
    """
    Convert a FASTA/FASTQ(.gz) file to a plain FASTA.

    A simple, dependency-free converter that handles:
    - .fa / .fasta (copy)
    - .fq / .fastq (4-line record conversion)
    - .gz variants of the above (transparent gunzip)

    Args:
        reads_file: Input reads path.
        output_fasta: Output FASTA path (uncompressed).

    Returns:
        True on success, False otherwise.
    """
    if not os.path.exists(reads_file):
        logging.error(f"  Reads file not found: {reads_file}")
        return False

    lower = reads_file.lower()
    is_gz = lower.endswith('.gz')
    name_wo_gz = lower[:-3] if is_gz else lower

    if name_wo_gz.endswith(('.fa', '.fasta')):
        fmt = 'fasta'
    elif name_wo_gz.endswith(('.fq', '.fastq')):
        fmt = 'fastq'
    else:
        logging.error(f"  Unrecognized reads extension: {reads_file}")
        return False

    opener = gzip.open if is_gz else open
    try:
        n_reads = 0
        with opener(reads_file, 'rt') as fin, open(output_fasta, 'w') as fout:
            if fmt == 'fasta':
                for line in fin:
                    if line.startswith('>'):
                        n_reads += 1
                        if n_reads % 100000 == 0:
                            logging.info(f"    ... {n_reads:,} reads converted")
                    fout.write(line)
            else:
                while True:
                    header = fin.readline()
                    if not header:
                        break
                    seq = fin.readline()
                    plus = fin.readline()
                    qual = fin.readline()
                    if not (header and seq and plus and qual):
                        break
                    if not header.startswith('@'):
                        continue
                    read_id = header[1:].split()[0]
                    fout.write(f">{read_id}\n{seq.strip()}\n")
                    n_reads += 1
                    if n_reads % 100000 == 0:
                        logging.info(f"    ... {n_reads:,} reads converted")
        logging.info(f"  Conversion complete: {n_reads:,} reads -> {output_fasta}")
        return True
    except Exception as e:
        logging.error(f"  Failed to convert reads to FASTA: {e}")
        return False


def filter_reads_by_length(reads_file: str,
                           output_fasta: str,
                           min_read_len: int = 10000) -> Tuple[bool, Optional[List[int]]]:
    """
    Pure Python length filter: retain reads >= min_read_len, output as FASTA.

    No minimap2 dependency. All reads meeting the length threshold are kept
    for subsequent BLAST analysis, preserving local alignment information
    (e.g. repeat-region depth spikes).

    Additionally collects the empirical read length distribution (all retained
    reads) as a list of integers, used downstream for geometric expectation
    tests (Test B: Junction Continuity).

    Args:
        reads_file:    Input reads path (FASTA/FASTQ, optionally gzipped).
        output_fasta:  Path to write the filtered reads (plain FASTA).
        min_read_len:  Minimum read length to retain (default 10000).

    Returns:
        Tuple of (success: bool, read_lengths: list of int or None on failure).
    """
    if not os.path.exists(reads_file):
        logging.error(f"  Reads file not found: {reads_file}")
        return False, None

    lower = reads_file.lower()
    is_gz = lower.endswith('.gz')
    name_wo_gz = lower[:-3] if is_gz else lower
    if name_wo_gz.endswith(('.fa', '.fasta')):
        fmt = 'fasta'
    elif name_wo_gz.endswith(('.fq', '.fastq')):
        fmt = 'fastq'
    else:
        logging.error(f"  Unrecognized reads extension: {reads_file}")
        return False, None

    opener = gzip.open if is_gz else open
    n_written = 0
    n_skipped = 0
    read_lengths: List[int] = []

    try:
        with opener(reads_file, 'rt') as fin, open(output_fasta, 'w') as fout:
            if fmt == 'fasta':
                current_id = None
                current_seq_parts: List[str] = []

                def _flush():
                    nonlocal n_written, n_skipped
                    if current_id is None:
                        return
                    seq = ''.join(current_seq_parts)
                    seq_len = len(seq)
                    if seq_len >= min_read_len:
                        fout.write(f">{current_id}\n{seq}\n")
                        read_lengths.append(seq_len)
                        n_written += 1
                    else:
                        n_skipped += 1

                for line in fin:
                    if line.startswith('>'):
                        _flush()
                        current_id = line[1:].split()[0]
                        current_seq_parts = []
                    else:
                        current_seq_parts.append(line.strip())
                _flush()
            else:  # fastq
                while True:
                    header = fin.readline()
                    if not header:
                        break
                    seq = fin.readline().strip()
                    plus = fin.readline()
                    qual = fin.readline()
                    if not (header and seq and plus and qual):
                        break
                    if not header.startswith('@'):
                        continue
                    seq_len = len(seq)
                    if seq_len >= min_read_len:
                        read_id = header[1:].split()[0]
                        fout.write(f">{read_id}\n{seq}\n")
                        read_lengths.append(seq_len)
                        n_written += 1
                    else:
                        n_skipped += 1

                    if n_written % 100000 == 0 and n_written > 0:
                        logging.info(f"    ... {n_written:,} reads retained so far")

    except Exception as e:
        logging.error(f"  Failed to filter reads by length: {e}")
        return False, None

    logging.info(
        f"  Length filter complete: {n_written:,} reads retained "
        f"(>= {min_read_len} bp), {n_skipped:,} skipped -> {output_fasta}"
    )
    if read_lengths:
        import numpy as np
        arr = np.array(read_lengths)
        logging.info(
            f"  Read length distribution: N={len(arr):,}, "
            f"median={int(np.median(arr)):,}, "
            f"mean={int(np.mean(arr)):,}, "
            f"min={int(arr.min()):,}, max={int(arr.max()):,}"
        )

    if n_written == 0:
        logging.warning("  No reads passed length filter; returning False")
        return False, None

    return True, read_lengths


def sample_sanity_check(read_lengths: List[int],
                        gfa_sequences: Dict[str, str],
                        min_expected_depth: float = 1.0,
                        min_coverage_fraction: float = 0.5) -> Tuple[bool, Dict[str, float]]:
    """
    Quick pre-flight check: do the reads have enough total bases to
    plausibly cover the assembly?

    Computes expected mean depth = total_read_bases / total_assembly_size.
    If expected depth < min_expected_depth, or total reads bases cover less than
    min_coverage_fraction of the assembly (assuming uniform coverage), the
    sample is flagged as a reads-assembly mismatch.

    Args:
        read_lengths:          List of retained read lengths.
        gfa_sequences:         Dict of {contig_id: sequence_str} from the GFA.
        min_expected_depth:    Minimum expected mean depth (default 1.0x).
        min_coverage_fraction: Not used for depth-only check; reserved.

    Returns:
        Tuple of (passed: bool, stats: dict with 'total_read_bases',
        'total_assembly_size', 'expected_mean_depth').
    """
    total_read_bases = sum(read_lengths) if read_lengths else 0
    total_assembly_size = sum(len(seq) for seq in gfa_sequences.values())

    if total_assembly_size == 0:
        logging.error("  Sanity check: assembly has zero total length")
        return False, {'total_read_bases': total_read_bases,
                       'total_assembly_size': 0,
                       'expected_mean_depth': 0.0}

    expected_mean_depth = total_read_bases / total_assembly_size

    stats = {
        'total_read_bases': total_read_bases,
        'total_assembly_size': total_assembly_size,
        'expected_mean_depth': expected_mean_depth,
    }

    if expected_mean_depth < min_expected_depth:
        logging.warning(
            f"  ⚠ SAMPLE SANITY CHECK FAILED: expected mean depth = "
            f"{expected_mean_depth:.2f}x (< {min_expected_depth}x). "
            f"Total read bases: {total_read_bases:,}, "
            f"Assembly size: {total_assembly_size:,} bp. "
            f"This indicates a severe reads-assembly mismatch. "
            f"Please verify: (1) reads file corresponds to this sample; "
            f"(2) assembly was built from these reads; "
            f"(3) species/taxon is correct."
        )
        return False, stats

    logging.info(
        f"  Sanity check PASSED: expected mean depth = "
        f"{expected_mean_depth:.1f}x "
        f"(reads: {total_read_bases:,} bp, assembly: {total_assembly_size:,} bp)"
    )
    return True, stats


def build_reads_blast_db(reads_fasta: str, db_prefix: str) -> bool:
    """
    Build a nucleotide BLAST database from a FASTA.

    Notes:
        - -parse_seqids is intentionally omitted: it is not required for the
          blastn search patterns used here (contig-vs-reads or bait-vs-reads)
          and can cause failures with PacBio-style read IDs that contain
          characters like '/' or spaces.
        - stderr is captured and logged to aid diagnosis of makeblastdb errors
          (e.g. disk-full or invalid sequence errors) that would otherwise be
          silently swallowed.

    Args:
        reads_fasta: Path to FASTA file (uncompressed).
        db_prefix:   Output database prefix (no extension).

    Returns:
        True on success, False otherwise.
    """
    try:
        result = subprocess.run(
            ['makeblastdb', '-in', reads_fasta, '-dbtype', 'nucl',
             '-out', db_prefix, '-blastdb_version', '5'],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.PIPE,
            check=True)
        if result.stderr:
            stderr_text = result.stderr.decode('utf-8', errors='replace').strip()
            if stderr_text:
                logging.debug(f"  makeblastdb stderr: {stderr_text}")
        # v5 DB writes .ndb; v4 DB writes .nhr — check both for compatibility
        return os.path.exists(f"{db_prefix}.ndb") or os.path.exists(f"{db_prefix}.nhr")
    except subprocess.CalledProcessError as e:
        stderr_text = e.stderr.decode('utf-8', errors='replace').strip() if e.stderr else ''
        logging.error(f"  makeblastdb failed (exit code {e.returncode})")
        if stderr_text:
            for line in stderr_text.splitlines()[:20]:
                logging.error(f"    makeblastdb: {line}")
        return False
    except FileNotFoundError:
        logging.error("  makeblastdb not found; please install BLAST+")
        return False


def get_read_lengths(reads_fasta: str) -> Dict[str, int]:
    """
    Scan a FASTA and return a {read_id: length} map.

    Args:
        reads_fasta: Path to FASTA.

    Returns:
        Dict mapping read identifier (first whitespace token after '>') to
        sequence length.
    """
    lengths: Dict[str, int] = {}
    current_id: Optional[str] = None
    current_len = 0
    try:
        with open(reads_fasta, 'r') as fh:
            for line in fh:
                if line.startswith('>'):
                    if current_id is not None:
                        lengths[current_id] = current_len
                    current_id = line[1:].split()[0]
                    current_len = 0
                else:
                    current_len += len(line.strip())
            if current_id is not None:
                lengths[current_id] = current_len
    except Exception as e:
        logging.error(f"  Failed to read FASTA lengths: {e}")
    return lengths


__all__ = [
    'convert_reads_to_fasta',
    'filter_reads_by_length',
    'sample_sanity_check',
    'build_reads_blast_db',
    'get_read_lengths',
]
