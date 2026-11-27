#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Path Utilities Module for MitoCart

This module contains shared utility functions used by both assess_path.py and reconstruct.py modules.
By extracting common functions here, we avoid code duplication while maintaining module independence.

Functions:
- extract_anchors(): Extract anchor sequences from node ends
- count_reads_by_anchor_coverage(): Count reads covering both anchor parts
- merge_continuous_alignments(): Merge fragmented BLAST alignments
- run_blast_alignment(): Wrapper for BLAST alignment operations

Architecture Decision: Sprint 3 - Module Architecture (Option A: Maintain dual-track system)
- assess_path.py: Uses J1/J2 dual bait validation (fast, diagnostic)
- reconstruct.py: Uses Full bait validation (strict, frequency quantification)
- path_utils.py: Shared low-level functions (this module)

Version: 1.0
Created: 2025-12-19
"""

import os
import subprocess
import logging
from collections import defaultdict
from typing import Tuple, Set, List, Dict, Optional


# ==============================================================================
# Anchor Extraction Functions
# ==============================================================================

def extract_anchors(sequence: str, anchor_size: int = 5000) -> Tuple[str, str]:
    """
    Extract anchor sequences from node ends (S8 Simplified Logic).
    
    Simplified Anchor Strategy (S8):
    - Short sequences (≤ anchor_size): Use full length for both head and tail
    - Long sequences (> anchor_size): Extract anchor_size from each end
    
    This ensures that junction positions are consistent and predictable,
    and that both anchor components have equal weight in validation.
    
    Args:
        sequence: Node sequence
        anchor_size: Anchor length in bp (default: 5000bp)
        
    Returns:
        tuple: (head_anchor, tail_anchor) - anchor sequences from both ends
        
    Example:
        >>> head, tail = extract_anchors("ATCGATCG" * 1000, anchor_size=5000)
        >>> len(head), len(tail)
        (5000, 5000)
    """
    seq_len = len(sequence)
    
    if seq_len <= anchor_size:
        # Short sequence: use full length for both anchors
        return sequence, sequence
    else:
        # Long sequence: extract anchor_size from each end
        head = sequence[:anchor_size]
        tail = sequence[-anchor_size:]
        return head, tail


# ==============================================================================
# BLAST Alignment Processing Functions
# ==============================================================================

def merge_continuous_alignments(alignments: List[Tuple[int, int, int, int]], 
                                max_query_gap: int = 50, 
                                max_subject_gap: int = 100) -> List[Tuple[int, int]]:
    """
    Merge continuous alignment fragments based on both query and subject continuity.
    
    S9.2 Core Logic: Ensures fragments are continuous on BOTH sequences
    - Query continuity: Adjacent fragments must have gap <= max_query_gap
    - Subject continuity: Adjacent fragments must have gap <= max_subject_gap
    - Handles both forward and reverse strand alignments on subject
    
    Args:
        alignments: List of (qstart, qend, sstart, send) tuples, sorted by qstart
        max_query_gap: Maximum allowed gap on query sequence (default: 50bp)
        max_subject_gap: Maximum allowed gap on subject sequence (default: 100bp)
        
    Returns:
        List of merged (qstart, qend) intervals on query sequence
        
    Example:
        >>> aligns = [(1, 989, 4602, 3614), (981, 3984, 4600, 7603)]
        >>> merge_continuous_alignments(aligns)
        [(1, 3984)]
    """
    if not alignments:
        return []
    
    merged = []
    current_qstart, current_qend, current_sstart, current_send = alignments[0]
    
    for i in range(1, len(alignments)):
        next_qstart, next_qend, next_sstart, next_send = alignments[i]
        
        # Check query continuity
        query_gap = next_qstart - current_qend
        
        # Check subject continuity (handle both strands)
        # Normalize subject coordinates to always be min -> max
        current_subject_min = min(current_sstart, current_send)
        current_subject_max = max(current_sstart, current_send)
        next_subject_min = min(next_sstart, next_send)
        next_subject_max = max(next_sstart, next_send)
        
        # Calculate gap on subject (can be negative if overlapping)
        subject_gap = next_subject_min - current_subject_max
        
        # Merge if both query and subject are continuous
        if query_gap <= max_query_gap and abs(subject_gap) <= max_subject_gap:
            # Extend current interval
            current_qend = max(current_qend, next_qend)
            current_sstart = min(current_subject_min, next_subject_min)
            current_send = max(current_subject_max, next_subject_max)
        else:
            # Save current interval and start a new one
            merged.append((current_qstart, current_qend))
            current_qstart, current_qend, current_sstart, current_send = next_qstart, next_qend, next_sstart, next_send
    
    # Add the last interval
    merged.append((current_qstart, current_qend))
    
    return merged


def count_reads_by_anchor_coverage(blast_file: str, 
                                   part1_len: int, 
                                   part2_len: int, 
                                   min_identity: float = 95.0, 
                                   min_coverage: float = 0.9) -> Set[str]:
    """
    Count reads based on high-quality coverage of BOTH anchor parts (S9.2 Logic).
    
    S9.2 Enhancement: Intelligently merge fragmented alignments from the same read
    - Collects all high-identity alignments per read
    - Validates continuity on BOTH query (bait) and subject (read) sequences
    - Merges continuous fragments before calculating coverage
    - Ensures biological correctness by rejecting non-continuous alignments
    
    This approach solves the critical issue where BLAST fragments a single read's
    alignment into multiple records, causing the old logic to incorrectly reject
    valid junction-spanning reads.
    
    Args:
        blast_file: Path to BLAST tabular output file
        part1_len: Length of the first anchor component (e.g., U_tail or H_tail)
        part2_len: Length of the second anchor component (e.g., H_head or D_head)
        min_identity: Minimum identity threshold (%, default: 95.0)
        min_coverage: Minimum coverage required for EACH anchor (default: 0.9 = 90%)

    Returns:
        Set of read IDs that satisfy the criteria
        
    Example:
        >>> valid_reads = count_reads_by_anchor_coverage("blast.tsv", 5000, 5000)
        >>> len(valid_reads)
        42
    """
    if not (part1_len > 0 and part2_len > 0):
        return set()
    
    # Step 1: Collect all high-identity alignments per read
    read_alignments = defaultdict(list)
    
    try:
        with open(blast_file, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                    
                fields = line.strip().split('\t')
                if len(fields) < 10:
                    continue

                read_name = fields[1]
                pident = float(fields[2])
                qstart = int(fields[4]) - 1  # 0-based
                qend = int(fields[5]) - 1
                sstart = int(fields[6])
                send = int(fields[7])

                # Filter 1: High Identity (S9.2: default 95%)
                if pident < min_identity:
                    continue
                
                # Store alignment: (qstart, qend, sstart, send)
                read_alignments[read_name].append((qstart, qend, sstart, send))
    
    except Exception as e:
        logging.warning(f"      Error reading BLAST file {blast_file}: {e}")
        return set()
    
    # Step 2-4: Process each read's alignments
    valid_reads = set()
    
    for read_name, alignments in read_alignments.items():
        # Sort by query start position
        alignments.sort(key=lambda x: x[0])
        
        # Merge continuous fragments (S9.2 Core: dual continuity validation)
        merged_intervals = merge_continuous_alignments(alignments)
        
        # Calculate total coverage on Part1 and Part2
        part1_start = 0
        part1_end = part1_len
        part2_start = part1_len
        part2_end = part1_len + part2_len
        
        part1_covered = 0
        part2_covered = 0
        
        for qstart, qend in merged_intervals:
            # Overlap with Part1 (e.g., U_tail or H_tail)
            overlap1_start = max(qstart, part1_start)
            overlap1_end = min(qend, part1_end)
            part1_covered += max(0, overlap1_end - overlap1_start)
            
            # Overlap with Part2 (e.g., H_head or D_head)
            overlap2_start = max(qstart, part2_start)
            overlap2_end = min(qend, part2_end)
            part2_covered += max(0, overlap2_end - overlap2_start)
        
        # Calculate coverage ratios
        coverage1 = part1_covered / part1_len if part1_len > 0 else 0.0
        coverage2 = part2_covered / part2_len if part2_len > 0 else 0.0
        
        # Both anchors must be well-covered
        if coverage1 >= min_coverage and coverage2 >= min_coverage:
            valid_reads.add(read_name)
    
    return valid_reads


# ==============================================================================
# BLAST Execution Wrapper Functions
# ==============================================================================

def run_blast_alignment(query_fasta: str,
                       database: str,
                       output_file: str,
                       evalue: str = "1e-6",
                       word_size: int = 11,
                       num_threads: int = 4,
                       outfmt: str = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore") -> bool:
    """
    Run BLAST alignment with standardized parameters.
    
    This wrapper function encapsulates common BLAST execution logic used by both
    assess_path.py and reconstruct.py modules, ensuring consistent behavior.
    
    Args:
        query_fasta: Path to query FASTA file
        database: Path to BLAST database
        output_file: Path to output file
        evalue: E-value threshold (default: "1e-6")
        word_size: Word size for BLAST (default: 11)
        num_threads: Number of threads (default: 4)
        outfmt: Output format string (default: tabular with 10 fields)
        
    Returns:
        bool: True if successful, False otherwise
        
    Example:
        >>> success = run_blast_alignment("query.fa", "reads_db", "output.tsv")
        >>> success
        True
    """
    blast_cmd = [
        'blastn', '-task', 'blastn',
        '-query', query_fasta,
        '-db', database,
        '-out', output_file,
        '-outfmt', outfmt,
        '-word_size', str(word_size),
        '-evalue', evalue,
        '-num_threads', str(num_threads)
    ]
    
    try:
        subprocess.run(blast_cmd, 
                      stdout=subprocess.DEVNULL, 
                      stderr=subprocess.DEVNULL, 
                      check=True)
        
        # Check if output file was created and has content
        if os.path.exists(output_file) and os.path.getsize(output_file) > 0:
            return True
        else:
            logging.warning(f"BLAST produced no results for {query_fasta}")
            return False
            
    except subprocess.CalledProcessError as e:
        logging.error(f"BLAST execution failed: {e}")
        return False
    except Exception as e:
        logging.error(f"Unexpected error during BLAST: {e}")
        return False


def create_blast_database(fasta_file: str, 
                         output_db: str, 
                         dbtype: str = "nucl") -> bool:
    """
    Create BLAST database from FASTA file.
    
    Args:
        fasta_file: Path to input FASTA file
        output_db: Path to output database (without extension)
        dbtype: Database type ('nucl' or 'prot', default: 'nucl')
        
    Returns:
        bool: True if successful, False otherwise
        
    Example:
        >>> create_blast_database("reads.fasta", "reads_db")
        True
    """
    makeblastdb_cmd = [
        'makeblastdb',
        '-in', fasta_file,
        '-dbtype', dbtype,
        '-out', output_db
    ]
    
    try:
        subprocess.run(makeblastdb_cmd, 
                      stdout=subprocess.DEVNULL, 
                      stderr=subprocess.DEVNULL, 
                      check=True)
        
        # Check if database files were created
        if os.path.exists(f"{output_db}.nhr"):
            return True
        else:
            logging.error(f"BLAST database creation failed: no .nhr file found")
            return False
            
    except subprocess.CalledProcessError as e:
        logging.error(f"makeblastdb execution failed: {e}")
        return False
    except Exception as e:
        logging.error(f"Unexpected error during makeblastdb: {e}")
        return False


# ==============================================================================
# Module Information
# ==============================================================================

__all__ = [
    'extract_anchors',
    'merge_continuous_alignments',
    'count_reads_by_anchor_coverage',
    'run_blast_alignment',
    'create_blast_database'
]

__version__ = '1.0.0'
__author__ = 'MitoCart Development Team'
__date__ = '2025-12-19'

