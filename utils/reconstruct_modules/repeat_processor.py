#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Repeat Processor Module - Phase 1-5 Complete Pipeline
Sprint 5 Architecture (5+1 Modular Design) - Physical Migration Version

Complete physical migration from reconstruct.py, all functions copied verbatim without any modification.

Phases:
    Phase 1: GFA Loading & Topology Analysis
    Phase 2: BLAST Self-Alignment & HSP Block Identification  
    Phase 3: Repeat Unit Clustering (Sprint 6 Fix v12: RU Clustering)
    Phase 4: Node Annotation (without splitting)
    Phase 5: Atomic Path Generation

Version: 2.0 (Sprint 5 - Complete Physical Migration)
Created: 2025-12-25
"""

import os
import sys
import json
import logging
import tempfile
import shutil
import csv
import re
import subprocess
from typing import Dict, List, Tuple, Set, Optional
from collections import defaultdict, Counter

try:
    import networkx as nx
    HAS_NETWORKX = True
except ImportError:
    HAS_NETWORKX = False
    logging.warning("NetworkX not installed. Repeat clustering will not be available.")

# Import from common module
from ..common import (
    parse_gfa,
    identify_orphan_nodes,
    filter_orphan_nodes,
    run_command,
    reverse_complement,
    validate_file_exists
)

# Import core data structures from graph_core
from .graph_core import (
    OrientedSegment, 
    OrientedRegion, 
    reverse_orient, 
    flip_orient,
    natural_sort_key
)

# natural_sort_key is imported from graph_core (single canonical definition)


## phase 1

def save_phase1_paths(existing_paths, output_file):
    """
    Save Phase 1 extracted existing paths to TSV file
    
    Call timing: After Phase 1 path extraction completes
    Format: Similar to assess path's path_support.tsv
    
    Args:
        existing_paths: List of existing paths
        output_file: Output file path
    """
    try:
        with open(output_file, 'w') as f:
            f.write("# Phase 1: Existing Paths from Original GFA\n")
            f.write("# Format: Similar to assess path's path_support.tsv\n")
            f.write("PathID\tUpstream\tUpstreamOrient\tHub\tHubOrient\tDownstream\tDownstreamOrient\n")
            for path in existing_paths:
                f.write(f"{path['path_id']}\t"
                        f"{path['nodes'][0]}\t{path['orients'][0]}\t"
                        f"{path['nodes'][1]}\t{path['orients'][1]}\t"
                        f"{path['nodes'][2]}\t{path['orients'][2]}\n")
        logging.info(f"  📄 Phase 1 paths saved: {output_file}")
        return True
    except Exception as e:
        logging.error(f"  ❌ Failed to save Phase 1 paths: {e}")
        return False


def extract_existing_paths_from_gfa(gfa_links: List[Tuple],
                                   gfa_sequences: Dict[str, str]) -> List[Dict]:
    """
    Extract existing paths from original GFA Links.
    
    🔑 Key Logic (aligned with assess path module):
    - Only generate paths for Hub nodes (degree > 2)
    - Hub orientation is always '+' to eliminate reverse-complement redundancy
    - Use symmetric link set to correctly identify upstream/downstream neighbors
    - Path ID format: path_{U}_{oU}_{H}_+_{D}_{oD}
    
    This ensures consistency with assess path's generate_hub_paths() function.
    
    Args:
        gfa_links: List of GFA link tuples (from_node, from_orient, to_node, to_orient, overlap)
        gfa_sequences: Dictionary of node sequences
    
    Returns:
        List of existing paths, each containing:
        - path_id: Path identifier
        - nodes: Node list [U, H, D]
        - orients: Direction list [u_orient, h_orient, d_orient]
        - sequences: Sequence list
    """
    from collections import defaultdict
    
    def rev_orient(orient):
        """Reverse orientation"""
        return '-' if orient == '+' else '+'
    
    # Step 1: Identify Hub nodes (degree > 2)
    node_degrees = defaultdict(int)
    for link in gfa_links:
        from_node = link[0]
        to_node = link[2]
        node_degrees[from_node] += 1
        node_degrees[to_node] += 1
    
    hub_nodes = {node for node, degree in node_degrees.items() if degree > 2}
    
    # Step 2: Create a complete, symmetric set of all links
    all_links = set()
    for link in gfa_links:
        a, oa, b, ob = link[0], link[1], link[2], link[3]
        all_links.add((a, oa, b, ob))
        # Add reverse link
        all_links.add((b, rev_orient(ob), a, rev_orient(oa)))
    
    # Step 3: Generate paths for each Hub node
    existing_paths = []
    for hub_node in hub_nodes:
        # Identify upstream and downstream neighbors for both hub orientations
        upstream_neighbors = {'+': [], '-': []}
        downstream_neighbors = {'+': [], '-': []}
        
        for a, oa, b, ob in all_links:
            # A -> H(ob) is an incoming connection to H
            if b == hub_node:
                upstream_neighbors[ob].append({'node': a, 'orient': oa})
            # H(oa) -> B is an outgoing connection from H
            if a == hub_node:
                downstream_neighbors[oa].append({'node': b, 'orient': ob})
        
        # Step 4: Generate paths only for hub_orient = '+' (to avoid redundancy)
        hub_orient = '+'
        upstreams = upstream_neighbors.get(hub_orient, [])
        downstreams = downstream_neighbors.get(hub_orient, [])
        
        for up in upstreams:
            for down in downstreams:
                # Avoid trivial paths where a node immediately loops back on itself
                if up['node'] == down['node']:
                    continue
                
                path_id = f"path_{up['node']}_{up['orient']}_{hub_node}_{hub_orient}_{down['node']}_{down['orient']}"
                
                path = {
                    'path_id': path_id,
                    'nodes': [up['node'], hub_node, down['node']],
                    'orients': [up['orient'], hub_orient, down['orient']],
                    'sequences': [
                        gfa_sequences.get(up['node'], ''),
                        gfa_sequences.get(hub_node, ''),
                        gfa_sequences.get(down['node'], '')
                    ]
                }
                existing_paths.append(path)
    
    return existing_paths

def build_adjacency_list(gfa_links: List[Tuple]) -> Dict:
    """
    Build adjacency list from GFA links (Legacy format for backward compatibility).
    
    Returns:
        adjacency: {
            'in': {node_id: [{'node': upstream_node, 'from_orient': '+', 'to_orient': '+'}]},
            'out': {node_id: [{'node': downstream_node, 'from_orient': '+', 'to_orient': '+'}]}
        }
    """
    from collections import defaultdict
    
    adjacency = {'in': defaultdict(list), 'out': defaultdict(list)}
    
    for link in gfa_links:
        from_node = link[0]
        from_orient = link[1]
        to_node = link[2]
        to_orient = link[3]
        
        adjacency['out'][from_node].append({
            'node': to_node,
            'from_orient': from_orient,
            'to_orient': to_orient
        })
        adjacency['in'][to_node].append({
            'node': from_node,
            'from_orient': from_orient,
            'to_orient': to_orient
        })
    
    return adjacency


def build_oriented_adjacency_list(gfa_links: List[Tuple]) -> Dict:
    """
    Build orientation-aware adjacency list using OrientedSegment objects (V5).
    
    This function automatically handles reverse complement connections, eliminating
    the need for manual direction flipping in downstream code.
    
    For each GFA link A(orient_A) -> B(orient_B), it creates:
    1. Forward connection: OrientedSegment(A, orient_A) -> OrientedSegment(B, orient_B)
    2. Reverse connection: OrientedSegment(B, -orient_B) -> OrientedSegment(A, -orient_A)
    
    Args:
        gfa_links: List of GFA link tuples (from_node, from_orient, to_node, to_orient)
    
    Returns:
        adjacency: {
            'in': {OrientedSegment: [OrientedSegment, ...]},   # Upstream neighbors
            'out': {OrientedSegment: [OrientedSegment, ...]}   # Downstream neighbors
        }
    
    Example:
        >>> links = [('edge_4', '+', 'edge_5', '-')]
        >>> adj = build_oriented_adjacency_list(links)
        >>> seg = OrientedSegment('edge_4', '+')
        >>> print(adj['out'][seg])  # [OrientedSegment('edge_5', '-')]
        >>> rc_seg = seg.rc()  # OrientedSegment('edge_4', '-')
        >>> print(adj['in'][rc_seg])  # [OrientedSegment('edge_5', '+')]
    """
    from collections import defaultdict
    
    adjacency = {'in': defaultdict(list), 'out': defaultdict(list)}
    
    for link in gfa_links:
        from_node = link[0]
        from_orient = link[1]
        to_node = link[2]
        to_orient = link[3]
        
        # Create OrientedSegment objects
        from_seg = OrientedSegment(from_node, from_orient)
        to_seg = OrientedSegment(to_node, to_orient)
        
        # Add forward connections
        adjacency['out'][from_seg].append(to_seg)
        adjacency['in'][to_seg].append(from_seg)
        
        # --- Automatically add reverse complement connections ---
        # The reverse path is: to_seg.rc() -> from_seg.rc()
        adjacency['out'][to_seg.rc()].append(from_seg.rc())
        adjacency['in'][from_seg.rc()].append(to_seg.rc())
    
    return adjacency

## phase 2 function
def save_blast_results(blast_hits, output_file, include_all=False, is_hsp_blocks=False, is_deduplicated=False):
    """
    Save BLAST self-alignment results to TSV file
    
    Call timing: After Phase 2 BLAST self-alignment completes
    
    Args:
        blast_hits: List of BLAST hits
        output_file: Output file path
        include_all: Whether to include all hits (True) or only filtered hits (False)
        is_hsp_blocks: Whether HSP blocks (True) or single HSPs (False)
        is_deduplicated: Whether deduplicated results (True) or before deduplication (False)
    """
    try:
        with open(output_file, 'w') as f:
            f.write("# BLAST Self-Alignment Results\n")
            if include_all:
                f.write("# All raw BLAST hits (before filtering)\n")
            elif is_deduplicated:
                f.write("# Deduplicated BLAST hits (after removing symmetric pairs)\n")
            elif is_hsp_blocks:
                f.write("# HSP blocks (merged continuous HSPs with gap <= 10bp)\n")
            else:
                f.write("# Filtered BLAST hits (after identity and length thresholds)\n")
            
            # Add different columns based on whether HSP blocks or deduplicated
            if is_hsp_blocks:
                f.write("# Query\tTarget\tIdentity\tLength\tQstart\tQend\tTstart\tTend\tStrand\t"
                       "E-value\tBitscore\tQuery_in_Hub\tTarget_in_Hub\tHSP_Count\tBlock_Type\n")
            elif is_deduplicated:
                f.write("# Query\tTarget\tIdentity\tLength\tQstart\tQend\tTstart\tTend\tStrand\t"
                       "E-value\tBitscore\tQuery_in_Hub\tTarget_in_Hub\tSymmetric_Pair_Status\n")
            else:
                f.write("# Query\tTarget\tIdentity\tLength\tQstart\tQend\tTstart\tTend\tStrand\t"
                       "E-value\tBitscore\tQuery_in_Hub\tTarget_in_Hub\n")
            
            for hit in blast_hits:
                base_info = (f"{hit['query_node']}\t{hit['target_node']}\t"
                        f"{hit['identity']:.4f}\t{hit['align_length']}\t"
                        f"{hit['query_start']}\t{hit['query_end']}\t"
                        f"{hit['target_start']}\t{hit['target_end']}\t"
                        f"{hit.get('target_strand', '+')}\t"
                        f"{hit.get('evalue', 'N/A')}\t"
                        f"{hit.get('bitscore', 'N/A')}\t"
                        f"{'Yes' if hit.get('query_in_existing_hub', False) else 'No'}\t"
                           f"{'Yes' if hit.get('target_in_existing_hub', False) else 'No'}")
                
                if is_hsp_blocks:
                    hsp_count = hit.get('hsp_count', 1)
                    block_type = "merged_block" if hsp_count > 1 else "single_hsp"
                    f.write(f"{base_info}\t{hsp_count}\t{block_type}\n")
                elif is_deduplicated:
                    symmetric_status = hit.get('symmetric_pair_status', 'kept')
                    f.write(f"{base_info}\t{symmetric_status}\n")
                else:
                    f.write(f"{base_info}\n")
        
        logging.info(f"  📄 {'Deduplicated' if is_deduplicated else 'HSP blocks' if is_hsp_blocks else 'BLAST'} results saved: {output_file}")
        return True
    except Exception as e:
        logging.error(f"  ❌ Failed to save BLAST results: {e}")
        return False

def run_blast_self_alignment(gfa_sequences: Dict[str, str],
                            work_dir: str,
                            threads: int = 4,
                            identity_threshold: float = 0.98,
                            min_repeat_len: int = 100,
                            word_size: int = 11,
                            existing_hub_nodes: set = None) -> List[Dict]:
    """
    Run BLAST self-alignment to identify repeat regions.
    
    🆕 Enhanced with:
    - Full command line logging for transparency
    - Detailed summary statistics
    - Hub node association analysis
    - Alignment with assess path module parameters
    
    Args:
        gfa_sequences: Dictionary of node sequences
        work_dir: Working directory for temporary files
        threads: Number of threads for BLAST
        identity_threshold: Minimum identity threshold (default 0.98)
        min_repeat_len: Minimum repeat length (default 100bp)
        word_size: BLAST word size (default 11, NCBI blastn standard)
        existing_hub_nodes: Set of existing Hub node IDs
    
    Returns:
        List of BLAST hit dictionaries
    """
    logging.info(f"\n🔬 Phase 2: Running BLAST self-alignment...")
    
    # Create FASTA file from GFA sequences
    nodes_fasta = os.path.join(work_dir, "graph_nodes.fasta")
    with open(nodes_fasta, 'w') as f:
        for node_id, seq in gfa_sequences.items():
            f.write(f">{node_id}\n{seq}\n")
    
    logging.info(f"  ✓ Created FASTA: {len(gfa_sequences)} nodes")
    
    # Create BLAST database
    db_path = os.path.join(work_dir, "graph_nodes_db")
    blast_db_cmd = ["makeblastdb", "-in", nodes_fasta, "-dbtype", "nucl", "-out", db_path]
    
    # 🆕 Log makeblastdb command
    logging.info(f"\n  📋 Creating BLAST database...")
    logging.info(f"  Command: {' '.join(blast_db_cmd)}")
    
    result = run_command(blast_db_cmd)
    if not result:
        logging.error("  ✗ Failed to create BLAST database")
        return []
    
    logging.info(f"  ✓ BLAST database created: {db_path}")
    
    # Run BLAST alignment
    blast_output = os.path.join(work_dir, "nodes_self_alignment.blast")
    blast_cmd = [
        "blastn",
        "-task", "blastn",
        "-query", nodes_fasta,
        "-db", db_path,
        "-out", blast_output,
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore sstrand",
        "-num_threads", str(threads),
        "-word_size", str(word_size),
        "-evalue", "1e-6",
        "-max_target_seqs", "10000",
        "-dust", "no",
    ]
    
    logging.info(f"\n  📋 Running BLAST self-alignment...")
    logging.info(f"  Command: {' '.join(blast_cmd)}")
    logging.info(f"  Parameters:")
    logging.info(f"    - Task: blastn (traditional, non-megablast)")
    logging.info(f"    - Word size: {word_size}")
    logging.info(f"    - E-value: 1e-6")
    logging.info(f"    - max_hsps: not set (BLAST default, all HSPs reported per hit)")
    logging.info(f"    - max_target_seqs: 10000")
    logging.info(f"    - dust: no (low-complexity filter off)")
    logging.info(f"    - Threads: {threads}")
    logging.info(f"    - Identity threshold: {identity_threshold:.2%}")
    logging.info(f"    - Min repeat length: {min_repeat_len}bp")
    
    result = run_command(blast_cmd)
    if not result:
        logging.error("  ✗ Failed to run BLAST alignment")
        return []
    
    logging.info(f"  ✓ BLAST alignment complete")
    logging.info(f"  ✓ Raw output saved: {blast_output}")
    
    # Parse BLAST results
    blast_hits = []  # Filtered hits (for downstream processing)
    all_raw_hits = []  # All raw hits (for saving to file)
    filtered_hits_count = 0
    
    with open(blast_output, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 12:
                continue
            
            q_name = parts[0]
            t_name = parts[1]
            identity = float(parts[2]) / 100.0
            align_len = int(parts[3])
            q_start = int(parts[6]) - 1  # Convert to 0-based
            q_end = int(parts[7])
            t_start_raw = int(parts[8])
            t_end_raw = int(parts[9])
            evalue = float(parts[10])
            bitscore = float(parts[11])
            
            # 🔑 V7 FIX: Get strand from BLAST output and keep coordinate-strand binding
            # sstrand values: "plus" or "minus"
            if len(parts) >= 13:
                sstrand = parts[12]
                strand = '+' if sstrand == 'plus' else '-'
            else:
                # Fallback: infer from coordinate order (less reliable)
                strand = '+' if t_start_raw < t_end_raw else '-'
            
            # 🆕 V7 FIX: Keep coordinates in forward strand reference frame
            # BLAST always reports coordinates on the forward strand, regardless of sstrand
            # We preserve this convention: all coordinates are on the + strand
            t_start = min(t_start_raw, t_end_raw) - 1  # Convert to 0-based
            t_end = max(t_start_raw, t_end_raw)
            
            # 🔑 V7 KEY: strand indicates the relationship, coordinates stay in + frame
            
            # Skip exact self-matches
            if q_name == t_name and q_start == t_start and q_end == t_end:
                continue
            
            # 🆕 Analyze Hub node association (for all hits)
            q_in_hub = q_name in existing_hub_nodes if existing_hub_nodes else False
            t_in_hub = t_name in existing_hub_nodes if existing_hub_nodes else False
            
            # 🆕 Save all raw hits (for file output)
            all_raw_hits.append({
                'query_node': q_name,
                'query_start': q_start,
                'query_end': q_end,
                'target_node': t_name,
                'target_start': t_start,
                'target_end': t_end,
                'target_strand': strand,
                'identity': identity,
                'align_length': align_len,
                'evalue': evalue,
                'bitscore': bitscore,
                'query_in_existing_hub': q_in_hub,
                'target_in_existing_hub': t_in_hub
            })
            
            # Filter by thresholds (for downstream processing)
            if identity >= identity_threshold and align_len >= min_repeat_len:
                filtered_hits_count += 1
                
                blast_hits.append({
                    'query_node': q_name,
                    'query_start': q_start,
                    'query_end': q_end,
                    'target_node': t_name,
                    'target_start': t_start,
                    'target_end': t_end,
                    'target_strand': strand,
                    'identity': identity,
                    'align_length': align_len,
                    'evalue': evalue,
                    'bitscore': bitscore,
                    'query_in_existing_hub': q_in_hub,
                    'target_in_existing_hub': t_in_hub
                })
    
    # 🆕 Generate summary statistics (simplified logging)
    logging.info(f"\n  📊 BLAST Results Summary:")
    logging.info(f"  ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")
    logging.info(f"  Total raw hits: {len(all_raw_hits)}")
    logging.info(f"  Filtered hits (identity >= {identity_threshold:.2%}, length >= {min_repeat_len}bp): {filtered_hits_count}")
    logging.info(f"  Qualified repeat pairs: {len(blast_hits)}")
    
    if blast_hits:
        # 🆕 Hub association statistics
        pairs_with_existing_hub = sum(1 for hit in blast_hits if hit['query_in_existing_hub'] or hit['target_in_existing_hub'])
        pairs_potential_new_hub = len(blast_hits) - pairs_with_existing_hub
        
        logging.info(f"\n  📊 Hub Association Analysis:")
        logging.info(f"  ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")
        logging.info(f"  Pairs involving existing Hub nodes: {pairs_with_existing_hub}")
        logging.info(f"  Pairs forming potential new Hubs: {pairs_potential_new_hub}")
        
        # 🆕 Length and identity statistics
        lengths = [hit['align_length'] for hit in blast_hits]
        identities = [hit['identity'] for hit in blast_hits]
        
        logging.info(f"\n  📈 Alignment Statistics:")
        logging.info(f"  ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")
        logging.info(f"  Length range: {min(lengths)}bp - {max(lengths)}bp (avg: {sum(lengths)/len(lengths):.0f}bp)")
        logging.info(f"  Identity range: {min(identities):.2%} - {max(identities):.2%} (avg: {sum(identities)/len(identities):.2%})")
    else:
        logging.warning(f"\n  ⚠️  No qualified repeat pairs found!")
        logging.warning(f"  Possible reasons:")
        logging.warning(f"    - Identity threshold too high ({identity_threshold:.2%})")
        logging.warning(f"    - Min repeat length too long ({min_repeat_len}bp)")
        logging.warning(f"    - No significant repeats in the graph")
    
    logging.info(f"  ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")
    logging.info(f"  ✓ BLAST self-alignment: {len(blast_hits)} hits found")
    
    # 🆕 Return both filtered hits (for processing) and all raw hits (for saving)
    return blast_hits, all_raw_hits

def calculate_overlap_ratio(start1: int, end1: int, start2: int, end2: int) -> float:
    """
    Calculate overlap ratio between two intervals
    
    Args:
        start1, end1: First interval
        start2, end2: Second interval
    
    Returns:
        Overlap ratio (0.0 to 1.0), relative to the shorter interval length
    """
    # Calculate overlap interval
    overlap_start = max(start1, start2)
    overlap_end = min(end1, end2)
    
    if overlap_start >= overlap_end:
        return 0.0
    
    overlap_length = overlap_end - overlap_start
    
    # Calculate lengths of both intervals
    len1 = end1 - start1
    len2 = end2 - start2
    
    # Return overlap ratio relative to shorter interval
    min_length = min(len1, len2)
    return overlap_length / min_length if min_length > 0 else 0.0


def is_relaxed_symmetric_pair(hit1: Dict, hit2: Dict, overlap_threshold: float = 0.9) -> bool:
    """
    Determine if two hits are a relaxed symmetric pair
    
    Allow slight coordinate differences, but require high overlap (default >=90%)
    
    Args:
        hit1, hit2: Two BLAST hits
        overlap_threshold: Overlap threshold (0.0-1.0)
    
    Returns:
        True if symmetric pair, False otherwise
    """
    # Basic condition: Query and Target swapped
    if hit1['query_node'] != hit2['target_node']:
        return False
    if hit1['target_node'] != hit2['query_node']:
        return False
    
    # Calculate Query interval overlap (hit1's query vs hit2's target)
    q_overlap = calculate_overlap_ratio(
        hit1['query_start'], hit1['query_end'],
        hit2['target_start'], hit2['target_end']
    )
    
    # Calculate Target interval overlap (hit1's target vs hit2's query)
    t_overlap = calculate_overlap_ratio(
        hit1['target_start'], hit1['target_end'],
        hit2['query_start'], hit2['query_end']
    )
    
    # Require high overlap in both directions
    return q_overlap >= overlap_threshold and t_overlap >= overlap_threshold


def deduplicate_blast_hits(blast_hits: List[Dict]) -> List[Dict]:
    """
    Deduplicate BLAST alignment results, including two types of redundancy:
    1. Position overlapping intervals: keep only best alignment (similarity × length maximum)
    2. Symmetric duplicate pairs: edge_1→edge_4 and edge_4→edge_1 keep only one
    
    Algorithm idea (reference bedtools merge):
    1. Group by (query_node, target_node) pair
    2. Sort hits by query_start for each pair
    3. Identify overlapping intervals (🔧 S2.10.3 fix: check both Query and Target interval overlap)
    4. For overlapping intervals, select best hit (similarity × length maximum)
    5. Remove symmetric duplicate pairs (query-target swapped hits)
    
    🔧 S2.10.3 fix: Add Target interval overlap check
    - Before fix: Only check Query interval overlap to consider redundant
    - After fix: Must have both Query and Target intervals overlap to consider redundant
    - Reason: Query overlap but Target non-overlap indicates different repeat regions
    
    Example:
    edge_12[22083:22533] → edge_16[8644:9094]   (450bp)
    edge_12[22451:22533] → edge_16[51849:51931] (82bp)
    
    Query overlap: [22083:22533] ∩ [22451:22533] ✓
    Target non-overlap: [8644:9094] ∩ [51849:51931] = ∅ ✓
    → Do not deduplicate, keep both HSPs ✓
    
    Args:
        blast_hits: List of original BLAST alignment results
    
    Returns:
        List of deduplicated BLAST alignment results
    """
    if not blast_hits:
        return []
    
    logging.info(f"\n  🔧 Deduplicating BLAST hits...")
    logging.info(f"  Original hits: {len(blast_hits)}")
    
    # Step 1: Group by (query_node, target_node) pair
    from collections import defaultdict
    hits_by_pair = defaultdict(list)
    for hit in blast_hits:
        pair_key = (hit['query_node'], hit['target_node'])
        hits_by_pair[pair_key].append(hit)
    
    # Step 2: Deduplicate each (query, target) pair (handle position overlap)
    deduplicated_hits = []
    total_overlap_removed = 0
    
    for (query_node, target_node), hits in hits_by_pair.items():
        # Sort by query_start
        hits_sorted = sorted(hits, key=lambda x: x['query_start'])
        
        # Step 3: Identify and process overlapping intervals
        kept_hits = []
        i = 0
        while i < len(hits_sorted):
            current_hit = hits_sorted[i]
            current_start = current_hit['query_start']
            current_end = current_hit['query_end']
            
            # Collect all hits overlapping with current_hit
            overlapping_hits = [current_hit]
            j = i + 1
            while j < len(hits_sorted):
                next_hit = hits_sorted[j]
                next_start = next_hit['query_start']
                next_end = next_hit['query_end']
                
                # 🔧 S2.10.3 fix: Check if Query and Target both overlap
                # Only when both intervals overlap, consider as redundant information
                query_overlap = next_start < current_end
                
                if query_overlap:
                    # Check if Target interval also overlaps
                    current_target_start = current_hit['target_start']
                    current_target_end = current_hit['target_end']
                    next_target_start = next_hit['target_start']
                    next_target_end = next_hit['target_end']
                    
                    # Target interval overlap judgment (consider positive and negative strands)
                    target_overlap = False
                    if current_target_start < current_target_end and next_target_start < next_target_end:
                        # Both are positive strand
                        target_overlap = (next_target_start < current_target_end and 
                                        current_target_start < next_target_end)
                    elif current_target_start > current_target_end and next_target_start > next_target_end:
                        # Both are negative strand
                        target_overlap = (next_target_end < current_target_start and 
                                        current_target_end < next_target_start)
                    # If one positive and one negative strand, cannot overlap
                    
                    # Only when both Query and Target overlap, consider as redundant
                    if target_overlap:
                        overlapping_hits.append(next_hit)
                        # Update current_end to maximum end
                        current_end = max(current_end, next_end)
                        j += 1
                    else:
                        # Query overlaps but Target does not, indicates different repeat regions, do not deduplicate
                        # 🔧 S2.10.3 fix: This hit cannot be lost, needs to be processed as new block
                        break
                else:
                    break
            
            # Step 4: Select best from overlapping hits
            if len(overlapping_hits) > 1:
                # Use "similarity × alignment length" as scoring criterion
                best_hit = max(overlapping_hits, 
                              key=lambda x: x['identity'] * x['align_length'])
                kept_hits.append(best_hit)
                total_overlap_removed += len(overlapping_hits) - 1
                
                # Calculate best hit score
                best_score = best_hit['identity'] * best_hit['align_length']
                logging.debug(f"    ({query_node}, {target_node}): {len(overlapping_hits)} overlapping hits → kept best "
                            f"(identity={best_hit['identity']:.2%}, length={best_hit['align_length']}bp, "
                            f"score={best_score:.1f})")
            else:
                # No overlap, keep directly
                kept_hits.append(current_hit)
            
            # Move to next non-overlapping interval
            i = j if j > i + 1 else i + 1
        
        deduplicated_hits.extend(kept_hits)
    
    logging.info(f"  ✓ After overlap removal: {len(deduplicated_hits)} hits")
    logging.info(f"  ✓ Removed {total_overlap_removed} overlapping hits")
    
    # Step 5: Remove symmetric duplicate pairs (edge_1→edge_4 and edge_4→edge_1)
    # Use relaxed symmetric pair identification: allow slight coordinate differences but require high overlap (>=90%)
    logging.info(f"\n  🔧 Removing symmetric repeat pairs (relaxed matching, overlap >= 90%)...")
    logging.debug(f"    Processing {len(deduplicated_hits)} hits...")
    
    final_hits = []
    removed_hits = []
    total_symmetric_removed = 0
    symmetric_pairs_log = []  # Record symmetric pair information for logging
    
    # Mark processed hits
    processed = set()
    
    for i, hit in enumerate(deduplicated_hits):
        if i in processed:
            continue
        
        # Find symmetric pair for current hit
        found_symmetric = False
        for j in range(i + 1, len(deduplicated_hits)):
            if j in processed:
                continue
            
            other_hit = deduplicated_hits[j]
            
            # Use relaxed symmetric pair identification
            if is_relaxed_symmetric_pair(hit, other_hit):
                # Found symmetric pair, keep first, remove second
                final_hits.append(hit)
                processed.add(i)
                processed.add(j)
                removed_hits.append(other_hit)
                total_symmetric_removed += 1
                found_symmetric = True
                
                # Mark status
                hit['symmetric_pair_status'] = 'has_symmetric_pair'
                other_hit['symmetric_pair_status'] = 'removed_symmetric'
                
                # Record symmetric pair information for DEBUG log
                symmetric_pairs_log.append({
                    'kept': f"{hit['query_node']}[{hit['query_start']}:{hit['query_end']}] → "
                            f"{hit['target_node']}[{hit['target_start']}:{hit['target_end']}]",
                    'removed': f"{other_hit['query_node']}[{other_hit['query_start']}:{other_hit['query_end']}] → "
                               f"{other_hit['target_node']}[{other_hit['target_start']}:{other_hit['target_end']}]",
                    'overlap': f"Q:{calculate_overlap_ratio(hit['query_start'], hit['query_end'], other_hit['target_start'], other_hit['target_end']):.2%}, "
                               f"T:{calculate_overlap_ratio(hit['target_start'], hit['target_end'], other_hit['query_start'], other_hit['query_end']):.2%}"
                })
                break
        
        if not found_symmetric:
            # No symmetric pair found, this is unique pair
            final_hits.append(hit)
            processed.add(i)
            hit['symmetric_pair_status'] = 'unique'
    
    # Output symmetric pair detailed information (DEBUG level)
    if symmetric_pairs_log:
        logging.debug(f"\n  📋 Symmetric pairs identified and removed:")
        for i, pair_info in enumerate(symmetric_pairs_log, 1):
            logging.debug(f"    Pair {i} (overlap: {pair_info['overlap']}):")
            logging.debug(f"      ✓ Kept:    {pair_info['kept']}")
            logging.debug(f"      ✗ Removed: {pair_info['removed']}")
    
    # Count unique pairs
    unique_count = sum(1 for hit in final_hits if hit.get('symmetric_pair_status') == 'unique')
    symmetric_count = len(final_hits) - unique_count
    
    logging.info(f"  ✓ Kept: {len(final_hits)} pairs total")
    logging.info(f"    - {symmetric_count} pairs with symmetric duplicates removed")
    logging.info(f"    - {unique_count} unique pairs (no symmetric match)")
    logging.info(f"  ✓ Removed: {total_symmetric_removed} symmetric duplicates")
    logging.info(f"  ✓ Total removed: {total_overlap_removed + total_symmetric_removed} hits")
    
    return final_hits


def identify_hsp_blocks(blast_hits: List[Dict],
                       max_gap: int = 30,
                       min_hsp_len: int = 30) -> Tuple[List[Dict], List[Dict]]:
    """
    Identify HSP blocks (high-scoring segment pairs).
    
    Core logic:
    1. For each query-target pair, identify all continuous HSPs
    2. If two HSPs satisfy the following conditions simultaneously, merge into one HSP block:
       - Query sequence adjacent: 0 < query_gap <= max_gap
       - Target sequence adjacent: 0 < target_gap <= max_gap
    3. Filter out single HSPs with length < min_hsp_len
    4. Output two versions: single HSPs (filtered) and HSP blocks (merged)
    
    🔧 S2.10.3 fix: Add Target sequence gap check
    - Before fix: Only check Query sequence gap
    - After fix: Check both Query and Target sequence gaps
    - Reason: Two HSPs to merge must be adjacent on both sequences
    
    Args:
        blast_hits: List of deduplicated BLAST alignment results
        max_gap: Maximum gap length (bp) between two HSPs, default 30bp
        min_hsp_len: Minimum length (bp) for single HSP, default 30bp
    
    Returns:
        (single_hsps, hsp_blocks): Two lists
        - single_hsps: Filtered single HSP list (length >= min_hsp_len)
        - hsp_blocks: Merged HSP block list
    """
    if not blast_hits:
        return [], []
    
    logging.info(f"\n  🧩 Identifying HSP blocks...")
    logging.info(f"  Parameters: max_gap={max_gap}bp")
    logging.info(f"  Input hits: {len(blast_hits)}")
    
    from collections import defaultdict
    
    # Step 1: Group by query-target pair
    hits_by_pair = defaultdict(list)
    for hit in blast_hits:
        # Use ordered pair as key (maintain query->target direction)
        pair_key = (hit['query_node'], hit['target_node'])
        hits_by_pair[pair_key].append(hit)
    
    logging.info(f"  Grouped into {len(hits_by_pair)} query-target pairs")
    
    # Step 2: All hits as single HSPs (already ensured length >= 30bp in first step filtering)
    single_hsps = blast_hits.copy()
    
    logging.info(f"  Single HSPs (length >= 30bp): {len(single_hsps)}")
    
    # Step 3: Identify HSP blocks for each pair
    # Sprint 38.6 P-1: reverted to backup-version (mitocart-a27b7a5) semantics:
    #   - strict (query_node, target_node) pair grouping
    #   - sole merge condition: 0 < query_gap <= max_gap AND 0 < target_gap <= max_gap
    #   - all other situations (overlap, nested, gap too large, single-axis adjacent,
    #     opposite target orientation) => keep independent, no merge
    #   Sprint 38.5 extensions (query_extends/target_extends/partial-overlap-merge)
    #   are fully removed; block-sequence overlap handling is now done in Phase 6.
    hsp_blocks = []
    total_blocks = 0
    total_merged = 0

    for pair_key, hits in hits_by_pair.items():
        query_node, target_node = pair_key

        # Sort by query_start
        hits_sorted = sorted(hits, key=lambda x: x['query_start'])

        # Identify continuous HSPs and merge
        current_block = None

        for hit in hits_sorted:
            if current_block is None:
                # Start a new block
                current_block = {
                    'query_node': hit['query_node'],
                    'target_node': hit['target_node'],
                    'query_start': hit['query_start'],
                    'query_end': hit['query_end'],
                    'target_start': hit['target_start'],
                    'target_end': hit['target_end'],
                    'target_strand': hit.get('target_strand', '+'),
                    'identity': hit['identity'],
                    'align_length': hit['align_length'],
                    'evalue': hit.get('evalue', 0.0),
                    'bitscore': hit.get('bitscore', 0.0),
                    'query_in_existing_hub': hit.get('query_in_existing_hub', False),
                    'target_in_existing_hub': hit.get('target_in_existing_hub', False),
                    'hsp_count': 1,
                    'hsps': [hit]
                }
            else:
                query_gap = hit['query_start'] - current_block['query_end']
                target_gap = hit['target_start'] - current_block['target_end']

                query_adjacent = 0 < query_gap <= max_gap
                target_adjacent = 0 < target_gap <= max_gap

                if query_adjacent and target_adjacent:
                    current_block['query_end'] = hit['query_end']
                    current_block['target_end'] = hit['target_end']
                    current_block['align_length'] += hit['align_length'] + query_gap
                    total_len = current_block['align_length']
                    current_block['identity'] = (
                        (current_block['identity'] * (total_len - hit['align_length'] - query_gap) +
                         hit['identity'] * hit['align_length']) / total_len
                    )
                    current_block['hsp_count'] += 1
                    current_block['hsps'].append(hit)
                    total_merged += 1

                    logging.debug(
                        f"    ✓ Merged: {query_node}[{hit['query_start']}:{hit['query_end']}] → "
                        f"{target_node}[{hit['target_start']}:{hit['target_end']}] "
                        f"into block (query_gap={query_gap}bp, target_gap={target_gap}bp)"
                    )
                else:
                    hsp_blocks.append(current_block)
                    total_blocks += 1

                    if not query_adjacent and not target_adjacent:
                        if query_gap <= 0 and target_gap <= 0:
                            logging.debug(
                                f"    ✗ Both overlapping: Query gap={query_gap}bp, "
                                f"Target gap={target_gap}bp, starting new block"
                            )
                        elif query_gap > max_gap and target_gap > max_gap:
                            logging.debug(
                                f"    ✗ Both gaps too large: Query gap={query_gap}bp, "
                                f"Target gap={target_gap}bp > {max_gap}bp, starting new block"
                            )
                        else:
                            logging.debug(
                                f"    ✗ Query gap={query_gap}bp, Target gap={target_gap}bp, "
                                f"both not adjacent, starting new block"
                            )
                    elif not query_adjacent:
                        if query_gap <= 0:
                            logging.debug(
                                f"    ✗ Query overlapping: gap={query_gap}bp "
                                f"(Target gap={target_gap}bp OK), starting new block"
                            )
                        else:
                            logging.debug(
                                f"    ✗ Query gap too large: gap={query_gap}bp > {max_gap}bp "
                                f"(Target gap={target_gap}bp OK), starting new block"
                            )
                    else:
                        if target_gap <= 0:
                            logging.debug(
                                f"    ✗ Target overlapping: gap={target_gap}bp "
                                f"(Query gap={query_gap}bp OK), starting new block"
                            )
                        else:
                            logging.debug(
                                f"    ✗ Target gap too large: gap={target_gap}bp > {max_gap}bp "
                                f"(Query gap={query_gap}bp OK), starting new block"
                            )

                    current_block = {
                        'query_node': hit['query_node'],
                        'target_node': hit['target_node'],
                        'query_start': hit['query_start'],
                        'query_end': hit['query_end'],
                        'target_start': hit['target_start'],
                        'target_end': hit['target_end'],
                        'target_strand': hit.get('target_strand', '+'),
                        'identity': hit['identity'],
                        'align_length': hit['align_length'],
                        'evalue': hit.get('evalue', 0.0),
                        'bitscore': hit.get('bitscore', 0.0),
                        'query_in_existing_hub': hit.get('query_in_existing_hub', False),
                        'target_in_existing_hub': hit.get('target_in_existing_hub', False),
                        'hsp_count': 1,
                        'hsps': [hit]
                    }

        # Save last block
        if current_block is not None:
            hsp_blocks.append(current_block)
            total_blocks += 1

    logging.info(f"  ✓ Identified {total_blocks} HSP blocks")
    logging.info(f"  ✓ Merged {total_merged} HSPs into blocks")
    if total_blocks > 0:
        logging.info(f"  ✓ Average HSPs per block: {total_merged / max(total_blocks, 1):.1f}")
    
    # Step 4: Output detailed statistics
    if hsp_blocks:
        block_lengths = [b['align_length'] for b in hsp_blocks]
        block_identities = [b['identity'] for b in hsp_blocks]
        
        logging.info(f"\n  📊 HSP Block Statistics:")
        logging.info(f"    Length range: {min(block_lengths)}bp - {max(block_lengths)}bp "
                    f"(avg: {sum(block_lengths)/len(block_lengths):.0f}bp)")
        logging.info(f"    Identity range: {min(block_identities):.2%} - {max(block_identities):.2%} "
                    f"(avg: {sum(block_identities)/len(block_identities):.2%})")
        
        # Output detailed information for each block (DEBUG level)
        logging.debug(f"\n  📋 HSP Block Details:")
        for i, block in enumerate(hsp_blocks[:10], 1):  # Only show first 10
            logging.debug(f"    Block {i}: {block['query_node']}[{block['query_start']}:{block['query_end']}] → "
                        f"{block['target_node']}[{block['target_start']}:{block['target_end']}] "
                        f"({block['align_length']}bp, {block['identity']:.2%}, {block['hsp_count']} HSPs)")
        if len(hsp_blocks) > 10:
            logging.debug(f"    ... and {len(hsp_blocks) - 10} more blocks")
    
    return single_hsps, hsp_blocks

## phase 3

def cluster_repeat_units(blast_hits: List[Dict], 
                          gfa_sequences: Dict[str, str],
                          identity_threshold: float = 0.98,
                          min_repeat_len: int = 100) -> List[Dict]:
    """
    V7 Architecture: Simplified orientation handling with BLAST strand preservation.
    Sprint 6 Fix v12: Clarified terminology - outputs Repeat Units (paired sequences), not Clusters.
    
    Core Concept:
    - Represent each unique genomic region (node, start, end) as a single, hashable object.
    - Build a graph where edges connect regions that align according to BLAST.
    - Use graph components to find all transitively linked regions.
    - Use BFS to propagate strand information directly from BLAST target_strand.
    
    Terminology Clarification (Fix v12):
    - **Repeat Unit**: Inherently paired sequences (at least two instances)
    - **Clustering**: Method to obtain consensus sequence, NOT to define "cluster"
    - **Output**: Repeat Units with unit_id (RU0, RU1...), not "clusters"

    V7 Key Improvements:
    - Coordinates always in forward strand reference frame (consistent with BLAST)
    - strand field indicates relative orientation (+ = same strand, - = reverse complement)
    - Simplified logic: no coordinate conversion, direct strand propagation
    - Output format enhanced with 'display' field for human readability
    
    Coordinate System:
    - All start/end coordinates are on the forward (+) strand
    - strand='+' means region is on forward strand
    - strand='-' means region is on reverse complement strand
    - This matches BLAST convention: coordinates always on reference strand
    
    Args:
        blast_hits: List of BLAST alignment results (deduplicated)
        gfa_sequences: Dictionary of node sequences
        identity_threshold: Minimum identity for considering a repeat (default 0.98)
        min_repeat_len: Minimum repeat length in bp (default 100)
    
    Returns:
        List of repeat units, each containing:
        - unit_id: Repeat Unit identifier (RU0, RU1...)
        - consensus_sequence: Consensus sequence for this RUnit
        - regions: All instances of this RUnit across the graph
    """
    repeat_graph = nx.Graph()
    
    # 🔧 V6 FIX: Track all regions by their identity (node_name + coordinates)
    # This ensures regions with identical coordinates are treated as the same node
    region_registry = {}  # {(node, start, end): OrientedRegion}
    
    COORD_TOLERANCE = 10  # P-46-2: max bp difference to merge nearby regions

    def get_or_create_region(node: str, start: int, end: int) -> OrientedRegion:
        """
        Return a canonical OrientedRegion, reusing an existing one when the
        coordinates differ by at most COORD_TOLERANCE bp on both ends.

        P-46-2: Without tolerance, BLAST hits for the same physical locus
        with slightly different alignment boundaries (e.g. 82172 vs 82176,
        6125 vs 6129) create separate graph vertices, preventing transitive
        clustering from merging reverse-complement RU pairs.
        """
        s, e = min(start, end), max(start, end)
        key = (node, s, e)
        if key in region_registry:
            return region_registry[key]
        for existing_key, existing_region in region_registry.items():
            if (existing_key[0] == node
                    and abs(existing_key[1] - s) <= COORD_TOLERANCE
                    and abs(existing_key[2] - e) <= COORD_TOLERANCE):
                region_registry[key] = existing_region
                return existing_region
        region_registry[key] = OrientedRegion(node, '+', s, e)
        return region_registry[key]
    
    for hit in blast_hits:
        # 🔧 V6.1 FIX: Use correct field names from deduplicated_hits
        q_node, t_node = hit['query_node'], hit['target_node']
        q_start, q_end = int(hit['query_start']), int(hit['query_end'])
        t_start, t_end = int(hit['target_start']), int(hit['target_end'])

        q_region_obj = get_or_create_region(q_node, q_start, q_end)
        t_region_obj = get_or_create_region(t_node, t_start, t_end)

        # Connect regions in the graph, storing the original hit for context
        if not repeat_graph.has_edge(q_region_obj, t_region_obj):
            repeat_graph.add_edge(q_region_obj, t_region_obj, hit=hit)

    components = list(nx.connected_components(repeat_graph))
    logging.info(f"  Found {len(components)} repeat units (connected components)")
    
    # Sort components by size (number of regions) and then by name for deterministic output
    components.sort(key=lambda c: (-len(c), sorted([r.node_name for r in c])[0]))

    repeat_clusters = []
    
    for i, component in enumerate(components):
        if len(component) < 2:
            # A repeat cluster requires at least 2 regions sharing a repeat
            continue
        
        # 🆕 V7.4 FIX: Sort component regions using natural sort for deterministic BFS starting point
        # Natural sort ensures "edge_8" comes before "edge_14" (not after, as in ASCII sort)
        # This ensures consensus sequence orientation is consistent and intuitive across runs
        component_regions = sorted(list(component), key=lambda r: (natural_sort_key(r.node_name), r.start))
        nodes_in_cluster = sorted(list(set(r.node_name for r in component_regions)), key=natural_sort_key)
    
        # === V6.1 CORRECTED ORIENTATION PROPAGATION ===
        # Use BFS to propagate orientations within the cluster
        orientations = {}  # {OrientedRegion: strand}
        visited = set()
        
        # 🆕 V7.2: Start from the first region in sorted order (deterministic)
        # This ensures the same region is always chosen as the anchor (+) orientation
        for start_region in component_regions:
            if start_region not in visited:
                # Assign '+' orientation to the starting region
                orientations[start_region] = '+'
                visited.add(start_region)
                queue = [start_region]
                
                while queue:
                    current_region = queue.pop(0)
                    current_orient = orientations[current_region]
                    
                    # Explore all neighbors
                    for neighbor_region in repeat_graph.neighbors(current_region):
                        if neighbor_region not in visited:
                            visited.add(neighbor_region)
                            
                            # Get the BLAST hit that connects these two regions
                            edge_data = repeat_graph.get_edge_data(current_region, neighbor_region)
                            hit = edge_data['hit']
                            
                            # Determine which region is query and which is target
                            # 🔧 V6.1 FIX: Use correct field names
                            q_key = (hit['query_node'], min(int(hit['query_start']), int(hit['query_end'])), 
                                    max(int(hit['query_start']), int(hit['query_end'])))
                            t_key = (hit['target_node'], min(int(hit['target_start']), int(hit['target_end'])), 
                                    max(int(hit['target_start']), int(hit['target_end'])))
                            
                            current_key = (current_region.node_name, current_region.start, current_region.end)
                            neighbor_key = (neighbor_region.node_name, neighbor_region.start, neighbor_region.end)
                            
                            # V6.1 CORRECTED LOGIC: target_strand describes the relationship between query and target
                            # regardless of which direction we're traversing in the BFS
                            relative_strand = hit.get('target_strand', '+')
                            
                            # Determine neighbor orientation based on current orientation and relative strand
                            if current_key == q_key and neighbor_key == t_key:
                                # Traversing from query to target
                                if relative_strand == '+':
                                    orientations[neighbor_region] = current_orient
                                else:
                                    orientations[neighbor_region] = flip_orient(current_orient)
                            elif current_key == t_key and neighbor_key == q_key:
                                # Traversing from target to query
                                # The relationship is symmetric: if t is RC of q, then q is RC of t
                                if relative_strand == '+':
                                    orientations[neighbor_region] = current_orient
                                else:
                                    orientations[neighbor_region] = flip_orient(current_orient)
                            else:
                                # Should not happen if region_registry is working correctly
                                logging.warning(f"  ⚠️  Unexpected region mismatch in BFS")
                                orientations[neighbor_region] = current_orient
                            
                            queue.append(neighbor_region)
        
        # Build final regions list with correct orientations
        final_regions = []
        
        for region_obj in sorted(component_regions, key=lambda r: (r.node_name, r.start)):
            strand = orientations.get(region_obj, '+')
            node_seq = gfa_sequences[region_obj.node_name]
            region_seq = node_seq[region_obj.start:region_obj.end]
            
            # If region is on RC strand, reverse complement the sequence
            if strand == '-':
                region_seq = reverse_complement(region_seq)
            
            # Create a new OrientedRegion with the correct orientation
            oriented_region = OrientedRegion(region_obj.node_name, strand, region_obj.start, region_obj.end)
            
            final_regions.append({
                'node': region_obj.node_name,
                'start': region_obj.start,
                'end': region_obj.end,
                'strand': strand,
                'length': len(region_seq),
                'sequence': region_seq,
                'node_length': len(node_seq),  # 🆕 V7.1: Record node total length for coordinate conversion
                'oriented_region': oriented_region  # 🆕 V6.1: Store correctly oriented object
            })
        
        # Compute consensus sequence for this repeat unit
        consensus_seq = compute_consensus_sequence(final_regions)
        
        repeat_unit = {
            'unit_id': f"RU{i}",  # Sprint 6 Fix v12: RC -> RU
            'nodes': nodes_in_cluster,
            'regions': final_regions,
            'consensus_sequence': consensus_seq,
            'consensus_length': len(consensus_seq)
        }
        
        repeat_clusters.append(repeat_unit)
        
    # Perform statistical analysis on repeat clusters (statistics first)
    stats = analyze_repeat_cluster_stats(repeat_clusters)
    log_repeat_statistics(stats)
    
    # Then display details for each unit
    for repeat_unit in repeat_clusters:  # Variable name kept as repeat_clusters to avoid large-scale modification
        unit_id = repeat_unit['unit_id']  # Sprint 6 Fix v12: cluster_id -> unit_id
        nodes_in_cluster = repeat_unit['nodes']
        regions = repeat_unit['regions']
        consensus_seq = repeat_unit['consensus_sequence']
        logging.info(f"  ✓ {unit_id}: {len(nodes_in_cluster)} nodes, {len(regions)} regions, consensus length {len(consensus_seq)}bp")
        for region in regions:
            # 🆕 V7.1: Calculate and display strand-related coordinates
            if region.get('strand', '+') == '+':
                s_start, s_end = region['start'], region['end']
            else:
                node_len = region.get('node_length', 0)
                if node_len > 0:
                    s_start = node_len - region['end']
                    s_end = node_len - region['start']
                else:
                    s_start, s_end = region['start'], region['end']
            
            # Display format: node[physical_coords] (strand: X, strand_coords[strand_coords], length)
            logging.info(f"    - {region['node']}[{region['start']}:{region['end']}] "
                        f"(strand: {region['strand']}, "
                        f"strand_coords: [{s_start}:{s_end}], "
                        f"{region['length']}bp)")
    
    repeat_clusters = _merge_rc_repeat_units(repeat_clusters)

    return repeat_clusters


def _merge_rc_repeat_units(
    repeat_clusters: List[Dict],
    identity_threshold: float = 0.98,
) -> List[Dict]:
    """P-46-4: Detect and merge repeat units that are reverse complements.

    After transitive clustering, two RUs whose consensus sequences are
    reverse complements of each other (identity >= *identity_threshold*)
    should be treated as a single biological repeat family.  This step
    merges their region lists, recomputes a unified consensus, and
    renumbers the surviving RU IDs.
    """
    if len(repeat_clusters) < 2:
        return repeat_clusters

    n = len(repeat_clusters)
    merged_into: Dict[int, int] = {}

    for i in range(n):
        if i in merged_into:
            continue
        seq_i = repeat_clusters[i]['consensus_sequence']
        if not seq_i:
            continue
        rc_i = reverse_complement(seq_i)
        for j in range(i + 1, n):
            if j in merged_into:
                continue
            seq_j = repeat_clusters[j]['consensus_sequence']
            if not seq_j:
                continue
            shorter = min(len(rc_i), len(seq_j))
            if shorter == 0:
                continue
            matches = sum(
                1 for a, b in zip(rc_i, seq_j) if a == b
            )
            ident = matches / shorter
            if ident >= identity_threshold:
                merged_into[j] = i
                logging.info(
                    f"  P-46-4: Merging {repeat_clusters[j]['unit_id']} "
                    f"(RC identity {ident:.2%}) into "
                    f"{repeat_clusters[i]['unit_id']}"
                )

    if not merged_into:
        return repeat_clusters

    for child_idx, parent_idx in merged_into.items():
        parent = repeat_clusters[parent_idx]
        child = repeat_clusters[child_idx]
        existing_keys = {
            (r['node'], r['start'], r['end']) for r in parent['regions']
        }
        for region in child['regions']:
            key = (region['node'], region['start'], region['end'])
            if key not in existing_keys:
                parent['regions'].append(region)
                existing_keys.add(key)
        parent['nodes'] = sorted(
            {r['node'] for r in parent['regions']}
        )
        parent['consensus_sequence'] = compute_consensus_sequence(
            parent['regions']
        )
        parent['consensus_length'] = len(parent['consensus_sequence'])

    result = [
        ru for idx, ru in enumerate(repeat_clusters)
        if idx not in merged_into
    ]
    for new_idx, ru in enumerate(result):
        ru['unit_id'] = f"RU{new_idx}"

    logging.info(
        f"  P-46-4: {len(merged_into)} RC merge(s), "
        f"{len(repeat_clusters)} -> {len(result)} RU(s)"
    )
    return result


def analyze_repeat_cluster_stats(repeat_clusters: List[Dict]) -> Dict:
    """
    Analyze statistics of unique repeats
    Sprint 6 Refactoring: Renamed from analyze_repeat_statistics.
    
    Note: Only analyze Repeats themselves, not involving Hub nodes or path concepts
    
    Args:
        repeat_clusters: List of repeat clusters from graph clustering
    
    Returns:
        Statistics dictionary, containing:
        - total_unique_repeats: Total number of unique repeats
        - intra_node_repeats: Single-node repeats
        - inter_node_repeats: Cross-node repeats
        - mixed_repeats: Mixed repeats (both intra-node and cross-node)
        - repeat_details: Detailed information for each repeat
        - node_distribution: Node distribution statistics
        - length_distribution: Length distribution statistics
    """
    stats = {
        'total_unique_repeats': len(repeat_clusters),
        'intra_node_repeats': 0,
        'inter_node_repeats': 0,
        'mixed_repeats': 0,
        'repeat_details': [],
        'node_distribution': {},
        'length_distribution': {}
    }
    
    # Detailed analysis of each repeat
    for cluster in repeat_clusters:
        nodes = cluster['nodes']
        regions = cluster['regions']
        consensus_length = len(cluster['consensus_sequence'])
        
        # Count number of regions on each node
        node_region_count = {}
        for r in regions:
            node_region_count[r['node']] = node_region_count.get(r['node'], 0) + 1
        
        # Determine repeat type
        unique_nodes = len(set(r['node'] for r in regions))
        has_intra = any(count > 1 for count in node_region_count.values())
        has_inter = unique_nodes > 1
        
        if has_intra and has_inter:
            repeat_type = 'mixed'  # Both intra-node and cross-node repeats
            stats['mixed_repeats'] += 1
        elif has_intra:
            repeat_type = 'intra'  # Pure intra-node repeats
            stats['intra_node_repeats'] += 1
        else:
            repeat_type = 'inter'  # Pure cross-node repeats
            stats['inter_node_repeats'] += 1
        
        stats['repeat_details'].append({
            'unit_id': cluster.get('unit_id', ''),
            'repeat_type': repeat_type,
            'node_count': len(nodes),
            'region_count': len(regions),  # copy number
            'consensus_length': consensus_length,
            'nodes': nodes,
            'node_region_count': node_region_count
        })
    
    # Node distribution statistics
    stats['node_distribution'] = analyze_node_distribution_stats(stats['repeat_details'])
    
    # Length distribution statistics
    stats['length_distribution'] = analyze_length_distribution_stats(stats['repeat_details'])
    
    return stats


def analyze_node_distribution_stats(repeat_details: List[Dict]) -> Dict:
    """
    Analyze distribution characteristics of repeats across nodes
    
    Args:
        repeat_details: List of detailed repeat information
    
    Returns:
        Node distribution statistics
    """
    distribution = {
        'by_node_count': {},      # {2: 38, 3: 9, 4: 3, 5: 2}
        'by_repeat_type': {'intra': 0, 'inter': 0, 'mixed': 0},
        'by_copy_number': {},     # {2: 40, 3: 8, 4: 3, 5: 1}
        'node_involvement': {}    # How many repeats each node participates in
    }
    
    # Statistics
    for detail in repeat_details:
        # Statistics by node count
        node_count = detail['node_count']
        distribution['by_node_count'][node_count] = \
            distribution['by_node_count'].get(node_count, 0) + 1
        
        # Statistics by repeat type
        distribution['by_repeat_type'][detail['repeat_type']] += 1
        
        # Statistics by copy number
        region_count = detail['region_count']
        distribution['by_copy_number'][region_count] = \
            distribution['by_copy_number'].get(region_count, 0) + 1
        
        # Count how many repeats each node participates in
        for node in detail['nodes']:
            distribution['node_involvement'][node] = \
                distribution['node_involvement'].get(node, 0) + 1
    
    return distribution


def analyze_length_distribution_stats(repeat_details: List[Dict]) -> Dict:
    """
    Analyze length distribution characteristics of repeats
    
    Args:
        repeat_details: List of detailed repeat information
    
    Returns:
        Length distribution statistics
    """
    length_categories = {
        'short': {'range': (30, 100), 'count': 0, 'cluster_ids': []},
        'medium': {'range': (100, 1000), 'count': 0, 'cluster_ids': []},
        'long': {'range': (1000, float('inf')), 'count': 0, 'cluster_ids': []}
    }
    
    lengths = []
    for detail in repeat_details:
        length = detail['consensus_length']
        lengths.append(length)
        
        # Classify
        if 30 <= length < 100:
            length_categories['short']['count'] += 1
            length_categories['short']['cluster_ids'].append(detail.get('unit_id', ''))
        elif 100 <= length < 1000:
            length_categories['medium']['count'] += 1
            length_categories['medium']['cluster_ids'].append(detail.get('unit_id', ''))
        else:
            length_categories['long']['count'] += 1
            length_categories['long']['cluster_ids'].append(detail.get('unit_id', ''))
    
    # Calculate statistics
    if lengths:
        lengths_sorted = sorted(lengths)
        statistics = {
            'min': min(lengths),
            'max': max(lengths),
            'mean': sum(lengths) / len(lengths),
            'median': lengths_sorted[len(lengths) // 2]
        }
    else:
        statistics = {'min': 0, 'max': 0, 'mean': 0, 'median': 0}
    
    return {
        'categories': length_categories,
        'statistics': statistics,
        'all_lengths': lengths
    }


def log_repeat_statistics(stats: Dict):
    """
    Output repeat statistics to log
    
    Args:
        stats: Statistics dictionary
    """
    logging.info(f"\n  📊 Repeat Statistics Summary:")
    logging.info(f"  ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")
    
    # Overall statistics
    total = stats['total_unique_repeats']
    logging.info(f"  Total Unique Repeats: {total}")
    logging.info(f"")
    
    # Statistics by distribution type
    logging.info(f"  By Distribution Type:")
    intra = stats['intra_node_repeats']
    inter = stats['inter_node_repeats']
    mixed = stats['mixed_repeats']
    logging.info(f"    - Intra-node repeats: {intra} ({intra/total*100:.1f}%)")
    logging.info(f"    - Inter-node repeats: {inter} ({inter/total*100:.1f}%)")
    logging.info(f"    - Mixed repeats: {mixed} ({mixed/total*100:.1f}%)")
    logging.info(f"")
    
    # Statistics by node count
    node_dist = stats['node_distribution']['by_node_count']
    if node_dist:
        logging.info(f"  By Node Count:")
        for node_count in sorted(node_dist.keys()):
            count = node_dist[node_count]
            logging.info(f"    - {node_count} nodes sharing: {count} repeats ({count/total*100:.1f}%)")
        logging.info(f"")
    
    # Statistics by copy number
    copy_dist = stats['node_distribution']['by_copy_number']
    if copy_dist:
        logging.info(f"  By Copy Number (region count):")
        for copy_num in sorted(copy_dist.keys()):
            count = copy_dist[copy_num]
            logging.info(f"    - {copy_num} copies: {count} repeats ({count/total*100:.1f}%)")
        logging.info(f"")
    
    # Length distribution statistics
    length_stats = stats['length_distribution']['statistics']
    length_cats = stats['length_distribution']['categories']
    logging.info(f"  By Length Distribution:")
    logging.info(f"    - Short repeats (30-100bp): {length_cats['short']['count']} ({length_cats['short']['count']/total*100:.1f}%)")
    logging.info(f"    - Medium repeats (100-1000bp): {length_cats['medium']['count']} ({length_cats['medium']['count']/total*100:.1f}%)")
    logging.info(f"    - Long repeats (>1000bp): {length_cats['long']['count']} ({length_cats['long']['count']/total*100:.1f}%)")
    logging.info(f"")
    
    logging.info(f"  Length Statistics:")
    logging.info(f"    - Min length: {length_stats['min']} bp")
    logging.info(f"    - Max length: {length_stats['max']} bp")
    logging.info(f"    - Mean length: {length_stats['mean']:.1f} bp")
    logging.info(f"    - Median length: {length_stats['median']} bp")
    logging.info(f"  ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━")


def generate_repeat_heatmap(repeat_clusters: List[Dict], gfa_nodes: List[str], output_file: str):
    """
    Generate Repeat heatmap visualization file (TSV format)
    Sprint 6 Refactoring: Updated parameter name.
    
    Solution 1: Node-based Repeat Heatmap
    - Rows: Nodes (in GFA order)
    - Columns: Repeat Clusters (RC0, RC1, RC2, ...)
    - Values: Region length (bp) of this node in this Repeat Cluster, 0 means not participating
    - Color depth: Rendered by downstream visualization tools based on length values
    
    Args:
        repeat_clusters: List of repeat cluster dictionaries
        gfa_nodes: List of all node names in GFA (for row order)
        output_file: Path to output TSV file
    """
    try:
        # Build node -> Repeat Clusters mapping
        node_to_clusters = defaultdict(dict)  # {node: {unit_id: total_length}}
        
        for cluster in repeat_clusters:
            unit_id = cluster.get('unit_id', '')
            for region in cluster['regions']:
                node = region['node']
                region_len = region['end'] - region['start']
                
                # Accumulate all region lengths of same node in same unit
                if unit_id in node_to_clusters[node]:
                    node_to_clusters[node][unit_id] += region_len
                else:
                    node_to_clusters[node][unit_id] = region_len
        
        # Write TSV file
        unit_ids = [cluster.get('unit_id', '') for cluster in repeat_clusters]
        
        with open(output_file, 'w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f, delimiter='\t')
            
            # Header row
            header = ['Node'] + unit_ids
            writer.writerow(header)
            
            # Data rows (in GFA node order)
            for node in gfa_nodes:
                row = [node]
                for unit_id in unit_ids:
                    length = node_to_clusters.get(node, {}).get(unit_id, 0)
                    row.append(length)
                writer.writerow(row)
        
        logging.info(f"  📊 Repeat heatmap saved: {output_file}")
        logging.info(f"     - Dimensions: {len(gfa_nodes)} nodes × {len(unit_ids)} repeat units")
        
    except Exception as e:
        logging.error(f"  ❌ Failed to generate repeat heatmap: {e}")


# Note: generate_bandage_csv function has been removed
# Reason: Bandage CSV annotation only supports node level, cannot achieve region-level precise annotation
# Recommended solution: Use generate_repeat_blast_queries to generate BLAST query file,
#                      run BLAST search in Bandage to achieve region-level visualization


def generate_repeat_heatmap_pdf(tsv_file: str, pdf_file: str):
    """
    Generate PDF format Repeat heatmap visualization based on TSV data
    
    Args:
        tsv_file: Input TSV data file path
        pdf_file: Output PDF file path
    """
    # Suppress matplotlib findfont DEBUG logs
    import logging as mpl_logging
    mpl_logging.getLogger('matplotlib.font_manager').setLevel(mpl_logging.WARNING)
    
    try:
        # Try to import visualization libraries
        import matplotlib
        matplotlib.use('Agg')  # Use non-GUI backend
        import matplotlib.pyplot as plt
        import seaborn as sns
        import pandas as pd
        import numpy as np
    except ImportError as e:
        logging.warning(f"  ⚠️  Visualization libraries not installed. Skipping PDF generation.")
        logging.warning(f"     Missing: {e}")
        logging.warning(f"     Install with: pip install matplotlib seaborn pandas")
        return
    
    try:
        # Read TSV data
        df = pd.read_csv(tsv_file, sep='\t', index_col=0)
        
        # Replace 0 values with NaN to display as white in heatmap
        df_plot = df.replace(0, np.nan)
        
        # Filter all-zero columns (Repeat Clusters not participating in any nodes)
        df_filtered = df_plot.loc[:, df_plot.notna().any(axis=0)]
        
        # If no data after filtering, return directly
        if df_filtered.empty or df_filtered.shape[1] == 0:
            logging.warning(f"  ⚠️  No repeat data to visualize. Skipping PDF generation.")
            return
        
        # Create heatmap
        fig, ax = plt.subplots(figsize=(max(20, df_filtered.shape[1] * 0.4), max(8, df_filtered.shape[0] * 0.4)))
        
        # Create mask matrix (True indicates NaN positions, for compatibility with older matplotlib)
        mask = df_filtered.isna()
        
        # Use seaborn to draw heatmap
        sns.heatmap(
            df_filtered,
            cmap='YlOrRd',  # Yellow-orange-red gradient (color depth represents region length)
            mask=mask,  # Use mask instead of na_color (compatible with older matplotlib versions)
            linewidths=0.5,
            linecolor='gray',
            cbar_kws={'label': 'Region Length (bp)'},
            annot=False,  # Do not display values (too crowded with too much data)
            fmt='d',
            ax=ax
        )
        
        # Set background color to white (ensure mask areas display as white)
        ax.set_facecolor('white')
        
        # Set title and labels
        ax.set_title('Repeat Clusters Distribution Heatmap', fontsize=16, fontweight='bold', pad=20)
        ax.set_xlabel('Repeat Clusters', fontsize=12, labelpad=10)
        ax.set_ylabel('Nodes', fontsize=12, labelpad=10)
        
        # Rotate x-axis labels for better readability
        plt.xticks(rotation=90, ha='right')
        plt.yticks(rotation=0)
        
        # Adjust layout
        plt.tight_layout()
        
        # Save as PDF
        plt.savefig(pdf_file, format='pdf', dpi=300, bbox_inches='tight')
        plt.close()
        
        logging.info(f"  📊 Repeat heatmap PDF saved: {pdf_file}")
        logging.info(f"     - Dimensions: {df_filtered.shape[0]} nodes × {df_filtered.shape[1]} repeat clusters")
        logging.info(f"     - Color scale: Yellow (low) → Orange → Red (high)")
        
    except Exception as e:
        logging.error(f"  ❌ Failed to generate repeat heatmap PDF: {e}")
        import traceback
        logging.debug(traceback.format_exc())



def generate_repeat_blast_queries(repeat_clusters: List[Dict], output_fasta: str):
    """
    Generate Repeat Cluster BLAST query file (for Bandage visualization)
    Sprint 6 Refactoring: Updated parameter name.
    
    This file can be used as BLAST query in Bandage to achieve region-level repeat visualization:
    1. Each Repeat Cluster's consensus sequence as a BLAST query
    2. Run BLAST search in Bandage
    3. Bandage will highlight the precise position of each repeat region on the graph
    4. Different Repeat Clusters can be distinguished by color
    
    Args:
        repeat_clusters: List of repeat clusters
        output_fasta: Output FASTA file path
    """
    try:
        with open(output_fasta, 'w') as f:
            for cluster in repeat_clusters:
                unit_id = cluster.get('unit_id', '')
                consensus_seq = cluster['consensus_sequence']
                
                # Add metadata to FASTA header
                num_nodes = len(cluster['nodes'])
                num_regions = len(cluster['regions'])
                seq_len = len(consensus_seq)
                
                # FASTA header: includes unit information
                f.write(f">{unit_id} nodes:{num_nodes} regions:{num_regions} length:{seq_len}bp\n")
                
                # Sequence (60 characters per line, standard FASTA format)
                for j in range(0, len(consensus_seq), 60):
                    f.write(consensus_seq[j:j+60] + '\n')
        
        logging.info(f"  🔍 Repeat BLAST queries saved: {output_fasta}")
        logging.info(f"     - Query count: {len(repeat_clusters)}")
        logging.info(f"     - Usage in Bandage:")
        logging.info(f"       1. Load GFA: Bandage load {{reconstructed.gfa}}")
        logging.info(f"       2. BLAST search → Load from file → Select this file")
        logging.info(f"       3. Run BLAST search")
        logging.info(f"       4. Colour schemes → 'BLAST hits (solid)' or 'BLAST hits (rainbow)'")
        logging.info(f"       5. Node labels → Check 'BLAST hits'")
        logging.info(f"       6. Draw graph → Observe repeat regions highlighted by color")
        
    except Exception as e:
        logging.error(f"  ❌ Failed to generate Repeat BLAST queries: {e}")


def compute_consensus_sequence(regions: List[Dict]) -> str:
    """
    Compute consensus sequence from multiple repeat regions.
    
    Strategy:
    1. If all sequences have similar length and high identity, use multiple sequence alignment
    2. Otherwise, select the longest sequence as representative
    
    Args:
        regions: List of region dictionaries with 'sequence' key
    
    Returns:
        Consensus sequence string
    """
    if not regions:
        return ""
    
    sequences = [region['sequence'] for region in regions]
    
    # Simple strategy: select the longest sequence
    # TODO: Future enhancement - implement proper multiple sequence alignment
    longest_seq = max(sequences, key=len)
    
    # Simplified log: no longer output consensus selection process for each cluster
    # logging.debug(f"    Consensus: selected longest sequence ({len(longest_seq)}bp) from {len(sequences)} candidates")
    
    return longest_seq

def save_repeat_clusters(repeat_clusters, output_json, output_fasta):
    """
    Save Repeat clustering results to JSON and FASTA files
    Sprint 6 Standard: Unified terminology.
    
    🆕 V7.1: Enhanced coordinate representation for better traceability
    - Physical coordinates (Forward Reference): start/end on + strand
    - Strand-relative coordinates: strand_start/strand_end matching Bandage view
    - Human-readable display field with strand-relative coordinates
    
    🆕 V7: Enhanced with display field for better traceability
    🆕 V6: Maintains backward-compatible JSON format while using OrientedRegion internally
    
    Call timing: After Phase 3 Repeat clustering completes
    
    Args:
        repeat_clusters: List of repeat clusters (with OrientedRegion objects in regions)
        output_json: Repeat clustering information JSON file
        output_fasta: Repeat consensus sequence FASTA file
    """
    try:
        # 🆕 V7.3: First add display field to original repeat_clusters object
        # This allows subsequent generate_swapped_paths function to use these fields
        for cluster in repeat_clusters:
            for r in cluster['regions']:
                # 🆕 V7.1: Calculate strand-related coordinates (Bandage Style)
                # This makes output directly correspond to Bandage BLAST results
                if r.get('strand', '+') == '+':
                    # Positive strand: physical coordinates = strand-related coordinates
                    strand_start = r['start']
                    strand_end = r['end']
                else:
                    # Negative strand: need to convert coordinates
                    # Negative strand coordinates = node length - positive strand coordinates (reverse)
                    node_len = r.get('node_length', 0)
                    if node_len > 0:
                        strand_start = node_len - r['end']
                        strand_end = node_len - r['start']
                    else:
                        # Fallback: if node_length is missing, use physical coordinates
                        strand_start = r['start']
                        strand_end = r['end']
                        logging.warning(f"  ⚠️  Missing node_length for {r['node']}, using physical coordinates")
                
                # 🆕 V7.3: Add these fields directly to original object
                r['strand_start'] = strand_start
                r['strand_end'] = strand_end
                r['display'] = f"{r['node']}{r.get('strand', '+')}[{strand_start}:{strand_end}]"
        
        # Save JSON
        clusters_data = []
        for cluster in repeat_clusters:
            # Build regions list, using already enhanced region objects
            output_regions = []
            for r in cluster['regions']:
                output_regions.append({
                        'node': r['node'],
                    # 🔑 Preserve physical coordinates (Forward Reference) - for internal program calculations
                        'start': r['start'],
                        'end': r['end'],
                        'length': r['end'] - r['start'],
                    'strand': r.get('strand', '+'),
                    # 🆕 V7.1: New strand-related coordinates (Strand-Relative) - consistent with Bandage
                    'strand_start': r['strand_start'],
                    'strand_end': r['strand_end'],
                    # 🆕 V7.1: Update display field to use strand-related coordinates
                    'display': r['display']
                })
            
            unit_info = {
                'unit_id': cluster.get('unit_id', ''),
                'nodes': cluster['nodes'],
                'consensus_length': len(cluster['consensus_sequence']),
                'regions': output_regions
            }
            clusters_data.append(unit_info)
        
        with open(output_json, 'w') as f:
            json.dump(clusters_data, f, indent=2)
        logging.info(f"  📄 Repeat units saved: {output_json}")
        
        # Save FASTA
        with open(output_fasta, 'w') as f:
            for cluster in repeat_clusters:
                unit_id = cluster.get('unit_id', '')
                f.write(f">{unit_id}\n")
                f.write(f"{cluster['consensus_sequence']}\n")
        logging.info(f"  📄 Repeat unit consensus sequences saved: {output_fasta}")
        
        return True
    except Exception as e:
        logging.error(f"  ❌ Failed to save Repeat clusters: {e}")
        return False

## phase 4
def annotate_repeat_units(repeat_clusters: List[Dict],
                                  gfa_sequences: Dict[str, str],
                            gfa_links: List[Tuple]) -> Dict[str, Dict]:
    """
    Phase 4 Refactored: Annotate repeat regions without splitting nodes.
    Sprint 6 Refactoring: Renamed from annotate_repeat_regions.
    
    Core Idea:
    - Keep nodes intact
    - Only record repeat region coordinates on each node
    - Mark each repeat region with its hub_cluster
    - Calculate independent regions (non-repeat areas)
    
    This approach avoids:
    - Over-splitting nodes with overlapping repeats
    - Creating isolated sub-nodes
    - Losing topological information
    
    Args:
        repeat_clusters: List of repeat cluster dictionaries
        gfa_sequences: Dictionary of node sequences
        gfa_links: List of GFA link tuples
    
    Returns:
        annotated_nodes: {node_id: {
            'sequence': full_sequence,
            'length': total_length,
            'repeat_units': [
                {'cluster_id': 'RC0', 'start': 1122, 'end': 5192, 'length': 4070},
                ...
            ],
            'independent_regions': [
                {'start': 0, 'end': 1122, 'length': 1122},
                {'start': 5192, 'end': 6177, 'length': 985}
            ]
        }}
    """
    logging.info(f"\n🔧 Phase 4: Annotating repeat units (without splitting nodes)...")
    
    from collections import defaultdict
    
    # Initialize all nodes
    annotated_nodes = {}
    for node_id, sequence in gfa_sequences.items():
        annotated_nodes[node_id] = {
            'sequence': sequence,
            'length': len(sequence),
            'repeat_units': [],
            'independent_regions': []
        }
    
    # Mark repeat units
    for unit in repeat_clusters:
        unit_id = unit.get('unit_id', '')
        for region in unit['regions']:
            node_id = region['node']
            annotated_nodes[node_id]['repeat_units'].append({
                'unit_id': unit_id,
                'start': region['start'],
                'end': region['end'],
                'length': region['end'] - region['start'],
                'strand': region.get('strand', '+')
            })
    
    # Calculate independent regions (non-repeat areas)
    nodes_with_repeats = 0
    total_repeat_units = 0
    
    for node_id, node_data in annotated_nodes.items():
        if not node_data['repeat_units']:
            # No repeats, entire node is independent
            node_data['independent_regions'] = [{
                'start': 0,
                'end': node_data['length'],
                'length': node_data['length']
            }]
            continue
        
        nodes_with_repeats += 1
        total_repeat_units += len(node_data['repeat_units'])
        
        # Sort repeat units by start position
        repeat_units = sorted(node_data['repeat_units'], key=lambda r: r['start'])
        independent_regions = []
        
        current_pos = 0
        for repeat in repeat_units:
            if repeat['start'] > current_pos:
                independent_regions.append({
                    'start': current_pos,
                    'end': repeat['start'],
                    'length': repeat['start'] - current_pos
                })
            current_pos = max(current_pos, repeat['end'])
        
        if current_pos < node_data['length']:
            independent_regions.append({
                'start': current_pos,
                'end': node_data['length'],
                'length': node_data['length'] - current_pos
            })
        
        node_data['independent_regions'] = independent_regions
        
        # Log detailed annotation for nodes with repeats
        logging.debug(f"  ✓ Annotated {node_id} ({node_data['length']}bp):")
        logging.debug(f"    - Repeat units: {len(repeat_units)}")
        for i, repeat in enumerate(repeat_units):
            unit_id = repeat.get('unit_id', '')
            logging.debug(f"      [{i+1}] {unit_id}: [{repeat['start']}:{repeat['end']}] ({repeat['length']}bp)")
        logging.debug(f"    - Independent regions: {len(independent_regions)}")
        for i, indep in enumerate(independent_regions):
            logging.debug(f"      [{i+1}] [{indep['start']}:{indep['end']}] ({indep['length']}bp)")
    
    logging.info(f"  ✓ Annotated {len(annotated_nodes)} nodes:")
    logging.info(f"    - Nodes with repeats: {nodes_with_repeats}")
    logging.info(f"    - Total repeat units: {total_repeat_units}")
    logging.info(f"    - Nodes without repeats: {len(annotated_nodes) - nodes_with_repeats}")
    logging.info(f"  ✓ Phase 4 complete: All nodes remain intact with repeat unit annotations")
    
    return annotated_nodes

def save_node_annotations(annotated_nodes, output_file):
    """
    Save node annotation details to JSON file
    Sprint 6 Refactoring: Updated to use repeat_units.
    
    Call timing: After Phase 4 node annotation completes
    """
    try:
        annotation_data = {}
        for node_id, node_data in annotated_nodes.items():
            annotation_data[node_id] = {
                'length': node_data['length'],
                'repeat_units': node_data['repeat_units'],
                'independent_regions': node_data['independent_regions']
            }
        
        with open(output_file, 'w') as f:
            json.dump(annotation_data, f, indent=2)
        logging.info(f"  📄 Node annotations saved: {output_file}")
        return True
    except Exception as e:
        logging.error(f"  ❌ Failed to save node annotations: {e}")
        return False

## phase 5

def normalize_path_direction(path: Dict, hub_node_ids: Set[str]) -> Dict:
    """
    Ensure Hub node direction is +.
    
    If Hub node is currently -, reverse the entire path.
    
    Args:
        path: Path dictionary
        hub_node_ids: Set of hub node IDs
    
    Returns:
        Normalized path dictionary
    """
    # Identify Hub node in the path
    hub_node = None
    hub_orient = None
    hub_index = None
    
    for i, (node, orient) in enumerate(zip(path['nodes'], path['orients'])):
        if node in hub_node_ids:
            hub_node = node
            hub_orient = orient
            hub_index = i
            break
    
    if hub_orient == '-':
        # Reverse the entire path
        return reverse_path(path)
    else:
        return path


def reverse_path(path: Dict) -> Dict:
    """
    Reverse path direction.
    
    Reversal rules:
    - Node order reversed: [U, H, D] → [D, H, U]
    - Direction reversed: + → -, - → +
    - Sequence reverse complement
    
    Args:
        path: Original path dictionary
    
    Returns:
        Reversed path dictionary
    """
    reversed_path = {
        'path_id': path['path_id'] + '_reversed',
        'nodes': path['nodes'][::-1],
        'orients': [reverse_orient(o) for o in path['orients'][::-1]],
        'sequences': [reverse_complement(seq) for seq in path['sequences'][::-1]]
    }
    return reversed_path

def find_node_connections(node_id: str, 
                         existing_paths: List[Dict]) -> Tuple[List[Dict], List[Dict]]:
    """
    Find upstream and downstream connections for a specified node from existing paths.
    
    Args:
        node_id: Target node ID
        existing_paths: List of existing paths
    
    Returns:
        Tuple of (upstreams, downstreams)
        - upstreams: List of upstream nodes [{node, orient}]
        - downstreams: List of downstream nodes [{node, orient}]
    """
    upstreams = []
    downstreams = []
    
    for path in existing_paths:
        nodes = path['nodes']
        orients = path['orients']
        
        # Find node_id position in path
        for i, node in enumerate(nodes):
            if node == node_id:
                # Record upstream node
                if i > 0:
                    upstreams.append({
                        'node': nodes[i-1],
                        'orient': orients[i-1]
                    })
                # Record downstream node
                if i < len(nodes) - 1:
                    downstreams.append({
                        'node': nodes[i+1],
                        'orient': orients[i+1]
                    })
    
    # Remove duplicates
    upstreams = list({(u['node'], u['orient']): u for u in upstreams}.values())
    downstreams = list({(d['node'], d['orient']): d for d in downstreams}.values())
    
    return upstreams, downstreams


def construct_swapped_path(upstream: Dict,
                          unit_node: str,
                          downstream: Dict,
                          unit_region: Dict,
                          gfa_sequences: Dict[str, str],
                          unit_id: str) -> Optional[Dict]:
    """
    Construct swapped new path.
    Sprint 7: Unified terminology (cluster → unit).
    
    Args:
        upstream: Upstream node info {node, orient}
        unit_node: Repeat unit node ID
        downstream: Downstream node info {node, orient}
        unit_region: Repeat unit region info (includes sequence and coordinates)
        gfa_sequences: Node sequence dictionary
        unit_id: Repeat unit ID
    
    Returns:
        New path dictionary, format consistent with assess path
    """
    # Build path ID
    path_id = f"path_{upstream['node']}_{upstream['orient']}_{unit_node}_+_{downstream['node']}_{downstream['orient']}"
    
    # Get sequences
    u_seq = gfa_sequences.get(upstream['node'], '')
    c_seq = unit_region['sequence']
    d_seq = gfa_sequences.get(downstream['node'], '')
    
    # Adjust sequences based on direction
    if upstream['orient'] == '-':
        u_seq = reverse_complement(u_seq)
    if downstream['orient'] == '-':
        d_seq = reverse_complement(d_seq)
    
    # Build complete path sequence
    full_sequence = u_seq + c_seq + d_seq
    
    return {
        'path_id': path_id,
        'unit_id': unit_node,
        'upstream_node': upstream['node'],
        'downstream_node': downstream['node'],
        'upstream_orient': upstream['orient'],
        'unit_orient': '+',  # Unit always +
        'downstream_orient': downstream['orient'],
        'upstream_seq': u_seq,
        'unit_seq': c_seq,
        'downstream_seq': d_seq,
        'sequence': full_sequence,
        'source': 'swapped',
        'repeat_unit_id': unit_id
    }


def extract_nodes_from_path(path: Dict) -> List[str]:
    """Extract node list from path dictionary"""
    return path.get('nodes', [])

def generate_paths_from_repeat_clusters(repeat_clusters: List[Dict],
                                        annotated_nodes: Dict[str, Dict],
                                        gfa_links: List[Tuple],
                                        gfa_sequences: Dict[str, str],
                                        boundary_size: int = 3000,
                                        output_dir: str = None,
                                        prefix: str = None) -> List[Dict]:
    """
    Phase 5 V7.7 Architecture: Unified path generation (Original + Swapped).
    Sprint 6 Standard: Unified terminology (repeat_clusters, cluster_id).
    Sprint 6 Fix v14: Added JSON output for Phase 6 integration.

    🆕 V7.7 SPRINT 3 ENHANCEMENTS:
    1. Generate BOTH original and swapped paths for frequency quantification
    2. Add 'path_type' field: 'original' (same cluster source) or 'swapped' (different sources)
    3. Updated PathID naming: 'orig_' prefix for original, 'swap_' for swapped
    4. All paths validated with full bait for frequency calculation

    🎯 V7.7 ARCHITECTURE PRINCIPLES:
    1. Complete Path Generation: Original + Swapped paths
    2. Unified Validation: All paths through same full bait validation
    3. Frequency Quantification: Path support / RepeatCluster coverage
    4. De novo Advantage: No reference bias, GFA topology is just a "suggestion"

    🆕 V6 ARCHITECTURE IMPROVEMENTS (maintained):
    1. Direct consumption of OrientedRegion objects from Phase 3
    2. No manual strand interpretation required
    3. Cleaner, more maintainable code
    4. Consistent with V5.7 full sequence concatenation logic

    🔬 V5.7 Architecture (maintained):
    - Phase 5 only performs topological concatenation (full sequences)
    - Phase 6 handles boundary extraction for validation
    - No L_deficit calculations in Phase 5
    
    🆕 Sprint 6 Fix v14: JSON Output for Phase 6
    - Outputs detailed_paths.json with complete RU region and path information
    - Enables Phase 6 to directly use Original Path data without re-traversal
    
    Args:
        repeat_clusters: List of repeat cluster dictionaries (with OrientedRegion objects)
        annotated_nodes: Dictionary of annotated nodes (from Phase 4)
        gfa_links: List of GFA link tuples
        gfa_sequences: Dictionary of node sequences
        boundary_size: Anchor region size for bait construction (default: 3000bp)
        output_dir: Output directory for JSON file (Sprint 6 Fix v14)
        prefix: File prefix for JSON output (Sprint 6 Fix v14)
    
    Returns:
        all_paths: List of path dictionaries (original + swapped) with V7.7 metadata
                   Each path includes 'path_type' field for frequency analysis
    """
    logging.info(f"\n🛤️  Phase 5: Generating paths from repeat units (V7.7 Architecture - Sprint 3)...")
    logging.info(f"  Strategy: Generate ALL paths (Original + Swapped) for frequency quantification")
    logging.info(f"  Enhancement: Break GFA topology bias, treat all paths equally")

    # Import shared functions from path_utils (Sprint 3 Refactoring)
    try:
        from ..path_utils import extract_anchors
        logging.debug(f"  ✓ Imported extract_anchors from path_utils module")
    except ImportError:
        logging.error(f"  ✗ Failed to import functions from path_utils")
        raise

    swapped_paths = []
    total_original_paths_skipped = 0
    
    # 🆕 Sprint 6 Fix v14: Initialize detailed paths data structure for JSON output
    detailed_paths_data = {}
    
    # Build orientation-aware adjacency list (V5)
    adjacency = build_oriented_adjacency_list(gfa_links)
    logging.debug(f"  ✓ Built orientation-aware adjacency list with {len(adjacency['in'])} segments")

    for cluster in repeat_clusters:
        unit_id = cluster.get('unit_id', '')
        unit_consensus = cluster['consensus_sequence']
        regions = cluster['regions']
        
        logging.info(f"\nProcessing {unit_id} ({len(regions)} regions in {len(set(r['node'] for r in regions))} nodes)...")

        # 🆕 Sprint 6 Fix v14: Initialize detailed paths data for this RU
        detailed_paths_data[unit_id] = {
            'unit_id': unit_id,
            'consensus_length': len(unit_consensus),
            'regions': [],
            'original_paths': [],
            'swapped_paths': []
        }

        # Step 1: Build U_set and D_set based on RU+ orientation (Sprint 6 Fix v12)
        U_set = []  # List of potential upstream segments for this RU
        D_set = []  # List of potential downstream segments for this RU
        
        for region in regions:
            # 🆕 V6: Directly use OrientedRegion object from Phase 3
            oriented_region = region.get('oriented_region')
            
            if oriented_region is None:
                # Fallback for backward compatibility (if Phase 3 hasn't been updated yet)
                node_id = region['node']
                strand = region.get('strand', '+')
                oriented_region = OrientedRegion(node_id, strand, region['start'], region['end'])
                logging.warning(f"  ⚠️  Region missing 'oriented_region' object, created fallback: {oriented_region}")
            
            # 🆕 V6: Use OrientedRegion's segment property
            ru_plus_segment = oriented_region.segment  # Sprint 6 Fix v12: hrc_plus_segment -> ru_plus_segment
            
            # 🆕 V7.3: Log strand-relative coordinates (display) for easier verification of N_IU/N_ID
            display_str = region.get('display', str(oriented_region))
            logging.debug(f"  Region: {display_str}")
            logging.debug(f"    -> RU+ Orientation: {ru_plus_segment}")  # Sprint 6 Fix v12: HRC+ -> RU+

            # V5: Directly look up neighbors - adjacency list handles all complexity!
            upstream_neighbors_segments = adjacency['in'].get(ru_plus_segment, [])
            downstream_neighbors_segments = adjacency['out'].get(ru_plus_segment, [])
                
            logging.debug(f"    -> Upstream Candidates (for RU+): {[str(seg) for seg in upstream_neighbors_segments]}")  # Sprint 6 Fix v12
            logging.debug(f"    -> Downstream Candidates (for RU+): {[str(seg) for seg in downstream_neighbors_segments]}")  # Sprint 6 Fix v12
            
            # Convert OrientedSegment objects to dict format for compatibility with existing code
            upstream_neighbors = [{'node': seg.name, 'orient': seg.orient} for seg in upstream_neighbors_segments]
            downstream_neighbors = [{'node': seg.name, 'orient': seg.orient} for seg in downstream_neighbors_segments]

            # 🆕 Sprint 6 Fix v14: Collect region information for JSON output
            region_data = {
                'node': oriented_region.node_name,
                'orient': oriented_region.orient,
                'start': oriented_region.start,
                'end': oriented_region.end,
                'length': oriented_region.end - oriented_region.start,
                'upstream_candidates': [str(seg) for seg in upstream_neighbors_segments],
                'downstream_candidates': [str(seg) for seg in downstream_neighbors_segments]
            }
            detailed_paths_data[unit_id]['regions'].append(region_data)

            # Add to U_set (🆕 V6: Store OrientedRegion object)
            for u_neighbor in upstream_neighbors:
                U_set.append({
                    'ext_node': u_neighbor['node'],
                    'ext_orient': u_neighbor['orient'],
                    'ru_source_region': oriented_region,  # Sprint 6 Fix v12: hrc_source_region -> ru_source_region
                    'region': region
                })
            
            # Add to D_set (🆕 V6: Store OrientedRegion object)
            for d_neighbor in downstream_neighbors:
                D_set.append({
                    'ext_node': d_neighbor['node'],
                    'ext_orient': d_neighbor['orient'],
                    'ru_source_region': oriented_region,  # Sprint 6 Fix v12: hrc_source_region -> ru_source_region
                    'region': region
                })
        
        # === V7.7 ARCHITECTURE: Unified Path Generation (Original + Swapped) ===
        # Sprint 3 Enhancement: Generate ALL U-H-D combinations
        # Sprint 6 Fix v12: Updated terminology (HRC -> RU)
        # - Original paths: U and D from SAME RU source (path_type='original')
        # - Swapped paths: U and D from DIFFERENT RU sources (path_type='swapped')
        # All paths go through unified validation pipeline for frequency quantification.
        
        paths_for_this_cluster = 0
        original_paths_for_cluster = 0
        swapped_paths_for_cluster = 0
        
        logging.info(f"  Generating ALL Paths (Original + Swapped) for {unit_id}...")  # Sprint 6 Fix v12
        for U in U_set:
            for D in D_set:
                # 🆕 V7.7: Determine path type based on Repeat Unit source (Sprint 6 Fix v12)
                # 🆕 V6: Direct object comparison (cleaner than string comparison)
                if U['ru_source_region'] == D['ru_source_region']:  # Sprint 6 Fix v12
                    path_type = 'original'
                    original_paths_for_cluster += 1
                else:
                    path_type = 'swapped'
                    swapped_paths_for_cluster += 1
                
                # Generate path for BOTH original and swapped
                u_source_repr = str(U['ru_source_region'].segment)  # Sprint 6 Fix v12
                d_source_repr = str(D['ru_source_region'].segment)  # Sprint 6 Fix v12
                
                # 🆕 V7.7: Path ID naming convention (Sprint 6 Fix v12)
                if path_type == 'original':
                    path_id = f"orig_{unit_id}_{u_source_repr}_to_{d_source_repr}"  # Sprint 6 Fix v12
                else:
                    path_id = f"swap_{unit_id}_{u_source_repr}_to_{d_source_repr}"  # Sprint 6 Fix v12

                # === V5.7 REFINED LOGIC: Use FULL sequences, no boundary extraction in Phase 5 ===
                
                # 🆕 V6: Use OrientedRegion properties for cleaner code (Sprint 6 Fix v12)
                u_region_obj = U['ru_source_region']  # Sprint 6 Fix v12
                d_region_obj = D['ru_source_region']  # Sprint 6 Fix v12

                # --- Upstream sequence construction (full length) ---
                u_ext_seq = gfa_sequences[U['ext_node']]
                if U['ext_orient'] == '-':
                    u_ext_seq = reverse_complement(u_ext_seq)
                
                hub_node_seq = gfa_sequences[u_region_obj.node_name]
                
                if u_region_obj.orient == '+':
                    N_IU = hub_node_seq[:u_region_obj.start]
                else:
                    hub_node_len = len(hub_node_seq)
                    hub_node_seq_rc = reverse_complement(hub_node_seq)
                    N_IU = hub_node_seq_rc[:(hub_node_len - u_region_obj.end)]
                
                u_full_seq = u_ext_seq + N_IU
                len_N_IU = len(N_IU)
                actual_u_ext_len = len(u_ext_seq)
                
                # --- Downstream sequence construction (full length) ---
                d_ext_seq = gfa_sequences[D['ext_node']]
                if D['ext_orient'] == '-':
                    d_ext_seq = reverse_complement(d_ext_seq)
                
                hub_node_seq_d = gfa_sequences[d_region_obj.node_name]
                
                if d_region_obj.orient == '+':
                    N_ID = hub_node_seq_d[d_region_obj.end:]
                else:
                    hub_node_len_d = len(hub_node_seq_d)
                    hub_node_seq_d_rc = reverse_complement(hub_node_seq_d)
                    N_ID = hub_node_seq_d_rc[(hub_node_len_d - d_region_obj.start):]
                
                d_full_seq = N_ID + d_ext_seq
                len_N_ID = len(N_ID)
                actual_d_ext_len = len(d_ext_seq)

                # === V5.7 REFINED LOGGING: Reflect full sequence lengths ===
                u_log = f"U({U['ext_node']}{U['ext_orient']}[{actual_u_ext_len}bp] + {u_source_repr}.N_IU[{len_N_IU}bp])"
                d_log = f"D({d_source_repr}.N_ID[{len_N_ID}bp] + {D['ext_node']}{D['ext_orient']}[{actual_d_ext_len}bp])"
                logging.debug(f"    ✓ Path {path_id}: {u_log} -> {unit_id} -> {d_log}")  # Sprint 6 Fix v12
                
                # === V7.7 ENHANCED METADATA: Path dictionary with path_type field ===
                # ✨ FIX v7.5: Prepare parental pair for swapped paths
                # ✨ FIX v7.6: Include orientation information in parental_pair
                if path_type == 'swapped':
                    # Standard format: sorted tuple with node names AND orientations
                    # Format: "node_name+orient" (e.g., "edge_1+", "edge_4-")
                    parental_pair = tuple(sorted([
                        f"{u_region_obj.node_name}{u_region_obj.orient}",
                        f"{d_region_obj.node_name}{d_region_obj.orient}"
                    ]))
                else:
                    parental_pair = None
                
                path = {
                    'path_id': path_id,
                    'path_type': path_type,  # 🆕 V7.7: 'original' or 'swapped'
                    'upstream_node': U['ext_node'],
                    'upstream_orient': U['ext_orient'],
                    'unit_id': unit_id,  # Sprint 7: unified terminology, cluster_id → unit_id
                    'unit_orient': '+',  # Sprint 7: unified terminology, cluster_orient → unit_orient
                    'downstream_node': D['ext_node'],
                    'downstream_orient': D['ext_orient'],
                    'upstream_seq': u_full_seq,
                    'unit_seq': unit_consensus,  # Sprint 7: unified terminology
                    'downstream_seq': d_full_seq,
                    # V5.5 Enhanced Metadata (V6: using OrientedRegion properties)
                    'U_source_node': u_region_obj.node_name,
                    'U_source_orient': u_region_obj.orient,
                    'U_source_N_IU_len': len_N_IU,
                    'U_ext_len': actual_u_ext_len,
                    'D_source_node': d_region_obj.node_name,
                    'D_source_orient': d_region_obj.orient,
                    'D_source_N_ID_len': len_N_ID,
                    'D_ext_len': actual_d_ext_len,
                    'source': path_type,  # 🆕 V7.7: Updated to use path_type
                    # ✨ FIX v7.5: Record RU copy info and parental pair at source
                    'ru_copy_info': {
                        'ru_id': unit_id,
                        'copy_used_for_upstream': u_region_obj.node_name,
                        'copy_used_for_downstream': d_region_obj.node_name,
                        'is_swapped': (path_type == 'swapped'),
                        'parental_pair': parental_pair  # None for original, tuple for swapped
                    }
                }
                
                # 🆕 Sprint 6 Fix v14: Collect path information for JSON output
                path_data = {
                    'path_id': path_id,
                    'path_type': path_type,
                    'host_node': u_region_obj.node_name,
                    'host_orient': u_region_obj.orient,
                    'host_start': u_region_obj.start,
                    'host_end': u_region_obj.end,
                    'upstream': {
                        'node': U['ext_node'],
                        'orient': U['ext_orient'],
                        'length': actual_u_ext_len
                    },
                    'downstream': {
                        'node': D['ext_node'],
                        'orient': D['ext_orient'],
                        'length': actual_d_ext_len
                    },
                    'N_IU': len_N_IU,
                    'N_ID': len_N_ID,
                    'structure_display': f"{u_log} -> {unit_id} -> {d_log}",
                    # ✨ FIX v7.5: Include RU copy info in JSON output
                    'ru_copy_info': {
                        'ru_id': unit_id,
                        'copy_used_for_upstream': u_region_obj.node_name,
                        'copy_used_for_downstream': d_region_obj.node_name,
                        'is_swapped': (path_type == 'swapped'),
                        'parental_pair': parental_pair  # Defined above
                    }
                }
                
                if path_type == 'original':
                    detailed_paths_data[unit_id]['original_paths'].append(path_data)
                else:
                    detailed_paths_data[unit_id]['swapped_paths'].append(path_data)
                
                swapped_paths.append(path)
                paths_for_this_cluster += 1

        logging.info(f"  ✓ {unit_id}: generated {paths_for_this_cluster} paths")  # Sprint 6 Fix v12
        logging.info(f"      - Original paths: {original_paths_for_cluster}")
        logging.info(f"      - Swapped paths: {swapped_paths_for_cluster}")
    
    # 🆕 V7.7: Count total original and swapped paths
    total_original = sum(1 for p in swapped_paths if p.get('path_type') == 'original')
    total_swapped = sum(1 for p in swapped_paths if p.get('path_type') == 'swapped')
    
    logging.info(f"\n📊 Path Generation Summary (V7.7 - Original + Swapped):")
    logging.info(f"  - Total paths generated: {len(swapped_paths)}")
    logging.info(f"  - Original paths: {total_original} (same Repeat Unit source)")
    logging.info(f"  - Swapped paths: {total_swapped} (different Repeat Unit sources)")
    logging.info(f"  ℹ️  All paths will be validated with full bait for frequency quantification")
    
    # 🆕 Sprint 6 Fix v14: Output detailed paths to JSON file for Phase 6
    if output_dir and prefix:
        json_output_path = os.path.join(output_dir, f"{prefix}_detailed_paths.json")
        try:
            with open(json_output_path, 'w', encoding='utf-8') as f:
                json.dump(detailed_paths_data, f, indent=2, ensure_ascii=False)
            logging.info(f"\n  ✓ Detailed paths saved to: {json_output_path}")
            logging.info(f"    - {len(detailed_paths_data)} Repeat Units with complete path information")
        except Exception as e:
            logging.warning(f"  ⚠️  Failed to save detailed paths JSON: {e}")
    else:
        logging.debug(f"  ℹ️  Skipping JSON output (output_dir or prefix not provided)")
    
    return swapped_paths


# ==============================================================================
# 🎯 MAIN FUNCTION: Phase 1-5 Complete Pipeline
# ==============================================================================

def run_phase_1_to_5(gfa_path: str,
    reads_path: str,
    output_dir: str,
    prefix: str,
    threads: int = 4,
    min_identity: float = 0.98,
    min_repeat_len: int = 100,
    word_size: int = 11,
                     boundary_size: int = 3000,
                     keep_intermediate: bool = False,
                     scratch_dir: str = None) -> Dict:
    """
    Phase 1-5 complete pipeline main function (physical migration version)
    
    Complete copy from Phase 1-5 part of run_reconstruct_v2_legacy() function in reconstruct.py.
    
    🔑 V8.0 Integration Notes:
    - This function is called by run_reconstruct_v8() as the "Legacy Core"
    - Phase 4 does NOT split nodes (annotation only)
    - Returns field names aligned with v8.0 expectations
    
    Args:
        gfa_path: Path to input GFA file
        reads_path: Path to reads file (for future validation)
        output_dir: Output directory for results
        prefix: Output file prefix
        threads: Number of threads for BLAST
        min_identity: Minimum identity threshold (default 0.98)
        min_repeat_len: Minimum repeat length (default 100bp)
        word_size: BLAST word size (default 11)
        boundary_size: Anchor region size for bait construction (default 3000bp)
        keep_intermediate: Whether to keep intermediate files
    
    Returns:
        Dictionary containing Phase 1-5 results (v8.0 compatible):
        {
            'repeat_clusters': List of Repeat Units (Sprint 6 Standard),
            'candidate_atomic_paths': List of candidate paths,
            'gfa_sequences': Original GFA sequences (annotated_nodes for v8.0),
            'gfa_links': Original GFA links,
            'split_sequences': Same as gfa_sequences (no splitting in Phase 4),
            'split_links': Same as gfa_links (no splitting in Phase 4),
            
            # Additional metadata (for debugging)
            'existing_paths': List of existing paths from GFA,
            'existing_hub_nodes': Set of existing hub node IDs,
            'blast_hits': List of BLAST hits,
            'all_raw_hits': List of all raw BLAST hits,
        }
    """
    
    # Create an inner scratch directory for Phase 1-5 intermediate files.
    # Use scratch_dir (propagated from the caller's output-based work dir) when
    # provided, so temporary files never land in the system /tmp.
    import tempfile, shutil as _shutil_p15
    _p15_scratch_root = scratch_dir if scratch_dir else output_dir
    os.makedirs(_p15_scratch_root, exist_ok=True)
    work_dir = tempfile.mkdtemp(prefix="mitocart_phase1-5_", dir=_p15_scratch_root)

    # Parse GFA file
    gfa_sequences, gfa_links = parse_gfa(gfa_path)

    if not gfa_sequences:
        logging.error("  ✗ No sequences found in GFA file")
        raise ValueError("Empty GFA file")
    
    # Filter orphan nodes
    orphan_nodes = identify_orphan_nodes(gfa_sequences, gfa_links)
    if orphan_nodes:
        logging.debug(f"  Found {len(orphan_nodes)} orphan nodes: {orphan_nodes}")
        gfa_sequences, gfa_links = filter_orphan_nodes(gfa_sequences, gfa_links, orphan_nodes)
        logging.info(f"  ✓ After orphan filtering: {len(gfa_sequences)} nodes, {len(gfa_links)} links")
    
    # Phase 1: Parse original GFA (one-time read)
    logging.info(f"\n{'='*70}")
    logging.info(f"📂 Phase 1: Parsing original GFA")
    logging.info(f"{'='*70}")
    
    # Store original counts
    original_node_count = len(gfa_sequences)
    original_link_count = len(gfa_links)
    logging.info(f"  ✓ Parsed GFA: {original_node_count} nodes, {original_link_count} links")
    
    # 🆕 Step 1.3: Extract existing paths from GFA (similar to assess path)
    logging.info(f"\n  --- Extracting existing paths from GFA ---")
    existing_paths = extract_existing_paths_from_gfa(gfa_links, gfa_sequences)
    logging.info(f"  ✓ Extracted {len(existing_paths)} existing U-H-D paths")
    
    # 🆕 Step 1.4: Output path details (for verification)
    if existing_paths:
        logging.info(f"\n  Existing paths in GFA:")
        logging.info(f"  {'Path ID':<50} {'Upstream':<15} {'Hub':<15} {'Downstream':<15}")
        logging.info(f"  {'-'*95}")
        for path in existing_paths[:20]:  # Show first 20 paths
            logging.info(f"  {path['path_id']:<50} {path['nodes'][0]:<15} {path['nodes'][1]:<15} {path['nodes'][2]:<15}")
        if len(existing_paths) > 20:
            logging.info(f"  ... and {len(existing_paths) - 20} more paths")
    else:
        logging.warning(f"  ⚠️  No existing paths found in GFA!")
        
    # 🆕 Step 1.5: Identify existing Hub nodes (for comparison with BLAST-identified Hubs)
    logging.info(f"\n  --- Identifying existing Hub nodes (degree > 2) ---")
    from collections import defaultdict
    node_degrees = defaultdict(int)
    for link in gfa_links:
        from_node, from_orient, to_node, to_orient, overlap = link
        node_degrees[from_node] += 1
        node_degrees[to_node] += 1
    
    existing_hubs = {node: degree for node, degree in node_degrees.items() if degree > 2}
    existing_hub_nodes = set(existing_hubs.keys())  # 🆕 Create set for BLAST analysis
    
    if existing_hubs:
        logging.info(f"  ✓ Found {len(existing_hubs)} existing Hub nodes:")
        for hub_node, degree in sorted(existing_hubs.items(), key=lambda x: x[1], reverse=True):
            logging.info(f"    - {hub_node}: degree={degree}")
    else:
        logging.warning(f"  ⚠️  No existing Hub nodes found (all nodes have degree ≤ 2)")
    
    # 🆕 Step 1.6: Save Phase 1 paths (diagnostic mode)
    if keep_intermediate:
        phase1_paths_file = os.path.join(output_dir, f"{prefix}_phase1_existing_paths.tsv")
        save_phase1_paths(existing_paths, phase1_paths_file)
    
    logging.info(f"{'='*70}\n")
    
    # Phase 2: BLAST self-alignment
    blast_hits, all_raw_hits = run_blast_self_alignment(
        gfa_sequences,
        work_dir,
        threads=threads,
        identity_threshold=min_identity,
        min_repeat_len=min_repeat_len,
        word_size=word_size,
        existing_hub_nodes=existing_hub_nodes
    )
    
    logging.info(f"  ✓ BLAST self-alignment: {len(blast_hits)} hits found")
    
    # 🆕 Save BLAST results (all raw hits)
    if keep_intermediate:
        blast_output_all = os.path.join(output_dir, f"{prefix}_blast_hits.tsv")
        save_blast_results(all_raw_hits, blast_output_all, include_all=True)
        
        # 🆕 Also save filtered hits
        blast_output_filtered = os.path.join(output_dir, f"{prefix}_blast_hits_filtered.tsv")
        save_blast_results(blast_hits, blast_output_filtered, include_all=False)
    
    if not blast_hits:
        logging.warning("  ⚠ No repeat regions found. Returning empty results.")
        return {
            # v8.0 expected fields (Sprint 6 Standard)
            'repeat_clusters': [],  # Empty for error case
            'candidate_atomic_paths': [],
            'gfa_sequences': annotated_nodes if 'annotated_nodes' in locals() else {},
            'gfa_links': gfa_links,
            'split_sequences': annotated_nodes if 'annotated_nodes' in locals() else {},
            'split_links': gfa_links,
            
            # Additional metadata
            'existing_paths': existing_paths,
            'existing_hub_nodes': existing_hub_nodes,
            'blast_hits': [],
            'all_raw_hits': all_raw_hits,
            'annotated_nodes': {},
            'candidate_paths': [],
        }
    
    # 🔧 S2.10.3 optimization: Adjust process order
    # New process: Filter → Identify HSP blocks → Deduplicate → Remove Symmetric
    
    # Step 1: Identify HSP blocks (based on filtered hits)
    logging.info(f"\n  🧩 Identifying HSP blocks...")
    single_hsps, hsp_blocks = identify_hsp_blocks(blast_hits)
    
    # 🆕 Save HSP blocks results (all merged blocks + single HSPs)
    if keep_intermediate:
        hsp_blocks_output = os.path.join(output_dir, f"{prefix}_blast_hits_hsp_blocks.tsv")
        save_blast_results(hsp_blocks, hsp_blocks_output, include_all=False, is_hsp_blocks=True)
        logging.info(f"  📄 HSP blocks results saved: {hsp_blocks_output}")
    
    # Step 2: Deduplicate HSP blocks (remove overlaps and symmetric pairs)
    logging.info(f"\n  🔧 Deduplicating HSP blocks...")
    deduplicated_hits = deduplicate_blast_hits(hsp_blocks)
    
    # 🆕 Save final deduplicated results
    if keep_intermediate:
        blast_output_dedup = os.path.join(output_dir, f"{prefix}_blast_hits_deduplicated.tsv")
        save_blast_results(deduplicated_hits, blast_output_dedup, include_all=False, is_deduplicated=True)
        logging.info(f"  📄 Deduplicated BLAST results saved: {blast_output_dedup}")
    
    # Phase 3: Repeat clustering (using deduplicated HSP blocks)
    repeat_clusters = cluster_repeat_units(
        deduplicated_hits,  # 🔧 Use deduplicated HSP blocks
        gfa_sequences,
        identity_threshold=min_identity,
        min_repeat_len=min_repeat_len
    )
    
    if not repeat_clusters:
        logging.warning("\n⚠️  No repeat clusters found with current parameters!")
        logging.warning(f"   - Identity threshold: {min_identity:.2%}")
        logging.warning(f"   - Min repeat length: {min_repeat_len}bp")
        logging.warning(f"   - Total deduplicated hits: {len(deduplicated_hits)}")
        
        if deduplicated_hits:
            identities = [hit['identity'] for hit in deduplicated_hits]
            lengths = [hit['align_length'] for hit in deduplicated_hits]
            logging.warning(f"   - Hit identity range: {min(identities):.2%} - {max(identities):.2%}")
            logging.warning(f"   - Hit length range: {min(lengths)}bp - {max(lengths)}bp")
        
        logging.warning("\n   Possible solutions:")
        logging.warning("   1. Lower --min-identity threshold (e.g., --min-identity 0.90)")
        logging.warning("   2. Lower --min-repeat-len threshold (e.g., --min-repeat-len 500)")
        logging.warning("   3. Check if input GFA has actual repeat structures")
        
        return {
            # v8.0 expected fields
            'repeat_clusters': [],
            'candidate_atomic_paths': [],
            'gfa_sequences': {},
            'gfa_links': gfa_links,
            'split_sequences': {},
            'split_links': gfa_links,
            
            # Additional metadata
            'existing_paths': existing_paths,
            'existing_hub_nodes': existing_hub_nodes,
            'blast_hits': blast_hits,
            'all_raw_hits': all_raw_hits,
            'annotated_nodes': {},
            'repeat_clusters': [],
            'candidate_paths': [],
        }
    
    # 🆕 Save Repeat clustering results
    if repeat_clusters and keep_intermediate:
        clusters_json = os.path.join(output_dir, f"{prefix}_repeat_clusters.json")
        consensus_fasta = os.path.join(output_dir, f"{prefix}_repeat_consensus.fasta")
        save_repeat_clusters(repeat_clusters, clusters_json, consensus_fasta)
    
        # 🆕 Generate Repeat visualization files
        logging.info(f"\n📊 Generating repeat visualization files...")
        
        # Solution 1: Repeat heatmap (TSV data)
        heatmap_tsv = os.path.join(output_dir, f"{prefix}_repeat_heatmap.tsv")
        gfa_node_list = list(gfa_sequences.keys())
        generate_repeat_heatmap(repeat_clusters, gfa_node_list, heatmap_tsv)
        
        # Solution 2: Repeat heatmap (PDF visualization)
        heatmap_pdf = os.path.join(output_dir, f"{prefix}_repeat_heatmap.pdf")
        generate_repeat_heatmap_pdf(heatmap_tsv, heatmap_pdf)
    
        # Solution 3: Bandage BLAST query file
        blast_queries = os.path.join(output_dir, f"{prefix}_repeat_clusters.fasta")
        generate_repeat_blast_queries(repeat_clusters, blast_queries)
    
    # Phase 4: Annotate repeat units (🆕 Refactored - no node splitting)
    annotated_nodes = annotate_repeat_units(
        repeat_clusters,
        gfa_sequences,
        gfa_links
    )
    
    # 🆕 Save node annotation details
    if keep_intermediate:
        annotation_json = os.path.join(output_dir, f"{prefix}_node_annotations.json")
        save_node_annotations(annotated_nodes, annotation_json)
    
    # Phase 5: Generate candidate paths from repeat clusters (🆕 Refactored v2)
    # Sprint 6 Fix v14: Pass output_dir and prefix for JSON output
    candidate_paths = generate_paths_from_repeat_clusters(
        repeat_clusters,
        annotated_nodes,
        gfa_links,
        gfa_sequences,
        boundary_size=boundary_size,
        output_dir=output_dir,
        prefix=prefix
    )
    logging.info(f"  ✓ Generated {len(candidate_paths)} candidate paths")
    for i, path in enumerate(candidate_paths[:5]):  # Show first 5 paths
        logging.debug(f"    Path {i+1}: {path['path_id']}")
    if len(candidate_paths) > 5:
        logging.debug(f"    ... and {len(candidate_paths) - 5} more paths")
    
    # Return Phase 1-5 results (v8.0 compatible field names)
    # 🔑 Phase 4 Refactored: No node splitting, so split_sequences = annotated_nodes
    result = {
        # v8.0 expected fields (Sprint 6: renamed)
        'repeat_clusters': repeat_clusters,
        'candidate_atomic_paths': candidate_paths,
        'gfa_sequences': annotated_nodes,  # v8.0 expects annotated nodes here
        'gfa_links': gfa_links,
        'split_sequences': annotated_nodes,  # Phase 4 refactored: no splitting
        'split_links': gfa_links,  # Phase 4 refactored: no splitting

        # Additional metadata (for debugging and backward compatibility)
        'existing_paths': existing_paths,
        'existing_hub_nodes': existing_hub_nodes,
        'blast_hits': blast_hits,
        'all_raw_hits': all_raw_hits,
        'annotated_nodes': annotated_nodes,
        'candidate_paths': candidate_paths,
    }

    # Clean up the inner scratch directory (contains BLAST self-alignment
    # intermediates). This runs regardless of how the function exits.
    try:
        _shutil_p15.rmtree(work_dir, ignore_errors=True)
    except Exception:
        pass

    return result


# ==============================================================================
# 🔑 MODULE EXPORTS
# ==============================================================================

__all__ = [
    # Phase 1: GFA Loading & Topology Analysis
    'extract_existing_paths_from_gfa',
    'build_adjacency_list',
    'build_oriented_adjacency_list',
    'save_phase1_paths',
    
    # Phase 2: BLAST Self-Alignment & HSP Block Identification
    'run_blast_self_alignment',
    'calculate_overlap_ratio',
    'is_relaxed_symmetric_pair',
    'deduplicate_blast_hits',
    'identify_hsp_blocks',
    'save_blast_results',
    
    # Phase 3: Repeat Clustering (Sprint 6 Refactored)
    'cluster_repeat_units',
    'analyze_repeat_cluster_stats',
    'analyze_node_distribution_stats',
    'analyze_length_distribution_stats',
    'log_repeat_statistics',
    'compute_consensus_sequence',
    'save_repeat_clusters',
    'generate_repeat_heatmap',
    'generate_repeat_heatmap_pdf',
    'generate_repeat_blast_queries',
    
    # Phase 4: Node Annotation (without splitting, Sprint 6 Refactored)
    'annotate_repeat_units',
    'save_node_annotations',
    
    # Phase 5: Atomic Path Generation
    'generate_paths_from_repeat_clusters',
    'normalize_path_direction',
    'reverse_path',
    'find_node_connections',
    'construct_swapped_path',
    'extract_nodes_from_path',
    
    # Main Pipeline Function
    'run_phase_1_to_5',
    
    # Utility Functions
    'natural_sort_key',
]

