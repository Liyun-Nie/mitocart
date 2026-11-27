#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Graph Minimizer Module - Phase 8 (Graph Normalization Layer)
Sprint 8 Fix v8.2: Graph normalization based on original GFA (fixed version)

This module generates a normalized GFA by:
1. Loading the original GFA structure (preserving all backbone edges)
2. Replacing collapsible RUs with virtual nodes
3. Creating weighted edges for virtual nodes
4. Preserving all non-collapsed node connections

Key Fix (v8.2):
- Based on original GFA, not building from scratch
- Preserves backbone topology to avoid graph fragmentation

Author: MitoCart Team
Date: 2026-01-16 (v8.2 refactor)
"""

import logging
import os
from typing import Dict, List, Set, Tuple, Optional
from collections import defaultdict


# ==============================================================================
# GFA Parsing and Generation (v8.2)
# ==============================================================================

def parse_gfa_file(gfa_path: str) -> Tuple[List[Dict], List[Dict]]:
    """
    Parse original GFA file.
    
    Args:
        gfa_path: GFA file path
    
    Returns:
        Tuple of (segments, links)
        - segments: [{'id': 'edge_1', 'seq': '*', 'length': 6179, ...}, ...]
        - links: [{'from': 'edge_1', 'from_orient': '+', 'to': 'edge_8', 'to_orient': '-', ...}, ...]
    """
    segments = []
    links = []
    
    with open(gfa_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            
            fields = line.split('\t')
            
            if fields[0] == 'S':
                # Segment line: S  edge_1  seq  LN:i:6179  ...
                seg = {
                    'id': fields[1],
                    'seq': fields[2] if len(fields) > 2 else '*',
                    'tags': {}
                }
                
                # Parse optional tags
                for tag in fields[3:]:
                    if ':' in tag:
                        key, value = tag.split(':', 1)
                        seg['tags'][key] = value
                
                # Extract length
                if 'LN' in seg['tags']:
                    try:
                        seg['length'] = int(seg['tags']['LN'].split(':')[-1])
                    except:
                        seg['length'] = len(seg['seq']) if seg['seq'] != '*' else 0
                else:
                    seg['length'] = len(seg['seq']) if seg['seq'] != '*' else 0
                
                segments.append(seg)
            
            elif fields[0] == 'L':
                # Link line: L  edge_1  +  edge_8  -  0M  RC:i:18
                link = {
                    'from': fields[1],
                    'from_orient': fields[2],
                    'to': fields[3],
                    'to_orient': fields[4],
                    'cigar': fields[5] if len(fields) > 5 else '0M',
                    'tags': {}
                }
                
                # Parse optional tags
                for tag in fields[6:]:
                    if ':' in tag:
                        key, value = tag.split(':', 1)
                        link['tags'][key] = value
                
                links.append(link)
    
    return segments, links


def get_physical_copies_from_ru(state: 'MitoGraphState', ru_id: str) -> List[str]:
    """
    Get list of physical copy nodes for RU.
    
    Args:
        state: MitoGraphState object (if available)
        ru_id: RU ID
    
    Returns:
        List of physical copy nodes with orientation (e.g., ['edge_1+', 'edge_4-'])
    """
    if hasattr(state, 'repeat_units') and ru_id in state.repeat_units:
        return state.repeat_units[ru_id].get('physical_copies', [])
    return []


def extract_node_from_copy(copy_str: str) -> str:
    """
    Extract pure node name from copy string (remove orientation).
    
    Args:
        copy_str: e.g., 'edge_1+' or 'edge_4-'
    
    Returns:
        Node name without orientation (e.g., 'edge_1')
    """
    return copy_str.rstrip('+-')


# ==============================================================================
# Core Functions (v8.2 Refactored)
# ==============================================================================

def identify_collapsible_nodes_legacy(state: 'MitoGraphState', min_support: int = 3) -> Dict:
    """
    ⚠️ LEGACY: Old identification logic (v8.0-8.1), deprecated.
    
    v8.2 now uses PathReconstructor's ru_summary results.
    """
    """
    Identify repeat units that should be collapsed into virtual nodes.
    
    Folding Criteria (User Requirements):
    1. RU has >= 2 physical copies
    2. At least one swapped path with support >= min_support
    3. When swapped path is supported, collapse corresponding original + swapped RU copies
    
    Args:
        state: Unified MitoGraphState object
        min_support: Minimum support threshold (default: 3, should match --min-support)
    
    Returns:
        collapsible_nodes: {
            'RU4': {
                'ru_id': 'RU4',
                'physical_copies': ['edge_1+', 'edge_4-', 'edge_11-'],
                'reason': 'recombination',
                'swapped_paths': [path_42, path_43],
                'original_paths': [path_44, path_45, ...],
                'total_support': 89
            }
        }
    """
    logging.info(f"\n{'='*70}")
    logging.info("Step 1: Graph Minimization - Identify Collapsible Nodes")
    logging.info(f"{'='*70}\n")
    logging.info(f"Folding criteria:")
    logging.info(f"  - Physical copies >= 2")
    logging.info(f"  - Swapped path support >= {min_support}")
    logging.info("")
    
    collapsible_nodes = {}
    
    # Group paths by RU
    ru_paths = defaultdict(list)
    for path_id, path in state.paths.items():
        ru_id = path.get('ru_id', '')
        if ru_id and ru_id.startswith('RU'):
            ru_paths[ru_id].append(path)
    
    # Analyze each RU
    for ru_id, paths in ru_paths.items():
        if ru_id not in state.repeat_units:
            continue
        
        ru_info = state.repeat_units[ru_id]
        physical_copies = ru_info.get('physical_copies', [])
        
        # Check criterion 1: >= 2 physical copies
        if len(physical_copies) < 2:
            continue
        
        # Separate paths by type
        original_paths = []
        swapped_paths = []
        
        for path in paths:
            # Check if path is validated and has sufficient support
            if not path.get('is_validated', False):
                continue
            
            support = path.get('support_count', 0)
            if support < min_support:
                continue
            
            # Classify by config_type or path_type
            config_type = path.get('config_type', path.get('path_type', 'unknown'))
            
            if config_type == 'swapped':
                swapped_paths.append(path)
            elif config_type == 'original':
                original_paths.append(path)
        
        # Check criterion 2: At least one swapped path with support >= min_support
        if not swapped_paths:
            continue
        
        # This RU should be collapsed
        total_support = sum(p.get('support_count', 0) for p in original_paths + swapped_paths)
        
        collapsible_nodes[ru_id] = {
            'ru_id': ru_id,
            'physical_copies': physical_copies,
            'consensus_length': ru_info.get('consensus_length', 0),
            'reason': 'recombination',
            'swapped_paths': swapped_paths,
            'original_paths': original_paths,
            'total_support': total_support,
            'num_swapped': len(swapped_paths),
            'num_original': len(original_paths)
        }
        
        logging.info(f"✓ {ru_id} marked for collapsing:")
        logging.info(f"  - Physical copies: {len(physical_copies)} ({', '.join(physical_copies)})")
        logging.info(f"  - Original paths: {len(original_paths)} (total support: {sum(p.get('support_count', 0) for p in original_paths)})")
        logging.info(f"  - Swapped paths: {len(swapped_paths)} (total support: {sum(p.get('support_count', 0) for p in swapped_paths)})")
        logging.info(f"  - Reason: Recombination detected (swapped paths >= {min_support})")
        logging.info("")
    
    if not collapsible_nodes:
        logging.info("No RUs meet collapsing criteria (no swapped paths with sufficient support)")
    else:
        logging.info(f"Summary: {len(collapsible_nodes)} RU(s) will be collapsed")
    
    return collapsible_nodes


def build_collapsed_graph_v2(
    original_gfa_path: str,
    state: 'MitoGraphState',
    collapsible_rus: Set[str],
    validated_paths: List[Dict],
    min_support: int = 3,
    split_points: Dict[str, List[int]] = None
) -> str:
    """
    Generate collapsed graph (v8.6 refactored version).
    
    Key improvements:
    1. Split backbone nodes based on split_points (Fix v8.6)
    2. Based on original GFA, preserve backbone edges to avoid graph fragmentation
    
    Generation logic:
    1. Load original GFA (preserve all backbone edges)
    2. Identify collapsed nodes
    3. ✨ Split backbone nodes at specified coordinates (Fix v8.6)
    4. Create virtual nodes (replace collapsed RU copies)
    5. Add weighted edges for virtual nodes (based on validated paths)
    6. Filter and update original edges (using split node names)
    
    Args:
        original_gfa_path: Original GFA file path
        state: MitoGraphState object (for getting RU information)
        collapsible_rus: Set of RU IDs to collapse (from PathReconstructor)
        validated_paths: All validated paths (from PathReconstructor)
        min_support: Minimum support threshold
        split_points: Node split point dictionary {'edge_1+': [209, 2], 'edge_6-': [2223]}
    
    Returns:
        GFA content as string
    """
    logging.info(f"\n{'='*70}")
    logging.info("Step 2: Graph Normalization")
    logging.info(f"{'='*70}\n")
    
    split_points = split_points or {}
    
    # Step 1: Load original GFA
    logging.info(f"Loading original GFA: {original_gfa_path}")
    original_segments, original_links = parse_gfa_file(original_gfa_path)
    logging.info(f"  ✓ Loaded {len(original_segments)} segments, {len(original_links)} links\n")
    
    # Step 2: Identify collapsed nodes (extract pure node names)
    collapsed_nodes = set()
    for ru_id in collapsible_rus:
        if ru_id in state.repeat_units:
            physical_copies = state.repeat_units[ru_id].get('physical_copies', [])
            for copy in physical_copies:
                node_name = extract_node_from_copy(copy)
                collapsed_nodes.add(node_name)
    
    logging.info(f"Identifying collapsed nodes:")
    logging.info(f"  - Collapsible RUs: {len(collapsible_rus)} ({', '.join(sorted(collapsible_rus))})")
    logging.info(f"  - Physical nodes to collapse: {len(collapsed_nodes)} ({', '.join(sorted(collapsed_nodes))})\n")
    
    # ✨ Fix v8.6: Step 2.5: Split backbone nodes
    node_mapping = {}
    if split_points:
        # ✨ Fix v8.12: Convert matrix format to dictionary format for split_backbone_nodes
        # split_points format: {'upstream': [['edge_1+', 210], ...], 'downstream': [...]}
        split_points_dict = {}
        
        # Process upstream split points
        for node_orient, coord in split_points.get('upstream', []):
            if node_orient not in split_points_dict:
                split_points_dict[node_orient] = []
            split_points_dict[node_orient].append(coord)
        
        # Process downstream split points
        for node_orient, coord in split_points.get('downstream', []):
            if node_orient not in split_points_dict:
                split_points_dict[node_orient] = []
            split_points_dict[node_orient].append(coord)
        
        logging.info("Splitting backbone nodes at identified coordinates:")
        processed_segments, node_mapping = split_backbone_nodes(
            original_segments, split_points_dict, original_gfa_path
        )
        logging.info(f"  ✓ Node splitting complete\n")
    else:
        logging.info("No split points identified, using original segments\n")
        processed_segments = original_segments
        # Build identity mapping
        for seg in original_segments:
            for orient in ['+', '-']:
                node_mapping[(seg['id'], orient, 'start')] = seg['id']
                node_mapping[(seg['id'], orient, 'end')] = seg['id']
    
    # Step 3: Create virtual nodes
    new_segments = []
    
    for ru_id in sorted(collapsible_rus):
        if ru_id not in state.repeat_units:
            continue
        
        ru_info = state.repeat_units[ru_id]
        virtual_node = f"{ru_id}_collapsed"
        consensus_len = ru_info.get('consensus_length', 0)
        num_copies = len(ru_info.get('physical_copies', []))
        
        segment_line = (f"S\t{virtual_node}\t*\t"
                       f"LN:i:{consensus_len}\t"
                       f"CO:Z:Collapsed repeat unit from {num_copies} physical copies")
        new_segments.append(segment_line)
        
        logging.info(f"Creating virtual node: {virtual_node}")
        logging.info(f"  - Consensus length: {consensus_len} bp")
        logging.info(f"  - Physical copies: {num_copies} ({', '.join(ru_info.get('physical_copies', []))})")
    
    logging.info("")
    
    # Step 4: Add non-collapsed nodes (using split segments)
    logging.info("Adding non-collapsed nodes...")
    non_collapsed_count = 0
    
    for seg in processed_segments:
        if seg['id'] not in collapsed_nodes:
            # Preserve split segment
            tags_str = '\t'.join([f"{k}:{v}" for k, v in seg.get('tags', {}).items()])
            segment_line = f"S\t{seg['id']}\t{seg['seq']}"
            if tags_str:
                segment_line += f"\t{tags_str}"
            new_segments.append(segment_line)
            non_collapsed_count += 1
    
    logging.info(f"  ✓ Added {non_collapsed_count} non-collapsed nodes\n")
    
    # Step 5: Create weighted edges for virtual nodes (based on validated paths)
    logging.info("Creating weighted edges for virtual nodes...")
    
    # Group paths by RU
    ru_to_paths = defaultdict(list)
    for path in validated_paths:
        # Get RU ID
        ru_id = path.get('unit_id', '')
        if not ru_id and path.get('unit_sequence'):
            # Block path, skip for now (Block does not collapse single RU)
            continue
        
        if ru_id in collapsible_rus:
            ru_to_paths[ru_id].append(path)
    
    # Create weighted edges for each collapsed RU
    virtual_links = []
    
    for ru_id in sorted(collapsible_rus):
        paths = ru_to_paths.get(ru_id, [])
        if not paths:
            continue
        
        virtual_node = f"{ru_id}_collapsed"
        
        # Aggregate connection weights
        connections = defaultdict(int)
        
        for path in paths:
            support = path.get('support_count', 0)
            if support < min_support:
                continue
            
            u_node = path.get('upstream_node', '')
            u_orient = path.get('upstream_orient', '+')
            d_node = path.get('downstream_node', '')
            d_orient = path.get('downstream_orient', '+')
            
            if not u_node or not d_node:
                continue
            
            # Incoming edge: upstream -> virtual_node
            in_key = (u_node, u_orient, virtual_node, '+')
            connections[in_key] += support
            
            # Outgoing edge: virtual_node -> downstream
            out_key = (virtual_node, '+', d_node, d_orient)
            connections[out_key] += support
        
        # Create GFA links
        for (from_node, from_orient, to_node, to_orient), weight in sorted(connections.items()):
            link_line = (f"L\t{from_node}\t{from_orient}\t"
                        f"{to_node}\t{to_orient}\t"
                        f"0M\tSC:i:{weight}")
            virtual_links.append(link_line)
    
    logging.info(f"  ✓ Created {len(virtual_links)} weighted edges for virtual nodes\n")
    
    # Step 6: Update original backbone edges (using split node names)
    logging.info("Updating backbone edges with split nodes...")
    preserved_links = []
    filtered_count = 0
    updated_count = 0
    
    for link in original_links:
        from_node = link['from']
        to_node = link['to']
        from_orient = link['from_orient']
        to_orient = link['to_orient']
        
        # Check if involves collapsed nodes
        if from_node in collapsed_nodes or to_node in collapsed_nodes:
            filtered_count += 1
            continue
        
        # ✨ Fix v8.6: Use node_mapping to update node names
        # Connect from node's 'end' to target node's 'start'
        mapped_from = node_mapping.get((from_node, from_orient, 'end'), from_node)
        mapped_to = node_mapping.get((to_node, to_orient, 'start'), to_node)
        
        if mapped_from != from_node or mapped_to != to_node:
            updated_count += 1
        
        # Preserve/update edge
        tags_str = '\t'.join([f"{k}:{v}" for k, v in link.get('tags', {}).items()])
        link_line = f"L\t{mapped_from}\t{from_orient}\t{mapped_to}\t{to_orient}\t{link['cigar']}"
        if tags_str:
            link_line += f"\t{tags_str}"
        preserved_links.append(link_line)
    
    logging.info(f"  ✓ Preserved {len(preserved_links)} backbone edges")
    logging.info(f"  ✓ Updated {updated_count} edges to reference split nodes")
    logging.info(f"  ✓ Filtered {filtered_count} edges involving collapsed nodes\n")
    
    # Step 7: Assemble GFA
    gfa_header = "H\tVN:Z:1.0"
    gfa_content = gfa_header + "\n"
    gfa_content += "\n".join(new_segments) + "\n"
    gfa_content += "\n".join(virtual_links + preserved_links) + "\n"
    
    logging.info(f"✓ Collapsed graph constructed:")
    logging.info(f"  - Total segments: {len(new_segments)}")
    logging.info(f"  - Virtual nodes: {len(collapsible_rus)}")
    logging.info(f"  - Total links: {len(virtual_links) + len(preserved_links)}")
    logging.info(f"    • Virtual node edges: {len(virtual_links)}")
    logging.info(f"    • Backbone edges: {len(preserved_links)}")
    
    return gfa_content


def write_collapsed_gfa(gfa_content: str, output_path: str):
    """
    Write collapsed GFA content to file.
    
    Args:
        gfa_content: GFA format string
        output_path: Output file path
    """
    with open(output_path, 'w') as f:
        f.write(gfa_content)
    
    logging.info(f"\n✓ Collapsed GFA saved to: {output_path}")


def build_and_write_collapsed_graph_v2(
    original_gfa_path: str,
    state: 'MitoGraphState',
    collapsible_rus: Set[str],
    validated_paths: List[Dict],
    output_path: str,
    min_support: int = 3,
    split_points: Dict[str, list] = None
):
    """
    Convenience function: Build and write collapsed graph (v8.6).
    
    Args:
        original_gfa_path: Original GFA file path
        state: MitoGraphState object
        collapsible_rus: Set of RU IDs to collapse
        validated_paths: All validated paths
        output_path: Output GFA file path
        min_support: Minimum support threshold
        split_points: Node split point dictionary {'edge_1+': [209, 2], 'edge_6-': [2223]}
    """
    if not collapsible_rus:
        logging.warning("  No RUs marked for collapsing. Copying original GFA...")
        # Copy original GFA
        import shutil
        shutil.copy(original_gfa_path, output_path)
        logging.info(f"  ✓ Original GFA copied to: {output_path}")
        return
    
    gfa_content = build_collapsed_graph_v2(
        original_gfa_path=original_gfa_path,
        state=state,
        collapsible_rus=collapsible_rus,
        validated_paths=validated_paths,
        min_support=min_support,
        split_points=split_points or {}
    )
    write_collapsed_gfa(gfa_content, output_path)


# ==============================================================================
# Helper Functions
# ==============================================================================

def split_backbone_nodes(
    original_segments: List[Dict],
    split_points: Dict[str, List[int]],
    original_gfa_path: str
) -> Tuple[List[Dict], Dict[str, str]]:
    """
    ✨ Fix v8.6: Split backbone nodes at specified coordinates
    
    Args:
        original_segments: List of original Segments
        split_points: Split point dictionary {'edge_1+': [209, 2], 'edge_6-': [2223]}
        original_gfa_path: Original GFA file path (for reading sequences)
    
    Returns:
        Tuple[List[Dict], Dict[str, str]]:
            - List of split Segments
            - Node mapping table {('edge_1', '+', 'end'): 'edge_1_seg1', ...}
    
    Example:
        edge_1 (6179bp) split at [2, 209] ->
          - edge_1_seg0 [0-2bp]
          - edge_1_seg1 [2-209bp]
          - edge_1_seg2 [209-6179bp]
    """
    from collections import defaultdict
    
    # First, normalize split_points, remove orientation markers
    normalized_splits = defaultdict(set)
    for node_with_orient, coords in split_points.items():
        # Extract node name (remove +/-)
        node_name = node_with_orient.rstrip('+-')
        for coord in coords:
            normalized_splits[node_name].add(coord)
    
    # Read original GFA to get sequences
    sequences = {}
    try:
        with open(original_gfa_path, 'r') as f:
            for line in f:
                if line.startswith('S\t'):
                    fields = line.strip().split('\t')
                    if len(fields) >= 3:
                        sequences[fields[1]] = fields[2]
    except Exception as e:
        logging.warning(f"Could not read sequences from GFA: {e}")
    
    new_segments = []
    node_mapping = {}  # {('edge_1', '+', 'start'): 'edge_1_seg0', ('edge_1', '+', 'end'): 'edge_1_seg2'}
    
    for seg in original_segments:
        node_id = seg['id']
        
        # Check if splitting is needed
        if node_id not in normalized_splits or not normalized_splits[node_id]:
            new_segments.append(seg)
            # Record mapping for unsplit nodes
            for orient in ['+', '-']:
                node_mapping[(node_id, orient, 'start')] = node_id
                node_mapping[(node_id, orient, 'end')] = node_id
            continue
        
        # Need to split
        coords = sorted(normalized_splits[node_id])
        seq = sequences.get(node_id, '*')
        original_len = seg.get('length', len(seq) if seq != '*' else 0)
        
        logging.info(f"  Splitting {node_id} ({original_len}bp) at positions: {coords}")
        
        # Split by coordinates
        prev = 0
        sub_segments = []
        
        for i, coord in enumerate(coords):
            # Create sub-node
            sub_id = f"{node_id}_seg{i}"
            sub_seq = seq[prev:coord] if seq != '*' else '*'
            sub_len = coord - prev
            
            new_seg = {
                'id': sub_id,
                'seq': sub_seq,
                'length': sub_len,
                'tags': {
                    'LN': f'i:{sub_len}',
                    'CO': f'Z:Split from {node_id} [{prev}-{coord}bp]'
                }
            }
            sub_segments.append(new_seg)
            prev = coord
        
        # Last segment
        sub_id = f"{node_id}_seg{len(coords)}"
        sub_seq = seq[prev:] if seq != '*' else '*'
        sub_len = len(sub_seq) if seq != '*' else (original_len - prev)
        new_seg = {
            'id': sub_id,
            'seq': sub_seq,
            'length': sub_len,
            'tags': {
                'LN': f'i:{sub_len}',
                'CO': f'Z:Split from {node_id} [{prev}-{original_len}bp]'
            }
        }
        sub_segments.append(new_seg)
        
        new_segments.extend(sub_segments)
        
        # Build node mapping
        # Forward (+): start -> first sub-node, end -> last sub-node
        node_mapping[(node_id, '+', 'start')] = sub_segments[0]['id']
        node_mapping[(node_id, '+', 'end')] = sub_segments[-1]['id']
        
        # Reverse (-): start -> last sub-node, end -> first sub-node
        node_mapping[(node_id, '-', 'start')] = sub_segments[-1]['id']
        node_mapping[(node_id, '-', 'end')] = sub_segments[0]['id']
        
        logging.info(f"    -> Created {len(sub_segments)} segments: {', '.join([s['id'] for s in sub_segments])}")
    
    return new_segments, node_mapping


def extract_connection_signature(path: Dict) -> Tuple[str, str, str, str]:
    """
    Extract connection signature from path.
    
    Args:
        path: Path dictionary
    
    Returns:
        Tuple of (upstream_node, upstream_orient, downstream_node, downstream_orient)
    """
    return (
        path.get('upstream_node', ''),
        path.get('upstream_orient', '+'),
        path.get('downstream_node', ''),
        path.get('downstream_orient', '+')
    )


def validate_gfa_format(gfa_content: str) -> bool:
    """
    Validate GFA format (basic checks).
    
    Args:
        gfa_content: GFA format string
    
    Returns:
        True if valid, False otherwise
    """
    lines = gfa_content.strip().split('\n')
    
    if not lines:
        return False
    
    # Check header
    if not lines[0].startswith('H'):
        logging.warning("GFA missing header line")
        return False
    
    # Check for at least one segment
    has_segment = any(line.startswith('S\t') for line in lines)
    if not has_segment:
        logging.warning("GFA has no segment lines")
        return False
    
    return True
