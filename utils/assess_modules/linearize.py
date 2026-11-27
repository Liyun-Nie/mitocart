#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Graph Linearization Module for MitoCart

Automatically identifies repeat-mediating hub nodes by comparing their DP (depth)
to their neighbors, then duplicates ("doubles") them so that the reconstruct module
can detect them as RU pairs and enumerate original + swapped paths.

Algorithm:
    1. Parse GFA with full tag preservation (DP, LN, LB, etc.)
    2. Compute undirected degree for every node
    3. For each hub (degree > 2), compute DP / mean(neighbor DP)
    4. If ratio >= threshold, create a copy node with identical sequence and
       duplicate ALL links (no link redistribution)
    5. Write the linearized GFA

Date: 2026-03-23
"""

import os
import sys
import re
import logging
from collections import defaultdict
from typing import Dict, List, Tuple, Optional, Set


# ==============================================================================
# GFA Parsing with Full Tag Preservation
# ==============================================================================

def parse_gfa_with_tags(gfa_path: str) -> dict:
    """
    Parse a GFA file, preserving all optional tags on S and L lines.

    Returns:
        dict with keys:
            'segments': {node_id: {'seq': str, 'tags': [(key, type_char, value), ...]}}
            'links':    [(from_node, from_orient, to_node, to_orient, overlap, [(key, type_char, value), ...])]
            'header':   [raw header lines]
            'other':    [raw lines that are not H/S/L]
    """
    segments = {}
    links = []
    header_lines = []
    other_lines = []

    if not os.path.exists(gfa_path):
        raise FileNotFoundError(f"GFA file not found: {gfa_path}")

    with open(gfa_path, 'r') as f:
        for line_no, line in enumerate(f, 1):
            line = line.rstrip('\n\r')
            if not line:
                continue

            parts = line.split('\t')
            record_type = parts[0]

            if record_type == 'H':
                header_lines.append(line)

            elif record_type == 'S':
                if len(parts) < 3:
                    logging.warning(f"GFA line {line_no}: S record has {len(parts)} fields (need >=3), skipped")
                    continue
                node_id = parts[1]
                seq = parts[2]
                tags = _parse_tags(parts[3:])
                segments[node_id] = {'seq': seq, 'tags': tags}

            elif record_type == 'L':
                if len(parts) < 6:
                    logging.warning(f"GFA line {line_no}: L record has {len(parts)} fields (need >=6), skipped")
                    continue
                from_node, from_orient, to_node, to_orient, overlap = parts[1:6]
                tags = _parse_tags(parts[6:])
                links.append((from_node, from_orient, to_node, to_orient, overlap, tags))

            else:
                other_lines.append(line)

    return {
        'segments': segments,
        'links': links,
        'header': header_lines,
        'other': other_lines
    }


def _parse_tags(fields: List[str]) -> List[Tuple[str, str, str]]:
    """Parse GFA optional tag fields (TAG:TYPE:VALUE) into a list of tuples."""
    tags = []
    for field in fields:
        match = re.match(r'^([A-Za-z][A-Za-z0-9]):([AifZJHB]):(.*)$', field)
        if match:
            tags.append((match.group(1), match.group(2), match.group(3)))
    return tags


def _get_tag_value(tags: List[Tuple[str, str, str]], key: str) -> Optional[str]:
    """Retrieve the value string for a given tag key, or None."""
    for k, t, v in tags:
        if k == key:
            return v
    return None


def _set_tag_value(tags: List[Tuple[str, str, str]], key: str, type_char: str, value: str) -> List[Tuple[str, str, str]]:
    """Return a new tag list with the given key set (replaced or appended)."""
    new_tags = [(k, t, v) for k, t, v in tags if k != key]
    new_tags.append((key, type_char, value))
    return new_tags


def _format_tags(tags: List[Tuple[str, str, str]]) -> str:
    """Format tag tuples back into tab-separated GFA tag fields."""
    if not tags:
        return ''
    return '\t' + '\t'.join(f'{k}:{t}:{v}' for k, t, v in tags)


# ==============================================================================
# Doubling Candidate Identification
# ==============================================================================

def identify_doubling_candidates(
    segments: Dict[str, dict],
    links: List[tuple],
    dp_ratio_threshold: float = 1.5
) -> List[dict]:
    """
    Identify nodes that should be doubled based on degree and DP ratio.

    Criteria (both must be met):
        1. Undirected degree > 2 (hub node)
        2. DP / mean(neighbor DP) >= dp_ratio_threshold

    Self-loop nodes are excluded from doubling.

    Returns:
        List of dicts: [{'node': str, 'dp': float, 'degree': int,
                         'neighbor_dp_mean': float, 'dp_ratio': float}]
    """
    # Build undirected degree and neighbor sets
    degree = defaultdict(int)
    neighbors = defaultdict(set)
    self_loop_nodes = set()

    for from_node, from_orient, to_node, to_orient, overlap, tags in links:
        degree[from_node] += 1
        degree[to_node] += 1
        if from_node == to_node:
            self_loop_nodes.add(from_node)
        else:
            neighbors[from_node].add(to_node)
            neighbors[to_node].add(from_node)

    # Extract DP values
    dp_values = {}
    for node_id, seg in segments.items():
        dp_str = _get_tag_value(seg['tags'], 'DP')
        if dp_str is not None:
            try:
                dp_values[node_id] = float(dp_str)
            except ValueError:
                pass

    if not dp_values:
        logging.info("  No DP tags found in GFA segments. Skipping doubling analysis.")
        return []

    # Evaluate each hub node
    candidates = []
    analysis_rows = []

    for node_id in sorted(segments.keys()):
        node_degree = degree.get(node_id, 0)
        if node_degree <= 2:
            continue

        if node_id in self_loop_nodes:
            analysis_rows.append({
                'node': node_id, 'dp': dp_values.get(node_id, 0),
                'degree': node_degree, 'neighbor_dp_mean': 0,
                'dp_ratio': 0, 'action': 'SKIP (self-loop)'
            })
            continue

        node_dp = dp_values.get(node_id)
        if node_dp is None:
            analysis_rows.append({
                'node': node_id, 'dp': 0, 'degree': node_degree,
                'neighbor_dp_mean': 0, 'dp_ratio': 0, 'action': 'SKIP (no DP)'
            })
            continue

        neighbor_dps = [dp_values[n] for n in neighbors[node_id] if n in dp_values]
        if not neighbor_dps:
            analysis_rows.append({
                'node': node_id, 'dp': node_dp, 'degree': node_degree,
                'neighbor_dp_mean': 0, 'dp_ratio': 0, 'action': 'SKIP (no neighbor DP)'
            })
            continue

        neighbor_mean = sum(neighbor_dps) / len(neighbor_dps)
        ratio = node_dp / neighbor_mean if neighbor_mean > 0 else 0

        if ratio >= dp_ratio_threshold:
            candidates.append({
                'node': node_id, 'dp': node_dp, 'degree': node_degree,
                'neighbor_dp_mean': neighbor_mean, 'dp_ratio': ratio
            })
            analysis_rows.append({
                'node': node_id, 'dp': node_dp, 'degree': node_degree,
                'neighbor_dp_mean': neighbor_mean, 'dp_ratio': ratio, 'action': 'DOUBLE'
            })
        else:
            analysis_rows.append({
                'node': node_id, 'dp': node_dp, 'degree': node_degree,
                'neighbor_dp_mean': neighbor_mean, 'dp_ratio': ratio, 'action': 'KEEP'
            })

    # Log analysis table
    logging.info("\n--- Node Doubling Analysis ---")
    logging.info(f"  {'Node':<20s} {'DP':>8s} {'Degree':>8s} {'Nbr_DP_Mean':>13s} {'DP_Ratio':>10s} {'Action':<20s}")
    for row in analysis_rows:
        logging.info(
            f"  {row['node']:<20s} {row['dp']:>8.1f} {row['degree']:>8d} "
            f"{row['neighbor_dp_mean']:>13.1f} {row['dp_ratio']:>10.2f} {row['action']:<20s}"
        )

    return candidates


# ==============================================================================
# Doubling Execution
# ==============================================================================

def perform_doubling(
    segments: Dict[str, dict],
    links: List[tuple],
    candidates: List[dict]
) -> Tuple[Dict[str, dict], List[tuple]]:
    """
    Create copy nodes and duplicate all links for each candidate.

    For each candidate node X:
        - Add segment X_copy with identical sequence and tags, DP halved
        - Update X's DP to DP/2
        - For every link involving X, create an identical link with X replaced by X_copy

    Returns:
        (new_segments, new_links)
    """
    import copy as copy_module

    candidate_nodes = {c['node'] for c in candidates}
    new_segments = {}
    doubled_info = []

    # Copy all existing segments, adjusting DP for candidates
    for node_id, seg in segments.items():
        new_seg = copy_module.deepcopy(seg)
        if node_id in candidate_nodes:
            dp_str = _get_tag_value(seg['tags'], 'DP')
            if dp_str:
                half_dp = float(dp_str) / 2.0
                new_seg['tags'] = _set_tag_value(new_seg['tags'], 'DP', 'f', str(half_dp))
        new_segments[node_id] = new_seg

    # Create copy segments
    for c in candidates:
        node_id = c['node']
        copy_id = f"{node_id}_copy"
        orig_seg = segments[node_id]
        copy_seg = copy_module.deepcopy(orig_seg)
        dp_str = _get_tag_value(orig_seg['tags'], 'DP')
        if dp_str:
            half_dp = float(dp_str) / 2.0
            copy_seg['tags'] = _set_tag_value(copy_seg['tags'], 'DP', 'f', str(half_dp))
        new_segments[copy_id] = copy_seg
        doubled_info.append((node_id, copy_id))

    # Duplicate links: for each original link, keep it, and also create variants
    # where candidate nodes are replaced by their copies
    new_links = []
    for link in links:
        from_node, from_orient, to_node, to_orient, overlap, tags = link

        # Collect substitution variants for from_node and to_node
        from_variants = [from_node]
        if from_node in candidate_nodes:
            from_variants.append(f"{from_node}_copy")

        to_variants = [to_node]
        if to_node in candidate_nodes:
            to_variants.append(f"{to_node}_copy")

        for fv in from_variants:
            for tv in to_variants:
                new_links.append((fv, from_orient, tv, to_orient, overlap, list(tags)))

    # Deduplicate links (same from/orient/to/orient/overlap)
    seen = set()
    deduped_links = []
    for link in new_links:
        key = (link[0], link[1], link[2], link[3], link[4])
        if key not in seen:
            seen.add(key)
            deduped_links.append(link)

    # Log summary
    logging.info("\n--- Doubling Summary ---")
    if doubled_info:
        node_list = ', '.join(f"{orig} -> {orig} + {cp}" for orig, cp in doubled_info)
        logging.info(f"  Nodes doubled: {len(doubled_info)} ({node_list})")
        logging.info(f"  Total segments: {len(segments)} -> {len(new_segments)}")
        logging.info(f"  Total links: {len(links)} -> {len(deduped_links)}")
    else:
        logging.info("  No nodes doubled")

    return new_segments, deduped_links


# ==============================================================================
# GFA Output
# ==============================================================================

def write_linearized_gfa(
    output_path: str,
    segments: Dict[str, dict],
    links: List[tuple],
    header_lines: List[str],
    other_lines: List[str]
) -> None:
    """Write segments and links to a GFA file with all tags preserved."""
    with open(output_path, 'w') as f:
        # Header
        if header_lines:
            for h in header_lines:
                f.write(h + '\n')
        else:
            f.write("H\tVN:Z:1.0\n")

        # Segments (sorted for reproducibility)
        for node_id in sorted(segments.keys()):
            seg = segments[node_id]
            tag_str = _format_tags(seg['tags'])
            f.write(f"S\t{node_id}\t{seg['seq']}{tag_str}\n")

        # Links
        for link in links:
            from_node, from_orient, to_node, to_orient, overlap, tags = link
            tag_str = _format_tags(tags)
            f.write(f"L\t{from_node}\t{from_orient}\t{to_node}\t{to_orient}\t{overlap}{tag_str}\n")

        # Other lines
        for line in other_lines:
            f.write(line + '\n')


# ==============================================================================
# Main Entry Point
# ==============================================================================

def run_linearize_graph(args) -> bool:
    """
    Main entry point for the linearize graph command.

    Args:
        args: argparse Namespace with:
            - gfa: input GFA path
            - output: output GFA path
            - dp_ratio: DP ratio threshold (default 1.5)
            - dry_run: if True, only report without writing output
    """
    logging.basicConfig(
        level=logging.INFO,
        format='%(message)s'
    )

    gfa_path = args.gfa
    output_path = args.output
    dp_ratio = getattr(args, 'dp_ratio', 1.5)
    dry_run = getattr(args, 'dry_run', False)

    print(f"\n{'='*60}")
    print(f"  MitoCart Linearize Graph (Auto-Doubling)")
    print(f"{'='*60}")
    print(f"  Input GFA:    {gfa_path}")
    print(f"  Output GFA:   {output_path}")
    print(f"  DP ratio:     {dp_ratio}")
    print(f"  Dry run:      {dry_run}")
    print()

    # Step 1: Parse GFA
    logging.info("--- Step 1: Parsing GFA with tags ---")
    gfa_data = parse_gfa_with_tags(gfa_path)
    segments = gfa_data['segments']
    links = gfa_data['links']

    logging.info(f"  Segments: {len(segments)}")
    logging.info(f"  Links:    {len(links)}")

    # Step 2: Identify candidates
    logging.info("\n--- Step 2: Identifying doubling candidates ---")
    try:
        candidates = identify_doubling_candidates(segments, links, dp_ratio)
    except ValueError as e:
        logging.error(f"  {e}")
        return False

    if not candidates:
        logging.info("\n  No nodes meet doubling criteria.")
        if not dry_run:
            logging.info(f"  Copying input GFA to output unchanged.")
            write_linearized_gfa(output_path, segments, links,
                                 gfa_data['header'], gfa_data['other'])
            logging.info(f"  Output: {output_path}")
        return True

    logging.info(f"\n  Candidates for doubling: {len(candidates)}")
    for c in candidates:
        logging.info(f"    - {c['node']}: DP={c['dp']:.1f}, degree={c['degree']}, "
                     f"neighbor_mean={c['neighbor_dp_mean']:.1f}, ratio={c['dp_ratio']:.2f}")

    if dry_run:
        logging.info("\n  [DRY-RUN] No output written.")
        return True

    # Step 3: Perform doubling
    logging.info("\n--- Step 3: Performing doubling ---")
    new_segments, new_links = perform_doubling(segments, links, candidates)

    # Step 4: Write output
    logging.info("\n--- Step 4: Writing linearized GFA ---")
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
    write_linearized_gfa(output_path, new_segments, new_links,
                         gfa_data['header'], gfa_data['other'])
    logging.info(f"  Output: {output_path}")

    print(f"\nLinearization complete.")
    return True


__all__ = [
    'parse_gfa_with_tags',
    'identify_doubling_candidates',
    'perform_doubling',
    'write_linearized_gfa',
    'run_linearize_graph'
]
