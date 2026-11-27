#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Graph Pruning Module for MitoCart

This module implements graph pruning functionality for the two-stage v3.0 workflow.
It creates high-confidence skeleton graphs by removing low-support connections
based on path-assess results.
"""

import os
import sys
import csv

from ..common import parse_gfa, validate_file_exists


# ==============================================================================
# Graph Pruning Functions (New v3.0 Workflow)
# ==============================================================================

def parse_hub_support_data(support_file_path, min_support_threshold):
    """
    Parse path-assess TSV output and identify supported hubs based on threshold.
    
    v2.0 Logic: Hub-centric filtering with user-defined support threshold.
    
    Args:
        support_file_path (str): Path to the TSV file from path-assess
        min_support_threshold (int): Minimum support count threshold
        
    Returns:
        tuple: (supported_hubs_set, all_hubs_set, path_summary)
    """
    supported_hubs = set()
    all_hubs = set()
    path_summary = {
        'total_paths': 0,
        'supported_paths': 0,
        'high_support_paths': 0,
        'low_support_paths': 0
    }
    
    try:
        with open(support_file_path, 'r') as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                path_summary['total_paths'] += 1
                
                anchor_node = row['anchor_node']
                support_count = int(row['support_count'])
                # Support both "True/False" and "Yes/No" formats for compatibility
                is_supported_str = row['is_supported'].lower()
                is_supported = is_supported_str in ['true', 'yes']
                
                # Add to all hubs (this hub was tested)
                all_hubs.add(anchor_node)
                
                # Check if path meets criteria
                if is_supported and support_count >= min_support_threshold:
                    supported_hubs.add(anchor_node)
                    path_summary['high_support_paths'] += 1
                    print(f"    ✓ Hub {anchor_node} has high-support path (count: {support_count})")
                elif is_supported:
                    path_summary['low_support_paths'] += 1
                    print(f"    ○ Hub {anchor_node} has low-support path (count: {support_count}, below threshold {min_support_threshold})")
                
                if is_supported:
                    path_summary['supported_paths'] += 1
        
        print(f"  ✓ Path analysis summary:")
        print(f"    Total paths tested: {path_summary['total_paths']}")
        print(f"    Supported paths: {path_summary['supported_paths']}")
        print(f"    High-support paths (≥{min_support_threshold}): {path_summary['high_support_paths']}")
        print(f"    Low-support paths (<{min_support_threshold}): {path_summary['low_support_paths']}")
        print(f"  ✓ Hub summary:")
        print(f"    All tested hubs: {sorted(all_hubs)}")
        print(f"    Hubs with high-support paths: {sorted(supported_hubs)}")
        
        return supported_hubs, all_hubs, path_summary
        
    except Exception as e:
        print(f"  ✗ Failed to parse support file: {e}")
        return set(), set(), {}


def filter_gfa_by_hub_support(gfa_file_path, supported_hubs, all_hubs):
    """
    Filter GFA connections using v2.0 Hub-centric logic with support threshold.
    
    v2.0 Logic:
    - Keep ALL links that don't involve any tested hub nodes (simple regions)
    - For links involving tested hubs: only keep if the hub has high-support paths
    
    Args:
        gfa_file_path (str): Path to input GFA file
        supported_hubs (set): Hub nodes with high-support paths
        all_hubs (set): All hub nodes that were tested
        
    Returns:
        tuple: (nodes_dict, filtered_links_list, filtering_stats)
    """
    nodes = {}
    all_links = []
    filtered_links = []
    
    filtering_stats = {
        'simple_links': 0,
        'hub_links_kept': 0,
        'hub_links_removed': 0,
        'removed_hubs': set()
    }
    
    # Parse original GFA file
    print("  Parsing original GFA file...")
    with open(gfa_file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
                
            if line.startswith('S\t'):
                parts = line.split('\t')
                node_id = parts[1]
                sequence = parts[2]
                tags = parts[3:] if len(parts) > 3 else []
                nodes[node_id] = (sequence, tags)
            elif line.startswith('L\t'):
                parts = line.split('\t')
                if len(parts) >= 5:
                    from_node, from_orient, to_node, to_orient, cigar = parts[1:6]
                    all_links.append((from_node, from_orient, to_node, to_orient, cigar))
    
    print(f"  ✓ Found {len(nodes)} nodes and {len(all_links)} links in original GFA")
    
    # Apply v2.0 filtering logic
    print("  Applying v2.0 Hub-centric filtering...")
    
    for link in all_links:
        from_node, from_orient, to_node, to_orient, cigar = link
        
        # Check if this link involves any tested hub
        involves_hub = from_node in all_hubs or to_node in all_hubs
        
        if not involves_hub:
            # Simple link (no hubs involved) - ALWAYS keep
            filtered_links.append(link)
            filtering_stats['simple_links'] += 1
        else:
            # Link involves at least one tested hub - check if any involved hub is supported
            hub_is_supported = (from_node in supported_hubs or to_node in supported_hubs)
            
            if hub_is_supported:
                # Keep link: at least one involved hub has high support
                filtered_links.append(link)
                filtering_stats['hub_links_kept'] += 1
                print(f"    ✓ Kept hub link: {from_node}({from_orient}) -> {to_node}({to_orient})")
            else:
                # Remove link: all involved hubs lack sufficient support
                filtering_stats['hub_links_removed'] += 1
                # Track which hubs are being filtered out
                if from_node in all_hubs:
                    filtering_stats['removed_hubs'].add(from_node)
                if to_node in all_hubs:
                    filtering_stats['removed_hubs'].add(to_node)
                print(f"    ✗ Removed low-support hub link: {from_node}({from_orient}) -> {to_node}({to_orient})")
    
    print(f"  ✓ v2.0 Filtering results:")
    print(f"    Simple links (always kept): {filtering_stats['simple_links']}")
    print(f"    Hub links kept (high support): {filtering_stats['hub_links_kept']}")
    print(f"    Hub links removed (low support): {filtering_stats['hub_links_removed']}")
    print(f"    Total links in pruned graph: {len(filtered_links)}")
    if filtering_stats['removed_hubs']:
        print(f"    Hubs filtered out: {sorted(filtering_stats['removed_hubs'])}")
    
    return nodes, filtered_links, filtering_stats


# ==============================================================================
# Link-Level Pruning (Sprint 29 - Architecture Upgrade)
# ==============================================================================

def parse_link_support_data(support_file_path):
    """
    Parse link-level assess TSV output.

    Supports both Sprint 29 (7-column) and Sprint 30 (10-column) formats.
    When ``repeat_ambiguous`` / ``unique_support`` columns are present the
    effective support for filtering is ``unique_support`` for ambiguous links.

    Returns:
        dict: {(from_node, from_orient, to_node, to_orient): effective_support}
    """
    link_support = {}
    ambiguous_count = 0
    try:
        with open(support_file_path, 'r') as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                key = (row['from_node'], row['from_orient'],
                       row['to_node'], row['to_orient'])
                is_ambiguous = row.get('repeat_ambiguous', 'False').strip()
                if is_ambiguous in ('True', 'true', '1'):
                    effective = int(row.get('unique_support',
                                           row['support_count']))
                    ambiguous_count += 1
                else:
                    effective = int(row['support_count'])
                link_support[key] = effective
        print(f"  Parsed {len(link_support)} link support entries")
        if ambiguous_count:
            print(f"  Repeat-ambiguous links (using unique_support): {ambiguous_count}")
        return link_support
    except Exception as e:
        print(f"  Failed to parse link support file: {e}")
        return {}


def filter_gfa_by_link_support(gfa_file_path, link_support_map, min_support):
    """
    Filter GFA links based on per-link support counts.

    Policy:
    - link with support_count >= min_support  -> keep
    - link with support_count < min_support   -> remove
    - link NOT in link_support_map (untested)  -> conservatively keep

    Args:
        gfa_file_path (str): Input GFA path.
        link_support_map (dict): {(from, orient, to, orient): support}.
        min_support (int): Minimum support threshold.

    Returns:
        tuple: (nodes_dict, filtered_links, filtering_stats)
    """
    nodes = {}
    all_links = []
    filtered_links = []
    removed_links = []
    stats = {
        'kept_high_support': 0,
        'kept_untested': 0,
        'removed_low_support': 0,
        'removed_details': []
    }

    print("  Parsing original GFA file...")
    with open(gfa_file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('S\t'):
                parts = line.split('\t')
                seq = parts[2]
                tags = parts[3:] if len(parts) > 3 else []
                nodes[parts[1]] = (seq, tags)
            elif line.startswith('L\t'):
                parts = line.split('\t')
                if len(parts) >= 6:
                    all_links.append(tuple(parts[1:6]))

    print(f"  Found {len(nodes)} nodes and {len(all_links)} links in original GFA")
    print(f"  Applying link-level filtering (min_support={min_support})...")

    for link in all_links:
        from_node, from_orient, to_node, to_orient, cigar = link
        key = (from_node, from_orient, to_node, to_orient)

        if key not in link_support_map:
            filtered_links.append(link)
            stats['kept_untested'] += 1
        elif link_support_map[key] >= min_support:
            filtered_links.append(link)
            stats['kept_high_support'] += 1
            print(f"    Kept: {from_node}({from_orient}) -> {to_node}({to_orient}) "
                  f"support={link_support_map[key]}")
        else:
            stats['removed_low_support'] += 1
            removed_links.append(link)
            stats['removed_details'].append(
                f"{from_node}({from_orient}) -> {to_node}({to_orient}) "
                f"support={link_support_map[key]}")
            print(f"    Removed: {from_node}({from_orient}) -> {to_node}({to_orient}) "
                  f"support={link_support_map[key]} < {min_support}")

    print(f"  Link-level filtering results:")
    print(f"    Kept (high support): {stats['kept_high_support']}")
    print(f"    Kept (untested, conservative): {stats['kept_untested']}")
    print(f"    Removed (low support): {stats['removed_low_support']}")
    print(f"    Total links in pruned graph: {len(filtered_links)}")

    return nodes, filtered_links, stats, removed_links, all_links


def _detect_tsv_format(support_file_path):
    """
    Auto-detect whether the TSV is hub-level or link-level by inspecting the header.

    Returns:
        str: 'link' or 'hub'
    """
    with open(support_file_path, 'r') as f:
        header = f.readline().strip()
    if 'from_node' in header and 'to_node' in header:
        return 'link'
    return 'hub'


def _remove_orphan_segments(nodes_dict, filtered_links):
    """Remove segments with no remaining links (degree-0 orphans).

    Returns:
        tuple: (cleaned_nodes_dict, removed_node_ids)
    """
    connected = set()
    for link in filtered_links:
        connected.add(link[0])  # from_node
        connected.add(link[2])  # to_node

    removed = set()
    cleaned = {}
    for node_id, seq in nodes_dict.items():
        if node_id in connected:
            cleaned[node_id] = seq
        else:
            removed.add(node_id)

    return cleaned, removed


def _get_connected_components(nodes, links):
    """Compute connected components of an undirected graph via BFS.

    Args:
        nodes: iterable of node IDs.
        links: list of link tuples (from_node, from_orient, to_node, to_orient, cigar).

    Returns:
        list[set]: Each set is a connected component of node IDs.
    """
    from collections import deque

    adj = {n: set() for n in nodes}
    for link in links:
        u, v = link[0], link[2]
        if u in adj and v in adj:
            adj[u].add(v)
            adj[v].add(u)

    visited = set()
    components = []
    for n in nodes:
        if n in visited:
            continue
        comp = set()
        queue = deque([n])
        while queue:
            cur = queue.popleft()
            if cur in visited:
                continue
            visited.add(cur)
            comp.add(cur)
            for nb in adj[cur]:
                if nb not in visited:
                    queue.append(nb)
        components.append(comp)
    return components


def _ensure_graph_connectivity(nodes_dict, filtered_links, removed_links,
                               link_support_map, original_links):
    """Restore removed edges to maintain graph connectivity.

    If pruning broke the graph into more connected components than the
    original, re-add removed edges (highest support first) that bridge
    different components until connectivity is restored.

    If *all* edges were removed (empty graph), fall back to the original
    graph and emit a warning.

    Args:
        nodes_dict: dict of node_id -> (sequence, tags) or sequence.
        filtered_links: list of kept link tuples after filtering.
        removed_links: list of link tuples that were removed by filtering.
        link_support_map: dict {(from, orient, to, orient): support}.
        original_links: list of all original link tuples before filtering.

    Returns:
        tuple: (final_filtered_links, restored_count, was_fallback)
    """
    all_node_ids = set(nodes_dict.keys())

    if not filtered_links:
        print("  ⚠ All links removed by pruning – falling back to original graph")
        return list(original_links), 0, True

    orig_components = _get_connected_components(all_node_ids, original_links)
    curr_components = _get_connected_components(all_node_ids, filtered_links)

    if len(curr_components) <= len(orig_components):
        return filtered_links, 0, False

    print(f"  ⚠ Connectivity broken: {len(orig_components)} component(s) → "
          f"{len(curr_components)} component(s)")
    print(f"    Attempting to restore bridging edges...")

    def _support_of(link):
        key = (link[0], link[1], link[2], link[3])
        return link_support_map.get(key, 0)

    candidates = sorted(removed_links, key=_support_of, reverse=True)

    restored = 0
    result_links = list(filtered_links)

    for link in candidates:
        cur_comps = _get_connected_components(all_node_ids, result_links)
        if len(cur_comps) <= len(orig_components):
            break

        u, v = link[0], link[2]
        u_comp = v_comp = None
        for comp in cur_comps:
            if u in comp:
                u_comp = comp
            if v in comp:
                v_comp = comp
        if u_comp is not None and v_comp is not None and u_comp is not v_comp:
            result_links.append(link)
            restored += 1
            sup = _support_of(link)
            print(f"    ✓ Restored: {link[0]}({link[1]}) -> {link[2]}({link[3]}) "
                  f"support={sup}")

    if restored > 0:
        final_comps = _get_connected_components(all_node_ids, result_links)
        print(f"    Restored {restored} edge(s), components: {len(final_comps)}")

    return result_links, restored, False


def write_pruned_gfa(output_path, nodes_dict, filtered_links):
    """
    Write the pruned GFA file with filtered connections.

    Orphan segments (degree-0 after link filtering) are automatically
    removed to prevent dangling nodes in downstream modules.
    
    Args:
        output_path (str): Path for output GFA file
        nodes_dict (dict): Dictionary of node_id -> sequence OR node_id -> (sequence, tags_list)
        filtered_links (list): List of filtered link tuples
    """
    nodes_dict, removed_nodes = _remove_orphan_segments(nodes_dict, filtered_links)
    if removed_nodes:
        print(f"  Removed {len(removed_nodes)} orphan segment(s): {sorted(removed_nodes)}")

    try:
        with open(output_path, 'w') as f:
            f.write("H\tVN:Z:1.0\n")
            
            for node_id in sorted(nodes_dict.keys()):
                value = nodes_dict[node_id]
                if isinstance(value, tuple):
                    sequence, tags = value
                    tag_str = '\t' + '\t'.join(tags) if tags else ''
                else:
                    sequence = value
                    tag_str = ''
                f.write(f"S\t{node_id}\t{sequence}{tag_str}\n")
            
            for link in filtered_links:
                from_node, from_orient, to_node, to_orient, cigar = link
                f.write(f"L\t{from_node}\t{from_orient}\t{to_node}\t{to_orient}\t{cigar}\n")
        
        print(f"  Successfully wrote pruned GFA to: {output_path}")
        print(f"    Nodes: {len(nodes_dict)}, Links: {len(filtered_links)}")
        
    except Exception as e:
        print(f"  Failed to write pruned GFA: {e}")
        sys.exit(1)


def run_prune_graph(args):
    """
    Entry point for graph pruning.

    Automatically detects the TSV format (link-level vs hub-level) and
    applies the corresponding filtering strategy.

    v3.0 (Sprint 29): Link-level pruning with per-link support counts.
    v2.0: Hub-centric pruning (backward compatible).
    """
    print("\n=== MitoCart Graph Pruning v3.0 ===")
    print("-" * 70)

    if not os.path.exists(args.gfa):
        print(f"Error: GFA file not found: {args.gfa}")
        sys.exit(1)

    if not os.path.exists(args.support_file):
        print(f"Error: Support file not found: {args.support_file}")
        sys.exit(1)

    print(f"Input GFA: {args.gfa}")
    print(f"Support file: {args.support_file}")
    print(f"Minimum support threshold: {args.min_support}")
    print(f"Output: {args.output}")

    tsv_format = _detect_tsv_format(args.support_file)
    print(f"Detected TSV format: {tsv_format}")
    print()

    # ------------------------------------------------------------------
    # Link-level pruning (Sprint 29)
    # ------------------------------------------------------------------
    if tsv_format == 'link':
        print("Step 1/4: Parsing link support data")
        print("-" * 50)
        link_support_map = parse_link_support_data(args.support_file)

        if not link_support_map:
            print("Error: No link support data found")
            sys.exit(1)

        print(f"\nStep 2/4: Filtering GFA by link support")
        print("-" * 50)
        nodes_dict, filtered_links, stats, removed_links, all_links = \
            filter_gfa_by_link_support(
                args.gfa, link_support_map, args.min_support
            )

        print(f"\nStep 3/4: Graph connectivity protection")
        print("-" * 50)
        filtered_links, restored_count, was_fallback = \
            _ensure_graph_connectivity(
                nodes_dict, filtered_links, removed_links,
                link_support_map, all_links
            )
        if was_fallback:
            stats['connectivity_fallback'] = True
            print("  Graph fell back to original (all links restored)")
        elif restored_count > 0:
            stats['connectivity_restored'] = restored_count
        else:
            print("  ✓ Graph connectivity preserved")

        print(f"\nStep 4/4: Writing pruned GFA")
        print("-" * 50)
        write_pruned_gfa(args.output, nodes_dict, filtered_links)

        total_original = (stats['kept_high_support'] +
                          stats['kept_untested'] +
                          stats['removed_low_support'])
        print(f"\n  Link-level pruning completed")
        print(f"  Support threshold: {args.min_support}")
        print(f"  Links in original graph: {total_original}")
        print(f"  Links in pruned graph: {len(filtered_links)}")
        effective_removed = stats['removed_low_support'] - restored_count
        if was_fallback:
            effective_removed = 0
        print(f"  Links removed: {effective_removed}")
        if restored_count > 0:
            print(f"  Links restored (connectivity): {restored_count}")
        if stats['removed_details']:
            print(f"  Removed links:")
            for detail in stats['removed_details']:
                print(f"    - {detail}")
        print(f"  Output: {args.output}")
        print(f"  Ready for reconstruction: mitocart reconstruct --gfa {args.output}")
        return

    # ------------------------------------------------------------------
    # Hub-centric pruning (legacy v2.0)
    # ------------------------------------------------------------------
    print("Step 1/3: Analyzing hub support with threshold")
    print("-" * 50)
    supported_hubs, all_hubs, path_summary = parse_hub_support_data(
        args.support_file, args.min_support
    )

    if not all_hubs:
        print("Error: No hub nodes found in support file")
        sys.exit(1)

    print(f"\nStep 2/3: Filtering GFA connections")
    print("-" * 50)
    nodes_dict, filtered_links, filtering_stats = filter_gfa_by_hub_support(
        args.gfa, supported_hubs, all_hubs
    )

    print("\nStep 3/3: Writing pruned GFA")
    print("-" * 50)
    write_pruned_gfa(args.output, nodes_dict, filtered_links)

    total_original = (filtering_stats['simple_links'] +
                      filtering_stats['hub_links_kept'] +
                      filtering_stats['hub_links_removed'])
    print(f"\n  Hub-centric pruning completed")
    print(f"  Support threshold: {args.min_support}")
    print(f"  Hubs tested: {len(all_hubs)}")
    print(f"  Hubs with high support: {len(supported_hubs)}")
    print(f"  Hubs filtered out: {len(filtering_stats['removed_hubs'])}")
    print(f"  Links in original graph: {total_original}")
    print(f"  Links in pruned graph: {len(filtered_links)}")
    print(f"  Links removed: {filtering_stats['hub_links_removed']}")
    print(f"  Output: {args.output}")
    print(f"  Ready for reconstruction: mitocart reconstruct --gfa {args.output}")