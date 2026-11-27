"""
Topology Builder Module - Phase 6 (Syntenic Block Construction)

Sprint 6 Standard - Layer 2 (Topology Construction Layer)
Author: Core Engineer (Claude Code)
Date: 2025-12-26 (Metro Carriage Model Refactoring)

🚄 Metro Carriage Model:
- Syntenic Block = Super RepeatUnit (conservative module)
- Physical Connection = Chain Coupling
- Path Generation = Route Planning
- Architecture Consistency with Phase 5

This module provides:
Phase 6: Syntenic Block construction (Sprint 6 Standard)
- Step 1: Extract Repeat Chains from JSON
- Step 2: Identify Syntenic Blocks
- Step 3: Build Syntenic Path Candidates

Dependencies: graph_core, repeat_processor
"""

import logging
import json
import os
from typing import Dict, List, Tuple, Set
from collections import defaultdict


# ==============================================================================
# Module-level thresholds
# ==============================================================================
MAX_DFS_DEPTH = 20  # safety depth limit for chain DFS traversal

# ==============================================================================
# Helper Functions (Sprint 6 Refactoring)
# ==============================================================================

def filter_nested_units(units: List[Dict]) -> Tuple[List[Dict], Dict]:
    """
    Filter out nested repeat units (keep backbone only).
    Removes smaller units completely contained within larger ones.
    
    Sprint 6 Fix v5: Extracted as reusable helper to avoid code duplication.
    ✨ FIX v7.5: Now returns nesting map for downstream use.
    
    Args:
        units: List of repeat unit dicts with 'start', 'end', 'unit_id', 'node'
    
    Returns:
        backbone_units: List of non-nested units
        nesting_map: {
            'RU4@edge_1': [
                {
                    'nested_in_ru': 'RU0',
                    'nested_in_node': 'edge_1',
                    'parent_range': [1122, 5192],
                    'child_range': [1767, 1945]
                }
            ],
            ...
        }
        BUG-4 Fix: value is now a list to support multiple nesting entries
        for the same RU on the same node (e.g. RU1 nested in RU0 at two
        different physical locations on edge_2).
    
    Example:
        >>> units = [
        ...     {'unit_id': 'RU0', 'start': 1122, 'end': 5192, 'node': 'edge_1'},
        ...     {'unit_id': 'RU4', 'start': 1767, 'end': 1945, 'node': 'edge_1'},  # nested in RU0
        ...     {'unit_id': 'RU5', 'start': 1852, 'end': 1995, 'node': 'edge_1'}   # nested in RU0
        ... ]
        >>> backbone, nesting_map = filter_nested_units(units)
        >>> [u['unit_id'] for u in backbone]
        ['RU0']
        >>> 'RU4@edge_1' in nesting_map
        True
    """
    if len(units) < 2:
        return units, {}
        
    sorted_units = sorted(units, key=lambda x: x['start'])
    backbone_units = []
    nesting_map = {}
    
    for i, ru_a in enumerate(sorted_units):
        is_nested = False
        for j, ru_b in enumerate(sorted_units):
            if i == j: 
                continue
            
            len_a = ru_a['end'] - ru_a['start']
            len_b = ru_b['end'] - ru_b['start']
            
            # Check if ru_a is completely contained within ru_b
            if (ru_a['start'] >= ru_b['start'] and 
                ru_a['end'] <= ru_b['end'] and 
                len_a < len_b):
                is_nested = True
                unit_id_a = ru_a.get('unit_id', '')
                unit_id_b = ru_b.get('unit_id', '')
                node = ru_a.get('node', '')
                
                # BUG-4 Fix: use list to store multiple nesting entries per key
                nesting_key = f"{unit_id_a}@{node}"
                nesting_entry = {
                    'nested_in_ru': unit_id_b,
                    'nested_in_node': ru_b.get('node', node),
                    'parent_range': [ru_b['start'], ru_b['end']],
                    'child_range': [ru_a['start'], ru_a['end']],
                    'type': 'nested'
                }
                if nesting_key not in nesting_map:
                    nesting_map[nesting_key] = []
                nesting_map[nesting_key].append(nesting_entry)
                
                logging.debug(f"      Filtering nested: {unit_id_a} "
                             f"[{ru_a['start']}:{ru_a['end']}] inside "
                             f"{unit_id_b} [{ru_b['start']}:{ru_b['end']}]")
                break
        
        if not is_nested:
            backbone_units.append(ru_a)
    
    # BUG-6 Fix: detect partial overlap between different RUs on the same node.
    # Unlike full containment (nested), overlapping units stay in backbone but
    # get recorded so Phase 8 can make informed Rep/Red-RU choices.
    for i, ru_a in enumerate(backbone_units):
        for j, ru_b in enumerate(backbone_units):
            if i >= j:
                continue
            if ru_a.get('unit_id') == ru_b.get('unit_id'):
                continue
            if ru_a.get('node') != ru_b.get('node'):
                continue
            
            overlap = min(ru_a['end'], ru_b['end']) - max(ru_a['start'], ru_b['start'])
            if overlap > 0:
                len_a = ru_a['end'] - ru_a['start']
                len_b = ru_b['end'] - ru_b['start']
                smaller, larger = (ru_a, ru_b) if len_a <= len_b else (ru_b, ru_a)
                nesting_key = f"{smaller['unit_id']}@{smaller['node']}"
                overlap_entry = {
                    'nested_in_ru': larger['unit_id'],
                    'nested_in_node': larger['node'],
                    'parent_range': [larger['start'], larger['end']],
                    'child_range': [smaller['start'], smaller['end']],
                    'type': 'overlap',
                    'overlap_bp': overlap
                }
                if nesting_key not in nesting_map:
                    nesting_map[nesting_key] = []
                nesting_map[nesting_key].append(overlap_entry)
                logging.debug(f"      Overlap detected: {smaller['unit_id']} "
                             f"[{smaller['start']}:{smaller['end']}] overlaps with "
                             f"{larger['unit_id']} [{larger['start']}:{larger['end']}] "
                             f"({overlap}bp)")
            
    return backbone_units, nesting_map


# ==============================================================================
# Sprint 6 Refactored Functions - Syntenic Block Logic
# ==============================================================================

def extract_repeat_chains_from_json(
    detailed_paths_data: Dict,
    gap_threshold: int = 30,
    nested_gap_threshold: int = 100
) -> Tuple[List, Dict]:
    """
    Sprint 6 Fix v14: Extract Single Node Repeat Chains from Phase 5 JSON data.
    ✨ FIX v7.5: Now also returns global nesting map.
    ✨ Sprint 19: Two-layer chain construction -- backbone chains + nested RU chains.
    
    This function replaces the old extract_repeat_chains for Step 1a.
    It directly uses Phase 5's region information without re-parsing annotated_nodes.
    
    Logic:
    1. Collect all RU regions and group by node.
    2. Layer 1 (Backbone): Filter nested units, build chains with gap_threshold.
    3. Layer 2 (Nested): Build supplementary chains from filtered-out nested RUs
       using nested_gap_threshold, giving globally-nested RUs a chance to form
       Syntenic Blocks independently of their parent RUs.
    
    Args:
        detailed_paths_data: Phase 5 JSON output
        gap_threshold: Maximum gap between adjacent backbone RUs (bp)
        nested_gap_threshold: Maximum gap between adjacent nested RUs (bp).
            Larger than gap_threshold because nested RUs often overlap.
    
    Returns:
        chains: List of RepeatChain objects (only multi-unit chains)
        global_nesting_map: Aggregated nesting relationships from all nodes
    """
    from .graph_core import RepeatUnit, RepeatChain, OrientedSegment
    from collections import defaultdict
    
    logging.debug("\n    Extracting single-node chains from JSON data...")
    
    # 1. Collect all RU regions, group by node
    node_to_raw_units = defaultdict(list)
    
    for unit_id, unit_data in detailed_paths_data.items():
        for region in unit_data['regions']:
            # Construct raw dict for filter_nested_units
            raw_unit = {
                'unit_id': unit_id,
                'node': region['node'],
                'start': region['start'],
                'end': region['end'],
                'orient': region.get('orient', '+')
            }
            node_to_raw_units[region['node']].append(raw_unit)
            
    # 2. Layer 1 (Backbone): Filter and build chains within each node
    backbone_chains = []
    global_nesting_map = {}  # ✨ FIX v7.5: Collect nesting info from all nodes
    node_nested_units_map = {}  # Sprint 19: Collect filtered-out nested RUs per node
    
    for node_name in sorted(node_to_raw_units.keys()):
        raw_units = node_to_raw_units[node_name]
        
        # 2a. Filter nested units
        # ✨ FIX v7.5: Use new signature that returns nesting map
        filtered_units, node_nesting_map = filter_nested_units(raw_units)
        
        # ✨ FIX v7.5: Merge node nesting map into global map
        global_nesting_map.update(node_nesting_map)
        
        # Sprint 19: Collect filtered-out nested RUs for Layer 2
        if len(filtered_units) < len(raw_units):
            logging.debug(f"      [Node {node_name}] Filtered {len(raw_units) - len(filtered_units)} nested units (kept {len(filtered_units)})")
            filtered_keys = {(u['unit_id'], u['start'], u['end']) for u in filtered_units}
            nested_only = [u for u in raw_units
                           if (u['unit_id'], u['start'], u['end']) not in filtered_keys]
            if nested_only:
                node_nested_units_map[node_name] = nested_only
        
        # 2b. Convert to RepeatUnit objects
        units = []
        for u in filtered_units:
            ru = RepeatUnit(
                segment=OrientedSegment(u['node'], u['orient']),
                start=u['start'],
                end=u['end'],
                unit_id=u['unit_id']
            )
            units.append(ru)

        if not units:
            continue

        # Sprint 42 F-1 (fix): A single node can host RUs on both '+' and '-'
        # strands (e.g. edge_4 carries RU5/6/7 on '-' and RU4 on '+').
        # The old approach of using units[0].orient as a node-wide direction
        # caused '-' strand RUs to be sorted ascending when the first unit
        # happened to be '+'.  Fix: group by orient, sort each group
        # independently, then build chains within each orient group.
        orient_groups: dict = defaultdict(list)
        for ru in units:
            orient_groups[ru.orient].append(ru)

        # 2c. Build chains — one pass per orient group
        for orient_key in sorted(orient_groups.keys()):
            orient_units = orient_groups[orient_key]
            if orient_key == '-':
                orient_units.sort(key=lambda u: u.start, reverse=True)
            else:
                orient_units.sort(key=lambda u: u.start)

            logging.debug(
                f"      [Node {node_name}] orient={orient_key}: "
                + ' -> '.join(u.unit_id for u in orient_units)
            )

            current_chain = [orient_units[0]]

            for i in range(1, len(orient_units)):
                prev_unit = orient_units[i - 1]
                curr_unit = orient_units[i]

                # Gap along strand direction
                if orient_key == '-':
                    gap = prev_unit.start - curr_unit.end
                else:
                    gap = curr_unit.start - prev_unit.end

                if -gap_threshold <= gap <= gap_threshold:
                    current_chain.append(curr_unit)
                else:
                    if len(current_chain) >= 2:
                        chain = RepeatChain(units=current_chain, primary_node=node_name)
                        backbone_chains.append(chain)
                    current_chain = [curr_unit]

            if len(current_chain) >= 2:
                chain = RepeatChain(units=current_chain, primary_node=node_name)
                backbone_chains.append(chain)
    
    logging.info(f"      ✓ Layer 1 (Backbone): Extracted {len(backbone_chains)} chains")
    
    if backbone_chains:
        logging.info("\n    Single Node Chains (Backbone):")
        header = "      | Node      | Chain Signature          | RU Count | Span (bp) | Gaps (bp)     |"
        separator = "      |" + "-"*11 + "|" + "-"*26 + "|" + "-"*10 + "|" + "-"*11 + "|" + "-"*15 + "|"
        logging.info(header)
        logging.info(separator)
        
        for chain in backbone_chains:
            sig = ' -> '.join([u.unit_id for u in chain.units])
            gaps = [chain.units[i+1].start - chain.units[i].end 
                    for i in range(len(chain.units)-1)]
            gap_str = ', '.join([str(g) for g in gaps])
            
            logging.info(f"      | {chain.primary_node:<9} | {sig:<24} | "
                        f"{len(chain.units):<8} | {chain.length():<9} | {gap_str:<13} |")
    
    # 3. Layer 2 (Nested): Build supplementary chains from filtered-out nested RUs
    nested_chains = []
    
    if node_nested_units_map:
        logging.info(f"\n      Sprint 19: Building nested RU chains from {len(node_nested_units_map)} node(s)...")
        
        for node_name in sorted(node_nested_units_map.keys()):
            nested_raw = node_nested_units_map[node_name]
            
            if len(nested_raw) < 2:
                logging.debug(f"      [Node {node_name}] Only {len(nested_raw)} nested RU(s), skipping Layer 2")
                continue
            
            units = []
            for u in nested_raw:
                ru = RepeatUnit(
                    segment=OrientedSegment(u['node'], u['orient']),
                    start=u['start'],
                    end=u['end'],
                    unit_id=u['unit_id']
                )
                units.append(ru)

            # Sprint 42 F-1 (fix): group nested units by orient, same logic
            # as the backbone layer — avoids the units[0].orient bug.
            nest_orient_groups: dict = defaultdict(list)
            for ru in units:
                nest_orient_groups[ru.orient].append(ru)

            for nest_orient_key in sorted(nest_orient_groups.keys()):
                nest_orient_units = nest_orient_groups[nest_orient_key]
                if nest_orient_key == '-':
                    nest_orient_units.sort(key=lambda u: u.start, reverse=True)
                else:
                    nest_orient_units.sort(key=lambda u: u.start)

                logging.debug(
                    f"      [Node {node_name}][Nested] orient={nest_orient_key}: "
                    + ' -> '.join(u.unit_id for u in nest_orient_units)
                )

                current_chain = [nest_orient_units[0]]

                for i in range(1, len(nest_orient_units)):
                    prev_unit = nest_orient_units[i - 1]
                    curr_unit = nest_orient_units[i]

                    if nest_orient_key == '-':
                        gap = prev_unit.start - curr_unit.end
                    else:
                        gap = curr_unit.start - prev_unit.end

                    if -nested_gap_threshold <= gap <= nested_gap_threshold:
                        current_chain.append(curr_unit)
                    else:
                        if len(current_chain) >= 2:
                            chain = RepeatChain(units=current_chain, primary_node=node_name)
                            nested_chains.append(chain)
                        current_chain = [curr_unit]

                if len(current_chain) >= 2:
                    chain = RepeatChain(units=current_chain, primary_node=node_name)
                    nested_chains.append(chain)
        
        if nested_chains:
            logging.info(f"      ✓ Layer 2 (Nested): Extracted {len(nested_chains)} chains (nested_gap_threshold={nested_gap_threshold}bp)")
            logging.info("\n    Single Node Chains (Nested RU):")
            header = "      | Chain Signature          | Hosts (Orient)                | RU Count | Span (bp) | Gaps (bp)     |"
            separator = "      |" + "-"*26 + "|" + "-"*31 + "|" + "-"*10 + "|" + "-"*11 + "|" + "-"*15 + "|"
            logging.info(header)
            logging.info(separator)

            # Sprint 41 F-2: after strand-direction sort all signatures
            # are consistent; group by signature to merge multi-copy rows.
            sig_rows = {}
            for idx, chain in enumerate(nested_chains):
                sig_tuple = chain.signature()
                orient = chain.units[0].orient if chain.units else '+'
                gaps = []
                for i in range(len(chain.units) - 1):
                    if orient == '-':
                        gaps.append(chain.units[i].start - chain.units[i + 1].end)
                    else:
                        gaps.append(chain.units[i + 1].start - chain.units[i].end)
                row = sig_rows.setdefault(
                    sig_tuple,
                    {
                        'hosts': [],
                        'ru_count': len(chain.units),
                        'span': chain.length(),
                        'gaps': gaps,
                        'order': idx,
                    },
                )
                row['hosts'].append(chain.primary_node)

            for sig_key, row in sorted(sig_rows.items(), key=lambda kv: kv[1]['order']):
                sig_str = ' -> '.join(sig_key)
                hosts_str = ', '.join(row['hosts'])
                if len(hosts_str) > 29:
                    hosts_str = hosts_str[:26] + '...'
                gap_str = ', '.join(str(g) for g in row['gaps'])
                logging.info(
                    f"      | {sig_str:<24} | {hosts_str:<29} | "
                    f"{row['ru_count']:<8} | {row['span']:<9} | {gap_str:<13} |"
                )
        else:
            logging.info(f"      ✓ Layer 2 (Nested): No chains formed (all gaps exceed nested_gap_threshold={nested_gap_threshold}bp)")
    
    all_chains = backbone_chains + nested_chains
    logging.info(f"      ✓ Total single-node chains: {len(all_chains)} ({len(backbone_chains)} backbone + {len(nested_chains)} nested)")
    
    return all_chains, global_nesting_map


def extract_connection_chains_from_json(
    detailed_paths_data: Dict,
    node_chains: List,
    gap_threshold: int = 30,
    boundary_threshold: int = 500
) -> List:
    """
    Sprint 6 Fix v14: Extract Cross Node Repeat Chains using 'Building Block' strategy.
    
    Replaces the previous interface matching logic with precise physical coordinate matching
    based on Phase 5 Original Paths (U-RU-D blocks).
    
    Logic:
    1. Create RepeatUnit objects for all physical regions.
    2. Iterate through all Original Paths (each represents a specific physical RU instance).
    3. For each path, check if the Downstream Node physically contains another RU at the junction.
    4. Build a Physical Connection Graph (RU_Instance_A -> RU_Instance_B).
    5. Traverse the graph to find all multi-node chains.
    
    Args:
        detailed_paths_data: Phase 5 JSON output
        node_chains: (Unused in this new logic, kept for API compatibility)
        gap_threshold: Maximum gap between connected RUs (bp)
        boundary_threshold: (Unused in new logic)
        
    Returns:
        List of RepeatChain objects
    """
    from .graph_core import RepeatUnit, RepeatChain, OrientedSegment
    from collections import defaultdict
    import logging
    
    logging.debug("\n    Extracting cross-node chains using 'Building Block' strategy (Coordinate-based)...")
    
    # 1. Create and Index all RU Instances
    # Map: (node, start) -> RepeatUnit object
    # Map: Node -> Sorted List of RepeatUnit
    instance_map = {}
    node_ru_list = defaultdict(list)
    
    for unit_id, unit_data in detailed_paths_data.items():
        for region in unit_data.get('regions', []):
            node = region['node']
            orient = region.get('orient', '+')
            start = region['start']
            end = region['end']
            
            ru_obj = RepeatUnit(
                segment=OrientedSegment(node, orient),
                start=start,
                end=end,
                unit_id=unit_id
            )
            
            # Key for finding this specific instance later (matches Phase 5 host_start)
            key = (node, start)
            instance_map[key] = ru_obj
            node_ru_list[node].append(ru_obj)
            
    # Sort RUs in each node by position
    for node in node_ru_list:
        node_ru_list[node].sort(key=lambda u: u.start)
        
    logging.debug(f"      ✓ Indexed {len(instance_map)} physical RU instances")
    
    # 2. Build Physical Connection Graph
    # Adjacency: Source_RU_Obj -> List[Target_RU_Obj]
    adjacency = defaultdict(list)
    valid_links_count = 0

    # ✨ Sprint 40 O-3: Phase 6 connection-check counters for a concise
    # INFO-level summary instead of a DEBUG-flood of per-link decisions.
    link_summary = {
        'source_rus': 0,
        'candidates': 0,
        'accepted': 0,
        'rejected_gap': 0,
    }

    # Sort items for consistent logging order (Sprint 6 Fix v14.4)
    sorted_items = sorted(detailed_paths_data.items(), key=lambda x: x[0])
    
    for unit_id, unit_data in sorted_items:
        original_paths = unit_data.get('original_paths', [])
        
        # Log header for Source RU
        if original_paths:
            link_summary['source_rus'] += 1
            link_summary['candidates'] += len(original_paths)
            logging.debug(f"    Checking connections for {unit_id} ({len(original_paths)} paths)...")
        
        for path in original_paths:
            # Identify Source Instance (RUB)
            host_node = path.get('host_node')
            host_start = path.get('host_start')
            
            source_ru = instance_map.get((host_node, host_start))
            if not source_ru:
                logging.warning(f"      ⚠️ Could not find source RU instance for path {path.get('path_id')}")
                continue
            
            # ========== Check Upstream Connection (RUA -> RUB) ==========
            n_iu = path.get('N_IU')  # Distance from upstream junction to RU start
            if n_iu is not None:
                u_info = path.get('upstream', {})
                u_node = u_info.get('node')
                u_orient = u_info.get('orient')
                u_len = u_info.get('length')
                
                if u_node and u_node in node_ru_list:
                    potential_prev_rus = node_ru_list[u_node]
                    
                    if potential_prev_rus:
                        prev_ru = None
                        gap_from_junction_u = float('inf')
                        
                        # Determine upstream RU based on exit direction
                        if u_orient == '+':
                            # Exiting from End of U_Node -> Target is the last RU
                            prev_ru = potential_prev_rus[-1]
                            if u_len is not None:
                                gap_from_junction_u = u_len - prev_ru.end
                            else:
                                logging.warning(f"Missing length for upstream node {u_node}")
                                gap_from_junction_u = float('inf')
                        else:
                            # Exiting from Start of U_Node (reverse) -> Target is the first RU
                            prev_ru = potential_prev_rus[0]
                            gap_from_junction_u = prev_ru.start - 0
                        
                        # Calculate Total Gap for upstream connection
                        total_gap_u = n_iu + gap_from_junction_u
                        
                        if total_gap_u <= gap_threshold:
                            # Valid Physical Link: RUA -> RUB
                            if prev_ru != source_ru:
                                if source_ru not in adjacency[prev_ru]:
                                    adjacency[prev_ru].append(source_ru)
                                    valid_links_count += 1
                                    link_summary['accepted'] += 1
                                    logging.debug(f"        Link (U): {prev_ru.unit_id}@{u_node} -> "
                                                 f"{source_ru.unit_id}@{host_node} (Gap: {total_gap_u})")
                        else:
                            # Q-43-1: Rejected link detail suppressed; see INFO summary below.
                            link_summary['rejected_gap'] += 1

            
            # ========== Check Downstream Connection (RUB -> RUC) ==========
            n_id = path.get('N_ID')
            if n_id is not None:
                d_info = path.get('downstream', {})
                d_node = d_info.get('node')
                d_orient = d_info.get('orient')
                d_len = d_info.get('length')
                
                if d_node and d_node in node_ru_list:
                    potential_next_rus = node_ru_list[d_node]
                    
                    if potential_next_rus:
                        target_ru = None
                        gap_from_junction = float('inf')
                        
                        # Determine Target RU based on entry direction
                        if d_orient == '+':
                            # Entering from Start -> Target is the first RU
                            target_ru = potential_next_rus[0]
                            gap_from_junction = target_ru.start - 0
                        else:
                            # Entering from End -> Target is the last RU
                            target_ru = potential_next_rus[-1]
                            if d_len is not None:
                                gap_from_junction = d_len - target_ru.end
                            else:
                                logging.warning(f"Missing length for downstream node {d_node}")
                                gap_from_junction = float('inf')
                        
                        # Calculate Total Gap for downstream connection
                        total_gap = n_id + gap_from_junction
                        
                        if total_gap <= gap_threshold:
                            # Valid Physical Link: RUB -> RUC
                            if source_ru != target_ru:
                                if target_ru not in adjacency[source_ru]:
                                    adjacency[source_ru].append(target_ru)
                                    valid_links_count += 1
                                    link_summary['accepted'] += 1
                                    logging.debug(f"        Link (D): {source_ru.unit_id}@{host_node} -> "
                                                 f"{target_ru.unit_id}@{d_node} (Gap: {total_gap})")
                        else:
                            # Q-43-1: Rejected link detail suppressed; see INFO summary below.
                            link_summary['rejected_gap'] += 1


    # ✨ Sprint 40 O-3: single INFO-level digest replaces the per-link
    # DEBUG flood (still available at DEBUG for forensic review).
    avg_cand = (link_summary['candidates'] / link_summary['source_rus']) if link_summary['source_rus'] else 0.0
    logging.info(
        f"      Cross-node connection check: "
        f"{link_summary['source_rus']} source RU(s) × avg "
        f"{avg_cand:.1f} candidate link(s) = {link_summary['candidates']} candidate link(s); "
        f"{link_summary['accepted']} accepted (gap <= {gap_threshold}bp), "
        f"{link_summary['rejected_gap']} rejected (gap > {gap_threshold}bp)."
    )
    logging.debug(f"      ✓ Built physical connection graph with {valid_links_count} edges")
    
    # 3. Traverse Graph to Extract Chains (DFS)
    connection_chains = []
    seen_path_sigs = set()
    
    # Determine start nodes (roots + cycle breakers)
    nodes_in_graph = set(adjacency.keys())
    in_degree = defaultdict(int)
    for targets in adjacency.values():
        for t in targets:
            in_degree[t] += 1
            nodes_in_graph.add(t)
            
    roots = [n for n in nodes_in_graph if in_degree[n] == 0]
    # If no roots (all cycles) or disconnected components, ensure we cover all nodes
    start_nodes = roots + [n for n in nodes_in_graph if n not in roots]
    
    def save_chain(units):
        # Create RepeatChain
        chain = RepeatChain(units=list(units), primary_node=units[0].node_name)
        pid = chain.physical_id()
        
        if pid not in seen_path_sigs:
            connection_chains.append(chain)
            seen_path_sigs.add(pid)

    def dfs_build_chains(curr, path, visited):
        if len(path) > MAX_DFS_DEPTH:
            save_chain(path)
            return

        neighbors = adjacency.get(curr, [])
        if not neighbors:
            if len(path) >= 2:
                save_chain(path)
            return

        is_terminal = True
        for neighbor in neighbors:
            # Prevent infinite loops in cyclic paths
            # Allow visiting same node ID if it's a different physical instance?
            # Yes, adjacency nodes are physical instances.
            # But allow tandem repeats (same instance loops? No, physical adjacency shouldn't allow true self-loop unless small circle)
            # Just simple cycle prevention in path
            if neighbor not in path:
                dfs_build_chains(neighbor, path + [neighbor], visited | {neighbor})
                is_terminal = False
        
        if is_terminal and len(path) >= 2:
            save_chain(path)

    # Run DFS
    for start_node in start_nodes:
        dfs_build_chains(start_node, [start_node], {start_node})
        
    logging.info(f"      ✓ Extracted {len(connection_chains)} raw chains")
    
    # 4. Filter for Cross-Node Only
    final_chains = []
    for chain in connection_chains:
        nodes = set(u.node_name for u in chain.units)
        if len(nodes) > 1:
            final_chains.append(chain)
            
    # Output Table
    if final_chains:
        logging.info("\n    Cross Node Chains:")
        header = "      | Chain Signature          | Nodes                         | RU Count | Span      |"
        separator = "      |" + "-"*26 + "|" + "-"*31 + "|" + "-"*10 + "|" + "-"*11 + "|"
        logging.info(header)
        logging.info(separator)
        
        for chain in final_chains:
            sig = ' -> '.join([u.unit_id for u in chain.units])
            nodes_list = [u.node_name for u in chain.units]
            # Simple representation of node path
            unique_nodes_ordered = []
            seen_nodes = set()
            for n in nodes_list:
                if n not in seen_nodes:
                    unique_nodes_ordered.append(n)
                    seen_nodes.add(n)
            
            nodes_str = ' -> '.join(unique_nodes_ordered)
            if len(nodes_str) > 29: 
                nodes_str = nodes_str[:26] + "..."
            
            logging.info(f"      | {sig:<24} | {nodes_str:<29} | "
                        f"{len(chain.units):<8} | Multi-node |")
    
    return final_chains


def filter_physically_contained_chains(chains: List) -> Tuple[List, List]:
    """
    Consolidated Step 2a & 2b: Extract Maximal Physical Chains.
    
    Combines physical deduplication and subset filtering into a single step.
    Keeps only the longest chain for any given physical path, while also
    returning the subset chains that were filtered out so that downstream
    logic can emit auxiliary sub-block candidates (Sprint 38.5 P-1 fix).
    
    Logic:
    1. Deduplicate exact matches (Physical Deduplication).
    2. Sort by length (descending).
    3. Filter out chains that are physical subsets of kept chains.
       A chain is a subset if all its units (node+range) appear contiguously in another chain.
    
    Args:
        chains: List of RepeatChain objects
        
    Returns:
        Tuple of (maximal_chains, subset_chains):
        - maximal_chains: chains retained as maximal physical chains
        - subset_chains: chains that were filtered out because they are
          strictly contained in a maximal chain; preserved so that Phase 6
          auxiliary sub-block emission has a non-empty candidate pool.
    """
    from .graph_core import RepeatChain
    
    # 1. Deduplicate exact matches
    unique_map = {c.physical_id(): c for c in chains}
    unique_chains = list(unique_map.values())
    
    # 2. Sort by length (descending)
    sorted_chains = sorted(unique_chains, key=lambda c: len(c.units), reverse=True)
    maximal_chains = []
    subset_chains = []
    
    for current in sorted_chains:
        is_subset = False
        curr_sig = current.physical_id()
        
        for kept in maximal_chains:
            kept_sig = kept.physical_id()
            # Check if current is a subset of kept
            # Since physical_id is typically "unit@node:start-end -> ...", string containment usually works
            # but let's be safer: construct a precise unique string
            if curr_sig in kept_sig and curr_sig != kept_sig:
                is_subset = True
                logging.debug(f"      Filtered subset: {' -> '.join(current.signature())} "
                             f"(contained in {' -> '.join(kept.signature())})")
                break
        
        if not is_subset:
            maximal_chains.append(current)
        else:
            subset_chains.append(current)
            
    logging.info(
        f"  ✓ Maximal Physical Filtering: {len(chains)} -> {len(maximal_chains)} chains "
        f"({len(subset_chains)} subset chain(s) retained for auxiliary emission)"
    )

    # Sprint 41 F-2: after strand-direction sort, all copies share the
    # same signature.  Group by signature for a compact display.
    sig_rows = {}
    for idx, chain in enumerate(maximal_chains):
        sig_tuple = chain.signature()
        ordered_nodes = []
        for u in chain.units:
            if u.node_name not in ordered_nodes:
                ordered_nodes.append(u.node_name)
        location = ' -> '.join(ordered_nodes) if len(ordered_nodes) > 1 else ordered_nodes[0]
        if len(location) > 30:
            location = location[:27] + "..."

        entry = sig_rows.setdefault(sig_tuple, {'locations': [], 'order': idx})
        entry['locations'].append(location)

    for sig_key, entry in sorted(sig_rows.items(), key=lambda kv: kv[1]['order']):
        sig_str = ' -> '.join(sig_key)
        location_display = ', '.join(entry['locations'])
        if len(location_display) > 29:
            location_display = location_display[:26] + '...'
        logging.info(f"    | {sig_str:<24} | {location_display:<29} | Maximal       |")

    return maximal_chains, subset_chains


def identify_syntenic_blocks_simplified(chains: List, subset_chains: List = None) -> List:
    """
    Step 2c: Identify Syntenic Blocks (Refined with Majority Vote).
    
    Sprint 6 Fix v14.6:
    1. Implement 'Pattern Containment' logic (from v14.5).
    2. Determine Block Signature using Majority Vote of physical orientation (Fix v14.6).
       - Instead of forced lexicographical canonicalization, we use the most frequent 
         physical direction (e.g., RU2->RU0->RU1) as the standard signature.
    
    Sprint 38.5 P-1 fix: accept subset_chains (filtered out by Maximal Physical
    Filtering) as an additional auxiliary-candidate pool. Without this, the
    aux-emission loop below has no candidates because maximal chains never
    contain sub-chain signatures that differ from accepted ones. HP436 RU6->RU7
    (contained in RU5->RU6->RU7) only re-enters the aux pipeline through this
    channel.
    
    Logic:
    1. Collect all unique signatures (both Fwd and Rev) from maximal chains.
    2. Group chains by their "canonical" form (to identify same block regardless of direction).
    3. Within each group:
       - Count physical occurrences of each direction.
       - Determine the "Dominant Signature" (Majority Rule).
    4. Apply Pattern Containment and Redundancy Filtering using the Dominant Signatures.
    5. Using subset_chains + the broader `candidates` pool, emit auxiliary
       RepeatSyntenicBlock objects for any sub-signature absorbed by an
       accepted parent.
    
    Args:
        chains: List of maximal RepeatChain objects
        subset_chains: Optional list of sub-chains filtered out as strictly
            contained in some maximal chain; supplies extra signatures for
            auxiliary sub-block emission.
        
    Returns:
        List of RepeatSyntenicBlock objects (with physically correct signature)
    """
    if subset_chains is None:
        subset_chains = []
    from collections import defaultdict, Counter
    from .graph_core import RepeatSyntenicBlock
    
    # Sprint 41 F-2: after strand-direction sort (F-1), every physical
    # copy of a block produces the same chain.signature().  No voting or
    # canonical key is needed -- we group directly by signature.
    def get_canonical_key(sig):
        rev_sig = tuple(reversed(sig))
        return min(sig, rev_sig)

    grouped_chains = defaultdict(list)
    for chain in chains:
        sig = chain.signature()
        grouped_chains[sig].append(chain)

    for sig, group in grouped_chains.items():
        locations = [c.primary_node for c in group]
        logging.info(f"      Block {' -> '.join(sig)}: {len(group)} copies at {', '.join(locations)}")

    unique_sigs = list(grouped_chains.keys())

    # Sprint 38.5 P-1: extend the candidate signature pool so that auxiliary
    # sub-blocks (e.g. RU6->RU7 under RU5->RU6->RU7) are scored by Pattern
    # Containment. Two sources feed the aux pool:
    #   (a) subset_chains.signature()  - separately extracted sub-chains
    #       filtered out by Maximal Physical Filtering.
    #   (b) contiguous sub-windows of each maximal chain signature (length
    #       in [2, len-1]). Needed when a sub-pattern exists only as a window
    #       inside a larger maximal chain (HP436 RU6->RU7 under 3-RU parent).
    unique_sigs_set = set(unique_sigs)
    aux_pool_added = 0
    aux_canonical_seen = set()

    def _add_aux_sig(sig_tuple):
        nonlocal aux_pool_added
        if len(sig_tuple) < 2:
            return
        canonical = get_canonical_key(sig_tuple)
        if canonical in aux_canonical_seen:
            return
        aux_canonical_seen.add(canonical)
        # Sprint 41 F-2: after strand-direction sort, sig_tuple is already
        # the correct forward orientation; use it directly.
        if sig_tuple not in unique_sigs_set:
            unique_sigs.append(sig_tuple)
            unique_sigs_set.add(sig_tuple)
            aux_pool_added += 1

    # (a) subset_chains
    for sub_chain in subset_chains:
        _add_aux_sig(sub_chain.signature())

    # (b) sub-windows of maximal chain signatures (strict subsets only)
    for chain in chains:
        chain_sig = chain.signature()
        chain_len = len(chain_sig)
        if chain_len < 3:
            continue
        for win_len in range(2, chain_len):
            for i in range(chain_len - win_len + 1):
                _add_aux_sig(chain_sig[i : i + win_len])

    if aux_pool_added:
        logging.debug(
            f"      Aux candidate pool: +{aux_pool_added} signature(s) "
            f"(from subset chains and maximal-chain sub-windows)"
        )

    # Combined chain pool for support counting: maximal + subset. Subset chains
    # must also contribute physical locations so the sub-signature counts
    # include locations where it was separately extracted.
    support_chain_pool = list(chains) + list(subset_chains)

    # 4. Count support for each signature (Pattern Containment Logic)
    #    Map: signature_tuple -> Set[physical_id]
    sig_support = defaultdict(set)
    
    for target_sig in unique_sigs:
        target_len = len(target_sig)
        target_sig_rev = tuple(reversed(target_sig))
        
        for chain in support_chain_pool:
            chain_sig = chain.signature() # Use raw physical signature
            chain_len = len(chain_sig)
            
            if target_len > chain_len:
                continue
                
            is_contained = False
            
            for i in range(chain_len - target_len + 1):
                sub = chain_sig[i : i + target_len]
                if sub == target_sig:
                    is_contained = True
                    break
            
            if not is_contained:
                for i in range(chain_len - target_len + 1):
                    sub = chain_sig[i : i + target_len]
                    if sub == target_sig_rev:
                        is_contained = True
                        break
            
            if is_contained:
                raw_pid = chain.physical_id()
                canonical_pid = "|".join(sorted(raw_pid.split("|")))
                sig_support[target_sig].add(canonical_pid)

    # 5. Identify Candidates (support >= 2)
    candidates = []
    for sig, locations in sig_support.items():
        if len(locations) >= 2:
            candidates.append(sig)
            
    # 6. Filter Redundancy
    # Sprint 38.6 P-2a: upgrade the redundancy judgement from physical_id
    # equality to *physical interval containment*. A candidate sub-signature
    # is truly redundant only when every physical instance of the candidate
    # (e.g. RU6 -> RU7 @ edge_2[...]) is fully covered by some physical
    # instance of an accepted parent (e.g. RU5 -> RU6 -> RU7 @ edge_1 ->
    # edge_2 -> edge_3). Signatures with at least one independent physical
    # location survive as primary syntenic blocks.
    def _sub_chain_intervals(target_sig: Tuple[str, ...]) -> List[Tuple[Tuple[str, int, int], ...]]:
        """Collect the physical intervals of every sub-chain matching target_sig
        (or its reverse) inside every chain of ``support_chain_pool``.

        Returns a list of interval tuples, one per physical occurrence. Each
        tuple contains ``(node, start, end)`` entries for each unit in the
        matched window, sorted by ``(node, start)`` so that set-based dedup
        works regardless of traversal direction.
        """
        target_len_local = len(target_sig)
        target_rev_local = tuple(reversed(target_sig))
        intervals: List[Tuple[Tuple[str, int, int], ...]] = []
        for chain in support_chain_pool:
            chain_sig_local = chain.signature()
            chain_len_local = len(chain_sig_local)
            if target_len_local > chain_len_local:
                continue
            for i in range(chain_len_local - target_len_local + 1):
                sub = chain_sig_local[i : i + target_len_local]
                if sub != target_sig and sub != target_rev_local:
                    continue
                sub_units = chain.units[i : i + target_len_local]
                key = tuple(sorted(
                    (u.node_name, u.start, u.end) for u in sub_units
                ))
                intervals.append(key)
        return intervals

    def _interval_is_contained(
        cand_ivl: Tuple[Tuple[str, int, int], ...],
        parent_ivls: List[Tuple[Tuple[str, int, int], ...]],
    ) -> bool:
        """Return True iff every (node, start, end) of cand_ivl is fully
        covered by some interval in *at least one* parent_ivl tuple.

        Each cand unit (nC, sC, eC) must find a parent unit (nP, sP, eP)
        with ``nC == nP AND sP <= sC AND eC <= eP`` inside the *same* parent
        physical instance (parent_ivl tuple). Different parent instances
        cannot stitch coverage together.
        """
        for parent_ivl in parent_ivls:
            all_covered = True
            for node_c, s_c, e_c in cand_ivl:
                matched = False
                for node_p, s_p, e_p in parent_ivl:
                    if node_p == node_c and s_p <= s_c and e_c <= e_p:
                        matched = True
                        break
                if not matched:
                    all_covered = False
                    break
            if all_covered:
                return True
        return False

    candidates.sort(key=len, reverse=True)
    final_signatures = []

    for cand in candidates:
        cand_rev = tuple(reversed(cand))

        # Sprint 42 P-42-2 defence: if 'cand' is the exact reverse of a
        # signature already accepted (same RU set, same length, opposite
        # direction), they represent the SAME physical repeat block read
        # from opposite strands.  Treat 'cand' as a duplicate of its
        # already-accepted mirror rather than an independent candidate or
        # an auxiliary sub-block.  Log a diagnostic and skip.
        mirror_already_accepted = any(
            accepted == cand_rev and len(accepted) == len(cand)
            for accepted in final_signatures
        )
        if mirror_already_accepted:
            logging.warning(
                f"      [P-42-2] Skipping mutual-reverse duplicate: "
                f"{' -> '.join(cand)} is the reverse of an already-accepted "
                f"block {' -> '.join(cand_rev)}.  "
                f"Verify that F-1 orient-group sort is working correctly."
            )
            continue

        is_redundant = False
        cand_intervals = _sub_chain_intervals(cand)

        for accepted in final_signatures:
            accepted_len = len(accepted)
            cand_len = len(cand)

            if accepted_len < cand_len:
                continue

            # Pattern containment: is 'cand' (or its reverse) a window inside 'accepted'?
            # Note: exact mutual-reverse pairs (same length) are already
            # handled above; this block only fires for genuine sub-sequences.
            if accepted_len == cand_len and accepted == cand_rev:
                # Should have been caught above; skip to avoid false redundancy.
                continue

            is_subset = False
            for i in range(accepted_len - cand_len + 1):
                sub = accepted[i : i + cand_len]
                if sub == cand or sub == cand_rev:
                    is_subset = True
                    break

            if not is_subset:
                continue

            parent_intervals = _sub_chain_intervals(accepted)
            all_cand_contained = all(
                _interval_is_contained(cv, parent_intervals)
                for cv in cand_intervals
            )

            if all_cand_contained and cand_intervals:
                is_redundant = True
                logging.debug(
                    f"      Filtered redundant core: {' -> '.join(cand)} "
                    f"(physically nested in {' -> '.join(accepted)}, "
                    f"{len(cand_intervals)}/{len(cand_intervals)} intervals covered)"
                )
                break

        if not is_redundant:
            final_signatures.append(cand)

    # 7. Create Syntenic Block Objects
    from .graph_core import RepeatChain

    def _collect_block_chains(sig_tuple):
        """Collect RepeatChain instances matching ``sig_tuple`` (or its reverse).

        Sprint 38.6 P-2b: deduplicate by *physical interval tuple*
        (``(node, start, end)`` per matched unit) rather than by the source
        chain's ``physical_id``. The old key differed between a subset chain
        (e.g. ``RU6->RU7 @ edge_2:3199-3249|edge_3:...``) and the same sub-
        window pulled from a maximal chain (``RU5->RU6->RU7 @ edge_1:...|
        edge_2:3199-3249|edge_3:...``), causing one physical region to be
        reported twice and generating duplicate original paths. Keying on
        the sub-chain's interval tuple collapses these to a single instance.

        Sprint 38.5 P-1: Iterate over the combined pool (maximal + subset)
        so auxiliary sub-signatures still find their source chain.
        """
        out = []
        sig_rev_local = tuple(reversed(sig_tuple))
        sig_len = len(sig_tuple)

        seen_phys_intervals = set()
        for chain in support_chain_pool:
            chain_sig = chain.signature()
            chain_len = len(chain_sig)
            if sig_len > chain_len:
                continue

            start_idx = -1
            matched_reversed = False
            for i in range(chain_len - sig_len + 1):
                if chain_sig[i : i + sig_len] == sig_tuple:
                    start_idx = i
                    break
            if start_idx == -1:
                for i in range(chain_len - sig_len + 1):
                    if chain_sig[i : i + sig_len] == sig_rev_local:
                        start_idx = i
                        matched_reversed = True
                        break
            if start_idx == -1:
                continue

            sub_units = chain.units[start_idx : start_idx + sig_len]
            # Sprint 42 P-42-3 fix: when matched via the reversed signature,
            # the extracted sub_units are in reverse order relative to the
            # block's canonical signature.  Flip them so sub_chain.signature()
            # matches sig_tuple and build_syntenic_path_candidates can process
            # the instance without a mismatch warning.
            if matched_reversed:
                sub_units = sub_units[::-1]

            interval_key = tuple(sorted(
                (u.node_name, u.start, u.end) for u in sub_units
            ))
            if interval_key in seen_phys_intervals:
                continue
            seen_phys_intervals.add(interval_key)

            sub_chain = RepeatChain(units=sub_units, primary_node=sub_units[0].node_name)
            out.append(sub_chain)
        return out

    def _log_block_locations(sb_obj, sig_tuple):
        for c in sb_obj.chains:
            ordered_nodes = []
            for u in c.units:
                if u.node_name not in ordered_nodes:
                    ordered_nodes.append(u.node_name)
            if len(ordered_nodes) == 1:
                loc = f"{ordered_nodes[0]} (Sub-region)"
            else:
                loc = ' -> '.join(ordered_nodes)
            logging.info(f"      - Location: {loc}")

    syntenic_blocks = []
    accepted_set = set(final_signatures)

    for sig in final_signatures:
        final_block_chains = _collect_block_chains(sig)

        if final_block_chains:
            sb = RepeatSyntenicBlock(signature=sig, chains=final_block_chains)
            syntenic_blocks.append(sb)

            sig_str = ' -> '.join(sig)
            logging.info(f"  ✓ Syntenic Block: {sig_str} (found in {len(final_block_chains)} locations)")
            _log_block_locations(sb, sig)

    # Sprint 38.3: Emit auxiliary sub-block objects for every candidate signature
    # that was absorbed by a larger accepted signature. These auxiliaries let Phase 7
    # build baits for sub-chains (e.g. `RU6 -> RU7` under `RU5 -> RU6 -> RU7`) so
    # that Phase 8 can fall back to sub-level recombination evidence when the
    # parent-level judgement fails.
    aux_emitted = 0
    seen_aux = set()

    for cand in candidates:
        if cand in accepted_set:
            continue
        if len(cand) < 2:
            # 1-RU atomic paths are already produced by Phase 5 detailed_paths.
            continue

        cand_rev = tuple(reversed(cand))
        cand_canonical = min(cand, cand_rev)
        if cand_canonical in seen_aux:
            continue

        # Locate the parent accepted signature that absorbs this candidate.
        parent_sig = None
        cand_len = len(cand)
        for accepted in final_signatures:
            accepted_rev = tuple(reversed(accepted))
            accepted_len = len(accepted)
            if accepted_len < cand_len:
                continue
            hit = False
            for i in range(accepted_len - cand_len + 1):
                sub = accepted[i : i + cand_len]
                if sub == cand or sub == cand_rev:
                    hit = True
                    break
            if hit:
                parent_sig = accepted
                break

        if parent_sig is None:
            # Candidate was dropped by something other than pattern containment.
            continue

        aux_chains = _collect_block_chains(cand)
        if not aux_chains:
            continue

        aux_block = RepeatSyntenicBlock(
            signature=cand,
            chains=aux_chains,
            is_auxiliary=True,
            aux_of_parent=parent_sig,
        )
        syntenic_blocks.append(aux_block)
        seen_aux.add(cand_canonical)
        aux_emitted += 1

        parent_str = ' -> '.join(parent_sig)
        cand_str = ' -> '.join(cand)
        logging.info(
            f"  ✓ Auxiliary Block: {cand_str} (parent: {parent_str}, "
            f"found in {len(aux_chains)} locations)"
        )
        _log_block_locations(aux_block, cand)

    primary_count = len(syntenic_blocks) - aux_emitted
    logging.info(
        f"  ✓ Identified {primary_count} Syntenic Blocks "
        f"({aux_emitted} auxiliary sub-block(s))"
    )
    return syntenic_blocks


def deduplicate_chains_by_physical_location(chains: List) -> List:
    """
    Remove duplicate chains at the same physical location.
    
    Sprint 6 Fix v4: Prevent double-counting when the same physical chain
    is extracted multiple times via different paths.
    
    Example:
        If edge_1 is a hub node with 3 paths passing through it, the chain
        "RC1 -> RC0 -> RC2 -> RC3" on edge_1 might be extracted 3 times.
        This function keeps only one copy.
    
    Args:
        chains: List of RepeatChain objects (may contain duplicates)
    
    Returns:
        List of unique RepeatChain objects (one per physical location)
    """
    seen = {}
    unique_chains = []
    
    for chain in chains:
        pid = chain.physical_id()
        if pid not in seen:
            seen[pid] = chain
            unique_chains.append(chain)
            
            # Sprint 6 Fix v11: Preserve traversal order instead of using set
            ordered_nodes = []
            for u in chain.units:
                if u.node_name not in ordered_nodes:
                    ordered_nodes.append(u.node_name)
            
            if len(ordered_nodes) > 1:
                node_list = " -> ".join(ordered_nodes)
                logging.debug(f"    Physical candidate: {' -> '.join(chain.signature())} "
                             f"(path: {node_list}, spans {len(ordered_nodes)} nodes)")
            else:
                logging.debug(f"    Physical candidate: {' -> '.join(chain.signature())} "
                             f"(node: {chain.primary_node})")
        else:
            logging.debug(f"    Skipped duplicate chain at {pid}")
    
    logging.info(f"  ✓ Physical deduplication: {len(chains)} -> {len(unique_chains)} unique chains")
    return unique_chains


def filter_maximal_chains(chains: List) -> List:
    """
    Remove chains that are physically contained within longer chains.
    Similar to 'longest transcript isoform' selection in RNA-seq.
    
    Sprint 6 Fix v8: Prevent false synteny from overlapping chains.
    
    Algorithm:
    1. Sort chains by length (descending)
    2. For each chain, check if its physical_id is substring of any kept chain
    3. If yes, discard (it's a subset); if no, keep
    
    Args:
        chains: List of RepeatChain objects (after physical deduplication)
    
    Returns:
        List of maximal chains only
    """
    from .graph_core import RepeatChain
    
    # Sort by length (longest first) to prioritize keeping long chains
    sorted_chains = sorted(chains, key=lambda c: len(c.units), reverse=True)
    maximal_chains = []
    
    for current in sorted_chains:
        current_id = current.physical_id()
        is_subset = False
        
        for kept in maximal_chains:
            kept_id = kept.physical_id()
            # Check if current is substring of kept (physical containment)
            if current_id in kept_id and current_id != kept_id:
                is_subset = True
                logging.debug(f"    Filtered subset chain: {' → '.join(current.signature())} "
                             f"(contained in {' → '.join(kept.signature())})")
                break
        
        if not is_subset:
            maximal_chains.append(current)
    
    logging.info(f"  ✓ Filtered to {len(maximal_chains)} maximal chains "
                f"(removed {len(chains) - len(maximal_chains)} subsets)")
    
    # Sprint 6 Fix v11: List final Maximal Unique Chains with ordered nodes
    logging.debug(f"    Final Maximal Unique Chains:")
    for chain in maximal_chains:
        # Sprint 6 Fix v11: Preserve traversal order
        ordered_nodes = []
        for u in chain.units:
            if u.node_name not in ordered_nodes:
                ordered_nodes.append(u.node_name)
        
        if len(ordered_nodes) > 1:
            node_list = " -> ".join(ordered_nodes)
            logging.debug(f"      - {' -> '.join(chain.signature())} "
                         f"(path: {node_list}, spans {len(ordered_nodes)} nodes)")
        else:
            logging.debug(f"      - {' -> '.join(chain.signature())} "
                         f"(node: {chain.primary_node})")
    
    return maximal_chains


def extract_all_subchains(signature: Tuple[str, ...]) -> List[Tuple[str, ...]]:
    """
    Extract all contiguous subchains from a signature.
    
    Sprint 6 Fix v4: Support subset matching for syntenic block identification.
    
    Example:
        Input: ('RC1', 'RC0', 'RC2')
        Output: [
            ('RC1', 'RC0'),           # length 2
            ('RC0', 'RC2'),           # length 2
            ('RC1', 'RC0', 'RC2')     # length 3 (full chain)
        ]
    
    Args:
        signature: Tuple of cluster IDs
    
    Returns:
        List of all contiguous sub-signatures (length >= 2)
    """
    subchains = []
    n = len(signature)
    
    for length in range(2, n + 1):  # Length from 2 to n
        for start in range(n - length + 1):
            subchain = signature[start:start + length]
            subchains.append(subchain)
    
    return subchains


def is_contiguous_subset(sub: Tuple, sup: Tuple) -> bool:
    """
    Check if sub is a contiguous subset of sup.
    
    Args:
        sub: Smaller tuple (potential subset)
        sup: Larger tuple (potential superset)
    
    Returns:
        True if sub appears as a contiguous sequence within sup
    
    Example:
        >>> is_contiguous_subset(('RC0', 'RC2'), ('RC1', 'RC0', 'RC2', 'RC3'))
        True
        >>> is_contiguous_subset(('RC0', 'RC3'), ('RC1', 'RC0', 'RC2', 'RC3'))
        False  # Not contiguous
    """
    sub_len = len(sub)
    sup_len = len(sup)
    
    if sub_len > sup_len:
        return False
    
    for i in range(sup_len - sub_len + 1):
        if sup[i:i + sub_len] == sub:
            return True
    
    return False


def identify_syntenic_blocks_with_subset_matching(chains: List) -> List:
    """
    Identify syntenic blocks with contiguous subset matching support.
    
    Sprint 6 Fix v4: 
    - Support subset matching (e.g., 'RC1→RC0→RC2' matches 'RC1→RC0→RC2→RC3')
    - Report only minimal common patterns (core modules)
    
    Algorithm:
    1. Build subchain index: Map each subchain to chains containing it
    2. Count distinct physical locations for each subchain
    3. Filter subchains appearing in >= 2 locations
    4. Return only maximal syntenic patterns (avoid redundancy)
    
    Args:
        chains: List of unique RepeatChain objects (after deduplication)
    
    Returns:
        List of RepeatSyntenicBlock objects (core modules only)
    """
    from collections import defaultdict
    from .graph_core import RepeatSyntenicBlock
    
    # Step 1: Build subchain occurrence index (Fix v8: Use canonical signature)
    subchain_to_chains = defaultdict(list)
    
    for chain in chains:
        sig = chain.canonical_signature()  # Sprint 6 Fix v8: Enable reverse synteny
        # Extract all subchains (including full chain itself)
        all_subs = extract_all_subchains(sig)
        
        for subchain_sig in all_subs:
            subchain_to_chains[subchain_sig].append(chain)
    
    logging.debug(f"  ✓ Built subchain index with {len(subchain_to_chains)} unique patterns")
    
    # Step 2: Find syntenic patterns (appearing >= 2 times)
    syntenic_candidates = {}
    for subchain_sig, chain_list in subchain_to_chains.items():
        if len(chain_list) >= 2:
            # Verify they are at different physical locations
            physical_ids = set(c.physical_id() for c in chain_list)
            if len(physical_ids) >= 2:
                syntenic_candidates[subchain_sig] = chain_list
                logging.debug(f"    Syntenic pattern: {' → '.join(subchain_sig)} "
                             f"(found in {len(physical_ids)} locations)")
    
    # Step 3: Filter to keep only maximal patterns (remove redundant subsets)
    # Strategy: A pattern is maximal if no other pattern contains it as a substring
    #           AND has the same location count
    maximal_patterns = {}
    
    for sig in sorted(syntenic_candidates.keys(), key=len, reverse=True):
        # Check if this pattern is a subset of any already-selected maximal pattern
        is_redundant = False
        sig_locations = set(c.physical_id() for c in syntenic_candidates[sig])
        
        for max_sig in maximal_patterns.keys():
            # Check if sig is a contiguous subset of max_sig
            if is_contiguous_subset(sig, max_sig):
                # Check if they appear in the same locations
                max_locations = set(c.physical_id() for c in maximal_patterns[max_sig])
                if sig_locations.issubset(max_locations):
                    is_redundant = True
                    logging.debug(f"      Filtered redundant: {' → '.join(sig)} "
                                 f"(subset of {' → '.join(max_sig)})")
                    break
        
        if not is_redundant:
            maximal_patterns[sig] = syntenic_candidates[sig]
    
    # Step 4: Create RepeatSyntenicBlock objects
    syntenic_blocks = []
    for signature, chain_list in maximal_patterns.items():
        unique_locations = set(c.physical_id() for c in chain_list)
        sb = RepeatSyntenicBlock(signature=signature, chains=chain_list)
        syntenic_blocks.append(sb)
        logging.info(f"  ✓ Syntenic Block: {' → '.join(signature)} "
                    f"(found in {len(unique_locations)} distinct locations)")
        for loc in sorted(unique_locations):
            # Sprint 6 Fix v8: Annotate direction (Fwd/Rev)
            chain_for_loc = next(c for c in chain_list if c.physical_id() == loc)
            direction = "Fwd" if chain_for_loc.signature() == signature else "Rev"
            logging.info(f"    - Location: {loc} ({direction})")
    
    logging.info(f"  ✓ Identified {len(syntenic_blocks)} RepeatSyntenicBlocks (core modules only)")
    
    # Sprint 6 Fix v11: Add validation metrics for Syntenic Blocks
    if syntenic_blocks:
        # Metric 1: Single-node vs Cross-node ratio
        single_node_count = 0
        cross_node_count = 0
        
        # Metric 2: Average chain length
        total_length = 0
        
        for sb in syntenic_blocks:
            for chain in sb.chains:
                ordered_nodes = []
                for u in chain.units:
                    if u.node_name not in ordered_nodes:
                        ordered_nodes.append(u.node_name)
                
                if len(ordered_nodes) == 1:
                    single_node_count += 1
                else:
                    cross_node_count += 1
                
                total_length += len(chain.units)
        
        total_chains = single_node_count + cross_node_count
        avg_length = total_length / total_chains if total_chains > 0 else 0
        
        logging.info(f"  Syntenic Block Statistics:")
        logging.info(f"    - Total Chains: {total_chains}")
        logging.info(f"    - Single-node Chains: {single_node_count} ({single_node_count/total_chains*100:.1f}%)")
        logging.info(f"    - Cross-node Chains: {cross_node_count} ({cross_node_count/total_chains*100:.1f}%)")
        logging.info(f"    - Average Chain Length: {avg_length:.2f} units")
    
    return syntenic_blocks


def identify_syntenic_blocks(
    chains: List
) -> List:
    """
    Identify syntenic blocks (chains with same signature appearing >= 2 times).
    Sprint 6 Refactoring: This is the CORE FIX for Phase 6.
    
    Only chains appearing in multiple locations are valid syntenic blocks.
    
    Args:
        chains: List of RepeatChain objects
    
    Returns:
        List of RepeatSyntenicBlock objects
    """
    from collections import defaultdict
    from .graph_core import RepeatSyntenicBlock
    
    # Group chains by signature
    signature_groups = defaultdict(list)
    for chain in chains:
        sig = chain.signature()
        signature_groups[sig].append(chain)
    
    # Filter: Keep only signatures with count >= 2
    syntenic_blocks = []
    for signature, chain_list in signature_groups.items():
        if len(chain_list) >= 2:
            sb = RepeatSyntenicBlock(signature=signature, chains=chain_list)
            syntenic_blocks.append(sb)
            logging.info(f"  ✓ Syntenic Block: {' → '.join(signature)} (found in {len(chain_list)} locations)")
    
    logging.info(f"  ✓ Identified {len(syntenic_blocks)} RepeatSyntenicBlocks")
    return syntenic_blocks


def build_syntenic_path_candidates(
    syntenic_blocks: List,
    detailed_paths_data: Dict,
    repeat_clusters: List[Dict],
    gfa_links: List[Tuple],
    gfa_sequences: Dict[str, str]
) -> List[Dict]:
    """
    Build candidate paths for syntenic blocks using Instance-based construction (Fix v14.6 + v14.7).
    
    Strategy:
    1. Iterate through each Syntenic Block (e.g., RU2 -> RU0 -> RU1).
    2. For each physical instance (Region) of this block:
       - Determine its orientation relative to the block signature.
       - Identify the physical Head and Tail units.
       - Retrieve Upstream/Downstream candidates from Phase 5 data (`detailed_paths_data`).
    3. Generate paths by connecting Upstream -> [Block Instance] -> Downstream.
    
    Sprint 6 Fix v14.7: Enhanced Path Structure Display
    - Retrieve full path details (U/D lengths, N_IU, N_ID) from Phase 5 `original_paths`.
    - Construct informative `structure_display` string:
      U(u_node[len] + h_node.N_IU[len]) -> [Block] -> D(t_node.N_ID[len] + d_node[len])
    
    Args:
        syntenic_blocks: List of RepeatSyntenicBlock objects
        detailed_paths_data: Phase 5 JSON output (Unit -> Regions/Paths)
        repeat_clusters: List of repeat cluster dictionaries (unused but kept for API)
        gfa_links: GFA link tuples
        gfa_sequences: GFA node sequences
    
    Returns:
        List of candidate syntenic path dictionaries
    """
    
    candidate_paths = []
    
    # Helper to find path details from Phase 5 data
    def find_path_details(unit_id, host_node, host_orient, neighbor_node, neighbor_orient, is_upstream):
        """
        Find specific path details (length, N_IU/N_ID) from detailed_paths_data.
        Returns a dict with details or None if not found.
        """
        unit_data = detailed_paths_data.get(unit_id)
        if not unit_data:
            return None
            
        # We need to scan original_paths to find the one matching this specific connection
        for path in unit_data.get('original_paths', []):
            # Match Host (Unit Instance)
            if path['host_node'] != host_node or path['host_orient'] != host_orient:
                continue
                
            # Match Neighbor (Upstream or Downstream)
            if is_upstream:
                u_info = path.get('upstream', {})
                if u_info.get('node') == neighbor_node and u_info.get('orient') == neighbor_orient:
                    return {
                        'neighbor_len': u_info.get('length'),
                        'offset': path.get('N_IU')
                    }
            else:
                d_info = path.get('downstream', {})
                if d_info.get('node') == neighbor_node and d_info.get('orient') == neighbor_orient:
                    return {
                        'neighbor_len': d_info.get('length'),
                        'offset': path.get('N_ID')
                    }
        return None

    for block_idx, sb in enumerate(syntenic_blocks):
        signature = sb.signature
        block_sig_str = ' -> '.join(signature)

        is_auxiliary_block = getattr(sb, 'is_auxiliary', False)
        aux_parent_sig = getattr(sb, 'aux_of_parent', None)
        aux_parent_list = list(aux_parent_sig) if aux_parent_sig else None

        if is_auxiliary_block:
            parent_disp = ' -> '.join(aux_parent_sig) if aux_parent_sig else 'unknown'
            logging.info(
                f"\n  Processing Auxiliary Sub-Block {block_idx+1}: {block_sig_str} "
                f"(parent: {parent_disp})"
            )
        else:
            logging.info(f"\n  Processing Syntenic Block {block_idx+1}: {block_sig_str}")
        logging.info(f"    Found {len(sb.chains)} physical instances:")
        
        # Sprint 41 F-2: After F-1 strand-direction sort, all physical
        # copies produce the same chain signature (no Forward/Reverse
        # distinction).  Each instance contributes its head/tail RU's
        # upstream/downstream candidates to a single pool.
        instances = []
        
        for chain in sb.chains:
            chain_sig = chain.signature()
            
            if chain_sig != signature:
                # Sprint 42 P-42-3: upgraded from WARNING to ERROR with full
                # diagnostics.  After P-42-1 (orient-group sort) and P-42-3
                # (_collect_block_chains reverse-match flip) this should no
                # longer fire.  If it does, the mismatch signals a remaining
                # sort or signature-collection bug.
                chain_orient = chain.units[0].orient if chain.units else '?'
                logging.error(
                    f"    [P-42-3] Skipping instance with mismatched signature: "
                    f"expected={signature}, actual={chain_sig}, "
                    f"head_unit_orient={chain_orient}, "
                    f"is_reverse={chain_sig == tuple(reversed(signature))}"
                )
                continue

            h_unit = chain.units[0]
            t_unit = chain.units[-1]
                
            u_cands = []
            h_data = detailed_paths_data.get(h_unit.unit_id)
            if h_data:
                for r in h_data['regions']:
                    if r['node'] == h_unit.node_name and r['start'] == h_unit.start:
                        u_cands = r['upstream_candidates']
                        break
            
            d_cands = []
            t_data = detailed_paths_data.get(t_unit.unit_id)
            if t_data:
                for r in t_data['regions']:
                    if r['node'] == t_unit.node_name and r['start'] == t_unit.start:
                        d_cands = r['downstream_candidates']
                        break
            
            ordered_nodes = []
            for u in chain.units:
                if u.node_name not in ordered_nodes:
                    ordered_nodes.append(u.node_name)
            nodes_str = ' -> '.join(ordered_nodes)
            logging.info(f"    Region: {nodes_str}")
            
            instances.append({
                'u_cands': u_cands,
                'd_cands': d_cands,
                'h_unit': h_unit,
                't_unit': t_unit
            })

        # 2. Generate Paths
        logging.info(f"    Generating paths for Block {block_idx+1}...")
        
        # Sprint 41 F-2: single unified pool (no Forward/Reverse split)
        pool_u = []
        pool_d = []
        
        for inst in instances:
            pool_u.extend([(u, inst) for u in inst['u_cands']])
            pool_d.extend([(d, inst) for d in inst['d_cands']])

        for u_str, u_inst in pool_u:
            for d_str, d_inst in pool_d:
                # Path Type
                if u_inst == d_inst:
                    p_type = 'original'
                else:
                    p_type = 'swapped'
                
                # Parse U/D
                u_node, u_orient = u_str[:-1], u_str[-1]
                d_node, d_orient = d_str[:-1], d_str[-1]
                
                # Build Path ID
                block_name = '_'.join(signature)
                path_id = f"{p_type}_{block_name}_{u_node}{u_orient}_to_{d_node}{d_orient}"
                
                # Retrieve Detailed Info
                # Upstream Detail (relative to Head Unit)
                h_unit = u_inst['h_unit']
                # Determine host orient of Head Unit. 
                # RepeatUnit object has 'segment' -> OrientedSegment(node, orient)
                h_node = h_unit.node_name
                h_orient = h_unit.orient 
                
                u_details = find_path_details(h_unit.unit_id, h_node, h_orient, u_node, u_orient, is_upstream=True)
                
                # Downstream Detail (relative to Tail Unit)
                t_unit = d_inst['t_unit']
                t_node = t_unit.node_name
                t_orient = t_unit.orient
                
                d_details = find_path_details(t_unit.unit_id, t_node, t_orient, d_node, d_orient, is_upstream=False)
                
                # Construct Structure Display
                # Default values if not found
                u_len = u_details['neighbor_len'] if u_details else '?'
                n_iu = u_details['offset'] if u_details else '?'
                d_len = d_details['neighbor_len'] if d_details else '?'
                n_id = d_details['offset'] if d_details else '?'
                
                structure_display = (
                    f"U({u_node}{u_orient}[{u_len}bp] + {h_node}{h_orient}.N_IU[{n_iu}bp]) -> "
                    f"[{block_sig_str}] -> "
                    f"D({t_node}{t_orient}.N_ID[{n_id}bp] + {d_node}{d_orient}[{d_len}bp])"
                )
                
                # ✨ Phase 8 Fix: Build block_structure with correct physical order
                # Use the instance's chain to get physical locations
                instance_chain = u_inst if u_inst == d_inst else u_inst  # Use u_inst for structure
                ordered_nodes = []
                for u in instance_chain['h_unit'].node_name if isinstance(instance_chain, dict) else []:
                    pass  # Will be built below
                
                # Get ordered nodes from the actual chain
                chain_for_struct = None
                for chain in sb.chains:
                    if chain.units[0] == u_inst['h_unit']:
                        chain_for_struct = chain
                        break
                
                if chain_for_struct:
                    ordered_nodes = []
                    for u in chain_for_struct.units:
                        if u.node_name not in ordered_nodes:
                            ordered_nodes.append(u.node_name)
                    
                    physical_locations = [
                        {
                            'node': u.node_name,
                            'orient': u.orient,
                            'start': u.start,
                            'end': u.end,
                            'unit_id': u.unit_id
                        }
                        for u in chain_for_struct.units
                    ]
                else:
                    ordered_nodes = []
                    physical_locations = []
                
                path_entry = {
                    'path_id': path_id,
                    'type': 'syntenic_path',
                    'path_type': p_type,
                    'unit_sequence': list(signature),
                    'upstream_node': u_node,
                    'upstream_orient': u_orient,
                    'downstream_node': d_node,
                    'downstream_orient': d_orient,
                    'syntenic_block_idx': block_idx,
                    'structure_display': structure_display,
                    'notes': f"Based on {u_inst['h_unit'].node_name}->...->{d_inst['t_unit'].node_name}",
                    'U_source_node': h_node,
                    'U_source_orient': h_orient,
                    'U_source_N_IU_len': n_iu if isinstance(n_iu, int) else 0,
                    'D_source_node': t_node,
                    'D_source_orient': t_orient,
                    'D_source_N_ID_len': n_id if isinstance(n_id, int) else 0,
                    'block_structure': {
                        'signature': block_sig_str,
                        'unit_ids': list(signature),
                        'physical_locations': physical_locations,
                        'ordered_nodes': ordered_nodes,
                        'span_type': 'multi-node' if len(ordered_nodes) > 1 else 'intra-node'
                    }
                }
                if is_auxiliary_block:
                    path_entry['path_subtype'] = 'subblock_candidate'
                    path_entry['parent_signature'] = aux_parent_list
                candidate_paths.append(path_entry)
                logging.info(f"      Path {path_id}: {structure_display}")

    logging.info(f"  Generated {len(candidate_paths)} Syntenic candidate path(s)")

    original_total = sum(1 for p in candidate_paths if p['path_type'] == 'original')
    swapped_total = sum(1 for p in candidate_paths if p['path_type'] == 'swapped')
    aux_total = sum(
        1 for p in candidate_paths if p.get('path_subtype') == 'subblock_candidate'
    )
    logging.info(f"    - Original paths: {original_total}")
    logging.info(f"    - Swapped paths: {swapped_total}")
    logging.info(f"    - Auxiliary sub-block paths: {aux_total}")

    return candidate_paths


def run_phase_6_refactored(
    annotated_nodes: Dict[str, Dict],
    detailed_paths_json: str,
    repeat_clusters: List[Dict],
    gfa_links: List[Tuple],
    gfa_sequences: Dict[str, str]
) -> List[Dict]:
    """
    Phase 6: Syntenic Block Construction (Sprint 6 Refactored).
    Sprint 6 Fix v14: Complete rewrite using Phase 5 JSON output.
    
    This is the main entry point for Phase 6 with correct synteny logic.
    
    Args:
        annotated_nodes: Phase 4 annotated nodes
        detailed_paths_json: Path to Phase 5 detailed paths JSON file (Sprint 6 Fix v14)
        repeat_clusters: Phase 3 repeat units (renamed from repeat_clusters in Fix v12)
        gfa_links: GFA links
        gfa_sequences: GFA sequences
    
    Returns:
        List of candidate syntenic path dictionaries
    """
    logging.info("\n🚄 Sprint 6 - Phase 6: Syntenic Block Construction (Fix v14)")
    
    # Sprint 6 Fix v14: Load Phase 5 detailed paths from JSON
    logging.info(f"\n  📁 Loading Phase 5 detailed paths from: {detailed_paths_json}")
    try:
        with open(detailed_paths_json, 'r', encoding='utf-8') as f:
            detailed_paths_data = json.load(f)
        logging.info(f"  ✓ Loaded path data for {len(detailed_paths_data)} Repeat Units")
    except FileNotFoundError:
        logging.error(f"  ✗ Phase 5 output file not found: {detailed_paths_json}")
        return []
    except json.JSONDecodeError as e:
        logging.error(f"  ✗ Failed to parse JSON file: {e}")
        return []
    
    # Sprint 6 Fix v14: Context Summary
    logging.info("\n  📊 Context Summary (Phase 5 Integration):")
    logging.info(f"    - Repeat Units (Phase 5): {len(detailed_paths_data)} units with complete path info")
    
    total_regions = sum(len(unit_data['regions']) for unit_data in detailed_paths_data.values())
    total_original_paths = sum(len(unit_data['original_paths']) for unit_data in detailed_paths_data.values())
    total_swapped_paths = sum(len(unit_data['swapped_paths']) for unit_data in detailed_paths_data.values())
    
    # Sprint 38.3 cleanup: disambiguate this Phase-5 inventory from the Phase-6
    # swapped-path count printed later by ``build_syntenic_path_candidates``.
    logging.info(f"    - Total Regions: {total_regions}")
    logging.info(f"    - Phase 5 original-path inventory: {total_original_paths}")
    logging.info(f"    - Phase 5 swapped-path inventory: {total_swapped_paths}")
    
    logging.info("\n  Strategy: Use Phase 5 Original Path data for interface matching")
    logging.info("  Note: RepeatChain = physically contiguous RUnits, Syntenic Block = chains across locations")
    
    # ========== Step 1: Extract Repeat Chains ==========
    logging.info("\n  Step 1: Extracting Repeat Chains from Phase 5 Data...")
    
    # 1a. Extract node-based repeat chains from JSON (Backbone + Nested layers)
    logging.info("    1a. Extracting single-node chains from JSON (two-layer)...")
    # ✨ FIX v7.5: Now returns nesting map as well
    # ✨ Sprint 19: Added nested_gap_threshold for Layer 2 nested RU chains
    node_chains, nesting_map = extract_repeat_chains_from_json(
        detailed_paths_data, gap_threshold=30, nested_gap_threshold=100
    )
    
    # ✨ FIX v7.5: Save nesting map to JSON file
    # Extract output_dir and prefix from detailed_paths_json path
    if detailed_paths_json:
        output_dir = os.path.dirname(detailed_paths_json)
        json_filename = os.path.basename(detailed_paths_json)
        # Remove '_detailed_paths.json' suffix to get prefix
        prefix = json_filename.replace('_detailed_paths.json', '')
        
        nesting_map_file = os.path.join(output_dir, f"{prefix}_ru_nesting_map.json")
        try:
            with open(nesting_map_file, 'w', encoding='utf-8') as f:
                json.dump(nesting_map, f, indent=2, ensure_ascii=False)
            logging.info(f"      ✓ RU nesting map saved: {nesting_map_file}")
            logging.info(f"        - {len(nesting_map)} nested RU copies identified")
        except Exception as e:
            logging.warning(f"      ⚠️  Failed to save nesting map: {e}")
    else:
        logging.debug("      ℹ️  Skipping nesting map save (detailed_paths_json not provided)")
    
    # 1b. Extract connection-based repeat chains using interface matching
    logging.info("    1b. Extracting cross-node chains using interface matching...")
    connection_chains = extract_connection_chains_from_json(
        detailed_paths_data=detailed_paths_data,
        node_chains=node_chains,
        gap_threshold=30,
        boundary_threshold=500
    )
    
    # Sprint 6 Fix v13: Merge all chains (Step 1.1 and 1.2 ensure only chains with >= 2 units)
    all_chains = node_chains + connection_chains
    
    logging.info(f"  ✓ Step 1 Complete: {len(all_chains)} valid chains extracted")
    
    if not all_chains:
        logging.warning("  ⚠️  No valid chains found!")
        return []

    # ========== Step 2: Chain Optimization & Synteny Detection ==========
    # Sprint 6 Fix v14.4: Simplified Workflow (Merge 2a/2b, Simplify 2c)
    logging.info("  Step 2: Chain Optimization & Synteny Detection")
    logging.info("")
    
    # 2a. Maximal Physical Filtering (Combined Deduplication + Subset Filtering)
    logging.info("  2a. Maximal Physical Filtering")
    logging.info(f"    Input: {len(all_chains)} chains")
    
    # Table display
    header = "    | Chain Signature          | Location                      | Status        |"
    separator = "    |" + "-" * 26 + "|" + "-" * 31 + "|" + "-" * 15 + "|"
    logging.info(header)
    logging.info(separator)
    
    maximal_chains, subset_chains = filter_physically_contained_chains(all_chains)
    
    logging.info(
        f"    ✓ Output: {len(maximal_chains)} maximal chains "
        f"(+ {len(subset_chains)} subset chain(s) for aux emission)"
    )
    logging.info("")
    
    # 2c. Synteny Identification (Simplified)
    logging.info("  2c. Synteny Identification (Simplified)")
    logging.info(f"    Input: {len(maximal_chains)} maximal chains")
    logging.info("")
    
    syntenic_blocks = identify_syntenic_blocks_simplified(
        maximal_chains, subset_chains=subset_chains
    )
    
    if not syntenic_blocks:
        logging.info("    No syntenic blocks found (all chains are unique to single locations)")
        logging.info("")
        return []
    
    # Step 4: Build candidate paths
    candidate_paths = build_syntenic_path_candidates(
        syntenic_blocks, 
        detailed_paths_data, # Pass JSON data (Fix v14.6)
        repeat_clusters, 
        gfa_links, 
        gfa_sequences
    )
    
    # fix6.1 (B6 / L4-H2): report the primary vs auxiliary split explicitly so the
    # total no longer reads as an ambiguous count (e.g. "3" = 1 primary + 2 aux).
    _aux_count = sum(1 for _sb in syntenic_blocks
                     if getattr(_sb, 'is_auxiliary', False))
    _primary_count = len(syntenic_blocks) - _aux_count
    logging.info(f"\n✅ Phase 6 Complete:")
    logging.info(
        f"  - Syntenic Blocks Identified: {_primary_count} primary "
        f"+ {_aux_count} auxiliary (total {len(syntenic_blocks)})")
    logging.info(f"  - Candidate Paths Generated: {len(candidate_paths)}")
    
    return candidate_paths