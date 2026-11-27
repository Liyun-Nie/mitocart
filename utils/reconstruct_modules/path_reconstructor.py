#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Path Reconstructor Module - Phase 8 (Analysis Engine)
Sprint 8: Path Reconstruction & Recombination Analysis

This module acts as the core analysis engine for Phase 8.
It processes validation results from Phase 7 to reconstruct physical paths
and calculate recombination frequencies.

Core Functions:
1. Path Clustering: Merges fragmented paths based on Read Fingerprints (Jaccard Index).
2. Hierarchy Resolution: Handles nested relationships between Atomic Paths and Syntenic Blocks.
3. Frequency Calculation: Calculates true recombination frequencies based on independent physical paths.

Author: MitoCart Team
Date: 2026-01-12
"""

import json
import logging
import os
import re

from typing import Dict, List, Set, Tuple, Optional


def _l4_info(msg, *args, **kwargs):
    """Phase 8 narration.

    Assess attaches ``mitocart.l4.detail`` so these INFO lines stay in
    ``L4/l4_detailed.log`` and do not propagate to the main logger.
    Reconstruct, which does not attach that handler, keeps root logging.
    """
    detail = logging.getLogger('mitocart.l4.detail')
    if detail.handlers:
        detail.info(msg, *args, **kwargs)
    else:
        logging.getLogger().info(msg, *args, **kwargs)


def _l4_judgment(kind, unit, path, threshold, status, reason, evidence):
    unit_label = 'BLOCK' if kind == 'BLOCK' else 'RU'
    _l4_info(
        '[L4][P8][%s][%s=%s][PATH=%s] phase=P8 unit=%s path=%s T=%s '
        'status=%s reason=%s evidence=%s',
        kind, unit_label, unit, path or '-', unit, path or '-',
        threshold, status, reason, evidence or '-',
    )


def _diversity_reason(swapped_paths, valid_original, recombination_evidence,
                      min_support, should_collapse):
    """Map a diversity result to one stable reason code."""
    supports = []
    for path in swapped_paths or []:
        try:
            supports.append(int(path.get('support_count') or 0))
        except (TypeError, ValueError):
            supports.append(0)
    if should_collapse and recombination_evidence:
        return 'SWAPPED_VALID', 'PASS'
    if not swapped_paths:
        return 'NO_SWAPPED_PATH', 'NO_CONFIRMED_DIVERSITY'
    if supports and all(item == 0 for item in supports):
        return 'SWAPPED_ZERO_SUPPORT', 'NO_CONFIRMED_DIVERSITY'
    if not any(item >= min_support for item in supports):
        return 'SWAPPED_BELOW_THRESHOLD', 'NO_CONFIRMED_DIVERSITY'
    if not recombination_evidence:
        return 'BREAKPOINT_COORDINATE_MISSING', 'NO_CONFIRMED_DIVERSITY'
    if not valid_original:
        return 'ORIGINAL_CONTEXT_MISSING', 'NO_CONFIRMED_DIVERSITY'
    return 'SWAPPED_VALID', 'PASS'

# Sprint 8 Fix v7.3: Remove PathDeduplicator class, fully trust Phase 7 classification results
# Sprint 38.5 P-3: BLAST-based window rescue has been moved to Phase 7
# (``path_validator.compute_window_rescue_depths``). Phase 8 now only reads the
# resulting ``Rescue_Window_Min_Support`` / ``Rescue_Window_Max_Support``
# columns from the Phase 7 TSV, so no BLAST file handles, caches, or tuning
# knobs live in this module anymore.

class PathReconstructor:
    """
    Main orchestrator for Phase 8 analysis.
    
    ✨ Fix v8.3: Support passing unified_state to access injected nesting information
    ✨ Fix v8.5: Remove internal data loading logic, change to receive preloaded data from reconstruct.py
    ✨ Sprint 10 Fix: Accept min_support parameter for consistent path filtering across Phase 7/8
    ✨ Sprint 38.5 P-3: Drop BLAST rescue parameters; rescue evidence is now
       consumed from Phase 7 TSV columns.
    """
    def __init__(
        self,
        validation_summary_file: str,
        detailed_paths_file: str,
        unified_state=None,
        nesting_map: Dict = None,
        min_support: int = 1,
        output_dir: Optional[str] = None,
        prefix: Optional[str] = None,
    ):
        self.summary_file = validation_summary_file
        self.details_file = detailed_paths_file
        self.raw_paths = []
        self.block_paths = []
        self.atomic_paths = []
        self.final_events = []

        # ✨ Fix v8.3: Store unified_state reference
        self.unified_state = unified_state

        # ✨ Fix v8.5: Receive preloaded nesting_map directly (no longer load independently)
        self.nesting_map = nesting_map or {}

        # ✨ Sprint 10 Fix: Store min_support for Phase 8 diversity analysis filtering
        self.min_support = min_support

        # ✨ Fix v8.5: Remove detailed_paths_map lookup logic (change to parse full_path directly)
        self._collapsible_rus_cache = set()

        # Sprint 38.5 P-3: retained for informational logging only.
        self.output_dir = output_dir
        self.prefix = prefix

        # Phase 7 caches (populated lazily on first access). rescue caches are
        # keyed by path_id and hold ``(min_support, max_support)`` tuples
        # parsed from the Phase 7 summary TSV.
        self._phase6_support_cache: Optional[Dict[str, int]] = None
        self._phase6_bait_length_cache: Optional[Dict[str, int]] = None
        self._phase6_rescue_cache: Optional[Dict[str, Tuple[int, int]]] = None
        # Sprint 38.3 cleanup: RUs that belong to any canonical Syntenic Block.
        # Populated at the start of ``run_two_level_analysis`` and consumed by
        # ``_analyze_single_atomic_ru`` -> ``_filter_paths_by_nested_pairs``.
        self._all_block_member_rus: Set[str] = set()
    
    def _get_upstream_downstream_nodes(self, path: Dict) -> Tuple[str, str]:
        """
        ✨ v9 adapted: Extract upstream/downstream nodes from connection or direct fields.
        
        Replaces string parsing with direct field access.
        
        Args:
            path: Path dictionary from unified_state
            
        Returns:
            (upstream_node_with_orient, downstream_node_with_orient)
            Example: ('edge_12+', 'edge_8-')
        """
        # v9 format: check connection first
        connection = path.get('connection', {})
        if connection:
            upstream_info = connection.get('upstream', {})
            downstream_info = connection.get('downstream', {})
            upstream = upstream_info.get('node', '')
            upstream_orient = upstream_info.get('strand', '+')
            downstream = downstream_info.get('node', '')
            downstream_orient = downstream_info.get('strand', '+')
        else:
            # v8 format: direct fields
            upstream = path.get('upstream_node', '')
            upstream_orient = path.get('upstream_orient', '+')
            downstream = path.get('downstream_node', '')
            downstream_orient = path.get('downstream_orient', '+')
        
        return f"{upstream}{upstream_orient}", f"{downstream}{downstream_orient}"
    
    def _get_flanking_lengths_from_path(self, path: Dict) -> Tuple[int, int]:
        """
        ✨ Phase 8 Fix: Extract N_IU and N_ID lengths directly from path object.
        
        Replaces string parsing with direct field access.
        
        Args:
            path: Path dictionary from unified_state
            
        Returns:
            Tuple[int, int]: (n_iu_length, n_id_length)
        """
        n_iu = path.get('U_source_N_IU_len', 0)
        n_id = path.get('D_source_N_ID_len', 0)
        
        # Ensure they are integers
        if not isinstance(n_iu, int):
            n_iu = 0
        if not isinstance(n_id, int):
            n_id = 0
        
        return n_iu, n_id
    
    def _get_block_structure(self, path: Dict) -> Dict:
        """
        ✨ v9 adapted: Extract block structure from structure field or block_structure.
        
        Replaces string parsing with direct field access.
        
        Args:
            path: Path dictionary from unified_state
            
        Returns:
            Dict with block structure info, or None if not a block path
        """
        # v9 format: check structure.unit_ids first
        structure = path.get('structure', {})
        if structure and 'unit_ids' in structure:
            unit_ids = structure.get('unit_ids', [])
            if len(unit_ids) > 1:
                return {
                    'signature': ' -> '.join(unit_ids),
                    'unit_ids': unit_ids,
                    'span_type': structure.get('span_type', 'multi_node'),
                    'ordered_nodes': structure.get('node_sequence', [])
                }
        
        # v8 format: check block_structure field
        if 'block_structure' in path:
            return path['block_structure']
        
        # Fallback: construct from unit_sequence
        unit_seq = path.get('unit_sequence', [])
        if len(unit_seq) > 1:
            return {
                'signature': ' -> '.join(unit_seq),
                'unit_ids': unit_seq
            }
        
        return None
    
    def _parse_full_path_metrics(self, full_path: str) -> dict:
        """
        Extract complete information from Phase 7 validated Full_Path string.
        
        ✨ Fix v8.5: Replace failed detailed_paths_map lookup method, parse Phase 7 TSV Full_Path directly.
        
        Format: U(edge_12-[38969bp] + edge_1+.N_IU[1122bp]) -> RU0 -> D(edge_1+.N_ID[987bp] + edge_8-[3733bp])
        Block:  U(edge_12-[38969bp] + edge_1+.N_IU[209bp]) -> [RU2 -> RU0 -> RU1] -> D(edge_1+.N_ID[2bp] + edge_8-[3733bp])
        
        Returns:
            {
                'n_iu': 1122,
                'n_id': 987,
                'upstream_node': 'edge_12-',
                'downstream_node': 'edge_8-',
                'ru_host_node': 'edge_1+'  # Host node of N_IU/N_ID
            }
        """
        import re
        
        result = {
            'n_iu': 0, 
            'n_id': 0, 
            'upstream_node': '', 
            'downstream_node': '', 
            'ru_host_node': ''
        }
        
        if not full_path:
            return result
        
        # Extract N_IU: edge_1+.N_IU[1122bp]
        iu_match = re.search(r'(edge_\d+[+-])\.N_IU\[(\d+)bp\]', full_path)
        if iu_match:
            result['ru_host_node'] = iu_match.group(1)
            result['n_iu'] = int(iu_match.group(2))
        
        # Extract N_ID: edge_1+.N_ID[987bp]
        id_match = re.search(r'(edge_\d+[+-])\.N_ID\[(\d+)bp\]', full_path)
        if id_match:
            result['n_id'] = int(id_match.group(2))
            # If N_IU host node not found, use N_ID host node
            if not result['ru_host_node']:
                result['ru_host_node'] = id_match.group(1)
        
        # Extract upstream node (first edge in U)
        u_match = re.search(r'U\((edge_\d+[+-])', full_path)
        if u_match:
            result['upstream_node'] = u_match.group(1)
        
        # Extract downstream node (last edge in D)
        # Use more lenient matching: find last edge in D(...)
        d_section = re.search(r'D\(([^)]+)\)', full_path)
        if d_section:
            d_content = d_section.group(1)
            # Find all edges in downstream content
            edges = re.findall(r'(edge_\d+[+-])', d_content)
            if edges:
                result['downstream_node'] = edges[-1]  # Take the last one
        
        return result
    
    def _log_path_details(self, path: Dict, ru_id: str, path_type: str):
        """
        Print detailed information of a single path.
        
        ✨ Fix v8.3: New method, display complete path source, flanking information, parental information and nesting status
        ✨ Fix v8.4: Read N_IU/N_ID directly from detailed_paths_map, replace failed regex parsing
        ✨ Fix v8.5: Abandon lookup method, parse all information directly from Phase 7 full_path field
        
        Args:
            path: Path object
            ru_id: RU ID
            path_type: Path type ("Original" or "Swapped")
        """
        path_id = path.get('path_id', 'unknown')
        support = path.get('support_count', 0)
        
        # ✨ v9.8 Fix: full_path may be a dict (v9.x) or string (legacy)
        full_path_raw = path.get('full_path', '')
        if isinstance(full_path_raw, dict):
            full_path = full_path_raw.get('string', '')
        else:
            full_path = full_path_raw
        
        # ✨ Fix v8.5: Parse Full_Path directly to get all information
        metrics = self._parse_full_path_metrics(full_path) if full_path else {}
        
        # Extract RU copy information (physical source)
        ru_copy_info = path.get('ru_copy_info', {})
        physical_copy = ru_copy_info.get('physical_copy', '')
        copy_upstream = ru_copy_info.get('copy_used_for_upstream', '')
        copy_downstream = ru_copy_info.get('copy_used_for_downstream', '')
        
        # Check nesting status
        nesting_info = ""
        if self.unified_state:
            # Get path information from unified_state (if injected nesting context exists)
            unified_path = self.unified_state.paths.get(path_id, {})
            nesting_context = unified_path.get('nesting_context', {})
        elif self.nesting_map:
            # BUG-4 Fix: nesting_map values are now lists of nesting entries
            nesting_key = f"{ru_id}@{physical_copy.rstrip('+-')}" if physical_copy else None
            nesting_context = {}
            if nesting_key and nesting_key in self.nesting_map:
                nest_entries = self.nesting_map[nesting_key]
                if nest_entries:
                    first_entry = nest_entries[0] if isinstance(nest_entries, list) else nest_entries
                    nesting_context = {
                        'is_nested': True,
                        'parent_ru': first_entry.get('nested_in_ru', ''),
                        'parent_node': first_entry.get('nested_in_node', '')
                    }
        else:
            nesting_context = {}
        
        # ✨ Fix v8.12: For Swapped Path, verify if parental_pair is truly nested
        if path_type == "Swapped" and nesting_context.get('is_nested', False):
            parental_pair = ru_copy_info.get('parental_pair')
            
            if parental_pair and isinstance(parental_pair, (tuple, list)) and len(parental_pair) == 2:
                # Extract pure node name
                node1 = parental_pair[0].rstrip('+-') if isinstance(parental_pair[0], str) else str(parental_pair[0])
                node2 = parental_pair[1].rstrip('+-') if isinstance(parental_pair[1], str) else str(parental_pair[1])
                pair_nodes = tuple(sorted([node1, node2]))
                
                # Get fully_nested_pairs from instance variable (needs to be set before calling)
                # Only mark as nested when parental_pair is in fully_nested_pairs
                if hasattr(self, 'current_fully_nested_pairs') and pair_nodes in self.current_fully_nested_pairs:
                    parent_ru = nesting_context.get('parent_ru', '')
                    parent_node = nesting_context.get('parent_node', '')
                    nesting_info = f" [Nested in {parent_ru} @ {parent_node}]"
                # else: parental_pair not in fully_nested_pairs, do not mark as nested
            else:
                # Cannot extract parental_pair, use original logic
                parent_ru = nesting_context.get('parent_ru', '')
                parent_node = nesting_context.get('parent_node', '')
                nesting_info = f" [Nested in {parent_ru} @ {parent_node}]"
        elif nesting_context.get('is_nested', False):
            # Original Path or non-Swapped paths use original logic
            parent_ru = nesting_context.get('parent_ru', '')
            parent_node = nesting_context.get('parent_node', '')
            nesting_info = f" [Nested in {parent_ru} @ {parent_node}]"
        
        # Print log
        _l4_info(f"      • {path_id} [{path_type}]{nesting_info}")
        
        # ✨ Fix v8.5: Route field directly prints Full_Path (format requested by user)
        if full_path:
            _l4_info(f"        Route:   {full_path}")
        else:
            # Fallback to simplified route
            upstream = f"{path.get('upstream_node', '')}{path.get('upstream_orient', '')}"
            downstream = f"{path.get('downstream_node', '')}{path.get('downstream_orient', '')}"
            _l4_info(f"        Route:   U({upstream}) -> {ru_id} -> D({downstream})")
        
        # RU host node information (if exists)
        if metrics.get('ru_host_node'):
            _l4_info(f"        RU Host: {metrics['ru_host_node']}")
        
        # ✨ Fix v8.6: Delete redundant Source line (already explained in Block Group)
        
        # Flanking information (accurate value parsed from Full_Path)
        _l4_info(f"        Flank:   N_IU: {metrics.get('n_iu', 0)}bp | N_ID: {metrics.get('n_id', 0)}bp")
        _l4_info(f"        Support: {support} reads")
        
        # ✨ Fix v8.6: Move Swapped path Parents information after Support
        # ✨ Fix v8.19: Ensure Parents information includes orientation information
        if path_type == "Swapped":
            upstream_parent = None
            downstream_parent = None
            
            # Prefer extracting directional node information from parental_pair
            parental_pair = ru_copy_info.get('parental_pair', [])
            if parental_pair and len(parental_pair) == 2:
                upstream_parent = parental_pair[0]
                downstream_parent = parental_pair[1]
                
                # If parental_pair does not contain orientation, try to extract from full_path
                if isinstance(upstream_parent, str) and not upstream_parent.endswith(('+', '-')):
                    import re
                    if full_path:
                        u_match = re.search(rf'{re.escape(upstream_parent)}([+-])', full_path)
                        if u_match:
                            upstream_parent = f"{upstream_parent}{u_match.group(1)}"
                        else:
                            upstream_parent = f"{upstream_parent}+"  # Default
                
                if isinstance(downstream_parent, str) and not downstream_parent.endswith(('+', '-')):
                    import re
                    if full_path:
                        d_match = re.search(rf'{re.escape(downstream_parent)}([+-])', full_path)
                        if d_match:
                            downstream_parent = f"{downstream_parent}{d_match.group(1)}"
                        else:
                            downstream_parent = f"{downstream_parent}+"  # Default
            
            # If parental_pair is not available, fallback to copy_used_for_* but ensure orientation is included
            if not upstream_parent or not downstream_parent:
                if copy_upstream and not copy_upstream.endswith(('+', '-')):
                    import re
                    if full_path:
                        u_match = re.search(rf'{re.escape(copy_upstream)}([+-])', full_path)
                        if u_match:
                            copy_upstream = f"{copy_upstream}{u_match.group(1)}"
                        else:
                            copy_upstream = f"{copy_upstream}+"  # Default
                    else:
                        copy_upstream = f"{copy_upstream}+"  # Default
                
                if copy_downstream and not copy_downstream.endswith(('+', '-')):
                    import re
                    if full_path:
                        d_match = re.search(rf'{re.escape(copy_downstream)}([+-])', full_path)
                        if d_match:
                            copy_downstream = f"{copy_downstream}{d_match.group(1)}"
                        else:
                            copy_downstream = f"{copy_downstream}+"  # Default
                    else:
                        copy_downstream = f"{copy_downstream}+"  # Default
                
                if not upstream_parent:
                    upstream_parent = copy_upstream
                if not downstream_parent:
                    downstream_parent = copy_downstream
            
            # Output Parents information (ensure orientation is included)
            if upstream_parent and downstream_parent:
                _l4_info(f"        Parents: {upstream_parent} (Upstream source) ⇄ {downstream_parent} (Downstream source)")
            elif upstream_parent:
                _l4_info(f"        Parents: {upstream_parent} (Upstream source)")
            elif downstream_parent:
                _l4_info(f"        Parents: {downstream_parent} (Downstream source)")
        
        _l4_info("")  # Empty line separator
    
    def _get_ru_info_from_path(self, path: Dict) -> Tuple[str, List[str]]:
        """
        ✨ Phase 8 Fix: Extract RU information directly from path object.
        
        Replaces string parsing with direct field access.
        
        Args:
            path: Path dictionary from unified_state
            
        Returns:
            (unit_id, unit_sequence)
            - Atomic: ('RU0', [])
            - Block:  ('', ['RU2', 'RU0', 'RU1'])
        """
        # Check if it's a block path
        unit_seq = path.get('unit_sequence', [])
        
        if len(unit_seq) > 1:
            # Block path
            return ('', unit_seq)
        elif len(unit_seq) == 1:
            # Atomic path with unit_sequence
            return (unit_seq[0], [])
        else:
            # Fallback: try unit_id field
            unit_id = path.get('unit_id', '')
            if unit_id:
                return (unit_id, [])
        
        return ('', [])
    
    def _group_atomic_by_ru(self) -> Dict[str, List[Dict]]:
        """
        Group Atomic Paths by RU only (Block Paths processed separately).
        
        ✨ Fix v8.7: Field name compatibility, load all paths (including support=0)
        
        Returns:
            Dict[ru_id, List[atomic_path_objects]]
        """
        ru_to_paths = {}
        
        for path in self.atomic_paths:
            # ✨ Fix v8.6 requirement (4): Load all paths, including support_count=0
            # Remove filter: if path.get('support_count', 0) < 1: continue
            
            # ✨ Fix v8.7: Field name compatibility (prefer unit_id, fallback to ru_id)
            ru_id = path.get('unit_id') or path.get('ru_id')
            if not ru_id:
                continue
            
            if ru_id not in ru_to_paths:
                ru_to_paths[ru_id] = []
            ru_to_paths[ru_id].append(path)
        
        return ru_to_paths
    
    def _filter_paths_by_nested_pairs(
        self, 
        ru_id: str, 
        paths: List[Dict], 
        block_rus: Set[str]
    ) -> Tuple[List[Dict], Dict]:
        """
        Filter paths based on repeat sequence pairs.
        
        ✨ FIX v7.5: Use parental_pair recorded in Phase 5 and nesting_map from Phase 6
        ✨ Fix v8.19: Get real physical copy count from unified_state, not just node name statistics
        
        Core logic:
        1. If both copies in swapped path parental_pair are nested in Block RU → filter
        2. If at least one copy is independent (not in nesting_map, or not in block_rus) → keep
        
        Args:
            ru_id: RU ID (e.g., 'RU4')
            paths: List of path dicts for this RU
            block_rus: Set of RU IDs that are part of Block Paths
        
        Returns:
            filtered_paths: List of paths after filtering
            filter_info: Dict with filtering statistics
        """
        if not self.nesting_map:
            return paths, {
                'total': len(paths), 'filtered': 0, 'kept': len(paths),
                'nested_in_block': [], 'independent_copies': [],
                'physical_copies_count': 0, 'fully_nested_pairs': [],
                'filtered_details': []
            }
        
        # ✨ Fix v8.19: Get real physical copy information from unified_state
        physical_copies_count = 0
        physical_copies_info = {}
        if self.unified_state and hasattr(self.unified_state, 'repeat_units'):
            ru_info = self.unified_state.repeat_units.get(ru_id, {})
            regions = ru_info.get('regions', [])
            physical_copies_count = len(regions)  # Real physical copy count
            
            # Build physical copy information mapping (for subsequent processing)
            for region in regions:
                node = region.get('node', '')
                strand = region.get('strand', '+')
                if node:
                    if node not in physical_copies_info:
                        physical_copies_info[node] = []
                    physical_copies_info[node].append({
                        'node': node,
                        'strand': strand,
                        'start': region.get('start', 0),
                        'end': region.get('end', 0)
                    })
        
        # 1. Identify which copies are nested in Block RU
        nested_in_block = set()
        independent_copies = set()
        
        # Extract all involved copy nodes from paths (for nesting check)
        all_copies = set()
        for path in paths:
            ru_copy_info = path.get('ru_copy_info', {})
            if ru_copy_info.get('ru_id') == ru_id:
                upstream_copy = ru_copy_info.get('copy_used_for_upstream')
                downstream_copy = ru_copy_info.get('copy_used_for_downstream')
                if upstream_copy:
                    # ✨ FIX v7.6: Extract pure node name (remove orientation symbols +/-)
                    node_name = upstream_copy.rstrip('+-') if isinstance(upstream_copy, str) else upstream_copy
                    all_copies.add(node_name)
                if downstream_copy:
                    # ✨ FIX v7.6: Extract pure node name (remove orientation symbols +/-)
                    node_name = downstream_copy.rstrip('+-') if isinstance(downstream_copy, str) else downstream_copy
                    all_copies.add(node_name)
        
        for copy_node in all_copies:
            if not copy_node:
                continue
            
            # BUG-4 Fix: nesting_map values are now lists of nesting entries
            nesting_key = f"{ru_id}@{copy_node}"
            if nesting_key in self.nesting_map:
                nest_entries = self.nesting_map[nesting_key]
                entries_list = nest_entries if isinstance(nest_entries, list) else [nest_entries]
                any_in_block = any(
                    e.get('nested_in_ru', '') in block_rus
                    and e.get('type', 'nested') == 'nested'
                    for e in entries_list
                )
                if any_in_block:
                    nested_in_block.add(copy_node)
                else:
                    independent_copies.add(copy_node)
            else:
                independent_copies.add(copy_node)
        
        # 2. Build fully nested sequence pair set
        fully_nested_pairs = set()
        for c1 in nested_in_block:
            for c2 in nested_in_block:
                if c1 != c2:
                    pair = tuple(sorted([c1, c2]))
                    fully_nested_pairs.add(pair)
        
        # 3. Filter paths
        filtered_paths = []
        filtered_out = []
        
        for path in paths:
            ru_copy_info = path.get('ru_copy_info', {})
            is_swapped = ru_copy_info.get('is_swapped', False)
            parental_pair = ru_copy_info.get('parental_pair')
            
            if is_swapped and parental_pair:
                # ✨ FIX v7.6: Extract pure node name from directional parental_pair
                # parental_pair format: ('edge_1+', 'edge_4-') or old format ('edge_1', 'edge_4')
                if isinstance(parental_pair, (tuple, list)) and len(parental_pair) == 2:
                    # Extract pure node name (remove orientation symbols)
                    node1 = parental_pair[0].rstrip('+-') if isinstance(parental_pair[0], str) else parental_pair[0]
                    node2 = parental_pair[1].rstrip('+-') if isinstance(parental_pair[1], str) else parental_pair[1]
                    pair_nodes = tuple(sorted([node1, node2]))
                    
                    # Use parental_pair recorded in Phase 5 (node level)
                    if pair_nodes in fully_nested_pairs:
                        # ✨ v9.20: 移除 nesting_context 更新，统一使用顶层 nesting_map
                        # nesting_context 字段是冗余的，Step 1 的过滤结果不需要存储到 path 中
                        
                        filtered_out.append({
                            'path_id': path['path_id'],
                            'reason': 'nested_pair',
                            'pair': parental_pair,  # Preserve original directional information for logging
                            'pair_nodes': pair_nodes  # Pure node name for filtering judgment
                        })
                        continue
            
            filtered_paths.append(path)
        
        # 4. Build log information
        # ✨ Fix v8.19: If cannot get from unified_state, fallback to node count statistics
        if physical_copies_count == 0:
            physical_copies_count = len(all_copies)
        
        filter_info = {
            'total': len(paths),
            'filtered': len(filtered_out),
            'kept': len(filtered_paths),
            'nested_in_block': list(nested_in_block),
            'independent_copies': list(independent_copies),
            'physical_copies_count': physical_copies_count,  # ✨ Fix v8.19: Real physical copy count
            'fully_nested_pairs': list(fully_nested_pairs),
            'filtered_details': filtered_out
        }
        
        return filtered_paths, filter_info
    
    # ====== Sprint 38.3: Canonical Block + Layered Judgement + BLAST Rescue ======

    @staticmethod
    def _canonical_block_key(ru_seq_tuple: tuple) -> tuple:
        """Merge forward and reverse Block sequences into a single canonical key.
        e.g. ('RU7','RU6','RU5') and ('RU5','RU6','RU7') → ('RU5','RU6','RU7')
        """
        return min(ru_seq_tuple, tuple(reversed(ru_seq_tuple)))

    def _load_phase6_support_counts(self) -> Dict[str, int]:
        """Load ``{path_id: Support_Count}`` from Phase 7 ``path_validation_summary.tsv``.

        Sprint 38.5 P-3: the TSV is now 9 columns; this loader also populates
        ``self._phase6_bait_length_cache`` and ``self._phase6_rescue_cache``
        (``path_id -> (rescue_min, rescue_max)``). The rescue cache is
        consumed downstream by ``_analyze_block_layer`` and
        ``_analyze_single_atomic_ru`` to judge PASS/FAIL without re-running
        BLAST in Phase 8.
        """
        if self._phase6_support_cache is not None:
            return self._phase6_support_cache

        support: Dict[str, int] = {}
        bait_len: Dict[str, int] = {}
        rescue: Dict[str, Tuple[int, int]] = {}
        if not self.summary_file or not os.path.exists(self.summary_file):
            logging.warning(
                f"  [Phase6Loader] summary file missing: {self.summary_file}"
            )
            self._phase6_support_cache = support
            self._phase6_bait_length_cache = bait_len
            self._phase6_rescue_cache = rescue
            return support

        try:
            with open(self.summary_file, 'r', encoding='utf-8') as fh:
                header = fh.readline().rstrip('\n').split('\t')
                try:
                    idx_id = header.index('Path_ID')
                    idx_bait = header.index('Bait_Length')
                    idx_support = header.index('Support_Count')
                except ValueError:
                    logging.warning(
                        "  [Phase6Loader] unexpected header; expected Path_ID/Bait_Length/Support_Count"
                    )
                    self._phase6_support_cache = support
                    self._phase6_bait_length_cache = bait_len
                    self._phase6_rescue_cache = rescue
                    return support
                # Sprint 38.5 P-3: optional rescue columns (may be absent on
                # older runs; treat missing as empty).
                idx_rescue_min = (
                    header.index('Rescue_Window_Min_Support')
                    if 'Rescue_Window_Min_Support' in header else -1
                )
                idx_rescue_max = (
                    header.index('Rescue_Window_Max_Support')
                    if 'Rescue_Window_Max_Support' in header else -1
                )

                for line in fh:
                    if not line.strip():
                        continue
                    parts = line.rstrip('\n').split('\t')
                    if len(parts) <= max(idx_id, idx_bait, idx_support):
                        continue
                    pid = parts[idx_id]
                    try:
                        support[pid] = int(parts[idx_support])
                    except ValueError:
                        support[pid] = 0
                    try:
                        bait_len[pid] = int(parts[idx_bait])
                    except ValueError:
                        bait_len[pid] = 0

                    if (idx_rescue_min >= 0 and idx_rescue_max >= 0
                            and len(parts) > idx_rescue_max):
                        raw_min = parts[idx_rescue_min].strip()
                        raw_max = parts[idx_rescue_max].strip()
                        if raw_min != '' and raw_max != '':
                            try:
                                rescue[pid] = (int(raw_min), int(raw_max))
                            except ValueError:
                                pass
        except OSError as exc:
            logging.warning(f"  [Phase6Loader] cannot read {self.summary_file}: {exc}")

        self._phase6_support_cache = support
        self._phase6_bait_length_cache = bait_len
        self._phase6_rescue_cache = rescue
        return support

    def _get_phase6_bait_length(self, path_id: str) -> int:
        if self._phase6_bait_length_cache is None:
            self._load_phase6_support_counts()
        return (self._phase6_bait_length_cache or {}).get(path_id, 0)

    def _get_rescue_depths(self, path_id: str) -> Optional[Tuple[int, int]]:
        """Return ``(rescue_min, rescue_max)`` for ``path_id`` if Phase 7
        recorded window rescue for it; otherwise ``None``.
        """
        if self._phase6_rescue_cache is None:
            self._load_phase6_support_counts()
        return (self._phase6_rescue_cache or {}).get(path_id)

    def _rebuild_block_paired_matrix(
        self,
        ru_seq: tuple,
        block_paths: List[Dict],
        diversity_result: Dict,
    ) -> List[Dict]:
        """Expose block-level paired split points for graph_normalizer.

        Phase 6's diversity analysis already builds `paired_split_matrix` entries
        that anchor to the block's upstream/downstream nodes; we simply hoist
        them out for the caller so the block conclusion can be injected into
        `global_split_points_matrix` without re-deriving coordinates.
        """
        paired = diversity_result.get('paired_split_matrix', []) or []
        if paired:
            return list(paired)

        # Synthesize a minimal pair from the anchors on the block paths so that
        # graph_normalizer still receives a split instruction even when the
        # downstream diversity analyser declined to emit one (e.g. during
        # BLAST rescue).
        fallback = []
        seen_pairs = set()
        for path in block_paths:
            u_node = path.get('upstream_node')
            d_node = path.get('downstream_node')
            if not (u_node and d_node):
                continue
            key = (u_node, d_node)
            if key in seen_pairs:
                continue
            seen_pairs.add(key)
            # Normalization instruction for graph_normalizer. Coordinates are
            # the block-path anchors, not a recombination breakpoint pair, so
            # Assess must not count the record in |S|.
            fallback.append({
                'ru_id': ' -> '.join(ru_seq),
                'upstream': [u_node, 0],
                'downstream': [d_node, 0],
                'support': path.get('support_count'),
                'source_event_ids': (
                    [path.get('path_id')] if path.get('path_id') else []),
                'normalization_only': True,
                'coordinate_origin': 'block_anchor_fallback',
            })
        return fallback

    def _rebuild_block_path_object(
        self,
        ru_seq: tuple,
        block_paths: List[Dict],
        diversity_result: Dict,
        strategy: str,
        extra: Optional[Dict] = None,
    ) -> Dict:
        """Package a canonical block-level conclusion record for ru_summary."""
        block_id = ' -> '.join(ru_seq)
        paired = self._rebuild_block_paired_matrix(ru_seq, block_paths, diversity_result)
        real_pairs = [
            item for item in paired
            if isinstance(item, dict)
            and not item.get('normalization_only')
            and item.get('coordinate_origin') != 'block_anchor_fallback'
        ]
        record = {
            # Path continuity is not a confirmed recombination breakpoint.
            'is_recombination': bool(real_pairs),
            'path_supported': True,
            'block_reason': 'BLOCK_PATH_SUPPORTED',
            'mode': 'Diversity' if strategy == 'support' else 'BlastDepth',
            'level': 'block',
            'paths': block_paths,
            'paired_split_matrix': paired,
            'evidence_strategy': strategy,
        }
        if extra:
            record.update(extra)
        record['block_id'] = block_id
        return record

    def _purge_absorbed_atomic_splits(
        self,
        ru_seq: tuple,
        ru_summary: Dict,
    ) -> None:
        """Mark atomic RUs absorbed by a block without deleting their pairs.

        The graph normalizer still skips these records via ``absorbed_by_block``.
        Assess |S| keeps the atomic ``paired_split_matrix``.
        """
        absorbed = set(ru_seq)
        if not absorbed:
            return
        block_id = ' -> '.join(ru_seq)
        for ru_id in absorbed:
            ru_rec = ru_summary.get(ru_id)
            if not ru_rec or ru_rec.get('level') != 'atomic':
                continue
            ru_rec['absorbed_by_block'] = block_id
            ru_rec['normalizer_skip'] = True

    def _analyze_block_layer(
        self,
        ru_seq: tuple,
        block_paths: List[Dict],
        indent: str = "  ",
    ) -> Dict:
        """Unified judgement: Phase 6 Support_Count first, Phase 7 rescue fallback.

        Sprint 38.5 P-3: rescue no longer runs BLAST here. We consume
        ``Rescue_Window_Min_Support`` / ``Rescue_Window_Max_Support`` columns
        from the Phase 7 TSV: when the conventional diversity test fails, we
        inspect every block path with Support_Count=0 and PASS as soon as
        ``rescue_min >= self.min_support`` for any such path.
        """
        block_id = ' -> '.join(ru_seq)
        primary = self._analyze_block_group(
            ru_seq, block_paths, log_prefix=indent + "  "
        )

        support_counts = self._load_phase6_support_counts()
        max_support = 0
        for p in block_paths:
            pid = p.get('path_id', '')
            c = support_counts.get(pid, 0)
            if c > max_support:
                max_support = c
        primary['evidence_strategy'] = 'support'
        primary['support_max'] = max_support
        primary['min_support_threshold'] = self.min_support
        primary['path_supported'] = bool(primary.get('is_recombination'))
        primary['block_reason'] = (
            'BLOCK_PATH_SUPPORTED' if primary['path_supported']
            else 'BLOCK_PATH_UNSUPPORTED')
        # Summary moved to the Layered Judgment Summary table (P-4); keep a
        # debug-level trace here for forensic runs.
        logging.debug(
            f"{indent}[Layer {len(ru_seq)}-RU] [{block_id}] strategy=support "
            f"max_support={max_support} threshold={self.min_support} "
            f"is_recomb={primary['is_recombination']}"
        )

        if primary['is_recombination']:
            return primary

        # Rescue fallback: scan Phase 7 rescue columns for zero-support paths.
        rescue_records: List[Dict] = []
        rescued = False
        rescue_min_best = 0
        rescue_max_best = 0
        for p in block_paths:
            pid = p.get('path_id', '')
            support_val = support_counts.get(pid, 0)
            if support_val > 0:
                continue
            rescue_entry = self._get_rescue_depths(pid)
            if rescue_entry is None:
                continue
            r_min, r_max = rescue_entry
            evidence = {
                'path_id': pid,
                'strategy': 'window_rescue',
                'rescue_min': r_min,
                'rescue_max': r_max,
                'min_support': self.min_support,
            }
            rescue_records.append(evidence)
            if r_min > rescue_min_best:
                rescue_min_best = r_min
            if r_max > rescue_max_best:
                rescue_max_best = r_max
            if r_min >= self.min_support:
                rescued = True
                evidence['verdict'] = 'PASS'
                break
            evidence['verdict'] = 'FAIL'

        primary['rescue_evidence'] = rescue_records
        primary['rescue_min_best'] = rescue_min_best
        primary['rescue_max_best'] = rescue_max_best

        if rescued:
            # Window rescue proves path continuity. It does not confirm a
            # recombination breakpoint and must not erase atomic pairs.
            primary['path_supported'] = True
            primary['is_recombination'] = False
            primary['block_reason'] = 'BLOCK_PATH_SUPPORTED'
            primary['mode'] = 'BlastDepth'
            primary['status'] = 'window_rescue'
            primary['evidence_strategy'] = 'blast_depth'
            logging.debug(
                f"{indent}[Layer {len(ru_seq)}-RU] [{block_id}] "
                f"rescue=PASS path_supported=True is_recombination=False"
            )

        return primary

    # -- Sprint 38.3 Phase 8 layered helpers ------------------------------

    def _collect_layer_candidates(
        self,
        layer_size: int,
        ru_seq: tuple,
        block_paths: List[Dict],
        aux_groups: Dict[tuple, List[Dict]],
        remaining_rus: set,
        ru_to_atomic: Dict[str, List[Dict]],
    ) -> List[Tuple[tuple, List[Dict]]]:
        """Return ``[(key_tuple, paths_list), ...]`` for a given layer size.

        * ``layer_size == N`` → single parent entry (always evaluated first,
          using the full parent path pool, regardless of ``remaining_rus`` —
          the parent layer is the first question asked about the block).
        * ``1 < layer_size < N`` → aux sub-blocks whose RUs are still in
          ``remaining_rus``.
        * ``layer_size == 1`` → remaining RUs as atomic candidates.
        """
        N = len(ru_seq)
        if layer_size == N:
            return [(tuple(ru_seq), block_paths)] if block_paths else []

        if layer_size > 1:
            candidates: List[Tuple[tuple, List[Dict]]] = []
            for aux_key, paths in (aux_groups or {}).items():
                if len(aux_key) != layer_size:
                    continue
                if not set(aux_key).issubset(remaining_rus):
                    continue
                if paths:
                    candidates.append((tuple(aux_key), paths))
            # Deterministic ordering: by RU tuple string
            candidates.sort(key=lambda x: x[0])
            return candidates

        # layer_size == 1
        atomic_cands: List[Tuple[tuple, List[Dict]]] = []
        for ru in sorted(remaining_rus):
            atomic_cands.append(((ru,), ru_to_atomic.get(ru, [])))
        return atomic_cands

    def _inject_subblock_split(
        self,
        key: tuple,
        result: Dict,
        candidate_paths: List[Dict],
        ru_summary: Dict,
        global_split_points_matrix: Dict,
        all_events: list,
        parent_block_id: Optional[str],
    ) -> None:
        """Record a passing sub-block / aux layer conclusion (layer_size>=2)."""
        diversity = result.get('test_result', {}) or {}
        aux_id = ' -> '.join(key)
        ru_summary[aux_id] = self._rebuild_block_path_object(
            key, candidate_paths, diversity,
            strategy=result.get('evidence_strategy', 'support'),
            extra={
                'rescue_evidence': result.get('rescue_evidence'),
                'support_max': result.get('support_max'),
                'parent_block': parent_block_id,
                'aux': parent_block_id is not None and aux_id != parent_block_id,
                'layer_size': len(key),
            },
        )
        all_events.extend(result.get('summary', []))
        matrix = diversity.get('split_points_matrix', {})
        if matrix:
            global_split_points_matrix['upstream'].extend(
                matrix.get('upstream', [])
            )
            global_split_points_matrix['downstream'].extend(
                matrix.get('downstream', [])
            )
        self._purge_absorbed_atomic_splits(key, ru_summary)

    def _inject_promoted_parent_split(
        self,
        ru_seq: tuple,
        layer_passes: List[Tuple[tuple, Dict, List[Dict]]],
        ru_summary: Dict,
        global_split_points_matrix: Dict,
        all_events: list,
    ) -> None:
        """Promote multiple sub-block PASSes whose union == parent RU set to a
        single parent-level split injection (max_coverage semantics).

        * ``layer_passes`` elements: ``(aux_key, aux_result, aux_paths)``
        * Merges the per-sub-block ``split_points_matrix`` entries under the
          parent key and deduplicates on ``(node, abs_coord)``.
        * Strategy resolves to ``'blast_depth'`` iff all contributing sub-blocks
          were rescued by BLAST; otherwise ``'support'``.
        """
        block_id = ' -> '.join(ru_seq)
        strategies = {
            (res.get('evidence_strategy') or 'support')
            for _, res, _ in layer_passes
        }
        promoted_strategy = (
            'blast_depth' if strategies == {'blast_depth'} else 'support'
        )

        # Merge split_points_matrix across contributors (dedup).
        merged_upstream: List[List] = []
        merged_downstream: List[List] = []
        seen_up = set()
        seen_dn = set()
        merged_paired: List[Dict] = []
        seen_paired = set()
        rescue_records: List[Dict] = []
        support_max_values: List[int] = []
        contributing_paths: List[Dict] = []

        for key, result, paths in layer_passes:
            diversity = result.get('test_result', {}) or {}
            matrix = diversity.get('split_points_matrix', {}) or {}
            for entry in matrix.get('upstream', []):
                t = tuple(entry)
                if t in seen_up:
                    continue
                seen_up.add(t)
                merged_upstream.append(list(entry))
            for entry in matrix.get('downstream', []):
                t = tuple(entry)
                if t in seen_dn:
                    continue
                seen_dn.add(t)
                merged_downstream.append(list(entry))
            for pair in diversity.get('paired_split_matrix', []) or []:
                up = pair.get('upstream')
                dn = pair.get('downstream')
                fp = (tuple(up) if up else None, tuple(dn) if dn else None)
                if fp in seen_paired:
                    continue
                seen_paired.add(fp)
                merged_paired.append(pair)
            if result.get('rescue_evidence'):
                rescue_records.extend(result['rescue_evidence'])
            if result.get('support_max') is not None:
                support_max_values.append(int(result['support_max']))
            contributing_paths.extend(paths or [])
            all_events.extend(result.get('summary', []))

        synthetic_diversity = {
            'split_points_matrix': {
                'upstream': merged_upstream,
                'downstream': merged_downstream,
            },
            'paired_split_matrix': merged_paired,
        }

        ru_summary[block_id] = self._rebuild_block_path_object(
            ru_seq, contributing_paths, synthetic_diversity,
            strategy=promoted_strategy,
            extra={
                'rescue_evidence': rescue_records or None,
                'support_max': max(support_max_values) if support_max_values else None,
                'promoted_from_sublayer': [
                    ' -> '.join(k) for k, _, _ in layer_passes
                ],
                'layer_size': len(ru_seq),
            },
        )
        if merged_upstream:
            global_split_points_matrix['upstream'].extend(merged_upstream)
        if merged_downstream:
            global_split_points_matrix['downstream'].extend(merged_downstream)
        self._purge_absorbed_atomic_splits(ru_seq, ru_summary)

    def _recursive_block_analysis(
        self,
        ru_seq: tuple,
        block_paths: List[Dict],
        ru_to_atomic: Dict[str, List[Dict]],
        ru_summary: Dict,
        global_split_points_matrix: Dict,
        processed_rus: set,
        all_events: list,
        depth: int = 0,
        aux_groups: Optional[Dict[tuple, List[Dict]]] = None,
    ) -> Dict:
        """Sprint 38.3 Phase 8 layered block judgement (N-RU → 1-RU).

        Strict two-stage architecture:
        1. For a canonical block of N RUs, iterate layers from ``N`` down to
           ``1``. Each layer is evaluated independently (support first, BLAST
           rescue second) via ``_analyze_block_layer`` / atomic judge.
        2. **max_coverage promote**: if multiple sub-block candidates in the
           same layer PASS and the union of their RUs equals the parent's RU
           set, merge into a single parent-level split (one event, one record).
        3. **partial-cover descend**: otherwise, record each PASSing sub-block
           individually and continue descending with the remaining uncovered
           RUs to the next layer.
        4. All block-member RUs are absorbed (``processed_rus.add``) regardless
           of the per-layer outcome — block-associated RUs never fall through
           to the independent stage.
        """
        N = len(ru_seq)
        indent = "  " * depth
        block_id = ' -> '.join(ru_seq)
        aux_groups = aux_groups or {}

        if N == 0:
            return {'is_recombination': False, 'block_id': block_id}

        if N == 1:
            ru_id = ru_seq[0]
            if ru_id in processed_rus:
                return {
                    'is_recombination': ru_summary.get(ru_id, {}).get('is_recombination', False)
                }
            # Single-RU canonical "block": keep the log inside the Block tree
            # and pass the true block-member RU set for correct nesting checks.
            return self._analyze_single_atomic_ru(
                ru_id, ru_to_atomic, ru_summary,
                global_split_points_matrix, processed_rus, all_events,
                log_context=f"Block [{block_id}] | Single RU",
                block_rus=getattr(self, '_all_block_member_rus', set()),
            )

        _l4_info(f"{indent}─── Block [{block_id}] ───")
        _l4_info(
            f"{indent}  Parent size: {N}-RU, auxiliary sub-blocks: "
            f"{len(aux_groups)} group(s)"
        )

        remaining_rus: set = set(ru_seq)
        parent_promoted = False
        any_pass = False
        layer_outcomes: List[Dict] = []
        # Sprint 38.5 P-4: accumulate one row per candidate evaluated, emit a
        # single tabular summary at the end of the block analysis.
        summary_rows: List[Dict] = []
        # P-44-7: accumulate all passing layer results across iterations so we can
        # emit a Block-level recombination pairs summary after the Layered Judgment table.
        all_layer_passes: List[Tuple[tuple, Dict, List[Dict]]] = []
        support_counts_cache = self._load_phase6_support_counts()

        # Sprint 38.5 P-4: silence verbose intermediate logs (_classify_paths_generic,
        # _analyze_diversity_and_collapsing, per-layer strategy traces) during
        # layer evaluation. Outer banners and the final summary table remain
        # visible because we emit them outside this suppression window.
        import logging as _logging
        prev_disable_level = _logging.root.manager.disable
        _logging.disable(_logging.INFO)
        try:
            for layer_size in range(N, 0, -1):
                if parent_promoted or not remaining_rus:
                    break

                candidates = self._collect_layer_candidates(
                    layer_size, ru_seq, block_paths, aux_groups,
                    remaining_rus, ru_to_atomic,
                )

                if not candidates:
                    continue

                layer_passes: List[Tuple[tuple, Dict, List[Dict]]] = []

                for key, paths in candidates:
                    # ✨ Sprint 40 O-4: tag auxiliary sub-block layers so the
                    # Layered Judgment Summary makes the nesting visible
                    # (e.g. ``RU6 -> RU7 (aux)`` nested under parent
                    # ``RU5 -> RU6 -> RU7`` instead of flattened as an
                    # independent primary block).
                    if 2 <= layer_size < N and tuple(key) in aux_groups:
                        cand_label = f"{' -> '.join(key)} (aux)"
                    else:
                        cand_label = ' -> '.join(key)
                    if layer_size == 1:
                        ru_id = key[0]
                        if ru_id in processed_rus:
                            continue
                        atomic_result = self._analyze_single_atomic_ru(
                            ru_id, ru_to_atomic, ru_summary,
                            global_split_points_matrix, processed_rus, all_events,
                            log_context=f"Block [{block_id}] | Layer 1-RU",
                            block_rus=getattr(self, '_all_block_member_rus', set()),
                        )
                        # Build summary row for the 1-RU candidate. Support is
                        # inferred from Phase 7 TSV for the atomic bait(s).
                        atomic_paths = ru_to_atomic.get(ru_id, [])
                        support_val = 0
                        for p in atomic_paths:
                            c = support_counts_cache.get(p.get('path_id', ''), 0)
                            if c > support_val:
                                support_val = c
                        atomic_is_pass = bool(atomic_result.get('is_recombination'))
                        strat = atomic_result.get('evidence_strategy', 'support') if atomic_is_pass else 'support_failed'
                        rescue_str = '-'
                        if strat == 'blast_depth':
                            rescue_best = (0, 0)
                            for p in atomic_paths:
                                entry = self._get_rescue_depths(p.get('path_id', ''))
                                if entry and entry[0] >= rescue_best[0]:
                                    rescue_best = entry
                            rescue_str = f"{rescue_best[0]} / {rescue_best[1]}"
                        verdict = 'PASS' if atomic_is_pass else 'FAIL'
                        if atomic_is_pass and strat == 'blast_depth':
                            verdict = 'PASS (rescue)'
                        elif not atomic_is_pass and any(
                            self._get_rescue_depths(p.get('path_id', '')) for p in atomic_paths
                        ):
                            verdict = 'FAIL (rescue-)'
                        summary_rows.append({
                            'layer': f"{layer_size}-RU",
                            'candidate': cand_label,
                            'support': support_val,
                            'rescue': rescue_str,
                            'threshold': self.min_support,
                            'verdict': verdict,
                        })
                        if atomic_is_pass:
                            layer_passes.append((key, atomic_result, paths))
                            all_layer_passes.append((key, atomic_result, paths))  # P-44-7
                        remaining_rus.discard(ru_id)
                        continue

                    result = self._analyze_block_layer(
                        key, paths, indent=indent + "    "
                    )
                    support_val = int(result.get('support_max', 0))
                    is_pass = bool(result.get('path_supported'))
                    strat = result.get('evidence_strategy', 'support')
                    rescue_min_best = int(result.get('rescue_min_best', 0) or 0)
                    rescue_max_best = int(result.get('rescue_max_best', 0) or 0)
                    rescue_records = result.get('rescue_evidence') or []
                    if rescue_records or strat == 'blast_depth':
                        rescue_str = f"{rescue_min_best} / {rescue_max_best}"
                    else:
                        rescue_str = '-'
                    if is_pass and strat == 'blast_depth':
                        verdict = 'PASS (rescue)'
                    elif is_pass:
                        verdict = 'PASS'
                    elif rescue_records:
                        verdict = 'FAIL (rescue-)'
                    else:
                        verdict = 'FAIL'
                    summary_rows.append({
                        'layer': f"{layer_size}-RU",
                        'candidate': cand_label,
                        'support': support_val,
                        'rescue': rescue_str,
                        'threshold': self.min_support,
                        'verdict': verdict,
                    })
                    if is_pass:
                        layer_passes.append((key, result, paths))
                        all_layer_passes.append((key, result, paths))  # P-44-7

                if not layer_passes:
                    layer_outcomes.append({
                        'layer_size': layer_size, 'passes': 0,
                    })
                    continue

                any_pass = True
                union_ru = set().union(*(set(k) for k, _, _ in layer_passes))

                if layer_size < N and layer_size > 0 and union_ru == set(ru_seq):
                    self._inject_promoted_parent_split(
                        ru_seq, layer_passes,
                        ru_summary, global_split_points_matrix, all_events,
                    )
                    parent_promoted = True
                    remaining_rus.clear()
                    layer_outcomes.append({
                        'layer_size': layer_size,
                        'passes': len(layer_passes),
                        'promoted': True,
                    })
                    break

                # Partial cover (or same-level N-RU PASS): inject each separately.
                for key, result, paths in layer_passes:
                    if layer_size >= 2:
                        parent_tag = block_id if len(key) < N else None
                        self._inject_subblock_split(
                            key, result, paths,
                            ru_summary, global_split_points_matrix, all_events,
                            parent_tag,
                        )
                        covered = set(key)
                        for ru in covered:
                            remaining_rus.discard(ru)
                            processed_rus.add(ru)
                    else:
                        covered = set(key)
                        for ru in covered:
                            remaining_rus.discard(ru)

                layer_outcomes.append({
                    'layer_size': layer_size,
                    'passes': len(layer_passes),
                    'promoted': False,
                })
        finally:
            _logging.disable(prev_disable_level)

        # Sprint 38.5 P-4: render the tabular Layered Judgment Summary.
        if summary_rows:
            layer_w = max(len('Layer'), max(len(r['layer']) for r in summary_rows))
            cand_w = max(len('Candidate'),
                         max(len(r['candidate']) for r in summary_rows))
            sup_w = max(len('Support'),
                        max(len(str(r['support'])) for r in summary_rows))
            res_w = max(len('Rescue(min/max)'),
                        max(len(r['rescue']) for r in summary_rows))
            thr_w = max(len('Threshold'),
                        max(len(str(r['threshold'])) for r in summary_rows))
            ver_w = max(len('Verdict'),
                        max(len(r['verdict']) for r in summary_rows))
            _l4_info(f"{indent}  Layered Judgment Summary:")
            header = (
                f"{indent}    | {'Layer':<{layer_w}} | "
                f"{'Candidate':<{cand_w}} | "
                f"{'Support':>{sup_w}} | "
                f"{'Rescue(min/max)':>{res_w}} | "
                f"{'Threshold':>{thr_w}} | "
                f"{'Verdict':<{ver_w}} |"
            )
            sep = (
                f"{indent}    |"
                f"{'-' * (layer_w + 2)}|"
                f"{'-' * (cand_w + 2)}|"
                f"{'-' * (sup_w + 2)}|"
                f"{'-' * (res_w + 2)}|"
                f"{'-' * (thr_w + 2)}|"
                f"{'-' * (ver_w + 2)}|"
            )
            _l4_info(header)
            _l4_info(sep)
            for row in summary_rows:
                _l4_info(
                    f"{indent}    | {row['layer']:<{layer_w}} | "
                    f"{row['candidate']:<{cand_w}} | "
                    f"{str(row['support']):>{sup_w}} | "
                    f"{row['rescue']:>{res_w}} | "
                    f"{str(row['threshold']):>{thr_w}} | "
                    f"{row['verdict']:<{ver_w}} |"
                )
                _passed = str(row['verdict']).startswith('PASS')
                _l4_judgment(
                    'BLOCK', row['candidate'], row['candidate'],
                    row['threshold'],
                    'BLOCK_PATH_SUPPORTED' if _passed else 'BLOCK_PATH_UNSUPPORTED',
                    'BLOCK_PATH_SUPPORTED' if _passed else 'BLOCK_PATH_UNSUPPORTED',
                    self.summary_file or '',
                )

        # P-44-7: Emit Block-level Recombination Pairs detail after the Layered
        # Judgment Summary.  This mirrors the Atomic RU output from
        # _analyze_diversity_and_collapsing which is silenced inside the
        # logging.disable(INFO) window above.  Data is derived from the
        # test_result of each passing layer.
        if all_layer_passes:
            _l4_info(f"{indent}  Block Path Evidence (path_supported is not a recombination breakpoint):")
            has_any_evidence = False
            for pass_key, pass_result, _pass_paths in all_layer_passes:
                cand_id = ' -> '.join(pass_key)
                diversity = pass_result.get('test_result', {}) or {}
                recomb_ev = diversity.get('recombination_evidence', [])
                paired_mat = diversity.get('paired_split_matrix', [])
                if recomb_ev:
                    has_any_evidence = True
                    _l4_info(f"{indent}    [{cand_id}] Recombination Pairs Detected:")
                    for ev in recomb_ev:
                        u_p = ev.get('upstream_parent', '?')
                        d_p = ev.get('downstream_parent', '?')
                        u_c = ev.get('upstream_coord', '?')
                        d_c = ev.get('downstream_coord', '?')
                        sup = ev.get('support', 0)
                        pid = ev.get('path_id', '?')
                        _l4_info(
                            f"{indent}      • {u_p} (Upstream) @ N_IU[{u_c}bp] "
                            f"⇄ {d_p} (Downstream) @ N_ID[{d_c}bp]"
                        )
                        _l4_info(f"{indent}        Support: {sup} reads ({pid})")
                if paired_mat:
                    has_any_evidence = True
                    _l4_info(f"{indent}    [{cand_id}] Recombination Sites (Paired Coordinates):")
                    for idx, pair in enumerate(paired_mat, 1):
                        up = pair.get('upstream', [])
                        dn = pair.get('downstream', [])
                        u_node = up[0] if up else '?'
                        u_pos = up[1] if len(up) > 1 else '?'
                        d_node = dn[0] if dn else '?'
                        d_pos = dn[1] if len(dn) > 1 else '?'
                        _l4_info(f"{indent}      Pair {idx}:")
                        _l4_info(f"{indent}        • Upstream:   {u_node} @ position {u_pos}")
                        _l4_info(f"{indent}        • Downstream: {d_node} @ position {d_pos}")
            if not has_any_evidence:
                _l4_info(f"{indent}    (No recombination pair coordinates available for passing layers)")

        # Absorb every block-member RU regardless of outcome so the
        # independent stage never revisits them.
        for ru in ru_seq:
            if ru in processed_rus:
                continue
            existing = ru_summary.get(ru)
            if existing is None:
                ru_summary[ru] = {
                    'is_recombination': False,
                    'mode': 'None',
                    'level': 'block_atomic',
                    'paths': ru_to_atomic.get(ru, []),
                    'paired_split_matrix': [],
                    'absorbed_by_parent_block': block_id,
                }
            else:
                existing.setdefault('absorbed_by_parent_block', block_id)
            processed_rus.add(ru)

        if parent_promoted:
            outcome_line = f"PROMOTE → parent [{block_id}]"
        elif any_pass:
            outcome_line = f"BLOCK_PATH_SUPPORTED (block absorbed {N} RUs)"
        else:
            outcome_line = f"BLOCK_PATH_UNSUPPORTED (block absorbed {N} RUs)"
        _l4_info(f"{indent}  Outcome: {outcome_line}")
        _l4_info(f"{indent}  Absorbed RUs: {sorted(ru_seq)}")

        return {
            'is_recombination': any_pass,
            'block_id': block_id,
            'level': 'block' if parent_promoted else ('block_mixed' if any_pass else 'block_noop'),
            'layer_outcomes': layer_outcomes,
        }

    def _analyze_single_atomic_ru(self, ru_id: str, ru_to_atomic: Dict,
                                  ru_summary: Dict, global_split_points_matrix: Dict,
                                  processed_rus: set, all_events: list,
                                  log_context: Optional[str] = None,
                                  block_rus: Optional[Set[str]] = None) -> Dict:
        """Analyze a single Atomic RU (extracted from Level 2 loop for reuse in recursive degradation).

        ``log_context`` lets callers disambiguate the log origin. When invoked
        from the block-stage 1-RU layer the caller supplies e.g.
        ``"Block [RU5 -> RU6 -> RU7] | Layer 1-RU"`` which replaces the
        ``"Analyzing RU: ..."`` banner with a compact line so the block
        section keeps a single visual hierarchy.

        ``block_rus`` is the set of RUs that belong to any Syntenic Block
        (pre-computed once in ``run_two_level_analysis``). It is required by
        ``_filter_paths_by_nested_pairs`` to correctly decide which swapped
        paths are fully nested inside a block and therefore should be
        dropped. When ``None`` (e.g. direct unit tests) we fall back to the
        cached ``self._all_block_member_rus`` populated by the top-level
        orchestrator; if that is also absent we default to an empty set.
        """
        if ru_id in processed_rus:
            return {'is_recombination': ru_summary.get(ru_id, {}).get('is_recombination', False)}

        paths = ru_to_atomic.get(ru_id, [])
        if not paths:
            ru_summary[ru_id] = {
                'is_recombination': False,
                'mode': 'No_Paths',
                'level': 'atomic',
                'paths': [],
                'paired_split_matrix': []
            }
            processed_rus.add(ru_id)
            return {'is_recombination': False}

        if log_context:
            _l4_info(f"    • [{log_context} | {ru_id}] begin")
        else:
            _l4_info(f"{'='*70}")
            _l4_info(f"Analyzing RU: {ru_id}")
            _l4_info(f"{'='*70}")
            _l4_info("")

        # Sprint 38.3 cleanup: when running inside the Block stage (log_context
        # set), keep the atomic sub-logs indented under the block tree so the
        # hierarchy stays consistent.
        atomic_prefix = "      " if log_context else ""

        effective_block_rus = (
            block_rus
            if block_rus is not None
            else getattr(self, '_all_block_member_rus', set())
        )
        filtered_paths, filter_info = self._filter_paths_by_nested_pairs(
            ru_id, paths, effective_block_rus
        )

        if filter_info['nested_in_block'] or filter_info['independent_copies']:
            _l4_info(f"{atomic_prefix}[RU Copy Nesting Analysis]")
            total_copies = filter_info.get('physical_copies_count',
                                           len(filter_info['nested_in_block']) + len(filter_info['independent_copies']))
            _l4_info(f"{atomic_prefix}  Total copies: {total_copies}")
            if filter_info['nested_in_block']:
                _l4_info(f"{atomic_prefix}    Nested in Block RUs:")
                for copy in filter_info['nested_in_block']:
                    nesting_key = f"{ru_id}@{copy}"
                    if nesting_key in self.nesting_map:
                        nest_entries = self.nesting_map[nesting_key]
                        entries_list = nest_entries if isinstance(nest_entries, list) else [nest_entries]
                        for nesting_info in entries_list:
                            _l4_info(f"{atomic_prefix}      • {nesting_key} nested in {nesting_info['nested_in_ru']}@{nesting_info['nested_in_node']} {nesting_info['parent_range']}")
            if filter_info['independent_copies']:
                _l4_info(f"{atomic_prefix}    Independent copies:")
                for copy in filter_info['independent_copies']:
                    _l4_info(f"{atomic_prefix}      • {ru_id}@{copy} (independent)")
            if filter_info['fully_nested_pairs']:
                _l4_info(f"{atomic_prefix}  Fully nested pairs: {filter_info['fully_nested_pairs']}")
            _l4_info(f"{atomic_prefix}  Path filtering:")
            _l4_info(f"{atomic_prefix}    Total: {filter_info['total']} → Filtered: {filter_info['filtered']} → Kept: {filter_info['kept']}")
            if filter_info['filtered_details']:
                for detail in filter_info['filtered_details']:
                    _l4_info(f"{atomic_prefix}      ✗ {detail['path_id']}: pair {detail['pair']} both nested in Block")
            _l4_info("")

        if len(filtered_paths) >= 2:
            self.current_fully_nested_pairs = set(filter_info.get('fully_nested_pairs', []))
            classified = self._classify_paths_generic(filtered_paths, log_prefix=atomic_prefix)
            self._l4_unit = ru_id
            self._l4_kind = 'ATOMIC'
            test_result = self._analyze_diversity_and_collapsing(
                classified, min_support=self.min_support, log_prefix=atomic_prefix
            )

            if test_result.get('should_collapse', False):
                self._collapsible_rus_cache.add(ru_id)

            if 'split_points_matrix' in test_result:
                matrix = test_result['split_points_matrix']
                global_split_points_matrix['upstream'].extend(matrix.get('upstream', []))
                global_split_points_matrix['downstream'].extend(matrix.get('downstream', []))

            is_recomb_local = test_result.get('should_collapse', False)
            evidence_strategy = 'support' if is_recomb_local else 'support_failed'
            rescue_evidence_list: List[Dict] = []

            # Sprint 38.5 P-3 atomic rescue hook: consume Phase 7 rescue
            # columns. When the conventional diversity test fails, any atomic
            # path whose ``Support_Count=0`` but whose ``Rescue_Window_Min_Support``
            # reaches ``self.min_support`` promotes the RU to recombinant.
            if not is_recomb_local:
                support_counts = self._load_phase6_support_counts()
                log_prefix = "      " if log_context else "  "
                tag = (
                    f"[BlockAtomicRescue | {log_context}]"
                    if log_context
                    else "[AtomicWindowRescue]"
                )
                for p in filtered_paths:
                    pid = p.get('path_id', '')
                    if support_counts.get(pid, 0) > 0:
                        continue
                    rescue_entry = self._get_rescue_depths(pid)
                    if rescue_entry is None:
                        continue
                    r_min, r_max = rescue_entry
                    verdict = 'PASS' if r_min >= self.min_support else 'FAIL'
                    evidence = {
                        'path_id': pid,
                        'strategy': 'window_rescue',
                        'rescue_min': r_min,
                        'rescue_max': r_max,
                        'min_support': self.min_support,
                        'verdict': verdict,
                    }
                    rescue_evidence_list.append(evidence)
                    logging.debug(
                        f"{log_prefix}{tag} {ru_id}/{pid} rescue_min={r_min} "
                        f"rescue_max={r_max} threshold={self.min_support} → {verdict}"
                    )
                    if verdict == 'PASS':
                        is_recomb_local = True
                        evidence_strategy = 'blast_depth'
                        self._collapsible_rus_cache.add(ru_id)
                        break

            mode = 'Diversity' if is_recomb_local else 'None'
            if evidence_strategy == 'blast_depth':
                mode = 'BlastDepth'

            ru_summary[ru_id] = {
                'is_recombination': is_recomb_local,
                'mode': mode,
                'level': 'atomic',
                'paths': filtered_paths,
                'paired_split_matrix': test_result.get('paired_split_matrix', []),
                'evidence_strategy': evidence_strategy,
            }
            if rescue_evidence_list:
                ru_summary[ru_id]['rescue_evidence'] = rescue_evidence_list
            result = {
                'is_recombination': is_recomb_local,
                'test_result': test_result,
                'paths': filtered_paths,
                'evidence_strategy': evidence_strategy,
            }
        else:
            if log_context:
                _l4_info(
                    f"      • [{log_context} | {ru_id}] insufficient paths "
                    f"({len(filtered_paths)} < 2); skipping"
                )
            else:
                _l4_info(f"  ⚠ Insufficient paths after filtering ({len(filtered_paths)} < 2). Skipping analysis.")
                _l4_info("")
            ru_summary[ru_id] = {
                'is_recombination': False,
                'mode': 'Insufficient_Data',
                'level': 'atomic',
                'paths': filtered_paths,
                'paired_split_matrix': []
            }
            result = {'is_recombination': False}

        processed_rus.add(ru_id)
        return result

    # ✨ FIX v7.0: New Block Group aggregation analysis function
    def _analyze_block_group(
        self,
        ru_sequence_tuple: tuple,
        block_paths: List[Dict],
        log_prefix: str = "",
    ) -> Dict:
        """
        Level 1: Syntenic Block Group overall analysis
        
        Treat all paths of the same Block (same RU sequence) as a whole for Tri-part Validation
        
        ``log_prefix`` controls the indentation of internal log sections so the
        output stays inside the block-stage tree instead of emitting a
        standalone ``=====70`` banner (Sprint 38.3 cleanup).
        
        Args:
            ru_sequence_tuple: RU sequence tuple, e.g., ('RU2', 'RU0', 'RU1')
            block_paths: All paths belonging to this Block
            log_prefix: indentation string propagated from the caller
        
        Returns:
            Analysis result dictionary
        """
        block_id = ' -> '.join(ru_sequence_tuple)

        _l4_info(f"{log_prefix}[Analyze {block_id}] classify + diversity")

        # Step 1: Classify (divide Block Paths into Original/Swapped by U/D connection)
        # ✨ Fix v7.3: Detailed path information is now displayed in _classify_paths_generic
        classified = self._classify_paths_generic(block_paths, log_prefix=log_prefix)
        self._l4_unit = block_id
        self._l4_kind = 'BLOCK'
        
        # Step 2: Diversity analysis and collapsing determination (Fix v8.13)
        # ✨ Sprint 10 Fix: Use self.min_support (passed from CLI) instead of hardcoded 0
        diversity_result = self._analyze_diversity_and_collapsing(
            classified, min_support=self.min_support, log_prefix=log_prefix
        )
        
        # ✨ Fix v8.4: If this Block needs to collapse, add all RUs in it to cache
        if diversity_result['should_collapse']:
            for ru in ru_sequence_tuple:
                self._collapsible_rus_cache.add(ru)
        
        is_recomb = diversity_result['should_collapse']
        status = 'recombination' if is_recomb else 'no_diversity'

        return {
            'block_id': block_id,
            'is_recombination': is_recomb,
            'mode': 'Diversity' if is_recomb else 'None',
            'status': status,
            'paths': block_paths,
            'test_result': diversity_result,
            'summary': []
        }

    @staticmethod
    def _split_original_swapped(paths: List[Dict]) -> Tuple[List[Dict], List[Dict]]:
        """Classify paths into Original and Swapped lists based on metadata/ID prefix."""
        original, swapped = [], []
        for p in paths:
            ptype = p.get('config_type') or p.get('type', '')
            path_id = p.get('path_id', '')
            if 'original' in ptype:
                original.append(p)
            elif 'swapped' in ptype:
                swapped.append(p)
            elif 'orig_' in path_id or 'original_' in path_id:
                original.append(p)
                logging.debug(f"    Path {path_id} classified as Original (by ID prefix)")
            elif 'swap_' in path_id or 'swapped_' in path_id:
                swapped.append(p)
                logging.debug(f"    Path {path_id} classified as Swapped (by ID prefix)")
            else:
                logging.warning(f"    Path {path_id} has unrecognized type '{ptype}', defaulting to 'original'")
                original.append(p)
        return original, swapped

    def _classify_paths_generic(self, paths: List[Dict], log_prefix: str = "") -> Dict:
        """
        Generic path classifier (applicable to Atomic and Block Paths)
        
        ✨ Fix v7.3: Remove deduplication, trust Phase 7
        ✨ Fix v8.4: Add detailed logs for Block Paths
        Sprint 38.3 cleanup: accept ``log_prefix`` so the ``[1. Classification]``
        section can be nested under the block-stage tree.
        """
        _l4_info(f"{log_prefix}[1. Classification]")
        
        original_paths, swapped_paths = self._split_original_swapped(paths)
        
        _l4_info(f"  Total paths in this group: {len(paths)}")
        
        is_block = any(
            p.get('unit_sequence') and len(p.get('unit_sequence')) > 1 
            for p in paths
        )
        
        if is_block:
            _l4_info(f"  Block Paths Details:")
            _l4_info("")
            _l4_info(f"    Original Paths ({len(original_paths)}):")
            for p in original_paths:
                unit_seq = p.get('unit_sequence', [])
                display_ru = f"[{' -> '.join(unit_seq)}]" if unit_seq else 'Unknown'
                self._log_path_details(p, display_ru, "Original")
            
            if swapped_paths:
                _l4_info(f"    Swapped Paths ({len(swapped_paths)}):")
                for p in swapped_paths:
                    unit_seq = p.get('unit_sequence', [])
                    display_ru = f"[{' -> '.join(unit_seq)}]" if unit_seq else 'Unknown'
                    self._log_path_details(p, display_ru, "Swapped")
        else:
            for p in paths:
                ptype_field = p.get('config_type') or p.get('type', '')
                pid = p.get('path_id', '')
                
                if 'original' in ptype_field:
                    ptype = "Original"
                elif 'swapped' in ptype_field:
                    ptype = "Swapped"
                elif 'orig_' in pid or 'original_' in pid:
                    ptype = "Original"
                elif 'swap_' in pid or 'swapped_' in pid:
                    ptype = "Swapped"
                else:
                    ptype = "Unknown"
                
                _l4_info(f"    - {p['path_id']} [{ptype}]: U({p['upstream_node']}{p['upstream_orient']}) -> D({p['downstream_node']}{p['downstream_orient']}), Support={p['support_count']}")
        
        _l4_info("")
        
        return {
            'original_paths': original_paths,
            'swapped_paths': swapped_paths,
            'all_paths': paths
        }

    def _convert_to_absolute_coord(
        self, 
        node_with_orient: str, 
        coord_value: int, 
        coord_type: str
    ) -> int:
        """
        Convert N_IU/N_ID relative coordinates to absolute coordinates required for GFA splitting.
        
        ✨ Fix v8.11: New coordinate conversion method, supports standardized coordinate format
        
        Conversion rules:
        - N_IU[209bp]: Represents 209bp segment before node → absolute coordinate = 210 (split before 210th base)
        - N_ID[2bp]: Represents 2bp segment after node → absolute coordinate = length - 2 (split at 3rd base from end)
        
        Args:
            node_with_orient: Node name (with orientation), e.g., 'edge_1+'
            coord_value: Original value of N_IU/N_ID
            coord_type: 'N_IU' or 'N_ID'
        
        Returns:
            Absolute coordinate (0-based, for GFA sequence splitting)
        """
        # Extract node name (remove orientation)
        node_id = node_with_orient.rstrip('+-')
        
        # Get node length from unified_state
        if not self.unified_state:
            logging.warning(f"  ⚠ Cannot convert coordinate: unified_state not available")
            return coord_value
        
        node_info = self.unified_state.nodes.get(node_id)
        if not node_info:
            logging.warning(f"  ⚠ Node {node_id} not found in unified_state")
            return coord_value
        
        node_length = node_info.get('length', 0)
        
        if coord_type == 'N_IU':
            # ✨ v9.20: N_IU[645bp] = RU前有645bp → split at position 645 (0-based)
            # 不需要 +1，因为 645 就是切分位置 (0-based half-open interval)
            return coord_value
        elif coord_type == 'N_ID':
            # N_ID[3247bp] = RU后有3247bp → split at position (length - N_ID)
            # 这是 RU 最后一个碱基的下一个位置 (0-based half-open interval)
            return node_length - coord_value
        else:
            logging.warning(f"  ⚠ Unknown coord_type: {coord_type}")
            return coord_value

    def _is_known_recombination_pair(self, ru_id: str) -> Optional[Dict]:
        """
        Sprint 32 Fix 3: Detect if an RU is a Known Recombination Pair from linearize doubling.
        
        Conditions (all must be met):
            1. RU has exactly 2 copies on nodes X and X_copy (name pattern match)
            2. RU covers the entire segment (start=0, end=segment_length)
            3. BLAST identity = 100% (guaranteed by Phase 2 for identical sequences)
        
        Returns:
            dict with 'rep_node', 'red_node', 'segment_length' if matched, else None
        """
        if not hasattr(self, 'unified_state') or not self.unified_state:
            return None
        
        repeats = getattr(self.unified_state, 'repeats', {})
        atomic_units = repeats.get('atomic_units', {})
        ru_data = atomic_units.get(ru_id)
        if not ru_data:
            return None
        
        copies = ru_data.get('copies', [])
        if len(copies) != 2:
            return None
        
        raw_a = copies[0].get('node', copies[0].get('node_id', ''))
        raw_b = copies[1].get('node', copies[1].get('node_id', ''))
        node_a = raw_a.rstrip('+-')
        node_b = raw_b.rstrip('+-')
        
        # Check X / X_copy naming pattern
        if node_b == f"{node_a}_copy":
            orig_node, copy_node = node_a, node_b
        elif node_a == f"{node_b}_copy":
            orig_node, copy_node = node_b, node_a
        else:
            return None
        
        # Check full-segment coverage (start=0, end=segment_length)
        nodes_info = getattr(self.unified_state, 'nodes', {})
        for copy in copies:
            raw_node = copy.get('node', copy.get('node_id', ''))
            node_id = raw_node.rstrip('+-')
            start = copy.get('start', -1)
            end = copy.get('end', -1)
            node_length = nodes_info.get(node_id, {}).get('length', 0)
            
            strand_start = copy.get('strand_start', start)
            strand_end = copy.get('strand_end', end)
            actual_start = min(start, strand_start) if strand_start >= 0 else start
            actual_end = max(end, strand_end) if strand_end >= 0 else end
            
            if actual_start != 0 or actual_end != node_length:
                return None
        
        seg_length = nodes_info.get(orig_node, {}).get('length', 0)
        if seg_length == 0:
            return None
        
        return {
            'rep_node': orig_node,
            'red_node': copy_node,
            'segment_length': seg_length,
            'ru_id': ru_id
        }
    
    @staticmethod
    def _build_known_pair_result(known_recomb_info: Dict, paths: List[Dict] = None) -> Dict:
        """Build analysis result for a Known Recombination Pair (bypass diversity check)."""
        rep_node = known_recomb_info['rep_node']
        red_node = known_recomb_info['red_node']
        seg_len = known_recomb_info['segment_length']

        _l4_info(f"  Known Recombination Pair detected (linearize doubling product):")
        _l4_info(f"    Rep: {rep_node}, Red: {red_node} (full-length {seg_len}bp, 100% identity)")
        _l4_info(f"    Bypassing reads-based Diversity Check — graph topology is sufficient evidence")
        _l4_info(f"  Result: ✓ Known Recombination Pair → Mark for Collapsing")
        _l4_info(f"    Split points: [{rep_node}+: 0, {seg_len}] [{red_node}+: 0, {seg_len}]")
        _l4_info("")

        upstream_split_matrix = [[f"{rep_node}+", 0], [f"{red_node}+", 0]]
        downstream_split_matrix = [[f"{rep_node}+", seg_len], [f"{red_node}+", seg_len]]
        # Topology-only. support is omitted (not 0) so it cannot be read as
        # spanning reads >= T. If this RU is later classified into Assess |S|,
        # the capture audit stays INCOMPLETE until real read support exists.
        paired_split_matrix = [{
            'upstream': [f"{rep_node}+", 0, 0],
            'downstream': [f"{red_node}+", seg_len, 0],
            'support': None,
            'evidence_type': 'topology_only',
            'evidence_reason': 'TOPOLOGY_ONLY_NOT_READ_SUPPORT',
            'source_event_ids': ['known_recomb_pair'],
        }]

        all_paths = paths or []
        return {
            'should_collapse': True,
            'split_points_matrix': {
                'upstream': upstream_split_matrix,
                'downstream': downstream_split_matrix
            },
            'recombination_evidence': [{
                'path_id': 'known_recomb_pair',
                'upstream_parent': f"{rep_node}+",
                'downstream_parent': f"{red_node}+",
                'upstream_coord': 0,
                'downstream_coord': 0,
                'support': None,
                'evidence_type': 'topology_only',
            }],
            'split_point_pairs': [],
            'paired_split_matrix': paired_split_matrix,
            'total_paths': len(all_paths),
            'valid_original': [],
            'valid_swapped': [],
            'is_known_recomb_pair': True
        }

    def _analyze_diversity_and_collapsing(
        self,
        classified: Dict,
        min_support: int = 0,
        log_prefix: str = "",
    ) -> Dict:
        """
        Diversity analysis, recombination determination and split point extraction.
        
        Args:
            classified: Classified path dictionary with 'original_paths' and 'swapped_paths'
            min_support: Minimum support threshold (default 0, keep all paths)
            log_prefix: indentation string for the ``[2. Diversity Check]``
                section header (Sprint 38.3 cleanup).
        
        Returns:
            {
                'should_collapse': bool,
                'split_points': Dict[str, Set[int]],
                'recombination_evidence': List[Dict],
                'original_support': int,
                'swapped_support': int,
                'valid_original': List[Dict],
                'valid_swapped': List[Dict]
            }
        """
        from collections import defaultdict
        import re
        
        _l4_info(f"{log_prefix}[2. Diversity Check]")
        
        original_paths = classified.get('original_paths', [])
        swapped_paths = classified.get('swapped_paths', [])
        
        # Filter valid paths (support >= min_support)
        valid_original = [p for p in original_paths if p.get('support_count', 0) >= min_support]
        valid_swapped = [p for p in swapped_paths if p.get('support_count', 0) >= min_support]
        
        # ===== New: Recombination determination and split point extraction =====
        # ✨ Fix v8.13: Extract paired recombination evidence and split points from parental_pair
        upstream_split_matrix = []   # [[node, absolute_coord], ...]
        downstream_split_matrix = [] # [[node, absolute_coord], ...]
        
        recombination_evidence = []  # Store recombination information for each swapped path
        split_point_pairs = []  # Store paired split point coordinates
        
        niu_pattern = r'(\w+[+-])\.N_IU\[(\d+)bp\]'
        nid_pattern = r'(\w+[+-])\.N_ID\[(\d+)bp\]'
        
        # ✨ Fix v8.13: Extract recombination evidence and paired coordinates from each swapped path parental_pair
        for path in valid_swapped:
            support = path.get('support_count', 0)
            path_id = path.get('path_id', 'unknown')
            
            # ✨ v9.8 Fix: full_path may be a dict (v9.x) or string (legacy)
            full_path_raw = path.get('full_path', '')
            if isinstance(full_path_raw, dict):
                full_path = full_path_raw.get('string', '')
            else:
                full_path = full_path_raw
            
            # ✨ Fix v8.15: Filter paths with support <= 0 in advance (before extracting coordinates)
            if support <= 0:
                continue
            
            # Get parental_pair from ru_copy_info
            ru_copy_info = path.get('ru_copy_info', {})
            parental_pair = ru_copy_info.get('parental_pair')
            
            # ✨ Fix v8.14: Compatible with Block Path, if parental_pair does not exist, try to build from copy_used_for_*
            if not parental_pair:
                copy_u = ru_copy_info.get('copy_used_for_upstream')
                copy_d = ru_copy_info.get('copy_used_for_downstream')
                if copy_u and copy_d:
                    parental_pair = (copy_u, copy_d)
            
            if not parental_pair or len(parental_pair) != 2:
                continue
            
            # ✨ Fix v8.17: Extract parental nodes (preserve orientation information)
            parent_node_1 = parental_pair[0] if isinstance(parental_pair[0], str) else str(parental_pair[0])
            parent_node_2 = parental_pair[1] if isinstance(parental_pair[1], str) else str(parental_pair[1])
            
            # Node name after removing orientation
            parent_base_1 = parent_node_1.rstrip('+-')
            parent_base_2 = parent_node_2.rstrip('+-')
            
            # Try two permutations (because parental_pair may be alphabetically sorted)
            upstream_coord = None
            downstream_coord = None
            upstream_node_with_orient = ''
            downstream_node_with_orient = ''
            upstream_parent = ''
            downstream_parent = ''
            
            if full_path:
                # Case A: parent_1 is Upstream, parent_2 is Downstream
                u_coord_a, u_node_a = self._extract_niu_coord(full_path, parent_base_1)
                d_coord_a, d_node_a = self._extract_nid_coord(full_path, parent_base_2)
                
                # Case B: parent_2 is Upstream, parent_1 is Downstream
                u_coord_b, u_node_b = self._extract_niu_coord(full_path, parent_base_2)
                d_coord_b, d_node_b = self._extract_nid_coord(full_path, parent_base_1)
                
                # Choose successful combination
                if u_coord_a is not None and d_coord_a is not None:
                    # Case A successful
                    upstream_coord, upstream_node_with_orient = u_coord_a, u_node_a
                    downstream_coord, downstream_node_with_orient = d_coord_a, d_node_a
                    upstream_parent = upstream_node_with_orient
                    downstream_parent = downstream_node_with_orient
                elif u_coord_b is not None and d_coord_b is not None:
                    # Case B successful
                    upstream_coord, upstream_node_with_orient = u_coord_b, u_node_b
                    downstream_coord, downstream_node_with_orient = d_coord_b, d_node_b
                    upstream_parent = upstream_node_with_orient
                    downstream_parent = downstream_node_with_orient
            
            # Only record when paired coordinates are successfully extracted
            if upstream_coord is not None and downstream_coord is not None:
                # Record recombination evidence (no summation, preserve independent information for each path)
                recombination_evidence.append({
                    'path_id': path_id,
                    'upstream_parent': upstream_parent,
                    'downstream_parent': downstream_parent,
                    'upstream_coord': upstream_coord,
                    'downstream_coord': downstream_coord,
                    'upstream_node_with_orient': upstream_node_with_orient,
                    'downstream_node_with_orient': downstream_node_with_orient,
                    'support': support
                })
                
                # Convert to absolute coordinates and record paired split points
                upstream_abs_coord = self._convert_to_absolute_coord(upstream_node_with_orient, upstream_coord, 'N_IU')
                downstream_abs_coord = self._convert_to_absolute_coord(downstream_node_with_orient, downstream_coord, 'N_ID')
                
                split_point_pairs.append({
                    'upstream': [upstream_node_with_orient, upstream_abs_coord, upstream_coord],  # [node, abs_coord, raw_coord]
                    'downstream': [downstream_node_with_orient, downstream_abs_coord, downstream_coord],
                    # P2 L-A8c: audit fields. |S| still keys only node+absolute pos.
                    'support': support,
                    'source_event_id': path_id,
                })
            else:
                # ✨ Fix v8.17: Add diagnostic log, record paths with failed coordinate extraction
                logging.debug(f"    [DEBUG] Failed to extract coords for {path_id} (support={support}): "
                              f"parental_pair={parental_pair}, full_path={full_path[:100] if full_path else 'N/A'}...")
        
        # ✨ Fix v8.17: Deduplicate and build final split_points_matrix (preserve pairing relationship)
        # Deduplicate based on complete pairing relationship
        unique_pairs = []
        seen_pairs = {}
        
        for pair in split_point_pairs:
            u_node, u_abs, u_raw = pair['upstream']
            d_node, d_abs, d_raw = pair['downstream']
            
            # Use quadruple as unique identifier
            pair_key = (u_node, u_abs, d_node, d_abs)
            _sup = pair.get('support')
            _ev = pair.get('source_event_id')
            
            if pair_key not in seen_pairs:
                _rec = {
                    'upstream': [u_node, u_abs],
                    'downstream': [d_node, d_abs],
                    'support': _sup,
                    'source_event_ids': [_ev] if _ev else [],
                }
                seen_pairs[pair_key] = _rec
                unique_pairs.append(_rec)
            else:
                _rec = seen_pairs[pair_key]
                if _sup is not None and (
                        _rec.get('support') is None or _sup > _rec['support']):
                    _rec['support'] = _sup
                if _ev and _ev not in _rec['source_event_ids']:
                    _rec['source_event_ids'].append(_ev)
        
        # Also build flattened list (for quick lookup of all nodes that need splitting)
        upstream_unique = set()
        downstream_unique = set()
        
        for pair in unique_pairs:
            upstream_unique.add(tuple(pair['upstream']))
            downstream_unique.add(tuple(pair['downstream']))
        
        # Build returned matrix (includes both paired and flattened formats)
        upstream_split_matrix = sorted([list(x) for x in upstream_unique])
        downstream_split_matrix = sorted([list(x) for x in downstream_unique])
        
        # ✨ New: Matrix preserving pairing relationship
        paired_split_matrix = sorted(unique_pairs, key=lambda x: (x['upstream'][0], x['upstream'][1]))
        
        # Determine if collapsing is needed
        has_original = len(valid_original) > 0
        has_swapped = len(valid_swapped) > 0
        should_collapse = has_original and has_swapped
        
        # ===== Log output =====
        # ✨ Fix v8.13: Completely new log output format
        _l4_info(f"  Recombination Evidence:")
        n_classified_swapped = len(swapped_paths)
        n_valid_swapped = len(valid_swapped)
        n_subthreshold = len([
            p for p in swapped_paths
            if 0 < int(p.get('support_count', 0) or 0) < min_support
        ])
        _l4_info(
            "    swapped path counts: classified=%s valid(>=%s)=%s "
            "subthreshold=%s",
            n_classified_swapped, min_support, n_valid_swapped, n_subthreshold,
        )
        if recombination_evidence:
            _l4_info(f"    Recombination Pairs Detected:")
            
            # Display grouped by parental_pair (no summation)
            for ev in recombination_evidence:
                upstream_p = ev['upstream_parent']
                downstream_p = ev['downstream_parent']
                upstream_c = ev['upstream_coord']
                downstream_c = ev['downstream_coord']
                support = ev['support']
                path_id = ev['path_id']
                
                _l4_info(f"      • {upstream_p} (Upstream) @ N_IU[{upstream_c}bp] ⇄ {downstream_p} (Downstream) @ N_ID[{downstream_c}bp]")
                _l4_info(f"        Support: {support} reads ({path_id})")
        else:
            n_classified_swapped = len(swapped_paths)
            n_subthreshold = len([
                p for p in swapped_paths
                if 0 < int(p.get('support_count', 0) or 0) < min_support
            ])
            if n_classified_swapped == 0:
                _l4_info("    No swapped paths detected")
            else:
                sub_supports = [
                    int(p.get('support_count', 0) or 0)
                    for p in swapped_paths
                    if 0 < int(p.get('support_count', 0) or 0) < min_support
                ]
                _l4_info(
                    "    Swapped paths present but below min_support=%s "
                    "(classified=%s, valid=%s, subthreshold=%s, supports=%s)",
                    min_support, n_classified_swapped, len(valid_swapped),
                    n_subthreshold, sub_supports,
                )
        
        _l4_info(f"")
        
        # Output paired split points (✨ Fix v8.13: Paired display)
        if split_point_pairs:
            _l4_info(f"  Recombination Sites Identified (Paired Coordinates):")
            
            for idx, pair in enumerate(split_point_pairs, 1):
                upstream_node, upstream_abs, upstream_raw = pair['upstream']
                downstream_node, downstream_abs, downstream_raw = pair['downstream']
                
                _l4_info(f"    Pair {idx}:")
                _l4_info(f"      • Upstream: {upstream_node} @ position {upstream_abs} (N_IU[{upstream_raw}bp] → split after base {upstream_abs})")
                _l4_info(f"      • Downstream: {downstream_node} @ position {downstream_abs} (N_ID[{downstream_raw}bp] → split at base {downstream_abs})")
        else:
            _l4_info(
                "  No split points identified (no valid swapped paths with "
                "support >= %s)", min_support
            )
        
        _l4_info(f"")
        
        # ✨ Fix v8.13: Simplify Result output, no summation
        # ✨ Fix v8.19: Fix Result log output, ensure "Diversity Detected" only shown when valid recombination evidence exists
        has_valid_swapped = len(recombination_evidence) > 0  # Based on actual recombination evidence
        
        reason, status = _diversity_reason(
            swapped_paths, valid_original, recombination_evidence,
            min_support, should_collapse and has_valid_swapped,
        )
        unit = getattr(self, '_l4_unit', '-')
        kind = getattr(self, '_l4_kind', 'ATOMIC')
        evidence = self.summary_file or ''
        path_ids = ','.join(
            str(item.get('path_id') or '')
            for item in (recombination_evidence or swapped_paths or [])[:3]
        )
        if should_collapse and has_valid_swapped:
            _l4_info("  Result: %s reason=%s", status, reason)
            valid_original_count = len([p for p in valid_original if p.get('support_count', 0) > 0])
            valid_swapped_count = len(recombination_evidence)
            _l4_info(f"    Paths detected: {valid_original_count} original, {valid_swapped_count} swapped")
            if split_point_pairs:
                _l4_info(f"    Split points: {len(upstream_split_matrix)} upstream sites, {len(downstream_split_matrix)} downstream sites")
            _l4_judgment(
                kind, unit, path_ids, min_support, 'ATOMIC_PAIR_INCLUDED',
                'ATOMIC_PAIR_INCLUDED', evidence)
        else:
            _l4_info("  Result: NO_CONFIRMED_DIVERSITY reason=%s", reason)
            _l4_judgment(kind, unit, path_ids, min_support, status, reason, evidence)
        
        _l4_info("")
        
        return {
            'should_collapse': should_collapse,
            # ✨ Fix v8.13: Return standardized matrix format
            'split_points_matrix': {
                'upstream': upstream_split_matrix,   # [[node, abs_coord], ...]
                'downstream': downstream_split_matrix
            },
            'recombination_evidence': recombination_evidence,
            'split_point_pairs': split_point_pairs,  # Original paired split point information (includes raw_coord)
            'paired_split_matrix': paired_split_matrix,  # ✨ Fix v8.17: Deduplicated pairing matrix
            'total_paths': len(original_paths) + len(swapped_paths),
            'valid_original': valid_original,
            'valid_swapped': valid_swapped,
            'diversity_status': status,
            'diversity_reason': reason,
        }

    # ✨ Fix v8.6: Delete _generate_statistical_summary_generic method
    # All statistics will be in Step 3: Diversity Analysis
    
    def run_two_level_analysis(self) -> Tuple[List[Dict], Dict[str, Dict], Dict[str, list]]:
        """
        Two-level analysis flow: prioritize Block Paths (aggregation analysis), then process Atomic Paths.
        
        ✨ Fix v7.0: Level 1 changed to Block Group aggregation analysis
        ✨ Fix v8.4: Initialize _collapsible_rus_cache, record RUs that need collapsing
        ✨ Fix v8.6: New split_points return value, for Step 2 use
        ✨ Fix v8.11: Update to standardized matrix format
        
        Returns:
            Tuple[List[Dict], Dict[str, Dict], Dict[str, list]]:
                - List of all recombination events
                - RU-level summary information
                - Global split points summary (standardized matrix format)
        """
        from collections import defaultdict
        
        # ✨ Fix v8.4: Initialize collapsing RU cache
        self._collapsible_rus_cache = set()
        
        # ✨ Fix v8.11: Initialize standardized global split points summary
        global_split_points_matrix = {
            'upstream': [],    # [[node, abs_coord], ...]
            'downstream': []
        }
        
        all_events = []
        ru_summary = {}  # {ru_id: {'is_recombination': bool, 'mode': str, 'level': 'block'/'atomic'}}
        processed_rus = set()  # Record RUs already processed by Block
        
        # ====== Unified Block Analysis with Recursive Degradation (Sprint 38.2 Fix L) ======
        # Group Atomic Paths by RU first (needed for recursive degradation fallback)
        ru_to_atomic = self._group_atomic_by_ru()
        
        if self.block_paths:
            _l4_info("")
            _l4_info(f"{'='*70}")
            _l4_info("REPEAT BLOCK PATH ANALYSIS (Sprint 38.5: Layered N-RU→1-RU, rescue from Phase 7 TSV)")
            _l4_info(f"{'='*70}")
            _l4_info(
                f"  Parameters: min_support={self.min_support}, "
                f"rescue_source=Phase7.path_validation_summary.tsv"
            )
            _l4_info("")

            # Separate primary (maximal) paths from auxiliary sub-block paths.
            primary_groups: Dict[tuple, List[Dict]] = {}
            aux_paths: List[Dict] = []
            for path in self.block_paths:
                ru_seq = tuple(path.get('unit_sequence', []))
                canon_key = self._canonical_block_key(ru_seq)
                if path.get('path_subtype') == 'subblock_candidate':
                    aux_paths.append(path)
                    continue
                primary_groups.setdefault(canon_key, []).append(path)

            # Build {parent_canon: {aux_canon: [paths...]}} for quick lookup.
            aux_map: Dict[tuple, Dict[tuple, List[Dict]]] = {}
            aux_orphan_count = 0
            aux_missing_parent_count = 0
            for path in aux_paths:
                parent_sig = path.get('parent_signature')
                if not parent_sig:
                    aux_missing_parent_count += 1
                    continue
                parent_canon = self._canonical_block_key(tuple(parent_sig))
                if parent_canon not in primary_groups:
                    aux_orphan_count += 1
                    continue
                aux_canon = self._canonical_block_key(tuple(path.get('unit_sequence', [])))
                aux_map.setdefault(parent_canon, {}).setdefault(aux_canon, []).append(path)

            # ✨ Sprint 39 R-2: aux→parent diagnostic row. If HP436's v9 JSON
            # loses path_subtype/parent_signature (schema ≤ v9.3), every aux
            # path will show up as "missing parent_signature", causing Phase
            # 8 to fall back to single-level primary-only analysis. Keeping
            # this line in the log makes that regression immediately
            # visible.
            _l4_info(
                f"  Aux→Parent mapping: {len(aux_paths)} aux path(s), "
                f"missing parent_signature={aux_missing_parent_count}, "
                f"orphan (parent not in primary_groups)={aux_orphan_count}, "
                f"attached={len(aux_paths) - aux_missing_parent_count - aux_orphan_count}"
            )

            # ✨ Sprint 40 O-2 sanity-check: If we have NO aux paths at all
            # yet the primary_groups topologically contain a parent/subset
            # relation (e.g. HP436's RU5→RU6→RU7 fully covers RU6→RU7 and
            # RU5→RU6 sub-windows), the aux metadata chain has almost
            # certainly been truncated between Phase 6 emission and Phase 8
            # consumption. Log a loud WARNING so a future regression
            # doesn't silently flatten sub-blocks into top-level primaries.
            if not aux_paths and len(primary_groups) >= 2:
                primary_canons = list(primary_groups.keys())
                suspicious_pairs = []
                for parent_canon in primary_canons:
                    parent_set = set(parent_canon)
                    if len(parent_canon) < 3:
                        continue
                    for child_canon in primary_canons:
                        if child_canon == parent_canon:
                            continue
                        if 2 <= len(child_canon) < len(parent_canon) and set(child_canon).issubset(parent_set):
                            suspicious_pairs.append((parent_canon, child_canon))
                if suspicious_pairs:
                    logging.warning(
                        "  ⚠️  Sprint 40 O-2 sanity-check: aux_paths=0 but "
                        f"{len(suspicious_pairs)} parent/subset primary pair(s) detected "
                        "- aux metadata (path_subtype / parent_signature) likely "
                        "lost between Phase 6 and Phase 8. Expected aux "
                        "pass-through via path_validation_details.json + "
                        "data_manager._load_path_validation."
                    )
                    for pc, cc in suspicious_pairs[:4]:
                        logging.warning(
                            f"      parent=[{' -> '.join(pc)}] contains "
                            f"child=[{' -> '.join(cc)}]"
                        )
            _l4_info(
                f"  Detected {len(primary_groups)} primary Canonical Block Group(s) "
                f"and {len(aux_paths)} auxiliary sub-block path(s):"
            )
            for canon_key, paths in primary_groups.items():
                block_id = ' -> '.join(canon_key)
                fwd_count = sum(
                    1 for p in paths if tuple(p.get('unit_sequence', [])) == canon_key
                )
                rev_count = len(paths) - fwd_count
                aux_count = sum(
                    len(v) for v in aux_map.get(canon_key, {}).values()
                )
                _l4_info(
                    f"    • [{block_id}]: {len(paths)} primary "
                    f"(fwd={fwd_count}, rev={rev_count}), "
                    f"{aux_count} aux path(s)"
                )
            _l4_info("")

            # Block-member RUs MUST be resolved within the block stage; the
            # independent stage below uses this set as a hard exclusion filter.
            # We also expose it on ``self`` so that ``_analyze_single_atomic_ru``
            # (invoked from the block 1-RU layer or the independent stage) can
            # pass the correct ``block_rus`` argument into
            # ``_filter_paths_by_nested_pairs`` — this is the semantic set the
            # nesting filter expects, independent of loop-progress state.
            block_member_rus: set = set()
            for canon_key in primary_groups:
                block_member_rus.update(canon_key)
            self._all_block_member_rus = block_member_rus

            block_results: List[Dict] = []
            for canon_key, paths in primary_groups.items():
                aux_groups_for_parent = aux_map.get(canon_key, {})
                block_results.append(self._recursive_block_analysis(
                    canon_key, paths, ru_to_atomic,
                    ru_summary, global_split_points_matrix,
                    processed_rus, all_events,
                    depth=0,
                    aux_groups=aux_groups_for_parent,
                ))

            # Block-stage absorption summary (consolidates the decisions).
            _l4_info("")
            _l4_info(f"  Block Absorption Summary:")
            for canon_key, res in zip(primary_groups.keys(), block_results):
                block_id = ' -> '.join(canon_key)
                verdict = 'RECOMBINATION' if res.get('is_recombination') else 'NO RECOMBINATION'
                level = res.get('level', '?')
                layer_outcomes = res.get('layer_outcomes') or []
                layer_summary = ', '.join(
                    f"{o['layer_size']}-RU×{o['passes']}"
                    + ('(promoted)' if o.get('promoted') else '')
                    for o in layer_outcomes
                )
                _l4_info(
                    f"    • [{block_id}] verdict={verdict} level={level} "
                    f"layers=[{layer_summary}] absorbed_rus={sorted(canon_key)}"
                )
            _l4_info(
                f"  Block Analysis Complete: {len(block_member_rus)} block-associated "
                f"RU(s) resolved across {len(primary_groups)} Canonical Block Group(s)."
            )
            _l4_info("")
        else:
            _l4_info("  No Syntenic Block Paths detected. Skipping Block analysis.")
            _l4_info("")
            block_member_rus = set()
            self._all_block_member_rus = block_member_rus
        
        # ====== Independent RU Path Analysis (isolated Atomic RUs) ======
        _l4_info(f"{'='*70}")
        _l4_info("INDEPENDENT RU PATH ANALYSIS (Isolated Atomic RUs)")
        _l4_info(f"{'='*70}")
        if block_member_rus:
            _l4_info(
                f"  Block-associated RUs excluded: {sorted(block_member_rus)}"
            )
        _l4_info("")

        # Hard filter: exclude every RU that belongs to any canonical block
        # group. Those RUs are fully resolved inside the block stage (PASS or
        # NO-RECOMB) and must never be re-analysed here.
        eligible_rus = [
            ru for ru in sorted(ru_to_atomic.keys())
            if ru not in processed_rus and ru not in block_member_rus
        ]
        
        # Sprint 32 Fix 3: Pre-scan for Known Recombination Pairs
        known_recomb_pairs = {}
        for ru_id in eligible_rus:
            recomb_info = self._is_known_recombination_pair(ru_id)
            if recomb_info:
                known_recomb_pairs[ru_id] = recomb_info
        
        # Sprint 32 Fix 2: Build parent-child nesting map for subordinate detection
        # Identify RUs that are nested inside a Known Recombination Pair's nodes
        subordinate_rus = set()
        if known_recomb_pairs and self.nesting_map:
            for ru_id in eligible_rus:
                if ru_id in known_recomb_pairs:
                    continue
                # Check if this RU is nested inside any known recomb pair node
                repeats = getattr(self.unified_state, 'repeats', {})
                atomic_units = repeats.get('atomic_units', {})
                ru_data = atomic_units.get(ru_id)
                if not ru_data:
                    continue
                copies = ru_data.get('copies', [])
                copy_nodes = {c.get('node', c.get('node_id', '')).rstrip('+-') for c in copies}
                
                for parent_ru_id, parent_info in known_recomb_pairs.items():
                    parent_nodes = {parent_info['rep_node'], parent_info['red_node']}
                    if copy_nodes & parent_nodes:
                        subordinate_rus.add(ru_id)
                        break
        
        if eligible_rus:
            _l4_info(f"  Eligible isolated RUs: {len(eligible_rus)}")
            if known_recomb_pairs:
                _l4_info(f"  Known Recombination Pairs (linearize doubling): {len(known_recomb_pairs)}")
            if subordinate_rus:
                _l4_info(f"  Subordinate RUs (nested in Known Recomb Pair nodes): {len(subordinate_rus)}")
            for ru_id in eligible_rus:
                if ru_id in known_recomb_pairs:
                    status = "Known Recombination Pair (bypass)"
                elif ru_id in subordinate_rus:
                    status = "Subordinate (pending parent collapse)"
                else:
                    status = "Analyzing"
                _l4_info(f"    • {ru_id}: {len(ru_to_atomic[ru_id])} paths [{status}]")

            _l4_info(f"  Processing {len(eligible_rus)} eligible RUs...")
            _l4_info("")
            
            # Sprint 32 Fix 3+2: Process Known Recombination Pairs FIRST
            known_recomb_ru_ids = [ru for ru in eligible_rus if ru in known_recomb_pairs]
            normal_ru_ids = [ru for ru in eligible_rus if ru not in known_recomb_pairs and ru not in subordinate_rus]
            subordinate_ru_ids = [ru for ru in eligible_rus if ru in subordinate_rus]
            
            # Ordered processing: known recomb pairs -> normal RUs -> subordinate RUs
            ordered_eligible = known_recomb_ru_ids + normal_ru_ids + subordinate_ru_ids
            
            for ru_id in ordered_eligible:
                _l4_info(f"{'='*70}")
                _l4_info(f"Analyzing RU: {ru_id}")
                _l4_info(f"{'='*70}")
                _l4_info("")
                
                # Sprint 32 Fix 2: Check if this subordinate RU's parent already collapsed
                if ru_id in subordinate_rus:
                    parent_collapsed = False
                    for parent_ru_id in known_recomb_pairs:
                        if parent_ru_id in self._collapsible_rus_cache:
                            parent_info = known_recomb_pairs[parent_ru_id]
                            parent_nodes = {parent_info['rep_node'], parent_info['red_node']}
                            repeats = getattr(self.unified_state, 'repeats', {})
                            atomic_units = repeats.get('atomic_units', {})
                            child_data = atomic_units.get(ru_id)
                            if child_data:
                                child_nodes = {c.get('node_id', '') for c in child_data.get('copies', [])}
                                if child_nodes & parent_nodes:
                                    parent_collapsed = True
                                    _l4_info(f"  [Subordinate RU Filter] Parent {parent_ru_id} is a Known Recombination Pair and will be collapsed.")
                                    _l4_info(f"    This RU is nested within {parent_ru_id}'s nodes ({parent_nodes & child_nodes}).")
                                    _l4_info(f"    Skipping independent Diversity Check — subordinate to parent collapse.")
                                    _l4_info("")
                                    break
                    
                    if parent_collapsed:
                        ru_summary[ru_id] = {
                            'is_recombination': False,
                            'mode': 'Subordinate',
                            'level': 'atomic',
                            'paths': ru_to_atomic.get(ru_id, []),
                            'paired_split_matrix': []
                        }
                        continue
                
                paths = ru_to_atomic[ru_id]
                
                # ✨ FIX v7.5 (Sprint 38.3 cleanup): Filter based on sequence pairs.
                # Third argument MUST be the "block-member RU set" (semantic
                # contract of ``_filter_paths_by_nested_pairs``), NOT the
                # loop-progress ``processed_rus``. ``block_member_rus`` was
                # pre-computed above from the primary canonical groups.
                filtered_paths, filter_info = self._filter_paths_by_nested_pairs(
                    ru_id, paths, block_member_rus
                )
                
                # Log output
                if filter_info['nested_in_block'] or filter_info['independent_copies']:
                    _l4_info(f"[RU Copy Nesting Analysis]")
                    total_copies = filter_info.get('physical_copies_count', len(filter_info['nested_in_block']) + len(filter_info['independent_copies']))
                    _l4_info(f"  Total copies: {total_copies}")
                    
                    if filter_info['nested_in_block']:
                        _l4_info(f"    Nested in Block RUs:")
                        for copy in filter_info['nested_in_block']:
                            nesting_key = f"{ru_id}@{copy}"
                            if nesting_key in self.nesting_map:
                                nest_entries = self.nesting_map[nesting_key]
                                entries_list = nest_entries if isinstance(nest_entries, list) else [nest_entries]
                                for nesting_info in entries_list:
                                    _l4_info(f"      • {nesting_key} nested in {nesting_info['nested_in_ru']}@{nesting_info['nested_in_node']} {nesting_info['parent_range']}")
                    
                    if filter_info['independent_copies']:
                        _l4_info(f"    Independent copies:")
                        for copy in filter_info['independent_copies']:
                            _l4_info(f"      • {ru_id}@{copy} (independent)")
                    
                    if filter_info['fully_nested_pairs']:
                        _l4_info(f"  Fully nested pairs: {filter_info['fully_nested_pairs']}")
                    
                    _l4_info(f"  Path filtering:")
                    _l4_info(f"    Total: {filter_info['total']} → Filtered: {filter_info['filtered']} → Kept: {filter_info['kept']}")
                    
                    if filter_info['filtered_details']:
                        for detail in filter_info['filtered_details']:
                            _l4_info(f"      ✗ {detail['path_id']}: pair {detail['pair']} both nested in Block")
                    
                    _l4_info("")
                
                # Use filtered paths for analysis
                if len(filtered_paths) >= 2:
                    self.current_fully_nested_pairs = set(filter_info.get('fully_nested_pairs', []))
                    
                    # Known Pair bypass (pre-filter: skip diversity check entirely)
                    recomb_info = known_recomb_pairs.get(ru_id)
                    if recomb_info:
                        test_result = self._build_known_pair_result(recomb_info, filtered_paths)
                    else:
                        classified = self._classify_paths_generic(filtered_paths)
                        self._l4_unit = ru_id
                        self._l4_kind = 'ATOMIC'
                        test_result = self._analyze_diversity_and_collapsing(
                            classified, min_support=self.min_support
                        )
                    
                    if test_result.get('should_collapse', False):
                        self._collapsible_rus_cache.add(ru_id)
                    
                    if 'split_points_matrix' in test_result:
                        matrix = test_result['split_points_matrix']
                        global_split_points_matrix['upstream'].extend(matrix.get('upstream', []))
                        global_split_points_matrix['downstream'].extend(matrix.get('downstream', []))
                    
                    mode = 'Diversity' if test_result.get('should_collapse', False) else 'None'
                    if test_result.get('is_known_recomb_pair'):
                        mode = 'KnownRecombPair'
                    
                    ru_summary[ru_id] = {
                        'is_recombination': test_result.get('should_collapse', False),
                        'mode': mode,
                        'level': 'atomic',
                        'paths': filtered_paths,
                        'paired_split_matrix': test_result.get('paired_split_matrix', [])
                    }
                else:
                    _l4_info(f"  ⚠ Insufficient paths after filtering ({len(filtered_paths)} < 2). Skipping analysis.")
                    _l4_info("")
                    ru_summary[ru_id] = {
                        'is_recombination': False,
                        'mode': 'Insufficient_Data',
                        'level': 'atomic',
                        'paths': filtered_paths,
                        'paired_split_matrix': []
                    }
            
            _l4_info(f"  Independent RU Analysis Complete: Processed {len(eligible_rus)} RUs")
            if known_recomb_ru_ids:
                _l4_info(f"    Known Recombination Pairs collapsed: {len(known_recomb_ru_ids)}")
            if subordinate_ru_ids:
                collapsed_subs = len([r for r in subordinate_ru_ids if ru_summary.get(r, {}).get('mode') == 'Subordinate'])
                _l4_info(f"    Subordinate RUs suppressed: {collapsed_subs}/{len(subordinate_ru_ids)}")
            _l4_info("")
        else:
            _l4_info("  All RUs already covered by Block analysis or no independent RUs.")
            _l4_info("")
        
        # ✨ Fix v8.11: Deduplicate and sort matrix
        upstream_unique = sorted(set(tuple(x) for x in global_split_points_matrix['upstream']))
        downstream_unique = sorted(set(tuple(x) for x in global_split_points_matrix['downstream']))
        
        split_points_final = {
            'upstream': [list(x) for x in upstream_unique],
            'downstream': [list(x) for x in downstream_unique]
        }
        
        return all_events, ru_summary, split_points_final

    def load_data(self):
        """
        Load path data from unified_state.
        
        ✨ Fix v8.6: Completely abandon file loading logic, change to read from unified_state passed from Step 0
        
        Requirement: __init__ must pass unified_state parameter
        """
        if not self.unified_state:
            raise ValueError("PathReconstructor requires unified_state parameter (passed from Step 0)")
        
        # Read all paths from unified_state.paths
        for path_id, path_data in self.unified_state.paths.items():
            # ✨ Fix v8.8: Strictly determine Block Path (unit_sequence length must > 1)
            # Atomic paths also have unit_sequence (length 1), cannot judge only by existence
            unit_seq = path_data.get('unit_sequence')
            is_block_path = (
                (unit_seq and len(unit_seq) > 1) or  # Priority: unit_sequence provided by Phase 7 (must > 1)
                path_data.get('path_type') == 'block_path' or  # Fallback: path_type identifier
                path_data.get('type') == 'block_path'  # Compatible with old field
            )
            
            if is_block_path:
                # Block path
                self.block_paths.append(path_data)
            else:
                # Atomic path
                self.atomic_paths.append(path_data)
        
        _l4_info(f"✓ Loaded {len(self.block_paths) + len(self.atomic_paths)} paths from unified state")
        _l4_info(f"  - Block paths: {len(self.block_paths)}")
        _l4_info(f"  - Atomic paths: {len(self.atomic_paths)}")
        _l4_info("")

    def _extract_niu_coord(self, full_path: str, node_base: str) -> Tuple[Optional[int], str]:
        """
        ✨ Fix v8.17: Extract N_IU coordinate of specified node from full_path
        
        Args:
            full_path: Complete path string
            node_base: Node base name (without orientation symbols)
        
        Returns:
            (coord, node_with_orient) or (None, '')
        """
        niu_pattern = rf'({node_base}[+-])\.N_IU\[(\d+)bp\]'
        match = re.search(niu_pattern, full_path)
        if match:
            return int(match.group(2)), match.group(1)
        return None, ''

    def _extract_nid_coord(self, full_path: str, node_base: str) -> Tuple[Optional[int], str]:
        """
        ✨ Fix v8.17: Extract N_ID coordinate of specified node from full_path
        
        Args:
            full_path: Complete path string
            node_base: Node base name (without orientation symbols)
        
        Returns:
            (coord, node_with_orient) or (None, '')
        """
        nid_pattern = rf'({node_base}[+-])\.N_ID\[(\d+)bp\]'
        match = re.search(nid_pattern, full_path)
        if match:
            return int(match.group(2)), match.group(1)
        return None, ''

    def get_collapsible_rus(self) -> Set[str]:
        """
        Get set of RU IDs that need collapsing (Fix v8.4)
        
        Used for graph normalization flow in graph_minimizer.py.
        
        Returns:
            Set[str]: Set of RU IDs that need collapsing (e.g., 'RU0', 'RU4')
        
        Usage:
            path_reconstructor = PathReconstructor(...)
            path_reconstructor.run_two_level_analysis()
            collapsible_rus = path_reconstructor.get_collapsible_rus()
            # Pass to graph_minimizer
        """
        if not hasattr(self, '_collapsible_rus_cache'):
            logging.warning("  ⚠ get_collapsible_rus() called before run_two_level_analysis()")
            logging.warning("    Returning empty set")
            return set()
        
        return self._collapsible_rus_cache

