#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Data Manager Module - Phase 8 (Data Unification Layer)
Sprint 8 Fix v8.0: Graph normalization + diversity statistics

This module provides a unified data model (MitoGraphState) that integrates
all outputs from Phase 1-7, resolving the JSON file fragmentation issue.

Core Functions:
1. Load and parse 5 separate JSON files
2. Unify indexing schemes (node + orient stored separately)
3. Validate data consistency
4. Provide a single source of truth for downstream analysis

Author: MitoCart Team
Date: 2026-01-16
"""

import json
import logging
import os
from typing import Dict, List, Set, Tuple, Optional


class MitoGraphState:
    """
    Unified graph state object integrating all Phase 1-7 outputs.
    
    Indexing Rules (based on Phase 1-7 implementation):
    - Nodes and orientations are stored separately:
      - 'upstream_node': 'edge_12', 'upstream_orient': '-'
      - 'downstream_node': 'edge_8', 'downstream_orient': '-'
    - parental_pair format: ['edge_1+', 'edge_4-'] (node+orient as string)
    
    Attributes:
        metadata: Sample info, version, etc.
        nodes: node_id -> {length, depth, is_repeat, ru_id, ...}
        edges: List of graph connections
        repeats: ✨ Phase 8 v9.3 Unified repeat structure (PRIMARY DATA SOURCE)
            - atomic_units: ru_id -> {consensus_length, type, copies: []}
              * Each copy has span_type derived from its physical location
            - block_units: signature -> {signature, unit_ids, copies: []}
              * Each copy has span_type derived from its node sequence length
        paths: path_id -> {connection, validation, structure, physical_segments, ...}
            - structure.node_sequence: Derive span_type via infer_span_type()
            - NO redundant span_type field stored in paths (v9.3+ optimization)
        nesting_map: Nesting relationships (from ru_nesting_map.json)
    
    Architecture Notes (v9.3):
        - repeats field: Authoritative source for repeat copy information
        - paths field: Describes traversal/connection relationships only
        - span_type semantics: UNIFIED across repeats and paths (both derived from node count)
    """
    
    def __init__(self):
        self.metadata = {}
        self.nodes = {}
        self.edges = []
        self.repeats = {
            'atomic_units': {},
            'block_units': {}
        }  # ✨ Phase 8 v9.2: Unified repeat structure
        self.paths = {}
        self.nesting_map = {}
        
        # ✨ Keep legacy fields for backward compatibility during loading
        self.repeat_units = {}  # Will be transformed to repeats.atomic_units
        self.syntenic_blocks = {}  # Will be transformed to repeats.block_units
    
    def __repr__(self):
        return (f"MitoGraphState(nodes={len(self.nodes)}, "
                f"atomic_units={len(self.repeats['atomic_units'])}, "
                f"block_units={len(self.repeats['block_units'])}, "
                f"paths={len(self.paths)})")


class DataManager:
    """
    Manager class for loading and unifying Phase 1-7 JSON outputs.
    
    Handles:
    - Loading 5 separate JSON files
    - Resolving indexing inconsistencies
    - Validating data integrity
    - Constructing unified MitoGraphState object
    """
    
    def __init__(self, output_dir: str, prefix: str):
        """
        Initialize DataManager.
        
        Args:
            output_dir: Directory containing Phase 1-7 outputs
            prefix: Sample prefix (e.g., 'Oryza_sativa')
        """
        self.output_dir = output_dir
        self.prefix = prefix
        
        # Define expected JSON file paths
        self.json_files = {
            'detailed_paths': os.path.join(output_dir, f"{prefix}_detailed_paths.json"),
            'repeat_clusters': os.path.join(output_dir, f"{prefix}_repeat_clusters.json"),
            'node_annotations': os.path.join(output_dir, f"{prefix}_node_annotations.json"),
            'path_validation': os.path.join(output_dir, f"{prefix}_path_validation_details.json"),
            'nesting_map': os.path.join(output_dir, f"{prefix}_ru_nesting_map.json")
        }
    
    def load_and_unify(self) -> MitoGraphState:
        """
        Load all JSON files and construct unified MitoGraphState.
        
        Returns:
            MitoGraphState object with integrated data
        
        Raises:
            FileNotFoundError: If required JSON files are missing
            ValueError: If data validation fails
        """
        # ✨ Fix v8.6: Remove duplicate title printing (managed by reconstruct.py)
        
        # Check file existence
        self._check_files_exist()
        
        # Initialize state object
        state = MitoGraphState()
        
        # Load metadata
        state.metadata = {
            'sample': self.prefix,
            'version': 'v8.6',
            'source_dir': self.output_dir
        }
        
        # ✨ Fix v8.6: Streamline logging, only print file name list
        logging.info("Loading JSON files:")
        logging.info(f"  - {self.prefix}_repeat_clusters.json")
        logging.info(f"  - {self.prefix}_node_annotations.json")
        logging.info(f"  - {self.prefix}_ru_nesting_map.json")
        logging.info(f"  - {self.prefix}_detailed_paths.json")
        logging.info(f"  - {self.prefix}_path_validation_details.json")
        logging.info("")
        
        # 1. Load repeat clusters (RU definitions)
        self._load_repeat_clusters(state)
        
        # 2. Load node annotations
        self._load_node_annotations(state)
        
        # 3. Load nesting map
        self._load_nesting_map(state)
        
        # 4. Load path validation results (Phase 7 output)
        # Note: Phase 7 data is a superset of Phase 5, containing complete full_path, support_count, config_type
        self._load_path_validation(state)
        
        # Validate consistency
        self._validate_consistency(state)
        
        return state
    
    def _check_files_exist(self):
        """Check if all required JSON files exist."""
        missing_files = []
        for name, path in self.json_files.items():
            if not os.path.exists(path):
                missing_files.append(f"{name}: {path}")
        
        if missing_files:
            error_msg = "Missing required JSON files:\n" + "\n".join(missing_files)
            logging.error(f"✗ {error_msg}")
            raise FileNotFoundError(error_msg)
        
        logging.info(f"✓ All 5 JSON files found")
    
    def _load_repeat_clusters(self, state: MitoGraphState):
        """Load repeat cluster definitions from repeat_clusters.json."""
        with open(self.json_files['repeat_clusters'], 'r') as f:
            data = json.load(f)
        
        # Handle both list and dict formats
        if isinstance(data, list):
            # List format: [{'unit_id': 'RU0', ...}, ...]
            ru_list = data
        elif isinstance(data, dict):
            # Dict format: {'RU0': {...}, 'RU1': {...}}
            ru_list = [{'unit_id': ru_id, **ru_data} for ru_id, ru_data in data.items()]
        else:
            logging.error(f"  ✗ Unexpected format in repeat_clusters.json: {type(data)}")
            return
        
        for ru_data in ru_list:
            ru_id = ru_data.get('unit_id', '')
            if not ru_id or not ru_id.startswith('RU'):
                continue
            
            # Extract physical copies from regions
            physical_copies = []
            for region in ru_data.get('regions', []):
                node = region.get('node', '')
                # Try 'orient' first (new format), fallback to 'strand' (old format)
                orient = region.get('orient', region.get('strand', '+'))
                physical_copies.append(f"{node}{orient}")
            
            state.repeat_units[ru_id] = {
                'ru_id': ru_id,
                'consensus_length': ru_data.get('consensus_length', 0),
                'physical_copies': physical_copies,
                'regions': ru_data.get('regions', []),
                'type': 'direct'  # Can be extended to support 'inverted'
            }
        
        logging.info(f"  ✓ Loaded {len(state.repeat_units)} repeat units")
    
    def _load_node_annotations(self, state: MitoGraphState):
        """Load node annotations from node_annotations.json."""
        with open(self.json_files['node_annotations'], 'r') as f:
            data = json.load(f)
        
        for node_id, node_data in data.items():
            # ✨ Fix v9.4: Correctly parse Phase 4 node_annotations schema
            # Schema: {"repeat_units": [...], "independent_regions": [...], "length": int}
            
            repeat_units = node_data.get('repeat_units', [])
            is_repeat = len(repeat_units) > 0
            
            # Extract RU IDs from repeat_units list
            ru_ids = [ru.get('unit_id') for ru in repeat_units if ru.get('unit_id')]
            
            state.nodes[node_id] = {
                'node_id': node_id,
                'length': node_data.get('length', 0),
                'is_repeat': is_repeat,
                'ru_ids': sorted(list(set(ru_ids))),  # Deduplicate and sort
                'annotations': {
                    'repeat_count': len(repeat_units),
                    'independent_region_count': len(node_data.get('independent_regions', []))
                }
            }
        
        logging.info(f"  ✓ Loaded {len(state.nodes)} node annotations")
    
    def _load_repeat_clusters_coordinates(self, state: MitoGraphState) -> Dict:
        """
        ✨ v9.7 Fix: 从Phase 2输出读取真实物理坐标
        
        直接读取源数据中的strand_start/strand_end，不进行二次计算。
        
        Args:
            state: MitoGraphState object
        
        Returns:
            Dictionary mapping RU_ID -> list of coordinate dicts (including strand_start/strand_end)
        """
        # ✨ Fix 1: 使用正确的键名 'repeat_clusters' 而非 'paths'
        clusters_file = self.json_files.get('repeat_clusters', '')
        if not clusters_file or not os.path.exists(clusters_file):
            logging.warning(f"repeat_clusters.json not found: {clusters_file}")
            return {}
        
        logging.info(f"  Loading real coordinates from: {clusters_file}")
        
        try:
            with open(clusters_file, 'r') as f:
                clusters = json.load(f)
            
            # 构建 RU -> 真实坐标 映射
            coords_map = {}
            
            # ✨ Fix 2: 处理数组格式 [{unit_id: ...}, ...] 而非字典格式
            for ru_data in clusters:
                ru_id = ru_data.get('unit_id', '')
                if not ru_id.startswith('RU'):
                    continue
                
                coords_map[ru_id] = []
                for region in ru_data.get('regions', []):
                    # ✨ Fix 3: 直接读取源数据的strand_start/strand_end，不进行二次计算
                    coords_map[ru_id].append({
                        'node': region.get('node', ''),
                        'strand': region.get('strand', '+'),
                        'start': region.get('start', 0),
                        'end': region.get('end', 0),
                        'strand_start': region.get('strand_start'),  # 直接读取源数据
                        'strand_end': region.get('strand_end')       # 直接读取源数据
                    })
            
            logging.info(f"  ✓ Loaded real coordinates for {len(coords_map)} repeat units")
            return coords_map
            
        except Exception as e:
            logging.error(f"Failed to load repeat_clusters.json: {e}")
            return {}
    
    def _load_nesting_map(self, state: MitoGraphState):
        """Load nesting relationships from ru_nesting_map.json."""
        with open(self.json_files['nesting_map'], 'r') as f:
            state.nesting_map = json.load(f)
        
        logging.info(f"  ✓ Loaded {len(state.nesting_map)} nesting relationships")
    
    def _inject_nesting_context(self, ru_id: str, ru_copy_info: Dict, nesting_map: Dict) -> Dict:
        """
        Inject nesting context for a path based on ru_copy_info and nesting_map.
        
        ✨ Fix v8.3: New method to explicitly inject nesting relationships into path objects
        ✨ FIX v9.3: Only use Original Path's physical copy to determine nesting
        
        Args:
            ru_id: Repeat unit ID
            ru_copy_info: RU copy information from path
            nesting_map: Global nesting map from ru_nesting_map.json
        
        Returns:
            Dict with nesting context information
        """
        # Default: not nested
        nesting_context = {'is_nested': False}
        
        if not ru_id or not ru_copy_info:
            return nesting_context
        
        # ✅ FIX v9.3: Distinguish between Original and Swapped Paths
        is_swapped = ru_copy_info.get('is_swapped', False)
        
        if is_swapped:
            # Swapped Path: Should NOT be marked as nested based on single copy's nesting property
            # Nesting judgment for Swapped Paths should be handled in Step 1 filtering logic
            return nesting_context
        
        # Original Path: Check physical copy (for Original Path, upstream == downstream)
        physical_copy = ru_copy_info.get('copy_used_for_upstream', '')
        if not physical_copy:
            return nesting_context
        
        node = physical_copy.rstrip('+-')
        nesting_key = f"{ru_id}@{node}"
        
        if nesting_key in nesting_map:
            # BUG-4 Fix: nesting_map values are now lists of nesting entries
            raw = nesting_map[nesting_key]
            nesting_info = raw[0] if isinstance(raw, list) else raw
            nesting_context = {
                'is_nested': True,
                'parent_ru': nesting_info.get('nested_in_ru', ''),
                'parent_node': nesting_info.get('nested_in_node', ''),
                'parent_range': nesting_info.get('parent_range', []),
                'child_range': nesting_info.get('child_range', [])
            }
        
        return nesting_context
    
    def _load_rescue_from_tsv(self) -> dict:
        """
        Q-43-3: Load rescue values from path_validation_summary.tsv.

        Returns {path_id: (rescue_min, rescue_max)} for paths that have
        numeric rescue support values (i.e., window rescue was performed and
        the results are available).  Returns an empty dict when the TSV is
        absent or cannot be parsed.
        """
        tsv_path = os.path.join(
            self.output_dir, f"{self.prefix}_path_validation_summary.tsv"
        )
        rescue: dict = {}
        if not os.path.exists(tsv_path):
            return rescue
        try:
            with open(tsv_path, 'r', encoding='utf-8') as fh:
                header = fh.readline().rstrip('\n').split('\t')
                try:
                    idx_id = header.index('Path_ID')
                    idx_rmin = header.index('Rescue_Window_Min_Support')
                    idx_rmax = header.index('Rescue_Window_Max_Support')
                except ValueError:
                    return rescue
                for line in fh:
                    if not line.strip():
                        continue
                    parts = line.rstrip('\n').split('\t')
                    if len(parts) <= max(idx_id, idx_rmin, idx_rmax):
                        continue
                    pid = parts[idx_id]
                    raw_min = parts[idx_rmin].strip()
                    raw_max = parts[idx_rmax].strip()
                    if raw_min not in ('', 'N/A (bait<10kb)', 'N/A') and raw_max not in ('', 'N/A (bait<10kb)', 'N/A'):
                        try:
                            rescue[pid] = (int(raw_min), int(raw_max))
                        except ValueError:
                            pass
        except OSError:
            pass
        return rescue

    def _load_path_validation(self, state: MitoGraphState):
        """
        Load path validation results from path_validation_details.json (Phase 7 output).
        
        This enriches paths with validation status, support counts, and ru_copy_info.
        
        ✨ Fix v8.3: Inject nesting context information into path objects
        Q-43-3: Also inject rescue_window_min/max_support from TSV so that
                graph_normalizer can include rescue-passed block paths in Block Groups.
        """
        with open(self.json_files['path_validation'], 'r') as f:
            data = json.load(f)
        
        paths_data = data.get('paths', {})
        updated_count = 0
        new_count = 0
        nested_count = 0
        
        for path_id, path_data in paths_data.items():
            # Extract structure info
            structure = path_data.get('structure', {})
            validation = path_data.get('validation', {})
            ru_copy_info = path_data.get('ru_copy_info', {})
            metadata = path_data.get('metadata', {})
            
            # ✨ Fix v8.7: Extract full_path_str and unit_sequence
            full_path = metadata.get('full_path_str', '')
            unit_sequence = structure.get('units', [])
            
            # ✨ Fix v8.15: Force completion of parental_pair (ensure orientation information is included)
            if ru_copy_info.get('is_swapped', False):
                if not ru_copy_info.get('parental_pair'):
                    # Extract complete parental_pair from copy_used_for_* and full_path
                    copy_u = ru_copy_info.get('copy_used_for_upstream', '')
                    copy_d = ru_copy_info.get('copy_used_for_downstream', '')
                    
                    if copy_u and copy_d and full_path:
                        import re
                        
                        # Extract upstream node orientation
                        u_orient = '+'
                        u_match = re.search(rf'{copy_u}([+-])', full_path)
                        if u_match:
                            u_orient = u_match.group(1)
                        
                        # Extract downstream node orientation
                        d_orient = '+'
                        d_match = re.search(rf'{copy_d}([+-])', full_path)
                        if d_match:
                            d_orient = d_match.group(1)
                        
                        # Build standard parental_pair (including orientation)
                        ru_copy_info['parental_pair'] = [f"{copy_u}{u_orient}", f"{copy_d}{d_orient}"]
            
            # ✨ Fix v8.3: Inject nesting context
            nesting_context = self._inject_nesting_context(
                ru_copy_info.get('ru_id', ''),
                ru_copy_info,
                state.nesting_map
            )
            if nesting_context.get('is_nested', False):
                nested_count += 1
            
            # ✨ Phase 8 Fix: Extract block_structure if present
            block_structure = path_data.get('block_structure')

            # Sprint 40 O-2: Preserve Phase 6 auxiliary-block provenance.
            aux_path_subtype = path_data.get('path_subtype')
            aux_parent_signature = path_data.get('parent_signature')

            # Check if path already exists (from Phase 5)
            if path_id in state.paths:
                # Update existing path with validation info
                # ✨ v9.20: 移除 nesting_context 字段，统一使用顶层 nesting_map
                update_dict = {
                    'is_validated': validation.get('is_validated', False),
                    'support_count': validation.get('support_count', 0),
                    'read_ids': validation.get('read_ids', []),
                    'ru_copy_info': ru_copy_info,
                    'config_type': metadata.get('config_type', 'unknown'),
                    'full_path': full_path,  # ✨ Fix v8.7
                    'unit_sequence': unit_sequence if unit_sequence else None,  # ✨ Fix v8.7
                    'unit_id': ru_copy_info.get('ru_id', ''),  # ✨ Fix v8.7: Unified field name
                    'type': path_data.get('type', 'atomic_path')  # ✨ Fix v8.7
                }
                
                if block_structure:
                    update_dict['block_structure'] = block_structure
                if aux_path_subtype:
                    update_dict['path_subtype'] = aux_path_subtype
                if aux_parent_signature is not None:
                    update_dict['parent_signature'] = aux_parent_signature
                state.paths[path_id].update(update_dict)
                updated_count += 1
            else:
                # Create new path entry
                # ✨ v9.20: 移除 nesting_context 字段，统一使用顶层 nesting_map
                new_path = {
                    'path_id': path_id,
                    'path_type': path_data.get('type', 'unknown'),
                    'ru_id': ru_copy_info.get('ru_id', ''),
                    'unit_id': ru_copy_info.get('ru_id', ''),  # ✨ Fix v8.7: Unified field name
                    'upstream_node': structure.get('upstream_node', ''),
                    'upstream_orient': structure.get('upstream_orient', '+'),
                    'downstream_node': structure.get('downstream_node', ''),
                    'downstream_orient': structure.get('downstream_orient', '+'),
                    'is_validated': validation.get('is_validated', False),
                    'support_count': validation.get('support_count', 0),
                    'read_ids': validation.get('read_ids', []),
                    'ru_copy_info': ru_copy_info,
                    'config_type': metadata.get('config_type', 'unknown'),
                    'full_path': full_path,  # ✨ Fix v8.7
                    'unit_sequence': unit_sequence if unit_sequence else None,  # ✨ Fix v8.7
                    'type': path_data.get('type', 'atomic_path'),  # ✨ Fix v8.7
                    'source': 'phase7_validation'
                }
                
                if block_structure:
                    new_path['block_structure'] = block_structure
                if aux_path_subtype:
                    new_path['path_subtype'] = aux_path_subtype
                if aux_parent_signature is not None:
                    new_path['parent_signature'] = aux_parent_signature
                state.paths[path_id] = new_path
                new_count += 1
        
        logging.info(f"  ✓ Loaded validation results: {updated_count} updated, {new_count} new paths")
        logging.info(f"  ✓ Injected nesting context: {nested_count} nested paths detected")
        
        # Q-43-3: Enrich paths with rescue values from path_validation_summary.tsv.
        # The JSON does not carry rescue data; we read the TSV produced by Phase 7 and
        # inject rescue_window_min/max_support into each path's validation dict so that
        # graph_normalizer can include rescue-passed block paths in Block Groups.
        rescue_map = self._load_rescue_from_tsv()
        if rescue_map:
            rescue_enriched = 0
            for pid, (rmin, rmax) in rescue_map.items():
                if pid in state.paths:
                    state.paths[pid]['rescue_window_min_support'] = rmin
                    state.paths[pid]['rescue_window_max_support'] = rmax
                    # Also update the nested validation dict used by graph_normalizer
                    v = state.paths[pid].get('validation')
                    if isinstance(v, dict):
                        v['rescue_window_min_support'] = rmin
                        v['rescue_window_max_support'] = rmax
                    rescue_enriched += 1
            logging.info(
                f"  ✓ [Q-43-3] Injected rescue values for {rescue_enriched} paths "
                f"from path_validation_summary.tsv"
            )
        
        # ✨ Phase 8 Fix: Extract and aggregate syntenic blocks
        self._aggregate_syntenic_blocks(state)
    
    def _aggregate_syntenic_blocks(self, state: MitoGraphState):
        """
        ✨ Phase 8 v9.5: Aggregate syntenic block information from ALL block paths.
        
        Extracts block_structure from all block paths (not just validated ones) to ensure
        complete physical copy discovery. This fixes the issue where edge_1 single-node
        copy was missing due to low support count.
        
        The validation status is preserved for downstream Rep-RU selection logic.
        """
        logging.info("\n  Aggregating syntenic blocks...")
        
        for path_id, path_data in state.paths.items():
            # ✨ v9.5: Remove is_validated filter to include all physical copies
            # Even low-support paths represent real physical structures
            
            block_struct = path_data.get('block_structure')
            if not block_struct:
                continue
            
            signature = block_struct.get('signature', '')
            if not signature:
                continue
            
            # Record validation status for later use
            support_count = path_data.get('support_count', 0)
            is_validated = path_data.get('is_validated', False)
            # fix6.1b (F5): auxiliary is on path metadata, not block_structure dict.
            is_auxiliary = (
                path_data.get('path_subtype') == 'subblock_candidate'
                or bool(path_data.get('parent_signature'))
            )
            
            # Initialize block entry if not exists
            if signature not in state.syntenic_blocks:
                state.syntenic_blocks[signature] = {
                    'signature': signature,
                    'unit_ids': block_struct.get('unit_ids', []),
                    'is_auxiliary': is_auxiliary,
                    'instances': []
                }
            elif is_auxiliary:
                state.syntenic_blocks[signature]['is_auxiliary'] = True
            
            # Add this path as an instance
            state.syntenic_blocks[signature]['instances'].append({
                'path_id': path_id,
                'physical_locations': block_struct.get('physical_locations', []),
                'ordered_nodes': block_struct.get('ordered_nodes', []),
                'span_type': block_struct.get('span_type', 'unknown'),
                'support_count': support_count,
                'is_validated': is_validated,  # ✨ v9.5: Preserve validation status
                'upstream_node': path_data.get('upstream_node', ''),
                'downstream_node': path_data.get('downstream_node', '')
            })
        
        _n_syn = len(state.syntenic_blocks)
        _n_aux = sum(
            1 for b in state.syntenic_blocks.values() if b.get('is_auxiliary'))
        _n_pri = _n_syn - _n_aux
        logging.info(
            f"  ✓ Aggregated {_n_pri} primary + {_n_aux} auxiliary "
            f"syntenic block(s) (total {_n_syn})")
        for sig, block_data in state.syntenic_blocks.items():
            validated_count = sum(1 for inst in block_data['instances'] if inst.get('is_validated', False))
            total_count = len(block_data['instances'])
            logging.info(f"    - {sig}: {total_count} instances ({validated_count} validated)")
    
    def _validate_consistency(self, state: MitoGraphState):
        """
        Validate data consistency across different sources.
        
        Checks:
        1. All paths reference valid RU IDs
        2. All paths have required fields (upstream_node, downstream_node, etc.)
        3. No conflicting data between Phase 5 and Phase 7
        
        ✨ Fix v8.7: Added key field integrity validation
        """
        logging.info("\nValidating data consistency...")
        
        errors = []
        warnings = []
        
        # ✨ Fix v8.7: Validate key fields
        for path_id, path_data in state.paths.items():
            # Check unit_id/ru_id (Block Paths exempt, as they contain multiple RUs)
            is_block_path = (
                path_data.get('unit_sequence') or
                path_data.get('type') == 'block_path' or
                path_data.get('path_type') == 'block_path'
            )
            if not is_block_path:
                if not path_data.get('unit_id') and not path_data.get('ru_id'):
                    errors.append(f"Path {path_id} missing both unit_id and ru_id")
            
            # Check full_path (for validated paths)
            if path_data.get('is_validated') and not path_data.get('full_path'):
                warnings.append(f"Validated path {path_id} missing full_path")
        
        # Check 1: Path references valid RUs
        for path_id, path in state.paths.items():
            ru_id = path.get('ru_id', '')
            if ru_id and ru_id not in state.repeat_units:
                warnings.append(f"Path {path_id} references unknown RU: {ru_id}")
        
        # Check 2: Required fields
        required_fields = ['upstream_node', 'upstream_orient', 'downstream_node', 'downstream_orient']
        for path_id, path in state.paths.items():
            for field in required_fields:
                if not path.get(field):
                    errors.append(f"Path {path_id} missing required field: {field}")
        
        # Check 3: Support count consistency
        for path_id, path in state.paths.items():
            if path.get('is_validated', False):
                support = path.get('support_count', 0)
                read_ids = path.get('read_ids', [])
                if support > 0 and len(read_ids) != support:
                    warnings.append(f"Path {path_id}: support_count ({support}) != len(read_ids) ({len(read_ids)})")
        
        # Report results
        if errors:
            error_msg = "\n".join(errors)
            logging.error(f"✗ Data validation failed:\n{error_msg}")
            raise ValueError(f"Data consistency check failed: {len(errors)} error(s)")
        
        if warnings:
            logging.warning(f"⚠ Data validation warnings ({len(warnings)}):")
            for warning in warnings[:5]:  # Show first 5 warnings
                logging.warning(f"  - {warning}")
            if len(warnings) > 5:
                logging.warning(f"  ... and {len(warnings) - 5} more warnings")
        else:
            logging.info("✓ Data consistency validated (no errors)")
    
    def _infer_strand(self, unit_id: str, node: str, path: Dict, state: MitoGraphState) -> str:
        """
        从 repeat_units 或 full_path 推断 strand 信息
        
        Args:
            unit_id: RU ID
            node: 节点ID
            path: Path 对象（用于提取 full_path）
            state: MitoGraphState 对象
        
        Returns:
            strand ('+' or '-')
        """
        import re
        
        # 方法1: 从 repeat_units 中查找
        if unit_id in state.repeat_units:
            regions = state.repeat_units[unit_id].get('regions', [])
            for region in regions:
                if region.get('node') == node:
                    return region.get('strand', '+')
        
        # 方法2: 从 full_path 中推断
        full_path = path.get('full_path', '')
        if full_path and node:
            # 查找 node+/- 模式
            pattern = rf'{node}([+-])'
            match = re.search(pattern, full_path)
            if match:
                return match.group(1)
        
        # 默认返回 +
        return '+'
    
    def _extract_atomic_segments(self, ru_id: str, node: str, path: Dict, state: MitoGraphState) -> List[Dict]:
        """
        ✨ v9.8: 从 repeat_units 提取 atomic path 的物理坐标，整合上下游信息
        
        ✨ Fix v9.8: 使用 strand_start/strand_end 作为坐标（真实物理位置）
        
        Args:
            ru_id: RU ID
            node: 节点ID  
            path: Path 对象
            state: MitoGraphState 对象
        
        Returns:
            List of physical segments (with integrated connection info)
        """
        segments = []
        
        if not ru_id or not node:
            return segments
        
        # 从 repeat_units 中查找匹配的 region
        if ru_id in state.repeat_units:
            regions = state.repeat_units[ru_id].get('regions', [])
            for region in regions:
                if region.get('node') == node:
                    strand = region.get('strand', '+')
                    # ✨ v9.8: 使用 strand_start/strand_end 作为坐标（真实链上物理位置）
                    # 优先使用 strand_start/strand_end，fallback 到 start/end
                    start_coord = region.get('strand_start', region.get('start', 0))
                    end_coord = region.get('strand_end', region.get('end', 0))
                    
                    segments.append({
                        "unit_id": ru_id,
                        "node": f"{node}{strand}",  # 包含方向
                        "start": start_coord,
                        "end": end_coord,
                        "upstream": {
                            "node": path.get('upstream_node', ''),
                            "strand": path.get('upstream_orient', '+')
                        },
                        "downstream": {
                            "node": path.get('downstream_node', ''),
                            "strand": path.get('downstream_orient', '+')
                        }
                    })
                    break
        
        return segments
    
    def _get_block_nodes_from_paths(self, signature: str, state: MitoGraphState) -> List[List[str]]:
        """
        ✨ v9.8: 从paths中提取block的正确节点方向
        
        遍历所有paths，找到匹配signature的Block Path，提取其正确的节点方向。
        这确保block_units中的方向与paths中的方向一致。
        
        Args:
            signature: Block signature (e.g., "RU2 -> RU0 -> RU1")
            state: MitoGraphState object
        
        Returns:
            List of node sequences with correct strand direction
        """
        block_nodes_variants = []
        
        for path_id, path in state.paths.items():
            block_struct = path.get('block_structure', {})
            if not block_struct:
                continue
            
            unit_ids = block_struct.get('unit_ids', [])
            path_signature = ' -> '.join(unit_ids)
        
            if path_signature != signature:
                continue
            
            # 使用与_transform_path_to_v9_format相同的逻辑提取节点方向
            nodes_with_strand = []
            for loc in block_struct.get('physical_locations', []):
                node = loc.get('node')
                if not node:
                    continue
                strand = self._infer_strand(loc.get('unit_id'), node, path, state)
                node_with_strand = f"{node}{strand}"
                if node_with_strand not in nodes_with_strand:
                    nodes_with_strand.append(node_with_strand)
        
            # 只添加非空且不重复的节点序列
            if nodes_with_strand and nodes_with_strand not in block_nodes_variants:
                block_nodes_variants.append(nodes_with_strand)
        
        return block_nodes_variants
    
    def _transform_path_to_v9_format(self, path: Dict, state: MitoGraphState) -> Dict:
        """
        将 Phase 7 的 path 数据转换为 v9 Path-Centric 格式
        
        Args:
            path: 原始 path 字典
            state: MitoGraphState 对象（用于查询 repeat_units）
        
        Returns:
            v9 格式的 path 字典
        """
        # 提取连接信息
        connection = {
            "upstream": {
                "node": path.get('upstream_node', ''),
                "strand": path.get('upstream_orient', '+')
            },
            "downstream": {
                "node": path.get('downstream_node', ''),
                "strand": path.get('downstream_orient', '+')
            }
        }
        
        # 提取验证信息（保留 read_ids）
        validation = {
            "is_validated": path.get('is_validated', False),
            "support_count": path.get('support_count', 0),
            "read_ids": path.get('read_ids', []),  # ✨ 保留完整 read_ids
            "config_type": path.get('config_type', 'original')
        }
        # Q-43-3: Propagate rescue values into exported validation dict so they
        # survive the v9 JSON round-trip and are available to graph_normalizer.
        rescue_min = path.get('rescue_window_min_support')
        rescue_max = path.get('rescue_window_max_support')
        if rescue_min is not None:
            validation['rescue_window_min_support'] = rescue_min
        if rescue_max is not None:
            validation['rescue_window_max_support'] = rescue_max
        
        # 提取结构信息
        block_struct = path.get('block_structure', {})
        if block_struct:
            # Block path - 扁平化表示
            # ✨ v9.5: Flatten Block representation - integrate connection into physical_segments
            ordered_nodes = block_struct.get('ordered_nodes', [])
            unit_ids = block_struct.get('unit_ids', [])
            
            # 构建带方向的节点序列
            # P-44-6a: Retain per-copy coordinates so that graph_normalizer can
            # distinguish multiple physical copies of the same Block on the same node
            # (e.g. RU0->RU1 appearing twice on edge_1 at different positions).
            # We no longer deduplicate nodes_with_strand here; instead we carry a
            # parallel "coordinates" list with (start, end) for each entry.
            nodes_with_strand = []
            coordinates = []
            for loc in block_struct.get('physical_locations', []):
                node = loc.get('node')
                strand = self._infer_strand(loc.get('unit_id'), node, path, state)
                node_with_strand = f"{node}{strand}"
                nodes_with_strand.append(node_with_strand)
                coordinates.append([loc.get('start', 0), loc.get('end', 0)])
            
            # 确定span_type
            span_type = 'multi_node' if len(ordered_nodes) > 1 else 'single_node'
            
            # 扁平化Block: 整体存储，包含上下游信息
            physical_segments = [{
                "block_id": ' -> '.join(unit_ids),
                "nodes": nodes_with_strand,
                "coordinates": coordinates,  # P-44-6a: per-RU [start, end] coords
                "span_type": span_type,
                "upstream": {
                    "node": path.get('upstream_node', ''),
                    "strand": path.get('upstream_orient', '+')
                },
                "downstream": {
                    "node": path.get('downstream_node', ''),
                    "strand": path.get('downstream_orient', '+')
                }
            }]
        else:
            # Atomic path - 保持现有逻辑
            ru_id = path.get('ru_id') or path.get('unit_id')
            ru_copy_info = path.get('ru_copy_info', {})
            copy_upstream = ru_copy_info.get('copy_used_for_upstream', '')
            
            # 从 repeat_units 中提取物理坐标
            physical_segments = self._extract_atomic_segments(ru_id, copy_upstream, path, state)
        
        # 提取重组信息（仅 swapped 路径）
        recombination = None
        if validation['config_type'] == 'swapped':
            ru_copy_info = path.get('ru_copy_info', {})
            parental_pair = ru_copy_info.get('parental_pair')
            if parental_pair:
                recombination = {"parental_pair": parental_pair}
        
        # ✨ v9.6: Flatten all paths - connection is now always integrated into physical_segments
        full_path_obj = {
            "string": path.get('full_path', ''),
            "physical_segments": physical_segments
        }
        # 移除独立的connection字段 - 已整合到physical_segments中
        
        # ✨ v9.20: 移除 nesting_context 字段，统一使用顶层 nesting_map
        result = {
            "id": path.get('path_id', ''),
            "type": "block" if block_struct else "atomic",
            "validation": validation,
            "full_path": full_path_obj,
            "recombination": recombination
        }

        # ✨ Sprint 39 R-2 (v9.4 schema): Preserve Phase 6 auxiliary-block
        # provenance. ``path_subtype='subblock_candidate'`` and
        # ``parent_signature`` were previously dropped during the v9 JSON
        # export, which caused Phase 8 ``run_two_level_analysis`` to treat
        # every auxiliary sub-block as an independent primary group (HP436
        # log: "Detected 4 primary ... and 0 auxiliary sub-block path(s)").
        # By passing these fields through the JSON roundtrip we restore the
        # layered judgment mechanism. ``parent_signature`` is normalised to a
        # JSON-serialisable list.
        path_subtype = path.get('path_subtype')
        if path_subtype:
            result['path_subtype'] = path_subtype
        parent_signature = path.get('parent_signature')
        if parent_signature is not None:
            if isinstance(parent_signature, tuple):
                result['parent_signature'] = list(parent_signature)
            elif isinstance(parent_signature, list):
                # May be a list of tuples (multi-parent); normalise recursively
                result['parent_signature'] = [
                    list(entry) if isinstance(entry, tuple) else entry
                    for entry in parent_signature
                ]
            else:
                result['parent_signature'] = parent_signature
        return result
    
    def _transform_to_unified_repeats(self, state: MitoGraphState):
        """
        ✨ Phase 8 v9.5: Transform legacy repeat_units and syntenic_blocks to unified repeats structure
        
        Uses real coordinates from repeat_clusters.json and simplifies structure.
        
        Args:
            state: MitoGraphState with legacy fields populated
        """
        logging.info("Transforming legacy repeat data to unified repeats structure...")
        
        # ✨ v9.5: Load real coordinates from repeat_clusters.json
        real_coords = self._load_repeat_clusters_coordinates(state)
        
        # === Transform atomic_units ===
        for ru_id, ru_data in state.repeat_units.items():
            copies = []
            
            # ✨ v9.5: Use real coordinates if available, fallback to state.repeat_units
            if ru_id in real_coords:
                regions = real_coords[ru_id]
            else:
                regions = ru_data.get('regions', [])
                logging.warning(f"  Using fallback coordinates for {ru_id}")
            
            for region in regions:
                node = region.get('node', '')
                strand = region.get('strand', '+')
                start = region.get('start', 0)
                end = region.get('end', 0)
                
                # Generate copy_id with direction
                copy_id = f"{ru_id}@{node}"
                
                # ✨ Fix v9.7: 直接使用源数据的strand_start/strand_end，不进行二次计算
                strand_start = region.get('strand_start')
                strand_end = region.get('strand_end')
                
                # Fallback: 仅当源数据不存在时才计算
                if strand_start is None:
                    strand_start = start if strand == '+' else end
                if strand_end is None:
                    strand_end = end if strand == '+' else start

                copies.append({
                    'copy_id': copy_id,
                    'node': f"{node}{strand}",  # ✨ v9.5: Include direction in node field
                    'start': start,
                    'end': end,
                    'strand_start': strand_start,
                    'strand_end': strand_end
                })
            
            state.repeats['atomic_units'][ru_id] = {
                'consensus_length': ru_data.get('consensus_length', 0),
                'type': ru_data.get('type', 'direct'),
                'copies': copies
            }
        
        logging.info(f"  ✓ Transformed {len(state.repeats['atomic_units'])} atomic units")
        
        # === Transform block_units ===
        # ✨ v9.8: 从paths中提取正确的节点方向，而非从physical_locations
        for signature, block_data in state.syntenic_blocks.items():
            unit_ids = block_data.get('unit_ids', [])
            
            # ✨ v9.8: 从paths中收集所有Block Path的节点方向
            block_nodes_from_paths = self._get_block_nodes_from_paths(signature, state)
            
            copies = []
            seen_copy_ids = set()  # 去重
            
            for nodes_with_strand in block_nodes_from_paths:
                # Generate copy_id
                if len(nodes_with_strand) == 1:
                    copy_id = f"{signature}@{nodes_with_strand[0]}"
                else:
                    copy_id = f"{signature}@{' -> '.join(nodes_with_strand)}"
                
                # ✨ v9.6: 去重 - 相同的copy只添加一次
                if copy_id in seen_copy_ids:
                    continue
                seen_copy_ids.add(copy_id)
                
                # ✨ v9.6: 移除span_type - 可从nodes长度推断
                copies.append({
                    'copy_id': copy_id,
                    'nodes': nodes_with_strand  # 包含方向
                })
            
            state.repeats['block_units'][signature] = {
                'signature': signature,
                'unit_ids': unit_ids,
                'copies': copies
            }
        
        logging.info(f"  ✓ Transformed {len(state.repeats['block_units'])} block units")
    
    def export_unified_state(self, state: MitoGraphState, output_path: str):
        """
        Export unified state to a single JSON file.
        
        ✨ Fix v9.2: Unified repeat structure (repeats: atomic_units + block_units)
        
        Args:
            state: MitoGraphState object
            output_path: Path to output JSON file
        """
        from datetime import datetime
        
        # ✨ v9.2: Transform legacy data to unified repeats if not already done
        if not state.repeats['atomic_units'] and not state.repeats['block_units']:
            if state.repeat_units or state.syntenic_blocks:
                logging.info("Performing legacy data transformation...")
                self._transform_to_unified_repeats(state)
        
        # 转换所有 paths 为 v9 格式
        logging.info("Transforming paths to v9 Path-Centric format...")
        transformed_paths = {}
        for path_id, path in state.paths.items():
            transformed_paths[path_id] = self._transform_path_to_v9_format(path, state)
        
        # ✨ v9.2: Export unified repeats structure
        repeats_export = {
            'atomic_units': state.repeats['atomic_units'],
            'block_units': state.repeats['block_units']
            }
        
        # Enhance metadata with export information
        enhanced_metadata = state.metadata.copy()
        enhanced_metadata.update({
            # Sprint 39 R-2 (v9.4) + Sprint 40 O-2 (v9.5):
            # - v9.4: Preserve Phase 6 auxiliary-block provenance
            #   (path_subtype, parent_signature).
            # - v9.5: Close the residual Phase 7 -> Phase 8 gap by
            #   round-tripping these fields through path_validator.py
            #   (path_validation_details.json) and the new_path/update
            #   branches of data_manager._load_path_validation. Schema
            #   stays path-centric and remains backward-compatible with
            #   v9.0..v9.4 readers (aux fields are optional).
            'version': 'v9.5',
            'schema': 'path-centric',  # ✨ 标记架构类型
            'export_timestamp': datetime.now().isoformat(),
            'data_sources': {
                'detailed_paths': 'Phase 5',
                'repeat_clusters': 'Phase 2',
                'node_annotations': 'Phase 3',
                'path_validation': 'Phase 7',
                'nesting_map': 'Phase 6'
            }
        })
        
        export_data = {
            'metadata': enhanced_metadata,
            'paths': transformed_paths,  # ✨ 使用转换后的格式
            'nodes': state.nodes,
            'repeats': repeats_export,  # ✨ v9.2: Unified repeat structure
            'nesting_map': state.nesting_map  # ✅ Global authoritative mapping
        }
        
        with open(output_path, 'w') as f:
            json.dump(export_data, f, indent=2)
        
        file_size_kb = os.path.getsize(output_path) / 1024
        logging.info(f"✓ Unified state (v9 Path-Centric) exported to: {output_path}")
        logging.info(f"  - File size: {file_size_kb:.1f} KB")
        logging.info(f"  - Total paths: {len(transformed_paths)}")
        logging.info(f"  - Schema: path-centric (面-线-点 hierarchical structure)")
    
    def load_from_unified_json(self, json_path: str) -> MitoGraphState:
        """
        从 v9 unified JSON 文件加载完整的 MitoGraphState
        
        v9.1: 实现单一数据源加载
        
        Args:
            json_path: Path to final_unified_state.json (v9 format)
        
        Returns:
            MitoGraphState object with all data
        """
        import json
        
        logging.info(f"Loading unified state from v9 JSON: {json_path}")
        
        with open(json_path, 'r') as f:
            data = json.load(f)
        
        # 验证版本
        metadata = data.get('metadata', {})
        version = metadata.get('version', 'unknown')
        schema = metadata.get('schema', 'unknown')
        
        # ✨ Sprint 39 R-2 (v9.4) + Sprint 40 O-2 (v9.5): Extend
        # backward-compat list to accept the v9.5 minor revision. Older
        # consumers keep working because the new fields are additive.
        if version not in ['v9.0', 'v9.1', 'v9.2', 'v9.3', 'v9.4', 'v9.5'] or schema != 'path-centric':
            raise ValueError(f"Unsupported JSON format: version={version}, schema={schema}")
        
        logging.info(f"  ✓ Verified {version} Path-Centric format")
        
        # 创建 MitoGraphState 对象
        state = MitoGraphState()
        
        # 1. 加载 metadata
        state.metadata = metadata
        
        # 2. 加载 nodes
        state.nodes = data.get('nodes', {})
        logging.info(f"  ✓ Loaded {len(state.nodes)} nodes")
        
        # 3. 加载 repeats (v9.2+) or repeat_units (v9.0/v9.1 legacy)
        if 'repeats' in data:
            # ✨ v9.2 format: Load unified repeats structure
            repeats_data = data['repeats']
            state.repeats['atomic_units'] = repeats_data.get('atomic_units', {})
            state.repeats['block_units'] = repeats_data.get('block_units', {})
            logging.info(f"  ✓ Loaded {len(state.repeats['atomic_units'])} atomic units")
            logging.info(f"  ✓ Loaded {len(state.repeats['block_units'])} block units")
            
            # Also populate legacy fields for compatibility
            for ru_id, ru_data in state.repeats['atomic_units'].items():
                regions = []
                for copy in ru_data.get('copies', []):
                    regions.append({
                        'node': copy.get('node', ''),
                        'strand': copy.get('strand', '+'),
                        'start': copy.get('start', 0),
                        'end': copy.get('end', 0)
                    })
                state.repeat_units[ru_id] = {
                    'consensus_length': ru_data.get('consensus_length', 0),
                    'type': ru_data.get('type', 'direct'),
                    'regions': regions
                }
            
            for signature, block_data in state.repeats['block_units'].items():
                instances = []
                for copy in block_data.get('copies', []):
                    instances.append({
                        'physical_locations': copy.get('physical_segments', [])
                    })
                state.syntenic_blocks[signature] = {
                    'signature': signature,
                    'unit_ids': block_data.get('unit_ids', []),
                    'instances': instances
                }
        else:
            # Legacy v9.0/v9.1 format: Load old structure
            state.repeat_units = data.get('repeat_units', {})
            logging.info(f"  ✓ Loaded {len(state.repeat_units)} repeat units (legacy format)")
        
        # 4. 加载 paths（需要反向转换 v9 格式到内部格式）
        v9_paths = data.get('paths', {})
        state.paths = {}
        
        for path_id, v9_path in v9_paths.items():
            internal_path = self._convert_v9_to_internal_format(v9_path)
            state.paths[path_id] = internal_path
        
        logging.info(f"  ✓ Loaded {len(state.paths)} paths")
        
        # 5. 加载 nesting_map
        # ✅ FIX v9.3: Prefer loading from top-level nesting_map (v9.1+)
        # ✨ v9.20: nesting_map 是唯一的嵌套信息来源，不再从 path.nesting_context 重建
        if 'nesting_map' in data:
            state.nesting_map = data['nesting_map']
            logging.info(f"  ✓ Loaded {len(state.nesting_map)} nesting relationships from JSON")
        else:
            # v9.20: 如果没有顶层 nesting_map，初始化为空
            # 不再从 path.nesting_context 重建（该字段已移除）
            state.nesting_map = {}
            logging.info(f"  ✓ No nesting_map found in JSON, initialized empty")
        
        # Report nesting relationships count
        logging.info(f"  ✓ Total nesting relationships: {len(state.nesting_map)}")
        
        # 6. 加载 syntenic_blocks (legacy v9.0/v9.1 only, v9.2+ uses repeats.block_units)
        if 'syntenic_blocks' in data and not ('repeats' in data):
            # Legacy format: Load syntenic_blocks
            syntenic_blocks_list = data['syntenic_blocks']
            for block in syntenic_blocks_list:
                signature = block.get('signature', '')
                if signature:
                    state.syntenic_blocks[signature] = {
                        'signature': signature,
                        'unit_ids': block.get('unit_ids', []),
                        'is_auxiliary': bool(block.get('is_auxiliary', False)),
                        'instances': block.get('instances', [])
                    }
            logging.info(f"  ✓ Loaded {len(state.syntenic_blocks)} syntenic blocks from JSON (legacy format)")
        else:
            # Fallback: Aggregate from paths (v9.0 compatibility)
            # ✨ v9.10 Fix: 清空避免与 load_and_unify 阶段的数据累加
            state.syntenic_blocks = {}
            self._aggregate_syntenic_blocks(state)
            _n_syn = len(state.syntenic_blocks)
            _n_aux = sum(
                1 for b in state.syntenic_blocks.values() if b.get('is_auxiliary'))
            _n_pri = _n_syn - _n_aux
            logging.info(
                f"  ✓ Aggregated {_n_pri} primary + {_n_aux} auxiliary "
                f"syntenic block(s) from paths (total {_n_syn})")
        
        logging.info(f"\n✓ Unified state loaded from v9 JSON")
        logging.info(f"  - Nodes: {len(state.nodes)}")
        logging.info(f"  - Repeat Units: {len(state.repeat_units)}")
        logging.info(f"  - Paths: {len(state.paths)}")
        logging.info(f"  - Nesting relationships: {len(state.nesting_map)}")
        logging.info(f"  - Syntenic blocks: {len(state.syntenic_blocks)}")
        
        return state
    
    def _convert_v9_to_internal_format(self, v9_path: Dict) -> Dict:
        """
        ✨ v9.6: 将 v9 格式的 path 转换回内部格式
        
        支持v9.5+的扁平化结构（connection/structure已整合到physical_segments）
        
        Args:
            v9_path: v9 格式的 path 对象
        
        Returns:
            内部格式的 path 对象
        """
        path_id = v9_path.get('id', '')
        path_type = v9_path.get('type', 'atomic')
        
        # 提取 full_path 对象
        full_path_obj = v9_path.get('full_path')
        if isinstance(full_path_obj, dict):
            full_path_str = full_path_obj.get('string', '')
            physical_segments = full_path_obj.get('physical_segments', [])
            
            # ✨ v9.6: 从physical_segments中提取connection信息（扁平化结构）
            if physical_segments:
                first_seg = physical_segments[0]
                
                # 优先从physical_segments提取upstream/downstream
                upstream_info = first_seg.get('upstream', {})
                downstream_info = first_seg.get('downstream', {})
                
                # Fallback到旧的connection字段（兼容性）
                if not upstream_info:
                    connection = full_path_obj.get('connection', {})
                    upstream_info = connection.get('upstream', {})
                    downstream_info = connection.get('downstream', {})
            else:
                connection = full_path_obj.get('connection', {})
                upstream_info = connection.get('upstream', {})
                downstream_info = connection.get('downstream', {})
            
            # ✨ v9.6: 从physical_segments.block_id提取unit_ids（扁平化Block结构）
            structure = full_path_obj.get('structure', {})
            unit_ids = structure.get('unit_ids', [])
            node_sequence = structure.get('node_sequence', [])
            
            # v9.6: 如果structure为空，从physical_segments提取
            if not unit_ids and physical_segments:
                first_seg = physical_segments[0]
                block_id = first_seg.get('block_id', '')
                if block_id:
                    # Block Path: 从block_id解析unit_ids
                    unit_ids = [ru.strip() for ru in block_id.split('->')]
                    # 从nodes字段提取node_sequence
                    node_sequence = first_seg.get('nodes', [])
                else:
                    # Atomic Path: 从unit_id提取
                    unit_id = first_seg.get('unit_id', '')
                    if unit_id:
                        unit_ids = [unit_id]
        else:
            # Legacy format
            full_path_str = v9_path.get('full_path', '')
            connection = v9_path.get('connection', {})
            structure = v9_path.get('structure', {})
            physical_segments = v9_path.get('physical_segments', [])
            upstream_info = connection.get('upstream', {})
            downstream_info = connection.get('downstream', {})
            unit_ids = structure.get('unit_ids', [])
            node_sequence = structure.get('node_sequence', [])
        
        # 提取 validation
        validation = v9_path.get('validation', {})
        
        # 提取 recombination
        recombination = v9_path.get('recombination')
        
        # ✨ v9.20: 移除 nesting_context 字段，统一使用顶层 nesting_map
        # nesting_context = v9_path.get('nesting_context', {'is_nested': False})
        
        # 构建内部格式
        # ✨ v9.8 Fix: 保留full_path为字典对象，供GraphNormalizer使用
        full_path_obj_for_internal = v9_path.get('full_path') if isinstance(v9_path.get('full_path'), dict) else {
            'string': full_path_str,
            'physical_segments': physical_segments
        }
        
        internal_path = {
            'path_id': path_id,
            'path_type': 'syntenic_path' if path_type == 'block' else 'atomic_path',
            'upstream_node': upstream_info.get('node', ''),
            'upstream_orient': upstream_info.get('strand', '+'),
            'downstream_node': downstream_info.get('node', ''),
            'downstream_orient': downstream_info.get('strand', '+'),
            'is_validated': validation.get('is_validated', False),
            'support_count': validation.get('support_count', 0),
            'read_ids': validation.get('read_ids', []),
            'config_type': validation.get('config_type', 'original'),
            'full_path': full_path_obj_for_internal,  # ✨ v9.8: 保留为字典对象
            'unit_sequence': unit_ids,
            'source': 'v9_json',
            'type': path_type,  # ✨ v9.8: 保留原始type字段
            'validation': validation  # ✨ v9.8: 保留完整validation对象
        }
        # Q-43-3: Propagate rescue values from validation dict to top-level for
        # convenience (mirrors how _load_path_validation sets them).
        rescue_min = validation.get('rescue_window_min_support')
        rescue_max = validation.get('rescue_window_max_support')
        if rescue_min is not None:
            internal_path['rescue_window_min_support'] = rescue_min
        if rescue_max is not None:
            internal_path['rescue_window_max_support'] = rescue_max

        # ✨ Sprint 39 R-2 (v9.4): Restore Phase 6 auxiliary-block provenance.
        # Phase 8 ``run_two_level_analysis`` relies on ``path_subtype`` to
        # split primary_groups from aux_groups and on ``parent_signature``
        # to map each aux back to its parent canonical block.
        path_subtype = v9_path.get('path_subtype')
        if path_subtype:
            internal_path['path_subtype'] = path_subtype
        parent_signature = v9_path.get('parent_signature')
        if parent_signature is not None:
            internal_path['parent_signature'] = parent_signature
        # 如果是 block path，添加 block_structure
        if path_type == 'block' and len(unit_ids) > 1:
            # ✨ v9.6: 兼容新旧格式
            span_type = None
            if physical_segments:
                first_seg = physical_segments[0]
                span_type = first_seg.get('span_type')
                if not node_sequence:
                    node_sequence = first_seg.get('nodes', [])
            
            if not span_type:
                span_type = infer_span_type(node_sequence)
            
            internal_path['block_structure'] = {
                'signature': ' -> '.join(unit_ids),
                'unit_ids': unit_ids,
                'ordered_nodes': [n.rstrip('+-') for n in node_sequence],  # 去掉方向
                'span_type': span_type,
                'physical_locations': [
                    {
                        'unit_id': seg.get('unit_id') or seg.get('block_id', ''),
                        'node': seg.get('node', '').rstrip('+-') if seg.get('node') else '',
                        'strand': seg.get('node', '')[-1] if seg.get('node', '').endswith(('+', '-')) else '+',
                        'start': seg.get('start', 0),
                        'end': seg.get('end', 0)
                    }
                    for seg in physical_segments
                ]
            }
        
        # 构建 ru_copy_info
        if physical_segments:
            first_seg = physical_segments[0]
            last_seg = physical_segments[-1]
            
            # ✨ v9.6: 正确处理node字段（可能包含方向如"edge_1+"）
            first_node = first_seg.get('node', '')
            if first_node.endswith(('+', '-')):
                copy_node = first_node[:-1]
                copy_strand = first_node[-1]
            else:
                copy_node = first_node
                copy_strand = first_seg.get('strand', '+')
            
            last_node = last_seg.get('node', '')
            if last_node.endswith(('+', '-')):
                last_copy_node = last_node[:-1]
                last_copy_strand = last_node[-1]
            else:
                last_copy_node = last_node
                last_copy_strand = last_seg.get('strand', '+')
            
            ru_id = unit_ids[0] if unit_ids else first_seg.get('unit_id', '')
            
            internal_path['ru_id'] = ru_id
            internal_path['unit_id'] = ru_id
            internal_path['ru_copy_info'] = {
                'ru_id': ru_id,
                'copy_used_for_upstream': f"{copy_node}{copy_strand}",
                'copy_used_for_downstream': f"{last_copy_node}{last_copy_strand}",
                'is_swapped': validation.get('config_type') == 'swapped',
                'parental_pair': recombination.get('parental_pair') if recombination else None
            }
        
        return internal_path


# ==============================================================================
# Helper Functions
# ==============================================================================

def parse_node_orient(node_with_orient: str) -> Tuple[str, str]:
    """
    Parse node ID and orientation from combined string.
    
    Args:
        node_with_orient: String like 'edge_1+' or 'edge_4-'
    
    Returns:
        Tuple of (node_id, orient)
    
    Example:
        >>> parse_node_orient('edge_1+')
        ('edge_1', '+')
        >>> parse_node_orient('edge_4-')
        ('edge_4', '-')
    """
    if node_with_orient.endswith('+') or node_with_orient.endswith('-'):
        return node_with_orient[:-1], node_with_orient[-1]
    else:
        return node_with_orient, '+'


def combine_node_orient(node_id: str, orient: str) -> str:
    """
    Combine node ID and orientation into single string.
    
    Args:
        node_id: Node identifier (e.g., 'edge_1')
        orient: Orientation ('+' or '-')
    
    Returns:
        Combined string (e.g., 'edge_1+')
    
    Example:
        >>> combine_node_orient('edge_1', '+')
        'edge_1+'
        >>> combine_node_orient('edge_4', '-')
        'edge_4-'
    """
    return f"{node_id}{orient}"


def infer_span_type(node_sequence: List[str]) -> str:
    """
    ✨ Phase 3 Optimization: Infer span_type from node_sequence.
    
    This replaces the redundant span_type field in Path structures.
    
    Args:
        node_sequence: List of node IDs (e.g., ['edge_1'] or ['edge_6', 'edge_4', 'edge_5'])
    
    Returns:
        'single_node' if path spans 1 node, 'multi_node' if spans multiple nodes
    
    Example:
        >>> infer_span_type(['edge_1'])
        'single_node'
        >>> infer_span_type(['edge_6', 'edge_4', 'edge_5'])
        'multi_node'
    """
    return 'single_node' if len(node_sequence) == 1 else 'multi_node'
