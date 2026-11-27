#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Graph Normalizer Module - Phase 8 Step 2
Sprint 8: Graph Normalization & Rewiring

This module normalizes the assembly graph by collapsing redundant Repeat Unit (RU) copies
into a single "Representative RU" (Rep-RU) while preserving all topological connections
via physical graph rewiring (Grafting).

Core Logic:
1. Select Representative RU (Rep-RU) based on connectivity complexity.
2. Split Redundant RU (Red-RU) host nodes into Flanks and Body.
3. Rewire Red-RU Flanks to Rep-RU Entry/Exit nodes.
4. Generate normalized GFA.

Author: MitoCart Team
Date: 2026-01-26
"""

import logging
import os
import copy
from typing import Dict, List, Set, Tuple, Optional
from collections import defaultdict

class GraphNormalizer:
    """
    Phase 8 Step 2: Graph Normalization Engine
    """

    COORD_TOLERANCE = 30  # bp tolerance for matching copy coords to nesting_map entries
    SEGMENT_COORD_TOLERANCE = 2  # bp tolerance for matching segment split-point coords

    @staticmethod
    def _coord_value(x):
        """Sprint 39 R-1: Normalise ``entry`` / ``exit`` values to an int.

        Atomic RU plans carry int coordinates; Block Red-RU plans constructed
        by :meth:`_select_representative_ru_v96` carry dict structures
        ``{'node', 'strand', 'position'}``. Any code path that adds these
        coordinates to a ``set`` (e.g. Fix K's ``needed_coords``) must call
        this helper first, otherwise ``TypeError: unhashable type: 'dict'``
        surfaces whenever a grafting_plan mixes the two shapes and shares a
        node between them (observed on GP58/GP100).
        """
        if isinstance(x, dict):
            return x.get('position', -1)
        return x

    @staticmethod
    def _format_table(headers: List[str], rows: List[List[str]], col_widths: List[int] = None) -> str:
        """
        ✨ v9.24: Format data as ASCII table for clear logging.
        
        Args:
            headers: Column headers
            rows: List of row data
            col_widths: Optional column widths (auto-calculated if None)
        
        Returns:
            Formatted table string
        """
        if not col_widths:
            col_widths = [max(len(str(h)), max(len(str(r[i])) for r in rows) if rows else 0) + 2 
                         for i, h in enumerate(headers)]
        
        # Build separator line
        sep = '+' + '+'.join('-' * w for w in col_widths) + '+'
        
        # Build header
        header_line = '|' + '|'.join(f" {h:<{w-2}} " for h, w in zip(headers, col_widths)) + '|'
        
        # Build rows
        row_lines = []
        for row in rows:
            row_line = '|' + '|'.join(f" {str(r):<{w-2}} " for r, w in zip(row, col_widths)) + '|'
            row_lines.append(row_line)
        
        # Combine
        lines = [sep, header_line, sep] + row_lines + [sep]
        return '\n'.join(lines)
    
    def __init__(self, gfa_file: str, split_points_matrix: Dict, unified_state: object, min_support: int = 5):
        self.gfa_file = gfa_file
        # split_points_matrix contains 'split_points_flat', 'recombination_pairs', etc.
        self.split_points = split_points_matrix 
        self.unified_state = unified_state
        self.min_support = min_support
        
        # Internal state
        self.segments = {}   # {node_id: {'seq': str, 'len': int, 'tags': dict}}
        self.links = []      # List of link dicts
        self.node_mapping = {} # {(node_id, orient, end): new_node_id}
        
        # Will be populated by _populate_node_splits()
        self.node_splits = defaultdict(set)  # {node_id: set(coords)}

        # ✨ Sprint 39 R-7: per-split origin registry used by
        # ``_merge_trivially_connected_fragments`` to distinguish real
        # grafting/recombination anchors from opportunistic splits that
        # merely reflect Red-RU purge boundaries. Only the coordinates
        # listed here (with ``is_real_anchor=True``) are guaranteed to
        # survive the post-graft simplification pass. Key is
        # ``(node_id, forward_coord)``; value is a dict with keys
        # ``source`` (str), ``key`` (str, human-readable provenance),
        # ``is_real_anchor`` (bool).
        self._split_registry: Dict[Tuple[str, int], Dict] = {}
        
        # Cached body-range / split-segment data, built once before grafting
        self._red_ru_body_ranges: List[tuple] = []
        self._rep_ru_body_ranges: List[tuple] = []
        self._node_split_segments: Dict[str, List[tuple]] = {}
        
        # Unvalidated copies tracked by Fix I
        self._unvalidated_copies: List[Dict] = []
        
        # Skipped copies tracked by Fix J (nested child RU subsumed by parent)
        self._fix_j_skipped_copies: List[Dict] = []

    def _is_non_independent(self, copy_info: Dict, ru_id: str) -> bool:
        """Check if an RU copy overlaps/nests with another RU based on nesting_map.

        A non-independent copy shares coordinate range with a recorded
        nesting/overlap entry (within COORD_TOLERANCE bp).
        """
        nesting_map = getattr(self.unified_state, 'nesting_map', {})
        node_id = copy_info['nodes'][0]
        key = f"{ru_id}@{node_id}"
        if key not in nesting_map:
            return False
        entries = nesting_map[key]
        if not isinstance(entries, list):
            entries = [entries]
        entry_pos = copy_info.get('entry', 0)
        exit_pos = copy_info.get('exit', 0)
        tol = self.COORD_TOLERANCE
        for e in entries:
            child_range = e.get('child_range', [0, 0])
            if (abs(child_range[0] - entry_pos) <= tol
                    and abs(child_range[1] - exit_pos) <= tol):
                return True
        return False

    def _is_graft_pair_subsumed(self, rep_copy: Dict, red_copy: Dict,
                                grafting_plan: List[Dict]) -> Optional[str]:
        """Check if BOTH rep_copy and red_copy are geometrically contained
        within body ranges of an already-planned parent Atomic RU.

        For the graft to be redundant, the rep and red must each fall inside
        a body (Rep or Red) of the *same* parent Atomic plan entry.

        Returns the parent block_key if subsumed, None otherwise.
        """
        tol = self.COORD_TOLERANCE

        for plan in grafting_plan:
            if not plan.get('is_atomic', False):
                continue
            block_key = plan.get('block_key', '?')

            parent_ranges: Dict[str, List[tuple]] = {}
            for role in ('rep_ru', 'red_ru'):
                body = plan.get(role, {})
                body_node = body.get('nodes', [None])[0]
                if body_node is None:
                    continue
                body_entry = body.get('entry', 0)
                body_exit = body.get('exit', 0)
                if body_node not in parent_ranges:
                    parent_ranges[body_node] = []
                parent_ranges[body_node].append((body_entry, body_exit))

            rep_node = rep_copy['nodes'][0]
            rep_entry = rep_copy.get('entry', 0)
            rep_exit = rep_copy.get('exit', 0)
            rep_len = rep_exit - rep_entry
            rep_covered = any(
                bs - tol <= rep_entry and rep_exit <= be + tol and rep_len < (be - bs)
                for (bs, be) in parent_ranges.get(rep_node, [])
            )
            if not rep_covered:
                continue

            red_node = red_copy['nodes'][0]
            red_entry = red_copy.get('entry', 0)
            red_exit = red_copy.get('exit', 0)
            red_len = red_exit - red_entry
            red_covered = any(
                bs - tol <= red_entry and red_exit <= be + tol and red_len < (be - bs)
                for (bs, be) in parent_ranges.get(red_node, [])
            )
            if red_covered:
                return block_key

        return None

    def load_graph(self):
        """Load GFA file into internal structures"""
        logging.info(f"Loading GFA file: {self.gfa_file}")
        try:
            with open(self.gfa_file, 'r') as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith('#'):
                        continue
                    
                    fields = line.split('\t')
                    if fields[0] == 'S':
                        self._parse_segment(fields)
                    elif fields[0] == 'L':
                        self._parse_link(fields)
            
            logging.info(f"  Loaded {len(self.segments)} segments and {len(self.links)} links")
        except Exception as e:
            logging.error(f"Failed to load GFA: {e}")
            raise

    def _parse_segment(self, fields):
        if len(fields) < 2:
            logging.warning(f"S record has {len(fields)} fields (need ≥2), skipped: {fields}")
            return
        node_id = fields[1]
        seq = fields[2] if len(fields) > 2 else '*'
        tags = {}
        for tag in fields[3:]:
            if ':' in tag:
                k, v = tag.split(':', 1)
                tags[k] = v
        
        length = len(seq) if seq != '*' else 0
        if 'LN' in tags:
            try:
                length = int(tags['LN'].split(':')[-1])
            except (ValueError, IndexError):
                logging.warning(f"Cannot parse LN tag for segment '{node_id}': {tags['LN']}")
                
        self.segments[node_id] = {
            'id': node_id,
            'seq': seq,
            'length': length,
            'tags': tags
        }

    def _parse_link(self, fields):
        if len(fields) < 5:
            logging.warning(f"L record has {len(fields)} fields (need ≥5), skipped: {fields}")
            return
        link = {
            'from': fields[1],
            'from_orient': fields[2],
            'to': fields[3],
            'to_orient': fields[4],
            'cigar': fields[5] if len(fields) > 5 else '0M',
            'tags': {}
        }
        for tag in fields[6:]:
            if ':' in tag:
                k, v = tag.split(':', 1)
                link['tags'][k] = v
        self.links.append(link)

    def normalize_graph(self) -> Tuple[str, str]:
        """
        Execute the normalization workflow following the refactored architecture.
        
        Returns:
            Tuple of (normalized_gfa, normalized_with_track_gfa)
            - normalized_gfa: main graph with cleanup applied
            - normalized_with_track_gfa: full graph retaining purged copies
        """
        logging.info("Starting Graph Normalization...")
        logging.info(f"{'='*70}")
        
        # === Step 1: Populate node splits ===
        self._populate_node_splits()
        
        # === Step 2: Extract block paths ===
        # ✨ v9.6 Fix: Read from physical_segments.block_id instead of structure.unit_ids
        block_paths = []
        if hasattr(self.unified_state, 'paths'):
            for path_id, path in self.unified_state.paths.items():
                full_path_obj = path.get('full_path')
                if not isinstance(full_path_obj, dict):
                    continue
                
                # v9.6: Block判断从physical_segments读取
                segments = full_path_obj.get('physical_segments', [])
                if not segments:
                    continue
                
                seg = segments[0]
                
                # 新判断逻辑: 检查是否有block_id字段（Block Path特征）
                is_block = 'block_id' in seg
                
                # 获取support_count
                support_count = path.get('validation', {}).get('support_count', 0)
                if not support_count:
                    support_count = path.get('support_count', 0)
                
                # Q-43-3: Also accept block paths that passed window rescue
                # (Support_Count == 0 but Rescue_Window_Min_Support > 0).
                # These are blocks validated by sliding-window BLAST in Phase 7
                # but with no direct long-read spanning support.
                rescue_min = path.get('validation', {}).get('rescue_window_min_support')
                if rescue_min is None:
                    rescue_min = path.get('rescue_window_min_support')
                has_rescue = isinstance(rescue_min, (int, float)) and rescue_min > 0
                
                if is_block and (support_count > 0 or has_rescue):
                    block_paths.append(path)
        
        logging.info(f"\nExtracted {len(block_paths)} validated block paths for analysis")
        
        # === Step 3: Identify Block Groups ===
        # ✨ v9.6 Fix: Extract block groups from physical_segments.block_id
        block_groups = {}  # {signature: {'ru_ids': [...], 'copies': [...]}}
        
        for path in block_paths:
            full_path_obj = path.get('full_path', {})
            segments = full_path_obj.get('physical_segments', [])
            
            if not segments:
                continue
            
            seg = segments[0]
            if 'block_id' not in seg:
                continue
            
            # 从v9.6扁平化结构提取Block信息
            block_id = seg.get('block_id')  # "RU2 -> RU0 -> RU1"
            nodes_with_strand = seg.get('nodes', [])  # ["edge_6-", "edge_4-", "edge_5+"]
            # P-44-6a: per-RU physical coords written by data_manager, used to build
            # a coordinate-qualified node_key that distinguishes multiple copies of the
            # same Block residing on the same node at different physical positions.
            coordinates = seg.get('coordinates', [])  # [[start, end], ...] parallel to nodes
            
            # 构建signature和unit_ids
            signature = block_id
            unit_ids = [ru.strip() for ru in block_id.split('->')]
            
            # 提取纯节点名（不含方向）
            nodes = [n.rstrip('+-') for n in nodes_with_strand]
            
            if signature not in block_groups:
                block_groups[signature] = {
                    'ru_ids': unit_ids,
                    'copies': {}  # {node_key: {'nodes': [...], 'nodes_with_strand': [...], 'paths': [...]}}
                }
            
            # P-44-6b: Build a coordinate-qualified key so that two copies of the same
            # Block living on the same node (e.g. edge_1) at different physical positions
            # are NOT merged into a single copy entry.  Mirrors Atomic RU logic which
            # uses f"{node_with_strand}:{entry}-{exit_pos}" as its key.
            if coordinates and len(coordinates) == len(nodes_with_strand):
                node_key = ' -> '.join(
                    f"{n}:{c[0]}-{c[1]}"
                    for n, c in zip(nodes_with_strand, coordinates)
                )
            else:
                # Fallback for old-format paths that lack coordinate info
                node_key = ' -> '.join(nodes)
            if node_key not in block_groups[signature]['copies']:
                block_groups[signature]['copies'][node_key] = {
                    'nodes': nodes,
                    'nodes_with_strand': nodes_with_strand,
                    'coordinates': coordinates,  # P-44-6b: store for downstream use
                    'supporting_paths': [],  # Block Path IDs (保留用于向后兼容)
                    'node_path_counts': {},  # ✨ v9.11: 各节点介导的路径数
                    'total_node_paths': 0    # ✨ v9.11: 节点路径数之和
                }
            
            # ✨ v9.9/v9.10 Fix: 保留 Block Path 统计（向后兼容）
            config_type = path.get('validation', {}).get('config_type', 'original')
            path_id = path.get('id') or path.get('path_id', '')
            if path_id and config_type == 'original':
                if path_id not in block_groups[signature]['copies'][node_key]['supporting_paths']:
                    block_groups[signature]['copies'][node_key]['supporting_paths'].append(path_id)
        
        # ✨ v9.11: 计算各 Block Copy 的节点路径复杂度（各节点介导路径数之和）
        # P-44-6b: nodes list may now contain duplicate entries when a Block's RUs all
        # live on the same node (e.g. RU0 and RU1 both on edge_1).  Deduplicate before
        # counting to avoid inflating total_node_paths.
        for sig, group in block_groups.items():
            for node_key, copy_info in group['copies'].items():
                total_paths = 0
                node_details = {}
                for node_id in dict.fromkeys(copy_info['nodes']):  # order-preserving dedup
                    count, _ = self._count_node_supporting_paths(node_id)
                    node_details[node_id] = count
                    total_paths += count
                copy_info['node_path_counts'] = node_details
                copy_info['total_node_paths'] = total_paths
        
        logging.info(f"Identified {len(block_groups)} Block Groups from validated paths")
        for sig, group in block_groups.items():
            copies_info = []
            for k, v in group['copies'].items():
                total = v.get('total_node_paths', 0)
                node_details = v.get('node_path_counts', {})
                if len(node_details) > 1:
                    detail_str = ' + '.join([f"{n}({c})" for n, c in node_details.items()])
                    copies_info.append(f"{k} ({total} paths = {detail_str})")
                else:
                    copies_info.append(f"{k} ({total} paths)")
            logging.info(f"  - {sig}: {len(group['copies'])} copies ({', '.join(copies_info)})")
        
        # === Step 3.1: P-46-1 Parent-absorption filtering ===
        # When a parent block (e.g. RU5->RU6->RU7) exists in block_groups,
        # its sub-blocks (e.g. RU6->RU7, RU5->RU6) must be removed so they
        # do not generate redundant Split Plans / grafting entries that
        # conflict with the parent's body ranges.
        if len(block_groups) > 1:
            sigs_sorted = sorted(block_groups.keys(),
                                 key=lambda s: len(s.split('->')), reverse=True)
            absorbed_sigs: list = []
            for i, parent_sig in enumerate(sigs_sorted):
                parent_rus = set(block_groups[parent_sig]['ru_ids'])
                for child_sig in sigs_sorted[i + 1:]:
                    if child_sig in [a for a, _ in absorbed_sigs]:
                        continue
                    child_rus = set(block_groups[child_sig]['ru_ids'])
                    if child_rus < parent_rus:
                        absorbed_sigs.append((child_sig, parent_sig))
            if absorbed_sigs:
                for child_sig, parent_sig in absorbed_sigs:
                    del block_groups[child_sig]
                    logging.info(f"  P-46-1: Skipping sub-block [{child_sig}]: "
                                 f"absorbed by parent [{parent_sig}]")
                logging.info(f"  P-46-1: {len(absorbed_sigs)} sub-block(s) removed, "
                             f"{len(block_groups)} Block Group(s) remaining")
        
        # === Step 3.5: ✨ v9.16 Identify Atomic RU Groups with Recombination ===
        # 从 split_points_matrix 的 recombination_pairs 识别有重组关系的 Atomic RU
        # 并从 unified_state.repeats.atomic_units 获取拷贝信息
        atomic_groups = {}  # {ru_id: {'copies': {node_key: {...}}}}
        
        if self.split_points:
            recomb_pairs = self.split_points.get('recombination_pairs', [])
            atomic_units = {}
            if hasattr(self.unified_state, 'repeats') and isinstance(self.unified_state.repeats, dict):
                atomic_units = self.unified_state.repeats.get('atomic_units', {})
            
            for pair in recomb_pairs:
                ru_id = pair.get('ru_id', '')
                
                # 跳过 Block RU（已在 block_groups 中处理）
                if '->' in ru_id:
                    continue
                
                # 只处理存在重组证据的 Atomic RU
                if ru_id not in atomic_units:
                    continue
                
                # 初始化 Atomic Group
                if ru_id not in atomic_groups:
                    atomic_groups[ru_id] = {
                        'ru_ids': [ru_id],
                        'copies': {},
                        'recomb_nodes': set()  # 参与重组的节点
                    }
                
                # 记录参与重组的节点
                upstream_node = pair.get('upstream', [None, None])[0]
                downstream_node = pair.get('downstream', [None, None])[0]
                if upstream_node:
                    atomic_groups[ru_id]['recomb_nodes'].add(upstream_node.rstrip('+-'))
                if downstream_node:
                    atomic_groups[ru_id]['recomb_nodes'].add(downstream_node.rstrip('+-'))
        
            # 为每个 Atomic RU 填充拷贝信息
            for ru_id, group in atomic_groups.items():
                if ru_id not in atomic_units:
                    continue
                
                ru_info = atomic_units[ru_id]
                copies = ru_info.get('copies', [])
                
                for copy in copies:
                    node_with_strand = copy.get('node', '')
                    node_id = node_with_strand.rstrip('+-')
                    strand = '+' if node_with_strand.endswith('+') else '-'
                    
                    # Entry/Exit: always use forward coordinates (start/end)
                    entry = copy.get('start', 0)
                    exit_pos = copy.get('end', 0)
                    
                    # BUG-2 Fix: use strand + coordinates as unique key
                    # to distinguish copies at different physical positions on the same node
                    node_key = f"{node_with_strand}:{entry}-{exit_pos}"
                    if node_key not in group['copies']:
                        group['copies'][node_key] = {
                            'nodes': [node_id],
                            'nodes_with_strand': [node_with_strand],
                            'entry': entry,
                            'exit': exit_pos,
                            'supporting_paths': [],
                            'node_path_counts': {},
                            'total_node_paths': 0
                        }
                    
                    # 计算节点路径复杂度
                    count, _ = self._count_node_supporting_paths(node_id)
                    group['copies'][node_key]['node_path_counts'] = {node_id: count}
                    group['copies'][node_key]['total_node_paths'] = count
        
        if atomic_groups:
            logging.info(f"\n✨ v9.16: Identified {len(atomic_groups)} Atomic RU Groups with recombination")
            for sig, group in atomic_groups.items():
                recomb_nodes = group.get('recomb_nodes', set())
                copies_info = [f"{k} ({v.get('total_node_paths', 0)} paths)" 
                              for k, v in group['copies'].items()]
                logging.info(f"  - {sig}: {len(group['copies'])} copies ({', '.join(copies_info)})")
                logging.info(f"    Recombination nodes: {', '.join(sorted(recomb_nodes))}")
        
        # === Step 4: Select Representative RU for each Block Group ===
        grafting_plan = []
        
        for block_key, block_info in block_groups.items():
            logging.info(f"\nProcessing Block RU: {block_key}")
            logging.info(f"{'-'*60}")
            
            ru_ids = block_info.get('ru_ids', [])
            copies = block_info.get('copies', {})
            
            # ✨ v9.6 Fix: 直接从block_groups获取paths_in_group
            paths_in_group = []
            for path in block_paths:
                full_path_obj = path.get('full_path', {})
                segments = full_path_obj.get('physical_segments', [])
                if not segments:
                    continue
                
                seg = segments[0]
                if seg.get('block_id') == block_key:
                    paths_in_group.append(path)
            
            # ✨ v9.6: 使用copies信息直接选择Rep-RU
            rep_red_info = self._select_representative_ru_v96(ru_ids, copies, paths_in_group)
            
            rep_copy = rep_red_info.get('rep_copy')
            red_copies = rep_red_info.get('red_copies', [])
            
            if not rep_copy:
                logging.warning(f"  Could not select Rep-RU for {block_key}, skipping")
                continue
            
            # ✨ Fix I (Sprint 37.2): Classify copies using block-specific supporting_paths
            # Previous logic used _count_node_supporting_paths() which counts ALL validated
            # paths traversing a node. For backbone nodes (e.g. edge_1 in Japonica_Group),
            # many atomic RU paths pass through, inflating validated_count and preventing
            # correct Unvalidated Copy classification. Now we only check the block paths
            # that are specific to this Red-RU copy's role in the current Block Group.
            validated_red_copies = []
            for red_copy in red_copies:
                red_nodes = red_copy.get('nodes', [])
                if not red_nodes:
                    continue
                red_node = red_nodes[0]
                block_path_ids = red_copy.get('supporting_paths', [])
                validated_count = 0
                for pid in block_path_ids:
                    path_data = self.unified_state.paths.get(pid, {})
                    validation = path_data.get('validation', {})
                    is_val = validation.get('is_validated', False)
                    # P-44-1: rescue-passed paths (support_count==0 but window rescue PASS)
                    # have is_validated=False in path_validation_details.json. Treat them as
                    # validated so the Red-RU copy is not incorrectly skipped by Fix I.
                    if not is_val:
                        rescue_min = validation.get('rescue_window_min_support')
                        if rescue_min is None:
                            rescue_min = path_data.get('rescue_window_min_support')
                        if isinstance(rescue_min, (int, float)) and rescue_min > 0:
                            is_val = True
                    if is_val:
                        validated_count += 1
                total_count = len(block_path_ids)
                if validated_count > 0:
                    validated_red_copies.append(red_copy)
                else:
                    node_key = red_copy.get('nodes_with_strand', red_nodes)[0] if red_copy.get('nodes_with_strand') else red_node
                    logging.warning(f"  Unvalidated Copy: {node_key} ({total_count} block paths, "
                                    f"0 validated) -- skipping grafting")
                    self._unvalidated_copies.append({
                        'copy': red_copy,
                        'rep_copy': rep_copy,
                        'block_key': block_key,
                        'total_paths': total_count,
                        'total_path_ids': block_path_ids,
                        'validated_paths': 0,
                    })
            
            # ✨ v9.24: Log split plan in table format
            self._log_block_split_plan(block_key, rep_copy, validated_red_copies)
            
            # Build grafting plan (only validated Red-RUs)
            for red_copy in validated_red_copies:
                # P-44-6c: Block RU copies have already been validated through
                # Step 1 Layered Judgment (support threshold or rescue) + Fix I
                # (Unvalidated Copy filter).  Fix H's per-copy RC check uses
                # recombination_pairs that only reference the Rep-RU copy's
                # coordinates, so Red-RU copies at different physical positions
                # (e.g. edge_1 second copy at 59649) will never match any pair,
                # yielding RC=0.  Bypass Fix H entirely for Block RUs.
                is_block_ru = '->' in block_key
                if is_block_ru:
                    grafting_plan.append({
                        'red_ru': red_copy,
                        'rep_ru': rep_copy,
                        'block_key': block_key
                    })
                    continue

                # Fix H (Sprint 37.2 enhanced): Pre-check RC before entering grafting_plan
                # Only applies to Atomic RUs where recombination_pairs directly map to
                # each copy's physical coordinates.
                rc_up = self._calculate_support(red_copy, rep_copy, 'upstream', False)
                rc_down = self._calculate_support(red_copy, rep_copy, 'downstream', False)
                if (rc_up == 0 or rc_down == 0 or
                        (rc_up < self.min_support and rc_down < self.min_support)):
                    red_node_label = red_copy.get('node_key', red_copy.get('nodes', ['?'])[0])
                    logging.warning(f"  Fix H: Red-RU copy {red_node_label} excluded from "
                                    f"grafting plan (RC upstream={rc_up}, downstream={rc_down} "
                                    f"< min_support={self.min_support})")
                    continue
                grafting_plan.append({
                    'red_ru': red_copy,
                    'rep_ru': rep_copy,
                    'block_key': block_key
                })
        
        # ✨ BUG-10 Fix: Build Block Rep/Red node sets for Atomic RU selection
        block_rep_nodes = set()
        block_red_nodes = set()
        for plan in grafting_plan:
            for n in plan.get('rep_ru', {}).get('nodes', []):
                block_rep_nodes.add(n)
            for n in plan.get('red_ru', {}).get('nodes', []):
                block_red_nodes.add(n)
        
        # ✨ v9.16: Process Atomic RU Groups
        # Fix J: sort by max copy span descending so parent RUs enter grafting_plan first
        sorted_atomic_groups = sorted(
            atomic_groups.items(),
            key=lambda x: max(
                (c.get('exit', 0) - c.get('entry', 0)) for c in x[1]['copies'].values()
            ) if x[1]['copies'] else 0,
            reverse=True
        )
        for atomic_key, atomic_info in sorted_atomic_groups:
            logging.info(f"\nProcessing Atomic RU: {atomic_key}")
            logging.info(f"{'-'*60}")
            
            copies = atomic_info.get('copies', {})
            recomb_nodes = atomic_info.get('recomb_nodes', set())
            
            if len(copies) < 2:
                logging.info(f"  Only {len(copies)} copy, skipping (need at least 2 for normalization)")
                continue
            
            # ✨ BUG-6 + BUG-10 Fix: Select Rep-RU considering nesting/overlap
            # relationships AND parent Block Rep/Red copy consistency.
            # Priority: non-independent > independent (BUG-6)
            # Among non-independent: Block Rep node > neutral > Block Red node (BUG-10)
            # Final tiebreak: higher total_node_paths wins
            def _block_consistency_key(copy_info):
                node_id = copy_info['nodes'][0]
                if node_id in block_rep_nodes:
                    return 0
                if node_id in block_red_nodes:
                    return 2
                return 1
            
            sorted_copies = sorted(
                copies.items(),
                key=lambda x: (
                    0 if self._is_non_independent(x[1], atomic_key) else 1,
                    _block_consistency_key(x[1]),
                    -x[1].get('total_node_paths', 0)
                )
            )
            
            rep_node_key, rep_copy_info = sorted_copies[0]
            selection_reasons = []
            if self._is_non_independent(rep_copy_info, atomic_key):
                selection_reasons.append("non-independent")
            if rep_copy_info['nodes'][0] in block_rep_nodes:
                selection_reasons.append("on Block Rep node")
            if selection_reasons:
                logging.info(f"  Rep-RU selected by priority: {rep_node_key} "
                             f"({', '.join(selection_reasons)})")
            else:
                logging.info(f"  Rep-RU selected: {rep_node_key} "
                             f"(highest path count)")
            rep_copy = {
                'nodes': rep_copy_info['nodes'],
                'nodes_with_strand': rep_copy_info['nodes_with_strand'],
                'entry': rep_copy_info.get('entry', 0),
                'exit': rep_copy_info.get('exit', 0)
            }
            
            # ✨ v9.24: Collect Red-RU copies for table logging
            atomic_red_copies = []
            
            for node_key, copy_info in sorted_copies[1:]:
                node_id = copy_info['nodes'][0]
                if node_id not in recomb_nodes:
                    logging.info(f"  Skipping {node_key}: not involved in recombination")
                    continue
                
                # Fix I: check validated path count for Atomic RU copies
                validated_count, validated_pids = self._count_node_supporting_paths(node_id, validated_only=True)
                total_count = copy_info.get('total_node_paths', 0)
                
                red_copy = {
                    'nodes': copy_info['nodes'],
                    'nodes_with_strand': copy_info['nodes_with_strand'],
                    'entry': copy_info.get('entry', 0),
                    'exit': copy_info.get('exit', 0),
                    'node_key': node_key,
                    'path_count': total_count
                }
                
                if validated_count == 0:
                    logging.warning(f"  Unvalidated Copy (Atomic): {node_key} ({total_count} paths, "
                                    f"0 validated) -- skipping grafting")
                    self._unvalidated_copies.append({
                        'copy': red_copy,
                        'rep_copy': rep_copy,
                        'block_key': atomic_key,
                        'total_paths': total_count,
                        'total_path_ids': [],
                        'validated_paths': 0,
                        'is_atomic': True,
                    })
                    continue
                
                # Fix H (Sprint 37.2 enhanced): Pre-check RC before entering grafting_plan
                rc_up = self._calculate_support(red_copy, rep_copy, 'upstream', True)
                rc_down = self._calculate_support(red_copy, rep_copy, 'downstream', True)
                if (rc_up == 0 or rc_down == 0 or
                        (rc_up < self.min_support and rc_down < self.min_support)):
                    logging.warning(f"  Fix H: Atomic Red-RU copy {node_key} excluded from "
                                    f"grafting plan (RC upstream={rc_up}, downstream={rc_down} "
                                    f"< min_support={self.min_support})")
                    continue
                
                # Fix J (Sprint 37.4): Skip if both Rep and this Red are
                # contained within an already-planned parent Atomic RU's body
                parent_key = self._is_graft_pair_subsumed(rep_copy, red_copy, grafting_plan)
                if parent_key:
                    logging.info(f"  Fix J: Red copy {node_key} + Rep subsumed by "
                                 f"parent Atomic [{parent_key}], skipping redundant graft")
                    self._fix_j_skipped_copies.append({
                        'red_copy': red_copy,
                        'rep_copy': rep_copy,
                        'block_key': atomic_key,
                    })
                    continue
                
                grafting_plan.append({
                    'red_ru': red_copy,
                    'rep_ru': rep_copy,
                    'block_key': atomic_key,
                    'is_atomic': True
                })
                atomic_red_copies.append(red_copy)
            
            # ✨ v9.24: Log Atomic RU split plan in table format
            self._log_atomic_split_plan(atomic_key, rep_node_key, rep_copy_info, atomic_red_copies)
        
        logging.info(f"\n{'-'*60}")
        logging.info(f"Grafting plan created: {len(grafting_plan)} Red-RU(s) to graft")
        if self._unvalidated_copies:
            logging.info(f"Unvalidated copies (not grafted): {len(self._unvalidated_copies)}")
        
        # ✨ Fix I Layer 3: Remove split coordinates uniquely contributed by Unvalidated Copies
        unvalidated_nodes = set()
        for uvc in self._unvalidated_copies:
            copy = uvc['copy']
            for n in copy.get('nodes', []):
                unvalidated_nodes.add(n)
        grafted_nodes = set()
        for plan_item in grafting_plan:
            for n in plan_item.get('red_ru', {}).get('nodes', []):
                grafted_nodes.add(n)
            for n in plan_item.get('rep_ru', {}).get('nodes', []):
                grafted_nodes.add(n)
        for uv_node in unvalidated_nodes:
            if uv_node not in grafted_nodes and uv_node in self.node_splits:
                removed_coords = self.node_splits.pop(uv_node)
                logging.info(f"  Fix I: Removed split coords {sorted(removed_coords)} from "
                             f"Unvalidated Copy node {uv_node}")
        
        # Fix K (Sprint 37.5): Remove split coordinates from Fix J-skipped nested
        # child RU copies whose grafting was subsumed by a parent Atomic RU.
        # These coords would create unnecessary sub-segments inside parent body.
        #
        # Sprint 39 R-1: Block plans carry entry/exit as dict structures
        # ``{'node', 'strand', 'position'}`` while Atomic plans carry int
        # coordinates. ``_coord_value`` (staticmethod, defined above)
        # normalises both shapes before adding into ``set``-backed coord
        # collections to avoid ``TypeError: unhashable type: 'dict'`` crashes
        # when a plan mixes Block and Atomic entries (observed on GP58/GP100).
        coord_value = self._coord_value
        for skipped in self._fix_j_skipped_copies:
            for role in ('red_copy', 'rep_copy'):
                copy = skipped[role]
                for node_id in copy.get('nodes', []):
                    if node_id not in self.node_splits:
                        continue
                    entry = coord_value(copy.get('entry', 0))
                    exit_pos = coord_value(copy.get('exit', 0))
                    coords_to_remove = {entry, exit_pos}
                    needed_coords = set()
                    for plan_item in grafting_plan:
                        for r in ('rep_ru', 'red_ru'):
                            p = plan_item.get(r, {})
                            if node_id in p.get('nodes', []):
                                needed_coords.add(coord_value(p.get('entry', -1)))
                                needed_coords.add(coord_value(p.get('exit', -1)))
                    safe_to_remove = coords_to_remove - needed_coords
                    actually_removed = self.node_splits[node_id] & safe_to_remove
                    if actually_removed:
                        self.node_splits[node_id] -= actually_removed
                        logging.info(f"  Fix K: Removed split coords "
                                     f"{sorted(actually_removed)} from "
                                     f"Fix J-skipped child RU {skipped['block_key']} "
                                     f"on node {node_id}")
        
        # ✨ v9.20 + Fix G: 为 Atomic RU 和 Block Red-RU 节点添加缺失的 entry/exit 切分点
        # split_points_flat 只包含 recombination pair 中的一个坐标（通常是 downstream/exit）
        # 但 Red-RU 节点需要同时在 entry 和 exit 处切分，才能将 RU body 作为孤儿节点删除
        for plan_item in grafting_plan:
            red_ru = plan_item.get('red_ru', {})
            is_atomic = plan_item.get('is_atomic', False)
            
            red_nodes = red_ru.get('nodes', [])
            if not red_nodes:
                continue
            
            red_node = red_nodes[0]
            node_length = self.segments.get(red_node, {}).get('length', 0)
            
            if is_atomic:
                forward_entry = red_ru.get('entry', 0)
                forward_exit = red_ru.get('exit', 0)
                red_nodes_with_strand = red_ru.get('nodes_with_strand', [])
                red_strand = '+'
                if red_nodes_with_strand:
                    red_strand = '-' if red_nodes_with_strand[0].endswith('-') else '+'
                logging.debug(f"  Atomic Red-RU {red_node}{red_strand} forward entry/exit: "
                              f"{forward_entry}/{forward_exit}")
            else:
                # Fix G: Block Red-RU entry/exit are dict structures
                entry_info = red_ru.get('entry', {})
                exit_info = red_ru.get('exit', {})
                forward_entry = entry_info.get('position', 0) if isinstance(entry_info, dict) else 0
                forward_exit = exit_info.get('position', 0) if isinstance(exit_info, dict) else 0
                logging.debug(f"  Block Red-RU {red_node} forward entry/exit: "
                              f"{forward_entry}/{forward_exit}")
            
            block_key_dbg = plan_item.get('block_key', '')
            if forward_entry > 0:
                if red_node not in self.node_splits:
                    self.node_splits[red_node] = set()
                if forward_entry not in self.node_splits[red_node]:
                    self.node_splits[red_node].add(forward_entry)
                    logging.debug(f"    Added entry split: {red_node} @ {forward_entry}bp")
                self._register_split(
                    red_node, forward_entry,
                    source='red_ru_graft_entry',
                    key=f"block={block_key_dbg}",
                    is_real_anchor=True,
                )

            if forward_exit > 0 and forward_exit < node_length:
                if red_node not in self.node_splits:
                    self.node_splits[red_node] = set()
                if forward_exit not in self.node_splits[red_node]:
                    self.node_splits[red_node].add(forward_exit)
                    logging.debug(f"    Added exit split: {red_node} @ {forward_exit}bp")
                self._register_split(
                    red_node, forward_exit,
                    source='red_ru_graft_exit',
                    key=f"block={block_key_dbg}",
                    is_real_anchor=True,
                )
        
        # === Step 5: Split nodes ===
        logging.info(f"\n{'='*70}")
        logging.info("Performing Node Splitting")
        logging.info(f"{'='*70}")
        
        # ✨ v9.12 Fix: Rep-RU 节点同样需要在 Block Entry/Exit 坐标处切割
        # 收集 Rep-RU 节点信息及其 Entry/Exit 切割坐标
        rep_ru_nodes = set()
        rep_ru_split_coords = {}  # {node_id: set(coords)}
        
        # ✨ v9.16 Helper: 检查是否已存在近似坐标
        # ✨ v9.28: 增大默认容差至 5bp，容纳组装/比对的边界误差
        def has_nearby_coord(node_id: str, coord: int, tolerance: int = 5) -> bool:
            """检查 node_splits 或 rep_ru_split_coords 中是否已存在近似坐标"""
            # 检查 node_splits (来自 split_points_matrix)
            if node_id in self.node_splits:
                for existing in self.node_splits[node_id]:
                    if abs(existing - coord) <= tolerance:
                        return True
            # 检查已添加的 rep_ru_split_coords
            if node_id in rep_ru_split_coords:
                for existing in rep_ru_split_coords[node_id]:
                    if abs(existing - coord) <= tolerance:
                        return True
            return False
        
        for plan_item in grafting_plan:
            rep_copy = plan_item.get('rep_ru', {})
            rep_nodes = rep_copy.get('nodes', [])
            rep_nodes_with_strand = rep_copy.get('nodes_with_strand', [])
            block_key = plan_item.get('block_key', '')
            is_atomic = plan_item.get('is_atomic', False)
            
            rep_ru_nodes.update(rep_nodes)
            
            # ✨ v9.19: 对于 Atomic RU，直接从 rep_copy 获取 entry/exit 坐标
            if is_atomic:
                rep_node = rep_nodes[0] if rep_nodes else ''
                if rep_node:
                    # entry/exit are already forward coordinates after Sprint 11 fix
                    forward_entry = rep_copy.get('entry', 0)
                    forward_exit = rep_copy.get('exit', 0)
                    node_length = self.segments.get(rep_node, {}).get('length', 0)
                    
                    rep_strand = '+'
                    if rep_nodes_with_strand:
                        first_node = rep_nodes_with_strand[0]
                        rep_strand = '-' if first_node.endswith('-') else '+'
                    
                    # Entry 切割: 如果 > 0（不在起始边界）
                    if forward_entry > 0:
                        if has_nearby_coord(rep_node, forward_entry):
                            logging.info(f"  Atomic Rep-RU Entry split: {rep_node}{rep_strand} @ {forward_entry}bp (skipped - nearby coord exists)")
                        else:
                            if rep_node not in rep_ru_split_coords:
                                rep_ru_split_coords[rep_node] = set()
                            rep_ru_split_coords[rep_node].add(forward_entry)
                            logging.info(f"  Atomic Rep-RU Entry split: {rep_node}{rep_strand} @ {forward_entry}bp (forward coord)")
                            self._register_split(
                                rep_node, forward_entry,
                                source='rep_ru_graft_entry',
                                key=f"block={block_key}",
                                is_real_anchor=True,
                            )

                    # Exit 切割: 如果 > 0 且 < node_length（不在末端边界）
                    if forward_exit > 0 and forward_exit < node_length:
                        if has_nearby_coord(rep_node, forward_exit):
                            logging.info(f"  Atomic Rep-RU Exit split: {rep_node}{rep_strand} @ {forward_exit}bp (skipped - nearby coord exists)")
                        else:
                            if rep_node not in rep_ru_split_coords:
                                rep_ru_split_coords[rep_node] = set()
                            rep_ru_split_coords[rep_node].add(forward_exit)
                            logging.info(f"  Atomic Rep-RU Exit split: {rep_node}{rep_strand} @ {forward_exit}bp (forward coord)")
                            self._register_split(
                                rep_node, forward_exit,
                                source='rep_ru_graft_exit',
                                key=f"block={block_key}",
                                is_real_anchor=True,
                            )
            
            # ✨ v9.12: 获取 Block RU 的 Entry/Exit 切割坐标
            elif rep_nodes_with_strand and block_key:
                entry_info, exit_info = self._get_rep_ru_entry_exit_from_paths(block_key, rep_nodes_with_strand)
                
                # Entry 切割: 首个节点需在 entry_pos 处切割（如果 > 0）
                entry_node, entry_strand, entry_pos = entry_info
                if entry_node and entry_pos > 0:
                    # ✨ v9.23: 将负链坐标转换为正向坐标
                    if entry_strand == '-':
                        entry_node_length = self.segments.get(entry_node, {}).get('length', 0)
                        forward_entry_pos = entry_node_length - entry_pos
                        logging.debug(f"    Block Rep-RU Entry: {entry_node}{entry_strand} @ {entry_pos}bp -> forward: {forward_entry_pos}bp")
                    else:
                        forward_entry_pos = entry_pos
                    
                    # ✨ v9.16: 检查是否已存在近似坐标，避免重复添加
                    if has_nearby_coord(entry_node, forward_entry_pos):
                        logging.info(f"  Rep-RU Entry split: {entry_node}{entry_strand} @ {forward_entry_pos}bp (skipped - nearby coord exists)")
                    else:
                        if entry_node not in rep_ru_split_coords:
                            rep_ru_split_coords[entry_node] = set()
                        rep_ru_split_coords[entry_node].add(forward_entry_pos)
                        logging.info(f"  Rep-RU Entry split: {entry_node}{entry_strand} @ {forward_entry_pos}bp (forward coord)")
                        self._register_split(
                            entry_node, forward_entry_pos,
                            source='block_rep_ru_entry',
                            key=f"block={block_key}",
                            is_real_anchor=True,
                        )
                
                # Exit 切割: 末个节点需在 exit_pos 处切割（如果 > 0 且 < node_length）
                exit_node, exit_strand, exit_pos = exit_info
                if exit_node and exit_pos > 0:
                    exit_node_length = self.segments.get(exit_node, {}).get('length', 0)
                    
                    # ✨ v9.23: 将负链坐标转换为正向坐标
                    if exit_strand == '-':
                        forward_exit_pos = exit_node_length - exit_pos
                        logging.debug(f"    Block Rep-RU Exit: {exit_node}{exit_strand} @ {exit_pos}bp -> forward: {forward_exit_pos}bp")
                    else:
                        forward_exit_pos = exit_pos
                    
                    if forward_exit_pos < exit_node_length:
                        # ✨ v9.16: 检查是否已存在近似坐标，避免重复添加
                        if has_nearby_coord(exit_node, forward_exit_pos):
                            logging.info(f"  Rep-RU Exit split: {exit_node}{exit_strand} @ {forward_exit_pos}bp (skipped - nearby coord exists)")
                        else:
                            if exit_node not in rep_ru_split_coords:
                                rep_ru_split_coords[exit_node] = set()
                            rep_ru_split_coords[exit_node].add(forward_exit_pos)
                            logging.info(f"  Rep-RU Exit split: {exit_node}{exit_strand} @ {forward_exit_pos}bp (forward coord)")
                            self._register_split(
                                exit_node, forward_exit_pos,
                                source='block_rep_ru_exit',
                                key=f"block={block_key}",
                                is_real_anchor=True,
                            )
        
        # ✨ v9.12: 先切割 Rep-RU 节点（在 Block Entry/Exit 处）
        # ✨ v9.19 Fix: 即使坐标被跳过（因为 node_splits 中已有近似坐标），节点仍需切分
        # 合并 rep_ru_split_coords 和 node_splits 中属于 Rep-RU 节点的坐标
        rep_ru_nodes_to_split = set(rep_ru_split_coords.keys())
        for node_id in rep_ru_nodes:
            if node_id in self.node_splits and node_id not in rep_ru_nodes_to_split:
                rep_ru_nodes_to_split.add(node_id)
        
        # ✨ v9.24: Simplified logging - details shown in split plan tables
        if rep_ru_nodes_to_split:
            for node_id in rep_ru_nodes_to_split:
                if node_id in self.segments:
                    # ✨ v9.19: 合并来自 rep_ru_split_coords 和 node_splits 的坐标
                    all_coords = set()
                    if node_id in rep_ru_split_coords:
                        all_coords.update(rep_ru_split_coords[node_id])
                    if node_id in self.node_splits:
                        all_coords.update(self.node_splits[node_id])
                    
                    if all_coords:
                        strand = self._get_node_strand(node_id)
                        self._split_node(node_id, sorted(all_coords), strand)
                        # ✨ v9.13 Fix: 将 Rep-RU 切割坐标也添加到 self.node_splits
                        self.node_splits[node_id].update(all_coords)
                else:
                    logging.warning(f"  Rep-RU node {node_id} not found in segments, skipping split")
        
        # 只切分 Red-RU 节点（排除已经切割的 Rep-RU 节点）
        all_split_nodes = set(self.node_splits.keys())
        already_split = set(rep_ru_split_coords.keys())
        red_ru_nodes = all_split_nodes - rep_ru_nodes
        
        for node_id in red_ru_nodes:
            if node_id in self.segments:
                strand = self._get_node_strand(node_id)
                self._split_node(node_id, sorted(self.node_splits[node_id]), strand)
            else:
                logging.warning(f"  Node {node_id} not found in segments, skipping split")
        
        # ✨ v9.24: Summary of node splitting
        logging.info(f"\n  Split {len(rep_ru_nodes_to_split) + len(red_ru_nodes)} nodes total")
        
        # === Step 5.5: Double Strategy (disabled since Sprint 13) ===
        logging.info(f"\n{'='*70}")
        logging.info("Double Strategy: disabled (superseded by bridge architecture)")
        logging.info(f"{'='*70}")
        self._boundary_dups = {}
        
        # === Step 5.5: Build and cache body ranges / split segments ===
        self._red_ru_body_ranges = self._build_red_ru_body_ranges(grafting_plan)
        self._rep_ru_body_ranges = self._build_rep_ru_body_ranges(grafting_plan)
        self._node_split_segments = self._build_node_split_segments()
        
        # ✨ Fix G: Merge <=5bp flanks into Red-RU body
        MIN_FLANK_LENGTH = 5
        merged_body_ranges = []
        for node_id, fwd_entry, fwd_exit in self._red_ru_body_ranges:
            node_length = self.segments.get(node_id, {}).get('length', 0)
            new_entry = fwd_entry
            new_exit = fwd_exit
            if fwd_entry > 0 and fwd_entry <= MIN_FLANK_LENGTH:
                logging.info(f"  Fix G: Merging upstream flank {node_id}[0:{fwd_entry}] "
                             f"({fwd_entry}bp <= {MIN_FLANK_LENGTH}bp) into body")
                new_entry = 0
            if fwd_exit < node_length and (node_length - fwd_exit) <= MIN_FLANK_LENGTH:
                tail_len = node_length - fwd_exit
                logging.info(f"  Fix G: Merging downstream flank {node_id}[{fwd_exit}:{node_length}] "
                             f"({tail_len}bp <= {MIN_FLANK_LENGTH}bp) into body")
                new_exit = node_length
            merged_body_ranges.append((node_id, new_entry, new_exit))
        if merged_body_ranges != self._red_ru_body_ranges:
            self._red_ru_body_ranges = merged_body_ranges
            logging.info(f"  Fix G: Updated {len(merged_body_ranges)} Red-RU body range(s) after flank merge")
        
        # === Step 6: Generate grafting links ===
        logging.info(f"\n{'='*70}")
        logging.info("Generating Grafting Links")
        logging.info(f"{'='*70}")
        
        new_links = self._graft_flanks(grafting_plan)
        
        # === Step 7: Generate normalized GFA ===
        logging.info(f"\n{'='*70}")
        logging.info("Generating Normalized GFA")
        logging.info(f"{'='*70}")
        
        # ✨ v9.13: 传递 grafting_plan 以便识别和删除 Red-RU Body Segments
        normalized_gfa, normalized_with_track_gfa = self._generate_gfa_content(new_links, grafting_plan)

        # ✨ Sprint 39 R-7: collapse trivially-connected fragments that
        # were split purely for bookkeeping (e.g. Red-RU purge boundaries
        # never referenced as grafting anchors). The ``with_track``
        # variant is left untouched so downstream auditors can still
        # trace every split produced upstream.
        try:
            normalized_gfa = self._merge_trivially_connected_fragments(normalized_gfa)
        except Exception as exc:  # pragma: no cover - defensive guard
            logging.warning(
                f"  R-7 merge step skipped due to unexpected error: {exc}"
            )

        logging.info(f"\n{'='*70}")
        logging.info("Graph Normalization Complete")
        logging.info(f"{'='*70}\n")

        return normalized_gfa, normalized_with_track_gfa
    
    def _select_representative_ru_v96(self, ru_ids: List[str], copies: Dict, block_paths: List[Dict]) -> Dict:
        """
        ✨ v9.6: Select Representative RU using pre-collected copies from block_groups.
        
        Selection Hierarchy:
        1. Span Type: Multi-node > Single-node (more nodes = less splits needed)
        2. Path Count: More supporting paths = stronger evidence
        
        Args:
            ru_ids: List of RU IDs forming a block
            copies: Dict from block_groups[signature]['copies']
            block_paths: List of block paths in this group
        
        Returns:
            Dict containing 'rep_copy' and 'red_copies'
        """
        if not copies:
            logging.warning(f"  No copies found for {' -> '.join(ru_ids)}")
            return {'rep_copy': None, 'red_copies': []}
        
        # ✨ v9.24: Simplified logging - detailed info moved to table format
        
        # 转换为带排序键的列表
        copy_list = []
        for node_key, copy_info in copies.items():
            nodes = copy_info['nodes']
            nodes_with_strand = copy_info['nodes_with_strand']
            supporting_paths = copy_info['supporting_paths']
            
            # ✨ v9.11: 使用节点路径数之和作为复杂度指标
            total_node_paths = copy_info.get('total_node_paths', 0)
            node_path_counts = copy_info.get('node_path_counts', {})
            
            # 判断span_type
            is_multi_node = len(nodes) > 1
            span_type = 'multi_node' if is_multi_node else 'single_node'
            
            # 提取Entry/Exit信息
            entry_node = nodes[0]
            exit_node = nodes[-1]
            
            # 解析strand (从nodes_with_strand)
            entry_strand = nodes_with_strand[0][-1] if nodes_with_strand else '+'
            exit_strand = nodes_with_strand[-1][-1] if nodes_with_strand else '+'
            
            # P-44-6b: Use stored per-RU coordinates when available (avoids wrong-copy
            # match when the same Block appears twice on the same node at different positions).
            # Fall back to atomic_units lookup for old-format paths without coordinate info.
            copy_coords = copy_info.get('coordinates', [])
            if copy_coords:
                entry_pos = copy_coords[0][0] if copy_coords else 0
                exit_pos = copy_coords[-1][1] if copy_coords else 0
            else:
                # ✨ v9.9 Fix: 从atomic_units获取Entry/Exit真实物理坐标
                entry_pos, exit_pos = self._get_block_entry_exit_from_atomic_units(ru_ids, nodes_with_strand)
            
            copy_list.append({
                'node_key': node_key,
                'nodes': nodes,
                'nodes_with_strand': nodes_with_strand,
                'span_type': span_type,
                'is_multi_node': is_multi_node,
                'path_count': total_node_paths,
                'node_path_counts': node_path_counts,
                'supporting_paths': supporting_paths,
                'entry': {
                    'node': entry_node,
                    'strand': entry_strand,
                    'position': entry_pos
                },
                'exit': {
                    'node': exit_node,
                    'strand': exit_strand,
                    'position': exit_pos
                }
            })
        
        # 排序: multi_node优先, 然后按path_count降序
        copy_list.sort(key=lambda x: (-int(x['is_multi_node']), -x['path_count']))
        
        # 选择Rep-RU (排序后的第一个)
        rep_copy = copy_list[0]
        red_copies = copy_list[1:]
        
        # ✨ v9.24: Detailed logging moved to _log_block_split_plan
        return {'rep_copy': rep_copy, 'red_copies': red_copies}
    
    def _get_block_entry_exit_from_atomic_units(self, ru_ids: List[str], nodes_with_strand: List[str]) -> Tuple[int, int]:
        """
        ✨ v9.9: 从atomic_units获取Block的Entry和Exit真实物理坐标
        
        Entry: 首个RU在首个节点上的forward start coordinate
        Exit: 末个RU在末个节点上的forward end coordinate
        
        Args:
            ru_ids: Block中的RU ID列表，如 ["RU2", "RU0", "RU1"]
            nodes_with_strand: 节点序列（含方向），如 ["edge_6-", "edge_4-", "edge_5+"]
        
        Returns:
            Tuple[entry_pos, exit_pos] - Entry和Exit的正向坐标
        """
        entry_pos = 0
        exit_pos = 0
        
        if not ru_ids or not nodes_with_strand:
            return entry_pos, exit_pos
        
        first_ru = ru_ids[0]
        first_node = nodes_with_strand[0].rstrip('+-')
        
        last_ru = ru_ids[-1]
        last_node = nodes_with_strand[-1].rstrip('+-')
        
        if hasattr(self.unified_state, 'repeats') and self.unified_state.repeats:
            atomic_units = self.unified_state.repeats.get('atomic_units', {})
            
            if first_ru in atomic_units:
                for copy in atomic_units[first_ru].get('copies', []):
                    copy_node = copy.get('node', '').rstrip('+-')
                    if copy_node == first_node:
                        entry_pos = copy.get('start', 0)
                        break
            
            if last_ru in atomic_units:
                for copy in atomic_units[last_ru].get('copies', []):
                    copy_node = copy.get('node', '').rstrip('+-')
                    if copy_node == last_node:
                        exit_pos = copy.get('end', 0)
                        break
        
        return entry_pos, exit_pos
    
    def _log_block_split_plan(self, block_key: str, rep_copy: Dict, red_copies: List[Dict]):
        """
        ✨ v9.24: Log Block RU split plan in table format.
        """
        logging.info(f"  Rep-RU: {rep_copy['node_key']} ({rep_copy['path_count']} paths)")
        for red in red_copies:
            logging.info(f"  Red-RU: {red['node_key']} ({red['path_count']} paths)")
        
        # Build table data
        headers = ['Node', 'Type', 'Split Coords', 'Role']
        rows = []
        
        # Red-RU rows (orphan body)
        for red in red_copies:
            node_key = red['node_key']
            entry_pos = red['entry'].get('position', 0) if isinstance(red.get('entry'), dict) else 0
            exit_pos = red['exit'].get('position', 0) if isinstance(red.get('exit'), dict) else 0
            
            if entry_pos > 0 and exit_pos > 0:
                coords_str = f"[{entry_pos}, {exit_pos}]"
                role = f"Orphan: {entry_pos}-{exit_pos}"
            elif entry_pos > 0:
                coords_str = f"[{entry_pos}]"
                role = f"Entry split"
            elif exit_pos > 0:
                coords_str = f"[{exit_pos}]"
                role = f"Exit split"
            else:
                coords_str = "-"
                role = "Full span"
            
            rows.append([node_key, 'Red-RU', coords_str, role])
        
        # Rep-RU entry node
        rep_entry = rep_copy.get('entry', {})
        rep_exit = rep_copy.get('exit', {})
        rep_nodes = rep_copy.get('nodes', [])
        
        entry_node = rep_entry.get('node', rep_nodes[0] if rep_nodes else '')
        entry_strand = rep_entry.get('strand', '+')
        entry_pos = rep_entry.get('position', 0)
        exit_node = rep_exit.get('node', rep_nodes[-1] if rep_nodes else '')
        exit_strand = rep_exit.get('strand', '+')
        exit_pos = rep_exit.get('position', 0)
        
        # ✨ v9.24: Convert to forward coords for display
        entry_node_len = self.segments.get(entry_node, {}).get('length', 0)
        exit_node_len = self.segments.get(exit_node, {}).get('length', 0)
        
        if entry_strand == '-' and entry_node_len > 0 and entry_pos > 0:
            fwd_entry_pos = entry_node_len - entry_pos
        else:
            fwd_entry_pos = entry_pos
        
        if exit_strand == '-' and exit_node_len > 0 and exit_pos > 0:
            fwd_exit_pos = exit_node_len - exit_pos
        else:
            fwd_exit_pos = exit_pos
        
        # Entry node row
        if fwd_entry_pos > 0:
            rows.append([entry_node, 'Rep-RU', f"[{fwd_entry_pos}]", 'Entry'])
        else:
            rows.append([entry_node, 'Rep-RU', '-', 'Entry (boundary)'])
        
        # Exit node row (if different from entry)
        if exit_node != entry_node:
            if fwd_exit_pos > 0 and fwd_exit_pos < exit_node_len:
                rows.append([exit_node, 'Rep-RU', f"[{fwd_exit_pos}]", 'Exit'])
            else:
                rows.append([exit_node, 'Rep-RU', '-', 'Exit (boundary)'])
        
        # Log table
        table = self._format_table(headers, rows, [14, 8, 16, 22])
        logging.info(f"\n  Split Plan:\n  " + table.replace('\n', '\n  '))
    
    def _log_atomic_split_plan(self, atomic_key: str, rep_node_key: str, rep_copy_info: Dict, red_copies: List[Dict]):
        """
        ✨ v9.24: Log Atomic RU split plan in table format.
        """
        logging.info(f"  Rep-RU: {rep_node_key} ({rep_copy_info.get('total_node_paths', 0)} paths)")
        for red in red_copies:
            logging.info(f"  Red-RU: {red.get('node_key', red['nodes'][0])} ({red.get('path_count', 0)} paths)")
        
        # Build table data
        headers = ['Node', 'Type', 'Split Coords', 'Role']
        rows = []
        
        # Rep-RU row
        rep_entry = rep_copy_info.get('entry', 0)
        rep_exit = rep_copy_info.get('exit', 0)
        rep_strand = '+'
        if rep_copy_info.get('nodes_with_strand'):
            rep_strand = rep_copy_info['nodes_with_strand'][0][-1]
        
        # Convert to forward coords for display
        rep_node = rep_copy_info['nodes'][0]
        node_len = self.segments.get(rep_node, {}).get('length', 0)
        
        if rep_strand == '-' and node_len > 0:
            fwd_entry = node_len - rep_exit if rep_exit > 0 else 0
            fwd_exit = node_len - rep_entry if rep_entry > 0 else 0
        else:
            fwd_entry = rep_entry
            fwd_exit = rep_exit
        
        if fwd_entry > 0 and fwd_exit > 0:
            coords_str = f"[{fwd_entry}, {fwd_exit}]"
            rows.append([rep_node_key, 'Rep-RU', coords_str, 'Entry/Exit'])
        elif fwd_entry > 0:
            rows.append([rep_node_key, 'Rep-RU', f"[{fwd_entry}]", 'Entry'])
        elif fwd_exit > 0:
            rows.append([rep_node_key, 'Rep-RU', f"[{fwd_exit}]", 'Exit'])
        else:
            rows.append([rep_node_key, 'Rep-RU', '-', 'Full span'])
        
        # Red-RU rows
        for red in red_copies:
            red_node = red['nodes'][0]
            red_entry = red.get('entry', 0)
            red_exit = red.get('exit', 0)
            red_strand = '+'
            if red.get('nodes_with_strand'):
                red_strand = red['nodes_with_strand'][0][-1]
            
            red_node_len = self.segments.get(red_node, {}).get('length', 0)
            
            if red_strand == '-' and red_node_len > 0:
                fwd_entry = red_node_len - red_exit if red_exit > 0 else 0
                fwd_exit = red_node_len - red_entry if red_entry > 0 else 0
            else:
                fwd_entry = red_entry
                fwd_exit = red_exit
            
            if fwd_entry > 0 and fwd_exit > 0:
                coords_str = f"[{fwd_entry}, {fwd_exit}]"
                role = f"Orphan: {fwd_entry}-{fwd_exit}"
            else:
                coords_str = "-"
                role = "Full span"
            
            rows.append([red_node, 'Red-RU', coords_str, role])
        
        # Log table
        table = self._format_table(headers, rows, [14, 8, 16, 22])
        logging.info(f"\n  Split Plan:\n  " + table.replace('\n', '\n  '))
    
    def _count_node_supporting_paths(self, node_id: str, validated_only: bool = False) -> Tuple[int, List[str]]:
        """
        ✨ v9.11: 统计单个节点介导的有效原始路径数量。
        
        遍历 unified_state.paths，检查每条路径的 physical_segments 是否包含该节点，
        且满足 config_type == 'original' 且 support_count > 0。
        
        Args:
            node_id: 节点ID（不含方向后缀），如 "edge_4"
            validated_only: 若为 True，仅统计 is_validated=true 的路径
        
        Returns:
            Tuple[count, path_ids] - 有效原始路径数量和路径ID列表
        """
        count = 0
        path_ids = []
        
        if not hasattr(self.unified_state, 'paths') or not self.unified_state.paths:
            return count, path_ids
        
        for path_id, path in self.unified_state.paths.items():
            validation = path.get('validation', {})
            config_type = validation.get('config_type', 'original')
            support_count = validation.get('support_count', 0)
            
            if config_type != 'original' or support_count <= 0:
                continue
            
            if validated_only and not validation.get('is_validated', False):
                continue
            
            full_path_obj = path.get('full_path', {})
            if not isinstance(full_path_obj, dict):
                continue
            
            segments = full_path_obj.get('physical_segments', [])
            for seg in segments:
                seg_node = seg.get('node', '')
                seg_node_base = seg_node.rstrip('+-')
                
                if seg_node_base == node_id:
                    count += 1
                    path_ids.append(path_id)
                    break
        
        return count, path_ids
    
    def _get_rep_ru_entry_exit_from_paths(self, block_signature: str, rep_nodes_with_strand: List[str]) -> Tuple[Tuple[str, str, int], Tuple[str, str, int]]:
        """
        ✨ v9.12: 从 unified_state.paths 中获取 Rep-RU 的 Entry/Exit 真实坐标。
        
        解析 Block Path 的 full_path.string 中的 N_IU 和 N_ID 坐标。
        例如: "edge_6-.N_IU[2223bp]" -> (edge_6, '-', 2223)
              "edge_5+.N_ID[0bp]" -> (edge_5, '+', 0)
        
        Args:
            block_signature: Block 签名，如 "RU2 -> RU0 -> RU1"
            rep_nodes_with_strand: Rep-RU 节点序列（含方向），如 ["edge_6-", "edge_4-", "edge_5+"]
        
        Returns:
            Tuple[(entry_node, entry_strand, entry_pos), (exit_node, exit_strand, exit_pos)]
        """
        import re
        
        entry_info = ('', '+', 0)
        exit_info = ('', '+', 0)
        
        if not rep_nodes_with_strand:
            return entry_info, exit_info
        
        # 解析首个和末个节点的信息
        first_node_with_strand = rep_nodes_with_strand[0]
        last_node_with_strand = rep_nodes_with_strand[-1]
        
        first_node = first_node_with_strand.rstrip('+-')
        first_strand = first_node_with_strand[-1] if first_node_with_strand and first_node_with_strand[-1] in '+-' else '+'
        
        last_node = last_node_with_strand.rstrip('+-')
        last_strand = last_node_with_strand[-1] if last_node_with_strand and last_node_with_strand[-1] in '+-' else '+'
        
        # 遍历所有 paths 查找包含该 Block 的路径
        if not hasattr(self.unified_state, 'paths') or not self.unified_state.paths:
            return entry_info, exit_info
        
        for path_id, path in self.unified_state.paths.items():
            full_path_obj = path.get('full_path', {})
            if not isinstance(full_path_obj, dict):
                continue
            
            full_path_str = full_path_obj.get('string', '')
            if not full_path_str:
                continue
            
            # 检查是否为该 Block 的路径
            if block_signature not in full_path_str:
                continue
            
            # 检查 physical_segments 中的节点是否匹配 Rep-RU 节点
            segments = full_path_obj.get('physical_segments', [])
            for seg in segments:
                if seg.get('block_id') != block_signature:
                    continue
                
                seg_nodes = seg.get('nodes', [])
                # 检查节点是否匹配（忽略方向对比，只比较节点名）
                seg_node_bases = [n.rstrip('+-') for n in seg_nodes]
                rep_node_bases = [n.rstrip('+-') for n in rep_nodes_with_strand]
                
                if seg_node_bases != rep_node_bases:
                    continue
                
                # 找到匹配的路径，解析 N_IU 和 N_ID 坐标
                # 格式: "U(...edge_6-.N_IU[2223bp]) -> [Block] -> D(edge_5+.N_ID[0bp]...)"
                
                # 解析 Entry (N_IU) 坐标
                # 匹配格式: edge_X[+-].N_IU[数字bp]
                entry_pattern = rf'({first_node}[+-])\.N_IU\[(\d+)bp\]'
                entry_match = re.search(entry_pattern, full_path_str)
                if entry_match:
                    matched_node_with_strand = entry_match.group(1)
                    matched_strand = matched_node_with_strand[-1]
                    entry_pos = int(entry_match.group(2))
                    entry_info = (first_node, matched_strand, entry_pos)
                
                # 解析 Exit (N_ID) 坐标
                # 匹配格式: edge_X[+-].N_ID[数字bp]
                exit_pattern = rf'({last_node}[+-])\.N_ID\[(\d+)bp\]'
                exit_match = re.search(exit_pattern, full_path_str)
                if exit_match:
                    matched_node_with_strand = exit_match.group(1)
                    matched_strand = matched_node_with_strand[-1]
                    exit_pos = int(exit_match.group(2))
                    exit_info = (last_node, matched_strand, exit_pos)
                
                # 找到匹配即返回
                if entry_info[0] or exit_info[0]:
                    return entry_info, exit_info
        
        return entry_info, exit_info

    def _register_split(self, node_id: str, coord: int, *,
                        source: str, key: str,
                        is_real_anchor: bool) -> None:
        """Sprint 39 R-7: log the provenance of a node-split coordinate.

        ``_merge_trivially_connected_fragments`` consults this registry to
        decide whether two adjacent child fragments can be re-fused: it
        will only merge across splits where **no** coord in the shared
        boundary set is marked as ``is_real_anchor``. When the same
        ``(node_id, coord)`` is requested by multiple sources we keep the
        strictest (real-anchor) classification and append the provenance
        key so logs retain a complete audit trail.
        """
        registry_key = (node_id, coord)
        existing = self._split_registry.get(registry_key)
        if existing is None:
            self._split_registry[registry_key] = {
                'source': source,
                'key': key,
                'is_real_anchor': is_real_anchor,
                'history': [(source, key)],
            }
            # Sprint 42 P-42-4: emit an auditable INFO line so the Phase 8
            # log contains a complete split-registry trace for each node.
            logging.info(
                f"      [split_registry] NEW  {node_id}@{coord}  "
                f"source={source}  key={key}  real_anchor={is_real_anchor}"
            )
            return
        existing['history'].append((source, key))
        upgraded = is_real_anchor and not existing['is_real_anchor']
        if upgraded:
            existing['is_real_anchor'] = True
            existing['source'] = source
            existing['key'] = key
        # Sprint 42 P-42-4: log all subsequent registrations including upgrades.
        logging.info(
            f"      [split_registry] {'UPGRADE' if upgraded else 'DUP   '}  "
            f"{node_id}@{coord}  source={source}  key={key}  "
            f"real_anchor={is_real_anchor}  "
            f"(registry now real_anchor={existing['is_real_anchor']})"
        )

    # ------------------------------------------------------------------
    # Sprint 39 R-7: trivial-fragment merge
    # ------------------------------------------------------------------

    @staticmethod
    def _parse_fragment_id(seg_id: str):
        """Return ``(parent_node, start, end)`` for fragments named
        ``<parent>_<start>-<end>`` or ``None`` for non-fragment segments.

        Example: ``edge_3_0-3140`` → ``('edge_3', 0, 3140)``. The parent
        name is identified as the substring up to the **last** ``_`` whose
        suffix parses as ``int-int``. This tolerates parents that already
        contain underscores (e.g. ``edge_42_foo``).
        """
        idx = seg_id.rfind('_')
        while idx != -1:
            suffix = seg_id[idx + 1:]
            parts = suffix.split('-')
            if len(parts) == 2:
                try:
                    s = int(parts[0])
                    e = int(parts[1])
                    return seg_id[:idx], s, e
                except ValueError:
                    pass
            idx = seg_id.rfind('_', 0, idx)
        return None

    def _merge_trivially_connected_fragments(self, gfa_text: str) -> str:
        """Collapse adjacent fragment nodes joined by a single unique link
        whose split point is either (a) registered as a provisional
        recombination split, or (b) **unknown** yet topologically trivial.

        ✨ Sprint 40 O-5: Previously the conservative rule was "unknown
        provenance → keep" (i.e. decline to merge any split not
        registered by graft/recombination). This left residual linear
        fragmentation in GP58/GP100/GP505/w-97 where the splits came
        from pipeline side-effects rather than biological recombination
        anchors. The refined rule is tiered:

          * ``is_real_anchor == True``  → never merge (graft anchor,
            protects the biologically-meaningful cut).
          * ``is_real_anchor == False`` → eligible to merge (existing
            provisional behaviour).
          * ``registry entry absent``   → **eligible** only if the
            boundary passes the stricter topology-trivial checks below.

        In all merge-eligible cases the following topology invariants
        must still hold:
          1. Fragments share the same parent node and adjacent
             forward-coord intervals (``end_A == start_B``).
          2. Exactly one L line connects them with matching strand
             (``A + -> B +`` or ``A - -> B -``).
          3. Both fragments have degree-1 on the merging port **and**,
             for the unknown-provenance branch, no *other* L line may
             reference the boundary coord via ``id_a`` or ``id_b`` on
             the merging port. (Already enforced by the degree-1 check
             in the existing code path.)

        This is applied only to the *main* ``normalized.gfa`` output;
        the ``with_track`` variant keeps the complete split layout for
        auditability.
        """
        if not gfa_text:
            return gfa_text

        seg_lines: Dict[str, List[str]] = {}  # seg_id -> raw tokens (preserve original fields)
        seg_seq: Dict[str, str] = {}
        seg_order: List[str] = []
        link_lines: List[List[str]] = []  # list of tokens
        other_lines: List[str] = []

        for raw in gfa_text.split('\n'):
            if not raw or raw.startswith('#'):
                other_lines.append(raw)
                continue
            tok = raw.split('\t')
            if not tok:
                other_lines.append(raw)
                continue
            rec = tok[0]
            if rec == 'S':
                if len(tok) >= 3:
                    seg_id = tok[1]
                    seg_lines[seg_id] = tok
                    seg_seq[seg_id] = tok[2]
                    seg_order.append(seg_id)
                else:
                    other_lines.append(raw)
            elif rec == 'L':
                if len(tok) >= 6:
                    link_lines.append(tok)
                else:
                    other_lines.append(raw)
            else:
                other_lines.append(raw)

        # Group fragments by parent and sort by start coord.
        parent_frags: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
        for seg_id in seg_order:
            parsed = self._parse_fragment_id(seg_id)
            if parsed is None:
                continue
            parent, start, end = parsed
            parent_frags[parent].append((start, end, seg_id))
        for p in parent_frags:
            parent_frags[p].sort()

        # Index L lines by (from, from_orient) and (to, to_orient) for
        # cheap degree lookups.
        out_links: Dict[Tuple[str, str], List[int]] = defaultdict(list)
        in_links: Dict[Tuple[str, str], List[int]] = defaultdict(list)
        for li, tok in enumerate(link_lines):
            f_node, f_or, t_node, t_or = tok[1], tok[2], tok[3], tok[4]
            out_links[(f_node, f_or)].append(li)
            in_links[(t_node, t_or)].append(li)

        removed_links: Set[int] = set()
        merged_from: Dict[str, str] = {}  # old_seg_id -> surviving_seg_id
        merged_into: Dict[str, List[str]] = defaultdict(list)
        merges_applied = 0
        merges_provisional = 0
        merges_unknown = 0
        anchors_preserved = 0

        for parent, frags in parent_frags.items():
            if len(frags) < 2:
                continue
            i = 0
            while i < len(frags) - 1:
                s_a, e_a, id_a = frags[i]
                s_b, e_b, id_b = frags[i + 1]
                boundary_coord = e_a
                if boundary_coord != s_b:
                    i += 1
                    continue
                registry_entry = self._split_registry.get((parent, boundary_coord))
                # ✨ Sprint 40 O-5: tiered merge decision.
                #   - Real anchor    → preserve (biological cut).
                #   - Provisional    → merge (existing behaviour).
                #   - Unknown        → merge IFF topology-trivial
                #     (degree-1 ports + single same-strand L line,
                #     enforced by the existing invariants below).
                merge_source: Optional[str] = None
                if registry_entry is not None:
                    if registry_entry.get('is_real_anchor'):
                        anchors_preserved += 1
                        i += 1
                        continue
                    merge_source = 'provisional'
                else:
                    merge_source = 'unknown'
                # Find the unique connecting link id_a +/- -> id_b +/-.
                # Accept only same-strand continuations.
                candidate_links = []
                for li, tok in enumerate(link_lines):
                    if li in removed_links:
                        continue
                    if tok[1] == id_a and tok[3] == id_b and tok[2] == tok[4]:
                        candidate_links.append(li)
                if len(candidate_links) != 1:
                    i += 1
                    continue
                link_idx = candidate_links[0]
                link_orient = link_lines[link_idx][2]
                # Confirm the relevant ports have degree exactly 1.
                a_out = [x for x in out_links.get((id_a, link_orient), [])
                         if x not in removed_links]
                b_in = [x for x in in_links.get((id_b, link_orient), [])
                        if x not in removed_links]
                if len(a_out) != 1 or len(b_in) != 1:
                    i += 1
                    continue
                # Safe to merge: concatenate seqs, rewire links.
                merged_id = f"{parent}_{s_a}-{e_b}"
                if link_orient == '+':
                    new_seq = seg_seq[id_a] + seg_seq[id_b]
                else:
                    new_seq = seg_seq[id_b] + seg_seq[id_a]
                # Build merged S-line, inheriting DP/LB/etc. tags from id_a.
                # Both id_a and id_b originate from the same parent node, so
                # their tags are identical; skip LN (recomputed) and CO
                # (replaced with updated provenance below).
                #
                # Sprint 42 P-42-5: fall back to id_b's tags when id_a has
                # none (can happen when the first split segment is serialised
                # without optional tags due to a tag-propagation gap upstream).
                tag_donor_a = [f for f in seg_lines.get(id_a, [])[3:]
                               if not f.startswith('LN:') and not f.startswith('CO:')]
                tag_donor_b = [f for f in seg_lines.get(id_b, [])[3:]
                               if not f.startswith('LN:') and not f.startswith('CO:')]
                if not tag_donor_a and tag_donor_b:
                    logging.warning(
                        f"  [P-42-5] {id_a} has no inheritable tags; "
                        f"falling back to tags from {id_b}: {tag_donor_b}"
                    )
                    inherited_fields = tag_donor_b
                else:
                    if tag_donor_a:
                        # Merge: union of tags from both; id_a wins on conflict.
                        tag_keys_a = {f.split(':')[0] for f in tag_donor_a}
                        extra_b = [f for f in tag_donor_b
                                   if f.split(':')[0] not in tag_keys_a]
                        inherited_fields = tag_donor_a + extra_b
                    else:
                        inherited_fields = []
                        logging.warning(
                            f"  [P-42-5] Neither {id_a} nor {id_b} has "
                            f"inheritable tags; merged segment {merged_id} "
                            f"will have no DP/LB tags."
                        )
                merged_tok = ['S', merged_id, new_seq, f'LN:i:{len(new_seq)}']
                merged_tok.extend(inherited_fields)
                merged_tok.append(f'CO:Z:Split from {parent}')
                seg_lines[merged_id] = merged_tok
                seg_seq[merged_id] = new_seq
                seg_order.append(merged_id)
                removed_links.add(link_idx)
                # Rewrite every surviving L line that references id_a or id_b.
                for li, tok in enumerate(link_lines):
                    if li in removed_links:
                        continue
                    if tok[1] == id_a:
                        tok[1] = merged_id
                        out_links[(merged_id, tok[2])].append(li)
                    if tok[3] == id_b:
                        tok[3] = merged_id
                        in_links[(merged_id, tok[4])].append(li)
                    # Also rewrite id_b as 'from' (the merged outer port)
                    # and id_a as 'to' (merged inner port) to keep the
                    # new node's boundary links consistent.
                    if tok[1] == id_b:
                        tok[1] = merged_id
                        out_links[(merged_id, tok[2])].append(li)
                    if tok[3] == id_a:
                        tok[3] = merged_id
                        in_links[(merged_id, tok[4])].append(li)
                merged_from[id_a] = merged_id
                merged_from[id_b] = merged_id
                merged_into[merged_id].extend([id_a, id_b])
                merges_applied += 1
                if merge_source == 'provisional':
                    merges_provisional += 1
                else:
                    merges_unknown += 1
                    logging.info(
                        f"  R-7 merge-unknown: collapsed {id_a}+{id_b} -> {merged_id} "
                        f"(no registered anchor, topology trivial: degree-1 + "
                        f"same-strand single L line)"
                    )
                # Replace the pair with the merged fragment and re-iterate
                # from the same index to keep chaining further neighbours.
                frags[i] = (s_a, e_b, merged_id)
                del frags[i + 1]
                # Do not advance i; let the outer loop retest the new
                # frags[i] against its successor.

        if merges_applied == 0:
            logging.info(
                f"  R-7 merge: no trivially-connected fragments found "
                f"(anchors_preserved={anchors_preserved})"
            )
            return gfa_text

        logging.info(
            f"  R-7 merge: collapsed {merges_applied} fragment pair(s) "
            f"(provisional={merges_provisional}, unknown={merges_unknown}; "
            f"anchors_preserved={anchors_preserved})"
        )

        # Rebuild GFA text: emit only segments that were not merged away.
        # ✨ Sprint 40 O-5 bugfix: when merges chain (A+B -> M1, M1+C -> M2),
        # ``merged_from`` registers both ``A/B -> M1`` *and* ``M1/C -> M2``.
        # The previous formulation ``keys - values`` left the intermediate
        # ``M1`` alive because it appears in ``values``. The correct set
        # of dead segments is simply ``keys`` (every segment that was ever
        # absorbed by a merge), and the surviving segments are the transitive
        # root of ``merged_from`` (the last hop in the chain).
        merged_away = set(merged_from.keys())
        lines_out: List[str] = []
        emitted_segs: Set[str] = set()
        # Preserve original other_lines (header etc.) first.
        for line in other_lines:
            if line:
                lines_out.append(line)
        for seg_id in seg_order:
            if seg_id in merged_away:
                continue
            if seg_id in emitted_segs:
                continue
            tok = seg_lines.get(seg_id)
            if tok is None:
                continue
            lines_out.append('\t'.join(tok))
            emitted_segs.add(seg_id)
        # Emit surviving links, de-duplicated by (from,from_or,to,to_or).
        seen_link_keys: Set[Tuple[str, str, str, str]] = set()
        for li, tok in enumerate(link_lines):
            if li in removed_links:
                continue
            key = (tok[1], tok[2], tok[3], tok[4])
            if key in seen_link_keys:
                continue
            seen_link_keys.add(key)
            lines_out.append('\t'.join(tok))

        logging.info(
            f"  R-7 merge: collapsed {merges_applied} trivially-connected "
            f"fragment pair(s) across {len(merged_into)} surviving parent "
            f"chain(s); anchors_preserved={anchors_preserved}"
        )
        if merged_into:
            for merged_id, sources in merged_into.items():
                logging.info(f"    {merged_id} <= {' + '.join(sources)}")

        return '\n'.join(lines_out)

    def _cluster_merge_coords(self, coords: List[int], tolerance: int = 100) -> List[int]:
        """
        P-44-2: Cluster-Aware Merge for dense RU split coordinates.

        When multiple Atomic RU Rep/Red-RU entry/exit coordinates on the same
        node are within `tolerance` bp of each other they form an RU cluster.
        Only the cluster's minimum coordinate (entry boundary) is retained as
        the representative split point; all other intra-cluster coordinates are
        suppressed.  This eliminates tiny fragments (e.g. 7 bp) between
        adjacent RU boundaries that have no biological meaning.

        Algorithm:
          1. Sort and deduplicate coordinates.
          2. Greedily build clusters: a new cluster starts when the gap to the
             previous coordinate exceeds `tolerance`.
          3. Each multi-member cluster is collapsed to its minimum coordinate
             (first entry). All other members are suppressed.
        """
        if not coords:
            return []
        sorted_coords = sorted(set(coords))
        if len(sorted_coords) == 1:
            return sorted_coords

        clusters: List[List[int]] = []
        current_cluster: List[int] = [sorted_coords[0]]

        for c in sorted_coords[1:]:
            if c - current_cluster[-1] <= tolerance:
                current_cluster.append(c)
            else:
                clusters.append(current_cluster)
                current_cluster = [c]
        clusters.append(current_cluster)

        merged: List[int] = []
        for cl in clusters:
            if len(cl) == 1:
                merged.append(cl[0])
            else:
                # P-44-2b: Keep only the cluster minimum (entry boundary) as
                # the single representative split point.  All other coords
                # within the cluster are suppressed to avoid micro-fragments.
                merged.append(cl[0])
                suppressed = cl[1:]
                logging.info(
                    f"  [P-44-2 Cluster-Aware Merge] Suppressed {len(suppressed)} intra-cluster "
                    f"coord(s) {suppressed} (within {tolerance}bp of {cl[0]}); "
                    f"kept representative coord [{cl[0]}]"
                )
        return sorted(set(merged))

    def _populate_node_splits(self):
        """
        Populate self.node_splits from split_points_matrix.
        
        Extracts split coordinates from both upstream and downstream split_points_flat,
        organizing them by node for easy access during node splitting.

        P-44-2: After collecting all raw coordinates per node, applies
        Cluster-Aware Merge (_cluster_merge_coords) to suppress intra-cluster
        breakpoints that would otherwise produce biologically meaningless tiny
        fragments (e.g. 7 bp) from densely packed RU clusters.
        """
        if not self.split_points:
            logging.warning("  No split_points_matrix provided, skipping node splits population")
            return
        
        split_points_flat = self.split_points.get('split_points_flat', {})
        
        if not split_points_flat:
            logging.warning("  No split_points_flat found in split_points_matrix")
            return
        
        # P-44-2: Collect all raw forward coords per node first, then apply
        # Cluster-Aware Merge before registering.
        # raw_coords_per_node: {node_id: {coord: (node_with_orient, direction, original_coord)}}
        raw_node_coords: Dict[str, Dict[int, Tuple[str, str, int]]] = {}

        for direction in ['upstream', 'downstream']:
            flat_points = split_points_flat.get(direction, [])
            
            for entry in flat_points:
                if len(entry) < 2:
                    continue
                
                # entry: ['edge_1+', 210]
                node_with_orient = entry[0]
                coord = entry[1]
                
                # Extract node ID (remove orientation)
                node_id = node_with_orient[:-1] if node_with_orient and node_with_orient[-1] in '+-' else node_with_orient
                
                if node_id and coord is not None:
                    strand = node_with_orient[-1] if node_with_orient and node_with_orient[-1] in '+-' else '+'
                    if strand == '-':
                        node_length = self.segments.get(node_id, {}).get('length', 0)
                        if node_length > 0:
                            forward_coord = node_length - coord
                        else:
                            logging.warning(f"    Cannot convert coord for {node_id}: length unknown, using original {coord}")
                            forward_coord = coord
                    else:
                        forward_coord = coord
                    if node_id not in raw_node_coords:
                        raw_node_coords[node_id] = {}
                    # Keep first occurrence metadata for each unique forward coord
                    if forward_coord not in raw_node_coords[node_id]:
                        raw_node_coords[node_id][forward_coord] = (node_with_orient, direction, coord)

        total_splits = 0
        for node_id, coord_map in raw_node_coords.items():
            raw_list = sorted(coord_map.keys())
            # P-44-2: Apply Cluster-Aware Merge
            merged_list = self._cluster_merge_coords(raw_list)
            for forward_coord in merged_list:
                node_with_orient, direction, original_coord = coord_map.get(
                    forward_coord, (f"{node_id}+", 'upstream', forward_coord)
                )
                self.node_splits[node_id].add(forward_coord)
                total_splits += 1
                self._register_split(
                    node_id, forward_coord,
                    source='recombination_pair',
                    key=f"{direction}:{node_with_orient}@{original_coord}",
                    is_real_anchor=False,
                )
                logging.debug(f"    Split requested: {node_id} @ {forward_coord}bp (Source: {node_with_orient} {direction})")

        # Deduplicate counts (same node may appear in both upstream and downstream)
        unique_nodes = len(self.node_splits)
        unique_coords = sum(len(coords) for coords in self.node_splits.values())
        
        logging.debug(f"  Populated {unique_coords} split coords from recombination pairs across {unique_nodes} nodes")
    
    def _get_node_strand(self, node_id: str) -> str:
        """
        Extract strand information for a node from split_points.
        Returns '+' or '-', defaults to '+' if not found.
        """
        if not self.split_points:
            return '+'
        
        # Check in upstream and downstream split points
        for direction in ['upstream', 'downstream']:
            for entry in self.split_points.get('split_points_flat', {}).get(direction, []):
                if len(entry) >= 2:
                    node_with_orient = entry[0]
                    node = node_with_orient.rstrip('+-')
                    if node == node_id:
                        # Extract strand
                        if node_with_orient.endswith('-'):
                            return '-'
                        elif node_with_orient.endswith('+'):
                            return '+'
        
        return '+'  # Default to forward strand
    
    def _split_node(self, node_id: str, split_coords: List[int], strand: str = '+') -> List[str]:
        """
        ✨ v9.15: Split a node into segments based on split_coords.
        Updates self.segments and self.node_mapping.
        
        关键修复：坐标系统一处理
        =========================================
        split_coords 是以 **指定 strand 方向** 的坐标系给出的。
        例如：edge_6- 的切割点 2224 表示从 edge_6- 的起点数 2224bp 处切割。
        
        但是，GFA Segment 的序列存储是以正向链（+）为基准的。
        因此，当 strand == '-' 时，需要将坐标转换为正向坐标：
            forward_coord = node_length - strand_coord
        
        Segment 命名统一使用**正向坐标系**，格式为 "node_id_start-end"。
        这样可以避免坐标系混淆，并确保 node_mapping 的正确性。
        
        Args:
            node_id: Node identifier
            split_coords: List of coordinates where to split (in strand-relative coordinates)
            strand: Strand orientation ('+' or '-') that the coords are relative to
        
        Returns:
            List of segment IDs created from splitting
        """
        if node_id not in self.segments:
            logging.warning(f"  Cannot split node {node_id}: not found in segments")
            return []
        
        # Verify split_coords are sorted
        if split_coords != sorted(split_coords):
            logging.warning(f"  Split coords for {node_id} are not sorted, sorting now")
            split_coords = sorted(split_coords)
            
        original_seg = self.segments[node_id]
        seq = original_seg['seq']
        length = original_seg['length']
        
        # ✨ v9.21: 所有坐标已在 _populate_node_splits 中统一为正向坐标，无需转换
        forward_coords = split_coords
        
        # Validate coords are within bounds
        for coord in forward_coords:
            if coord < 0 or coord > length:
                logging.warning(f"  Split coord {coord} out of bounds for {node_id} (length {length})")
        
        # ✨ v9.28: Merge adjacent split coordinates that would produce segments <= MIN_SEGMENT_LENGTH (5bp)
        # to avoid biologically meaningless short fragments from assembly/alignment boundary errors.
        # Only merge INTERNAL adjacent coords; leading/trailing coords are preserved to maintain
        # correct Red-RU body boundary resolution.
        MIN_SEGMENT_LENGTH = 5
        merged_coords = []
        for coord in forward_coords:
            if merged_coords and (coord - merged_coords[-1]) <= MIN_SEGMENT_LENGTH:
                logging.info(f"  Merging nearby split coord {coord} into {merged_coords[-1]} "
                             f"(gap {coord - merged_coords[-1]}bp <= {MIN_SEGMENT_LENGTH}bp)")
            else:
                merged_coords.append(coord)
        if len(merged_coords) < len(forward_coords):
            logging.info(f"  Merged split coords: {forward_coords} -> {merged_coords} "
                         f"({len(forward_coords) - len(merged_coords)} coords removed)")
        forward_coords = merged_coords
        
        # Update node_splits to match merged coords for downstream consistency
        if node_id in self.node_splits:
            self.node_splits[node_id] = set(forward_coords)
        
        segments = []
        prev = 0
        
        # ✨ Sprint 35 Fix G: Inherit parent segment's tags (DP, etc.) to child segments
        inheritable_tags = {}
        for k, v in original_seg.get('tags', {}).items():
            if k not in ('LN', 'CO'):
                inheritable_tags[k] = v
        
        logging.info(f"  Splitting {node_id} (length {length}) at {len(forward_coords)} forward position(s): {forward_coords}")
        if inheritable_tags:
            logging.debug(f"    Inheriting tags from parent: {list(inheritable_tags.keys())}")
        else:
            # Sprint 42 P-42-5: warn explicitly when parent has no inheritable
            # tags so future runs show the upstream data-loss point in logs.
            logging.warning(
                f"  [P-42-5] Parent segment {node_id} has no inheritable tags "
                f"(available: {list(original_seg.get('tags', {}).keys())}). "
                f"Child segments will have no DP/LB tags."
            )
        
        # ✨ v9.15: Create segments with consistent naming using forward coordinates
        # Naming format: "node_id_start-end" (no strand suffix to avoid confusion)
        for i, coord in enumerate(forward_coords):
            # Segment from prev to coord (in forward strand coordinates)
            seg_len = coord - prev
            if seg_len <= 0:
                logging.warning(f"  Skipping zero-length segment at {coord}")
                continue
                
            seg_seq = seq[prev:coord] if seq != '*' else '*'
            # ✨ v9.15 Fix: Use consistent naming without strand suffix
            seg_id = f"{node_id}_{prev}-{coord}"
            
            child_tags = {'LN': f'i:{seg_len}', 'CO': f'Z:Split from {node_id}'}
            child_tags.update(inheritable_tags)
            self.segments[seg_id] = {
                'id': seg_id,
                'seq': seg_seq,
                'length': seg_len,
                'tags': child_tags
            }
            segments.append(seg_id)
            logging.debug(f"    Created {seg_id}: forward position {prev}-{coord}, length {seg_len}bp")
            prev = coord
            
        # Last segment (from last split point to end)
        seg_len = length - prev
        if seg_len > 0:
            seg_seq = seq[prev:] if seq != '*' else '*'
            seg_id = f"{node_id}_{prev}-{length}"
            
            child_tags = {'LN': f'i:{seg_len}', 'CO': f'Z:Split from {node_id}'}
            child_tags.update(inheritable_tags)
            self.segments[seg_id] = {
                'id': seg_id,
                'seq': seg_seq,
                'length': seg_len,
                'tags': child_tags
            }
            segments.append(seg_id)
            logging.debug(f"    Created {seg_id}: forward position {prev}-{length}, length {seg_len}bp")
        
        if not segments:
            logging.error(f"  Failed to create any segments for {node_id}")
            return []
        
        # ✨ v9.15: Update node mapping - segments are now in forward coordinate order
        # segments[0] = leftmost (lowest forward coord), segments[-1] = rightmost (highest forward coord)
        #
        # For Forward strand (+):
        #   - Logical start (position 0) -> segments[0] (covers forward 0-X)
        #   - Logical end (position length) -> segments[-1] (covers forward Y-length)
        #
        # For Reverse strand (-):
        #   - Logical start (reverse 0 = forward length) -> segments[-1]
        #   - Logical end (reverse length = forward 0) -> segments[0]
        self.node_mapping[(node_id, '+', 'start')] = segments[0]
        self.node_mapping[(node_id, '+', 'end')] = segments[-1]
        self.node_mapping[(node_id, '-', 'start')] = segments[-1]
        self.node_mapping[(node_id, '-', 'end')] = segments[0]
        
        logging.info(f"    Node mapping: {node_id}+ start->{segments[0]}, end->{segments[-1]}")
        logging.info(f"    Node mapping: {node_id}- start->{segments[-1]}, end->{segments[0]}")
        
        return segments

    def _resolve_split_segment(self, node_id: str, strand: str, position: int, point_type: str) -> str:
        """
        ✨ v9.16: Resolve a forward coordinate on a node to the specific split segment ID.
        
        Args:
            node_id: Node ID (e.g., 'edge_6')
            strand: Orientation ('+' or '-') — determines matching strategy:
                    + entry/exit matches segment start/end directly;
                    - entry matches segment end, - exit matches segment start
                    (because a minus-strand RU's entry is the rightmost forward coord).
            position: Forward coordinate (0-based) on the node
            point_type: 'entry' or 'exit'
            
        Returns:
            Segment ID (e.g., 'edge_6_0-912') or original node_id if not split/found
        """
        # 如果节点没有被切割，直接返回原始 node_id
        if node_id not in self.node_splits:
            return node_id
        
        # 获取节点长度
        if node_id not in self.segments:
            return node_id
        length = self.segments[node_id]['length']
        
        # ✨ v9.16: 直接从 self.segments 中查找以 node_id_ 开头的切割后 Segment
        # 这样可以避免因 node_splits 坐标与实际切割结果不一致导致的问题
        split_segments = []
        for seg_id, seg_info in self.segments.items():
            if seg_id.startswith(f"{node_id}_"):
                # 解析 Segment 的坐标范围 (格式: node_id_start-end)
                suffix = seg_id[len(node_id) + 1:]  # 去掉 "node_id_"
                if '-' in suffix:
                    try:
                        start_str, end_str = suffix.split('-')
                        start = int(start_str)
                        end = int(end_str)
                        split_segments.append((start, end, seg_id))
                    except (ValueError, TypeError):
                        continue
        
        # 如果没有找到切割后的 Segment，返回原始 node_id
        if not split_segments:
            return node_id
        
        # 按 start 坐标排序
        split_segments.sort(key=lambda x: x[0])
        
        # position is already a forward coordinate
        forward_position = position
        
        tolerance = self.SEGMENT_COORD_TOLERANCE
        
        for start, end, seg_id in split_segments:
            if point_type == 'entry':
                if strand == '+':
                    # + strand entry: 找 start 接近 forward_position
                    if abs(start - forward_position) <= tolerance:
                        return seg_id
                else:  # strand == '-'
                    # - strand entry: 在正向坐标系中找 end 接近 forward_position
                    if abs(end - forward_position) <= tolerance:
                        return seg_id
            else:  # exit
                if strand == '+':
                    # + strand exit: 找 end 接近 forward_position
                    if abs(end - forward_position) <= tolerance:
                        return seg_id
                else:  # strand == '-'
                    # - strand exit: 在正向坐标系中找 start 接近 forward_position
                    if abs(start - forward_position) <= tolerance:
                        return seg_id
        
        # 如果精确匹配失败，尝试找到包含 forward_position 的 Segment
        for start, end, seg_id in split_segments:
            if start <= forward_position < end:
                return seg_id
            # 特殊情况：forward_position 正好等于 end（边界）
            if forward_position == end and end == length:
                return seg_id
        
        # 最后的 fallback: 如果仍未找到，根据 point_type 返回第一个或最后一个 Segment
        if split_segments:
            if point_type == 'entry':
                if strand == '+':
                    return split_segments[0][2]  # 第一个 Segment
                else:
                    return split_segments[-1][2]  # 最后一个 Segment (- strand 的 entry 在右端)
            else:  # exit
                if strand == '+':
                    return split_segments[-1][2]  # 最后一个 Segment
                else:
                    return split_segments[0][2]  # 第一个 Segment (- strand 的 exit 在左端)
                    
        return node_id

    def _generate_internal_links(self, grafting_plan: List[Dict] = None) -> List[Dict]:
        """
        ✨ v9.26: 生成切割后子节点间的内部连接，跳过 Red-RU Body segment
        并添加桥接 link 保持 backbone 连续性。

        当一条 node 上存在多个分散的 Red-RU body ranges 时，逐对跳过
        body 相关 link 会导致中间的 backbone gap 段两侧都被断开（级联断链）。

        v9.26 改用 "body island" 策略：
        1. 先标记每个 segment 是否在 body 内
        2. 识别连续 body segment 形成的 "body island"
        3. 跳过 island 内部及 island 与 backbone 之间的 link
        4. 在 island 两侧的 backbone segment 之间添加桥接 link

        Args:
            grafting_plan: 嫁接计划列表，用于识别 Red-RU 节点和 Body segment

        Returns:
            List of internal link dictionaries
        """
        internal_links = []
        self._internal_links_skipped = 0

        red_ru_body_ranges = self._red_ru_body_ranges
        for node_id, fwd_entry, fwd_exit in red_ru_body_ranges:
            logging.info(f"    Red-RU Body range: {node_id}[{fwd_entry}:{fwd_exit}]")

        rep_ru_body_ranges = self._rep_ru_body_ranges
        for node_id, fwd_entry, fwd_exit in rep_ru_body_ranges:
            logging.info(f"    Rep-RU Body range (exempt): {node_id}[{fwd_entry}:{fwd_exit}]")

        node_split_segments = self._node_split_segments

        for node_id in self.node_splits.keys():
            if node_id not in node_split_segments:
                continue

            sorted_segments = sorted(node_split_segments[node_id], key=lambda x: x[0])

            in_body_flags = []
            for seg in sorted_segments:
                in_red = self._seg_in_any_red_body(seg[2], red_ru_body_ranges)
                in_rep = self._seg_in_any_rep_body(seg[2], rep_ru_body_ranges)
                if in_red and in_rep:
                    logging.info(f"    Rep-RU exempt: {seg[2]} is in Red body but also Rep-RU body, keeping on backbone")
                in_body_flags.append(in_red and not in_rep)

            # --- Identify body islands (runs of consecutive body segments) ---
            islands = []
            i = 0
            while i < len(sorted_segments):
                if in_body_flags[i]:
                    island_start = i
                    while i < len(sorted_segments) and in_body_flags[i]:
                        i += 1
                    islands.append((island_start, i - 1))
                else:
                    i += 1

            # --- Generate links ---
            for i in range(len(sorted_segments) - 1):
                from_seg = sorted_segments[i][2]
                to_seg = sorted_segments[i + 1][2]
                from_body = in_body_flags[i]
                to_body = in_body_flags[i + 1]

                # ✨ v9.29: Reverted to OR condition. v9.28 AND condition introduced
                # dead-end branches where boundary links entered body islands but
                # internal body links were still skipped, breaking main graph circularity.
                if from_body or to_body:
                    logging.info(f"    Skipping internal link (Red-RU Body range): {from_seg}+ -> {to_seg}+")
                    self._internal_links_skipped += 1
                    continue

                logging.info(f"    Internal Link: {from_seg}+ -> {to_seg}+")

                internal_links.append({
                    'from': from_seg,
                    'from_orient': '+',
                    'to': to_seg,
                    'to_orient': '+',
                    'cigar': '0M',
                    'tags': {'CO': 'Z:internal_split'}
                })

            # Sprint 15: Bridge links disabled — backbone connectivity is
            # ensured by grafting links after Sprint 14 minus-strand fix.
            if islands:
                logging.info(f"    Body islands detected: {len(islands)} (bridge links disabled)")

        return internal_links

    def _build_red_ru_body_ranges(self, grafting_plan: List[Dict]) -> List[tuple]:
        """
        Build a list of (node_id, forward_entry, forward_exit) for all Red-RU bodies.
        Shared by _generate_internal_links and _graft_flanks.
        """
        red_ru_body_ranges = []
        if not grafting_plan:
            return red_ru_body_ranges
        for plan in grafting_plan:
            red = plan.get('red_ru', {})
            red_nodes = red.get('nodes', [])
            is_atomic = plan.get('is_atomic', False)
            for node_id in red_nodes:
                if node_id not in self.segments:
                    continue
                node_length = self.segments.get(node_id, {}).get('length', 0)
                if node_length == 0:
                    continue
                # entry/exit are already forward coordinates for both
                # Atomic RU (start/end) and Block RU (from _get_block_entry_exit_from_atomic_units)
                if is_atomic:
                    forward_entry = red.get('entry', 0)
                    forward_exit = red.get('exit', 0)
                else:
                    forward_entry = red.get('entry', {}).get('position', 0)
                    forward_exit = red.get('exit', {}).get('position', 0)
                red_ru_body_ranges.append((node_id, forward_entry, forward_exit))
        return red_ru_body_ranges

    def _build_rep_ru_body_ranges(self, grafting_plan: List[Dict]) -> List[tuple]:
        """
        Build a deduplicated list of (node_id, forward_entry, forward_exit)
        for all Rep-RU bodies.  Used to exempt Rep-RU segments from being
        orphaned when they fall inside a Red-RU body range.
        """
        rep_ru_body_ranges: List[tuple] = []
        if not grafting_plan:
            return rep_ru_body_ranges
        seen: set = set()
        for plan in grafting_plan:
            rep = plan.get('rep_ru', {})
            rep_nodes = rep.get('nodes', [])
            is_atomic = plan.get('is_atomic', False)
            for node_id in rep_nodes:
                if node_id not in self.segments:
                    continue
                if is_atomic:
                    fwd_entry = rep.get('entry', 0)
                    fwd_exit = rep.get('exit', 0)
                else:
                    fwd_entry = rep.get('entry', {}).get('position', 0)
                    fwd_exit = rep.get('exit', {}).get('position', 0)
                key = (node_id, fwd_entry, fwd_exit)
                if key not in seen:
                    seen.add(key)
                    rep_ru_body_ranges.append(key)
        return rep_ru_body_ranges

    def _build_node_split_segments(self) -> Dict[str, List[tuple]]:
        """
        Build a sorted mapping of {node_id: [(start, end, seg_id), ...]} from
        the current segments. Shared by _generate_internal_links and _graft_flanks.
        """
        node_split_segments = {}
        for seg_id in self.segments:
            if '_' not in seg_id:
                continue
            parts = seg_id.rsplit('_', 1)
            if len(parts) != 2 or '-' not in parts[1]:
                continue
            try:
                start_str, end_str = parts[1].split('-')
                start, end = int(start_str), int(end_str)
                base_node = parts[0]
                if base_node not in node_split_segments:
                    node_split_segments[base_node] = []
                node_split_segments[base_node].append((start, end, seg_id))
            except (ValueError, TypeError):
                continue
        for node_id in node_split_segments:
            node_split_segments[node_id].sort(key=lambda x: x[0])
        return node_split_segments

    def _seg_in_any_red_body(self, seg_id: str, red_ru_body_ranges: List[tuple],
                              exclude_red=None) -> bool:
        """
        Check if a sub-segment falls within any Red-RU body range,
        optionally excluding the body range of a specific Red-RU (exclude_red).
        """
        if seg_id.endswith('_body'):
            return True
        
        if '_' not in seg_id:
            return False
        parts = seg_id.rsplit('_', 1)
        if len(parts) != 2 or '-' not in parts[1]:
            return False
        try:
            seg_start, seg_end = map(int, parts[1].split('-'))
        except (ValueError, TypeError):
            return False
        base_node = parts[0]
        for body_node, body_entry, body_exit in red_ru_body_ranges:
            if exclude_red and (body_node, body_entry, body_exit) == exclude_red:
                continue
            if base_node == body_node and body_entry <= seg_start and seg_end <= body_exit:
                return True
        return False

    def _seg_in_any_rep_body(self, seg_id: str, rep_ru_body_ranges: List[tuple]) -> bool:
        """
        Check if a sub-segment falls within any Rep-RU body range.
        Used to exempt Rep-RU segments from being orphaned when they
        happen to sit inside a Red-RU body range.
        """
        if '_' not in seg_id:
            return False
        parts = seg_id.rsplit('_', 1)
        if len(parts) != 2 or '-' not in parts[1]:
            return False
        try:
            seg_start, seg_end = map(int, parts[1].split('-'))
        except (ValueError, TypeError):
            return False
        base_node = parts[0]
        for body_node, body_entry, body_exit in rep_ru_body_ranges:
            if base_node == body_node and body_entry <= seg_start and seg_end <= body_exit:
                return True
        return False

    def _get_current_red_body(self, red_ru: Dict, node_id: str) -> tuple:
        """
        Get the forward body range tuple for the current Red-RU on a given node.
        Returns (node_id, forward_entry, forward_exit) so it can be used as
        exclude_red in _seg_in_any_red_body.
        """
        is_atomic = True
        red_nodes_with_strand = red_ru.get('nodes_with_strand', [])

        if isinstance(red_ru.get('entry'), dict):
            is_atomic = False

        if node_id not in self.segments:
            return None
        node_length = self.segments.get(node_id, {}).get('length', 0)
        if node_length == 0:
            return None

        # entry/exit are already forward coordinates
        if is_atomic:
            fwd_entry = red_ru.get('entry', 0)
            fwd_exit = red_ru.get('exit', 0)
        else:
            fwd_entry = red_ru.get('entry', {}).get('position', 0)
            fwd_exit = red_ru.get('exit', {}).get('position', 0)

        return (node_id, fwd_entry, fwd_exit)

    def _search_non_body_segment(self, start_seg: str, direction: str,
                                  node_id: str,
                                  node_split_segments: Dict,
                                  red_ru_body_ranges: List[tuple]) -> str:
        """
        BUG-8: Starting from start_seg, search in the given direction (upstream
        or downstream) along the sorted split segments of node_id to find the
        first segment that does NOT fall within any Red-RU body range.

        Sprint 22 fix: checks against ALL Red-RU body ranges (no exclusion),
        ensuring the returned bridge flank is a true backbone segment.

        If no non-body segment is found within the same node, performs a
        cross-node search via original GFA links to find a non-body segment
        in an adjacent node (Sprint 17 enhancement).

        Args:
            start_seg: The initial flank segment ID that is within a body
            direction: 'upstream' (search toward lower coords) or 'downstream'
                       (search toward higher coords)
            node_id: The original node being searched
            node_split_segments: {node_id: [(start, end, seg_id), ...]} sorted
            red_ru_body_ranges: List of (node_id, fwd_entry, fwd_exit)

        Returns:
            seg_id of the first non-body segment found, or None if none found
        """
        if node_id not in node_split_segments:
            return None

        sorted_segs = node_split_segments[node_id]

        start_idx = None
        for i, (s, e, sid) in enumerate(sorted_segs):
            if sid == start_seg:
                start_idx = i
                break

        if start_idx is None:
            return None

        if direction == 'upstream':
            scan_range = range(start_idx - 1, -1, -1)
        else:
            scan_range = range(start_idx + 1, len(sorted_segs))

        for idx in scan_range:
            _, _, candidate = sorted_segs[idx]
            if not self._seg_in_any_red_body(candidate, red_ru_body_ranges,
                                              exclude_red=None):
                return candidate

        # Sprint 17: Cross-node search via original GFA links
        for link in self.links:
            neighbor_node = None
            neighbor_orient = None
            if direction == 'downstream':
                if link['from'] == node_id and link['from_orient'] == '+':
                    neighbor_node = link['to']
                    neighbor_orient = link['to_orient']
                elif link['to'] == node_id and link['to_orient'] == '-':
                    neighbor_node = link['from']
                    neighbor_orient = '+' if link['from_orient'] == '-' else '-'
            else:
                if link['to'] == node_id and link['to_orient'] == '+':
                    neighbor_node = link['from']
                    neighbor_orient = link['from_orient']
                elif link['from'] == node_id and link['from_orient'] == '-':
                    neighbor_node = link['to']
                    neighbor_orient = '+' if link['to_orient'] == '-' else '-'

            if not neighbor_node:
                continue

            if neighbor_node in node_split_segments:
                neighbor_segs = node_split_segments[neighbor_node]
                if neighbor_orient == '+':
                    scan = neighbor_segs
                else:
                    scan = list(reversed(neighbor_segs))
                for _, _, candidate in scan:
                    if not self._seg_in_any_red_body(candidate, red_ru_body_ranges,
                                                      exclude_red=None):
                        logging.info(f"      Cross-node bridged: {candidate} "
                                     f"(from {node_id} to {neighbor_node})")
                        return candidate
            elif neighbor_node in self.segments:
                if not self._seg_in_any_red_body(neighbor_node, red_ru_body_ranges,
                                                  exclude_red=None):
                    logging.info(f"      Cross-node bridged: {neighbor_node} "
                                 f"(unsplit neighbor of {node_id})")
                    return neighbor_node

        return None

    def _graft_flanks(self, grafting_plan: List[Dict]) -> List[Dict]:
        """
        Generate grafting links to rewire Red-RU flanks to Rep-RU entry/exit points.
        
        For each Red-RU in the grafting plan:
        1. Identify upstream flank segment (before RU body)
        2. Identify downstream flank segment (after RU body)
        3. Create upstream graft: Red_Up_Flank -> Rep_Entry
        4. Create downstream graft: Rep_Exit -> Red_Down_Flank
        
        BUG-7 Fix: Skip grafting links whose flank segment falls within another
        Red-RU's body range (nested Red-RU scenario).
        
        BUG-8 Fix: When a flank falls within another Red-RU body, search outward
        along the split segments to find the first non-body segment, and graft to
        that segment instead, bridging over consecutive Red-RU bodies.
        
        Args:
            grafting_plan: List of dicts with 'red_ru', 'rep_ru', 'block_key'
        
        Returns:
            List of new link dictionaries to add to the graph
        """
        new_links = []
        
        red_ru_body_ranges = self._red_ru_body_ranges
        rep_ru_body_ranges = self._rep_ru_body_ranges
        node_split_segments = self._node_split_segments
        
        logging.info("\nApplying grafting plan...")
        
        for plan in grafting_plan:
            red = plan['red_ru']
            rep = plan['rep_ru']
            block_key = plan.get('block_key', '')
            is_atomic = plan.get('is_atomic', False)  # ✨ v9.16: Atomic RU 标志
            
            # ✨ P0 Fix: 从 block_key 解析 ru_ids
            ru_ids = [ru.strip() for ru in block_key.split('->')] if block_key else []
            
            logging.info(f"\n  Grafting for {'Atomic RU' if is_atomic else 'Block'}: {block_key}")
            
            # Extract Red-RU information
            red_nodes = red.get('nodes', [])
            if not red_nodes:
                logging.warning(f"  Red-RU has no nodes. Skipping grafting.")
                continue
            
            red_entry_node = red_nodes[0]
            red_exit_node = red_nodes[-1]
            
            # Atomic RU: entry/exit are forward coordinates (integers)
            if is_atomic:
                red_fwd_start = red.get('entry', 0)  # forward left (min)
                red_fwd_end = red.get('exit', 0)     # forward right (max)
                red_nodes_with_strand = red.get('nodes_with_strand', [])
                red_strand = '+'
                if red_nodes_with_strand:
                    node_with_strand = red_nodes_with_strand[0]
                    red_strand = '-' if node_with_strand.endswith('-') else '+'
                if red_strand == '-':
                    # Sprint 14: Minus strand entry is at forward right, exit at forward left
                    red_entry_info = {'position': red_fwd_end, 'strand': red_strand}
                    red_exit_info = {'position': red_fwd_start, 'strand': red_strand}
                else:
                    red_entry_info = {'position': red_fwd_start, 'strand': red_strand}
                    red_exit_info = {'position': red_fwd_end, 'strand': red_strand}
            else:
                red_entry_info = red.get('entry', {})
                red_exit_info = red.get('exit', {})
            
            # Extract Rep-RU information
            rep_entry_info = rep.get('entry', {})
            rep_exit_info = rep.get('exit', {})
            rep_nodes_with_strand = rep.get('nodes_with_strand', [])
            
            # Atomic RU: rep entry/exit are forward coordinates
            if is_atomic:
                rep_fwd_start = rep.get('entry', 0)  # forward left (min)
                rep_fwd_end = rep.get('exit', 0)     # forward right (max)
                rep_entry_node = rep.get('nodes', [])[0] if rep.get('nodes') else ''
                rep_exit_node = rep.get('nodes', [])[-1] if rep.get('nodes') else ''
                if rep_nodes_with_strand:
                    node_with_strand = rep_nodes_with_strand[0]
                    rep_entry_strand = '-' if node_with_strand.endswith('-') else '+'
                    rep_exit_strand = rep_entry_strand
                else:
                    rep_entry_strand = '+'
                    rep_exit_strand = '+'
                if rep_entry_strand == '-':
                    # Sprint 14: Minus strand entry is at forward right, exit at forward left
                    rep_entry_pos = rep_fwd_end
                    rep_exit_pos = rep_fwd_start
                else:
                    rep_entry_pos = rep_fwd_start
                    rep_exit_pos = rep_fwd_end
            else:
                # ✨ v9.12 Fix: 从 paths 中获取 Rep-RU 的真实 Entry/Exit 坐标
                rep_entry_from_paths, rep_exit_from_paths = self._get_rep_ru_entry_exit_from_paths(
                    block_key, rep_nodes_with_strand
                )
                
                # 如果从 paths 获取到了坐标，则使用它们更新 Rep-RU 信息
                # paths 中的坐标为 strand coordinates，需转为 forward coordinates
                if rep_entry_from_paths[0]:
                    rep_entry_node = rep_entry_from_paths[0]
                    rep_entry_strand = rep_entry_from_paths[1]
                    path_entry_pos = rep_entry_from_paths[2]
                    if rep_entry_strand == '-':
                        entry_node_len = self.segments.get(rep_entry_node, {}).get('length', 0)
                        rep_entry_pos = entry_node_len - path_entry_pos if entry_node_len > 0 else path_entry_pos
                    else:
                        rep_entry_pos = path_entry_pos
                else:
                    rep_entry_node = rep_entry_info.get('node', '')
                    rep_entry_strand = rep_entry_info.get('strand', '+')
                    rep_entry_pos = rep_entry_info.get('position', 0)
                
                if rep_exit_from_paths[0]:
                    rep_exit_node = rep_exit_from_paths[0]
                    rep_exit_strand = rep_exit_from_paths[1]
                    path_exit_pos = rep_exit_from_paths[2]
                    if rep_exit_strand == '-':
                        exit_node_len = self.segments.get(rep_exit_node, {}).get('length', 0)
                        rep_exit_pos = exit_node_len - path_exit_pos if exit_node_len > 0 else path_exit_pos
                    else:
                        rep_exit_pos = path_exit_pos
                else:
                    rep_exit_node = rep_exit_info.get('node', '')
                    rep_exit_strand = rep_exit_info.get('strand', '+')
                    rep_exit_pos = rep_exit_info.get('position', 0)
            
            # ✨ v9.12 Fix: Resolve Rep-RU nodes to segments if they were split
            rep_entry_node_resolved = self._resolve_split_segment(
                rep_entry_node, 
                rep_entry_strand, 
                rep_entry_pos, 
                'entry'
            )
            
            rep_exit_node_resolved = self._resolve_split_segment(
                rep_exit_node, 
                rep_exit_strand, 
                rep_exit_pos, 
                'exit'
            )
            
            logging.info(f"    Rep-RU Entry: {rep_entry_node}{rep_entry_strand} @ {rep_entry_pos}bp -> {rep_entry_node_resolved}")
            logging.info(f"    Rep-RU Exit: {rep_exit_node}{rep_exit_strand} @ {rep_exit_pos}bp -> {rep_exit_node_resolved}")
            
            # === Upstream Grafting: Red_Up_Flank -> Rep_Entry ===
            
            # Check if Red-RU entry node was split
            if red_entry_node in self.node_splits:
                ru_start = red_entry_info.get('position', 0)
                
                # ✨ v9.12 Fix: 找到 Red-RU 上游 Flank（结束于 RU 起点）
                # "Upstream Flank" ENDS at RU Start, 即 segment 结束于 ru_start
                red_strand = red_entry_info.get('strand', '+')
                upstream_seg = self._resolve_split_segment(
                    red_entry_node, 
                    red_strand, 
                    ru_start, 
                    'exit'
                )
                logging.info(f"    Red-RU Upstream flank resolved: {upstream_seg} "
                             f"(strand={red_strand}, position={ru_start})")
                
                # BUG-7/BUG-8: Check if upstream flank is within another Red-RU body
                # Sprint 13: exempt if flank is also a Rep-RU body
                current_body = self._get_current_red_body(red, red_entry_node)
                flank_in_red = self._seg_in_any_red_body(upstream_seg, red_ru_body_ranges,
                                                          exclude_red=current_body)
                flank_in_rep = self._seg_in_any_rep_body(upstream_seg, rep_ru_body_ranges)
                if flank_in_red and not flank_in_rep:
                    # BUG-8: Search outward (upstream direction) for the first
                    # non-body segment to bridge over consecutive Red-RU bodies
                    bridged_seg = self._search_non_body_segment(
                        upstream_seg, 'upstream', red_entry_node,
                        node_split_segments, red_ru_body_ranges)
                    if bridged_seg:
                        from_orient = red_strand
                        to_orient = rep_entry_strand
                        support = self._calculate_support(red, rep, 'upstream', is_atomic)
                        logging.info(f"    Upstream Graft (bridged over adjacent Red-RU body): "
                                     f"{bridged_seg}{from_orient} -> "
                                     f"{rep_entry_node_resolved}{to_orient} (RC:{support})")
                        new_links.append({
                            'from': bridged_seg,
                            'from_orient': from_orient,
                            'to': rep_entry_node_resolved,
                            'to_orient': to_orient,
                            'cigar': '0M',
                            'tags': {'RC': f'i:{max(1, support)}'}
                        })
                    else:
                        logging.info(f"    Skipping upstream graft (flank in nested Red-RU body): "
                                     f"{upstream_seg} is within another Red-RU body, "
                                     f"no non-body segment found upstream")
                else:
                    # Normal upstream graft
                    from_orient = red_strand
                    to_orient = rep_entry_strand
                    support = self._calculate_support(red, rep, 'upstream', is_atomic)
                    logging.info(f"    Upstream Graft: {upstream_seg}{from_orient} -> "
                                 f"{rep_entry_node_resolved}{to_orient} (RC:{support})")
                    new_links.append({
                        'from': upstream_seg,
                        'from_orient': from_orient,
                        'to': rep_entry_node_resolved,
                        'to_orient': to_orient,
                        'cigar': '0M',
                        'tags': {'RC': f'i:{max(1, support)}'}
                    })
            else:
                logging.warning(f"    Red-RU entry node {red_entry_node} was not split, cannot perform upstream graft")
            
            # === Downstream Grafting: Rep_Exit -> Red_Down_Flank ===
            
            # Check if Red-RU exit node was split
            if red_exit_node in self.node_splits:
                ru_end = red_exit_info.get('position', 0)
                
                # ✨ v9.2 P0 Fix: 验证Exit坐标有效性
                if ru_end == 0:
                    logging.warning(f"    Red-RU exit position is 0, attempting to extract from split_points_matrix")
                    # 从split_points_matrix重新提取正确的downstream坐标
                    ru_id_str = ' -> '.join(ru_ids)
                    if self.split_points and 'recombination_pairs' in self.split_points:
                        for pair in self.split_points['recombination_pairs']:
                            if pair.get('ru_id') == ru_id_str:
                                downstream_info = pair.get('downstream', [])
                                if len(downstream_info) >= 2:
                                    down_node_with_orient = downstream_info[0]
                                    down_pos = downstream_info[1]
                                    if down_node_with_orient.rstrip('+-') == red_exit_node:
                                        ru_end = down_pos
                                        logging.info(f"    ✓ Extracted correct exit position: {ru_end}bp")
                                break
                
                if ru_end == 0:
                    logging.warning(f"    Red-RU exit position still 0, skipping downstream graft")
                    continue
                
                # ✨ v9.12 Fix: 找到 Red-RU 下游 Flank（起始于 RU 终点）
                # "Downstream Flank" STARTS at RU End, 即 segment 起始于 ru_end
                red_down_strand = red_exit_info.get('strand', '+')
                downstream_seg = self._resolve_split_segment(
                    red_exit_node,
                    red_down_strand,
                    ru_end,
                    'entry'
                )
                logging.info(f"    Red-RU Downstream flank resolved: {downstream_seg} "
                             f"(strand={red_down_strand}, position={ru_end})")
                
                # BUG-7/BUG-8: Check if downstream flank is within another Red-RU body
                # Sprint 13: exempt if flank is also a Rep-RU body
                current_body = self._get_current_red_body(red, red_exit_node)
                flank_in_red = self._seg_in_any_red_body(downstream_seg, red_ru_body_ranges,
                                                          exclude_red=current_body)
                flank_in_rep = self._seg_in_any_rep_body(downstream_seg, rep_ru_body_ranges)
                if flank_in_red and not flank_in_rep:
                    # BUG-8: Search outward (downstream direction) for the first
                    # non-body segment to bridge over consecutive Red-RU bodies
                    bridged_seg = self._search_non_body_segment(
                        downstream_seg, 'downstream', red_exit_node,
                        node_split_segments, red_ru_body_ranges)
                    if bridged_seg:
                        from_orient = rep_exit_strand
                        to_orient = red_down_strand
                        support = self._calculate_support(red, rep, 'downstream', is_atomic)
                        logging.info(f"    Downstream Graft (bridged over adjacent Red-RU body): "
                                     f"{rep_exit_node_resolved}{from_orient} -> "
                                     f"{bridged_seg}{to_orient} (RC:{support})")
                        new_links.append({
                            'from': rep_exit_node_resolved,
                            'from_orient': from_orient,
                            'to': bridged_seg,
                            'to_orient': to_orient,
                            'cigar': '0M',
                            'tags': {'RC': f'i:{max(1, support)}'}
                        })
                    else:
                        logging.info(f"    Skipping downstream graft (flank in nested Red-RU body): "
                                     f"{downstream_seg} is within another Red-RU body, "
                                     f"no non-body segment found downstream")
                else:
                    # Normal downstream graft
                    from_orient = rep_exit_strand
                    to_orient = red_down_strand
                    support = self._calculate_support(red, rep, 'downstream', is_atomic)
                    logging.info(f"    Downstream Graft: {rep_exit_node_resolved}{from_orient} -> "
                                 f"{downstream_seg}{to_orient} (RC:{support})")
                    new_links.append({
                        'from': rep_exit_node_resolved,
                        'from_orient': from_orient,
                        'to': downstream_seg,
                        'to_orient': to_orient,
                        'cigar': '0M',
                        'tags': {'RC': f'i:{max(1, support)}'}
                    })
            elif red_entry_node != red_exit_node:
                # Direct connection if Red-RU exit node not split
                support = self._calculate_support(red, rep, 'downstream', is_atomic)
                red_down_strand = red_exit_info.get('strand', '+')
                
                logging.info(f"    Downstream Graft (direct): {rep_exit_node_resolved}{rep_exit_strand} -> {red_exit_node}{red_down_strand} (RC:{support})")
                
                new_links.append({
                    'from': rep_exit_node_resolved,
                    'from_orient': rep_exit_strand,
                    'to': red_exit_node,
                    'to_orient': red_down_strand,
                    'cigar': '0M',
                    'tags': {'RC': f'i:{max(1, support)}'}
                })
            else:
                logging.warning(f"    Red-RU exit node {red_exit_node} was not split, cannot perform downstream graft")
        
        logging.info(f"\n  Generated {len(new_links)} grafting links")
        return new_links
    
    def _calculate_support(self, red_ru: Dict, rep_ru: Dict, direction: str, is_atomic: bool = False) -> int:
        """
        Calculate Read Support (RC) for a grafting link.
        
        Sprint 35 Fix F: Two bug fixes:
          Bug 1 - For negative-strand Atomic RUs, use strand-aware entry/exit selection
                  (upstream → forward max, downstream → forward min)
          Bug 2 - For cross-node RUs, search both upstream and downstream sides of
                  recombination_pairs instead of requiring red_node == pair side node
        
        Args:
            red_ru: Red-RU information dictionary
            rep_ru: Rep-RU information dictionary
            direction: 'upstream' or 'downstream'
            is_atomic: Whether this is an Atomic RU (entry/exit are integers, not dicts)
        
        Returns:
            Integer representing the number of reads supporting this connection
        """
        # Extract node and position information (forward coordinates)
        if is_atomic:
            red_nodes = red_ru.get('nodes', [])
            red_nodes_with_strand = red_ru.get('nodes_with_strand', [])
            red_strand = '+'
            if red_nodes_with_strand:
                red_strand = '-' if red_nodes_with_strand[0].endswith('-') else '+'
            
            if direction == 'upstream':
                red_node = red_nodes[0] if red_nodes else ''
                if red_strand == '-':
                    red_pos = red_ru.get('exit', 0)
                else:
                    red_pos = red_ru.get('entry', 0)
            else:
                red_node = red_nodes[-1] if red_nodes else ''
                if red_strand == '-':
                    red_pos = red_ru.get('entry', 0)
                else:
                    red_pos = red_ru.get('exit', 0)
            logging.debug(f"    _calculate_support: Atomic RU, strand={red_strand}, "
                         f"direction={direction}, red_node={red_node}, red_pos={red_pos}")
        else:
            if direction == 'upstream':
                entry_info = red_ru.get('entry', {})
                red_node = entry_info.get('node', '') if isinstance(entry_info, dict) else ''
                red_pos = entry_info.get('position', 0) if isinstance(entry_info, dict) else 0
            else:
                exit_info = red_ru.get('exit', {})
                red_node = exit_info.get('node', '') if isinstance(exit_info, dict) else ''
                red_pos = exit_info.get('position', 0) if isinstance(exit_info, dict) else 0
        
        total_support = 0
        
        if self.split_points and 'recombination_pairs' in self.split_points:
            for pair in self.split_points['recombination_pairs']:
                upstream_info = pair.get('upstream', [])
                downstream_info = pair.get('downstream', [])
                
                if len(upstream_info) >= 2 and len(downstream_info) >= 2:
                    up_node_with_orient = upstream_info[0]
                    up_pos_strand = upstream_info[1]
                    down_node_with_orient = downstream_info[0]
                    down_pos_strand = downstream_info[1]
                    
                    up_node = up_node_with_orient.rstrip('+-')
                    down_node = down_node_with_orient.rstrip('+-')
                    
                    # Convert recombination_pairs strand coords to forward coords
                    up_strand = up_node_with_orient[-1] if up_node_with_orient[-1] in '+-' else '+'
                    if up_strand == '-':
                        up_len = self.segments.get(up_node, {}).get('length', 0)
                        up_pos_fwd = up_len - up_pos_strand if up_len > 0 else up_pos_strand
                    else:
                        up_pos_fwd = up_pos_strand
                    
                    down_strand = down_node_with_orient[-1] if down_node_with_orient[-1] in '+-' else '+'
                    if down_strand == '-':
                        down_len = self.segments.get(down_node, {}).get('length', 0)
                        down_pos_fwd = down_len - down_pos_strand if down_len > 0 else down_pos_strand
                    else:
                        down_pos_fwd = down_pos_strand
                    
                    tol = self.COORD_TOLERANCE
                    matched = False
                    
                    # Bug 2 fix: search both sides of the pair for coordinate match,
                    # not just the side matching the direction.
                    if direction == 'upstream':
                        if up_node == red_node and abs(up_pos_fwd - red_pos) <= tol:
                            matched = True
                        elif down_node == red_node and abs(down_pos_fwd - red_pos) <= tol:
                            matched = True
                    else:
                        if down_node == red_node and abs(down_pos_fwd - red_pos) <= tol:
                            matched = True
                        elif up_node == red_node and abs(up_pos_fwd - red_pos) <= tol:
                            matched = True
                    
                    if matched:
                        support = self._find_path_support(up_node_with_orient, up_pos_strand,
                                                         down_node_with_orient, down_pos_strand)
                        logging.debug(f"    _calculate_support: matched pair "
                                     f"({up_node_with_orient}:{up_pos_strand} -> "
                                     f"{down_node_with_orient}:{down_pos_strand}), "
                                     f"support={support}")
                        total_support += support
        
        if total_support == 0:
            logging.debug(f"    _calculate_support: no matching pair found for "
                         f"red_node={red_node}, red_pos={red_pos}, direction={direction}, "
                         f"returning RC=0 (no evidence)")
        
        # Sprint 37.2: Return 0 when no evidence found (previously defaulted to 1).
        # This allows Fix H to distinguish "no recombination evidence" (0) from
        # "weak evidence" (1 read). GFA output uses max(1, rc) to avoid RC:i:0.
        return total_support
    
    def _find_path_support(self, upstream_node: str, upstream_pos: int, 
                          downstream_node: str, downstream_pos: int) -> int:
        """
        Find the number of reads supporting a specific recombination event.
        
        Args:
            upstream_node: Upstream node with orientation (e.g., 'edge_1+')
            upstream_pos: Upstream position
            downstream_node: Downstream node with orientation (e.g., 'edge_5+')
            downstream_pos: Downstream position
        
        Returns:
            Number of supporting reads
        """
        if not hasattr(self.unified_state, 'paths'):
            return 0
        
        support_count = 0
        
        # Search through paths for matching swapped paths
        for path_id, path in self.unified_state.paths.items():
            if path.get('config_type') != 'swapped':
                continue
            
            ru_copy_info = path.get('ru_copy_info', {})
            parental_pair = ru_copy_info.get('parental_pair', [])
            
            # Check if this path matches the recombination event
            if len(parental_pair) >= 2:
                if (parental_pair[0] == upstream_node or parental_pair[1] == upstream_node) and \
                   (parental_pair[0] == downstream_node or parental_pair[1] == downstream_node):
                    # Add support count
                    support_count += path.get('support_count', 0)
        
        return support_count

    def _generate_gfa_content(self, new_links: List[Dict], grafting_plan: List[Dict] = None) -> Tuple[str, str]:
        """
        Generate normalized GFA content with split segments and grafted links.
        
        Returns a tuple of (cleaned_gfa, with_track_gfa):
        - cleaned_gfa: main graph with _copy and orphan segments removed
        - with_track_gfa: full graph retaining all segments for traceability
        """
        lines = ["H\tVN:Z:1.0"]
        
        # ✨ v9.15: Determine which nodes were ACTUALLY split
        # Only skip original nodes if their split segments exist
        # Naming format: "node_id_start-end" (no strand suffix)
        actually_split_nodes = set()
        for node_id in self.node_splits.keys():
            # Check if any segment with this node_id prefix exists (v9.15 naming: node_id_start-end)
            has_split_segments = any(seg_id.startswith(f"{node_id}_") 
                                    for seg_id in self.segments.keys())
            if has_split_segments:
                actually_split_nodes.add(node_id)
        
        # === 1. Output Segments ===
        # Skip original nodes that were split (replaced by split segment versions)
        # All other segments (including split segments and body segments) are output
        
        # ✨ Fix I: Build set of unvalidated copy node IDs for CO tag annotation
        unvalidated_node_annotations = {}
        for uvc in self._unvalidated_copies:
            copy = uvc['copy']
            block_key = uvc.get('block_key', '')
            for n in copy.get('nodes', []):
                unvalidated_node_annotations[n] = f"unvalidated_repeat_copy;block={block_key}"
        
        all_segments = sorted(self.segments.items(), key=lambda x: x[0])
        segment_count = 0
        
        for node_id, seg in all_segments:
            if node_id in actually_split_nodes:
                logging.debug(f"  Skipping original node {node_id} (was split)")
                continue
            
            line = f"S\t{seg['id']}\t{seg['seq']}"
            if seg.get('length'):
                line += f"\tLN:i:{seg['length']}"
            seg_tags = seg.get('tags', {})
            for k, v in seg_tags.items():
                if k != 'LN':
                    line += f"\t{k}:{v}"
            # Fix I: Annotate unvalidated copy nodes
            if node_id in unvalidated_node_annotations:
                line += f"\tCO:Z:{unvalidated_node_annotations[node_id]}"
            # Sprint 42 P-42-5: warn when a split fragment has no DP tag so
            # the upstream propagation gap is visible in the Phase 8 log.
            is_fragment = '_' in node_id and '-' in node_id.split('_')[-1]
            if is_fragment and 'DP' not in seg_tags:
                logging.warning(
                    f"  [P-42-5] Split segment {node_id} has no DP tag "
                    f"(parent tags may not have been inherited correctly). "
                    f"Available tags: {list(seg_tags.keys())}"
                )
            lines.append(line)
            segment_count += 1
        
        # === 2. Process and Deduplicate Links ===
        # Use a dictionary to track unique links and handle deduplication
        final_links = {}  # Key: (from, from_orient, to, to_orient) -> link_dict
        
        # Process original links with node mapping
        for link in self.links:
            u = link['from']
            u_or = link['from_orient']
            v = link['to']
            v_or = link['to_orient']
            
            # Map to new segment IDs if nodes were split
            # Connect from END of u to START of v
            u_new = self.node_mapping.get((u, u_or, 'end'), u)
            v_new = self.node_mapping.get((v, v_or, 'start'), v)
            
            link_key = (u_new, u_or, v_new, v_or)
            
            # Extract RC value for comparison
            rc_tag = link.get('tags', {}).get('RC', 'i:0')
            rc_val = int(rc_tag.split(':')[-1]) if ':' in str(rc_tag) else 0
            
            # Add or update link
            if link_key not in final_links or rc_val > final_links[link_key]['rc_value']:
                final_links[link_key] = {
                    'from': u_new,
                    'from_orient': u_or,
                    'to': v_new,
                    'to_orient': v_or,
                    'cigar': link.get('cigar', '0M'),
                    'tags': link.get('tags', {}).copy(),
                    'source': 'original',
                    'rc_value': rc_val
                }
        
        
        # ✨ v9.13: Generate internal links for split nodes (skip Red-RU nodes)
        logging.info(f"\nGenerating internal links for split nodes...")
        internal_links = self._generate_internal_links(grafting_plan)
        
        # Process internal links first
        internal_count = 0
        for link in internal_links:
            link_key = (link['from'], link['from_orient'], link['to'], link['to_orient'])
            
            # Internal links don't have RC, use 0
            rc_val = 0
            
            # Add link if not exists
            if link_key not in final_links:
                final_links[link_key] = {
                    'from': link['from'],
                    'from_orient': link['from_orient'],
                    'to': link['to'],
                    'to_orient': link['to_orient'],
                    'cigar': link.get('cigar', '0M'),
                    'tags': link.get('tags', {}).copy(),
                    'source': 'internal',
                    'rc_value': rc_val
                }
                internal_count += 1
        
        logging.info(f"  Added {internal_count} internal links for split nodes")
        
        # Process new grafting links
        grafting_count = 0
        rc_dedup_count = 0
        
        def _flip_orient(o):
            return '-' if o == '+' else '+'
        
        for link in new_links:
            link_key = (link['from'], link['from_orient'], link['to'], link['to_orient'])
            
            # Extract RC value
            rc_tag = link.get('tags', {}).get('RC', 'i:0')
            rc_val = int(rc_tag.split(':')[-1]) if ':' in str(rc_tag) else 0
            
            # Sprint 35 Fix D: check reverse-complement equivalent edge.
            # In a bidirected graph, L A + B + implicitly represents B- -> A-.
            # So (A,+,B,+) and (B,-,A,-) are the same physical connection.
            rc_key = (link['to'], _flip_orient(link['to_orient']),
                      link['from'], _flip_orient(link['from_orient']))
            
            # Decide which key to use: if the RC equivalent already exists,
            # keep whichever has the higher RC value.
            if rc_key in final_links:
                existing_rc = final_links[rc_key]['rc_value']
                if rc_val > existing_rc:
                    del final_links[rc_key]
                    rc_dedup_count += 1
                    logging.debug(f"    Grafting dedup: replacing RC-equiv edge "
                                 f"{rc_key} (RC:{existing_rc}) with {link_key} (RC:{rc_val})")
                else:
                    rc_dedup_count += 1
                    logging.debug(f"    Grafting dedup: skipping RC-equiv edge "
                                 f"{link_key} (RC:{rc_val}), keeping {rc_key} (RC:{existing_rc})")
                    continue
            
            # Add or update link (keep higher RC)
            if link_key not in final_links or rc_val > final_links[link_key]['rc_value']:
                final_links[link_key] = {
                    'from': link['from'],
                    'from_orient': link['from_orient'],
                    'to': link['to'],
                    'to_orient': link['to_orient'],
                    'cigar': link.get('cigar', '0M'),
                    'tags': link.get('tags', {}).copy(),
                    'source': 'grafting',
                    'rc_value': rc_val
                }
                grafting_count += 1
        
        # === 3. Output Links ===
        for link_dict in final_links.values():
            l_line = f"L\t{link_dict['from']}\t{link_dict['from_orient']}\t{link_dict['to']}\t{link_dict['to_orient']}\t{link_dict['cigar']}"
            for k, val in link_dict.get('tags', {}).items():
                l_line += f"\t{k}:{val}"
            lines.append(l_line)
        
        # === 4. Log Summary ===
        grafting_links_in_final = sum(1 for l in final_links.values() if l['source'] == 'grafting')
        internal_links_in_final = sum(1 for l in final_links.values() if l['source'] == 'internal')
        
        internal_skipped = getattr(self, '_internal_links_skipped', 0)
        bridge_links_in_final = sum(1 for l in final_links.values()
                                    if l.get('source') == 'internal'
                                    and l.get('tags', {}).get('CO') == 'Z:internal_split_bridge')
        logging.info(f"\nGenerated normalized GFA:")
        logging.info(f"  Total segments: {segment_count} (original nodes split: {len(actually_split_nodes)})")
        logging.info(f"  Total links: {len(final_links)}")
        logging.info(f"  Original links (mapped): {sum(1 for l in final_links.values() if l['source'] == 'original')}")
        logging.info(f"  Internal links (split nodes): {internal_links_in_final} "
                     f"(skipped: {internal_skipped}, bridge: {bridge_links_in_final})")
        logging.info(f"  New grafting links: {grafting_links_in_final}"
                     f" (RC-equiv deduped: {rc_dedup_count})")
        
        # Snapshot pre-cleanup GFA content for with_track version
        with_track_lines = list(lines)
        
        # === 5. Post-normalization Cleanup (Sprint 34) ===
        # Strategy: _copy segments (from linearize doubling or manual duplicate) are
        # unconditionally removed along with ALL their links, regardless of degree.
        # Red-RU body segments from normal (non-_copy) RUs use the original
        # degree-based iterative cleanup.
        
        output_segments = set()
        for node_id, seg in all_segments:
            if node_id not in actually_split_nodes:
                output_segments.add(seg['id'])
        
        cleanup_removed_segs = set()
        cleanup_removed_links = set()
        
        # --- Phase A: Unconditionally remove all _copy segments and their links ---
        copy_seg_ids = set()
        for seg_id in output_segments:
            base = seg_id.split('_0-')[0] if '_0-' in seg_id else seg_id
            if '_copy' in base:
                copy_seg_ids.add(seg_id)
        
        if copy_seg_ids:
            cleanup_removed_segs |= copy_seg_ids
            for lk_key, lk in final_links.items():
                if lk['from'] in copy_seg_ids or lk['to'] in copy_seg_ids:
                    cleanup_removed_links.add(lk_key)
            logging.info(f"\n  Sprint 34: _copy segment cleanup (unconditional)")
            logging.info(f"    Removed {len(copy_seg_ids)} _copy segments: {', '.join(sorted(copy_seg_ids))}")
            logging.info(f"    Removed {len(cleanup_removed_links)} associated links")
        
        # --- Phase B: Degree-based cleanup for non-_copy Red-RU body segments ---
        red_ru_body_seg_ids = set()
        for body_node, body_entry, body_exit in self._red_ru_body_ranges:
            if '_copy' in body_node:
                continue
            for seg_id in output_segments:
                if seg_id in cleanup_removed_segs:
                    continue
                if seg_id.startswith(f"{body_node}_"):
                    try:
                        suffix = seg_id[len(body_node) + 1:]
                        parts = suffix.split('-')
                        if len(parts) == 2:
                            seg_start, seg_end = int(parts[0]), int(parts[1])
                            tol = self.SEGMENT_COORD_TOLERANCE
                            if seg_start >= body_entry - tol and seg_end <= body_exit + tol:
                                red_ru_body_seg_ids.add(seg_id)
                    except (ValueError, TypeError):
                        pass
                elif seg_id == body_node:
                    red_ru_body_seg_ids.add(seg_id)
        
        if red_ru_body_seg_ids:
            cleanup_iterations = 0
            max_cleanup_iterations = 5
            while cleanup_iterations < max_cleanup_iterations:
                cleanup_iterations += 1
                removed_this_round = set()
                
                in_degree = defaultdict(int)
                out_degree = defaultdict(int)
                for lk_key, lk in final_links.items():
                    if lk_key in cleanup_removed_links:
                        continue
                    out_degree[lk['from']] += 1
                    in_degree[lk['to']] += 1
                
                for seg_id in sorted(red_ru_body_seg_ids - cleanup_removed_segs):
                    deg_in = in_degree.get(seg_id, 0)
                    deg_out = out_degree.get(seg_id, 0)
                    if deg_in + deg_out <= 1:
                        removed_this_round.add(seg_id)
                        for lk_key, lk in final_links.items():
                            if lk_key in cleanup_removed_links:
                                continue
                            if lk['from'] == seg_id or lk['to'] == seg_id:
                                cleanup_removed_links.add(lk_key)
                
                if not removed_this_round:
                    break
                cleanup_removed_segs |= removed_this_round
            
            removed_body = cleanup_removed_segs - copy_seg_ids
            if removed_body:
                logging.info(f"  Red-RU body cleanup (degree-based)")
                logging.info(f"    Removed {len(removed_body)} segments: {', '.join(sorted(removed_body))}")
        
        if cleanup_removed_segs:
            lines = ["H\tVN:Z:1.0"]
            segment_count = 0
            for node_id, seg in all_segments:
                if node_id in actually_split_nodes:
                    continue
                if seg['id'] in cleanup_removed_segs:
                    continue
                line = f"S\t{seg['id']}\t{seg['seq']}"
                if seg.get('length'):
                    line += f"\tLN:i:{seg['length']}"
                seg_tags = seg.get('tags', {})
                for k, v in seg_tags.items():
                    if k != 'LN':
                        line += f"\t{k}:{v}"
                # Sprint 42 P-42-5: DP tag diagnostic (same as primary emit loop)
                is_fragment = '_' in node_id and '-' in node_id.split('_')[-1]
                if is_fragment and 'DP' not in seg_tags:
                    logging.warning(
                        f"  [P-42-5] Split segment {node_id} has no DP tag "
                        f"(cleanup-rebuild pass). Available tags: {list(seg_tags.keys())}"
                    )
                lines.append(line)
                segment_count += 1
            
            for lk_key, link_dict in final_links.items():
                if lk_key in cleanup_removed_links:
                    continue
                l_line = f"L\t{link_dict['from']}\t{link_dict['from_orient']}\t{link_dict['to']}\t{link_dict['to_orient']}\t{link_dict['cigar']}"
                for k, val in link_dict.get('tags', {}).items():
                    l_line += f"\t{k}:{val}"
                lines.append(l_line)
            
            output_segments -= cleanup_removed_segs
        
        # === 6. Final Topology Consistency Check (Sprint 35 Fix E: port-based model) ===
        # Each GFA segment has two ports: left (5') and right (3').
        # The orient field in L lines determines which port is connected:
        #   L A + B + 0M → A's right port (3') → B's left port (5')
        #   L A + B - 0M → A's right port (3') → B's right port (3')
        #   L A - B + 0M → A's left port (5') → B's left port (5')
        #   L A - B - 0M → A's left port (5') → B's right port (3')
        # A segment is hanging iff at least one port has zero connections.
        left_port = defaultdict(int)
        right_port = defaultdict(int)
        active_links = {k: v for k, v in final_links.items() if k not in cleanup_removed_links}
        for lk in active_links.values():
            from_seg, from_orient = lk['from'], lk['from_orient']
            to_seg, to_orient = lk['to'], lk['to_orient']
            
            if from_orient == '+':
                right_port[from_seg] += 1
            else:
                left_port[from_seg] += 1
            
            if to_orient == '+':
                left_port[to_seg] += 1
            else:
                right_port[to_seg] += 1
        
        isolated = []
        hanging = []
        for seg_id in sorted(output_segments):
            lp = left_port.get(seg_id, 0)
            rp = right_port.get(seg_id, 0)
            if lp + rp == 0:
                isolated.append(seg_id)
            elif lp == 0 or rp == 0:
                side = "right-only (5' open)" if lp == 0 else "left-only (3' open)"
                hanging.append((seg_id, side))
        
        grafting_links_in_final = sum(1 for lk_key, l in final_links.items() 
                                      if l['source'] == 'grafting' and lk_key not in cleanup_removed_links)
        internal_links_in_final = sum(1 for lk_key, l in final_links.items() 
                                      if l['source'] == 'internal' and lk_key not in cleanup_removed_links)
        
        logging.info(f"\n  Topology check (port model): {len(output_segments)} segments, "
                     f"{len(isolated)} isolated, {len(hanging)} hanging ports")
        if isolated:
            logging.info(f"    Isolated (no connections): {', '.join(isolated)}")
        if hanging:
            for seg_id, side in hanging:
                logging.warning(f"    Hanging port: {seg_id} ({side})")
        if not hanging:
            if isolated:
                logging.info(f"    Main graph: CIRCULAR (backbone closed, {len(isolated)} isolated copies)")
            else:
                logging.info(f"    Main graph: CIRCULAR (no isolated segments)")
        
        return "\n".join(lines), "\n".join(with_track_lines)
