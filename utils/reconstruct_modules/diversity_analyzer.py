#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Diversity Analyzer Module - Phase 8 (Diversity Quantification Layer)
Sprint 8 Fix v8.0: Graph normalization + diversity statistics

This module calculates diversity metrics on the collapsed graph,
quantifying structural complexity without subjective interpretation.

Core Functions:
1. Parse collapsed GFA and extract node connections
2. Calculate node-level diversity (Shannon Entropy, Simpson Index)
3. Calculate graph-level diversity metrics
4. Export reports (TSV + JSON)

Author: MitoCart Team
Date: 2026-01-16
"""

import json
import logging
import math
from typing import Dict, List, Tuple, Optional
from collections import defaultdict


# ==============================================================================
# Core Functions
# ==============================================================================

def analyze_diversity(collapsed_gfa_path: str) -> Tuple[Dict, Dict]:
    """
    Main entry point for diversity analysis.
    
    Args:
        collapsed_gfa_path: Path to collapsed GFA file
    
    Returns:
        Tuple of (node_diversity, graph_diversity)
    """
    # ✨ v9.24: Removed step header - caller (Phase 9) will provide appropriate header
    
    # Parse GFA
    graph_data = parse_collapsed_gfa(collapsed_gfa_path)
    
    # Calculate node-level diversity
    node_diversity = calculate_node_diversity(graph_data)
    
    # Calculate graph-level diversity
    graph_diversity = calculate_graph_diversity(node_diversity, graph_data)
    
    return node_diversity, graph_diversity


def parse_collapsed_gfa(gfa_path: str) -> Dict:
    """
    Parse collapsed GFA file and extract graph structure.
    
    Args:
        gfa_path: Path to GFA file
    
    Returns:
        graph_data: {
            'segments': {node_id: {length, ...}},
            'links': [(from_node, from_orient, to_node, to_orient, weight), ...],
            'outgoing_edges': {node_id: [(target, orient, weight), ...]},
            'incoming_edges': {node_id: [(source, orient, weight), ...]}
        }
    """
    logging.info(f"Parsing collapsed GFA: {gfa_path}")
    
    segments = {}
    links = []
    outgoing_edges = defaultdict(list)
    incoming_edges = defaultdict(list)
    
    with open(gfa_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            
            fields = line.split('\t')
            record_type = fields[0]
            
            if record_type == 'S':
                # Segment line: S	node_id	sequence	LN:i:length	...
                node_id = fields[1]
                length = 0
                
                # Extract length from tags
                for field in fields[3:]:
                    if field.startswith('LN:i:'):
                        length = int(field.split(':')[2])
                        break
                
                segments[node_id] = {
                    'node_id': node_id,
                    'length': length
                }
            
            elif record_type == 'L':
                # Link line: L	from	from_orient	to	to_orient	overlap	SC:i:weight
                from_node = fields[1]
                from_orient = fields[2]
                to_node = fields[3]
                to_orient = fields[4]
                weight = 1  # Default weight
                
                # Extract weight from tags
                for field in fields[5:]:
                    if field.startswith('SC:i:'):
                        weight = int(field.split(':')[2])
                        break
                
                links.append((from_node, from_orient, to_node, to_orient, weight))
                
                # Build adjacency lists
                outgoing_edges[from_node].append((to_node, to_orient, weight))
                incoming_edges[to_node].append((from_node, from_orient, weight))
    
    logging.info(f"  ✓ Parsed {len(segments)} segments, {len(links)} links")
    
    return {
        'segments': segments,
        'links': links,
        'outgoing_edges': dict(outgoing_edges),
        'incoming_edges': dict(incoming_edges)
    }


def calculate_node_diversity(graph_data: Dict) -> Dict:
    """
    Calculate diversity metrics for each node.
    
    Metrics:
    - Shannon Entropy: H = -Σ(pi * log2(pi))
    - Simpson Index: D = 1 - Σ(pi^2)
    
    Args:
        graph_data: Parsed graph structure
    
    Returns:
        node_diversity: {
            node_id: {
                'type': 'single' or 'multiple',
                'entropy': float,
                'simpson': float,
                'num_connections': int,
                'connections': [{'target': str, 'weight': int, 'frequency': float}, ...],
                'dominant_target': str,
                'dominant_freq': float
            }
        }
    """
    logging.info("\nCalculating node-level diversity...")
    
    node_diversity = {}
    outgoing_edges = graph_data['outgoing_edges']
    
    for node_id in graph_data['segments'].keys():
        edges = outgoing_edges.get(node_id, [])
        
        if len(edges) == 0:
            # No outgoing edges (terminal node)
            node_diversity[node_id] = {
                'type': 'terminal',
                'entropy': 0.0,
                'simpson': 0.0,
                'num_connections': 0,
                'connections': [],
                'dominant_target': None,
                'dominant_freq': 0.0
            }
            continue
        
        if len(edges) == 1:
            # Single connection (no diversity)
            target, orient, weight = edges[0]
            node_diversity[node_id] = {
                'type': 'single',
                'entropy': 0.0,
                'simpson': 0.0,
                'num_connections': 1,
                'connections': [{'target': f"{target}{orient}", 'weight': weight, 'frequency': 1.0}],
                'dominant_target': f"{target}{orient}",
                'dominant_freq': 1.0
            }
            continue
        
        # Multiple connections - calculate diversity
        total_weight = sum(weight for _, _, weight in edges)
        frequencies = [(target, orient, weight / total_weight) for target, orient, weight in edges]
        
        # Shannon Entropy: H = -Σ(pi * log2(pi))
        entropy = 0.0
        for _, _, freq in frequencies:
            if freq > 0:
                entropy -= freq * math.log2(freq)
        
        # Simpson Index: D = 1 - Σ(pi^2)
        simpson = 1.0 - sum(freq ** 2 for _, _, freq in frequencies)
        
        # Find dominant connection
        dominant_idx = max(range(len(frequencies)), key=lambda i: frequencies[i][2])
        dominant_target, dominant_orient, dominant_freq = frequencies[dominant_idx]
        
        # Build connections list
        connections = [
            {
                'target': f"{target}{orient}",
                'weight': edges[i][2],
                'frequency': freq
            }
            for i, (target, orient, freq) in enumerate(frequencies)
        ]
        
        node_diversity[node_id] = {
            'type': 'multiple',
            'entropy': entropy,
            'simpson': simpson,
            'num_connections': len(edges),
            'connections': connections,
            'dominant_target': f"{dominant_target}{dominant_orient}",
            'dominant_freq': dominant_freq
        }
    
    # Log summary
    diverse_nodes = [nid for nid, div in node_diversity.items() if div['type'] == 'multiple']
    logging.info(f"  ✓ Calculated diversity for {len(node_diversity)} nodes")
    logging.info(f"    - Diverse nodes (multiple connections): {len(diverse_nodes)}")
    logging.info(f"    - Single-connection nodes: {sum(1 for div in node_diversity.values() if div['type'] == 'single')}")
    logging.info(f"    - Terminal nodes: {sum(1 for div in node_diversity.values() if div['type'] == 'terminal')}")
    
    return node_diversity


def calculate_graph_diversity(node_diversity: Dict, graph_data: Dict) -> Dict:
    """
    Calculate graph-level diversity metrics.
    
    Args:
        node_diversity: Node-level diversity dict
        graph_data: Parsed graph structure
    
    Returns:
        graph_diversity: {
            'total_nodes': int,
            'diverse_nodes': int,
            'diversity_ratio': float,
            'weighted_avg_entropy': float,
            'max_entropy': float,
            'interpretation': str,
            'details': {node_id: {entropy, connections, total_support}}
        }
    """
    logging.info("\nCalculating graph-level diversity...")
    
    total_nodes = len(node_diversity)
    diverse_nodes = [nid for nid, div in node_diversity.items() if div['type'] == 'multiple']
    
    if not diverse_nodes:
        # No diversity in graph
        return {
            'total_nodes': total_nodes,
            'diverse_nodes': 0,
            'diversity_ratio': 0.0,
            'weighted_avg_entropy': 0.0,
            'max_entropy': 0.0,
            'interpretation': 'Single stable configuration (no structural diversity)',
            'details': {}
        }
    
    # Calculate weighted average entropy
    total_entropy = 0.0
    total_weight = 0.0
    details = {}
    
    for node_id in diverse_nodes:
        div = node_diversity[node_id]
        entropy = div['entropy']
        
        # Weight by total support (sum of all edge weights)
        node_weight = sum(conn['weight'] for conn in div['connections'])
        
        total_entropy += entropy * node_weight
        total_weight += node_weight
        
        details[node_id] = {
            'entropy': entropy,
            'connections': div['num_connections'],
            'total_support': node_weight
        }
    
    weighted_avg_entropy = total_entropy / total_weight if total_weight > 0 else 0.0
    max_entropy = max(div['entropy'] for div in node_diversity.values())
    
    # Interpret diversity level
    interpretation = interpret_diversity(weighted_avg_entropy, len(diverse_nodes))
    
    graph_diversity = {
        'total_nodes': total_nodes,
        'diverse_nodes': len(diverse_nodes),
        'diversity_ratio': len(diverse_nodes) / total_nodes if total_nodes > 0 else 0.0,
        'weighted_avg_entropy': weighted_avg_entropy,
        'max_entropy': max_entropy,
        'interpretation': interpretation,
        'details': details
    }
    
    logging.info(f"  ✓ Graph diversity metrics:")
    logging.info(f"    - Total nodes: {total_nodes}")
    logging.info(f"    - Diverse nodes: {len(diverse_nodes)} ({graph_diversity['diversity_ratio']:.1%})")
    logging.info(f"    - Weighted avg entropy: {weighted_avg_entropy:.3f}")
    logging.info(f"    - Max entropy: {max_entropy:.3f}")
    logging.info(f"    - Interpretation: {interpretation}")
    
    return graph_diversity


def interpret_diversity(entropy: float, num_diverse_nodes: int) -> str:
    """
    Interpret diversity level based on entropy and number of diverse nodes.
    
    Args:
        entropy: Weighted average entropy
        num_diverse_nodes: Number of nodes with multiple connections
    
    Returns:
        Interpretation string
    """
    if num_diverse_nodes == 0:
        return "Single stable configuration (no structural diversity)"
    elif entropy < 0.5:
        return "Low diversity (dominant configuration with minor variants)"
    elif entropy < 1.0:
        return "Moderate diversity (multiple stable configurations)"
    else:
        return "High diversity (complex structural heterogeneity)"


def export_reports(node_diversity: Dict, 
                  graph_diversity: Dict, 
                  output_dir: str, 
                  prefix: str):
    """
    Export diversity reports to TSV and JSON files.
    
    Args:
        node_diversity: Node-level diversity dict
        graph_diversity: Graph-level diversity dict
        output_dir: Output directory
        prefix: Sample prefix
    """
    logging.info(f"\n{'='*70}")
    logging.info("Exporting Diversity Reports")
    logging.info(f"{'='*70}\n")
    
    # Export node diversity TSV
    node_tsv_path = f"{output_dir}/{prefix}_node_diversity.tsv"
    export_node_diversity_tsv(node_diversity, node_tsv_path)
    
    # Export graph diversity JSON
    graph_json_path = f"{output_dir}/{prefix}_graph_diversity_metrics.json"
    export_graph_diversity_json(graph_diversity, graph_json_path)
    
    logging.info(f"\n✓ Diversity analysis complete")
    logging.info(f"  - Node diversity: {node_tsv_path}")
    logging.info(f"  - Graph metrics: {graph_json_path}")


def export_node_diversity_tsv(node_diversity: Dict, output_path: str):
    """Export node diversity to TSV file."""
    with open(output_path, 'w') as f:
        # Header
        f.write("node_id\ttype\tentropy\tsimpson\tnum_connections\tdominant_target\tdominant_freq\n")
        
        # Sort by entropy (descending)
        sorted_nodes = sorted(
            node_diversity.items(),
            key=lambda x: x[1].get('entropy', 0.0),
            reverse=True
        )
        
        for node_id, div in sorted_nodes:
            f.write(f"{node_id}\t"
                   f"{div['type']}\t"
                   f"{div['entropy']:.3f}\t"
                   f"{div['simpson']:.3f}\t"
                   f"{div['num_connections']}\t"
                   f"{div.get('dominant_target', 'N/A')}\t"
                   f"{div.get('dominant_freq', 0.0):.3f}\n")
    
    logging.info(f"  ✓ Node diversity TSV exported: {output_path}")


def export_graph_diversity_json(graph_diversity: Dict, output_path: str):
    """Export graph diversity to JSON file."""
    with open(output_path, 'w') as f:
        json.dump(graph_diversity, f, indent=2)
    
    logging.info(f"  ✓ Graph diversity JSON exported: {output_path}")


# ==============================================================================
# Helper Functions
# ==============================================================================

def calculate_max_entropy(num_connections: int) -> float:
    """
    Calculate maximum possible entropy for given number of connections.
    
    Max entropy occurs when all connections have equal frequency.
    
    Args:
        num_connections: Number of outgoing connections
    
    Returns:
        Maximum entropy value
    """
    if num_connections <= 1:
        return 0.0
    
    # Equal distribution: pi = 1/n for all i
    return math.log2(num_connections)


def normalize_entropy(entropy: float, num_connections: int) -> float:
    """
    Normalize entropy to [0, 1] range.
    
    Args:
        entropy: Raw entropy value
        num_connections: Number of connections
    
    Returns:
        Normalized entropy (0 = no diversity, 1 = maximum diversity)
    """
    max_entropy = calculate_max_entropy(num_connections)
    if max_entropy == 0:
        return 0.0
    return entropy / max_entropy
