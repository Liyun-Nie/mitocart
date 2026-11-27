#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Depth Plot Visualization Module for MitoCart v3.2

This module implements depth plot visualization functionality for mitochondrial genome assemblies.

v3.2 Refactoring (S6):
- Removed: run_visualize_graph() (migrated to assess_graph.py)
- Removed: visualize_with_bandage() (migrated to assess_graph.py)
- Removed: generate_comparison_plot() (unused)
- Removed: generate_depth_plot_from_sam() (unused)
- Removed: generate_hub_centric_panel_plot() (migrated to assess_path.py)
- Removed: calculate_region_statistics() (migrated to assess_path.py)
- Removed: build_depth_array_from_bam() (migrated to assess_path.py)

Remaining functionality:
- generate_single_depth_plot(): Per-node depth visualization
- generate_depth_plots_batch(): Batch depth plot generation
- run_visualize_depthplot(): CLI entry point for depth plot generation
"""

import os
import re
import sys
import subprocess
import tempfile
import shutil

# Try to import matplotlib - it's optional for some functions
try:
    import matplotlib.pyplot as plt
    import numpy as np
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False
    plt = None
    np = None

from ..common import run_command, validate_file_exists, get_graph_stats, parse_mpileup_bases


# ==============================================================================
# Depth Plot Visualization Functions  
# ==============================================================================

def generate_single_depth_plot(target_name, target_seq, reads_file, output_dir, 
                             read_type="ont", junctions=None, fontsize=12):
    """
    Generates a per-base depth plot for a given target sequence.
    
    Args:
        target_name (str): Name of the target sequence
        target_seq (str): Target sequence to analyze
        reads_file (str): Path to long reads file
        output_dir (str): Output directory for results
        read_type (str): Read data type (ont/pb/hifi)
        junctions (list): Junction positions to mark on plot
        fontsize (int): Font size for plot labels
    """
    # 1. Prepare reference sequence and alignment
    ref_path = os.path.join(output_dir, "target.fasta")
    with open(ref_path, 'w') as f:
        f.write(f">{target_name}\n{target_seq}\n")

    bam_path = os.path.join(output_dir, "alignment.bam")
    
    # 2. Run alignment
    # Use correct minimap2 presets
    preset_mapping = {"ont": "map-ont", "pb": "map-pb", "hifi": "asm20"}
    map_preset = preset_mapping.get(read_type, "map-ont")
    minimap_cmd = f"minimap2 -ax {map_preset} --MD \"{ref_path}\" \"{reads_file}\" | samtools view -b | samtools sort > \"{bam_path}\""
    try:
        subprocess.run(minimap_cmd, shell=True, check=True, capture_output=True, text=True)
        subprocess.run(["samtools", "index", bam_path], check=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        raise Exception(f"Alignment step failed: {e}")

    # 3. Generate mpileup
    mpileup_path = os.path.join(output_dir, "depth.mpileup")
    with open(mpileup_path, 'w') as f_out:
        subprocess.run(["samtools", "mpileup", "-f", ref_path, bam_path], 
                      stdout=f_out, check=True)

    # 4. Parse mpileup and plot (S6: Use extracted helper function)
    positions, match_depths, mismatch_depths = [], [], []
    with open(mpileup_path, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 5: continue
            pos = int(parts[1])
            
            # S6: Use common parse_mpileup_bases function
            matches, mismatches = parse_mpileup_bases(parts[4])
            
            positions.append(pos)
            match_depths.append(matches)
            mismatch_depths.append(mismatches)
    
    if not positions:
        raise Exception("No depth data could be calculated")
        
    # 5. Generate plot
    if not HAS_MATPLOTLIB:
        raise Exception("matplotlib is required for depth plot generation")
    
    plt.style.use('default')
    fig, ax = plt.subplots(figsize=(15, 7))
    
    ax.bar(positions, match_depths, color='cornflowerblue', width=1.0, label='Match')
    ax.bar(positions, mismatch_depths, bottom=match_depths, color='salmon', width=1.0, label='Mismatch')
    
    if junctions and len(junctions) == 2:
        ax.axvline(x=junctions[0], color='grey', linestyle='--', linewidth=1.5, label='Junction 1')
        ax.axvline(x=junctions[1], color='grey', linestyle='--', linewidth=1.5, label='Junction 2')
    
    ax.set_xlabel(f"Position in Target ({target_name})", fontsize=fontsize)
    ax.set_ylabel("Read Depth", fontsize=fontsize)
    ax.set_title("Per-base Read Depth and Variation", fontsize=fontsize+2)
    ax.legend()
    ax.set_xlim(0, len(target_seq))
    
    output_image = os.path.join(output_dir, "depth_plot.svg")
    plt.savefig(output_image, format='svg', bbox_inches='tight')
    plt.close(fig)
    
    print(f"    ✓ Depth plot saved: {output_image}")
    return output_image


# S6: generate_depth_plot_from_sam() removed (unused function)


def generate_depth_plots_batch(gfa_sequences, reads_file, output_dir, node_ids=None, boundary_size=500):
    """
    Generate depth plots for multiple nodes in batch mode.
    
    Args:
        gfa_sequences (dict): Dictionary of node_id -> sequence
        reads_file (str): Path to long reads file
        output_dir (str): Directory for output files
        node_ids (list): List of specific node IDs (None for all nodes)
        boundary_size (int): Boundary region size
        
    Returns:
        dict: Dictionary of node_id -> plot_file_path
    """
    os.makedirs(output_dir, exist_ok=True)
    
    target_nodes = node_ids if node_ids else list(gfa_sequences.keys())
    plot_files = {}
    
    print(f"  Generating depth plots for {len(target_nodes)} nodes...")
    
    for i, node_id in enumerate(target_nodes, 1):
        print(f"  Processing node {i}/{len(target_nodes)}: {node_id}")
        
        # Get sequence for this node
        if node_id not in gfa_sequences:
            print(f"    ✗ Node {node_id} not found in GFA sequences")
            continue
            
        node_sequence = gfa_sequences[node_id]
        node_output_dir = os.path.join(output_dir, f"node_{node_id}")
        os.makedirs(node_output_dir, exist_ok=True)
        
        try:
            plot_file = generate_single_depth_plot(node_id, node_sequence, reads_file, 
                                                 node_output_dir, read_type="ont")
            if plot_file:
                plot_files[node_id] = plot_file
        except Exception as e:
            print(f"    ✗ Failed to generate depth plot for {node_id}: {e}")
    
    print(f"  ✓ Generated {len(plot_files)} depth plots successfully")
    return plot_files


# ==============================================================================
# Utility Functions for Visualization
# ==============================================================================

def check_visualization_dependencies():
    """
    Check if required visualization tools are available.
    
    Returns:
        dict: Dictionary of tool -> availability status
    """
    tools = {
        'Bandage': False,
        'minimap2': False,
        'matplotlib': False
    }
    
    # Check Bandage
    try:
        result = subprocess.run(['Bandage', '--version'], 
                              capture_output=True, text=True, timeout=10)
        tools['Bandage'] = result.returncode == 0
    except:
        pass
    
    # Check minimap2
    try:
        result = subprocess.run(['minimap2', '--version'], 
                              capture_output=True, text=True, timeout=10)
        tools['minimap2'] = result.returncode == 0
    except:
        pass
    
    # Check matplotlib
    tools['matplotlib'] = HAS_MATPLOTLIB
    
    return tools


def validate_visualization_environment():
    """
    Validate that all required tools for visualization are available.
    
    Returns:
        bool: True if environment is ready, False otherwise
    """
    tools = check_visualization_dependencies()
    missing = [tool for tool, available in tools.items() if not available]
    
    if missing:
        print("✗ Missing required visualization tools:")
        for tool in missing:
            print(f"  - {tool}")
        print("\nPlease install missing tools before using visualization features.")
        return False
    else:
        print("✓ All visualization dependencies are available")
        return True


def run_visualize_depthplot(args):
    """
    Entry point for depth plot generation command.
    """
    print("\n=== MitoCart Depth Plot Generation ===")
    print("Generating read depth plots for graph nodes")
    print("-" * 70)
    
    # Validate inputs
    if not validate_file_exists(args.gfa, "GFA file"):
        sys.exit(1)
    if not validate_file_exists(args.reads, "Reads file"):
        sys.exit(1)
    
    print(f"Input GFA: {args.gfa}")
    print(f"Reads file: {args.reads}")
    print(f"Output directory: {args.output_dir}")
    
    # Check dependencies
    if not validate_visualization_environment():
        sys.exit(1)
    
    # Parse GFA file
    print("\nParsing GFA file...")
    from .common import parse_gfa
    gfa_sequences, gfa_links = parse_gfa(args.gfa)
    
    if not gfa_sequences:
        print("✗ Failed to parse GFA file")
        sys.exit(1)
    
    print(f"  ✓ Found {len(gfa_sequences)} nodes")
    
    # Generate depth plots
    print("\nGenerating depth plots...")
    os.makedirs(args.output_dir, exist_ok=True)
    
    node_ids = getattr(args, 'nodes', None)  # Specific nodes if provided
    boundary_size = getattr(args, 'boundary_size', 500)
    
    plot_files = generate_depth_plots_batch(gfa_sequences, args.reads, 
                                           args.output_dir, node_ids, boundary_size)
    
    if plot_files:
        print(f"\n✅ Depth plot generation completed successfully!")
        print(f"Generated {len(plot_files)} depth plots in: {args.output_dir}")
    else:
        print(f"\n❌ Depth plot generation failed!")
        sys.exit(1)
