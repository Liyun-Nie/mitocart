#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Gene Completeness Assessment Module for MitoCart

This module implements gene completeness analysis for mitochondrial genome assemblies.
It uses BLAST alignment against curated protein databases to assess the presence and 
completeness of essential mitochondrial genes.
"""

import os
import csv
import tempfile
import shutil
import subprocess
import logging
from collections import defaultdict

# Import from common utilities (parent utils package)
from ..common import (run_command, validate_file_exists, parse_gfa,
                     check_dependencies, find_best_match_protein)

# ==============================================================================
# Assessment Configuration Constants from original script
# ==============================================================================

# 1. Define dual thresholds for gene completeness assessment
COVERAGE_THRESHOLD = 0.80   # Coverage threshold (80%)
IDENTITY_THRESHOLD = 75.0   # Sequence identity threshold (75%; lowered from 80% for tblastn
                             # protein-vs-DNA alignment accounting for RNA editing and cross-genus
                             # comparison in plant mitochondria)

# 2. Define known multi-exon genes requiring aggregated assessment (final list)
MULTI_EXON_GENES = {
    "ccmFC", "nad7", "cox2", "nad1", "nad2", "nad4", "nad5"
}

# ==============================================================================
# Helper functions for gene assessment from original script
# ==============================================================================

def extract_gene_name(protein_id):
    """Extracts the core gene name from a protein ID with accession."""
    # Format example: atp1_NC_053920
    if '_' in protein_id:
        return protein_id.split('_')[0]
    return protein_id

def calculate_aggregated_coverage(intervals, qlen):
    """
    Calculate aggregated coverage by merging overlapping intervals.
    
    Args:
        intervals: List of [qstart, qend] intervals from BLAST hits
        qlen: Total length of the query protein sequence
    
    Returns:
        float: Aggregated coverage (merged_length / qlen)
    """
    if not intervals or qlen <= 0:
        return 0.0
    
    # Sort intervals by start position
    sorted_intervals = sorted(intervals)
    
    # Merge overlapping intervals
    merged = []
    for start, end in sorted_intervals:
        if merged and start <= merged[-1][1]:
            # Overlapping interval, merge with the last one
            merged[-1][1] = max(merged[-1][1], end)
        else:
            # Non-overlapping interval, add to merged list
            merged.append([start, end])
    
    # Calculate total merged length
    total_length = sum(end - start + 1 for start, end in merged)
    
    # Return aggregated coverage
    return total_length / qlen

def calculate_weighted_average_identity(hits):
    """
    Calculate weighted average identity for multiple hits of the same gene.
    
    Args:
        hits: List of hit dictionaries containing 'identity' and 'align_len' fields
    
    Returns:
        float: Weighted average identity
    """
    if not hits:
        return 0.0
    
    total_weighted_identity = sum(hit['identity'] * hit['align_len'] for hit in hits)
    total_alignment_length = sum(hit['align_len'] for hit in hits)
    
    if total_alignment_length == 0:
        return 0.0
    
    return total_weighted_identity / total_alignment_length

def write_gene_completeness_summary(processed_results, all_proteins, output_path, 
                                   gene_final_classification, gene_aggregated_info):
    """
    Generates a human-readable summary report from processed BLAST results.
    
    Args:
        processed_results: List of dictionaries containing all BLAST hit information
        all_proteins: Set of all expected gene names
        output_path: Path where the summary report will be written
        gene_final_classification: Dict mapping gene names to their final classification
        gene_aggregated_info: Dict containing aggregated coverage info for each gene
    """
    # Group results by gene name for copy counting
    gene_groups = defaultdict(list)
    for result in processed_results:
        gene_groups[result['gene_name']].append(result)
    
    # Identify missing genes
    genes_with_hits = set(gene_groups.keys())
    missing_genes = all_proteins - genes_with_hits
    
    # Categorize genes based on final classification
    complete_genes = {name: classification for name, classification in gene_final_classification.items() 
                     if classification == 'Complete'}
    partial_only_genes = {name: classification for name, classification in gene_final_classification.items() 
                         if classification == 'Partial'}
    low_quality_genes = {name: classification for name, classification in gene_final_classification.items()
                        if classification == 'Low_quality'}

    # Generate summary report
    with open(output_path, 'w') as f:
        f.write("# ========================================\n")
        f.write("# MitoCart Gene Completeness Summary\n")
        f.write("# ========================================\n\n")
        
        # Overall statistics
        f.write("## 1. Overall Statistics\n")
        f.write("---------------------\n")
        f.write(f"- Total Expected Genes: {len(all_proteins)}\n")
        f.write(f"- Found Genes: {len(genes_with_hits)} ({len(genes_with_hits)/len(all_proteins)*100:.1f}%)\n")
        f.write(f"  - Complete: {len(complete_genes)}\n")
        f.write(f"  - Partial Only: {len(partial_only_genes)}\n")
        f.write(f"  - Low_quality Only: {len(low_quality_genes)}\n")
        f.write(f"- Missing Genes: {len(missing_genes)} ({len(missing_genes)/len(all_proteins)*100:.1f}%)\n")
        f.write(f"- Total Gene Copies Detected: {len(processed_results)}\n\n")
        
        # Complete genes analysis
        f.write(f"## 2. Complete Genes Analysis ({len(complete_genes)} Genes)\n")
        f.write("------------------------------------\n")
        f.write(f"A gene is classified as 'Complete' if: Coverage ≥{COVERAGE_THRESHOLD*100:.0f}% AND Identity ≥{IDENTITY_THRESHOLD:.0f}%\n")
        f.write("Multi-exon genes may achieve completeness through aggregated assessment.\n")
        f.write(f"Only high-quality fragments (Identity ≥{IDENTITY_THRESHOLD:.0f}%) are used in aggregated assessment.\n")
        f.write("\n")
        
        # Separate individual complete vs aggregated complete genes
        individual_complete = [name for name in complete_genes.keys() if not gene_aggregated_info[name]['is_aggregated']]
        aggregated_complete = [name for name in complete_genes.keys() if gene_aggregated_info[name]['is_aggregated']]
        
        if individual_complete:
            f.write(f"- Individually complete genes ({len(individual_complete)} genes):\n")
            f.write(f"  - {', '.join(sorted(individual_complete))}\n\n")
        
        if aggregated_complete:
            f.write(f"- Multi-exon genes completed via aggregation ({len(aggregated_complete)} genes):\n")
            for name in sorted(aggregated_complete):
                hit_count = gene_aggregated_info[name]['individual_hits']
                agg_cov = gene_aggregated_info[name]['aggregated_coverage']
                weighted_identity = gene_aggregated_info[name]['weighted_avg_identity']
                f.write(f"  - {name} ({hit_count} segments, {agg_cov:.1%} aggregated coverage, {weighted_identity:.1f}% weighted identity)\n")
            f.write("  Note: These multi-exon genes were recovered through expert-knowledge guided aggregated assessment.\n\n")
        
        if not complete_genes:
            f.write("- None\n\n")
        
        # Partial genes analysis
        f.write(f"## 3. Partial Genes Analysis ({len(partial_only_genes)} Genes)\n")
        f.write("-----------------------------------\n")
        f.write("A gene is classified as 'Partial' if it meets ONE but not BOTH thresholds:\n")
        f.write(f"  - Identity ≥{IDENTITY_THRESHOLD:.0f}% but Coverage <{COVERAGE_THRESHOLD*100:.0f}%, OR\n")
        f.write(f"  - Coverage ≥{COVERAGE_THRESHOLD*100:.0f}% but Identity <{IDENTITY_THRESHOLD:.0f}%\n")
        f.write("\n")
        
        if partial_only_genes:
            f.write("- Genes found only with partial coverage or identity:\n")
            partial_details = []
            for name in sorted(partial_only_genes.keys()):
                hit_count = gene_aggregated_info[name]['individual_hits']
                agg_cov = gene_aggregated_info[name]['aggregated_coverage']
                if hit_count <= 1:
                    partial_details.append(f"{name} ({agg_cov:.1%} coverage)")
                else:
                    partial_details.append(f"{name} ({hit_count} segments, {agg_cov:.1%} aggregated coverage)")
            for detail in partial_details:
                f.write(f"  - {detail}\n")
            f.write("\n")
        else:
            f.write("- None\n\n")

        # Low_quality genes analysis
        f.write(f"## 4. Low_quality Genes Analysis ({len(low_quality_genes)} Genes)\n")
        f.write("-----------------------------------\n")
        f.write("A gene is classified as 'Low_quality' if ALL its BLAST hits have:\n")
        f.write(f"  - Identity <{IDENTITY_THRESHOLD:.0f}% AND Coverage <{COVERAGE_THRESHOLD*100:.0f}%\n")
        f.write("\n")

        if low_quality_genes:
            f.write("- Genes with only low-quality hits:\n")
            for name in sorted(low_quality_genes.keys()):
                all_hits = gene_groups[name]
                best_identity = max(h['identity'] for h in all_hits) if all_hits else 0.0
                best_coverage = max(h['coverage'] for h in all_hits) if all_hits else 0.0
                f.write(f"  - {name} (best identity={best_identity:.1f}%, best coverage={best_coverage:.1%})\n")
            f.write("\n")
        else:
            f.write("- None\n\n")

        # Missing genes analysis
        f.write(f"## 5. Missing Genes Analysis ({len(missing_genes)} Genes)\n")
        f.write("-----------------------------------\n")
        if missing_genes:
            f.write("- Missing genes (no BLAST hits found):\n")
            f.write(f"  - {', '.join(sorted(missing_genes))}\n")
        else:
            f.write("- None\n")

# ==============================================================================
# Main Gene Completeness Function from original script
# ==============================================================================

def run_assess_gene_completeness(args):
    """Assesses gene completeness using tblastn alignment."""
    
    # Write outputs directly to the specified output directory (no subdirectory nesting)
    if args.output.endswith('.tsv'):
        output_dir = os.path.dirname(args.output) if os.path.dirname(args.output) else '.'
        output_file = args.output
        summary_output = args.output.replace('.tsv', '_summary.txt')
    else:
        output_dir = args.output
        output_file = os.path.join(output_dir, 'gene_completeness.tsv')
        summary_output = os.path.join(output_dir, 'gene_completeness_summary.txt')
    
    os.makedirs(output_dir, exist_ok=True)

    # Setup gene-specific log file without resetting root logger handlers.
    # When run standalone (no existing handlers), basicConfig sets up root logger.
    # When called from assess_graph.py (root logger already configured), only
    # add the gene-specific file handler to avoid duplicating stdout output.
    log_file = os.path.join(output_dir, 'mitocart_gene_assess.log')
    root_logger = logging.getLogger()
    _gene_fh = logging.FileHandler(log_file, mode='w')
    _gene_fh.setFormatter(logging.Formatter('%(asctime)s - %(levelname)s - %(message)s'))
    _gene_fh.setLevel(logging.INFO)
    root_logger.addHandler(_gene_fh)
    if not root_logger.handlers or root_logger.level == logging.WARNING:
        # Standalone mode: ensure root logger level is set
        root_logger.setLevel(logging.INFO)
    
    logging.info("="*70)
    logging.info("MitoCart Gene Completeness Assessment v4.5")
    logging.info("="*70)
    logging.info(f"Log file: {log_file}")
    logging.info(f"Output directory: {output_dir}")
    logging.info(f"Output file: {output_file}")
    logging.info(f"Summary file: {summary_output}")
    logging.info(f"GFA file: {args.gfa}")
    taxon = getattr(args, 'taxon', None) or getattr(args, 'species', None)
    if taxon:
        logging.info(f"Taxon: {taxon}")
    
    logging.info(f"\n--- Starting gene completeness assessment ---")
    
    # Handle automatic protein db lookup via taxon
    if taxon:
        proteins_provided = hasattr(args, 'proteins') and args.proteins and os.path.exists(args.proteins)
        
        if not proteins_provided:
            logging.info(f"  Looking up protein database for: {taxon}")
            script_dir = os.path.dirname(os.path.abspath(__file__))
            db_path = os.path.join(script_dir, '..', '..', 'database')
            
            protein_file, match_info = find_best_match_protein(taxon, db_path)
            
            if protein_file and os.path.exists(protein_file):
                match_level = match_info.get('level', 'unknown')
                logging.info(
                    f"  Found protein database at {match_level} level: "
                    f"{match_info.get('Organism_name', '?')}"
                )
                args.proteins = protein_file
            else:
                logging.warning(f"  No protein database found for: {taxon}")
                logging.warning(f"  Falling back to default reference: Oryza sativa")
                _default_protein = os.path.join(db_path, 'protein_db', 'mitochondria', 'Oryza_sativa_Japonica_Group_AA.fa')
                if os.path.exists(_default_protein):
                    args.proteins = _default_protein
                    args._default_reference_used = True
                else:
                    logging.error(f"  Default protein reference not found: {_default_protein}")
                    return
    
    # Check dependencies
    missing_deps = check_dependencies(["tblastn", "makeblastdb"])
    if missing_deps:
        logging.error(f"ERROR: Missing required dependencies: {missing_deps}")
        return
    
    # Validate inputs
    if not validate_file_exists(args.gfa, "GFA file"):
        return
    if not hasattr(args, 'proteins') or not args.proteins or not validate_file_exists(args.proteins, "Proteins file"):
        logging.error(f"ERROR: A valid proteins file is required. Use --proteins or --taxon.")
        return
    # Create scratch directory inside the output directory, not in system /tmp,
    # so temporary BLAST files stay on the same partition as the results.
    gene_out_dir = args.output if os.path.isdir(args.output) else os.path.dirname(args.output)
    os.makedirs(gene_out_dir, exist_ok=True)
    work_dir = tempfile.mkdtemp(prefix="mitocart_genes_", dir=gene_out_dir)
    
    try:
        # 1. Extract sequences from GFA
        logging.info("  1. Extracting sequences from GFA file...")
        gfa_sequences, _ = parse_gfa(args.gfa)
        if not gfa_sequences:
            logging.error("  ✗ No sequences found in the GFA file.")
            return
            
        # Write sequences to a FASTA file
        gfa_fasta = os.path.join(work_dir, "gfa_sequences.fasta")
        with open(gfa_fasta, 'w') as f:
            for node_id, seq in gfa_sequences.items():
                f.write(f">{node_id}\n{seq}\n")
                
        # 2. Run tblastn
        logging.info(f"  2. Aligning protein sequences to GFA sequences using tblastn...")
        blast_out = os.path.join(work_dir, "tblastn_results.txt")
        
        # Set default evalue and threads if not present in args
        evalue = getattr(args, 'evalue', 1e-6)
        threads = getattr(args, 'threads', 1)

        tblastn_cmd = [
            "tblastn", "-query", args.proteins, "-subject", gfa_fasta,
            "-outfmt", "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore", 
            "-evalue", str(evalue), "-num_threads", str(threads)
        ]
        result = run_command(tblastn_cmd)
        if not result: return
        with open(blast_out, 'w') as f: f.write(result.stdout)
        
        # 3. Parse BLAST results
        logging.info("  3. Parsing alignment results and assessing gene completeness...")
        
        # Extract all unique genes from protein database for completeness assessment
        all_proteins = set()
        with open(args.proteins, 'r') as f:
            for line in f:
                if line.startswith('>'):
                    protein_id = line.lstrip('>').split()[0]
                    core_gene_name = extract_gene_name(protein_id)
                    all_proteins.add(core_gene_name)
        
        processed_results = []
        with open(blast_out, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) < 11: continue
                
                protein_id = parts[0]
                core_gene_name = extract_gene_name(protein_id)
                identity = float(parts[2])
                align_len = int(parts[3])
                qlen = int(parts[4])
                coverage = align_len / qlen if qlen > 0 else 0.0
                
                if identity >= IDENTITY_THRESHOLD and coverage >= COVERAGE_THRESHOLD:
                    initial_classification = 'complete'
                elif identity >= IDENTITY_THRESHOLD or coverage >= COVERAGE_THRESHOLD:
                    # Partial: meets one threshold but not both
                    initial_classification = 'partial'
                else:
                    # Low_quality: both identity < threshold AND coverage < threshold
                    initial_classification = 'low_quality'
                
                result_info = {
                    'gene_name': core_gene_name, 'protein_id': protein_id, 'node': parts[1],
                    'identity': identity, 'align_len': align_len, 'qlen': qlen, 'coverage': coverage,
                    'evalue': float(parts[9]), 'qstart': int(parts[5]), 'qend': int(parts[6]),
                    'sstart': int(parts[7]), 'send': int(parts[8]),
                    'initial_classification': initial_classification
                }
                processed_results.append(result_info)
        
        gene_groups = defaultdict(list)
        for result in processed_results:
            gene_groups[result['gene_name']].append(result)
        
        gene_final_classification = {}
        gene_aggregated_info = {}
        
        for gene_name, hits in gene_groups.items():
            qlen = hits[0]['qlen']
            # high_quality_hits: identity >= IDENTITY_THRESHOLD OR coverage >= COVERAGE_THRESHOLD
            high_quality_hits = [h for h in hits if h['initial_classification'] in ['complete', 'partial']]
            complete_hits = [h for h in high_quality_hits if h['initial_classification'] == 'complete']

            if complete_hits:
                final_classification = 'Complete'
                is_aggregated = False
                aggregated_coverage = max(h['coverage'] for h in complete_hits)
                weighted_avg_identity = max(h['identity'] for h in complete_hits)
            elif gene_name in MULTI_EXON_GENES:
                # Use partial hits (identity >= threshold) for aggregated coverage
                agg_eligible = [h for h in high_quality_hits if h['identity'] >= IDENTITY_THRESHOLD]
                if agg_eligible:
                    intervals = [[h['qstart'], h['qend']] for h in agg_eligible]
                    aggregated_coverage = calculate_aggregated_coverage(intervals, qlen)
                    weighted_avg_identity = calculate_weighted_average_identity(agg_eligible)
                    if aggregated_coverage > COVERAGE_THRESHOLD:
                        final_classification = 'Complete'
                        is_aggregated = True
                    else:
                        final_classification = 'Partial'
                        is_aggregated = False
                elif high_quality_hits:
                    # Only coverage-based partial hits; cannot aggregate for completeness
                    final_classification = 'Partial'
                    is_aggregated = False
                    aggregated_coverage = max(h['coverage'] for h in high_quality_hits)
                    weighted_avg_identity = max(h['identity'] for h in high_quality_hits)
                else:
                    # All hits are low_quality: both identity < threshold AND coverage < threshold
                    final_classification = 'Low_quality'
                    is_aggregated = False
                    aggregated_coverage = 0.0
                    weighted_avg_identity = 0.0
            elif high_quality_hits:
                final_classification = 'Partial'
                is_aggregated = False
                aggregated_coverage = max(h['coverage'] for h in high_quality_hits)
                weighted_avg_identity = max(h['identity'] for h in high_quality_hits)
            else:
                # All hits are low_quality: both identity < threshold AND coverage < threshold
                final_classification = 'Low_quality'
                is_aggregated = False
                aggregated_coverage = 0.0
                weighted_avg_identity = 0.0

            gene_final_classification[gene_name] = final_classification
            gene_aggregated_info[gene_name] = {
                'aggregated_coverage': aggregated_coverage,
                'weighted_avg_identity': weighted_avg_identity,
                'individual_hits': len(high_quality_hits),
                'is_aggregated': is_aggregated,
                'is_multi_exon': gene_name in MULTI_EXON_GENES,
                'individual_coverage': max(h['coverage'] for h in high_quality_hits) if high_quality_hits else 0.0
            }

        genes_with_hits = set(gene_groups.keys())
        missing_genes = all_proteins - genes_with_hits

        # Load core gene set
        _core_genes_path = os.path.join(
            os.path.dirname(os.path.abspath(__file__)), '..', '..', 'database', 'core_genes.txt')
        core_gene_set: set = set()
        if os.path.exists(_core_genes_path):
            with open(_core_genes_path, 'r') as cf:
                for cline in cf:
                    g = cline.strip()
                    if g and g != 'gene':
                        core_gene_set.add(g)
        logging.info(f"  Core gene set: {len(core_gene_set)} genes loaded")

        with open(output_file, 'w', newline='') as f_report:
            writer = csv.writer(f_report, delimiter='\t')
            writer.writerow(["gene_name", "protein_id", "classification", "node",
                             "identity", "align_len", "qlen", "coverage",
                             "evalue", "qstart", "qend", "sstart", "send",
                             "is_core"])
            for result in processed_results:
                writer.writerow([
                    result['gene_name'], result['protein_id'],
                    result['initial_classification'], result['node'],
                    f"{result['identity']:.1f}", result['align_len'],
                    result['qlen'], f"{result['coverage']:.1%}",
                    f"{result['evalue']:.2e}", result['qstart'],
                    result['qend'], result['sstart'], result['send'],
                    'True' if result['gene_name'] in core_gene_set else 'False',
                ])
            for gene in sorted(missing_genes):
                writer.writerow([gene, "-", "missing", "-", "-", "-", "-", "-",
                                 "-", "-", "-", "-", "-",
                                 'True' if gene in core_gene_set else 'False'])

        write_gene_completeness_summary(processed_results, all_proteins,
                                        summary_output,
                                        gene_final_classification,
                                        gene_aggregated_info)

        # Gene completeness heatmap
        # ref_name reflects the actual reference used (may differ from --taxon if fallback occurred)
        if getattr(args, '_default_reference_used', False):
            ref_name = 'Oryza sativa (default)'
        else:
            ref_name = taxon or 'Oryza sativa (default)'
        heatmap_path = os.path.join(output_dir, 'gene_heatmap.svg')
        try:
            # Build per-gene copy counts from processed_results
            from collections import Counter as _Counter
            _complete_copies: _Counter = _Counter()
            _partial_copies: _Counter = _Counter()
            _lq_copies: _Counter = _Counter()
            for _r in processed_results:
                _gn = _r.get('gene_name', '')
                _cls = _r.get('initial_classification', '')
                if _cls == 'complete':
                    _complete_copies[_gn] += 1
                elif _cls == 'partial':
                    _partial_copies[_gn] += 1
                elif _cls == 'low_quality':
                    _lq_copies[_gn] += 1
            gene_copy_counts = {
                g: {'complete': _complete_copies.get(g, 0),
                    'partial': _partial_copies.get(g, 0),
                    'low_quality': _lq_copies.get(g, 0)}
                for g in all_proteins
            }
            plot_gene_heatmap(
                all_proteins, gene_final_classification, missing_genes,
                core_gene_set, ref_name, heatmap_path,
                gene_copy_counts=gene_copy_counts,
            )
            logging.info(f"  Gene heatmap: {heatmap_path}")
        except Exception as exc:
            logging.warning(f"  Gene heatmap generation failed: {exc}")

        logging.info("\nGene completeness assessment completed successfully!")
        logging.info(f"  Results: {output_file}")
        logging.info(f"  Summary: {summary_output}")
        
    except Exception as e:
        logging.error(f"Gene completeness assessment failed: {e}")
        return
    finally:
        shutil.rmtree(work_dir)
        # Remove the gene-specific file handler to avoid handler accumulation
        # when this function is called multiple times from assess_graph.py
        try:
            root_logger.removeHandler(_gene_fh)
            _gene_fh.close()
        except Exception:
            pass


# ==============================================================================
# Heatmap visualisation
# ==============================================================================

def plot_gene_heatmap(all_proteins, gene_classification, missing_genes,
                      core_gene_set, ref_name, output_path,
                      gene_copy_counts=None):
    """Draw a horizontal gene heatmap.

    Color scheme (v4.6.2):
    - Reference row: solid blue tiles (all genes present in reference).
    - Sample row:
        Complete   : blue tile (#93c5fd). Label: N or N(M) where N=complete, M=partial.
        Partial    : orange tile (#fdba74). Label: count if >1, else blank.
        Low_quality: orange tile (#fdba74). Label: blank.
        Missing    : red tile (#fca5a5). Label: em-dash.
    - Genes sorted alphabetically; core gene x-axis labels remain bold.

    Args:
        gene_copy_counts: dict mapping gene_name ->
            {'complete': int, 'partial': int, 'low_quality': int}
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches

    # Alphabetical gene order; core gene set determines label weight only
    gene_order = sorted(all_proteins)
    n_genes = len(gene_order)

    if n_genes == 0:
        return

    if gene_copy_counts is None:
        gene_copy_counts = {}

    REF_COLOR      = '#93c5fd'   # blue — reference row
    COMPLETE_COLOR = '#93c5fd'   # blue — complete
    PARTIAL_COLOR  = '#fdba74'   # orange — partial / low_quality
    MISSING_COLOR  = '#fca5a5'   # red — missing
    TXT_COLOR      = '#1f2937'

    def _hex_to_rgb(h):
        h = h.lstrip('#')
        return tuple(int(h[i:i+2], 16) / 255.0 for i in (0, 2, 4))

    fig_width = max(10, n_genes * 0.4 + 2)
    fig, ax = plt.subplots(figsize=(fig_width, 2.8))

    ref_rgb = _hex_to_rgb(REF_COLOR)

    for j, gene in enumerate(gene_order):
        is_missing = gene in missing_genes
        cls = gene_classification.get(gene, 'Partial')
        if is_missing:
            cls = 'Missing'

        counts = gene_copy_counts.get(gene, {})
        n_complete = counts.get('complete', 0)
        n_partial  = counts.get('partial', 0)

        # Reference row tile (always blue)
        ax.add_patch(mpatches.FancyBboxPatch(
            (j, 1), 1, 1,
            boxstyle='square,pad=0',
            linewidth=0.3, edgecolor='#bfdbfe',
            facecolor=ref_rgb, zorder=1))

        # Sample row tile color by classification
        if cls == 'Missing':
            tile_color = _hex_to_rgb(MISSING_COLOR)
        elif cls == 'Complete':
            tile_color = _hex_to_rgb(COMPLETE_COLOR)
        else:  # Partial or Low_quality
            tile_color = _hex_to_rgb(PARTIAL_COLOR)

        ax.add_patch(mpatches.FancyBboxPatch(
            (j, 0), 1, 1,
            boxstyle='square,pad=0',
            linewidth=0.3, edgecolor='#d1d5db',
            facecolor=tile_color, zorder=1))

        # Label inside sample tile
        if cls == 'Missing':
            ann_text = '\u2014'
        elif cls == 'Complete':
            ann_text = str(n_complete) if n_complete >= 1 else '1'
            if n_partial > 0:
                ann_text += f'({n_partial})'
        elif cls == 'Low_quality':
            ann_text = ''
        else:  # Partial
            ann_text = str(n_partial) if n_partial > 1 else ''

        if ann_text:
            ax.text(j + 0.5, 0.5, ann_text,
                    ha='center', va='center', fontsize=5,
                    color=TXT_COLOR, fontweight='bold', zorder=4)

    ax.axhline(1, color='#9ca3af', linewidth=0.6, zorder=5)

    ax.set_yticks([0.5, 1.5])
    ax.set_yticklabels(['Sample', f'Ref: {ref_name}'], fontsize=8)

    ax.set_xticks([i + 0.5 for i in range(n_genes)])
    ax.set_xticklabels(gene_order, rotation=90, fontsize=6, ha='center')
    ax.tick_params(axis='x', length=0, pad=2)
    ax.tick_params(axis='y', length=0)

    # Bold x-axis labels for core genes
    for idx, label in enumerate(ax.get_xticklabels()):
        if gene_order[idx] in core_gene_set:
            label.set_fontweight('bold')

    ax.set_xlim(0, n_genes)
    ax.set_ylim(0, 2)
    ax.invert_yaxis()
    ax.set_aspect('auto')

    ax.legend(handles=[
        mpatches.Patch(facecolor=_hex_to_rgb(COMPLETE_COLOR), edgecolor='#9ca3af',
                       label='Complete (blue): N or N(M) copies'),
        mpatches.Patch(facecolor=_hex_to_rgb(PARTIAL_COLOR), edgecolor='#9ca3af',
                       label='Partial / Low-quality (orange)'),
        mpatches.Patch(facecolor=_hex_to_rgb(MISSING_COLOR), edgecolor='#9ca3af',
                       label='Missing (red): \u2014'),
    ], loc='lower right', fontsize=6, ncol=1, frameon=True, framealpha=0.9,
              bbox_to_anchor=(1.0, -0.45))

    plt.tight_layout()
    svg_out = output_path
    if not svg_out.endswith('.svg'):
        svg_out = os.path.splitext(output_path)[0] + '.svg'
    fig.savefig(svg_out, format='svg', bbox_inches='tight')
    plt.close(fig)
