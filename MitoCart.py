#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MitoCart: Mitochondrial Assembly Graph Assessment and Reconstruction Toolkit

A comprehensive toolkit for analyzing, assessing, and reconstructing mitochondrial 
genome assembly graphs. This is the main command-line interface that dispatches
to the appropriate utility modules.

Version: 0.9.0
Author: MitoCart Development Team
"""

import argparse
import sys
import os

# Add the utils directory to the Python path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'utils'))

# Import utility modules
from utils import __version__
from utils.common import check_dependencies
from utils.assess import (
    run_assess_gene,
    run_assess_graph,
    run_prune,
    run_linearize,
    run_visualize
)
from utils.reconstruct import run_reconstruct  # v2.0: Hub-Centric Graph Clustering (formerly v5.0)


# ==============================================================================
# Command Line Interface
# ==============================================================================

def main():
    """Main entry point for MitoCart command-line interface."""
    parser = create_main_parser()
    args = parser.parse_args()
    
    # Show help if no command provided
    if not hasattr(args, 'func'):
        parser.print_help()
        sys.exit(1)

    db_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'database')
    if not os.path.isdir(db_dir):
        print(
            "ERROR: reference database not found (database/ missing or a broken symlink). "
            "Install with: bash scripts/install_database.sh",
            file=sys.stderr,
        )
        sys.exit(1)

    # Handle backward compatibility for deprecated --generate-depth-plots
    # This check is done early to provide immediate feedback to users
    if hasattr(args, 'generate_depth_plots') and args.generate_depth_plots:
        print("⚠ WARNING: --generate-depth-plots is deprecated and will be removed in future versions.", file=sys.stderr)
        print("           Please use --plot-mode depth instead.\n", file=sys.stderr)
        if not hasattr(args, 'plot_mode') or args.plot_mode is None:
            args.plot_mode = 'depth'
    
    # Check basic dependencies
    print("MitoCart v%s - Mitochondrial Assembly Graph Toolkit" % __version__)
    print("=" * 60)
    
    # Execute the selected command
    try:
        args.func(args)
    except KeyboardInterrupt:
        print("\n\n⚠️  Process interrupted by user")
        sys.exit(130)
    except Exception as e:
        print(f"\n❌ Error: {e}")
        sys.exit(1)


def create_main_parser():
    """Create the main argument parser with all subcommands."""
    parser = argparse.ArgumentParser(
        description="MitoCart: Mitochondrial Assembly Graph Assessment Toolkit",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # One-click assessment (topology only)
  python MitoCart.py assess graph --gfa assembly.gfa --output results/

  # Full read-evidence assessment (topology + segment + link + overall grade)
  python MitoCart.py assess graph --gfa assembly.gfa --reads reads.fq.gz --output results/

  # Add gene completeness (Layer 3)
  python MitoCart.py assess graph --gfa assembly.gfa --reads reads.fq.gz \
       --species "Arabidopsis thaliana" --output results/

  # Standalone gene completeness
  python MitoCart.py assess gene --gfa assembly.gfa --species "Arabidopsis thaliana" --output results/

  # Prune graph based on path support
  python MitoCart.py prune graph --gfa assembly.gfa --support-file path_support.tsv --min-support 3 --output pruned.gfa
  
  # Linearize graph (auto-double repeat-mediating hub nodes)
  python MitoCart.py linearize graph --gfa pruned.gfa --output linearized.gfa --dp-ratio 1.5
  
  # Reconstruct genome from graph (using short option -o)
  python MitoCart.py reconstruct --gfa assembly.gfa --reads reads.fasta -o results/ --prefix sample
  
  # Generate depth plots for specific nodes
  python MitoCart.py visualize depthplot --gfa assembly.gfa --reads reads.fasta -o depth_plots/
        """
    )
    parser.add_argument(
        '-V', '--version',
        action='version',
        version='MitoCart %s' % __version__,
    )

    subparsers = parser.add_subparsers(dest='command', help='Available commands')
    
    # Assessment commands  
    create_assess_parser(subparsers)

    # Preprocess commands
    create_preprocess_parser(subparsers)

    # Prune commands
    create_prune_parser(subparsers)
    
    # Linearize commands
    create_linearize_parser(subparsers)
    
    # Reconstruct commands
    create_reconstruct_parser(subparsers)
    
    # Visualization commands
    create_visualize_parser(subparsers)
    
    return parser


def create_assess_parser(subparsers):
    """Create assessment command parsers (v4.0 one-click model)."""
    assess_parser = subparsers.add_parser('assess', help='Quality assessment tools')
    assess_subparsers = assess_parser.add_subparsers(dest='assess_command')

    # Gene completeness assessment (still independent for convenience).
    gene_parser = assess_subparsers.add_parser('gene',
        help='Assess mitochondrial gene completeness (tblastn)')
    gene_parser.add_argument('--gfa', required=True, help='Input GFA file')
    gene_parser.add_argument('--taxon', dest='taxon', required=True,
        help='Taxonomic name (species/genus/family) for protein database lookup')
    gene_parser.add_argument('--species', dest='taxon',
        help='Deprecated alias for --taxon (kept for backward compatibility)')
    gene_parser.add_argument('--output', required=True, help='Output TSV file or directory')
    gene_parser.add_argument('--threads', type=int, default=1,
        help='Number of threads for tblastn (default: 1)')
    gene_parser.set_defaults(func=run_assess_gene)

    # Graph assessment — v4.0 one-click orchestrator.
    # Runs: topology → segment (FL/partial) → link → (gene) → overall grade
    graph_parser = assess_subparsers.add_parser('graph',
        help='One-click L1–L5 assembly graph assessment '
             '(topology, genes, node-path, diversity, three-axis disposition)')

    # Required input
    graph_parser.add_argument('--gfa', required=True, help='Input GFA file')
    graph_parser.add_argument('--output', required=True,
        help='Output directory (auto-creates graph_assess/ subdirectory)')

    # Layer 2 (enables segment + link layers)
    graph_parser.add_argument('--reads',
        help='Long-read file (FASTA/FASTQ, optionally .gz). '
             'When provided, enables L3 node-path assessment and L4 '
             'configuration diversity.')
    graph_parser.add_argument('--boundary-size', type=int, default=3000,
        help='Anchor size for link Full-Bait construction (default: 3000bp)')
    graph_parser.add_argument('--junction-margin', type=int, default=1000,
        dest='junction_margin',
        help='Junction half-width for path bait D2/Het (default: 1000bp, fix6.4)')
    graph_parser.add_argument('--bse-verbose', action='store_true',
        dest='bse_verbose',
        help='Write additional BSE diagnostic columns to SFM TSV (fix6.5)')
    graph_parser.add_argument('--min-identity', type=float, default=90.0,
        help='[DEPRECATED for assess graph] This parameter is no longer used '
             'to control segment or link identity thresholds. Both L3 (segment) '
             'and L4 (link) use pident >= 98%% (unified FL threshold). '
             'This argument is retained for CLI compatibility only and has no effect.')
    graph_parser.add_argument('--fl-threshold', type=float, default=0.98,
        help='[DEPRECATED for assess graph] FL/Partial classification '
             'threshold is hardcoded at 0.98 (unified across L3/L4). '
             'This argument is retained for CLI compatibility only.')
    graph_parser.add_argument('--no-prefilter', action='store_true',
        help='Skip minimap2 read prefiltering. By default, assess graph '
             'automatically filters input reads by mapping them to GFA contigs '
             'and link baits with minimap2 (keeping reads >= 10 kb with '
             'reciprocal coverage >= 80%%). '
             'Use this flag when the input reads are already organelle-enriched.')
    graph_parser.add_argument('--threads', type=int, default=4,
        help='Number of BLAST threads (default: 4)')

    def _support_threshold_ratio_arg(value):
        """CLI type for --support-threshold-ratio. Not L3 per-bait support_ratio."""
        try:
            ratio = float(value)
        except (TypeError, ValueError):
            raise argparse.ArgumentTypeError(
                'support-threshold-ratio must be a float in (0, 1], got %r' % (value,))
        if not (0.0 < ratio <= 1.0):
            raise argparse.ArgumentTypeError(
                'support-threshold-ratio must satisfy 0 < ratio <= 1, got %s' % (ratio,))
        return ratio

    graph_parser.add_argument(
        '--support-threshold-ratio',
        type=_support_threshold_ratio_arg,
        default=0.20,
        dest='support_threshold_ratio',
        help='Fraction of graph_median_depth used for the shared support '
             'threshold T = max(3, int(graph_median_depth * ratio)). '
             'Default: 0.20. Range: 0 < ratio <= 1. This is not the per-bait '
             'L3 field support_ratio (node_mean_depth / support_threshold).')
    graph_parser.add_argument('--work-dir',
        help='Custom parent directory for the scratch subdirectory used for '
             'temporary BLAST DB and intermediate files. By default, scratch is '
             'auto-created under the output directory so that temporary files '
             'stay on the same partition as the results and avoid filling the '
             'system /tmp. Override only when you need scratch on a different '
             'partition (e.g. a faster SSD).')

    # Layer 2 gene completeness
    graph_parser.add_argument('--taxon', dest='taxon',
        help='Taxonomic name at any rank (species, genus, or family) for '
             'L2 protein reference lookup and L1 GC reference range. '
             'If omitted, defaults to Oryza sativa protein set. '
             'Examples: "Oryza sativa", "Plantago", "Poaceae"')
    graph_parser.add_argument('--species', dest='taxon',
        help='Deprecated alias for --taxon (kept for backward compatibility)')
    graph_parser.add_argument('--reference',
        help='Custom mitogenome reference FASTA (overrides --taxon for '
             'reference lookup; L2 still requires --taxon or --proteins)')
    graph_parser.add_argument('--proteins',
        help='Custom protein FASTA for L2 tblastn '
             '(overrides taxon-based lookup)')
    graph_parser.add_argument('--data-type',
        choices=['hifi', 'clr', 'ont'],
        help='Sequencing data type for adaptive pident threshold '
             '(hifi=98%%, clr=95%%, ont=93%%). Default: hifi (98%%)')
    graph_parser.add_argument('--bandage-image', action='store_true',
        help='Generate Bandage SVG graph visualization in L1/ output directory. '
             'Requires Bandage to be installed and in PATH.')
    graph_parser.add_argument('--pt-ref',
        help='Chloroplast/plastid reference FASTA for MTPT detection (F3). '
             'When provided, enables detection of plastid-transferred regions '
             'in mitochondrial assembly nodes.')
    graph_parser.add_argument('--sample-id', dest='sample_id', default='',
        help='Canonical sample identifier used in L5 tables, HTML, replay '
             'manifest and logs. Default: GFA filename stem. Evaluation pair '
             'keys are not written into ordinary user products.')
    graph_parser.add_argument('--candidate-commit', dest='candidate_commit',
        default='',
        help='Source commit recorded in the L5 replay manifest. Default: git '
             'HEAD of this checkout, otherwise install-package build metadata. '
             'Regression/live assess refuses an empty value.')
    graph_parser.add_argument('--keep-audit', dest='keep_audit',
        action='store_true',
        help='Accepted for CLI compatibility. Does not create '
             'graph_assess/audit/; necessary evidence stays in native L1–L5 '
             'directories. Optional debug products are not retained.')

    graph_parser.set_defaults(func=run_assess_graph)


def _run_preprocess_bandage(args):
    """Run Bandage reduce for GFA preprocessing."""
    import shutil
    if not shutil.which('Bandage'):
        print("ERROR: Bandage not found in PATH. Please install Bandage.", file=sys.stderr)
        sys.exit(1)
    cmd = ['Bandage', 'reduce', args.gfa, args.output]
    try:
        import subprocess
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        print(f"Bandage reduce completed: {args.output}")
    except subprocess.CalledProcessError as e:
        print(f"ERROR: Bandage reduce failed: {e.stderr}", file=sys.stderr)
        sys.exit(1)


def create_preprocess_parser(subparsers):
    """Create preprocess command parsers."""
    preprocess_parser = subparsers.add_parser(
        'preprocess',
        help='GFA preprocessing tools (linear-chain merging via Bandage)')
    pre_subparsers = preprocess_parser.add_subparsers(dest='preprocess_command')

    bandage_parser = pre_subparsers.add_parser(
        'bandage',
        help='Merge linear chains in GFA using Bandage reduce')
    bandage_parser.add_argument('--gfa', required=True, help='Input GFA file')
    bandage_parser.add_argument('--output', required=True, help='Output merged GFA file')
    bandage_parser.set_defaults(func=_run_preprocess_bandage)


def create_prune_parser(subparsers):
    """Create prune command parsers."""
    prune_parser = subparsers.add_parser('prune', help='Graph pruning tools')
    prune_subparsers = prune_parser.add_subparsers(dest='prune_command')
    
    # Graph pruning
    graph_parser = prune_subparsers.add_parser('graph',
        help='Prune graph based on path support evidence')
    graph_parser.add_argument('--gfa', required=True, help='Input GFA file')
    graph_parser.add_argument('--support-file', required=True, 
        help='Path support TSV file from path-assess')
    graph_parser.add_argument('--min-support', type=int, default=3,
        help='Minimum support threshold (default: 3)')
    graph_parser.add_argument('--output', required=True, help='Output pruned GFA file')
    graph_parser.set_defaults(func=run_prune)


def create_linearize_parser(subparsers):
    """Create linearize command parsers."""
    linearize_parser = subparsers.add_parser('linearize', help='Graph linearization tools')
    linearize_subparsers = linearize_parser.add_subparsers(dest='linearize_command')

    graph_parser = linearize_subparsers.add_parser('graph',
        help='Linearize graph by auto-doubling repeat-mediating hub nodes')
    graph_parser.add_argument('--gfa', required=True, help='Input GFA file (typically pruned GFA)')
    graph_parser.add_argument('--output', required=True, help='Output linearized GFA file')
    graph_parser.add_argument('--dp-ratio', type=float, default=1.5,
        help='DP ratio threshold for doubling (default: 1.5). '
             'A hub node is doubled when its DP >= dp-ratio * mean(neighbor DP)')
    graph_parser.add_argument('--dry-run', action='store_true',
        help='Only report doubling candidates without writing output')
    graph_parser.set_defaults(func=run_linearize)


def dispatch_reconstruct(args):
    """Dispatch to reconstruct v2.0 (Hub-Centric Graph Clustering)."""
    print(f"Using v2.0 Hub-Centric Graph Clustering algorithm")
    return run_reconstruct(args)


def create_reconstruct_parser(subparsers):
    """Create reconstruct command parser for v2.0 Hub-Centric Graph Clustering workflow."""
    reconstruct_parser = subparsers.add_parser('reconstruct', 
        help='Reconstruct mitochondrial genome using Hub-Centric clustering (v2.0)')
    
    # Required inputs: GFA + long reads
    reconstruct_parser.add_argument('--gfa', required=True, 
        help='Input GFA file (typically pruned GFA from prune module)')
    reconstruct_parser.add_argument('--reads', required=True, 
        help='Long-read sequences file (FASTA/FASTQ)')
    
    # Output configuration
    reconstruct_parser.add_argument('-o', '--output-dir', required=True, help='Output directory')
    reconstruct_parser.add_argument('--prefix', required=True, help='Output file prefix')
    
    # Algorithm parameters
    reconstruct_parser.add_argument('--min-support', type=int, default=3,
        help='Minimum read support for path validation (default: 3)')
    # Sprint 38.5 P-3: BLAST-depth window rescue parameters. Rescue now lives
    # in Phase 7 and is only triggered for original paths whose Support_Count
    # is 0 (see compute_window_rescue_depths in path_validator.py). Coverage
    # reuses the validator's MIN_COVERAGE_RATIO, so no hitlen flag is exposed.
    reconstruct_parser.add_argument('--rescue-window-size', type=int, default=5000,
        help='Sliding-window size (bp) for Phase 7 window rescue (default: 5000). '
             'Rescue only triggers for original paths with Support_Count=0.')
    reconstruct_parser.add_argument('--rescue-step-size', type=int, default=500,
        help='Sliding-window step size (bp) for Phase 7 window rescue (default: 500).')
    reconstruct_parser.add_argument('--rescue-pident', type=float, default=95.0,
        help='Relaxed BLAST percent-identity for Phase 7 window rescue hits '
             '(default: 95.0; main validator still uses --min-identity).')
    reconstruct_parser.add_argument('--min-identity', type=float, default=0.98,
        help='Minimum identity threshold (0-1, default: 0.98). '
             'Used for Phase 1-5 repeat detection AND Phase 7 read-to-bait validation (converted to 0-100 scale). '
             'Recommended: 0.98 for HiFi reads, 0.95 for CLR reads, 0.93 for ONT reads')
    reconstruct_parser.add_argument('--min-repeat-len', type=int, default=100,
        help='Minimum repeat length (default: 100)')
    reconstruct_parser.add_argument('--boundary-size', type=int, default=3000,
        help='Anchor region size for bait construction and path validation (default: 3000bp)')
    reconstruct_parser.add_argument('--threads', type=int, default=4,
        help='Number of threads (default: 4)')
    reconstruct_parser.add_argument('--read-type', choices=['ont', 'pb', 'hifi'], default='ont',
        help='Long-read technology type (default: ont)')
    
    # Optional work directory
    reconstruct_parser.add_argument('--work-dir',
        help='Custom parent directory for the scratch subdirectory used for '
             'intermediate files. By default, scratch is auto-created under the '
             'output directory (-o). Override only when you need scratch on a '
             'different partition.')
    
    # Advanced options
    reconstruct_parser.add_argument('--enable-fragment-aggregation', action='store_true',
        help='Enable fragment aggregation for scattered repeats')
    reconstruct_parser.add_argument('--gfa2', action='store_true',
        help='Output GFA2-compatible format with variant information')
    reconstruct_parser.add_argument('--include-variants', action='store_true',
        help='Include detailed variant information in GFA2 output (requires --gfa2)')
    
    # 🆕 Diagnostic and debugging options
    debug_group = reconstruct_parser.add_argument_group('Diagnostic Options')
    debug_group.add_argument('--diagnose', action='store_true',
        help='Run in diagnostic mode: enable DEBUG logging, keep all intermediate files, '
             'and use relaxed thresholds for better observability')
    debug_group.add_argument('--debug', action='store_true',
        help='Enable DEBUG level logging (very verbose)')
    debug_group.add_argument('--keep-intermediate', action='store_true',
        help='Keep intermediate files (BLAST results, Hub clusters, etc.)')
    
    reconstruct_parser.set_defaults(func=dispatch_reconstruct)


def create_visualize_parser(subparsers):
    """Create visualization command parsers (S6: Simplified - graph moved to assess)."""
    viz_parser = subparsers.add_parser('visualize', 
        help='Visualization tools (depth plots)')
    viz_subparsers = viz_parser.add_subparsers(dest='viz_command')
    
    # Depth plot visualization (ONLY remaining visualize command)
    depth_parser = viz_subparsers.add_parser('depthplot', 
        help='Generate read depth plots for nodes')
    depth_parser.add_argument('--gfa', required=True, help='Input GFA file')
    depth_parser.add_argument('--reads', required=True, help='Long reads file')
    depth_parser.add_argument('-o', '--output-dir', required=True, help='Output directory')
    depth_parser.add_argument('--nodes', nargs='*', help='Specific node IDs (default: all)')
    depth_parser.add_argument('--boundary-size', type=int, default=500,
        help='Boundary region size (default: 500)')
    depth_parser.set_defaults(func=run_visualize)
    

# ==============================================================================
# Main Entry Point
# ==============================================================================

if __name__ == "__main__":
    main()