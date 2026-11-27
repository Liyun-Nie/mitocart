#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MitoCart Reconstruction Module - Main Entry Point

Sprint 6 Architecture (5+1 Modular Design)
Version: 8.1.0 (Sprint 6 - Terminology Refactoring & Architecture Cleanup)

This module serves as the main entry point for the reconstruction workflow,
delegating all implementation to specialized submodules:
    - Phase 1-5: repeat_processor (Legacy Core)
    - Phase 6:   topology_builder (Syntenic Block Construction)
    - Phase 7:   path_validator (Unified Validation & Frequency)
    - Phase 8:   graph_rebuilder (Graph Reconstruction)

Design Philosophy:
    - Main entry point is kept minimal (~250 lines)
    - All business logic resides in reconstruct_modules/
    - Clear separation of concerns
    - KISS principle (Keep It Simple, Stupid)

Date: 2025-12-30
"""

import os
import sys
import logging
import tempfile
import shutil
import json

# Import validation utility from common module
from .common import validate_file_exists

# Import 5+1 modular architecture components
from .reconstruct_modules import (
    graph_core,
    repeat_processor,
    topology_builder,
    path_validator
)


# ==============================================================================
# Main Reconstruction Entry Point
# ==============================================================================

def run_reconstruct(args):
    """
    Main entry point for reconstruction workflow.
    
    Sprint 6 (v8.1): Uses 5+1 Modular Architecture with terminology refactoring.
    
    This function delegates to run_reconstruct_v8() which implements the
    modular architecture with proper Sprint 6 terminology (RepeatUnit,
    RepeatChain, RepeatSyntenicBlock).
    
    Architecture:
        Phase 1-5: repeat_processor (Legacy Core - feature extraction)
        Phase 6:   topology_builder (Syntenic Block Construction)
        Phase 7:   path_validator (Unified Validation & Frequency)
        Phase 8:   data_manager + path_reconstructor + graph_normalizer (Graph Normalization)
    
    Version: 8.1.0 (Sprint 6 - Terminology Refactoring)
    """
    
    # Delegate to new 5+1 architecture with Sprint 6 improvements
    return run_reconstruct_v8(args)


def run_reconstruct_v8(args):
    """
    Entry point for Sprint 6 (5+1 Modular Architecture) reconstruction workflow.
    
    Sprint 6 Architecture:
        Phase 1-5: repeat_processor (Legacy Core - Keep intact)
        Phase 6:   topology_builder (Syntenic Block Construction - Terminology update)
        Phase 7:   path_validator (Unified Validation & Frequency)
        Phase 8:   data_manager + path_reconstructor + graph_normalizer (Graph Normalization)
    
    Design Philosophy:
        - Phase 1-5 runs as a stable "upstream processing unit" as a whole
        - Phase 6 uses the refactored run_phase_6_refactored interface from Sprint 6
        - Phase 7-8 uses the new modular architecture
        - Eliminate function bridging complexity
        - Maintain KISS principle
    
    Sprint 6 Key Changes:
        - Terminology: HRC → RepeatCluster, HRC Block → RepeatSyntenicBlock
        - Phase 6: Use run_phase_6_refactored single interface
        - Phase 8: Fix parameter signature to Dict format
    
    Version: 8.1.0 (Sprint 6 - Terminology Refactoring)
    Date: 2025-12-30
    """
    
    # Setup logging
    output_dir = args.output_dir
    os.makedirs(output_dir, exist_ok=True)
    
    log_file = os.path.join(output_dir, 'mitocart_reconstruct.log')
    
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler(log_file, mode='w'),
            logging.StreamHandler()
        ],
        force=True
    )
    
    logging.info("="*70)
    logging.info("🚀 MitoCart Reconstruct v8.1 - Sprint 6 (Terminology Refactoring)")
    logging.info("="*70)
    logging.info(f"Architecture: 5+1 Modular Design")
    logging.info(f"Log file: {log_file}")
    logging.info(f"Output directory: {output_dir}")
    logging.info("")
    
    # Configure diagnostic mode
    if getattr(args, 'diagnose', False):
        logging.warning("="*70)
        logging.warning("⚠️  DIAGNOSTIC MODE ENABLED")
        logging.warning("="*70)
        logging.getLogger().setLevel(logging.DEBUG)
        args.keep_intermediate = True
    elif getattr(args, 'debug', False):
        logging.getLogger().setLevel(logging.DEBUG)
    
    # Validate inputs
    if not validate_file_exists(args.gfa, "Input GFA file"):
        sys.exit(1)
    if not validate_file_exists(args.reads, "Reads file"):
        sys.exit(1)
    
    # Create work directory inside the output directory (or user-specified
    # --work-dir if provided) so that temporary files never land in the system
    # /tmp which may be a small RAM-backed tmpfs on servers.
    scratch_root = getattr(args, 'work_dir', None) or output_dir
    os.makedirs(scratch_root, exist_ok=True)
    work_dir = tempfile.mkdtemp(prefix="mitocart_v8_", dir=scratch_root)

    try:
        # =====================================================================
        # Phase 1-5: Feature Extraction & Graph Preprocessing (Legacy Core)
        # =====================================================================
        phase5_results = repeat_processor.run_phase_1_to_5(
            gfa_path=args.gfa,
            reads_path=args.reads,
            output_dir=output_dir,
            prefix=args.prefix,
            threads=args.threads,
            min_identity=getattr(args, 'min_identity', 0.98),
            min_repeat_len=getattr(args, 'min_repeat_len', 100),
            word_size=getattr(args, 'word_size', 11),
            keep_intermediate=getattr(args, 'keep_intermediate', False),
            scratch_dir=work_dir,
        )
        
        # Unpack Phase 5 results
        repeat_clusters = phase5_results['repeat_clusters']  # Sprint 6: Standardized variable name
        candidate_atomic_paths = phase5_results['candidate_atomic_paths']
        gfa_sequences = phase5_results['gfa_sequences']
        gfa_links = phase5_results['gfa_links']
        split_sequences = phase5_results['split_sequences']
        split_links = phase5_results['split_links']
        existing_paths = phase5_results['existing_paths']
        annotated_nodes = phase5_results['annotated_nodes']
        
        if not repeat_clusters:
            logging.warning("\n⚠️  No repeat clusters found. Copying original GFA.")
            output_gfa = os.path.join(output_dir, f"{args.prefix}_reconstructed.gfa")
            shutil.copy(args.gfa, output_gfa)
            logging.info(f"✓ Output saved to: {output_gfa}")
            return True
        
        # =====================================================================
        # Phase 6: Syntenic Block Construction (Sprint 6 Fix v14)
        # =====================================================================
        logging.info(f"\n{'='*70}")
        logging.info("🚄 Sprint 6 Fix v14 - Phase 6: Syntenic Block Construction")
        logging.info(f"{'='*70}\n")
        
        # Sprint 6 Fix v14: Build JSON file path
        detailed_paths_json = os.path.join(output_dir, f"{args.prefix}_detailed_paths.json")
        
        # Verify file existence
        if not os.path.exists(detailed_paths_json):
            logging.error(f"  ✗ Phase 5 output file not found: {detailed_paths_json}")
            logging.error(f"  ✗ Cannot proceed with Phase 6 without Phase 5 detailed paths")
            sys.exit(1)
        
        # Sprint 6 Fix v14: Use new interface, pass JSON file path
        # This function uses Phase 5 Original Path information for interface matching
        candidate_syntenic_paths = topology_builder.run_phase_6_refactored(
            annotated_nodes=annotated_nodes,
            detailed_paths_json=detailed_paths_json,  # New parameter: Phase 5 JSON file
            repeat_clusters=repeat_clusters,  # Pass repeat_clusters
            gfa_links=gfa_links,
            gfa_sequences=gfa_sequences
        )
        
        logging.info(f"\n✅ Phase 6 Complete:")
        logging.info(f"  - Syntenic Block Paths: {len(candidate_syntenic_paths)}")
        
        # =====================================================================
        # Phase 7: Unified Path Validation (Sprint 7 Fix v15)
        # =====================================================================
        logging.info(f"\n{'='*70}")
        logging.info("Phase 7: Unified Path Validation")
        logging.info(f"{'='*70}")
        
        # Merge all candidate paths for Step 2 summary
        all_candidate_paths = candidate_atomic_paths + candidate_syntenic_paths
        
        # Step 1: Full Bait Construction & Path Validation (Sprint 7 Fix v16: Add min_support)
        validated_paths = path_validator.validate_paths_unified(
            candidate_atomic_paths, 
            candidate_syntenic_paths,
            gfa_sequences, 
            args.reads, 
            output_dir, 
            args.prefix,
            args.threads, 
            repeat_clusters,
            boundary_size=getattr(args, 'boundary_size', 3000),
            min_support=getattr(args, 'min_support', 1),
            min_pident=getattr(args, 'min_identity', 0.98) * 100,
            # Sprint 38.5 P-3: window rescue knobs (rescue lives in Phase 7 now)
            rescue_window_size=getattr(args, 'rescue_window_size', 5000),
            rescue_step_size=getattr(args, 'rescue_step_size', 500),
            rescue_pident=getattr(args, 'rescue_pident', 95.0),
        )
        
        # Step 2: Validation Results Summary
        path_validator.log_validation_summary(
            all_candidate_paths, validated_paths
        )
        
        logging.info(f"✅ Phase 7 Complete")
        logging.info("")
        
        # =====================================================================
        # Phase 8: Path Reconstruction + Graph Normalization (Sprint 8 Fix v8.6)
        # =====================================================================
        logging.info(f"\n{'='*70}")
        logging.info("🚄 Sprint 8 Fix v8.6 - Phase 8: Path Reconstruction + Graph Normalization")
        logging.info(f"{'='*70}")
        logging.info("Architecture: Data Unification → Path Analysis → Graph Normalization → Diversity")
        logging.info("")
        
        # Import modules
        from .reconstruct_modules import data_manager, path_reconstructor, graph_normalizer
        
        # Step 0: Data Unification
        logging.info(f"{'='*70}")
        logging.info("Step 0: Data Unification")
        logging.info(f"{'='*70}")
        logging.info("")
        
        try:
            state_manager = data_manager.DataManager(output_dir, args.prefix)
            unified_json_path = os.path.join(output_dir, f"{args.prefix}_final_unified_state.json")
            
            # v9.1: 每次都执行聚合流程
            logging.info("Loading and aggregating from source JSON files...")
            logging.info("")
            
            # 1. 从 5 个源文件加载并聚合
            unified_state_temp = state_manager.load_and_unify()
            
            logging.info("Data aggregation complete:")
            logging.info(f"  - Nodes: {len(unified_state_temp.nodes)}")
            logging.info(f"  - Repeat Units: {len(unified_state_temp.repeat_units)}")
            logging.info(f"  - Total Paths: {len(unified_state_temp.paths)}")
            logging.info(f"  - Nesting relationships: {len(unified_state_temp.nesting_map)}")
            logging.info("")
            
            # 2. 导出为 v9 JSON（单一数据源）
            state_manager.export_unified_state(unified_state_temp, unified_json_path)
            logging.info("")
            
            # 3. 从 v9 JSON 重新加载（确保 Phase 8 Step 1-3 完全依赖单一数据源）
            logging.info("Reloading from v9 JSON (single data source mode)...")
            logging.info("")
            unified_state = state_manager.load_from_unified_json(unified_json_path)
            logging.info("")
            
        except (FileNotFoundError, ValueError) as e:
            logging.error(f"❌ Data unification failed: {e}")
            logging.error("   Skipping Phase 8 analysis")
            return False
        
        # Step 1: Path Analysis
        logging.info(f"{'='*70}")
        logging.info("Step 1: Path Analysis")
        logging.info(f"{'='*70}")
        logging.info("")
        
        # Define Phase 7 output file path
        path_validation_summary = os.path.join(output_dir, f"{args.prefix}_path_validation_summary.tsv")
        
        # ✨ Fix v8.5: Pass preloaded nesting_map, remove internal loading logic
        # ✨ Sprint 10 Fix: Pass min_support for consistent filtering in Phase 8
        # ✨ Sprint 38.5 P-3: BLAST-based rescue moved to Phase 7; Phase 8 now
        #    consumes Rescue_Window_Min/Max_Support columns from the Phase 7
        #    TSV (no longer needs BLAST file handles or window tuning knobs).
        reconstructor = path_reconstructor.PathReconstructor(
            validation_summary_file=path_validation_summary,
            detailed_paths_file=detailed_paths_json,
            unified_state=unified_state,
            nesting_map=unified_state.nesting_map,  # Pass preloaded data directly
            min_support=getattr(args, 'min_support', 10),  # Sprint 10: pass CLI min_support to Phase 8
            output_dir=output_dir,
            prefix=args.prefix,
        )
        reconstructor.load_data()
        recomb_events, ru_summary, split_points = reconstructor.run_two_level_analysis()
        
        # Extract collapsible RU list
        collapsible_rus = reconstructor.get_collapsible_rus()
        
        # ✨ v9.24: Build split_points_matrix in memory (no file export needed)
        split_points_matrix = None
        if split_points and (split_points.get('upstream') or split_points.get('downstream')):
            # Extract pairing information from ru_summary
            all_paired_splits = []
            for ru_id, ru_data in ru_summary.items():
                if ru_data.get('absorbed_by_block') or ru_data.get('normalizer_skip'):
                    continue
                if 'paired_split_matrix' in ru_data and ru_data['paired_split_matrix']:
                    for pair in ru_data['paired_split_matrix']:
                        if isinstance(pair, dict) and 'upstream' in pair and 'downstream' in pair:
                            all_paired_splits.append({
                                'ru_id': ru_id,
                                'upstream': pair['upstream'],
                                'downstream': pair['downstream']
                            })
            
            # Deduplicate pairs
            unique_paired = []
            seen = set()
            for pair in all_paired_splits:
                key = (tuple(pair['upstream']), tuple(pair['downstream']))
                if key not in seen:
                    seen.add(key)
                    unique_paired.append(pair)
            
            # Build matrix data structure in memory
            split_points_matrix = {
                'recombination_pairs': unique_paired,
                'split_points_flat': split_points,
            }
        
        # ✨ v9.1 Fix: Calculate correct recombination event count
        # Count unique recombination RUs from ru_summary (those with paired_split_matrix)
        recomb_ru_count = sum(1 for ru_info in ru_summary.values() 
                             if ru_info.get('paired_split_matrix') and len(ru_info['paired_split_matrix']) > 0)
        
        logging.info(f"✓ Path analysis complete:")
        logging.info(f"  - Total recombination RUs: {recomb_ru_count}")
        logging.info(f"  - RUs with diversity: {len(collapsible_rus)}")
        if split_points:
            logging.info(f"  - Split points identified: {sum(len(coords) for coords in split_points.values())} across multiple nodes")
        logging.info("")
        
        # Step 2: Graph Normalization
        logging.info(f"{'='*70}")
        logging.info("Step 2: Graph Normalization")
        logging.info(f"{'='*70}")
        logging.info("")
        
        min_support = getattr(args, 'min_support', 10)  # Sprint 10 Fix: align fallback with CLI default (10)
        normalization_performed = False
        
        # ✨ v9.24: Use in-memory split_points_matrix (no file I/O needed)
        if collapsible_rus and split_points_matrix:
            normalized_gfa_path = os.path.join(output_dir, f"{args.prefix}_normalized.gfa")
            
            # Initialize GraphNormalizer
            normalizer = graph_normalizer.GraphNormalizer(
                gfa_file=args.gfa,
                split_points_matrix=split_points_matrix,
                unified_state=unified_state,
                min_support=min_support
            )
            
            # Load GFA graph
            normalizer.load_graph()
            
            # Execute normalization (returns cleaned + with_track versions)
            normalized_gfa_content, with_track_content = normalizer.normalize_graph()
            
            # Write normalized GFA (main graph, _copy segments removed)
            with open(normalized_gfa_path, 'w') as f:
                f.write(normalized_gfa_content)
            
            # Write with_track version (retains purged copies for traceability)
            with_track_path = os.path.join(output_dir, f"{args.prefix}_normalized_with_track.gfa")
            with open(with_track_path, 'w') as f:
                f.write(with_track_content)
            
            normalization_performed = True
            logging.info(f"\n✓ Normalized GFA saved to: {normalized_gfa_path}")
            logging.info(f"✓ With-track GFA saved to: {with_track_path}")
            
            # ✨ Fix I: Write unvalidated copies to final_unified_state.json
            if normalizer._unvalidated_copies:
                import json
                unified_json_path = os.path.join(output_dir, f"{args.prefix}_final_unified_state.json")
                if os.path.exists(unified_json_path):
                    with open(unified_json_path, 'r') as f:
                        state_data = json.load(f)
                    if 'repeats' not in state_data:
                        state_data['repeats'] = {}
                    uv_list = []
                    for uvc in normalizer._unvalidated_copies:
                        copy = uvc['copy']
                        uv_list.append({
                            'node_key': copy.get('node_key', copy.get('nodes', [''])[0]),
                            'nodes': copy.get('nodes', []),
                            'copy_type': 'unvalidated',
                            'block_key': uvc.get('block_key', ''),
                            'validation_status': {
                                'total_paths': uvc.get('total_paths', 0),
                                'validated_paths': uvc.get('validated_paths', 0),
                                'reason': 'all_paths_below_min_support'
                            }
                        })
                    state_data['repeats']['unvalidated_copies'] = uv_list
                    with open(unified_json_path, 'w') as f:
                        json.dump(state_data, f, indent=2)
                    logging.info(f"✓ Fix I: Annotated {len(uv_list)} unvalidated copies in unified state JSON")
            logging.info("")
        else:
            # P1 Fix: use distinct filename to avoid implying normalization occurred
            fallback_gfa_path = os.path.join(output_dir, f"{args.prefix}_original_fallback.gfa")
            logging.info("  ℹ No recombination detected or no split points available")
            logging.info("  Copying original GFA as fallback output (no normalization performed)")
            shutil.copy(args.gfa, fallback_gfa_path)
            normalized_gfa_path = fallback_gfa_path
            logging.info(f"  Fallback GFA: {fallback_gfa_path}")
            logging.info("")
        
        # P1 Fix: write normalization status file
        status_file = os.path.join(output_dir, f"{args.prefix}_normalization_status.txt")
        with open(status_file, 'w') as f:
            if normalization_performed:
                f.write("status: NORMALIZED\n")
                f.write(f"output: {os.path.basename(normalized_gfa_path)}\n")
                f.write(f"collapsed_rus: {len(collapsible_rus)}\n")
            else:
                f.write("status: FALLBACK\n")
                f.write(f"output: {os.path.basename(normalized_gfa_path)}\n")
                f.write("reason: No recombination detected or no split points available\n")
        
        logging.info(f"\n✅ Phase 8 Complete:")
        if normalization_performed:
            logging.info(f"  - Collapsed RUs: {len(collapsible_rus)}")
            logging.info(f"  - Output GFA: {normalized_gfa_path}")
        else:
            logging.info(f"  - No recombination detected, original GFA copied as fallback")
            logging.info(f"  - Output GFA (fallback): {normalized_gfa_path}")
        
        # =====================================================================
        # Final Summary
        # =====================================================================
        logging.info(f"\n{'='*70}")
        logging.info("✅ Reconstruction Complete!")
        logging.info(f"{'='*70}\n")
        logging.info(f"📊 Summary:")
        logging.info(f"  - Repeat clusters: {len(repeat_clusters)}")
        logging.info(f"  - Atomic paths: {len(candidate_atomic_paths)}")
        logging.info(f"  - Syntenic paths: {len(candidate_syntenic_paths)}")
        logging.info(f"  - Validated paths: {len(validated_paths)}")
        if collapsible_rus:
            logging.info(f"  - Collapsed RUs: {len(collapsible_rus)}")
            if os.path.exists(normalized_gfa_path):
                logging.info(f"  - Output GFA: {normalized_gfa_path}")
        logging.info("")
        
        # =====================================================================
        # Output Organization
        # =====================================================================
        from .output_manager import OutputManager
        
        output_manager = OutputManager(output_dir, args.prefix)
        organization_success = output_manager.organize_output_directory()
        
        if not organization_success:
            logging.warning("⚠ Output organization failed, but results are still valid")
        
        return True
        
    except Exception as e:
        logging.error(f"\n{'='*70}")
        logging.error(f"❌ Error during reconstruction:")
        logging.error(f"{'='*70}")
        logging.error(f"{type(e).__name__}: {str(e)}")
        logging.error(f"\nTraceback:")
        import traceback
        logging.error(traceback.format_exc())
        return False
    
    finally:
        # Always clean up the scratch work directory we created (it is a unique
        # mkdtemp subdirectory inside scratch_root, so user-specified --work-dir
        # parent directories are NOT removed).
        if 'work_dir' in locals():
            shutil.rmtree(work_dir, ignore_errors=True)
