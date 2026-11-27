#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
MitoCart Output Manager Module

This module provides functionality to organize output files into a hierarchical
directory structure based on pipeline phases, improving user experience and
file navigation.

Version: 1.0.0
Date: 2026-01-27
"""

import os
import shutil
import logging
import glob
from collections import defaultdict
from typing import Dict, List, Set


class OutputManager:
    """
    Manages output directory organization for MitoCart reconstruction workflow.
    
    Organizes files into phase-based subdirectories:
    - phase1-4_feature_extraction/
    - phase5-6_path_construction/
    - phase7_path_validation/
    - phase8_final_output/
    
    The main log file (mitocart_reconstruct.log) remains in the root directory.
    """
    
    def __init__(self, output_dir: str, prefix: str):
        """
        Initialize OutputManager.
        
        Args:
            output_dir: Path to the output directory
            prefix: Sample prefix used in file naming
        """
        self.output_dir = output_dir
        self.prefix = prefix
        
        # Define directory structure
        self.subdirs = {
            'phase1-4': 'phase1-4_feature_extraction',
            'phase5-6': 'phase5-6_path_construction',
            'phase7': 'phase7_path_validation',
            'phase7_blast_db': 'phase7_path_validation/blast_db',
            'phase8': 'phase8_final_output'
        }
    
    def organize_output_directory(self) -> bool:
        """
        Main function to organize output directory.
        
        Moves files from flat structure to hierarchical phase-based structure.
        Main log file (mitocart_reconstruct.log) remains in root directory.
        
        Returns:
            bool: True if successful, False otherwise
        """
        try:
            # ✨ v9.24: Simplified logging - minimal output
            
            # Step 1: Create directory structure
            self._create_directory_structure()
            
            # Step 2: Get file mapping
            file_mapping = self._get_file_mapping()
            
            # Step 3: Move files
            moved_count = 0
            skipped_count = 0
            
            for pattern, dest_subdir in file_mapping.items():
                # Skip main log file
                if pattern == 'mitocart_reconstruct.log':
                    continue
                
                result = self._move_files(pattern, dest_subdir)
                moved_count += result['moved']
                skipped_count += result['skipped']
            
            logging.info(f"\n✓ Output organized: {moved_count} files into 4 phase-based directories")
            
            return True
            
        except Exception as e:
            logging.error(f"✗ Failed to organize output: {e}")
            import traceback
            logging.error(traceback.format_exc())
            return False
    
    def _create_directory_structure(self) -> None:
        """Create all subdirectories."""
        # ✨ v9.24: Simplified logging
        for key, subdir in self.subdirs.items():
            full_path = os.path.join(self.output_dir, subdir)
            os.makedirs(full_path, exist_ok=True)
    
    def _get_file_mapping(self) -> Dict[str, str]:
        """
        Get mapping from file patterns to destination subdirectories.
        
        Returns:
            Dict mapping file patterns to destination paths
        """
        return {
            # Phase 1-4: Feature Extraction
            f'{self.prefix}_phase1_existing_paths.tsv': self.subdirs['phase1-4'],
            f'{self.prefix}_blast_hits.tsv': self.subdirs['phase1-4'],
            f'{self.prefix}_blast_hits_filtered.tsv': self.subdirs['phase1-4'],
            f'{self.prefix}_blast_hits_deduplicated.tsv': self.subdirs['phase1-4'],
            f'{self.prefix}_blast_hits_hsp_blocks.tsv': self.subdirs['phase1-4'],
            f'{self.prefix}_repeat_clusters.json': self.subdirs['phase1-4'],
            f'{self.prefix}_repeat_clusters.fasta': self.subdirs['phase1-4'],
            f'{self.prefix}_repeat_consensus.fasta': self.subdirs['phase1-4'],
            f'{self.prefix}_repeat_heatmap.tsv': self.subdirs['phase1-4'],
            f'{self.prefix}_repeat_heatmap.pdf': self.subdirs['phase1-4'],
            f'{self.prefix}_node_annotations.json': self.subdirs['phase1-4'],
            
            # Phase 5-6: Path Construction
            f'{self.prefix}_detailed_paths.json': self.subdirs['phase5-6'],
            f'{self.prefix}_ru_nesting_map.json': self.subdirs['phase5-6'],
            f'{self.prefix}_full_baits.fasta': self.subdirs['phase5-6'],
            
            # Phase 7: Path Validation
            f'{self.prefix}_path_validation_summary.tsv': self.subdirs['phase7'],
            f'{self.prefix}_path_validation_details.json': self.subdirs['phase7'],
            f'{self.prefix}_path_validation_baits.fasta': self.subdirs['phase7'],
            f'{self.prefix}_path_validation.blast': self.subdirs['phase7'],
            f'{self.prefix}_blastn.log': self.subdirs['phase7'],
            
            # Phase 7: BLAST Database files
            f'{self.prefix}_baits_db.ndb': self.subdirs['phase7_blast_db'],
            f'{self.prefix}_baits_db.nhr': self.subdirs['phase7_blast_db'],
            f'{self.prefix}_baits_db.nin': self.subdirs['phase7_blast_db'],
            f'{self.prefix}_baits_db.not': self.subdirs['phase7_blast_db'],
            f'{self.prefix}_baits_db.nsq': self.subdirs['phase7_blast_db'],
            f'{self.prefix}_baits_db.ntf': self.subdirs['phase7_blast_db'],
            f'{self.prefix}_baits_db.nto': self.subdirs['phase7_blast_db'],
            f'{self.prefix}_makeblastdb.log': self.subdirs['phase7_blast_db'],
            
            # Phase 8: Final Output
            f'{self.prefix}_final_unified_state.json': self.subdirs['phase8'],
            f'{self.prefix}_normalized.gfa': self.subdirs['phase8'],
            f'{self.prefix}_normalized_with_track.gfa': self.subdirs['phase8'],
            f'{self.prefix}_original_fallback.gfa': self.subdirs['phase8'],
            f'{self.prefix}_normalization_status.txt': self.subdirs['phase8'],
            f'{self.prefix}_node_diversity.tsv': self.subdirs['phase8'],
            f'{self.prefix}_graph_diversity_metrics.json': self.subdirs['phase8'],
        }
    
    def _get_semantic_filename(self, original_name: str) -> str:
        """
        Convert original filename to semantic name by removing sample prefix.
        
        Args:
            original_name: Original filename with prefix (e.g., "Oryza_sativa_blast_hits.tsv")
            
        Returns:
            Semantic filename without prefix (e.g., "blast_hits.tsv")
        """
        # Remove prefix and leading underscore
        if original_name.startswith(f"{self.prefix}_"):
            return original_name[len(self.prefix) + 1:]
        return original_name
    
    def _move_files(self, pattern: str, dest_subdir: str) -> Dict[str, int]:
        """
        Move files matching pattern to destination subdirectory and rename to semantic name.
        
        Args:
            pattern: File name or pattern to match
            dest_subdir: Destination subdirectory path
            
        Returns:
            Dict with 'moved' and 'skipped' counts
        """
        moved = 0
        skipped = 0
        
        # Construct source path
        src_path = os.path.join(self.output_dir, pattern)
        
        # Check if file exists
        if not os.path.exists(src_path):
            skipped += 1
            return {'moved': moved, 'skipped': skipped}
        
        # Get semantic filename (remove prefix)
        original_name = os.path.basename(pattern)
        semantic_name = self._get_semantic_filename(original_name)
        
        # Construct destination path with semantic name
        dest_dir = os.path.join(self.output_dir, dest_subdir)
        dest_path = os.path.join(dest_dir, semantic_name)
        
        # Move and rename file
        try:
            shutil.move(src_path, dest_path)
            # ✨ v9.24: Simplified logging - no detailed move/rename messages
            logging.debug(f"  Moved: {original_name} → {dest_subdir}/{semantic_name}")
            moved += 1
        except Exception as e:
            logging.warning(f"  ✗ Failed to move {original_name}: {e}")
            skipped += 1
        
        return {'moved': moved, 'skipped': skipped}


# ==============================================================================
# Module Information
# ==============================================================================

__all__ = ['OutputManager']
__version__ = '1.0.0'
__author__ = 'MitoCart Development Team'
__description__ = 'Output Manager Module - Hierarchical Directory Organization'
