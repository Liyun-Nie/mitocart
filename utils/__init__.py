"""
MitoCart Utils Package

This package contains modularized components of the MitoCart toolkit for 
mitochondrial genome assembly graph assessment and visualization.

Top-level Modules:
- common: Common utility functions used across multiple modules
- path_utils: Shared path validation utilities (used by assess and reconstruct)
- assess: Assessment workflow entry point
- reconstruct: Reconstruction workflow entry point

Specialized Packages:
- assess_modules: Assessment-specific modules
  - assess_path: Path assessment using Hub-First Model
  - assess_gene: Gene completeness assessment
  - assess_graph: Graph topology assessment with Bandage visualization
  - prune: Graph pruning based on path support
  - visualize: Depth plot visualization
  
- reconstruct_modules: Reconstruction-specific modules
  - graph_core: Core graph operations
  - repeat_processor: Repeat detection and processing
  - topology_builder: Syntenic block construction
  - path_validator: Path validation and frequency analysis
  - path_reconstructor: Path reconstruction and recombination analysis
  - graph_normalizer: Graph normalization (Phase 8 Step 2)
  - data_manager: Data model unification
  - graph_minimizer: [NOT USED] Superseded by graph_normalizer
  - diversity_analyzer: [NOT USED] Planned but not integrated
  - visualization: Reconstruction visualization

Architecture:
- Two main workflows: assess (quality assessment) and reconstruct (genome reconstruction)
- Shared utilities at the top level (common, path_utils)
- Specialized modules organized in dedicated packages
- Clear separation of concerns and module independence
"""

__version__ = "0.9.0"
__author__ = "MitoCart Development Team"