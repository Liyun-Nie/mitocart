"""
MitoCart Reconstruct Modules - Sprint 6 (5+1 Modular Architecture)

This package contains modularized components for the mitochondrial genome reconstruction pipeline.

Architecture: 5+1 Modular Design
Author: Core Engineer (Cursor Agent)
Date: 2025-12-25

Module Structure (5+1):
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
Layer 0 (Foundation Layer):
  - graph_core: GFA I/O, OrientedSegment, OrientedRegion, common utilities

Layer 1 (Data Processing Layer):
  - repeat_processor: Phase 1-5 complete workflow (Legacy Core)
    * Phase 1: GFA Loading & BLAST
    * Phase 2: HSP Block Identification
    * Phase 3: Repeat Unit Clustering
    * Phase 4: Node Annotation (No Splitting)
    * Phase 5: Atomic Path Generation

Layer 2 (Topology Construction Layer):
  - topology_builder: Phase 6 (Syntenic Block Construction - Sprint 6)

Layer 3 (Validation & Calculation Layer):
  - path_validator: Phase 7 (Unified Validation & Frequency - Sprint 5)

Layer 4 (Analysis & Reconstruction Layer):
  - data_manager: Phase 8 (Data Unification - Sprint 8 Fix v8.0)
  - path_reconstructor: Phase 8 (Path Analysis & Recombination Detection - Sprint 8 Fix v8.2)
  - graph_normalizer: Phase 8 (Graph Normalization - Sprint 10)
  - graph_minimizer: [NOT USED] Superseded by graph_normalizer (Sprint 8 Fix v8.0)
  - diversity_analyzer: [NOT USED] Planned but not integrated (Sprint 8 Fix v8.0)

Layer 5 (Visualization Layer):
  - visualization: Statistics and plotting
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

Design Philosophy:
  - Phase 1-5: Treat as a stable "Legacy Core" (fully retained)
  - Phase 6-8: Sprint 5 new architecture (modular implementation)
  - KISS Principle: Simple, direct, maintainable
  - Zero Bridging: Eliminate function bridging complexity
"""

__version__ = "8.2.0"
__sprint__ = "Sprint 8 Fix v8.2 - Graph Normalization Fix"
__architecture__ = "5+1 Modular Design + Phase 8 Refactor (PathReconstructor + GraphMinimizer)"

# Module exports (5+1 + Phase 8 Refactor)
__all__ = [
    'graph_core',
    'repeat_processor',
    'topology_builder',
    'path_validator',
    'data_manager',
    'path_reconstructor',
    'graph_normalizer',
    'visualization',
    # Not used in current pipeline; retained for potential future use:
    # 'graph_minimizer',
    # 'diversity_analyzer',
]

# Import modules for easier access
from . import graph_core
from . import repeat_processor
from . import topology_builder
from . import path_validator
from . import data_manager
from . import path_reconstructor
from . import graph_normalizer
from . import visualization

