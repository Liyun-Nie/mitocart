"""
MitoCart Assessment Modules Package (L1–L5 three-axis architecture)

User-facing entry point: ``assess graph``. L5 writes native three-axis
node disposition; HTML is a reader of the same L5Result objects.

Modules:
- assess_graph:       L1–L5 orchestrator and HTML report
- assess_segment:     Read preparation (length filter, BLAST DB, sanity check)
- node_continuity:    L3 node-path assessment
- node_diagnostics:   Unique-fraction and supporting L5 evidence tables
- l5_threelayer:      Native L5 classifier, 35-column writer, replay
- assess_gene:        Gene completeness assessment (tblastn)
- prune:              Graph pruning based on path support evidence
- linearize:          Graph linearization via auto-doubling of repeat hubs
- visualize:          Depth plot visualization for individual nodes
- scoring:            Three-state PASS/WARN/FAIL module grading
- report_template:    HTML + assess_data.txt + summary.txt
- graph_model:        Central graph data structure (L1 topology → L3 blame)
"""

from .. import __version__
__author__ = "MitoCart Development Team"

from .assess_gene import run_assess_gene_completeness
from .assess_graph import run_assess_graph
from .graph_model import GraphModel
from .prune import run_prune_graph
from .linearize import run_linearize_graph
from .visualize import run_visualize_depthplot

__all__ = [
    'run_assess_gene_completeness',
    'run_assess_graph',
    'GraphModel',
    'run_prune_graph',
    'run_linearize_graph',
    'run_visualize_depthplot',
]
