#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Native L5 three-axis classifier, evidence adapter, 35-column writer, replay.

Ported from the downstream V4/V5 oracle
(``project_analysis/MT-tools-evaluation/scripts/analysis/l5/``) into MitoCart
ASSESS. Product code reads native L1–L4 + L-A2 UF + GFA only.

Architecture invariants (do not violate):

1. Attribution vocabulary is closed at four codes. Do not collapse to three
   codes or restore SPACER / OFF_MAIN / NUMT_SUSPECT / PLASTID_CONTAMINANT.
2. ``off_main_flag`` is a historical enum value only. It does not mean
   main-graph membership and must not participate in any judgement.
3. Three-axis NUCLEAR depth_ratio threshold is DEPTH_RATIO_SUSPECT_LOW=0.20.
   This is intentionally not unified with native Phase A HIGH=5.00.
4. unique_fraction retains BLAST, k-mer fallback, closed method/status
   vocabularies, and full-precision persistence. Missing free-node UF is a
   hard failure (no default 1.0).
5. report_template HTML and the 35-column machine table consume the same
   L5Result objects. Do not keep a second Suggested-action classifier.
"""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import os
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

from ..common import parse_gfa

# ---------------------------------------------------------------------------
# Closed vocabularies
# ---------------------------------------------------------------------------

TOPOLOGY_CODES = (
    "TOPOLOGY_REDUNDANT",
    "TOPOLOGY_UNRESOLVED",
    "TOPOLOGY_RESOLVED",
)

PHENOMENON_SEQUENCE_CODES = (
    "UNSUPPORTED",
    "LOW_SUPPORT",
    "DISCONTINUOUS",
    "HET_UNRESOLVED",
    "HET_POLYMORPHISM",
)

PHENOMENON_STRUCTURE_CODES = (
    "CONFIG_LOSS",
    "ALT_CONFIG",
    "JUNCTION_GAP",
    "ADJACENT_WARN",
)

# Append order used by classify_origin_sequence (not the dominant-attribution
# tie-break order; see ORIGIN_DOMINANT_TIEBREAK).
ORIGIN_SEQUENCE_CODES = (
    "PLASTID_MIXIN_SUSPECT",
    "PUTATIVE_INDEPENDENT_MT_COMPONENT",
    "INCOMPLETE_MT_FRAGMENT",
    "NUCLEAR_MIXIN_SUSPECT",
)

# Contract §9.4 / §12: dominant_attribution tie-break.
ORIGIN_DOMINANT_TIEBREAK = (
    "NUCLEAR_MIXIN_SUSPECT",
    "PLASTID_MIXIN_SUSPECT",
    "PUTATIVE_INDEPENDENT_MT_COMPONENT",
    "INCOMPLETE_MT_FRAGMENT",
)

ORIGIN_INFERENCE_STATUSES = ("NOT_APPLICABLE", "SUPPORTED", "ORIGIN_UNRESOLVED")

IDENTITY_CODES = ("MT_only", "PT_only", "MT_PT_ABSENT", "MT_PT_DUAL")
COMPONENT_GENE_CONTENT_VOCAB = frozenset(
    {"MT_PT_DUAL", "MT_ONLY", "PT_ONLY", "NO_GENE"}
)
DISPOSITIONS = ("KEEP", "REVIEW", "REMOVE")
REVIEW_PRIORITIES = ("PRIMARY", "SECONDARY", "")

UF_METHODS = frozenset({"blast", "kmer", "none"})
UF_STATUSES = frozenset({
    "ok",
    "blast_unavailable",
    "makeblastdb_failed",
    "blastn_failed",
    "skipped",
})

_SEQUENCE_RED_FLAGS = frozenset({"UNSUPPORTED", "DISCONTINUOUS"})
_STRUCTURE_RED_FLAGS = frozenset({"JUNCTION_GAP"})

# Single definition point for the three-axis NUCLEAR gate (contract §9.5).
# Native Phase A HIGH=5.00 remains a separate constant and must not be unified.
DEPTH_RATIO_SUSPECT_LOW = 0.20

SEQUENCE_PROBLEM_TAGS = frozenset(
    {"UNSUPPORTED", "LOW_SUPPORT", "DISCONTINUOUS", "HET_UNRESOLVED"}
)
STRUCTURE_PROBLEM_TAGS = frozenset({"JUNCTION_GAP", "ADJACENT_WARN"})
_INTRINSIC_CORE_DEFECTS = frozenset(
    {"UNSUPPORTED", "LOW_SUPPORT", "DISCONTINUOUS", "HET_UNRESOLVED"}
)
_CONFIG_RU = frozenset({"CONFIG_LOSS", "ALT_CONFIG"})
_ISOLATED_DANGLING = frozenset({"isolated", "dangling"})
_OFF_TOPOLOGY_LIKE = frozenset(
    {"isolated", "dangling", "self_loop", "self_loop_node", "self_loop_simple"}
)
_SEVERITY = {"REMOVE": 2, "REVIEW": 1, "KEEP": 0}

FORBIDDEN_ORIGIN_NAMES = frozenset(
    {
        "OFF_MAIN_REDUNDANT",
        "UNRESOLVED_REPEAT_COPY",
        "CONFIG_SWAP",
        "JUNCTION_GAP",
        "CONFIG_AMBIGUITY",
        "MT_PT_DUAL",
        "PLASTID_CONTAMINANT",
        "PLASTID_AMBIGUOUS",
        "MT_PT_DUAL_ORIGIN",
        "CONTAMINATION_NON_MT",
        "RETAINED_MT_COPY",
        "SPACER",
        "CHIMERA_SUSPECT",
        "BENIGN_LOW_WINDOW",
        "POLYMORPHISM",
        "ALT_RECOMB_CONFIG",
        "LOCAL_MISASSEMBLY_SUSPECT",
        "UNBRIDGED_JUNCTION_SUSPECT",
        "NUMT_SUSPECT",
        "PLASTID_CONTAMINATION_SUSPECT",
        "OFF_MAIN",
        "OFF_MAIN_RETAINED",
        "WARN_OFF_MAIN",
        "REMOVE_CANDIDATE",
        "PRIMARY REVIEW",
    }
)

FORBIDDEN_PRODUCT_TOKENS = (
    "SPACER",
    "OFF_MAIN",
    "WARN_OFF_MAIN",
    "OFF_MAIN_RETAINED",
    "REMOVE_CANDIDATE",
)

_D1_NORMALIZE = {
    "PASS_SUPPORT": "PASS_SUPPORT",
    "WARN_LOW_SUPPORT": "LOW_SUPPORT",
    "WARN_NO_SUPPORT": "NO_SUPPORT",
}
_D2_DISCONT_CODES = frozenset(
    {
        "WARN_ZERO_WINDOWS",
        "WARN_DISCONTINUOUS",
        "WARN_LOW_COVERAGE_WINDOWS",
        "WARN_INSUFFICIENT_COVERAGE",
        "WARN_BOUNDARY_PARTIAL",
        "EDGE_DEPLETED",
    }
)
BENIGN_HET = frozenset({"NO_ALT_HAPLOTYPE", "NO_DATA", "NO_ALIGNED_READS", ""})
_ALT_COHERENCE_HIGH = 0.8
_HET_SEV = {
    "ALT_HAPLOTYPE_MAJOR": 4,
    "ALT_HAPLOTYPE_MINOR": 3,
    "NO_ALT_HAPLOTYPE": 1,
    "NO_DATA": 0,
    "NO_ALIGNED_READS": 0,
    "": 0,
}
_SUPP_SEV = {"PASS_SUPPORT": 1, "WARN_LOW_SUPPORT": 2, "WARN_NO_SUPPORT": 3}
_ROLE_RANK = {"SELF": 3, "SHARED": 2, "MIRROR": 1, "UNRESOLVED": 0}
_NUMT_CORE = frozenset(
    {"UNSUPPORTED", "LOW_SUPPORT", "DISCONTINUOUS", "HET_UNRESOLVED"}
)
_SEAM_SPLIT = re.compile(r"[,\s]+")
_GFA_LINE_RE = re.compile(r"GFA file:\s*(.+)$")

V5_LONG_COLS = [
    "tool",
    "species",
    "node_id",
    "sample_l2_grade",
    "sample_l2_complete_count",
    "sample_l2_missing_count",
    "sample_l2_total_expected",
    "graph_median_depth",
    "l3_threshold_floored",
    "component_id",
    "component_size",
    "component_length_bp",
    "component_gc",
    "component_mt_genes",
    "component_gene_content",
    "component_depth_ratio",
    "node_type",
    "n_complete_mt_genes",
    "n_complete_pt_genes",
    "node_length_bp",
    "identity_code",
    "depth_ratio",
    "phenomenon_topology",
    "phenomenon_sequence",
    "phenomenon_structure",
    "disposition_recommend",
    "risk_annotation",
    "origin_sequence",
    "origin_inference_status",
    "origin_evidence_tier",
    "seam_gap_peers",
    "seam_gap_degree",
    "adjacent_warn_peers",
    "linkage_role",
    "review_priority",
]

SAMPLE_DIAGNOSIS_COLS = [
    "sample",
    "overall_grade",
    "n_keep",
    "n_review",
    "n_remove",
    "dominant_attribution",
]

REPLAY_SCHEMA = "LD_LA5_REPLAY_V1"

EXPECTED_FINGERPRINT_REQUIRED_FIELDS = (
    "schema_version",
    "candidate_commit",
    "sample",
    "taxon",
    "tool_label",
    "parameters",
    "database_id",
    "database_manifest_sha256",
    "files",
    "gfa",
    "generated_at",
    "output_dir",
)

DATABASE_MANIFEST_SCHEMA = "LD_LA5_DATABASE_MANIFEST_V1"
DATABASE_MANIFEST_FILENAME = "LD_LA5_DATABASE_MANIFEST.json"
DATABASE_INVENTORY_ALGORITHM = (
    "canonical_rglob_relpath_tab_bytes_tab_sha256_posix_sorted_utf8_exclude_manifest"
)
BUILTIN_DATABASE_ID = "builtin:mitoCart/database"
DATABASE_MANIFEST_REQUIRED_FIELDS = (
    "schema_version",
    "database_id",
    "inventory_algorithm",
    "file_count",
    "total_bytes",
    "inventory_sha256",
)

FINGERPRINT_RELPATHS = (
    "L1/L1_node_components.tsv",
    "L1/L1_node_unique_fraction.tsv",
    "L2/L2_node_gene_evidence.tsv",
    "L2/l2_gene_summary.json",
    "L2/L2_plastid_detection_status.txt",
    "L3/L3_node_interior.tsv",
    "L3/L3_graph_synthesis.tsv",
    "L3/L3_path_junction.tsv",
    "L3/L3_junction_continuity.tsv",
    "L3/L3_window_heterogeneity.tsv",
    "L3/l3_assessment.json",
    "L4/l4_diversity_summary.json",
    "L4/L4_diversity_summary.tsv",
    "L4/assess_repeat_clusters.json",
)

OUTPUT_MANIFEST_SCHEMA = "LD_LA5_OUTPUT_MANIFEST_V3"
OUTPUT_MANIFEST_NAME = "output_manifest.json"
AUTHORITATIVE_USER_RELPATHS = (
    "assessment_report.html",
    "overall_score.tsv",
    "output_manifest.json",
    "L1/L1_node_components.tsv",
    "L1/L1_node_unique_fraction.tsv",
    "L2/L2_node_gene_evidence.tsv",
    "L2/l2_gene_summary.json",
    "L3/L3_node_interior.tsv",
    "L3/L3_graph_synthesis.tsv",
    "L3/l3_assessment.json",
    "L4/l4_diversity_summary.json",
    "L5/L5_node_disposition.tsv",
    "L5/L5_sample_diagnosis.tsv",
    "L5/ld_la5_replay_manifest.json",
)
SUPPORTING_USER_RELPATHS = (
    "mitocart_graph_assess.log",
    "assess_data.txt",
    "summary.txt",
    "warnings.tsv",
    "assess_help.html",
    "L1/graph_metrics.tsv",
    "L1/l1_summary.json",
    "L2/gene_completeness.tsv",
    "L2/gene_coordinates.tsv",
    "L2/L2_plastid_detection_status.txt",
    "L3/L3_path_junction.tsv",
    "L3/L3_junction_continuity.tsv",
    "L3/L3_window_heterogeneity.tsv",
    "L3/L3_assessment.tsv",
)
SUPPORTING_CONDITIONAL_RELPATHS = (
    "L1/bandage_graph.svg",
    "L2/bandage_genes.svg",
    "L2/gene_heatmap.svg",
    "L2/gene_completeness_summary.txt",
    "L2/mitocart_gene_assess.log",
    "L3/L3_spanning_frontier.tsv",
    "L3/l3_bait_metrics.json",
    "L3/l3_node_colors.csv",
    "L3/bandage_l3_quality.svg",
    "L4/L4_diversity_summary.tsv",
    "L4/assess_repeat_clusters.json",
    "L4/bandage_repeats.svg",
)
REQUIRED_NATIVE_FILE_RELPATHS = (
    "L3/D2_window_details.tsv",
    "L3/L3_depth_continuity.tsv",
    "L3/L3_read_support.tsv",
    "L3/R_FL_read_ids.tsv",
    "L3/R_SP_read_ids.tsv",
    "L4/l4_detailed.log",
)
REQUIRED_NATIVE_DIR_RELPATHS = (
    "L3/blast_evidence",
    "L3/depth_plots",
)
REQUIRED_NATIVE_RELPATHS = REQUIRED_NATIVE_FILE_RELPATHS + REQUIRED_NATIVE_DIR_RELPATHS
CONDITIONAL_NATIVE_DIR_RELPATHS = (
    "L3/L3_heterogeneity",
    "L3/read_ids",
    "L4/phase1-4_feature_extraction",
    "L4/phase5-6_path_construction",
    "L4/phase7_path_validation",
    "L4/phase8_final_output",
)
FORBIDDEN_DEFAULT_RELPATHS = (
    "audit",
    "L5/L5_node_verdict.tsv",
    "L5/unified_diagnostics.tsv",
    "L5/node_diagnostics.tsv",
    "L5/gene_query.fasta",
    "L5/repeat_query.fasta",
    "L3/hub_path_summary.tsv",
)
FORBIDDEN_DEFAULT_DIR_RELPATHS = (
    "audit",
)
FORBIDDEN_PREFIXES = (
    "audit/",
    "mitocart_assess_graph_",
)
DROP_ALWAYS_RELPATHS = (
    "audit",
    "L5/L5_node_verdict.tsv",
    "L3/hub_path_summary.tsv",
    "L5/unified_diagnostics.tsv",
    "L5/node_diagnostics.tsv",
    "L5/gene_query.fasta",
    "L5/repeat_query.fasta",
    "gene_query.fasta",
    "repeat_query.fasta",
)
SCRATCH_DIR_PREFIXES = (
    "mitocart_assess_graph_",
    "mitocart_phase1-5_",
)
# Native evidence kept in L1–L5; former audit relocation lists are retired.
NATIVE_EVIDENCE_FILE_RELPATHS = REQUIRED_NATIVE_FILE_RELPATHS
NATIVE_EVIDENCE_DIR_RELPATHS = (
    REQUIRED_NATIVE_DIR_RELPATHS + CONDITIONAL_NATIVE_DIR_RELPATHS
)

PT_PATCH_NAME = "L2_node_gene_evidence_pt_patch.tsv"


class L5ContractError(Exception):
    """Fatal L5 contract violation. Callers must not write a partial product."""


# ---------------------------------------------------------------------------
# identity / formatting
# ---------------------------------------------------------------------------

PRODUCT_TOOL_LABEL = "mitocart"
BUILD_COMMIT_FILENAMES = ("_build_commit.txt", "BUILD_COMMIT")


def package_root() -> Path:
    """mitoCart checkout root (directory that contains MitoCart.py)."""
    return Path(__file__).resolve().parents[2]


def canonical_sample_id(gfa_path: Union[str, Path] = "", explicit: str = "") -> str:
    """Single product sample_id: explicit override, else GFA filename stem."""
    text = (explicit or "").strip()
    if text:
        return text
    if not gfa_path:
        return ""
    return os.path.splitext(os.path.basename(str(gfa_path)))[0]


def _git_head(repo_dir: Union[str, Path]) -> str:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(repo_dir), "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
            timeout=5,
        )
    except (OSError, subprocess.SubprocessError):
        return ""
    return out.decode("utf-8", "replace").strip()


def _build_commit_from_metadata(repo_dir: Union[str, Path]) -> str:
    root = Path(repo_dir)
    for name in BUILD_COMMIT_FILENAMES:
        path = root / name
        if not path.is_file():
            continue
        try:
            line = path.read_text(encoding="utf-8").strip().splitlines()[0].strip()
        except OSError:
            continue
        if line:
            return line
    return (os.environ.get("MITOCART_COMMIT") or "").strip()


def resolve_candidate_commit(
    explicit: str = "",
    repo_dir: Optional[Union[str, Path]] = None,
) -> str:
    """Runner explicit value, else git HEAD, else install-package build metadata."""
    text = (explicit or "").strip()
    if text:
        return text
    root = Path(repo_dir) if repo_dir else package_root()
    head = _git_head(root)
    if head:
        return head
    return _build_commit_from_metadata(root)


def identity_code(mt: int, pt: int) -> str:
    """Node identity from complete mt/pt gene counts (not component four-state)."""
    if mt >= 1 and pt == 0:
        return "MT_only"
    if pt >= 1 and mt == 0:
        return "PT_only"
    if mt == 0 and pt == 0:
        return "MT_PT_ABSENT"
    return "MT_PT_DUAL"


def format_depth_ratio(dr: Optional[float]) -> str:
    if dr is None:
        return ""
    if float(dr) == int(dr):
        return str(int(dr))
    return str(dr)


def _blank_zero(value: Any) -> Any:
    """Match frozen V5 serialization: numeric zero becomes an empty cell."""
    if value is None or value == "":
        return ""
    if value == 0 or value == "0":
        return ""
    return value


def join_semi(values: Sequence[str]) -> str:
    return ";".join(str(v) for v in values if v)


def _tags(value: Union[str, Sequence[str], None]) -> List[str]:
    if value is None:
        return []
    if isinstance(value, str):
        return [t for t in value.split(";") if t]
    return [str(t) for t in value if t]


def _strip_orient(nid: str) -> str:
    s = (nid or "").strip()
    if s.endswith("+") or s.endswith("-"):
        return s[:-1]
    return s


def _truthy(v: Any) -> bool:
    if isinstance(v, bool):
        return v
    s = str(v or "").strip().lower()
    return s in {"1", "true", "yes", "t"}


def _rollup_junctions_warn(v: Any) -> bool:
    if isinstance(v, bool):
        return v
    s = str(v or "").strip()
    if not s:
        return False
    if s.lower() in {"false", "0", "no", "n"}:
        return False
    if s.lower() in {"true", "1", "yes", "t"}:
        return True
    return True


def natural_node_id_key(node_id: str):
    m = re.search(r"(\d+)", str(node_id))
    return (int(m.group(1)) if m else 10 ** 9, str(node_id))


def disposition_sort_key(row: Dict[str, Any]) -> Tuple:
    disp = row.get("disposition_recommend", "KEEP")
    pri = row.get("review_priority", "") or ""
    if disp == "REMOVE":
        group = 0
    elif disp == "REVIEW" and pri == "PRIMARY":
        group = 1
    elif disp == "REVIEW":
        group = 2
    else:
        group = 3
    return (group, natural_node_id_key(str(row.get("node_id", ""))))


# ---------------------------------------------------------------------------
# Het helpers (oracle)
# ---------------------------------------------------------------------------

def _het_flags(n: Any) -> Tuple[bool, bool, bool, bool]:
    e1 = bool(getattr(n, "het_in_ru_span", False))
    e2 = bool(getattr(n, "has_supported_swapped_path", False))
    e3 = bool(getattr(n, "d2_zero_or_discont", False))
    e4 = bool(getattr(n, "alt_coherence_high", False))
    return e1, e2, e3, e4


def _config_ru_reliable(n: Any) -> bool:
    return not bool(getattr(n, "junction_warn", False))


def _het_explained_by_config_ru(n: Any) -> bool:
    e1, e2, _, _ = _het_flags(n)
    return e1 and e2 and _config_ru_reliable(n)


def _is_het_polymorphism(n: Any) -> bool:
    het_raw = getattr(n, "het_verdict", "") or ""
    if het_raw != "ALT_HAPLOTYPE_MINOR":
        return False
    e1, e2, e3, e4 = _het_flags(n)
    return (not e1) and (not e2) and (not e3) and e4


def _has_real_het(n: Any) -> bool:
    return (getattr(n, "het_verdict", "") or "") in (
        "ALT_HAPLOTYPE_MINOR",
        "ALT_HAPLOTYPE_MAJOR",
    )


# ---------------------------------------------------------------------------
# T / S / origin / disposition (oracle, unmodified semantics)
# ---------------------------------------------------------------------------

def classify_topology(n: Any) -> Tuple[str, str]:
    node_type = getattr(n, "node_type", "") or ""
    if node_type in ("isolated", "dangling"):
        if getattr(n, "unique_fraction", None) == 0:
            return "TOPOLOGY_REDUNDANT", "REMOVE"
        return "TOPOLOGY_UNRESOLVED", "REVIEW"
    return "TOPOLOGY_RESOLVED", "KEEP"


def classify_phenomenon_sequence(n: Any) -> List[str]:
    tags: List[str] = []
    d1 = getattr(n, "d1", "") or ""
    if d1 == "NO_SUPPORT":
        tags.append("UNSUPPORTED")
    if d1 == "LOW_SUPPORT":
        tags.append("LOW_SUPPORT")
    if bool(getattr(n, "d2_discontinuous", False)):
        tags.append("DISCONTINUOUS")
    if _has_real_het(n) and not _het_explained_by_config_ru(n):
        if _is_het_polymorphism(n):
            tags.append("HET_POLYMORPHISM")
        else:
            tags.append("HET_UNRESOLVED")
    return tags


def classify_phenomenon_structure(n: Any) -> List[str]:
    tags: List[str] = []
    if _has_real_het(n):
        e1, e2, _, _ = _het_flags(n)
        if e1 and e2:
            for cls in getattr(n, "ru_config_classes", None) or []:
                if cls in _CONFIG_RU and cls not in tags:
                    tags.append(cls)
            if not any(t in _CONFIG_RU for t in tags):
                tags.append("CONFIG_LOSS")
    for cls in getattr(n, "ru_config_classes", None) or []:
        if cls in _CONFIG_RU and cls not in tags:
            tags.append(cls)
    if bool(getattr(n, "junction_warn", False)):
        tags.append("JUNCTION_GAP")
    if getattr(n, "warn_adjacent", ""):
        tags.append("ADJACENT_WARN")
    return tags


def sequence_has_problem(seq_tags: Sequence[str]) -> bool:
    return any(t in SEQUENCE_PROBLEM_TAGS for t in seq_tags)


def structure_has_problem(struct_tags: Sequence[str]) -> bool:
    return any(t in STRUCTURE_PROBLEM_TAGS for t in struct_tags)


def classify_s_layer(seq_tags: Sequence[str], struct_tags: Sequence[str]) -> str:
    seq_problem = sequence_has_problem(seq_tags)
    struct_problem = structure_has_problem(struct_tags)
    if seq_problem and struct_problem:
        return "REMOVE"
    if seq_problem or struct_problem:
        return "REVIEW"
    return "KEEP"


def classify_origin_sequence(
    n: Any,
    seq_tags: Sequence[str],
    struct_tags: Sequence[str],
    t_disp: str,
    s_disp: str,
) -> List[str]:
    tags: List[str] = []
    ic = getattr(n, "identity_code", "") or ""
    seq_set = set(seq_tags)
    struct_set = set(struct_tags)
    component_gene_content = getattr(n, "component_gene_content", "") or ""

    r1_node_scoped = ic == "PT_only" and bool(
        (seq_set & _SEQUENCE_RED_FLAGS) or (struct_set & _STRUCTURE_RED_FLAGS)
    )
    r2_component_scoped = component_gene_content == "PT_ONLY"
    if r1_node_scoped or r2_component_scoped:
        tags.append("PLASTID_MIXIN_SUSPECT")

    self_contained = bool(getattr(n, "self_contained", False))
    sample_l2_grade = (getattr(n, "sample_l2_grade", "") or "").strip().upper()
    if (
        t_disp == "REVIEW"
        and s_disp == "KEEP"
        and ic == "MT_only"
        and self_contained
    ):
        if sample_l2_grade == "FAIL":
            tags.append("INCOMPLETE_MT_FRAGMENT")
        else:
            tags.append("PUTATIVE_INDEPENDENT_MT_COMPONENT")

    depth_ratio = getattr(n, "depth_ratio", None)
    config_ru_reliable_flag = bool(struct_set & _CONFIG_RU) and _config_ru_reliable(n)
    if (
        depth_ratio is not None
        and depth_ratio < DEPTH_RATIO_SUSPECT_LOW
        and bool(seq_set & _INTRINSIC_CORE_DEFECTS)
        and "PLASTID_MIXIN_SUSPECT" not in tags
        and not config_ru_reliable_flag
    ):
        tags.append("NUCLEAR_MIXIN_SUSPECT")

    return tags


def classify_disposition(t_disposition: str, s_disposition: str) -> str:
    return max(t_disposition, s_disposition, key=lambda d: _SEVERITY[d])


def risk_annotation(
    disposition: str, identity_code_value: str, origin_sequence: Sequence[str] = ()
) -> str:
    if disposition != "REVIEW":
        return ""
    if identity_code_value in ("PT_only", "MT_PT_ABSENT"):
        base = "high_risk(missing_MT_genes)"
    else:
        base = "low_risk"
    if "NUCLEAR_MIXIN_SUSPECT" in origin_sequence:
        base += (
            "; nuclear_mixin_suspect: intrinsic read-support defect plus "
            "inter-molecular depth_ratio<0.20; possible nuclear sequence "
            "mixed into the mt graph"
        )
    if "INCOMPLETE_MT_FRAGMENT" in origin_sequence:
        base += (
            "; incomplete_mt_fragment: topologically isolated with sample L2 "
            "gene-completeness FAIL; likely an incomplete mt assembly fragment, "
            "not an independent molecule — REVIEW recommended"
        )
    return base


def classify_node(n: Any) -> Dict[str, Any]:
    topology, t_disp = classify_topology(n)
    seq_tags = classify_phenomenon_sequence(n)
    struct_tags = classify_phenomenon_structure(n)
    s_disp = classify_s_layer(seq_tags, struct_tags)
    disposition = classify_disposition(t_disp, s_disp)
    ic = getattr(n, "identity_code", "") or ""

    if disposition == "KEEP":
        origin_seq: List[str] = []
        origin_status = "NOT_APPLICABLE"
    else:
        origin_seq = classify_origin_sequence(n, seq_tags, struct_tags, t_disp, s_disp)
        origin_status = "SUPPORTED" if origin_seq else "ORIGIN_UNRESOLVED"

    for tag in origin_seq:
        assert tag not in FORBIDDEN_ORIGIN_NAMES, tag
        if tag not in ORIGIN_SEQUENCE_CODES:
            raise L5ContractError(f"origin tag outside four-code set: {tag}")
    if disposition == "KEEP":
        assert not origin_seq, (n, origin_seq)

    return {
        "node_type": getattr(n, "node_type", ""),
        "n_complete_mt_genes": int(getattr(n, "n_complete_mt_genes", 0) or 0),
        "n_complete_pt_genes": int(getattr(n, "n_complete_pt_genes", 0) or 0),
        "identity_code": ic,
        "phenomenon_topology": topology,
        "phenomenon_sequence": ";".join(seq_tags),
        "phenomenon_structure": ";".join(struct_tags),
        "origin_sequence": ";".join(origin_seq),
        "origin_inference_status": origin_status,
        "depth_ratio": getattr(n, "depth_ratio", None),
        "disposition_recommend": disposition,
        "risk_annotation": risk_annotation(disposition, ic, origin_seq),
        "t_disposition": t_disp,
        "s_disposition": s_disp,
    }


# ---------------------------------------------------------------------------
# Addendum 3 pure functions (oracle; no union-find)
# ---------------------------------------------------------------------------

def intrinsic_burden(phenomenon_sequence: Union[str, Sequence[str]]) -> Set[str]:
    tags = set(_tags(phenomenon_sequence))
    return tags & SEQUENCE_PROBLEM_TAGS


def parse_rollup_warn_seams(raw: str) -> List[Tuple[str, str, str]]:
    out: List[Tuple[str, str, str]] = []
    for part in _SEAM_SPLIT.split((raw or "").strip()):
        part = part.strip()
        if not part or "|" not in part:
            continue
        left, right = part.split("|", 1)
        hub = _strip_orient(left)
        nb_tok = right.strip()
        nb = _strip_orient(nb_tok)
        if hub and nb:
            out.append((hub, nb, nb_tok))
    return out


def seam_peers_for_node(nid: str, seams: Sequence[Tuple[str, str, str]]) -> List[str]:
    peers: List[str] = []
    seen: Set[str] = set()
    for hub, nb, nb_tok in seams:
        if hub == nid:
            tok = nb_tok or nb
        elif nb == nid:
            tok = hub
        else:
            continue
        if tok not in seen:
            seen.add(tok)
            peers.append(tok)
    return peers


def collect_warn_seams_from_junction_rows(
    rows: Sequence[Dict[str, str]],
) -> List[Tuple[str, str, str]]:
    out: List[Tuple[str, str, str]] = []
    for row in rows:
        verdict = (row.get("verdict") or "").strip()
        if not verdict or verdict == "PASS_JUNCTION":
            continue
        hub = (row.get("hub_node") or "").strip()
        nb = (row.get("neighbor_node") or "").strip()
        orient = (row.get("neighbor_orient") or "").strip()
        if not hub or not nb:
            continue
        tok = (
            f"{nb}{orient}"
            if orient in {"+", "-"} and not nb.endswith(("+", "-"))
            else nb
        )
        out.append((hub, nb, tok))
    return out


def merge_seam_sources(
    rollup_by_node: Dict[str, str],
    junction_seams: Sequence[Tuple[str, str, str]],
) -> List[Tuple[str, str, str]]:
    seen: Set[Tuple[str, str]] = set()
    out: List[Tuple[str, str, str]] = []

    def add(hub: str, nb: str, tok: str) -> None:
        key = tuple(sorted((hub, nb)))
        if key in seen:
            return
        seen.add(key)
        out.append((hub, nb, tok))

    for hub, nb, tok in junction_seams:
        add(hub, nb, tok)
    for raw in rollup_by_node.values():
        for hub, nb, tok in parse_rollup_warn_seams(raw):
            add(hub, nb, tok)
    return out


def assign_linkage_roles(
    seams: Sequence[Tuple[str, str, str]],
    burden_by_node: Dict[str, Set[str]],
) -> Dict[str, str]:
    pairs: List[Tuple[str, str]] = []
    seen: Set[Tuple[str, str]] = set()
    for hub, nb, _tok in seams:
        key = tuple(sorted((hub, nb)))
        if key in seen:
            continue
        seen.add(key)
        pairs.append((hub, nb))

    degree: Dict[str, int] = defaultdict(int)
    for a, b in pairs:
        degree[a] += 1
        degree[b] += 1

    per_node: Dict[str, List[str]] = defaultdict(list)
    for a, b in pairs:
        ba = burden_by_node.get(a) or set()
        bb = burden_by_node.get(b) or set()
        if ba and not bb:
            ra, rb = "SELF", f"MIRROR:{a}"
        elif bb and not ba:
            ra, rb = f"MIRROR:{b}", "SELF"
        elif ba and bb:
            ra = rb = "SHARED"
        else:
            da, db = degree[a], degree[b]
            if da > db:
                ra, rb = "SELF", f"MIRROR:{a}"
            elif db > da:
                ra, rb = f"MIRROR:{b}", "SELF"
            else:
                ra = rb = "UNRESOLVED"
        per_node[a].append(ra)
        per_node[b].append(rb)

    def _rank(role: str) -> int:
        return _ROLE_RANK.get(role.split(":", 1)[0], -1)

    out: Dict[str, str] = {}
    for nid, roles in per_node.items():
        out[nid] = max(roles, key=_rank)
    return out


def review_priority_for(linkage_role: str, burden: Set[str]) -> str:
    if not linkage_role:
        return ""
    head = linkage_role.split(":", 1)[0]
    if head == "MIRROR" and not burden:
        return "SECONDARY"
    return "PRIMARY"


def origin_evidence_tier(
    origin_sequence: Union[str, Sequence[str]],
    phenomenon_sequence: Union[str, Sequence[str]] = "",
    depth_ratio: Optional[float] = None,
) -> str:
    codes = _tags(origin_sequence)
    if not codes:
        return ""
    seq = set(_tags(phenomenon_sequence))
    any_missing_core = False
    uses_depth_aux = False
    for code in codes:
        if code in {
            "PLASTID_MIXIN_SUSPECT",
            "PUTATIVE_INDEPENDENT_MT_COMPONENT",
            "INCOMPLETE_MT_FRAGMENT",
        }:
            has_core = True
        elif code == "NUCLEAR_MIXIN_SUSPECT":
            has_core = bool(seq & _NUMT_CORE)
            if depth_ratio is not None:
                uses_depth_aux = True
        else:
            has_core = False
        if not has_core:
            any_missing_core = True
    if any_missing_core:
        return "AUXILIARY_ONLY"
    if uses_depth_aux and "NUCLEAR_MIXIN_SUSPECT" in codes:
        return "CORE+AUXILIARY"
    return "CORE"


def join_peers(peers: Iterable[str]) -> str:
    return ";".join(peers)


# ---------------------------------------------------------------------------
# Result objects
# ---------------------------------------------------------------------------

@dataclass
class NodeEvidence:
    node_id: str
    node_type: str = ""
    n_complete_mt_genes: int = 0
    n_complete_pt_genes: int = 0
    identity_code: str = "MT_PT_ABSENT"
    het_verdict: str = ""
    alt_haplotype_freq: float = 0.0
    n_variant_sites: int = 0
    alt_coherence: float = 0.0
    alt_coherence_high: bool = False
    het_traced_from_junction_bait: str = ""
    d1: str = ""
    d1_verdict: str = ""
    d2_verdict: str = ""
    d2_discontinuous: bool = False
    d2_continuous: bool = True
    d2_zero_or_discont: bool = False
    node_length: int = 0
    node_mean_depth: float = 0.0
    depth_ratio: Optional[float] = None
    unique_fraction: Optional[float] = None
    unique_fraction_method: str = ""
    unique_fraction_status: str = ""
    het_in_ru_span: bool = False
    has_supported_swapped_path: bool = False
    low_support_copy_with_recomb: bool = False
    ru_config_classes: List[str] = field(default_factory=list)
    l4_rus: List[dict] = field(default_factory=list)
    sample_missing_S_pairs: List = field(default_factory=list)
    junction_warn: bool = False
    rollup_junctions_warn: bool = False
    rollup_junctions_warn_raw: str = ""
    junction_continuity_warn: bool = False
    warn_adjacent: str = ""
    adjacent_warn_peers: str = ""
    seam_gap_peers: str = ""
    seam_gap_degree: int = 0
    component_id: Any = ""
    component_size: Any = ""
    component_length_bp: Any = ""
    component_gc: Any = ""
    component_mt_genes: Any = ""
    component_gene_content: str = ""
    component_depth_ratio: Any = ""
    sample_l2_grade: str = ""
    sample_l2_complete_count: Any = ""
    sample_l2_missing_count: Any = ""
    sample_l2_total_expected: Any = ""
    graph_median_depth: Any = ""
    l3_threshold_floored: str = ""
    self_contained: bool = False
    is_isolated_or_dangling: bool = False
    off_topo: bool = False
    mt_genes_complete: str = ""
    pt_genes: str = ""


@dataclass
class L5Result:
    tool: str
    species: str
    node_id: str
    sample_l2_grade: str = ""
    sample_l2_complete_count: Any = ""
    sample_l2_missing_count: Any = ""
    sample_l2_total_expected: Any = ""
    graph_median_depth: str = ""
    l3_threshold_floored: str = ""
    component_id: Any = ""
    component_size: Any = ""
    component_length_bp: Any = ""
    component_gc: Any = ""
    component_mt_genes: Any = ""
    component_gene_content: str = ""
    component_depth_ratio: str = ""
    node_type: str = ""
    n_complete_mt_genes: int = 0
    n_complete_pt_genes: int = 0
    node_length_bp: Any = ""
    identity_code: str = ""
    depth_ratio: str = ""
    phenomenon_topology: str = ""
    phenomenon_sequence: str = ""
    phenomenon_structure: str = ""
    disposition_recommend: str = "KEEP"
    risk_annotation: str = ""
    origin_sequence: str = ""
    origin_inference_status: str = "NOT_APPLICABLE"
    origin_evidence_tier: str = ""
    seam_gap_peers: str = ""
    seam_gap_degree: Any = 0
    adjacent_warn_peers: str = ""
    linkage_role: str = ""
    review_priority: str = ""
    evidence_summary: str = ""
    suggested_action: str = ""
    t_disposition: str = ""
    s_disposition: str = ""

    def to_row(self) -> Dict[str, Any]:
        d = asdict(self)
        return {k: d[k] for k in V5_LONG_COLS}

    def to_html_row(self) -> Dict[str, Any]:
        d = asdict(self)
        return d


def suggested_action_from_result(classified: Dict[str, Any]) -> str:
    disp = classified.get("disposition_recommend", "KEEP")
    if disp == "KEEP":
        return ""
    origin = _tags(classified.get("origin_sequence", ""))
    topo = classified.get("phenomenon_topology", "")
    seq = _tags(classified.get("phenomenon_sequence", ""))
    struct = _tags(classified.get("phenomenon_structure", ""))
    parts: List[str] = []
    if topo == "TOPOLOGY_REDUNDANT":
        parts.append(
            "Redundant free node (unique_fraction=0); keep one representative copy."
        )
    if topo == "TOPOLOGY_UNRESOLVED":
        parts.append(
            "Isolated or dangling node with unique sequence; review whether it is "
            "an independent molecule or an assembly fragment."
        )
    if "UNSUPPORTED" in seq:
        parts.append("D1 unsupported; inspect read support before removal.")
    if "LOW_SUPPORT" in seq:
        parts.append("D1 below threshold; distinguish low coverage from noise.")
    if "DISCONTINUOUS" in seq:
        parts.append("Depth discontinuity; inspect zero/low windows.")
    if "HET_UNRESOLVED" in seq:
        parts.append("Unresolved haplotype mixture; inspect variant sites.")
    if "JUNCTION_GAP" in struct:
        parts.append("Junction gap; prove the seam with bridging reads.")
    if "ADJACENT_WARN" in struct:
        parts.append("Neighbour carries a warning; review the adjacent region jointly.")
    if "PLASTID_MIXIN_SUSPECT" in origin:
        parts.append("Plastid mix-in suspect; confirm plastid origin before keep/remove.")
    if "NUCLEAR_MIXIN_SUSPECT" in origin:
        parts.append(
            "Nuclear mix-in suspect (depth_ratio<0.20 plus intrinsic sequence defect)."
        )
    if "INCOMPLETE_MT_FRAGMENT" in origin:
        parts.append("Putative incomplete mt fragment; do not treat as independent mt.")
    if "PUTATIVE_INDEPENDENT_MT_COMPONENT" in origin:
        parts.append("Putative independent mt component; confirm molecule completeness.")
    if disp == "REMOVE" and not parts:
        parts.append("REMOVE: topology or sequence+structure problems; inspect then drop.")
    if disp == "REVIEW" and not parts:
        parts.append("REVIEW: inspect three-axis evidence before keep/remove.")
    return " ".join(parts)


def evidence_summary_from_result(classified: Dict[str, Any], n: Any) -> str:
    bits = [
        f"T={classified.get('phenomenon_topology', '')}",
        f"Sseq={classified.get('phenomenon_sequence', '') or 'none'}",
        f"Sstr={classified.get('phenomenon_structure', '') or 'none'}",
        f"disp={classified.get('disposition_recommend', '')}",
        f"origin={classified.get('origin_sequence', '') or classified.get('origin_inference_status', '')}",
        f"id={classified.get('identity_code', '')}",
        f"d1={getattr(n, 'd1', '')}",
        f"uf={getattr(n, 'unique_fraction', None)}",
    ]
    return "; ".join(bits)


def aggregate_sample_grade(dispositions: Sequence[str]) -> str:
    if "REMOVE" in dispositions:
        return "FAIL"
    if "REVIEW" in dispositions:
        return "WARN"
    return "PASS"


def dominant_attribution(results: Sequence[L5Result]) -> str:
    if not results:
        return "NOT_APPLICABLE"
    if all(r.disposition_recommend == "KEEP" for r in results):
        return "NOT_APPLICABLE"
    counts: Counter = Counter()
    unresolved_only = True
    for r in results:
        if r.disposition_recommend == "KEEP":
            continue
        codes = _tags(r.origin_sequence)
        if codes:
            unresolved_only = False
            counts.update(codes)
    if not counts:
        return "ORIGIN_UNRESOLVED" if unresolved_only else "NOT_APPLICABLE"

    def _key(code: str) -> Tuple[int, int]:
        try:
            tie = ORIGIN_DOMINANT_TIEBREAK.index(code)
        except ValueError:
            tie = 99
        return (-counts[code], tie)

    return min(counts.keys(), key=_key)


# ---------------------------------------------------------------------------
# IO helpers
# ---------------------------------------------------------------------------

def _graph_assess_dir(sample_dir: Union[str, Path]) -> Path:
    p = Path(sample_dir)
    if (p / "L1").is_dir() or (p / "L3").is_dir():
        return p
    ga = p / "graph_assess"
    if ga.is_dir():
        return ga
    return p


def _read_tsv(path: Path) -> List[Dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _read_json(path: Path) -> Any:
    if not path.is_file():
        return None
    with path.open(encoding="utf-8") as fh:
        return json.load(fh)


def _require_file(path: Path, label: str) -> Path:
    if not path.is_file():
        raise L5ContractError(f"required {label} missing: {path}")
    return path


def _require_cols(rows: List[Dict[str, str]], cols: Sequence[str], label: str) -> None:
    if not rows:
        return
    missing = [c for c in cols if c not in rows[0]]
    if missing:
        raise L5ContractError(f"{label} missing columns {missing}")


def _unique_keys(rows: List[Dict[str, str]], key: str, label: str) -> Dict[str, Dict[str, str]]:
    out: Dict[str, Dict[str, str]] = {}
    blanks = 0
    for row in rows:
        nid = (row.get(key) or row.get("node_id") or row.get("node") or "").strip()
        if not nid:
            blanks += 1
            continue
        if nid in out:
            raise L5ContractError(f"{label} duplicate node key: {nid}")
        out[nid] = row
    if blanks:
        raise L5ContractError(f"{label} has {blanks} empty node key(s)")
    return out


def sha256_file(path: Path) -> Tuple[int, str]:
    h = hashlib.sha256()
    size = 0
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1024 * 1024)
            if not chunk:
                break
            size += len(chunk)
            h.update(chunk)
    return size, h.hexdigest()


def builtin_database_root() -> Path:
    """On-disk builtin database directory (``mitoCart/database``)."""
    return Path(__file__).resolve().parents[2] / "database"


def builtin_database_manifest_path(
    database_root: Optional[Union[str, Path]] = None,
) -> Path:
    """Committed small manifest sitting beside the builtin database tree."""
    root = Path(database_root) if database_root is not None else builtin_database_root()
    return root / DATABASE_MANIFEST_FILENAME


def _is_excluded_manifest(
    path: Path,
    _root: Path,
    manifest_path: Path,
) -> bool:
    if path.name == DATABASE_MANIFEST_FILENAME:
        return True
    try:
        if path.resolve() == manifest_path.resolve():
            return True
    except OSError:
        pass
    return False


def canonical_database_inventory(
    database_root: Union[str, Path],
    *,
    manifest_path: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """SLOW: hash every database file except the manifest.

    Product ``assess_graph`` and ``builtin_database_identity`` must not call
    this. Use ``verify_database_manifest`` / ``write_database_manifest``
    explicitly when the committed manifest needs regeneration or audit.
    """
    root = Path(database_root)
    if not root.is_dir():
        raise L5ContractError(f"builtin database root missing: {root}")
    man = Path(manifest_path) if manifest_path is not None else builtin_database_manifest_path(root)
    lines: List[str] = []
    total_bytes = 0
    for path in sorted(p for p in root.rglob("*") if p.is_file()):
        if _is_excluded_manifest(path, root, man):
            continue
        rel = path.relative_to(root).as_posix()
        size, digest = sha256_file(path)
        total_bytes += size
        lines.append(f"{rel}\t{size}\t{digest}")
    text = "\n".join(lines) + ("\n" if lines else "")
    inv_sha = hashlib.sha256(text.encode("utf-8")).hexdigest()
    return {
        "inventory_text": text,
        "inventory_sha256": inv_sha,
        "file_count": len(lines),
        "total_bytes": total_bytes,
    }


def _database_manifest_payload(inventory: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "schema_version": DATABASE_MANIFEST_SCHEMA,
        "database_id": BUILTIN_DATABASE_ID,
        "inventory_algorithm": DATABASE_INVENTORY_ALGORITHM,
        "file_count": int(inventory["file_count"]),
        "total_bytes": int(inventory["total_bytes"]),
        "inventory_sha256": str(inventory["inventory_sha256"]),
    }


def encode_database_manifest(payload: Dict[str, Any]) -> bytes:
    return (
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    ).encode("utf-8")


def load_database_manifest(manifest_path: Union[str, Path]) -> Dict[str, Any]:
    path = Path(manifest_path)
    if not path.is_file():
        raise L5ContractError(f"database manifest missing: {path}")
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise L5ContractError(f"unreadable database manifest: {path}") from exc
    if not isinstance(data, dict):
        raise L5ContractError(f"database manifest is not an object: {path}")
    missing = [name for name in DATABASE_MANIFEST_REQUIRED_FIELDS if name not in data]
    if missing:
        raise L5ContractError(
            "database manifest missing required field(s): " + ", ".join(missing)
        )
    if data["schema_version"] != DATABASE_MANIFEST_SCHEMA:
        raise L5ContractError(
            f"database manifest schema {data['schema_version']!r} != "
            f"{DATABASE_MANIFEST_SCHEMA}"
        )
    if data["inventory_algorithm"] != DATABASE_INVENTORY_ALGORITHM:
        raise L5ContractError(
            f"database manifest inventory_algorithm "
            f"{data['inventory_algorithm']!r} != {DATABASE_INVENTORY_ALGORITHM}"
        )
    return data


def write_database_manifest(
    database_root: Union[str, Path],
    *,
    manifest_path: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Regenerate the small committed manifest from the live database tree.

    Explicit maintenance helper. Not used by ``assess_graph``.
    """
    root = Path(database_root)
    man = Path(manifest_path) if manifest_path is not None else builtin_database_manifest_path(root)
    inventory = canonical_database_inventory(root, manifest_path=man)
    if inventory["file_count"] == 0:
        raise L5ContractError(f"builtin database directory is empty: {root}")
    payload = _database_manifest_payload(inventory)
    man.parent.mkdir(parents=True, exist_ok=True)
    raw = encode_database_manifest(payload)
    man.write_bytes(raw)
    manifest_sha = hashlib.sha256(raw).hexdigest()
    return {
        "manifest_path": str(man),
        "database_id": payload["database_id"],
        "file_count": payload["file_count"],
        "total_bytes": payload["total_bytes"],
        "inventory_sha256": payload["inventory_sha256"],
        "manifest_sha256": manifest_sha,
        "schema_version": payload["schema_version"],
        "inventory_algorithm": payload["inventory_algorithm"],
    }


def verify_database_manifest(
    database_root: Optional[Union[str, Path]] = None,
    *,
    manifest_path: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """SLOW independent check that the committed manifest matches the tree.

    Ordinary tests and the product path must not call this on the real
    builtin database. Unit tests may call it on a temporary tiny tree.
    """
    root = Path(database_root) if database_root is not None else builtin_database_root()
    man = Path(manifest_path) if manifest_path is not None else builtin_database_manifest_path(root)
    declared = load_database_manifest(man)
    live = canonical_database_inventory(root, manifest_path=man)
    _, manifest_sha = sha256_file(man)
    mismatches: List[str] = []
    for field_name in ("file_count", "total_bytes", "inventory_sha256"):
        if declared[field_name] != live[field_name]:
            mismatches.append(
                f"{field_name}: declared={declared[field_name]!r} live={live[field_name]!r}"
            )
    return {
        "ok": not mismatches,
        "mismatches": mismatches,
        "manifest_path": str(man),
        "database_id": declared["database_id"],
        "file_count": live["file_count"],
        "total_bytes": live["total_bytes"],
        "inventory_sha256": live["inventory_sha256"],
        "manifest_sha256": manifest_sha,
        "declared_file_count": declared["file_count"],
        "declared_total_bytes": declared["total_bytes"],
        "declared_inventory_sha256": declared["inventory_sha256"],
    }


_BUILTIN_DB_IDENTITY: Optional[Tuple[str, str]] = None


def builtin_database_identity(
    database_root: Optional[Union[str, Path]] = None,
    *,
    manifest_path: Optional[Union[str, Path]] = None,
) -> Tuple[str, str]:
    """Return ``(database_id, database_manifest_sha256)`` from the small manifest.

    Hashes only the committed manifest file bytes. Does not recurse into the
    353MB database tree. Future database changes require an explicit
    ``write_database_manifest`` regeneration.
    """
    global _BUILTIN_DB_IDENTITY
    use_default = database_root is None and manifest_path is None
    if use_default and _BUILTIN_DB_IDENTITY is not None:
        return _BUILTIN_DB_IDENTITY
    root = Path(database_root) if database_root is not None else builtin_database_root()
    man = Path(manifest_path) if manifest_path is not None else builtin_database_manifest_path(root)
    declared = load_database_manifest(man)
    _size, digest = sha256_file(man)
    db_id = str(declared["database_id"])
    if use_default:
        _BUILTIN_DB_IDENTITY = (db_id, digest)
    return db_id, digest


def adjacency_from_links(links: Sequence[Sequence[str]]) -> Dict[str, set]:
    adj: Dict[str, set] = defaultdict(set)
    for lk in links or []:
        if len(lk) >= 4:
            a, b = lk[0], lk[2]
            if a and b:
                adj[a].add(b)
                adj[b].add(a)
    return adj


def load_gfa_sets(gfa_path: Union[str, Path]) -> Tuple[Dict[str, str], List[Tuple], Set[str]]:
    path = Path(gfa_path)
    if not path.is_file():
        raise L5ContractError(f"GFA missing: {path}")
    seqs, links = parse_gfa(str(path))
    seqs = seqs or {}
    links = links or []
    return seqs, links, set(seqs)


def resolve_gfa_from_log(sample_dir: Path, explicit: Optional[Union[str, Path]] = None) -> Path:
    if explicit:
        p = Path(explicit)
        if p.is_file():
            return p
        raise L5ContractError(f"explicit GFA not found: {p}")
    ga = _graph_assess_dir(sample_dir)
    for candidate in list(ga.glob("*.gfa")) + list(ga.parent.glob("*.gfa")):
        if candidate.is_file():
            return candidate
    raise L5ContractError(
        f"GFA path not provided and none found under {ga} or {ga.parent}"
    )


# ---------------------------------------------------------------------------
# Fingerprint
# ---------------------------------------------------------------------------

def compute_replay_fingerprint(
    sample_dir: Union[str, Path],
    taxon: str,
    tool_label: str,
    gfa_path: Union[str, Path],
    *,
    candidate_commit: str = "",
    parameters: Optional[Dict[str, Any]] = None,
    database_id: str = "not_recorded",
    database_manifest_sha256: str = "not_recorded",
    output_dir: str = "",
    sample_id: str = "",
) -> Dict[str, Any]:
    ga = _graph_assess_dir(sample_dir)
    gfa = Path(gfa_path)
    files: List[Dict[str, Any]] = []
    for rel in FINGERPRINT_RELPATHS:
        path = ga / rel
        rec: Dict[str, Any] = {"relative_path": rel, "present": path.is_file()}
        if path.is_file():
            size, digest = sha256_file(path)
            rec["bytes"] = size
            rec["sha256"] = digest
        else:
            rec["bytes"] = None
            rec["sha256"] = None
        files.append(rec)
    gfa_size, gfa_digest = sha256_file(gfa)
    sample_label = canonical_sample_id(gfa, sample_id)
    if not sample_label:
        sample_label = ga.parent.name if ga.name == "graph_assess" else ga.name
    return {
        "schema_version": REPLAY_SCHEMA,
        "candidate_commit": candidate_commit or "",
        "sample": sample_label,
        "taxon": taxon,
        "tool_label": tool_label,
        "parameters": parameters or {},
        "database_id": database_id or "not_recorded",
        "database_manifest_sha256": database_manifest_sha256 or "not_recorded",
        "files": files,
        "gfa": {
            "path": str(gfa),
            "bytes": gfa_size,
            "sha256": gfa_digest,
        },
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "output_dir": str(output_dir or ""),
    }


def compare_fingerprints(expected: Dict[str, Any], actual: Dict[str, Any]) -> None:
    if not expected:
        raise L5ContractError("expected fingerprint manifest is required")
    missing = [
        name for name in EXPECTED_FINGERPRINT_REQUIRED_FIELDS if name not in expected
    ]
    if missing:
        raise L5ContractError(
            "expected fingerprint missing required top-level field(s): "
            + ", ".join(missing)
        )
    if expected.get("schema_version") != REPLAY_SCHEMA:
        raise L5ContractError(
            f"fingerprint schema {expected.get('schema_version')!r} != {REPLAY_SCHEMA}"
        )
    exp_files = {
        rec.get("relative_path"): rec for rec in expected.get("files") or []
    }
    act_files = {
        rec.get("relative_path"): rec for rec in actual.get("files") or []
    }
    keys = sorted(set(exp_files) | set(act_files))
    mismatches: List[str] = []
    for key in keys:
        e = exp_files.get(key) or {}
        a = act_files.get(key) or {}
        if e.get("present") is False and a.get("present") is False:
            continue
        if e.get("sha256") != a.get("sha256") or e.get("bytes") != a.get("bytes"):
            mismatches.append(
                f"{key}: expected sha256={e.get('sha256')} bytes={e.get('bytes')} "
                f"actual sha256={a.get('sha256')} bytes={a.get('bytes')}"
            )
    e_gfa = expected.get("gfa") or {}
    a_gfa = actual.get("gfa") or {}
    if e_gfa.get("sha256") and e_gfa.get("sha256") != a_gfa.get("sha256"):
        mismatches.append(
            f"GFA sha256 expected={e_gfa.get('sha256')} actual={a_gfa.get('sha256')}"
        )
    if e_gfa.get("bytes") not in (None, "") and e_gfa.get("bytes") != a_gfa.get("bytes"):
        mismatches.append(
            f"GFA bytes expected={e_gfa.get('bytes')} actual={a_gfa.get('bytes')}"
        )
    # Content identity: sample/taxon/tool_label/parameters/candidate_commit/
    # database_id/database_manifest_sha256. Blank candidate_commit is a real
    # value and is compared; it does not skip the field. generated_at,
    # output_dir, and GFA path location are not content-identity conditions.
    for field_name in (
        "sample",
        "taxon",
        "tool_label",
        "candidate_commit",
        "database_id",
        "database_manifest_sha256",
    ):
        ev = expected.get(field_name, "")
        av = actual.get(field_name, "")
        ev_s = "" if ev is None else str(ev)
        av_s = "" if av is None else str(av)
        if ev_s != av_s:
            mismatches.append(
                f"{field_name}: expected={ev_s!r} actual={av_s!r}"
            )
    exp_params = expected.get("parameters")
    act_params = actual.get("parameters")
    if exp_params in (None, ""):
        exp_params = {}
    if act_params in (None, ""):
        act_params = {}
    exp_p = json.dumps(exp_params, sort_keys=True, default=str, ensure_ascii=True)
    act_p = json.dumps(act_params, sort_keys=True, default=str, ensure_ascii=True)
    if exp_p != act_p:
        mismatches.append(f"parameters: expected={exp_p} actual={act_p}")
    if mismatches:
        raise L5ContractError("fingerprint mismatch: " + "; ".join(mismatches))


# ---------------------------------------------------------------------------
# Native L1–L4 / UF adapter
# ---------------------------------------------------------------------------

def _load_sample_l2(ga: Path) -> Dict[str, Any]:
    path = ga / "L2" / "l2_gene_summary.json"
    _require_file(path, "L2/l2_gene_summary.json")
    data = _read_json(path)
    if not isinstance(data, dict):
        raise L5ContractError(f"unreadable l2_gene_summary.json: {path}")
    grade = (data.get("grade") or "").strip().upper()
    if "complete_count" not in data or "missing_count" not in data or "total_expected" not in data:
        raise L5ContractError("l2_gene_summary.json missing grade count fields")
    return {
        "sample_l2_grade": grade,
        "sample_l2_complete_count": data.get("complete_count", ""),
        "sample_l2_missing_count": data.get("missing_count", ""),
        "sample_l2_total_expected": data.get("total_expected", ""),
    }


def _load_l3_metrics(ga: Path) -> Tuple[Any, str, Optional[float]]:
    path = _require_file(ga / "L3" / "l3_assessment.json", "L3/l3_assessment.json")
    data = _read_json(path)
    if not isinstance(data, dict):
        raise L5ContractError(f"unreadable l3_assessment.json: {path}")
    gmd = data.get("graph_median_depth")
    st = data.get("support_threshold")
    gmd_s = "" if gmd is None else str(gmd)
    floored = ""
    gmd_f: Optional[float] = None
    if gmd is not None:
        try:
            gmd_f = float(gmd)
        except (TypeError, ValueError):
            raise L5ContractError(f"illegal graph_median_depth: {gmd!r}")
    if st is None or st == "":
        logging.error("L5 contract: support_threshold missing in l3_assessment.json")
        floored = ""
    else:
        try:
            floored = "yes" if float(st) == 3.0 else "no"
        except (TypeError, ValueError):
            logging.error("L5 contract: illegal support_threshold %r", st)
            floored = ""
    if gmd_f is not None and gmd_f == 0:
        logging.warning(
            "L5: graph_median_depth is 0; depth_ratio left empty (no off_main recompute)"
        )
        gmd_f = 0.0
    return gmd_s, floored, gmd_f


def _load_l1_components(ga: Path) -> Dict[str, Dict[str, Any]]:
    path = _require_file(ga / "L1" / "L1_node_components.tsv", "L1/L1_node_components.tsv")
    rows = _read_tsv(path)
    _require_cols(
        rows,
        [
            "node_id",
            "component_id",
            "component_size",
            "component_length_bp",
            "component_gc",
            "component_mt_genes",
            "component_gene_content",
        ],
        "L1_node_components.tsv",
    )
    keyed = _unique_keys(rows, "node_id", "L1_node_components.tsv")
    out: Dict[str, Dict[str, Any]] = {}
    for nid, row in keyed.items():
        content = (row.get("component_gene_content") or "").strip()
        if content and content not in COMPONENT_GENE_CONTENT_VOCAB:
            raise L5ContractError(f"illegal component_gene_content {content!r} for {nid}")
        mt_raw = row.get("component_mt_genes", "")
        try:
            mt_genes = int(mt_raw) if str(mt_raw).strip() != "" else 0
        except (TypeError, ValueError):
            mt_genes = mt_raw
        out[nid] = {
            "component_id": row.get("component_id", ""),
            "component_size": row.get("component_size", ""),
            "component_length_bp": row.get("component_length_bp", ""),
            "component_gc": row.get("component_gc", ""),
            "component_mt_genes": mt_genes,
            "component_gene_content": content,
        }
    return out


def _load_l2_genes(ga: Path) -> Dict[str, Dict[str, Any]]:
    patch = ga / "L2" / PT_PATCH_NAME
    if patch.is_file():
        logging.info("L5 adapter: ignoring %s (product path must not read pt patch)", patch.name)
    path = _require_file(ga / "L2" / "L2_node_gene_evidence.tsv", "L2_node_gene_evidence.tsv")
    rows = _read_tsv(path)
    _require_cols(
        rows,
        [
            "n_complete_mt",
            "n_complete_pt",
        ],
        "L2_node_gene_evidence.tsv",
    )
    keyed = _unique_keys(rows, "node", "L2_node_gene_evidence.tsv")
    out: Dict[str, Dict[str, Any]] = {}
    for nid, row in keyed.items():
        try:
            mt = int(float(row.get("n_complete_mt") or 0))
        except (TypeError, ValueError):
            raise L5ContractError(f"illegal n_complete_mt for {nid}")
        try:
            pt = int(float(row.get("n_complete_pt") or 0))
        except (TypeError, ValueError):
            raise L5ContractError(f"illegal n_complete_pt for {nid}")
        mt_names = sorted(
            t for t in re.split(r"[;,\s]+", row.get("mt_genes_complete") or "") if t
        )
        pt_names = sorted(
            t for t in re.split(r"[;,\s]+", row.get("pt_genes") or "") if t
        )
        out[nid] = {
            "n_complete_mt": mt,
            "n_complete_pt": pt,
            "mt_genes_complete": ";".join(mt_names),
            "pt_genes": ";".join(pt_names),
        }
    return out


def _load_uf(ga: Path) -> Dict[str, Dict[str, Any]]:
    l1_path = ga / "L1" / "L1_node_unique_fraction.tsv"
    l5_path = ga / "L5" / "node_diagnostics.tsv"
    audit_path = ga / "audit" / "L5" / "node_diagnostics.tsv"
    if l1_path.is_file():
        path = l1_path
        label = "L1/L1_node_unique_fraction.tsv"
    elif l5_path.is_file():
        path = l5_path
        label = "L5/node_diagnostics.tsv"
    elif audit_path.is_file():
        path = audit_path
        label = "audit/L5/node_diagnostics.tsv"
    else:
        raise L5ContractError(
            "UF table missing: tried L1/L1_node_unique_fraction.tsv, "
            "L5/node_diagnostics.tsv, and audit/L5/node_diagnostics.tsv"
        )
    rows = _read_tsv(path)
    if rows:
        _require_cols(
            rows,
            ["node_id", "unique_fraction", "unique_fraction_method", "unique_fraction_status"],
            label,
        )
    keyed = _unique_keys(rows, "node_id", label) if rows else {}
    out: Dict[str, Dict[str, Any]] = {}
    for nid, row in keyed.items():
        method = (row.get("unique_fraction_method") or "").strip()
        status = (row.get("unique_fraction_status") or "").strip()
        raw = row.get("unique_fraction", "")
        uf: Optional[float]
        if raw is None or str(raw).strip() in ("", "NA", "None", "nan"):
            uf = None
        else:
            try:
                uf = float(raw)
            except (TypeError, ValueError):
                raise L5ContractError(f"illegal unique_fraction for {nid}: {raw!r}")
            if uf != uf:
                uf = None
            elif not (0.0 <= uf <= 1.0):
                raise L5ContractError(f"unique_fraction out of [0,1] for {nid}: {uf}")
        out[nid] = {
            "unique_fraction": uf,
            "unique_fraction_method": method,
            "unique_fraction_status": status,
            "node_type": (row.get("node_type") or "").strip(),
        }
    return out


def _ru_recomb_reliable(_ru: dict) -> bool:
    """Pinned True, matching frozen V4 counted_in_S degeneracy. Do not re-open."""
    return True


def _load_ru_node_map(l4_dir: Path) -> Dict[str, List[str]]:
    candidates = [
        l4_dir / "assess_repeat_clusters.json",
        l4_dir / "phase1-4_feature_extraction" / "repeat_clusters.json",
        l4_dir.parent / "audit" / "L4" / "phase1-4_feature_extraction" / "repeat_clusters.json",
        l4_dir.parent / "audit" / "L4" / "assess_repeat_clusters.json",
    ]
    for path in candidates:
        data = _read_json(path)
        if not data:
            continue
        mapping: Dict[str, List[str]] = {}
        rows = (
            data
            if isinstance(data, list)
            else data.get("clusters") or data.get("repeat_units") or []
        )
        for i, cl in enumerate(rows):
            if not isinstance(cl, dict):
                continue
            uid = str(cl.get("unit_id") or cl.get("ru_id") or cl.get("id") or f"RU{i}")
            raw_nodes = cl.get("nodes") or cl.get("ru_nodes") or []
            nodes: List[str] = []
            for x in raw_nodes:
                if isinstance(x, dict):
                    nodes.append(str(x.get("node") or x.get("node_id") or ""))
                else:
                    nodes.append(str(x))
            nodes = [n for n in nodes if n]
            if nodes:
                mapping[uid] = nodes
        if mapping:
            return mapping
    return {}


def _load_l4(ga: Path, d1_by_node: Dict[str, str]) -> Tuple[Dict[str, List[dict]], List[Tuple[str, str]], str]:
    l4_dir = ga / "L4"
    tsv = l4_dir / "L4_diversity_summary.tsv"
    div_json = _read_json(l4_dir / "l4_diversity_summary.json")
    if not tsv.exists() and not div_json:
        raise L5ContractError(
            "L4 files missing without explicit not_applicable "
            f"({l4_dir / 'l4_diversity_summary.json'})"
        )
    status = "present"
    if isinstance(div_json, dict):
        explicit = str(
            div_json.get("not_applicable")
            or div_json.get("status")
            or div_json.get("grade")
            or ""
        ).strip().upper()
        n_ru = div_json.get("n_repeat_units")
        if explicit in {"NOT_APPLICABLE", "NA", "NONE", "N/A"} or n_ru == 0:
            status = "not_applicable"
            if n_ru == 0 or explicit:
                return {}, [], status

    ru_nodes = _load_ru_node_map(l4_dir)
    class_by_ru: Dict[str, dict] = {}
    if tsv.exists():
        for row in _read_tsv(tsv):
            uid = (row.get("RU_id") or row.get("ru_id") or "").strip()
            if not uid:
                continue
            class_by_ru[uid] = {
                "classification": (row.get("classification") or "").strip(),
                "confidence": (row.get("confidence") or "").strip(),
                "has_recombination": _truthy(row.get("has_recombination")),
            }
    if not class_by_ru and isinstance(div_json, dict):
        for ru in div_json.get("per_ru") or []:
            uid = str(ru.get("ru_id") or "")
            if not uid:
                continue
            class_by_ru[uid] = {
                "classification": (ru.get("classification") or "").strip(),
                "confidence": (ru.get("confidence") or "").strip(),
                "has_recombination": bool(ru.get("has_recombination")),
            }
            if uid not in ru_nodes and ru.get("ru_nodes"):
                ru_nodes[uid] = [str(x) for x in ru["ru_nodes"]]

    per_node_rus: Dict[str, List[dict]] = {}
    for uid, meta in class_by_ru.items():
        nodes = ru_nodes.get(uid, [])
        cls = meta["classification"]
        copy_supports = [
            d1_by_node[n] for n in nodes if d1_by_node.get(n) in _SUPP_SEV
        ]
        copy_support_status = ""
        if copy_supports:
            copy_support_status = max(copy_supports, key=lambda v: _SUPP_SEV.get(v, 0))
        counted = _ru_recomb_reliable({"ru_id": uid}) and cls in _CONFIG_RU
        rec = {
            "ru_id": uid,
            "classification": cls,
            "ru_phenomenon": cls,
            "copy_support_status": copy_support_status,
            "counted_in_S": counted,
            "ru_nodes": nodes,
        }
        for n in nodes:
            per_node_rus.setdefault(n, []).append(rec)

    missing_pairs: List[Tuple[str, str]] = []
    if isinstance(div_json, dict):
        for pair in div_json.get("missing_supported_pairs") or []:
            if isinstance(pair, (list, tuple)) and len(pair) >= 2:
                missing_pairs.append(
                    (_strip_orient(str(pair[0])), _strip_orient(str(pair[1])))
                )
            elif isinstance(pair, dict):
                up = pair.get("upstream") or pair.get("0") or ""
                dn = pair.get("downstream") or pair.get("1") or ""
                if isinstance(up, list):
                    up = up[0] if up else ""
                if isinstance(dn, list):
                    dn = dn[0] if dn else ""
                missing_pairs.append((_strip_orient(str(up)), _strip_orient(str(dn))))
    return per_node_rus, missing_pairs, status


def _load_junction_continuity(l3_dir: Path) -> Dict[str, dict]:
    path = l3_dir / "L3_junction_continuity.tsv"
    out: Dict[str, dict] = {}
    for row in _read_tsv(path):
        verdict = (row.get("verdict") or "").strip()
        try:
            n_bridge = int(float(row.get("max_n_bridge") or 0))
        except (TypeError, ValueError):
            n_bridge = 0
        warn = bool(verdict) and verdict != "PASS_JUNCTION"
        for key in ("hub_node", "neighbor_node"):
            nid = (row.get(key) or "").strip()
            if not nid:
                continue
            rec = out.setdefault(
                nid, {"junction_warn": False, "max_n_bridge": 0, "verdict": ""}
            )
            rec["junction_warn"] = rec["junction_warn"] or warn
            rec["max_n_bridge"] = max(rec["max_n_bridge"], n_bridge)
            if warn or not rec["verdict"]:
                rec["verdict"] = verdict or rec["verdict"]
    return out


def _merge_het_from_windows(
    nid: str,
    base_het: str,
    base_alt_freq: float,
    base_n_var: int,
    base_alt_coh: float,
    window_rows: Sequence[Dict[str, str]],
    incident_path_ids: Set[str],
) -> Tuple[str, float, int, float, str]:
    het = base_het or ""
    alt_freq = base_alt_freq
    n_var = base_n_var
    alt_coh = base_alt_coh
    traced_from = ""
    for row in window_rows:
        bait = (row.get("bait_id") or "").strip()
        if not bait.startswith("path_"):
            continue
        p_het = (row.get("het_verdict") or "").strip()
        if _HET_SEV.get(p_het, 0) <= _HET_SEV.get(het, 0):
            continue
        src = row.get("het_region_source_nodes") or ""
        srcs = [s.strip() for s in str(src).split(",") if s.strip()]
        if nid not in srcs:
            continue
        if incident_path_ids and bait not in incident_path_ids:
            continue
        het = p_het
        try:
            alt_freq = float(row.get("alt_haplotype_freq") or 0.0)
        except ValueError:
            alt_freq = 0.0
        try:
            n_var = int(float(row.get("n_variant_sites") or 0))
        except ValueError:
            n_var = 0
        try:
            alt_coh = float(row.get("alt_coherence") or 0.0)
        except ValueError:
            alt_coh = 0.0
        traced_from = bait
    return het, alt_freq, n_var, alt_coh, traced_from


def _build_warn_adjacent_v4(
    adj: Dict[str, set],
    nodes: Dict[str, NodeEvidence],
) -> Tuple[Dict[str, str], Dict[str, List[str]]]:
    """V4 adjacency semantics (node_type + UF + PT_only). Not off_main_flag."""
    problem: Dict[str, str] = {}
    for nid, n in nodes.items():
        if n.unique_fraction == 0 or n.is_isolated_or_dangling:
            problem.setdefault(nid, "FREE")
        if n.identity_code == "PT_only":
            pre_clean = n.self_contained and not n.junction_warn and not n.off_topo
            if not pre_clean:
                problem[nid] = "CONTAMINANT"
    warn: Dict[str, str] = {}
    peers: Dict[str, List[str]] = {}
    for prob_node, kind in problem.items():
        code = (
            "WARN_ADJACENT_TO_CONTAMINANT"
            if kind == "CONTAMINANT"
            else "WARN_ADJACENT_TO_FREE"
        )
        for nb in adj.get(prob_node, ()):
            if nb in problem:
                continue
            prev = warn.get(nb)
            if prev == "WARN_ADJACENT_TO_CONTAMINANT" and code != prev:
                peers.setdefault(nb, [])
                if prob_node not in peers[nb]:
                    peers[nb].append(prob_node)
                continue
            warn[nb] = code
            lst = peers.setdefault(nb, [])
            if prob_node not in lst:
                lst.append(prob_node)
    return warn, peers


def _component_depth_ratios(
    components: Dict[str, Dict[str, Any]],
    depth_ratio_by_node: Dict[str, Optional[float]],
    length_by_node: Dict[str, int],
) -> Dict[str, str]:
    groups: Dict[str, List[str]] = defaultdict(list)
    for nid, meta in components.items():
        groups[str(meta.get("component_id", ""))].append(nid)
    out: Dict[str, str] = {}
    for members in groups.values():
        num = 0.0
        den = 0.0
        for m in members:
            dr = depth_ratio_by_node.get(m)
            if dr is None:
                continue
            ln = float(length_by_node.get(m, 0) or 0)
            w = ln if ln > 0 else 1.0
            num += float(dr) * w
            den += w
        formatted = f"{(num / den):.6g}" if den else ""
        for m in members:
            out[m] = formatted
    return out


def assemble_native_evidence(
    sample_dir: Union[str, Path],
    taxon: str,
    tool_label: str,
    gfa_path: Union[str, Path],
) -> Dict[str, NodeEvidence]:
    ga = _graph_assess_dir(sample_dir)
    if (ga / "L3" / "L3_graph_synthesis.tsv").is_file():
        syn_rows = _read_tsv(ga / "L3" / "L3_graph_synthesis.tsv")
        for row in syn_rows:
            if "off_main_flag" in row and _truthy(row.get("off_main_flag")):
                logging.info(
                    "L5 adapter: ignoring historical off_main_flag on %s",
                    row.get("node_id"),
                )

    interior_path = _require_file(ga / "L3" / "L3_node_interior.tsv", "L3_node_interior.tsv")
    interior_rows = _read_tsv(interior_path)
    if not interior_rows:
        raise L5ContractError("L3_node_interior.tsv has no node rows")
    _require_cols(
        interior_rows,
        [
            "node_id",
            "graph_topology",
            "node_length",
            "node_mean_depth",
            "verdict_support",
            "verdict_continuity",
            "het_verdict",
        ],
        "L3_node_interior.tsv",
    )
    interior = _unique_keys(interior_rows, "node_id", "L3_node_interior.tsv")

    synth_path = _require_file(ga / "L3" / "L3_graph_synthesis.tsv", "L3_graph_synthesis.tsv")
    synth_rows = _read_tsv(synth_path)
    _require_cols(synth_rows, ["node_id", "node_type"], "L3_graph_synthesis.tsv")
    synth = _unique_keys(synth_rows, "node_id", "L3_graph_synthesis.tsv")

    l2 = _load_l2_genes(ga)
    l1 = _load_l1_components(ga)
    sample_l2 = _load_sample_l2(ga)
    gmd_s, floored, gmd_f = _load_l3_metrics(ga)
    uf_map = _load_uf(ga)

    gfa_seqs, gfa_links, gfa_ids = load_gfa_sets(gfa_path)
    interior_ids = set(interior)
    l1_ids = set(l1)
    l2_ids = set(l2)
    synth_ids = set(synth)
    if gfa_ids != interior_ids:
        raise L5ContractError(
            "GFA S-line != L3 interior nodes "
            f"(gfa_only={sorted(gfa_ids - interior_ids)[:8]} "
            f"l3_only={sorted(interior_ids - gfa_ids)[:8]})"
        )
    if l1_ids != interior_ids:
        raise L5ContractError(
            "L1 component nodes != L3 interior "
            f"(l1_only={sorted(l1_ids - interior_ids)[:8]} "
            f"l3_only={sorted(interior_ids - l1_ids)[:8]})"
        )
    if l2_ids != interior_ids:
        raise L5ContractError(
            "L2 nodes != L3 interior "
            f"(l2_only={sorted(l2_ids - interior_ids)[:8]} "
            f"l3_only={sorted(interior_ids - l2_ids)[:8]})"
        )
    if synth_ids != interior_ids:
        raise L5ContractError(
            "L3 synthesis nodes != L3 interior "
            f"(syn_only={sorted(synth_ids - interior_ids)[:8]} "
            f"l3_only={sorted(interior_ids - synth_ids)[:8]})"
        )

    window_rows = _read_tsv(ga / "L3" / "L3_window_heterogeneity.tsv")
    incident_paths: Dict[str, Set[str]] = {}
    for r in _read_tsv(ga / "L3" / "L3_path_junction.tsv"):
        uid = (r.get("unit_id") or "").strip()
        for key in ("hub_node", "neighbor_node"):
            nid = (r.get(key) or "").strip()
            if nid and uid:
                incident_paths.setdefault(nid, set()).add(uid)

    d1_raw_by_node = {
        nid: (row.get("verdict_support") or "").strip() for nid, row in interior.items()
    }
    per_node_rus, missing_pairs, _l4_status = _load_l4(ga, d1_raw_by_node)
    for uid, rus in per_node_rus.items():
        for ru in rus:
            for nref in ru.get("ru_nodes") or []:
                if nref not in interior_ids:
                    raise L5ContractError(f"L4 RU node {nref} is not in GFA/L3 set")

    junction_cont = _load_junction_continuity(ga / "L3")
    adj = adjacency_from_links(gfa_links)

    nodes: Dict[str, NodeEvidence] = {}
    for nid, r in interior.items():
        syn = synth.get(nid, {})
        gene = l2.get(nid, {})
        mt = int(gene.get("n_complete_mt") or 0)
        pt = int(gene.get("n_complete_pt") or 0)
        d1v = (r.get("verdict_support") or "").strip()
        d2v = (r.get("verdict_continuity") or "").strip()
        d1 = _D1_NORMALIZE.get(d1v, d1v)
        d2_discont = d2v in _D2_DISCONT_CODES
        node_type = (syn.get("node_type") or "").strip()
        is_free = node_type in _ISOLATED_DANGLING
        try:
            node_length = int(float(r.get("node_length") or 0))
        except ValueError:
            node_length = 0
        try:
            node_mean_depth = float(r.get("node_mean_depth") or 0.0)
        except (TypeError, ValueError):
            node_mean_depth = 0.0
        depth_ratio: Optional[float] = None
        if gmd_f is not None and gmd_f > 0:
            depth_ratio = node_mean_depth / gmd_f

        uf: Optional[float] = None
        uf_method = ""
        uf_status = ""
        if is_free:
            rec = uf_map.get(nid)
            if rec is None:
                raise L5ContractError(
                    f"free node {nid} missing from unique-fraction table"
                )
            uf_method = rec.get("unique_fraction_method") or ""
            uf_status = rec.get("unique_fraction_status") or ""
            if uf_method not in UF_METHODS or uf_status not in UF_STATUSES:
                raise L5ContractError(
                    f"free node {nid} illegal UF method/status "
                    f"{uf_method!r}/{uf_status!r}"
                )
            uf = rec.get("unique_fraction")
        else:
            rec = uf_map.get(nid)
            if rec and rec.get("unique_fraction") not in (None,):
                # Connected nodes must not participate in UF redundancy.
                uf = None

        base_het = (r.get("het_verdict") or "").strip()
        try:
            base_af = float(r.get("alt_haplotype_freq") or 0.0)
        except (TypeError, ValueError):
            base_af = 0.0
        try:
            base_nv = int(float(r.get("n_variant_sites") or 0))
        except (TypeError, ValueError):
            base_nv = 0
        try:
            base_ac = float(r.get("alt_coherence") or 0.0)
        except (TypeError, ValueError):
            base_ac = 0.0
        het, alt_freq, n_var, alt_coh, traced = _merge_het_from_windows(
            nid,
            base_het,
            base_af,
            base_nv,
            base_ac,
            window_rows,
            incident_paths.get(nid, set()),
        )
        rus = per_node_rus.get(nid, [])
        het_in_ru = any(ru.get("classification") in _CONFIG_RU for ru in rus)
        has_swapped = any(
            ru.get("counted_in_S") and ru.get("classification") in _CONFIG_RU
            for ru in rus
        )
        low_support_copy = any(
            ru.get("classification") in _CONFIG_RU
            and ru.get("copy_support_status") in ("WARN_LOW_SUPPORT", "WARN_NO_SUPPORT")
            for ru in rus
        )
        ru_config_classes = []
        for ru in rus:
            cls = ru.get("classification")
            if ru.get("counted_in_S") and cls in _CONFIG_RU and cls not in ru_config_classes:
                ru_config_classes.append(cls)

        rollup_junc_raw = (syn.get("rollup_junctions_warn") or "").strip()
        rollup_junc = _rollup_junctions_warn(rollup_junc_raw)
        jc = junction_cont.get(nid, {})
        junction_cont_warn = bool(jc.get("junction_warn", False))
        junction_warn = bool(rollup_junc or junction_cont_warn)

        unique_present = uf != 0
        self_contained = d1 == "PASS_SUPPORT" and (not d2_discont) and unique_present
        off_topo = is_free
        comp = l1.get(nid, {})

        nodes[nid] = NodeEvidence(
            node_id=nid,
            node_type=node_type,
            n_complete_mt_genes=mt,
            n_complete_pt_genes=pt,
            identity_code=identity_code(mt, pt),
            het_verdict=het,
            alt_haplotype_freq=alt_freq,
            n_variant_sites=n_var,
            alt_coherence=alt_coh,
            alt_coherence_high=(alt_coh >= _ALT_COHERENCE_HIGH),
            het_traced_from_junction_bait=traced,
            d1=d1,
            d1_verdict=d1v,
            d2_verdict=d2v,
            d2_discontinuous=d2_discont,
            d2_continuous=not d2_discont,
            d2_zero_or_discont=d2_discont,
            node_length=node_length,
            node_mean_depth=node_mean_depth,
            depth_ratio=depth_ratio,
            unique_fraction=uf,
            unique_fraction_method=uf_method,
            unique_fraction_status=uf_status,
            het_in_ru_span=het_in_ru,
            has_supported_swapped_path=has_swapped,
            low_support_copy_with_recomb=low_support_copy,
            ru_config_classes=ru_config_classes,
            l4_rus=rus,
            sample_missing_S_pairs=missing_pairs,
            junction_warn=junction_warn,
            rollup_junctions_warn=rollup_junc,
            rollup_junctions_warn_raw=rollup_junc_raw,
            junction_continuity_warn=junction_cont_warn,
            component_id=comp.get("component_id", ""),
            component_size=comp.get("component_size", ""),
            component_length_bp=comp.get("component_length_bp", ""),
            component_gc=comp.get("component_gc", ""),
            component_mt_genes=comp.get("component_mt_genes", ""),
            component_gene_content=comp.get("component_gene_content", ""),
            sample_l2_grade=sample_l2["sample_l2_grade"],
            sample_l2_complete_count=sample_l2["sample_l2_complete_count"],
            sample_l2_missing_count=sample_l2["sample_l2_missing_count"],
            sample_l2_total_expected=sample_l2["sample_l2_total_expected"],
            graph_median_depth=gmd_s,
            l3_threshold_floored=floored,
            self_contained=self_contained,
            is_isolated_or_dangling=is_free,
            off_topo=off_topo,
            mt_genes_complete=gene.get("mt_genes_complete", ""),
            pt_genes=gene.get("pt_genes", ""),
        )

    warn_map, warn_peers = _build_warn_adjacent_v4(adj, nodes)
    for nid, n in nodes.items():
        n.warn_adjacent = warn_map.get(nid, "")
        n.adjacent_warn_peers = ";".join(sorted(warn_peers.get(nid, [])))

    rollup_by_node = {nid: n.rollup_junctions_warn_raw for nid, n in nodes.items()}
    junction_seams = collect_warn_seams_from_junction_rows(
        _read_tsv(ga / "L3" / "L3_junction_continuity.tsv")
    )
    seams = merge_seam_sources(rollup_by_node, junction_seams)
    for nid, n in nodes.items():
        peers = seam_peers_for_node(nid, seams)
        n.seam_gap_peers = join_peers(peers)
        n.seam_gap_degree = len(peers)

    length_by_node = {nid: int(n.node_length or 0) for nid, n in nodes.items()}
    depth_ratio_by_node = {nid: n.depth_ratio for nid, n in nodes.items()}
    cdr = _component_depth_ratios(l1, depth_ratio_by_node, length_by_node)
    for nid, n in nodes.items():
        n.component_depth_ratio = cdr.get(nid, "")
        n._addendum3_seams = seams  # type: ignore[attr-defined]
    return nodes


def classify_sample(
    nodes: Dict[str, NodeEvidence],
    tool: str,
    species: str,
) -> List[L5Result]:
    classified: Dict[str, Dict[str, Any]] = {}
    for nid, n in nodes.items():
        classified[nid] = classify_node(n)
    burden = {
        nid: intrinsic_burden(c["phenomenon_sequence"]) for nid, c in classified.items()
    }
    seams = []
    if nodes:
        seams = getattr(next(iter(nodes.values())), "_addendum3_seams", []) or []
    linkage = assign_linkage_roles(seams, burden)
    results: List[L5Result] = []
    # Machine-table row order is evidence insertion order (L3 interior TSV /
    # historical builder ``nodes.items()``). Do not re-sort by
    # ``natural_node_id_key``; that would hide a real row-order drift against
    # the frozen V5 long table.
    for nid, n in nodes.items():
        c = classified[nid]
        role = linkage.get(nid, "")
        bur = burden.get(nid) or set()
        pri = review_priority_for(role, bur)
        if pri == "PRIMARY REVIEW":
            raise L5ContractError("illegal review_priority token PRIMARY REVIEW")
        dr = c["depth_ratio"]
        result = L5Result(
            tool=tool,
            species=species,
            node_id=nid,
            sample_l2_grade=n.sample_l2_grade or "",
            sample_l2_complete_count=n.sample_l2_complete_count,
            sample_l2_missing_count=_blank_zero(n.sample_l2_missing_count),
            sample_l2_total_expected=n.sample_l2_total_expected,
            graph_median_depth="" if n.graph_median_depth is None else str(n.graph_median_depth),
            l3_threshold_floored=n.l3_threshold_floored or "",
            component_id=n.component_id,
            component_size=n.component_size,
            component_length_bp=n.component_length_bp,
            component_gc=n.component_gc,
            component_mt_genes=_blank_zero(n.component_mt_genes),
            component_gene_content=n.component_gene_content or "",
            component_depth_ratio="" if n.component_depth_ratio is None else str(n.component_depth_ratio),
            node_type=c["node_type"],
            n_complete_mt_genes=c["n_complete_mt_genes"],
            n_complete_pt_genes=c["n_complete_pt_genes"],
            node_length_bp=n.node_length,
            identity_code=c["identity_code"],
            depth_ratio=format_depth_ratio(dr),
            phenomenon_topology=c["phenomenon_topology"],
            phenomenon_sequence=c["phenomenon_sequence"],
            phenomenon_structure=c["phenomenon_structure"],
            disposition_recommend=c["disposition_recommend"],
            risk_annotation=c["risk_annotation"] if c["disposition_recommend"] == "REVIEW" else "",
            origin_sequence=c["origin_sequence"] if c["disposition_recommend"] != "KEEP" else "",
            origin_inference_status=c["origin_inference_status"],
            origin_evidence_tier=origin_evidence_tier(
                c["origin_sequence"], c["phenomenon_sequence"], dr
            ),
            seam_gap_peers=n.seam_gap_peers or "",
            seam_gap_degree=n.seam_gap_degree or 0,
            adjacent_warn_peers=n.adjacent_warn_peers or "",
            linkage_role=role,
            review_priority=pri,
            evidence_summary=evidence_summary_from_result(c, n),
            suggested_action=suggested_action_from_result(c),
            t_disposition=c["t_disposition"],
            s_disposition=c["s_disposition"],
        )
        _assert_result_vocab(result)
        results.append(result)
    return results


def _assert_result_vocab(result: L5Result) -> None:
    fields = [
        result.phenomenon_topology,
        result.disposition_recommend,
        result.origin_inference_status,
        result.identity_code,
        result.review_priority,
        result.suggested_action,
        result.evidence_summary,
        result.risk_annotation,
        result.origin_sequence,
    ]
    for field_value in fields:
        tokens = re.split(r"[;\s,|]+", str(field_value or ""))
        for tok in FORBIDDEN_PRODUCT_TOKENS:
            if tok in tokens:
                raise L5ContractError(
                    f"forbidden token {tok} in L5Result {result.node_id}"
                )
    if result.disposition_recommend not in DISPOSITIONS:
        raise L5ContractError(f"illegal disposition {result.disposition_recommend}")
    if result.review_priority not in REVIEW_PRIORITIES:
        raise L5ContractError(f"illegal review_priority {result.review_priority!r}")
    if result.identity_code not in IDENTITY_CODES:
        raise L5ContractError(f"illegal identity_code {result.identity_code!r}")
    for code in _tags(result.origin_sequence):
        if code not in ORIGIN_SEQUENCE_CODES:
            raise L5ContractError(f"illegal origin code {code}")


# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------

def write_l5_node_disposition_tsv(results: Sequence[L5Result], output_path: Union[str, Path]) -> None:
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=V5_LONG_COLS, delimiter="\t", extrasaction="raise")
        writer.writeheader()
        for result in results:
            row = result.to_row()
            writer.writerow({k: "" if row[k] is None else row[k] for k in V5_LONG_COLS})
    logging.info("  Written: %s (%d node rows, %d cols)", path, len(results), len(V5_LONG_COLS))


def write_l5_sample_diagnosis(
    results: Sequence[L5Result],
    output_path: Union[str, Path],
    sample: str,
    overall_grade: str,
) -> None:
    path = Path(output_path)
    n_keep = sum(1 for r in results if r.disposition_recommend == "KEEP")
    n_review = sum(1 for r in results if r.disposition_recommend == "REVIEW")
    n_remove = sum(1 for r in results if r.disposition_recommend == "REMOVE")
    dominant = dominant_attribution(list(results))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=SAMPLE_DIAGNOSIS_COLS, delimiter="\t")
        writer.writeheader()
        writer.writerow(
            {
                "sample": sample,
                "overall_grade": overall_grade,
                "n_keep": n_keep,
                "n_review": n_review,
                "n_remove": n_remove,
                "dominant_attribution": dominant,
            }
        )
    logging.info("  Written: %s", path)


def write_replay_manifest(manifest: Dict[str, Any], output_path: Union[str, Path]) -> None:
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _exists(ga: Path, rel: str) -> bool:
    path = ga / rel
    return path.is_file() or path.is_dir()


def ensure_l4_repeat_clusters_at_root(l4_dir: Union[str, Path]) -> None:
    """Keep L4/assess_repeat_clusters.json as the live supporting file for L5."""
    l4 = Path(l4_dir)
    dest = l4 / "assess_repeat_clusters.json"
    if dest.is_file():
        return
    for cand in (
        l4 / "phase1-4_feature_extraction" / "repeat_clusters.json",
        l4 / "phase1-4_feature_extraction" / "assess_repeat_clusters.json",
        l4 / "repeat_clusters.json",
        l4.parent / "audit" / "L4" / "phase1-4_feature_extraction" / "repeat_clusters.json",
    ):
        if cand.is_file():
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(cand, dest)
            return


def _posix_rel(rel: str) -> str:
    return str(rel).replace("\\", "/").lstrip("./")


def _drop_rel(ga: Path, rel: str) -> bool:
    src = ga / rel
    if not src.exists():
        return False
    if src.is_dir():
        shutil.rmtree(src)
    else:
        src.unlink()
    return True


def _dir_has_files(path: Path) -> bool:
    if not path.is_dir():
        return False
    return any(p.is_file() for p in path.rglob("*"))


def _rel_present(ga: Path, rel: str, *, require_files_if_dir: bool = False) -> bool:
    path = ga / rel
    if path.is_file():
        return True
    if path.is_dir():
        if require_files_if_dir:
            return _dir_has_files(path)
        return True
    return False


def _restore_native_from_audit(ga: Path, rel: str) -> bool:
    """Restore leftover audit/<rel> into native without overwriting files.

    An existing empty native directory must still receive leftover files.
    Existing native files are kept; only missing files are moved. The audit
    source is removed only after a successful restore leaves it empty.
    """
    rel = _posix_rel(rel)
    native = ga / rel
    leftover = ga / "audit" / rel
    if not leftover.exists():
        return False
    if leftover.is_file():
        if native.exists():
            return False
        native.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(leftover), str(native))
        return True
    if not leftover.is_dir() or not _dir_has_files(leftover):
        return False
    if not native.exists():
        native.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(leftover), str(native))
        return True
    if not native.is_dir():
        return False
    moved = False
    for src in list(leftover.rglob("*")):
        if not src.is_file():
            continue
        dest = native / src.relative_to(leftover)
        if dest.exists():
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(src), str(dest))
        moved = True
    if moved and not _dir_has_files(leftover):
        shutil.rmtree(leftover, ignore_errors=True)
    return moved


def _prune_empty_dir(ga: Path, rel: str) -> bool:
    path = ga / rel
    if path.is_dir() and not _dir_has_files(path):
        shutil.rmtree(path)
        return True
    return False


def _inventory_files(ga: Path) -> List[str]:
    if not ga.is_dir():
        return []
    out = []
    for path in ga.rglob("*"):
        if path.is_file():
            out.append(_posix_rel(path.relative_to(ga).as_posix()))
    return sorted(out)


def _covers(rel: str, declared: Sequence[str]) -> bool:
    rel = _posix_rel(rel)
    for item in declared:
        item = _posix_rel(item)
        if rel == item or rel.startswith(item.rstrip("/") + "/"):
            return True
    return False


def _forbidden_rel(rel: str) -> bool:
    rel = _posix_rel(rel)
    if rel in FORBIDDEN_DEFAULT_RELPATHS or rel in FORBIDDEN_DEFAULT_DIR_RELPATHS:
        return True
    for prefix in FORBIDDEN_PREFIXES:
        if rel == prefix.rstrip("/") or rel.startswith(prefix):
            return True
    name = Path(rel).name
    if name in ("gene_query.fasta", "repeat_query.fasta"):
        return True
    return False


def _drop_scratch_prefixes(ga: Path) -> List[str]:
    dropped: List[str] = []
    if not ga.is_dir():
        return dropped
    for child in list(ga.iterdir()):
        if any(child.name.startswith(prefix) for prefix in SCRATCH_DIR_PREFIXES):
            if child.is_dir():
                shutil.rmtree(child, ignore_errors=True)
            elif child.is_file():
                child.unlink()
            dropped.append(child.name)
    return dropped


def cleanup_internal_scratch(
    output_dir: Union[str, Path],
    work_dir: Optional[Union[str, Path]] = None,
) -> List[str]:
    """Delete internal scratch and query FASTA after HTML/replay have consumed them."""
    ga = Path(output_dir)
    dropped: List[str] = []
    if work_dir:
        wd = Path(work_dir)
        if wd.is_dir():
            shutil.rmtree(wd, ignore_errors=True)
            dropped.append(str(wd))
    dropped.extend(_drop_scratch_prefixes(ga))
    for rel in (
        "L5/gene_query.fasta",
        "L5/repeat_query.fasta",
        "gene_query.fasta",
        "repeat_query.fasta",
    ):
        if _drop_rel(ga, rel):
            dropped.append(rel)
    if _drop_rel(ga, "audit"):
        dropped.append("audit")
    return dropped


def finalize_user_outputs(
    output_dir: Union[str, Path],
    keep_audit: bool = False,
) -> Dict[str, Any]:
    """Keep necessary evidence in native L1–L5; never create graph_assess/audit/.

    ``keep_audit`` is accepted for CLI compatibility and does not retain
    optional debug products. Empty N/A directories are pruned, not invented.
    """
    ga = Path(output_dir)
    ensure_l4_repeat_clusters_at_root(ga / "L4")
    restored: List[str] = []
    dropped: List[str] = []
    pruned: List[str] = []
    kept: List[str] = []
    for rel in NATIVE_EVIDENCE_FILE_RELPATHS + NATIVE_EVIDENCE_DIR_RELPATHS:
        if _restore_native_from_audit(ga, rel):
            restored.append(rel)
        if _rel_present(ga, rel, require_files_if_dir=True):
            kept.append(rel)
    if _drop_rel(ga, "audit"):
        dropped.append("audit")
    for rel in DROP_ALWAYS_RELPATHS:
        if rel == "audit":
            continue
        if _drop_rel(ga, rel):
            dropped.append(rel)
    dropped.extend(_drop_scratch_prefixes(ga))
    for rel in REQUIRED_NATIVE_DIR_RELPATHS + CONDITIONAL_NATIVE_DIR_RELPATHS:
        if _prune_empty_dir(ga, rel):
            pruned.append(rel)
            if rel in kept:
                kept.remove(rel)
    return {
        "kept": kept,
        "restored": restored,
        "dropped": dropped,
        "pruned": pruned,
        "keep_audit": bool(keep_audit),
        "audit_dir_present": (ga / "audit").exists(),
    }


def write_output_manifest(
    output_dir: Union[str, Path],
    *,
    sample_id: str,
    candidate_commit: str,
    keep_audit: bool = False,
    extra_present: Optional[Sequence[str]] = None,
    provenance: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Record native L1–L5 inventory; unclassified_present must be empty."""
    ga = Path(output_dir)
    present = []
    missing = []
    for rel in AUTHORITATIVE_USER_RELPATHS:
        if rel == OUTPUT_MANIFEST_NAME:
            continue
        if _exists(ga, rel):
            present.append(rel)
        else:
            missing.append(rel)
    supporting_present = [rel for rel in SUPPORTING_USER_RELPATHS if _exists(ga, rel)]
    supporting_missing = [rel for rel in SUPPORTING_USER_RELPATHS if not _exists(ga, rel)]
    supporting_conditional_present = [
        rel for rel in SUPPORTING_CONDITIONAL_RELPATHS if _exists(ga, rel)
    ]
    supporting_conditional_missing = [
        rel for rel in SUPPORTING_CONDITIONAL_RELPATHS if not _exists(ga, rel)
    ]
    required_present = [
        rel for rel in REQUIRED_NATIVE_RELPATHS
        if _rel_present(ga, rel, require_files_if_dir=True)
    ]
    required_missing = [
        rel for rel in REQUIRED_NATIVE_RELPATHS if rel not in required_present
    ]
    conditional_present = [
        rel for rel in CONDITIONAL_NATIVE_DIR_RELPATHS
        if _rel_present(ga, rel, require_files_if_dir=True)
    ]
    conditional_missing = [
        rel for rel in CONDITIONAL_NATIVE_DIR_RELPATHS if rel not in conditional_present
    ]
    forbidden_present = [
        rel for rel in FORBIDDEN_DEFAULT_RELPATHS if _exists(ga, rel)
    ]
    inventory = _inventory_files(ga)
    for rel in inventory:
        if _forbidden_rel(rel):
            top = rel.split("/", 1)[0]
            marker = "audit" if top == "audit" or rel.startswith("audit/") else rel
            if marker not in forbidden_present:
                if rel.startswith("audit/") or rel == "audit":
                    if "audit" not in forbidden_present:
                        forbidden_present.append("audit")
                elif rel not in forbidden_present:
                    forbidden_present.append(rel)
    declared = (
        list(AUTHORITATIVE_USER_RELPATHS)
        + list(SUPPORTING_USER_RELPATHS)
        + list(SUPPORTING_CONDITIONAL_RELPATHS)
        + list(REQUIRED_NATIVE_RELPATHS)
        + list(CONDITIONAL_NATIVE_DIR_RELPATHS)
        + list(FORBIDDEN_DEFAULT_RELPATHS)
        + list(FORBIDDEN_DEFAULT_DIR_RELPATHS)
        + list(extra_present or [])
    )
    unclassified_present = [
        rel for rel in inventory
        if rel != OUTPUT_MANIFEST_NAME
        and not _covers(rel, declared)
        and not _forbidden_rel(rel)
    ]
    payload = {
        "schema_version": OUTPUT_MANIFEST_SCHEMA,
        "sample_id": sample_id,
        "candidate_commit": candidate_commit,
        "keep_audit": bool(keep_audit),
        "audit_dir_present": (ga / "audit").exists(),
        "authoritative": list(AUTHORITATIVE_USER_RELPATHS),
        "authoritative_present": present,
        "authoritative_missing": missing,
        "supporting": list(SUPPORTING_USER_RELPATHS),
        "supporting_present": supporting_present,
        "supporting_missing": supporting_missing,
        "supporting_conditional": list(SUPPORTING_CONDITIONAL_RELPATHS),
        "supporting_conditional_present": supporting_conditional_present,
        "supporting_conditional_missing": supporting_conditional_missing,
        "required": list(REQUIRED_NATIVE_RELPATHS),
        "required_present": required_present,
        "required_missing": required_missing,
        "conditional": list(CONDITIONAL_NATIVE_DIR_RELPATHS),
        "conditional_present": conditional_present,
        "conditional_missing": conditional_missing,
        "forbidden": list(FORBIDDEN_DEFAULT_RELPATHS),
        "forbidden_present": forbidden_present,
        "unclassified_present": unclassified_present,
        "extra_present": list(extra_present or []),
        "support_threshold_ratio": (provenance or {}).get("support_threshold_ratio", ""),
        "graph_median_depth": (provenance or {}).get("graph_median_depth", ""),
        "support_threshold": (provenance or {}).get("support_threshold", ""),
        "run_parameters": dict(provenance or {}),
    }
    path = ga / OUTPUT_MANIFEST_NAME
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    if OUTPUT_MANIFEST_NAME not in payload["authoritative_present"]:
        payload["authoritative_present"].append(OUTPUT_MANIFEST_NAME)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    logging.info("  Written: %s", path)
    return payload


def run_native_l5(
    sample_dir: Union[str, Path],
    taxon: str,
    tool_label: str,
    gfa_path: Union[str, Path],
    output_dir: Union[str, Path],
    *,
    expected_fingerprint: Optional[Dict[str, Any]] = None,
    candidate_commit: str = "",
    parameters: Optional[Dict[str, Any]] = None,
    database_id: str = "not_recorded",
    database_manifest_sha256: str = "not_recorded",
    sample_name: str = "",
    require_commit: bool = False,
) -> Dict[str, Any]:
    ga = _graph_assess_dir(sample_dir)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    gfa = Path(gfa_path)
    # Product identity is one canonical sample_id (default GFA stem).
    # Evaluation pair tool/species mapping stays in the harness, not here.
    species_label = canonical_sample_id(gfa, sample_name) or (taxon or "")
    if not species_label:
        raise L5ContractError("canonical sample_id is empty")
    commit = (candidate_commit or "").strip()
    if require_commit and not commit:
        raise L5ContractError(
            "candidate_commit is required and must be non-empty in regression/live assess"
        )
    product_tool = tool_label or PRODUCT_TOOL_LABEL
    actual_fp = compute_replay_fingerprint(
        ga,
        taxon,
        product_tool,
        gfa,
        candidate_commit=commit,
        parameters=parameters,
        database_id=database_id,
        database_manifest_sha256=database_manifest_sha256,
        output_dir=str(out),
        sample_id=species_label,
    )
    if expected_fingerprint is not None:
        compare_fingerprints(expected_fingerprint, actual_fp)
    nodes = assemble_native_evidence(ga, taxon, product_tool, gfa)
    results = classify_sample(nodes, product_tool, species_label)
    grade = aggregate_sample_grade([r.disposition_recommend for r in results])
    try:
        write_l5_node_disposition_tsv(results, out / "L5_node_disposition.tsv")
        write_l5_sample_diagnosis(
            results,
            out / "L5_sample_diagnosis.tsv",
            species_label,
            grade,
        )
        write_replay_manifest(actual_fp, out / "ld_la5_replay_manifest.json")
    except Exception as exc:
        raise L5ContractError(f"L5 product write failed: {exc}") from exc
    logging.info(
        "  L5 three-axis: %d node(s) KEEP/REVIEW/REMOVE=%s/%s/%s; sample_grade=%s",
        len(results),
        sum(1 for r in results if r.disposition_recommend == "KEEP"),
        sum(1 for r in results if r.disposition_recommend == "REVIEW"),
        sum(1 for r in results if r.disposition_recommend == "REMOVE"),
        grade,
    )
    return {
        "results": results,
        "sample_grade": grade,
        "nodes": nodes,
        "fingerprint": actual_fp,
        "html_rows": [r.to_html_row() for r in results],
    }


def replay_l5(
    sample_dir: Union[str, Path],
    taxon: str,
    tool_label: str,
    gfa_path_or_run_context: Union[str, Path, Dict[str, Any]],
    expected_fingerprint: Dict[str, Any],
    output_dir: Union[str, Path],
    **kwargs: Any,
) -> Dict[str, Any]:
    """Internal L5 replay. Not a public CLI."""
    if expected_fingerprint is None:
        raise L5ContractError("replay_l5 requires expected_fingerprint (no allow-stale)")
    if isinstance(gfa_path_or_run_context, dict):
        gfa_path = gfa_path_or_run_context.get("gfa_path") or gfa_path_or_run_context.get("gfa")
        if not gfa_path:
            raise L5ContractError("run context missing gfa_path")
    else:
        gfa_path = gfa_path_or_run_context
    # Replay must reuse the original run's canonical sample_id. The live
    # product default is GFA stem, but an explicit --sample-id (or a
    # harness override) is recorded on the fingerprint and must round-trip.
    if not (kwargs.get("sample_name") or "").strip():
        fp_sample = str(expected_fingerprint.get("sample") or "").strip()
        if fp_sample:
            kwargs["sample_name"] = fp_sample
    return run_native_l5(
        sample_dir,
        taxon,
        tool_label,
        gfa_path,
        output_dir,
        expected_fingerprint=expected_fingerprint,
        **kwargs,
    )


def scan_forbidden_tokens(text: str) -> List[str]:
    hits = []
    for tok in FORBIDDEN_PRODUCT_TOKENS:
        if tok in text:
            hits.append(tok)
    return hits
