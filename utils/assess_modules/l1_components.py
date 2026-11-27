"""L1 connected-component facts (L-C).

Migrates the downstream ``build_components_for_sample`` semantics
(``l5_addendum3_columns.py``) into Assess so component identity is a GFA
topology fact computed after L2 gene annotation, not an L5 add-on.

Numbering is ``(-size, first node id)`` where size is **node count**, not
bp. ``component_id == 0`` is therefore the largest-by-count component; it
is not MAIN. Do not restore MAIN/OFF-MAIN, largest-bp "main graph", or
``component_id==0`` as a main-graph proxy (L-A4 / D4).

L1 persists ``L1/L1_node_components.tsv`` without ``component_depth_ratio``
(that field needs the L3 graph median). The in-memory builder still
computes depth_ratio when callers supply per-node ratios, matching the
downstream function exactly.
"""
from __future__ import annotations

import csv
import os
from collections import Counter, defaultdict
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

COMPONENT_GENE_CONTENT_VOCAB = frozenset(
    {"MT_PT_DUAL", "MT_ONLY", "PT_ONLY", "NO_GENE"}
)

L1_COMPONENT_COLUMNS: List[str] = [
    "node_id",
    "component_id",
    "component_size",
    "component_length_bp",
    "component_gc",
    "component_mt_genes",
    "component_gene_content",
]


def adjacency_from_links(links: Sequence[Sequence[str]]) -> Dict[str, set]:
    """Undirected adjacency from GFA L-line tuples (4- or 5-field)."""
    adj: Dict[str, set] = {}
    for lk in links:
        if len(lk) < 4:
            continue
        a, b = lk[0], lk[2]
        if not a or not b:
            continue
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    return adj


def build_components_for_sample(
    node_ids: Sequence[str],
    adj: Dict[str, set],
    gene_by_node: Dict[str, Tuple[int, int]],
    depth_ratio_by_node: Dict[str, Optional[float]],
    length_by_node: Dict[str, int],
    gfa_segment_ids: Optional[Set[str]] = None,
    seq_by_node: Optional[Dict[str, str]] = None,
    *,
    strict_gfa: bool = True,
) -> Dict[str, Dict[str, Any]]:
    """Union-find components restricted to ``node_ids``.

    Returns per-node dict with component_id/size/gene_content/depth_ratio
    plus Graph-report fields: length_bp, gc, mt_genes.
    If ``strict_gfa`` and gfa_segment_ids is provided, raises when sets differ.

    Semantics are copied from the frozen downstream helper; do not "fix"
    numbering to largest-bp or treat cid 0 as MAIN.
    """
    ids = list(node_ids)
    id_set = set(ids)
    if strict_gfa and gfa_segment_ids is not None and gfa_segment_ids != id_set:
        only_gfa = sorted(gfa_segment_ids - id_set)[:8]
        only_table = sorted(id_set - gfa_segment_ids)[:8]
        raise ValueError(
            f"GFA segments != table nodes (gfa_only={only_gfa} table_only={only_table})"
        )

    parent = {n: n for n in ids}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for node in ids:
        for peer in adj.get(node, ()):
            if peer not in parent:
                continue
            a, b = find(node), find(peer)
            if a != b:
                parent[a] = b

    groups: Dict[str, List[str]] = defaultdict(list)
    for node in ids:
        groups[find(node)].append(node)

    ordered = sorted(groups.values(), key=lambda g: (-len(g), sorted(g)[0]))
    out: Dict[str, Dict[str, Any]] = {}
    for cid, members in enumerate(ordered):
        mt = sum(gene_by_node.get(m, (0, 0))[0] for m in members)
        pt = sum(gene_by_node.get(m, (0, 0))[1] for m in members)
        if mt and pt:
            content = "MT_PT_DUAL"
        elif mt:
            content = "MT_ONLY"
        elif pt:
            content = "PT_ONLY"
        else:
            content = "NO_GENE"

        # Length-weighted mean of depth_ratio (AUXILIARY report only).
        # L1 does not persist this field; L3 median is required to populate it.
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
        comp_dr = (num / den) if den else ""

        # Graph-layer stats: length / GC from GFA sequences when available.
        table_len = int(sum(int(length_by_node.get(m, 0) or 0) for m in members))
        comp_len = table_len
        comp_gc = ""
        if seq_by_node is not None:
            seqs = [(seq_by_node.get(m) or "") for m in members]
            gfa_len = sum(len(s) for s in seqs)
            if gfa_len > 0:
                comp_len = int(gfa_len)
            bases = "".join(seqs).upper()
            acgt = sum(1 for ch in bases if ch in "ACGT")
            gc_n = sum(1 for ch in bases if ch in "GC")
            if acgt > 0:
                comp_gc = f"{(100.0 * gc_n / acgt):.2f}"

        for m in members:
            out[m] = {
                "component_id": cid,
                "component_size": len(members),
                "component_gene_content": content,
                "component_depth_ratio": (
                    f"{comp_dr:.6g}" if isinstance(comp_dr, float) else ""
                ),
                "component_length_bp": comp_len,
                "component_gc": comp_gc,
                "component_mt_genes": int(mt),
            }
    return out


def summarize_component_gene_content(
    per_node: Dict[str, Dict[str, Any]],
) -> Dict[str, int]:
    """Unique-component counts by closed gene-content vocabulary."""
    seen: Dict[int, str] = {}
    for meta in per_node.values():
        cid = meta.get("component_id")
        if cid is None or cid in seen:
            continue
        content = meta.get("component_gene_content") or "NO_GENE"
        seen[int(cid)] = content
    counts = Counter(seen.values())
    return {k: int(counts.get(k, 0)) for k in (
        "MT_PT_DUAL", "MT_ONLY", "PT_ONLY", "NO_GENE"
    )}


def write_l1_node_components_tsv(
    per_node: Dict[str, Dict[str, Any]],
    path: str,
) -> None:
    """Persist per-node component facts. Omits component_depth_ratio."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    rows = sorted(
        per_node.items(),
        key=lambda kv: (int(kv[1].get("component_id", 0)), kv[0]),
    )
    with open(path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=L1_COMPONENT_COLUMNS, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        for nid, meta in rows:
            writer.writerow({
                "node_id": nid,
                "component_id": meta.get("component_id", ""),
                "component_size": meta.get("component_size", ""),
                "component_length_bp": meta.get("component_length_bp", ""),
                "component_gc": meta.get("component_gc", ""),
                "component_mt_genes": meta.get("component_mt_genes", ""),
                "component_gene_content": meta.get("component_gene_content", ""),
            })


def load_l1_node_components_tsv(path: str) -> Dict[str, Dict[str, Any]]:
    """Read ``L1_node_components.tsv`` keyed by node_id.

    Downstream compatibility: prefer this table; fall back to rebuilding
    from GFA only when the file is absent.
    """
    out: Dict[str, Dict[str, Any]] = {}
    if not path or not os.path.isfile(path):
        return out
    with open(path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            nid = (row.get("node_id") or "").strip()
            if not nid:
                continue
            cid_raw = row.get("component_id", "")
            size_raw = row.get("component_size", "")
            len_raw = row.get("component_length_bp", "")
            mt_raw = row.get("component_mt_genes", "")
            try:
                cid = int(cid_raw) if cid_raw != "" else ""
            except ValueError:
                cid = cid_raw
            try:
                size = int(size_raw) if size_raw != "" else ""
            except ValueError:
                size = size_raw
            try:
                length_bp = int(len_raw) if len_raw != "" else ""
            except ValueError:
                length_bp = len_raw
            try:
                mt_genes = int(mt_raw) if mt_raw != "" else 0
            except ValueError:
                mt_genes = mt_raw
            out[nid] = {
                "component_id": cid,
                "component_size": size,
                "component_length_bp": length_bp,
                "component_gc": row.get("component_gc", ""),
                "component_mt_genes": mt_genes,
                "component_gene_content": row.get("component_gene_content", ""),
            }
    return out


def gene_content_by_node(per_node: Dict[str, Dict[str, Any]]) -> Dict[str, str]:
    return {
        nid: str(meta.get("component_gene_content") or "")
        for nid, meta in per_node.items()
    }
