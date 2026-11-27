#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
GFA Preprocessing Module for MitoCart v4.7

Simplifies GFA graphs by merging uniquely connected simple-simple node pairs
(linear chains) into single nodes. This reduces noise from assemblers like PMAT
that produce many small linear fragments, improving downstream assessment
readability without altering graph topology semantics.

Implementation uses a directed-vertex model (inspired by gfatools gfa_ug_gen):
    Each segment S has two directed vertices: S*2 (forward/+) and S*2+1 (reverse/-).
    A GFA link "A fo -> B to" becomes two directed arcs:
        vtx(A, fo) -> vtx(B, to)   and its twin
        vtx(B, !to) -> vtx(A, !fo)
    Unitig traversal and link rewiring are done entirely via integer arithmetic on
    vertex IDs, eliminating manual orientation-flip bookkeeping.

This resolves the orientation-rewiring bug present in the previous string-based
implementation where merging A->B (with to_orient=='-') incorrectly flipped the
orientation of all remaining B references.

Version: 2.0
Created: 2026-05-13
Updated: 2026-05-18 (fix fn orientation flip in merge rewiring)
"""

import logging
import os
from collections import defaultdict
from typing import Dict, List, Optional, Tuple


def preprocess_gfa(gfa_path: str, output_dir: str) -> Optional[str]:
    """
    Preprocess a GFA file by merging linear simple-simple node chains.

    Iteratively merges node pairs where:
    - Node A has exactly 1 outgoing link to Node B
    - Node B has exactly 1 incoming link from Node A
    - No other links connect to the A->B junction

    After merging, nodes are renamed by descending sequence length (edge_1,
    edge_2, ...) and a preprocessed.gfa file is written.

    If no merges are possible, the original GFA is returned unchanged (no
    preprocessed.gfa is written).

    Args:
        gfa_path: Path to input GFA file.
        output_dir: Directory to write preprocessed.gfa.

    Returns:
        Path to the GFA to use for assessment (preprocessed or original).
        None if parsing fails.
    """
    sequences, links, tags = _parse_gfa_full(gfa_path)
    if sequences is None:
        return None

    if not links:
        logging.info("  GFA preprocess: no links, skipping merge.")
        return gfa_path

    merged_seqs, merged_links, merged_tags, merge_count = _merge_linear_chains(
        sequences, links, tags
    )

    if merge_count == 0:
        logging.info("  GFA preprocess: no linear chains to merge, using original.")
        return gfa_path

    renamed_seqs, renamed_links, renamed_tags, name_map = _rename_by_length(
        merged_seqs, merged_links, merged_tags
    )

    output_path = os.path.join(output_dir, 'preprocessed.gfa')
    _write_gfa(renamed_seqs, renamed_links, renamed_tags, output_path)

    logging.info(
        f"  GFA preprocess: merged {merge_count} linear chain(s). "
        f"{len(sequences)} nodes -> {len(renamed_seqs)} nodes. "
        f"Output: preprocessed.gfa"
    )

    return output_path


def _parse_gfa_full(
    gfa_path: str,
) -> Tuple[Optional[Dict[str, str]], Optional[List], Optional[Dict[str, List[str]]]]:
    """Parse S and L lines from GFA, preserving orientation and optional tags."""
    sequences = {}
    links = []
    tags: Dict[str, List[str]] = {}  # node_id -> list of extra tag fields
    if not os.path.exists(gfa_path):
        logging.error(f"  GFA preprocess: file not found: {gfa_path}")
        return None, None, None

    with open(gfa_path, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if not parts:
                continue
            if parts[0] == 'S' and len(parts) >= 3:
                node_id = parts[1]
                sequences[node_id] = parts[2]
                # Preserve optional tags (DP:f:, LN:i:, etc.) from position 3 onward
                if len(parts) > 3:
                    tags[node_id] = parts[3:]
            elif parts[0] == 'L' and len(parts) >= 6:
                links.append({
                    'from': parts[1],
                    'from_orient': parts[2],
                    'to': parts[3],
                    'to_orient': parts[4],
                    'overlap': parts[5],
                })
    return sequences, links, tags


# ---------------------------------------------------------------------------
# Directed-vertex model helpers
# ---------------------------------------------------------------------------

def _seg_to_vtx(seg_idx: int, orient: str) -> int:
    """Convert segment index + orientation to directed vertex ID.

    vtx = seg_idx * 2       if orient == '+'
    vtx = seg_idx * 2 + 1   if orient == '-'
    """
    return seg_idx * 2 if orient == '+' else seg_idx * 2 + 1


def _vtx_to_seg_orient(vtx: int) -> Tuple[int, str]:
    """Convert directed vertex ID back to (seg_idx, orient)."""
    return vtx >> 1, '+' if (vtx & 1) == 0 else '-'


def _twin(vtx: int) -> int:
    """Return the reverse-complement (twin) vertex: flip the lowest bit."""
    return vtx ^ 1


def _merge_linear_chains(
    sequences: Dict[str, str],
    links: List[Dict],
    tags: Dict[str, List[str]],
) -> Tuple[Dict[str, str], List[Dict], Dict[str, List[str]], int]:
    """
    Iteratively merge simple-simple linear node pairs using a directed-vertex model.

    A merge is valid when the forward arc A->B satisfies:
    - vtx(A, fo) has out-degree == 1  (only goes to vtx(B, to))
    - vtx(B, to) has in-degree == 1   (only reached from vtx(A, fo))
    - A != B  (no self-loop)

    After merging A and B into A:
    - Sequence of merged node = concat(A in fo-direction, B in to-direction)
    - All arcs that referenced vtx(B, to) or vtx(B, !to) are rewritten to
      reference the corresponding vertex of the merged node A, using only
      integer arithmetic on vertex IDs (no string-based orient flip).
    """
    seqs = dict(sequences)
    lnks = list(links)
    seg_tags = dict(tags)
    total_merges = 0

    while True:
        # Assign stable integer indices to current segment names
        seg_names = list(seqs.keys())
        seg_idx: Dict[str, int] = {name: i for i, name in enumerate(seg_names)}

        # Build adjacency in vertex space
        # arc: vtx_from -> vtx_to
        out_neighbors: Dict[int, List[Tuple[int, int]]] = defaultdict(list)  # vtx -> [(vtx_to, link_idx)]
        in_neighbors: Dict[int, List[Tuple[int, int]]] = defaultdict(list)   # vtx -> [(vtx_from, link_idx)]

        valid_links = []
        for i, lnk in enumerate(lnks):
            fn = lnk['from']
            tn = lnk['to']
            if fn not in seg_idx or tn not in seg_idx:
                continue
            fo = lnk['from_orient']
            to = lnk['to_orient']
            vtx_f = _seg_to_vtx(seg_idx[fn], fo)
            vtx_t = _seg_to_vtx(seg_idx[tn], to)
            link_i = len(valid_links)
            valid_links.append(lnk)
            out_neighbors[vtx_f].append((vtx_t, link_i))
            in_neighbors[vtx_t].append((vtx_f, link_i))
            # twin arcs (reverse complement direction)
            out_neighbors[_twin(vtx_t)].append((_twin(vtx_f), link_i))
            in_neighbors[_twin(vtx_f)].append((_twin(vtx_t), link_i))

        lnks = valid_links

        merged_any = False
        for i, lnk in enumerate(lnks):
            fn = lnk['from']
            tn = lnk['to']
            if fn == tn:
                continue

            fo = lnk['from_orient']
            to = lnk['to_orient']
            vtx_f = _seg_to_vtx(seg_idx[fn], fo)
            vtx_t = _seg_to_vtx(seg_idx[tn], to)

            # Degree checks on directed vertices
            if len(out_neighbors[vtx_f]) != 1:
                continue
            if len(in_neighbors[vtx_t]) != 1:
                continue

            # Both nodes must be "simple": exactly one link on each end (no branching,
            # no dangling). In the directed-vertex model each GFA link creates 2 arcs
            # (the arc + its twin), so a simple linear node has total out-degree == 2
            # (one per direction).  Dangling nodes have total_out == 1;
            # hub/branching nodes have total_out > 2.  Only merge when both == 2.
            fn_out_total = len(out_neighbors[vtx_f]) + len(out_neighbors[_twin(vtx_f)])
            tn_out_total = len(out_neighbors[vtx_t]) + len(out_neighbors[_twin(vtx_t)])
            if fn_out_total != 2 or tn_out_total != 2:
                continue

            # ---- Merge sequences ----
            new_seq = _concat_sequences(
                seqs[fn], fo, seqs[tn], to, lnk['overlap']
            )
            seqs[fn] = new_seq
            del seqs[tn]

            # Keep tags from fn; DP:f: tag from tn is discarded (length-weighted
            # mean depth would need recalculation, but DP tags are only used for
            # L1 display and will be absent from preprocessed.gfa without reads).
            if tn in seg_tags:
                del seg_tags[tn]

            # ---- Rewire links using vertex arithmetic ----
            # vtx(B, to) was the "enter" vertex of B in this merge.
            # After merge, the merged node A is laid out as:
            #   [A in fo-direction] ++ [B in to-direction]
            # The "enter" side of B (vtx_t) maps to vtx(A, fo) == vtx_f's twin's twin
            # i.e. the 3'-end of the merged sequence in the + orientation.
            #
            # More precisely using vertex IDs:
            #   vtx_f            = seg_idx[fn]*2 + (0 if fo=='+' else 1)
            #   vtx_f_twin       = vtx_f ^ 1  (opposite end of fn)
            #   vtx_t            = seg_idx[tn]*2 + (0 if to=='+' else 1)
            #   vtx_t_twin       = vtx_t ^ 1
            #
            # The merged node A inherits fn's vertex IDs. The two external
            # connection points of the merged node are:
            #   "left" side  = vtx(fn, fo)^1 = vtx_f_twin  (was fn's entry)
            #   "right" side = vtx(tn, to)^1 = vtx_t_twin  (was B's exit)
            #
            # Any arc that referenced vtx_t should now reference vtx_f (the
            # interior junction, which disappears) — NO: those arcs are being
            # removed. Any arc that referenced vtx_t_twin (B's exit) should
            # now reference seg(fn) with orientation derived from vtx_t_twin's
            # bit and the merge orientation.
            #
            # The mapping is:
            #   old vtx_t_twin in terms of new fn vertex:
            #     The merged sequence end that corresponds to B's exit is:
            #       if to == '+': B was traversed +, exit at B's 3'-end = vtx(B,+)^1 = vtx(B,-)
            #                     In merged A, this is the new 3'-end of A when A is read +
            #                     So it maps to vtx(fn, '+')^1 = vtx_f if fo=='+', else vtx_f^1
            #       The general rule: vtx_t_twin maps to vtx_f ^ (0 if to==fo else 1)? No —
            #
            # Simplest correct derivation using orientation algebra:
            #   After merge of arc (fn,fo)->(tn,to):
            #   The merged node is named fn, and its "canonical +" orientation goes:
            #       fn_5' ... fn_3'=tn_fo_entry ... tn_fo_exit ... tn_3'
            #   A link (X,xo)->(tn,yt) that previously exited via tn's yt-side:
            #     - tn's yt-side exit in merged = yt-side of tn in the merged orientation.
            #     - In the merged node, tn is embedded with orientation `to` relative to fn's fo.
            #     - So tn's '+'-end in the merged node maps to fn's '+'-end if to=='+', or fn's '-'-end if to=='-'.
            #       (when fo=='+'; if fo=='-' the whole chain is reverse-complemented.)
            #     - General: new_orient_of_tn_plus_in_merged = fo XOR to XOR '+'
            #       i.e. if fo==to, then tn's + maps to fn's +; else tn's + maps to fn's -.
            #       Equivalently: delta = (vtx_f & 1) ^ (vtx_t & 1)
            #         new_vtx = vtx for fn with orientation bit = original tn orientation bit XOR delta
            #
            # For any arc referencing old tn vertex vtx_old:
            #   vtx_old seg_idx = seg_idx[tn], orient bit = vtx_old & 1
            #   delta = (vtx_f & 1) ^ (vtx_t & 1)
            #   new_orient_bit = (vtx_old & 1) ^ delta
            #   new_vtx = seg_idx[fn]*2 + new_orient_bit

            delta = (vtx_f & 1) ^ (vtx_t & 1)
            fn_delta = vtx_f & 1  # 1 when fo=='-', 0 when fo=='+'

            new_links = []
            for j, l2 in enumerate(lnks):
                if j == i:
                    continue
                from_was_fn = (l2['from'] == fn)
                to_was_fn = (l2['to'] == fn)

                updated = dict(l2)
                if updated['from'] == tn:
                    old_bit = 0 if updated['from_orient'] == '+' else 1
                    new_bit = old_bit ^ delta
                    updated['from'] = fn
                    updated['from_orient'] = '+' if new_bit == 0 else '-'
                if updated['to'] == tn:
                    old_bit = 0 if updated['to_orient'] == '+' else 1
                    new_bit = old_bit ^ delta
                    updated['to'] = fn
                    updated['to_orient'] = '+' if new_bit == 0 else '-'
                if fn_delta:
                    if from_was_fn:
                        old_bit = 0 if updated['from_orient'] == '+' else 1
                        updated['from_orient'] = '+' if (old_bit ^ fn_delta) == 0 else '-'
                    if to_was_fn:
                        old_bit = 0 if updated['to_orient'] == '+' else 1
                        updated['to_orient'] = '+' if (old_bit ^ fn_delta) == 0 else '-'
                new_links.append(updated)

            lnks = new_links
            total_merges += 1
            merged_any = True
            break

        if not merged_any:
            break

    return seqs, lnks, seg_tags, total_merges


def _concat_sequences(
    seq_a: str, orient_a: str,
    seq_b: str, orient_b: str,
    overlap: str
) -> str:
    """Concatenate two sequences respecting orientation and overlap."""
    a = seq_a if orient_a == '+' else _revcomp(seq_a)
    b = seq_b if orient_b == '+' else _revcomp(seq_b)

    overlap_len = _parse_overlap(overlap)
    if overlap_len > 0 and overlap_len < len(b):
        return a + b[overlap_len:]
    return a + b


def _parse_overlap(overlap: str) -> int:
    """Parse GFA overlap field (e.g., '0M', '100M', '*')."""
    if overlap == '*' or not overlap:
        return 0
    overlap = overlap.strip()
    if overlap.endswith('M'):
        try:
            return int(overlap[:-1])
        except ValueError:
            return 0
    try:
        return int(overlap)
    except ValueError:
        return 0


def _revcomp(seq: str) -> str:
    """Reverse complement a DNA sequence."""
    comp = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
    return seq.translate(comp)[::-1]


def _rename_by_length(
    sequences: Dict[str, str],
    links: List[Dict],
    tags: Dict[str, List[str]],
) -> Tuple[Dict[str, str], List[Dict], Dict[str, List[str]], Dict[str, str]]:
    """Rename nodes by descending length: edge_1, edge_2, ..."""
    sorted_names = sorted(sequences.keys(), key=lambda n: len(sequences[n]), reverse=True)
    name_map = {}
    for i, old_name in enumerate(sorted_names, 1):
        name_map[old_name] = f"edge_{i}"

    new_seqs = {name_map[n]: seq for n, seq in sequences.items()}
    new_tags = {name_map[n]: t for n, t in tags.items() if n in name_map}
    new_links = []
    for lnk in links:
        new_links.append({
            'from': name_map.get(lnk['from'], lnk['from']),
            'from_orient': lnk['from_orient'],
            'to': name_map.get(lnk['to'], lnk['to']),
            'to_orient': lnk['to_orient'],
            'overlap': lnk['overlap'],
        })

    return new_seqs, new_links, new_tags, name_map


def _write_gfa(
    sequences: Dict[str, str],
    links: List[Dict],
    tags: Dict[str, List[str]],
    output_path: str,
) -> None:
    """Write sequences and links to a GFA file, preserving optional tags."""
    sorted_names = sorted(
        sequences.keys(),
        key=lambda n: int(n.split('_')[1]) if '_' in n and n.split('_')[1].isdigit() else 0
    )
    with open(output_path, 'w') as f:
        for name in sorted_names:
            extra = '\t' + '\t'.join(tags[name]) if name in tags else ''
            f.write(f"S\t{name}\t{sequences[name]}{extra}\n")
        for lnk in links:
            f.write(
                f"L\t{lnk['from']}\t{lnk['from_orient']}\t"
                f"{lnk['to']}\t{lnk['to_orient']}\t{lnk['overlap']}\n"
            )
