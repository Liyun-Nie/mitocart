#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Common Utility Functions for MitoCart

This module contains shared utility functions used across multiple MitoCart modules.
All functions are independent and can be imported as needed.
"""

import os
import sys
import csv
import shutil
import subprocess
import tempfile


# ==============================================================================
# Core Utility Functions
# ==============================================================================

def reverse_complement(seq):
    """Returns the reverse complement of a DNA sequence."""
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N',
                  'a': 't', 'c': 'g', 'g': 'c', 't': 'a', 'n': 'n'}
    return "".join(complement.get(base, base) for base in reversed(seq))


def flip_link_orient(orient):
    """Reverse-complement orientation of one GFA link endpoint."""
    return '-' if orient == '+' else '+'


def canonical_junction_key(fn, fo, tn, to):
    """One physical GFA connection for a link and its reverse-complement traversal.

    ``L fn fo tn to`` and ``L tn flip(to) fn flip(fo)`` are the same undirected
    edge. The lexicographically smaller directed tuple is the key, so ordinary
    edges and self-loops each collapse once. Junctions that use a different
    endpoint orientation stay distinct. L1 ``link_count`` and L4 ``|G|`` must
    call this helper rather than keeping a second orientation rule.
    """
    fwd = (fn, fo, tn, to)
    rev = (tn, flip_link_orient(to), fn, flip_link_orient(fo))
    return fwd if fwd <= rev else rev


def run_command(cmd, check=True, silent=False):
    """A general command execution function with error handling."""
    try:
        result = subprocess.run(cmd, check=check, capture_output=True, text=True)
        return result
    except FileNotFoundError:
        if not silent:
            print(f"✗ ERROR: Command '{cmd[0]}' not found. Please ensure it is installed and in your system's PATH.")
        return None
    except subprocess.CalledProcessError as e:
        if not silent:
            print(f"  ✗ Command '{' '.join(cmd)}' failed to run:")
            print(f"    STDOUT: {e.stdout.strip() if e.stdout else 'N/A'}")
            print(f"    STDERR: {e.stderr.strip() if e.stderr else 'N/A'}")
        return None


def parse_gfa(gfa_path):
    """Parses all S and L lines from a GFA file."""
    sequences = {}
    links = []
    if not os.path.exists(gfa_path):
        print(f"✗ GFA file not found: {gfa_path}")
        return None, None
    with open(gfa_path, 'r') as f:
        for line_no, line in enumerate(f, 1):
            parts = line.strip().split('\t')
            if not parts or not parts[0]:
                continue
            if parts[0] == 'S':
                if len(parts) < 3:
                    print(f"  ⚠ GFA line {line_no}: S record has {len(parts)} fields (need ≥3), skipped")
                    continue
                sequences[parts[1]] = parts[2]
            elif parts[0] == 'L':
                if len(parts) < 6:
                    print(f"  ⚠ GFA line {line_no}: L record has {len(parts)} fields (need ≥6), skipped")
                    continue
                links.append(tuple(parts[1:6]))
    return sequences, links


def get_graph_stats(gfa_path):
    """Gets basic statistics for a GFA file."""
    nodes, edges = 0, 0
    if not os.path.exists(gfa_path): 
        return 0, 0
    with open(gfa_path, 'r') as f:
        for line in f:
            if line.startswith('S'): 
                nodes += 1
            elif line.startswith('L'): 
                edges += 1
    return nodes, edges


def sanitize_filename(name):
    """Converts a string into a more compact and safe file/directory name."""
    # Example: path:edge_3(+)~edge_1~edge_2(-) becomes edge_3+_edge_1_edge_2-
    name = name.replace('path:', '')
    name = name.replace('~', '_')
    name = name.replace('(+)', '+')
    name = name.replace('(-)', '-')
    return name


def check_dependencies(required_commands):
    """Check if required external commands are available."""
    missing = []
    for cmd in required_commands:
        if shutil.which(cmd) is None:
            missing.append(cmd)
    return missing


def validate_file_exists(filepath, description="File", silent=False):
    """Validate that a file exists and is readable."""
    if not os.path.exists(filepath):
        if not silent:
            print(f"✗ ERROR: {description} not found: {filepath}")
        return False
    if not os.access(filepath, os.R_OK):
        if not silent:
            print(f"✗ ERROR: {description} is not readable: {filepath}")
        return False
    return True


# ==============================================================================
# Database Utility Functions
# ==============================================================================

def get_script_dir():
    """Returns the directory where the script is located."""
    return os.path.dirname(os.path.abspath(__file__))


def load_db_info(tsv_path):
    """Loads database information from a TSV file."""
    if not os.path.exists(tsv_path):
        print(f"✗ ERROR: Database file not found: {tsv_path}")
        return None
        
    db_info = {}
    with open(tsv_path, 'r') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            organism_name = row.get('Organism_name', '')
            if organism_name:
                db_info[organism_name] = row
    return db_info


def find_best_species_match(species_name, db_info):
    """
    Find the best protein-database match for a taxonomic name.

    Accepts species binomials ("Oryza sativa"), genus names ("Plantago"),
    family names ("Plantaginaceae"), or order names ("Lamiales").

    Binomial input (contains space):
        species exact → genus → family → order  (classic fallback)

    Single-word input:
        genus exact → family exact → order exact  (direct column match)

    Within each matched group a random entry is selected so that repeated
    runs with genus/family input don't always return the same reference.
    """
    import random as _random

    if not species_name or not db_info:
        return None

    is_binomial = ' ' in species_name.strip()

    if is_binomial:
        # --- Binomial: species → genus → family → order ---
        if species_name in db_info:
            return {'level': 'species', 'match': species_name,
                    **db_info[species_name]}

        genus = species_name.split()[0]
        genus_matches = [{'name': n, **info} for n, info in db_info.items()
                         if info.get('Genus') == genus]
        if genus_matches:
            pick = _random.choice(genus_matches)
            return {'level': 'genus', 'match': pick['name'], **pick}

        # Look up family of the genus (from any record mentioning this genus)
        target_family = None
        for _n, info in db_info.items():
            if info.get('Genus') == genus and info.get('Family'):
                target_family = info['Family']
                break
        if target_family:
            fam_matches = [{'name': n, **info} for n, info in db_info.items()
                           if info.get('Family') == target_family]
            if fam_matches:
                pick = _random.choice(fam_matches)
                return {'level': 'family', 'match': pick['name'], **pick}

        # Order fallback
        target_order = None
        for _n, info in db_info.items():
            if info.get('Genus') == genus and info.get('Orders'):
                target_order = info['Orders']
                break
        if target_order:
            ord_matches = [{'name': n, **info} for n, info in db_info.items()
                           if info.get('Orders') == target_order]
            if ord_matches:
                pick = _random.choice(ord_matches)
                return {'level': 'order', 'match': pick['name'], **pick}

    else:
        # --- Single word: try Genus → Family → Orders columns ---
        token = species_name.strip()

        # Genus
        genus_matches = [{'name': n, **info} for n, info in db_info.items()
                         if info.get('Genus') == token]
        if genus_matches:
            pick = _random.choice(genus_matches)
            return {'level': 'genus', 'match': pick['name'], **pick}

        # Family
        family_matches = [{'name': n, **info} for n, info in db_info.items()
                          if info.get('Family') == token]
        if family_matches:
            pick = _random.choice(family_matches)
            return {'level': 'family', 'match': pick['name'], **pick}

        # Order
        order_matches = [{'name': n, **info} for n, info in db_info.items()
                         if info.get('Orders') == token]
        if order_matches:
            pick = _random.choice(order_matches)
            return {'level': 'order', 'match': pick['name'], **pick}

    return None

def find_best_match_protein(species_name, db_path):
    """
    Finds the best matching protein database file for a given species.
    This function wraps find_best_species_match to return the full file path.
    """
    # This function was identified as missing and is now restored.
    db_info = load_db_info(os.path.join(db_path, 'protein_db.tsv'))
    if not db_info:
        return None, None
    
    match_result = find_best_species_match(species_name, db_info)
    if match_result:
        filename = match_result.get('filename', '')
        if filename:
            file_path = os.path.join(db_path, 'protein_db', 'mitochondria', filename)
            # Ensure the file actually exists before returning the path
            if os.path.exists(file_path):
                return file_path, match_result
    return None, None

def find_best_match_plastid_protein(species_name, db_path):
    """
    Finds the best matching plastid (chloroplast) protein database file for a
    given species.  Mirrors find_best_match_protein() but reads
    plastid_protein_db.tsv and resolves filenames under protein_db/plastids/.
    """
    db_info = load_db_info(os.path.join(db_path, 'plastid_protein_db.tsv'))
    if not db_info:
        return None, None

    match_result = find_best_species_match(species_name, db_info)
    if match_result:
        filename = match_result.get('filename', '')
        if filename:
            file_path = os.path.join(db_path, 'protein_db', 'plastids', filename)
            if os.path.exists(file_path):
                return file_path, match_result
    return None, None


def find_best_match_refseq(species_name, db_path):
    """
    Finds the best matching refseq database file for a given species.
    This function wraps find_best_species_match to return the full file path.
    """
    # This function was identified as missing and is now restored.
    db_info = load_db_info(os.path.join(db_path, 'refseq_db.tsv'))
    if not db_info:
        return None, None
    
    match_result = find_best_species_match(species_name, db_info)
    if match_result:
        filename = match_result.get('filename', '')
        if filename:
            file_path = os.path.join(db_path, 'refseq_db', 'mitochondria', filename)
            # Ensure the file actually exists before returning the path
            if os.path.exists(file_path):
                return file_path, match_result
    return None, None


# ==============================================================================
# File and Path Utility Functions  
# ==============================================================================

def _is_circular_component(component, gfa_links):
    """Check whether a connected component forms a circular structure (including self-loops)."""
    component_links = [l for l in gfa_links
                       if l[0] in component and l[2] in component]
    if not component_links:
        return False
    if len(component) == 1:
        node = next(iter(component))
        return any(l[0] == node and l[2] == node for l in component_links)
    degree = {n: 0 for n in component}
    for link in component_links:
        degree[link[0]] += 1
        degree[link[2]] += 1
    return all(d >= 2 for d in degree.values())


def _component_bp(component, gfa_sequences):
    """Total sequence length (bp) of a connected component."""
    return sum(len(gfa_sequences.get(n, '')) for n in component)


def _is_linear_isolated(component, gfa_links):
    """fix6.1 (B1/B2): an *isolated linear* component is a single node with no
    self-loop (no internal closing link). Such segments are most often noise and
    are excluded from repeat identification / recombination analysis (PM directive
    2026-06-07; linear-specific handling deferred to long-term). Multi-node linked
    components (even with open ends) and circular/self-loop components are NOT
    flagged here and continue to be analyzed."""
    return len(component) == 1 and not _is_circular_component(component, gfa_links)


def _enumerate_components(gfa_sequences, gfa_links):
    """Return list of connected components (sets of node ids) via iterative DFS."""
    adjacency = {node_id: set() for node_id in gfa_sequences.keys()}
    for link in gfa_links:
        from_node, _from_orient, to_node, _to_orient, _overlap = link
        if from_node in adjacency and to_node in adjacency:
            adjacency[from_node].add(to_node)
            adjacency[to_node].add(from_node)

    visited = set()
    components = []
    for start in gfa_sequences.keys():
        if start in visited:
            continue
        component = set()
        stack = [start]
        while stack:
            node = stack.pop()
            if node in visited:
                continue
            visited.add(node)
            component.add(node)
            for neighbor in adjacency[node]:
                if neighbor not in visited:
                    stack.append(neighbor)
        components.append(component)
    return components


def classify_components(gfa_sequences, gfa_links):
    """fix6.1 (B1/B2): classify GFA connected components for reconstruct / L4.

    Selection rules (PM directive 2026-06-07, iso_only):
      - Isolated linear single-node components (no self-loop) are excluded as
        orphans and recorded as skipped (deferred to long-term), NOT silently
        dropped.
      - The main component is chosen by total bp among *analyzable* candidates
        (circular/self-loop or linked multi-node), NOT by node count.
      - Off-main circular components are retained (multi-circle genomes).
      - Other off-main non-circular components remain orphans (legacy behavior).

    Returns dict:
      'orphan_nodes'       : set[str]  nodes to drop from the graph
      'main_component'     : set[str] | None  (None when no analyzable component)
      'retained_circular'  : list[set[str]]
      'skipped_linear'     : list[tuple[str, int]]  (node_id, bp) deferred linears
      'has_analyzable'     : bool
    """
    result = {
        'orphan_nodes': set(),
        'main_component': None,
        'retained_circular': [],
        'skipped_linear': [],
        'has_analyzable': False,
    }
    components = _enumerate_components(gfa_sequences, gfa_links)
    if not components:
        return result

    # Analyzable candidates exclude isolated linear single-node segments.
    candidates = [c for c in components
                  if not _is_linear_isolated(c, gfa_links)]
    main_component = (max(candidates, key=lambda c: _component_bp(c, gfa_sequences))
                      if candidates else None)
    result['main_component'] = main_component
    result['has_analyzable'] = main_component is not None

    for component in components:
        if main_component is not None and component == main_component:
            continue
        if _is_linear_isolated(component, gfa_links):
            result['orphan_nodes'].update(component)
            for n in sorted(component):
                result['skipped_linear'].append((n, len(gfa_sequences.get(n, ''))))
        elif _is_circular_component(component, gfa_links):
            result['retained_circular'].append(component)
        else:
            result['orphan_nodes'].update(component)
    return result


def identify_orphan_nodes(gfa_sequences, gfa_links):
    """
    Identify orphan nodes that belong to isolated connected components.

    fix6.1 (B1/B2): isolated linear single-node components are now excluded as
    orphans (noise; deferred to long-term), and the main component is selected by
    total bp among analyzable (circular/linked) components rather than by node
    count. See classify_components() for the structured result and skip reporting;
    this wrapper preserves the legacy "set of orphan node ids" return type.

    Args:
        gfa_sequences (dict): Node sequences from GFA
        gfa_links (list): Link information from GFA

    Returns:
        set: Set of node IDs that are orphan nodes
    """
    print("--- Identifying orphan nodes (isolated connected components) ---")

    info = classify_components(gfa_sequences, gfa_links)
    components_total = (len(info['retained_circular'])
                        + (1 if info['main_component'] is not None else 0)
                        + _num_orphan_components(info))

    print(f"  Found {components_total} connected components")
    if info['main_component'] is not None:
        print(f"  Main component has {len(info['main_component'])} nodes "
              f"({_component_bp(info['main_component'], gfa_sequences)} bp)")
    else:
        print("  No analyzable (circular/linked) component; all components are "
              "isolated linear segments (skipped, deferred to long-term).")
    for comp in info['retained_circular']:
        print(f"  Retained circular component: {comp}")
    if info['skipped_linear']:
        for nid, bp in info['skipped_linear']:
            print(f"  Skipped linear isolate (deferred): {nid} ({bp} bp)")
    print(f"  Identified {len(info['orphan_nodes'])} orphan nodes")

    return info['orphan_nodes']


def _num_orphan_components(info):
    """Best-effort count of components that contributed orphan nodes (for logging)."""
    # skipped_linear are single-node components; remaining orphan nodes come from
    # off-main non-circular components. We only need an approximate count for the
    # human-readable log line, so report the number of skipped linear isolates.
    return len(info['skipped_linear'])


def filter_orphan_nodes(gfa_sequences, gfa_links, orphan_nodes):
    """
    Filter out orphan nodes from sequences and links.
    """
    if not orphan_nodes:
        return gfa_sequences, gfa_links
    
    # Filter sequences
    filtered_sequences = {k: v for k, v in gfa_sequences.items() if k not in orphan_nodes}
    
    # Filter links
    filtered_links = []
    for link in gfa_links:
        from_node, from_orient, to_node, to_orient, overlap = link
        if from_node not in orphan_nodes and to_node not in orphan_nodes:
            filtered_links.append(link)
    
    print(f"  Filtered out {len(orphan_nodes)} orphan nodes")
    return filtered_sequences, filtered_links


# ==============================================================================
# S6: Helper Functions for Depth Visualization (Extracted for code reuse)
# ==============================================================================

def parse_mpileup_bases(bases_string):
    """
    Parse mpileup bases string to count matches and mismatches.
    
    S6: Extracted from visualize.py to eliminate code duplication.
    This function is used by multiple depth visualization functions to
    standardize the parsing of samtools mpileup output.
    
    Args:
        bases_string (str): Bases string from mpileup output (column 5)
        
    Returns:
        tuple: (matches, mismatches) - counts of matching and mismatching bases
        
    Example:
        >>> parse_mpileup_bases(".,.,A.T,.")
        (6, 2)  # 6 matches (. and ,), 2 mismatches (A and T)
    """
    import re
    
    bases = bases_string.upper()
    
    # Remove start-of-read markers (^Q where Q is mapping quality)
    bases = re.sub(r'\^.', '', bases)
    
    # Remove end-of-read markers ($)
    bases = re.sub(r'\$', '', bases)
    
    # Handle indel encodings (+3ACG or -2AC)
    while re.search(r'[-+]\d+', bases):
        match = re.search(r'([-+])(\d+)', bases)
        indel_len = int(match.group(2))
        start_index = match.start()
        # Skip the indel bases
        bases = bases[:start_index] + bases[start_index + len(match.group(0)) + indel_len:]
    
    # Count matches (. and ,) and mismatches (ATCGN)
    matches = bases.count('.') + bases.count(',')
    mismatches = len(bases) - matches
    
    return matches, mismatches
