"""
Graph I/O Module - Basic Graph Data Structures and File Operations

Sprint 5 Refactoring - Layer 0 (Foundation Layer)
Author: Core Engineer (Claude Code)
Date: 2025-12-24

This module provides:
- OrientedSegment: Direction-aware graph node representation
- OrientedRegion: Region-level repeat tracking with coordinates
- GFA I/O functions: parse_gfa, write_reconstructed_gfa
- Utility functions: natural_sort_key, flip_orient, reverse_orient

Dependencies: None (Foundation Layer)
"""

import re
import logging
from typing import List, Dict, Tuple, Optional
from functools import total_ordering
from dataclasses import dataclass, field


# ==============================================================================
# Utility Functions
# ==============================================================================

def natural_sort_key(text: str) -> List:
    """
    Generate a sort key for natural (human-intuitive) sorting.
    
    This function splits a string into text and numeric parts, allowing
    strings like "edge_8" to sort before "edge_14" (instead of after,
    as would happen with ASCII lexicographical sorting).
    
    V7.4 Architecture: Ensures deterministic and intuitive BFS starting points.
    
    Example:
        >>> sorted(["edge_14", "edge_8", "edge_2"], key=natural_sort_key)
        ['edge_2', 'edge_8', 'edge_14']
        
        >>> sorted(["edge_14", "edge_8", "edge_2"])  # Without natural sort
        ['edge_14', 'edge_2', 'edge_8']  # Wrong!
    
    Args:
        text: String to generate sort key for (e.g., "edge_14")
    
    Returns:
        List of alternating strings and integers for natural sorting
    """
    def atoi(text):
        return int(text) if text.isdigit() else text
    
    return [atoi(c) for c in re.split(r'(\d+)', text)]


def reverse_orient(orient: str) -> str:
    """Reverse direction marker"""
    return '-' if orient == '+' else '+'


def flip_orient(orient: str) -> str:
    """A clearer alias for reverse_orient"""
    return '-' if orient == '+' else '+'


# ==============================================================================
# OrientedSegment Class - Direction-Aware Graph Node
# ==============================================================================

@total_ordering
class OrientedSegment:
    """
    Represents a graph segment (node) with a specific orientation.
    
    This class encapsulates the concept of a "directed node" in GFA graphs,
    where each node can be traversed in forward (+) or reverse (-) direction.
    
    Key features:
    - Immutable and hashable (can be used as dict keys and in sets)
    - Supports reverse complement via .rc() method
    - Natural string representation (e.g., "edge_4+", "edge_4-")
    - Ordered for consistent sorting
    
    Example:
        >>> seg = OrientedSegment("edge_4", "+")
        >>> print(seg)  # edge_4+
        >>> rc_seg = seg.rc()
        >>> print(rc_seg)  # edge_4-
    """
    __slots__ = ('name', 'orient')  # Memory optimization
    
    def __init__(self, name: str, orient: str = '+'):
        if orient not in ('+', '-'):
            raise ValueError(f"Orientation must be '+' or '-', got '{orient}'")
        object.__setattr__(self, 'name', name)
        object.__setattr__(self, 'orient', orient)
    
    def __setattr__(self, name, value):
        raise AttributeError("OrientedSegment is immutable")
    
    def rc(self):
        """Returns the reverse complement of this segment."""
        return OrientedSegment(self.name, '-' if self.orient == '+' else '+')
    
    def __repr__(self):
        return f"{self.name}{self.orient}"
    
    def __str__(self):
        return f"{self.name}{self.orient}"
    
    def __hash__(self):
        return hash((self.name, self.orient))
    
    def __eq__(self, other):
        if not isinstance(other, OrientedSegment):
            return NotImplemented
        return self.name == other.name and self.orient == other.orient
    
    def __lt__(self, other):
        if not isinstance(other, OrientedSegment):
            return NotImplemented
        return (self.name, self.orient) < (other.name, other.orient)


# ==============================================================================
# OrientedRegion Class - Region-Level Repeat Tracking
# ==============================================================================

@total_ordering
class OrientedRegion:
    """
    Represents a region on a graph segment with specific orientation.
    
    This class extends OrientedSegment by adding start/end coordinates,
    enabling precise region-level repeat tracking and fixing transitive
    clustering defects in Phase 3.
    
    Key features:
    - Immutable and hashable (can be used in sets and as dict keys)
    - Automatically handles coordinate normalization for RC regions
    - Natural string representation (e.g., "edge_4+[0:4070]")
    - Ordered for consistent sorting
    - V6 FIX: Ensures regions with identical coordinates are treated as the same object
    
    Example:
        >>> region = OrientedRegion("edge_4", "+", 0, 4070)
        >>> print(region)  # edge_4+[0:4070]
        >>> rc_region = region.rc(node_length=4070)
        >>> print(rc_region)  # edge_4-[0:4070]
    """
    __slots__ = ('segment', 'start', 'end')
    
    def __init__(self, node_name: str, orient: str, start: int, end: int):
        """
        Initialize an OrientedRegion.
        
        Args:
            node_name: Node identifier
            orient: Orientation ('+' or '-')
            start: Start position (0-based, always on + strand)
            end: End position (0-based, always on + strand)
        """
        object.__setattr__(self, 'segment', OrientedSegment(node_name, orient))
        object.__setattr__(self, 'start', start)
        object.__setattr__(self, 'end', end)
    
    def __setattr__(self, name, value):
        raise AttributeError("OrientedRegion is immutable")
    
    @property
    def node_name(self):
        return self.segment.name
    
    @property
    def orient(self):
        return self.segment.orient
    
    def rc(self, node_length: int):
        """
        Returns the reverse complement of this region.
        
        Args:
            node_length: Total length of the node (required for coordinate conversion)
        
        Returns:
            OrientedRegion: RC region with converted coordinates
        """
        # RC coordinates: rc_start = node_length - end, rc_end = node_length - start
        rc_start = node_length - self.end
        rc_end = node_length - self.start
        return OrientedRegion(self.node_name, flip_orient(self.orient), rc_start, rc_end)
    
    def length(self):
        """Returns the length of this region."""
        return self.end - self.start
    
    def __repr__(self):
        return f"{self.segment}[{self.start}:{self.end}]"
    
    def __str__(self):
        return f"{self.segment}[{self.start}:{self.end}]"
    
    def __hash__(self):
        return hash((self.segment, self.start, self.end))
    
    def __eq__(self, other):
        if not isinstance(other, OrientedRegion):
            return NotImplemented
        return (self.segment == other.segment and 
                self.start == other.start and 
                self.end == other.end)
    
    def __lt__(self, other):
        if not isinstance(other, OrientedRegion):
            return NotImplemented
        return (self.segment, self.start, self.end) < (other.segment, other.start, other.end)


# ==============================================================================
# New Data Structures - Terminology Refactoring (Sprint 6)
# ==============================================================================

@dataclass(frozen=True)
class RepeatUnit:
    """
    Single instance of a repeat sequence on a node.
    
    Sprint 6 Fix v12: Clarified terminology.
    A RepeatUnit represents one occurrence of a paired repeat sequence.
    
    Terminology:
    - Repeat is inherently paired (at least two instances)
    - unit_id identifies which Repeat Unit this instance belongs to
    - Clustering (Phase 3) is just a method to obtain consensus sequence
    
    Example:
        >>> ru = RepeatUnit(
        ...     segment=OrientedSegment("edge_1", "+"),
        ...     start=100,
        ...     end=200,
        ...     unit_id="RU0"
        ... )
        >>> print(ru.length())  # 100
    """
    segment: OrientedSegment
    start: int
    end: int
    unit_id: str  # e.g., "RU0" (Repeat Unit 0)
    
    def length(self) -> int:
        """Returns the length of this repeat unit."""
        return self.end - self.start
    
    @property
    def node_name(self) -> str:
        """Returns the node name."""
        return self.segment.name
    
    @property
    def orient(self) -> str:
        """Returns the orientation."""
        return self.segment.orient


@dataclass
class RepeatChain:
    """
    Physically contiguous sequence of RepeatUnits on a single node or path.
    
    Sprint 6 Fix v12: Terminology clarified.
    A RepeatChain represents adjacent repeat units that form a sequence.
    
    Terminology:
    - RepeatUnit: Single instance with unit_id (RU0, RU1...)
    - RepeatChain: Physical sequence of adjacent RUnits
    - Syntenic Block: RepeatChains with same signature across locations
    
    Example:
        >>> chain = RepeatChain(
        ...     units=[ru1, ru2, ru3],
        ...     primary_node="edge_1"
        ... )
        >>> print(chain.signature())  # ('RU0', 'RU1', 'RU2')
    """
    units: List[RepeatUnit]
    primary_node: str
    chain_id: str = ""  # Optional chain identifier for tracking
    
    def signature(self) -> Tuple[str, ...]:
        """
        Returns tuple of unit_ids for synteny matching.
        
        This signature is used to identify chains with the same repeat pattern.
        """
        return tuple(u.unit_id for u in self.units)
    
    def start(self) -> int:
        """Returns the start position of the first unit."""
        return self.units[0].start if self.units else 0
    
    def end(self) -> int:
        """Returns the end position of the last unit."""
        return self.units[-1].end if self.units else 0
    
    def length(self) -> int:
        """Returns the total length of the chain."""
        return self.end() - self.start()
    
    def physical_id(self) -> str:
        """
        Generate unique physical identifier for deduplication.
        
        Sprint 6 Fix v4: Prevent double-counting of chains at the same
        physical location when extracted via different paths.
        
        Format: "node1:start1-end1|node2:start2-end2|..."
        This ensures chains at identical physical locations are treated as the same.
        
        Returns:
            String identifier encoding the physical location of all units in the chain
        
        Example:
            >>> chain with units on edge_1[100:200], edge_1[300:400]
            >>> chain.physical_id()  # "edge_1:100-200|edge_1:300-400"
        """
        parts = []
        for unit in self.units:
            parts.append(f"{unit.node_name}:{unit.start}-{unit.end}")
        return "|".join(parts)
    
    def canonical_signature(self) -> Tuple[str, ...]:
        """
        Generate canonical (normalized) signature for reverse-complement matching.
        
        Sprint 6 Fix v8: Enable reverse synteny detection.
        
        Algorithm:
        - Forward signature: (RC1, RC0, RC2)
        - Reverse signature: (RC2, RC0, RC1)
        - Canonical: min(forward, reverse) by lexicographic order
        
        This ensures that chains representing the same repeat pattern in opposite
        orientations are grouped together for synteny analysis.
        
        Returns:
            Tuple of cluster IDs (canonical form)
        
        Example:
            >>> chain_fwd.signature()  # ('RC1', 'RC0', 'RC2')
            >>> chain_rev.signature()  # ('RC2', 'RC0', 'RC1')
            >>> chain_fwd.canonical_signature()  # ('RC1', 'RC0', 'RC2')
            >>> chain_rev.canonical_signature()  # ('RC1', 'RC0', 'RC2')  # Same!
        """
        fwd_sig = self.signature()
        rev_sig = tuple(reversed(fwd_sig))
        return min(fwd_sig, rev_sig)


@dataclass
class RepeatSyntenicBlock:
    """
    Conserved module appearing in multiple physical locations.
    
    Sprint 6 Terminology: Replaces "HRC Block Pair".
    A RepeatSyntenicBlock represents chains with identical signatures
    that appear in at least 2 different locations (synteny).
    
    This is the CORE concept for genome reconstruction - only chains
    appearing multiple times can be used to infer alternative paths.
    
    Example:
        >>> sb = RepeatSyntenicBlock(
        ...     signature=('RC0', 'RC1'),
        ...     chains=[chain1, chain2, chain3]
        ... )
        >>> print(sb.copy_count)  # 3
    """
    signature: Tuple[str, ...]
    chains: List[RepeatChain]
    # Sprint 38.3: Auxiliary sub-chain block bookkeeping
    # When `is_auxiliary` is True, this block is a sub-signature of another
    # maximal block (stored in `aux_of_parent`). It is emitted so that Phase 7
    # still builds baits for it and Phase 8 can fall back to sub-level evidence
    # when the parent-level recombination judgement fails.
    is_auxiliary: bool = False
    aux_of_parent: Optional[Tuple[str, ...]] = None

    @property
    def copy_count(self) -> int:
        """Returns the number of times this pattern appears."""
        return len(self.chains)


# ==============================================================================
# GFA I/O Functions
# ==============================================================================

def write_reconstructed_gfa(reconstructed_gfa: Dict, output_file: str):
    """
    Write reconstructed GFA data to file.
    
    GFA Format:
    - S lines: Nodes (Segments)
    - L lines: Links
    
    Args:
        reconstructed_gfa: Reconstructed GFA data
        output_file: Output file path
    """
    logging.info(f"\n📝 Writing reconstructed GFA...")
    
    with open(output_file, 'w') as f:
        # Write Header
        f.write("H\tVN:Z:1.0\n")
        
        # Write Segments
        for node_id, node_data in reconstructed_gfa['nodes'].items():
            f.write(f"S\t{node_id}\t{node_data['sequence']}\tLN:i:{node_data['length']}\n")
        
        # Write Links
        for link in reconstructed_gfa['links']:
            # Sprint 7 Fix v18: Compatible with both tuple and dict formats
            if isinstance(link, tuple):
                # Original GFA format: (from, from_orient, to, to_orient, overlap)
                f.write(f"L\t{link[0]}\t{link[1]}\t{link[2]}\t{link[3]}\t{link[4]}\n")
            elif isinstance(link, dict):
                # Recombination event format: {'from': ..., 'from_orient': ..., ...}
                overlap = link.get('overlap', '0M')  # Default overlap
                f.write(f"L\t{link['from']}\t{link['from_orient']}\t{link['to']}\t{link['to_orient']}\t{overlap}\n")
            else:
                logging.warning(f"  ⚠️  Unknown link format: {type(link)}")
    
    logging.info(f"  ✓ Reconstructed GFA saved to: {output_file}")


def write_gfa2_with_variants(reconstructed_gfa: Dict,
                            output_file: str,
                            include_variants: bool = False):
    """
    Output GFA2 format file with support for variant information storage.
    
    GFA2 Extended Features:
    - Use optional fields to store variant information
    - HP:i:N - Haplotype count
    - VR:J:{...} - Variant site information (JSON format)
    - VS:Z:summary - Variant site summary
    - PH:Z:primary - Primary haplotype source
    
    Args:
        reconstructed_gfa: Reconstructed GFA data
        output_file: Output file path
        include_variants: Whether to include detailed variant information (default False)
    """
    logging.info(f"\n📝 Writing GFA2-compatible file...")
    
    with open(output_file, 'w') as f:
        # Write Header (identify as GFA2-compatible)
        f.write("H\tVN:Z:1.0\tGF:Z:GFA2-compatible\n")
        
        # Write Segments (with optional variant information)
        for node_id, node_data in reconstructed_gfa['nodes'].items():
            line = f"S\t{node_id}\t{node_data['sequence']}\tLN:i:{node_data['length']}"
            
            # If it's a Hub node, add haplotype information
            if node_data['metadata'].get('type') == 'merged_cluster':
                haplotype_count = len(node_data['metadata'].get('original_nodes', []))
                line += f"\tHP:i:{haplotype_count}"
                
                # If variant information is enabled, add VR tag (reserved)
                if include_variants and 'variants' in node_data['metadata']:
                    import json
                    variants_json = json.dumps(node_data['metadata']['variants'])
                    line += f"\tVR:J:{variants_json}"
            
            f.write(line + "\n")
        
        # Write Links
        for link in reconstructed_gfa['links']:
            f.write(f"L\t{link['from']}\t{link['from_orient']}\t{link['to']}\t{link['to_orient']}\t{link['overlap']}\n")
    
    logging.info(f"  ✓ GFA2-compatible file saved to: {output_file}")


# Note: parse_gfa is imported from common.py in the main reconstruct.py
# We keep it there to avoid circular dependencies

