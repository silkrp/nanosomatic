#!/usr/bin/env python3

"""
Multi-BEDPE Structural Variant Consensus Finder
Finds consensus SVs across multiple BEDPE files within specified tolerances
"""

import pandas as pd
import bisect
import argparse
from collections import defaultdict
from dataclasses import dataclass
from typing import List, Dict, Tuple, Set
import sys

@dataclass
class SVRecord:
    """Store SV information from BEDPE records"""
    chr1: str
    start1: int
    end1: int
    chr2: str
    start2: int
    end2: int
    svtype: str
    sv_id: str
    sample: str
    caller: str
    bedpe_source: str
    strand1: str = '.'
    strand2: str = '.'
    name: str = '.'
    score: str = '.'
    
    @property
    def pos1(self):
        """Get midpoint of first breakpoint"""
        return (self.start1 + self.end1) // 2
    
    @property
    def pos2(self):
        """Get midpoint of second breakpoint"""
        return (self.start2 + self.end2) // 2
    
    @property
    def length(self):
        """Calculate SV length"""
        if self.chr1 == self.chr2:
            return abs(self.pos2 - self.pos1)
        else:
            return 0  # Inter-chromosomal events don't have meaningful length
    
    def __hash__(self):
        return hash((self.chr1, self.pos1, self.chr2, self.pos2, self.svtype, self.bedpe_source, self.sv_id))

class BEDPEConsensus:
    def __init__(self, pos_tolerance=200, len_tolerance=100, min_support=2):
        """
        Initialize consensus finder
        
        Args:
            pos_tolerance: Maximum position difference to consider SVs matching (bp)
            len_tolerance: Maximum length difference for matching SVs (bp)
            min_support: Minimum number of BEDPE files that must contain an SV for consensus
        """
        self.pos_tolerance = pos_tolerance
        self.len_tolerance = len_tolerance
        self.min_support = min_support
        
        # Store SVs organized by chromosome/chromosome pairs for efficient searching
        self.sv_database = defaultdict(lambda: {'pos1': [], 'records': []})
        self.all_svs = []
        
    def load_bedpe(self, bedpe_path, bedpe_name=None):
        """Load SVs from a BEDPE file"""
        if bedpe_name is None:
            bedpe_name = bedpe_path.split('/')[-1]
            
        print(f"Loading {bedpe_name}...")
        
        try:
            # Try reading with tab delimiter
            df = pd.read_csv(bedpe_path, sep='\t', comment='#')
        except Exception as e:
            print(f"Error reading {bedpe_path}: {e}")
            return 0
        
        # Normalize column names (handle case variations)
        df.columns = df.columns.str.strip().str.lower()
        
        # Check for required columns
        required_cols = ['chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2']
        missing_cols = [col for col in required_cols if col not in df.columns]
        if missing_cols:
            print(f"Error: Missing required columns in {bedpe_name}: {missing_cols}")
            return 0
        
        sv_count = 0
        bnd_count = 0
        
        for idx, row in df.iterrows():
            # Create SV record
            sv = SVRecord(
                chr1=str(row['chrom1']),
                start1=int(row['start1']),
                end1=int(row['end1']),
                chr2=str(row['chrom2']),
                start2=int(row['start2']),
                end2=int(row['end2']),
                svtype=str(row.get('svtype', 'UNK')).upper(),
                sv_id=str(row.get('id', f'sv_{idx}')),
                sample=str(row.get('sample', 'unknown')),
                caller=str(row.get('caller', 'unknown')),
                bedpe_source=bedpe_name,
                strand1=str(row.get('strand1', '.')),
                strand2=str(row.get('strand2', '.')),
                name=str(row.get('name', '.')),
                score=str(row.get('score', '.'))
            )
            
            self.all_svs.append(sv)
            
            # Debug output for inter-chromosomal events
            if sv.chr1 != sv.chr2:
                bnd_count += 1
                if bnd_count <= 5:  # Show first 5 inter-chromosomal for debugging
                    print(f"  BND/CTX: {sv.chr1}:{sv.pos1} -> {sv.chr2}:{sv.pos2} (ID: {sv.sv_id}, Type: {sv.svtype})")
            
            # Determine database key - for inter-chromosomal, store under both orientations
            if sv.chr1 == sv.chr2:
                db_key = sv.chr1
                self.add_to_database(db_key, sv)
            else:
                # For inter-chromosomal SVs, add to both possible keys
                db_key1 = (sv.chr1, sv.chr2)
                db_key2 = (sv.chr2, sv.chr1)
                self.add_to_database(db_key1, sv)
                self.add_to_database(db_key2, sv)
            
            sv_count += 1
        
        print(f"  Loaded {sv_count} SVs from {bedpe_name} (including {bnd_count} inter-chromosomal)")
        return sv_count
    
    def add_to_database(self, db_key, sv):
        """Add SV to database under given key"""
        if db_key not in self.sv_database:
            self.sv_database[db_key] = {'pos1': [], 'records': []}
        
        db = self.sv_database[db_key]
        db['pos1'].append(sv.pos1)
        db['records'].append(sv)
    
    def svs_match(self, sv1, sv2):
        """Check if two SVs match within tolerances"""
        # Must be same SV type
        if sv1.svtype != sv2.svtype:
            return False
        
        # For inter-chromosomal events (BND/CTX/TRA)
        if sv1.chr1 != sv1.chr2 or sv2.chr1 != sv2.chr2:
            # Check if chromosomes match (considering both orientations)
            chr_match = (sv1.chr1 == sv2.chr1 and sv1.chr2 == sv2.chr2) or \
                       (sv1.chr1 == sv2.chr2 and sv1.chr2 == sv2.chr1)
            
            if not chr_match:
                return False
            
            # Check positions with tolerance
            if sv1.chr1 == sv2.chr1 and sv1.chr2 == sv2.chr2:
                # Same orientation
                pos1_diff = abs(sv1.pos1 - sv2.pos1)
                pos2_diff = abs(sv1.pos2 - sv2.pos2)
            else:
                # Reversed orientation
                pos1_diff = abs(sv1.pos1 - sv2.pos2)
                pos2_diff = abs(sv1.pos2 - sv2.pos1)
            
            return pos1_diff <= self.pos_tolerance and pos2_diff <= self.pos_tolerance
        
        else:
            # For intra-chromosomal SVs
            # Check chromosomes
            if sv1.chr1 != sv2.chr1 or sv1.chr2 != sv2.chr2:
                return False
            
            # Check positions
            pos1_diff = abs(sv1.pos1 - sv2.pos1)
            pos2_diff = abs(sv1.pos2 - sv2.pos2)
            
            # Check length (except for INS)
            if sv1.svtype == 'INS':
                len_diff = 0
            else:
                len_diff = abs(sv1.length - sv2.length)
            
            return (pos1_diff <= self.pos_tolerance and 
                   pos2_diff <= self.pos_tolerance and 
                   len_diff <= self.len_tolerance)
    
    def find_matching_svs(self, query_sv, db_key):
        """Find all SVs matching the query SV within tolerances"""
        matches = []
        
        if db_key not in self.sv_database:
            return matches
            
        db = self.sv_database[db_key]
        if not db['pos1']:
            return matches
        
        # For inter-chromosomal, check all records carefully
        if query_sv.chr1 != query_sv.chr2:
            for candidate in db['records']:
                if candidate.bedpe_source == query_sv.bedpe_source:
                    continue
                if candidate.svtype != query_sv.svtype:
                    continue
                    
                if self.svs_match(query_sv, candidate):
                    matches.append(candidate)
        else:
            # Use binary search for intra-chromosomal SVs
            pos1_min = query_sv.pos1 - self.pos_tolerance
            pos1_max = query_sv.pos1 + self.pos_tolerance
            
            min_idx = bisect.bisect_left(db['pos1'], pos1_min)
            max_idx = bisect.bisect_right(db['pos1'], pos1_max)
            
            for idx in range(min_idx, max_idx):
                candidate = db['records'][idx]
                
                if candidate.bedpe_source == query_sv.bedpe_source:
                    continue
                    
                if self.svs_match(query_sv, candidate):
                    matches.append(candidate)
        
        return matches
    
    def find_consensus_svs(self):
        """Find consensus SVs across all loaded BEDPE files"""
        print("\nFinding consensus SVs...")
        
        # Sort database for efficient searching (for intra-chromosomal SVs)
        for db_key in self.sv_database:
            db = self.sv_database[db_key]
            if db['pos1']:
                # Sort by pos1 while keeping records aligned
                sorted_indices = sorted(range(len(db['pos1'])), key=lambda i: db['pos1'][i])
                db['pos1'] = [db['pos1'][i] for i in sorted_indices]
                db['records'] = [db['records'][i] for i in sorted_indices]
        
        # Track which SVs have been assigned to consensus groups
        processed = set()
        consensus_groups = []
        
        # Find consensus groups
        for sv in self.all_svs:
            if sv in processed:
                continue
                
            # Determine database keys to check
            if sv.chr1 == sv.chr2:
                keys_to_check = [sv.chr1]
            else:
                # For inter-chromosomal, check both orientations
                keys_to_check = [(sv.chr1, sv.chr2), (sv.chr2, sv.chr1)]
            
            # Find all matching SVs
            all_matches = []
            for db_key in keys_to_check:
                matches = self.find_matching_svs(sv, db_key)
                all_matches.extend(matches)
            
            # Remove duplicates
            unique_matches = []
            seen_matches = set()
            for match in all_matches:
                match_id = (match.bedpe_source, match.sv_id)
                if match_id not in seen_matches:
                    unique_matches.append(match)
                    seen_matches.add(match_id)
            
            # Create consensus group if enough support
            group_svs = [sv]
            group_sources = {sv.bedpe_source}
            
            for match in unique_matches:
                if match not in processed:
                    group_svs.append(match)
                    group_sources.add(match.bedpe_source)
            
            if len(group_sources) >= self.min_support:
                # Mark all SVs in group as processed
                for group_sv in group_svs:
                    processed.add(group_sv)
                
                # Calculate consensus positions (widest interval)
                # For each breakpoint, take min of all starts and max of all ends
                start1_values = [s.start1 for s in group_svs]
                end1_values = [s.end1 for s in group_svs]
                start2_values = [s.start2 for s in group_svs]
                end2_values = [s.end2 for s in group_svs]
                
                consensus_start1 = min(start1_values)
                consensus_end1 = max(end1_values)
                consensus_start2 = min(start2_values)
                consensus_end2 = max(end2_values)
                
                # Calculate midpoints for pos1/pos2
                consensus_pos1 = (consensus_start1 + consensus_end1) // 2
                consensus_pos2 = (consensus_start2 + consensus_end2) // 2
                
                lengths = sorted([s.length for s in group_svs])
                median_length = lengths[len(lengths) // 2]
                
                # Collect IDs, samples, callers, and strands from all supporting SVs
                sv_ids = {}
                samples = {}
                callers = {}
                strands = {}
                for group_sv in group_svs:
                    if group_sv.bedpe_source not in sv_ids:
                        sv_ids[group_sv.bedpe_source] = []
                        samples[group_sv.bedpe_source] = []
                        callers[group_sv.bedpe_source] = []
                        strands[group_sv.bedpe_source] = []
                    sv_ids[group_sv.bedpe_source].append(group_sv.sv_id)
                    samples[group_sv.bedpe_source].append(group_sv.sample)
                    callers[group_sv.bedpe_source].append(group_sv.caller)
                    strands[group_sv.bedpe_source].append(f"{group_sv.strand1}{group_sv.strand2}")
                
                consensus_groups.append({
                    'chr1': sv.chr1,
                    'start1': consensus_start1,
                    'end1': consensus_end1,
                    'chr2': sv.chr2,
                    'start2': consensus_start2,
                    'end2': consensus_end2,
                    'pos1': consensus_pos1,
                    'pos2': consensus_pos2,
                    'svtype': sv.svtype,
                    'length': median_length,
                    'support': len(group_sources),
                    'sources': list(group_sources),
                    'sv_ids': sv_ids,
                    'samples': samples,
                    'callers': callers,
                    'strands': strands,
                    'svs': group_svs
                })
        
        return consensus_groups
    
    def write_consensus_output(self, consensus_groups, output_file):
        """Write consensus SVs to output file"""
        print(f"\nWriting consensus SVs to {output_file}...")
        
        with open(output_file, 'w') as f:
            # Write header
            f.write("CHR1\tPOS1\tEND1\tCHR2\tPOS2\tEND2\tSVTYPE\tLENGTH\tSUPPORT\tSOURCES\tSV_IDS\tSAMPLES\tCALLERS\tSTRANDS\n")
            
            # Sort by chromosome and position
            consensus_groups.sort(key=lambda x: (x['chr1'], x['start1']))
            
            # Write consensus SVs
            for group in consensus_groups:
                sources = ','.join(sorted(group['sources']))
                
                # Format SV IDs
                id_list = []
                for source in sorted(group['sv_ids'].keys()):
                    for sv_id in group['sv_ids'][source]:
                        id_list.append(f"{sv_id}")
                sv_ids_str = ','.join(id_list)
                
                # Format samples
                sample_list = []
                for source in sorted(group['samples'].keys()):
                    for sample in group['samples'][source]:
                        sample_list.append(f"{sample}")
                samples_str = ','.join(sample_list)
                
                # Format callers
                caller_list = []
                for source in sorted(group['callers'].keys()):
                    for caller in group['callers'][source]:
                        caller_list.append(f"{caller}")
                callers_str = ','.join(caller_list)
                
                # Format strands
                strand_list = []
                for source in sorted(group['strands'].keys()):
                    for strand in group['strands'][source]:
                        strand_list.append(strand)
                strands_str = ','.join(strand_list)
                
                f.write(f"{group['chr1']}\t{group['start1']}\t{group['end1']}\t")
                f.write(f"{group['chr2']}\t{group['start2']}\t{group['end2']}\t")
                f.write(f"{group['svtype']}\t{group['length']}\t{group['support']}\t")
                f.write(f"{sources}\t{sv_ids_str}\t{samples_str}\t{callers_str}\t{strands_str}\n")
        
        print(f"  Wrote {len(consensus_groups)} consensus SVs")
    
    def write_consensus_bedpe(self, consensus_groups, output_bedpe):
        """Write consensus SVs in BEDPE format"""
        print(f"\nWriting consensus SVs to BEDPE: {output_bedpe}...")
        
        with open(output_bedpe, 'w') as f:
            # Write header
            f.write("#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\tsvtype\tsupport\tsources\tsv_ids\tsamples\tcallers\tstrands\n")
            
            # Sort by chromosome and position
            consensus_groups.sort(key=lambda x: (x['chr1'], x['start1']))
            
            # Write consensus SVs
            for i, group in enumerate(consensus_groups):
                sources = ','.join(sorted(group['sources']))
                
                # Format SV IDs
                id_list = []
                for source in sorted(group['sv_ids'].keys()):
                    for sv_id in group['sv_ids'][source]:
                        id_list.append(f"{sv_id}")
                sv_ids_str = ','.join(id_list)
                
                # Format samples
                sample_list = []
                for source in sorted(group['samples'].keys()):
                    for sample in group['samples'][source]:
                        sample_list.append(f"{sample}")
                samples_str = ','.join(sample_list)
                
                # Format callers
                caller_list = []
                for source in sorted(group['callers'].keys()):
                    for caller in group['callers'][source]:
                        caller_list.append(f"{caller}")
                callers_str = ','.join(caller_list)
                
                # Format strands
                strand_list = []
                for source in sorted(group['strands'].keys()):
                    for strand in group['strands'][source]:
                        strand_list.append(strand)
                strands_str = ','.join(strand_list)
                
                name = f"CONSENSUS_SV_{i+1}"
                score = group['support']
                
                f.write(f"{group['chr1']}\t{group['start1']}\t{group['end1']}\t")
                f.write(f"{group['chr2']}\t{group['start2']}\t{group['end2']}\t")
                f.write(f"{name}\t{score}\t.\t.\t{group['svtype']}\t{group['support']}\t")
                f.write(f"{sources}\t{sv_ids_str}\t{samples_str}\t{callers_str}\t{strands_str}\n")
        
        print(f"  Wrote {len(consensus_groups)} consensus SVs to BEDPE")

def main():
    parser = argparse.ArgumentParser(description='Find consensus structural variants across multiple BEDPE files')
    parser.add_argument('bedpe_files', nargs='+', help='Input BEDPE files')
    parser.add_argument('-o', '--output', required=True, help='Output file for consensus SVs')
    parser.add_argument('-b', '--bedpe-output', help='Optional: Output consensus SVs in BEDPE format')
    parser.add_argument('-p', '--pos-tolerance', type=int, default=200, 
                       help='Position tolerance in base pairs (default: 200)')
    parser.add_argument('-l', '--len-tolerance', type=int, default=100,
                       help='Length tolerance in base pairs (default: 100)')
    parser.add_argument('-m', '--min-support', type=int, default=2,
                       help='Minimum number of BEDPE files required for consensus (default: 2)')
    
    args = parser.parse_args()
    
    # Validate inputs
    if len(args.bedpe_files) < 2:
        print("Error: At least 2 BEDPE files required for consensus finding", file=sys.stderr)
        sys.exit(1)
        
    if args.min_support > len(args.bedpe_files):
        print(f"Warning: min-support ({args.min_support}) is greater than number of input files ({len(args.bedpe_files)})")
        print(f"         Setting min-support to {len(args.bedpe_files)}")
        args.min_support = len(args.bedpe_files)
    
    # Initialize consensus finder
    consensus_finder = BEDPEConsensus(
        pos_tolerance=args.pos_tolerance,
        len_tolerance=args.len_tolerance,
        min_support=args.min_support
    )
    
    # Load all BEDPE files
    print(f"Loading {len(args.bedpe_files)} BEDPE files...")
    for bedpe_path in args.bedpe_files:
        consensus_finder.load_bedpe(bedpe_path)
    
    # Find consensus SVs
    consensus_groups = consensus_finder.find_consensus_svs()
    
    print(f"\nFound {len(consensus_groups)} consensus SVs with support from at least {args.min_support} BEDPE files")
    
    # Show support distribution
    support_dist = defaultdict(int)
    for group in consensus_groups:
        support_dist[group['support']] += 1
    
    print("\nSupport distribution:")
    for support, count in sorted(support_dist.items()):
        print(f"  {support} files: {count} SVs")
    
    # Show SV type distribution
    svtype_dist = defaultdict(int)
    for group in consensus_groups:
        svtype_dist[group['svtype']] += 1
    
    print("\nSV type distribution:")
    for svtype, count in sorted(svtype_dist.items()):
        print(f"  {svtype}: {count} SVs")
    
    # Write output
    consensus_finder.write_consensus_output(consensus_groups, args.output)
    
    # Write BEDPE output if requested
    if args.bedpe_output:
        consensus_finder.write_consensus_bedpe(consensus_groups, args.bedpe_output)
    
    print("\nDone!")

if __name__ == "__main__":
    main()