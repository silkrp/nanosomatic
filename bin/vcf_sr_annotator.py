#!/usr/bin/env python3

"""
VCF Panel of Normals (PoN) Annotation Function
Adapted from Severus add_pon functionality - Modified to use only available VCF fields
"""

import pysam
import gzip
import bisect
from collections import defaultdict

def extract_pon(pon_file):
    """
    Extract Panel of Normals data from file
    Returns: dict with chromosome-organized lists for efficient searching
    """
    pon_list = defaultdict(lambda: [[], [], [], [], []])
    
    # Open PoN file (handle gzipped files)
    if pon_file.endswith('.gz'):
        f = gzip.open(pon_file, 'rt')
    else:
        f = open(pon_file)
    
    for line in f:
        # Skip header if present
        if line.startswith('#') or line.startswith('CHROM'):
            continue
            
        try:
            chr1, pos1, chr2, pos2, ci1, ci2, svtype, freq = line.strip().split(',')
        except ValueError:
            # Skip malformed lines
            continue
        
        # Handle different SV types similar to original function
        if svtype == 'INS':
            # Insertion: chr1, pos1, chr1, pos1+1 (corrected end position)
            pon_list[chr1][0].append(int(pos1))
            pon_list[chr1][1].append(int(ci1))
            pon_list[chr1][2].append(int(pos1) + 1)  # Fixed: pos1+1 for insertions
            pon_list[chr1][3].append(int(ci2))
            pon_list[chr1][4].append(chr1)
            
        elif chr1 == chr2:
            # Intra-chromosomal SV (DEL, DUP, INV)
            pon_list[chr1][0].append(int(pos1))
            pon_list[chr1][1].append(int(ci1))
            pon_list[chr1][2].append(int(pos2))
            pon_list[chr1][3].append(int(ci2))
            pon_list[chr1][4].append(chr2)
            
        else:
            # Inter-chromosomal SV (BND/TRA)
            # Create bidirectional entries
            if (chr1, chr2) not in pon_list:
                pon_list[(chr1, chr2)] = [[], [], [], [], []]
            if (chr2, chr1) not in pon_list:
                pon_list[(chr2, chr1)] = [[], [], [], [], []]
                
            pon_list[(chr1, chr2)][0].append(int(pos1))
            pon_list[(chr1, chr2)][1].append(int(ci1))
            pon_list[(chr1, chr2)][2].append(int(pos2))
            pon_list[(chr1, chr2)][3].append(int(ci2))
            pon_list[(chr1, chr2)][4].append(chr2)
            
            pon_list[(chr2, chr1)][0].append(int(pos2))
            pon_list[(chr2, chr1)][1].append(int(ci2))
            pon_list[(chr2, chr1)][2].append(int(pos1))
            pon_list[(chr2, chr1)][3].append(int(ci1))
            pon_list[(chr2, chr1)][4].append(chr1)
    
    f.close()
    return pon_list

def check_info_field_availability(vcf_header):
    """
    Check which INFO fields are available in the VCF header
    Returns: dict of available fields
    """
    available_fields = {}
    
    # Check for fields we need
    info_fields = ['SVTYPE', 'SVLEN', 'END', 'CHR2', 'CIPOS', 'CIEND']
    
    for field in info_fields:
        available_fields[field] = field in vcf_header.info
    
    return available_fields

def get_sv_info_from_vcf_variant(variant, available_fields):
    """
    Extract SV information from a VCF variant record using only available fields
    Returns: dict with breakpoint information
    """
    sv_info = {}
    
    # Basic information - always available
    sv_info['chr1'] = variant.chrom
    sv_info['pos1'] = variant.pos
    
    # Get SVTYPE if available, otherwise try to infer from ALT field
    if available_fields['SVTYPE']:
        sv_info['svtype'] = variant.info.get('SVTYPE', 'UNK')
    else:
        # Try to infer from ALT field
        alt = str(variant.alts[0]) if variant.alts else ''
        if '<DEL>' in alt:
            sv_info['svtype'] = 'DEL'
        elif '<INS>' in alt:
            sv_info['svtype'] = 'INS'
        elif '<DUP>' in alt:
            sv_info['svtype'] = 'DUP'
        elif '<INV>' in alt:
            sv_info['svtype'] = 'INV'
        elif '[' in alt or ']' in alt:
            sv_info['svtype'] = 'BND'
        else:
            sv_info['svtype'] = 'UNK'
    
    # Handle different SV types
    if sv_info['svtype'] == 'BND':
        # For breakends, try to extract CHR2 if available
        if available_fields['CHR2']:
            sv_info['chr2'] = variant.info.get('CHR2', variant.chrom)
            # Also try to get the position from CHR2 info
            if 'POS2' in variant.info:
                sv_info['pos2'] = variant.info.get('POS2', variant.pos)
            elif available_fields['END']:
                sv_info['pos2'] = variant.info.get('END', variant.pos)
            else:
                sv_info['pos2'] = variant.stop if hasattr(variant, 'stop') else variant.pos
        else:
            # Try to parse from ALT field
            alt = str(variant.alts[0]) if variant.alts else ''
            if ':' in alt:
                # Parse breakend notation like ]chr2:pos] or [chr2:pos[
                import re
                match = re.search(r'[\[\]]([^:\[\]]+):(\d+)[\[\]]', alt)
                if match:
                    sv_info['chr2'] = match.group(1)
                    sv_info['pos2'] = int(match.group(2))
                else:
                    sv_info['chr2'] = variant.chrom
                    sv_info['pos2'] = variant.pos
            else:
                sv_info['chr2'] = variant.chrom
                sv_info['pos2'] = variant.pos
    else:
        # For other SVs, second breakpoint is on same chromosome
        sv_info['chr2'] = variant.chrom
        if available_fields['END']:
            sv_info['pos2'] = variant.info.get('END', variant.pos)
        else:
            sv_info['pos2'] = variant.stop if hasattr(variant, 'stop') else variant.pos
    
    # A breakend pair on one chromosome is two records, one at each end: put the lower position
    # first in both, so that the mate record (POS at the second breakpoint) is compared with the
    # panel the same way as the first (panel SVs on one chromosome are stored lower position first)
    if sv_info['svtype'] == 'BND' and sv_info['chr1'] == sv_info['chr2'] and sv_info['pos2'] < sv_info['pos1']:
        sv_info['pos1'], sv_info['pos2'] = sv_info['pos2'], sv_info['pos1']

    # Special handling for insertions - end position should be pos1 + 1
    if sv_info['svtype'] == 'INS':
        sv_info['pos2'] = sv_info['pos1'] + 1
    elif sv_info['pos2'] == sv_info['pos1'] and available_fields['SVLEN']:
        # If pos2 is still the same as pos1 and we have SVLEN, calculate pos2
        svlen = variant.info.get('SVLEN', 0)
        if svlen != 0:
            sv_info['pos2'] = sv_info['pos1'] + abs(svlen)
    
    # Set confidence intervals to 0 (removed CI handling as noted in comments)
    sv_info['ci1'] = 0
    sv_info['ci2'] = 0
    
    # Get SV length
    if available_fields['SVLEN']:
        sv_info['length'] = abs(variant.info.get('SVLEN', 0))
    else:
        # Calculate from positions
        if sv_info['svtype'] == 'INS':
            # For insertions, try to get length from ALT sequence
            if variant.alts and len(variant.alts[0]) > len(variant.ref):
                sv_info['length'] = len(variant.alts[0]) - len(variant.ref)
            else:
                sv_info['length'] = 1  # Default for insertions
        else:
            sv_info['length'] = abs(sv_info['pos2'] - sv_info['pos1'])
    
    return sv_info

def copy_sample(sample):
    """
    A sample's FORMAT values, to copy into a new record. Multi-value fields that are wholly
    missing (e.g. nanomonsv's VR_HP_BP1 '.' for the control) are left out: pysam cannot set
    them, and they are written as missing ('.') anyway.
    """
    return {key: value for key, value in sample.items()
            if not (isinstance(value, tuple) and all(v is None for v in value))}

def classify_variant_with_pon(sv_info, pon_ls):
    """
    Classify a single variant against PoN data
    Returns: 'somatic' or 'germline'
    """
    # Constants (same as original Severus)
    BUFF = 2000
    CLUST_LEN = 50
    MAX_LEN_DIFF = 50
    
    # Default to somatic
    mut_type = 'false'
    
    # Define search region around first breakpoint
    pos1 = sv_info['pos1'] - BUFF
    pos2 = sv_info['pos1'] + BUFF
    
    # Find PoN variants in the region using binary search
    min_pos = bisect.bisect_left(pon_ls[0], pos1)
    max_pos = bisect.bisect_right(pon_ls[0], pos2)
    
    if min_pos == max_pos:
        return mut_type  # No PoN variants in region
        
    # Check each PoN variant in the region
    for ind in range(min_pos, max_pos):
        # Skip if second chromosome doesn't match
        if pon_ls[4][ind] != sv_info['chr2']:
            continue
        
        # Calculate length difference
        if sv_info['svtype'] == 'INS':  # Simplified: check svtype directly
            len_diff = 0
        elif sv_info['chr1'] == sv_info['chr2']:
            # Intra-chromosomal: compare SV lengths
            pon_length = abs(pon_ls[2][ind] - pon_ls[0][ind])
            len_diff = abs(pon_length - sv_info['length'])
        else:
            # Inter-chromosomal: compare second breakpoint positions
            len_diff = abs(pon_ls[2][ind] - sv_info['pos2'])
        
        # Calculate total positional difference
        sum_diff = abs(pon_ls[0][ind] - sv_info['pos1']) + len_diff
        
        # Calculate combined confidence intervals (simplified since CI=0)
        sum_CI = max(pon_ls[1][ind], pon_ls[3][ind]) + max(sv_info['ci1'], sv_info['ci2'])
        
        # Apply matching criteria (same as original)
        if ((len_diff <= MAX_LEN_DIFF and sum_diff <= CLUST_LEN) or 
            (sum_diff <= sum_CI + CLUST_LEN)):
            mut_type = 'true'
            break
    
    return mut_type

def annotate_vcf_with_pon(input_vcf, pon_file, output_vcf):
    """
    Main function to annotate VCF with PoN classifications
    """
    print("Loading Panel of Normals...")
    pon_list = extract_pon(pon_file)

    # First pass: read input VCF to get header and check fields
    vcf_in = pysam.VariantFile(input_vcf)
    available_fields = check_info_field_availability(vcf_in.header)
    
    # Count existing INFO fields
    info_count = len(vcf_in.header.info)
    print(f"Existing INFO fields: {info_count}")
    
    # Create new header with MUT_TYPE field
    new_header = vcf_in.header.copy()
    if 'SR_CALLS' not in new_header.info:
        new_header.add_line('##INFO=<ID=SR_CALLS,Number=1,Type=String,Description="SV identified in germline SR calls: true or false">')
    
    # Close input file
    vcf_in.close()
    
    # Ensure output is VCF format if we're near BCF limit or if explicitly needed
    if info_count >= 31 or output_vcf.endswith('.vcf') or output_vcf.endswith('.vcf.gz'):
        print("Using VCF format for output to avoid BCF field limits")
        # Force uncompressed VCF format
        if output_vcf.endswith('.bcf'):
            output_vcf = output_vcf.replace('.bcf', '.vcf')
    
    # Reopen files with new header
    vcf_in = pysam.VariantFile(input_vcf)
    vcf_out = pysam.VariantFile(output_vcf, 'w', header=new_header)

    print("Processing variants...")
    sorted_pon = {}
    not_in_sr_calls = 0
    in_sr_calls = 0
    processed_count = 0

    for variant in vcf_in:
        processed_count += 1

        sv_info = get_sv_info_from_vcf_variant(variant, available_fields)

        if sv_info['chr1'] == sv_info['chr2']:
            pon_key = sv_info['chr1']
        else:
            pon_key = (sv_info['chr1'], sv_info['chr2'])

        if pon_key in pon_list and pon_list[pon_key][0]:
            # sort each chromosome's (or chromosome pair's) panel entries once, not per variant
            if pon_key not in sorted_pon:
                sorted_pon[pon_key] = list(zip(*sorted(zip(*pon_list[pon_key]))))
            mut_type = classify_variant_with_pon(sv_info, sorted_pon[pon_key])
        else:
            mut_type = 'false'

        # Create a new variant record to avoid BCF issues
        new_record = vcf_out.new_record(
            contig=variant.chrom,
            start=variant.start,
            stop=variant.stop,
            alleles=variant.alleles,
            id=variant.id,
            qual=variant.qual,
            filter=variant.filter,
            info=variant.info,
            samples=[copy_sample(s) for s in variant.samples.values()] if variant.samples else None
        )

        if 'END' in new_record.info:
            del new_record.info['END']

        # Add the SR_CALLS annotation
        new_record.info['SR_CALLS'] = mut_type
        vcf_out.write(new_record)

        if mut_type == 'false':
            not_in_sr_calls += 1
        else:
            in_sr_calls += 1

    vcf_in.close()
    vcf_out.close()

    print(f"Total variants processed: {processed_count}")
    print(f"Variants present in SR calls: {in_sr_calls}")
    print(f"Variants not present in SR calls: {not_in_sr_calls}")


if __name__ == "__main__":
    import sys
        
    input_vcf = sys.argv[1]
    pon_file = sys.argv[2]
    output_vcf = sys.argv[3]
    
    annotate_vcf_with_pon(input_vcf, pon_file, output_vcf)