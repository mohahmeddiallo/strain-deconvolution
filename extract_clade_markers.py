#!/usr/bin/env python3

from cyvcf2 import VCF
from collections import defaultdict
import argparse
import sys
import numpy as np

def variant_id(v):
    return f"{v.CHROM}:{v.POS}:{v.REF}:{v.ALT[0]}"

def calculate_allele_freq(genotypes):
    """
    Calculate alternate allele frequency from list of genotypes
    genotypes: list of tuples like [(0,0), (0,1), (1,1), ...]
    Returns: allele frequency (0.0 to 1.0)
    """
    if not genotypes:
        return None
    
    total_alleles = 0
    alt_alleles = 0
    
    for gt in genotypes:
        if -1 in gt:  # Missing data
            continue
        total_alleles += 2
        alt_alleles += sum(gt)
    
    if total_alleles == 0:
        return None
    
    return alt_alleles / total_alleles

def is_diagnostic(clade_freqs, min_freq_diff=0.7):
    """
    Check if a variant is diagnostic based on allele frequency differences
    
    A variant is diagnostic if:
    1. At least one clade has high frequency (>0.7) OR low frequency (<0.3)
    2. At least one other clade differs by min_freq_diff
    
    Returns: (is_diagnostic, diagnostic_clade) or (False, None)
    """
    freqs = list(clade_freqs.values())
    clades = list(clade_freqs.keys())
    
    # Remove None values (missing data)
    valid_data = [(c, f) for c, f in zip(clades, freqs) if f is not None]
    if len(valid_data) < 2:
        return False, None
    
    valid_clades, valid_freqs = zip(*valid_data)
    
    min_freq = min(valid_freqs)
    max_freq = max(valid_freqs)
    
    # Check if there's sufficient differentiation
    if max_freq - min_freq < min_freq_diff:
        return False, None
    
    # Find the clade with the most distinctive frequency
    # (either very high or very low compared to others)
    for clade, freq in valid_data:
        other_freqs = [f for c, f in valid_data if c != clade]
        avg_others = np.mean(other_freqs)
        
        if abs(freq - avg_others) >= min_freq_diff:
            return True, clade
    
    return False, None

def main():
    parser = argparse.ArgumentParser(
        description="Find diagnostic markers for clade identification in pooled samples"
    )
    parser.add_argument("--vcf", required=True, help="VCF with samples labeled by clade (e.g., SAMPLE_CLADE_X)")
    parser.add_argument("--out", default="diagnostic_markers.tsv", help="Output TSV file")
    parser.add_argument("--min-freq-diff", type=float, default=0.7, 
                       help="Minimum allele frequency difference to be diagnostic (default: 0.7)")
    parser.add_argument("--min-samples-per-clade", type=int, default=1,
                       help="Minimum samples required per clade (default: 1, allows reference)")
    args = parser.parse_args()

    # Read VCF
    vcf = VCF(args.vcf)
    samples = vcf.samples
    
    if len(samples) == 0:
        sys.exit("ERROR: No samples found in VCF")
    
    # Extract clade information from sample names
    # Assumes format: SAMPLENAME_CLADE_X where X is the clade ID
    sample_dict = {}
    for sample in samples:
        parts = sample.split('_')
        if len(parts) < 2:
            print(f"WARNING: Cannot extract clade from sample name: {sample}")
            continue
        clade = parts[-1]  # Last element after splitting by '_'
        sample_dict[sample] = clade
    
    # Group samples by clade
    clade_dict = defaultdict(list)
    for sample, clade in sample_dict.items():
        clade_dict[clade].append(sample)
    
    # Filter clades by minimum sample size
    clade_dict = {k: v for k, v in clade_dict.items() 
                  if len(v) >= args.min_samples_per_clade}
    
    clade_keys = sorted(clade_dict.keys())
    n_clades = len(clade_keys)
    
    print(f"Detected {n_clades} clades: {', '.join(clade_keys)}")
    for clade in clade_keys:
        print(f"  {clade}: {len(clade_dict[clade])} samples")
    
    # Counters
    diagnostic_markers = defaultdict(int)
    total_sites = 0
    not_biallelic = 0
    all_missing = 0
    not_diagnostic = 0
    
    # Open output file
    outfile = open(args.out, 'w')
    
    # Write header
    header = ["CHROM", "POS", "REF", "ALT", "DIAGNOSTIC_CLADE"]
    header.extend([f"{clade}_FREQ" for clade in clade_keys])
    header.extend([f"{clade}_N" for clade in clade_keys])
    outfile.write('\t'.join(header) + '\n')
    
    # Process variants
    for v in vcf:
        total_sites += 1
        
        # Filter: must be biallelic
        if len(v.ALT) != 1:
            not_biallelic += 1
            continue
        
        # Get genotypes for all samples
        gts = [tuple(x[0:2]) for x in v.genotypes]
        geno_dict = dict(zip(samples, gts))
        
        # Calculate allele frequency for each clade
        clade_freqs = {}
        clade_n_samples = {}
        
        for clade in clade_keys:
            clade_samples = clade_dict[clade]
            clade_gts = [geno_dict[s] for s in clade_samples]
            
            # Count non-missing samples
            non_missing = [gt for gt in clade_gts if -1 not in gt]
            clade_n_samples[clade] = len(non_missing)
            
            # Calculate allele frequency
            freq = calculate_allele_freq(clade_gts)
            clade_freqs[clade] = freq
        
        # Skip if all clades have missing data
        if all(f is None for f in clade_freqs.values()):
            all_missing += 1
            continue
        
        # Check if variant is diagnostic
        is_diag, diag_clade = is_diagnostic(clade_freqs, args.min_freq_diff)
        
        if not is_diag:
            not_diagnostic += 1
            continue
        
        # Write diagnostic marker
        diagnostic_markers[diag_clade] += 1
        
        row = [v.CHROM, str(v.POS), v.REF, v.ALT[0], diag_clade]
        
        # Add frequencies
        for clade in clade_keys:
            freq = clade_freqs[clade]
            row.append(f"{freq:.3f}" if freq is not None else "NA")
        
        # Add sample counts
        for clade in clade_keys:
            row.append(str(clade_n_samples[clade]))
        
        outfile.write('\t'.join(row) + '\n')
    
    vcf.close()
    outfile.close()
    
    # Print summary
    print(f"\n=== SUMMARY ===")
    print(f"Total sites processed: {total_sites}")
    print(f"Diagnostic markers found: {sum(diagnostic_markers.values())}")
    print(f"\nFiltered sites:")
    print(f"  Not biallelic: {not_biallelic}")
    print(f"  All missing data: {all_missing}")
    print(f"  Not diagnostic: {not_diagnostic}")
    print(f"\nDiagnostic markers per clade:")
    for clade in clade_keys:
        print(f"  {clade}: {diagnostic_markers[clade]}")
    
    print(f"\nOutput written to: {args.out}")

if __name__ == "__main__":
    main()
