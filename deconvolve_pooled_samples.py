#!/usr/bin/env python3

import argparse
import sys
import numpy as np
from scipy.optimize import nnls
from cyvcf2 import VCF
import pandas as pd

def read_diagnostic_panel(panel_file):
    """
    Read diagnostic marker panel TSV
    Returns: DataFrame with diagnostic markers and their allele frequencies per clade
    """
    df = pd.read_csv(panel_file, sep='\t')
    
    # Identify frequency columns (end with _FREQ)
    freq_cols = [col for col in df.columns if col.endswith('_FREQ')]
    clades = [col.replace('_FREQ', '') for col in freq_cols]
    
    print(f"Diagnostic panel loaded: {len(df)} markers")
    print(f"Clades in panel: {', '.join(clades)}")
    
    return df, clades, freq_cols

def get_pool_allele_freq(variant):
    """
    Calculate allele frequency from pooled VCF
    Assumes pooled sample genotypes or can extract from AD field
    """
    # Try to get allele depth (AD) first - more accurate for pools
    try:
        ad = variant.format('AD')
        if ad is not None and len(ad) > 0:
            # AD format: [ref_depth, alt_depth, ...]
            ad_sample = ad[0]  # First (and usually only) sample in pool
            if len(ad_sample) >= 2:
                ref_depth = ad_sample[0]
                alt_depth = ad_sample[1]
                total_depth = ref_depth + alt_depth
                if total_depth > 0:
                    return alt_depth / total_depth
    except:
        pass
    
    # Fallback: use genotype if AD not available
    gts = variant.genotypes
    if len(gts) > 0:
        gt = gts[0][0:2]  # Get first sample genotype
        if -1 not in gt:  # No missing data
            return sum(gt) / 2.0
    
    return None

def match_markers(panel_df, pool_vcf_path):
    """
    Match diagnostic markers with pooled VCF and extract frequencies
    Returns: reference frequencies matrix, observed frequencies vector, marker info
    """
    pool_vcf = VCF(pool_vcf_path)
    
    # Create lookup dictionary for pool variants
    pool_freqs = {}
    
    print(f"\nScanning pooled VCF: {pool_vcf_path}")
    
    for variant in pool_vcf:
        # Only process biallelic SNPs
        if len(variant.ALT) != 1:
            continue
        
        key = f"{variant.CHROM}:{variant.POS}:{variant.REF}:{variant.ALT[0]}"
        freq = get_pool_allele_freq(variant)
        
        if freq is not None:
            pool_freqs[key] = freq
    
    pool_vcf.close()
    
    print(f"Found {len(pool_freqs)} variants in pool VCF")
    
    # Match with diagnostic panel
    matched_markers = []
    ref_freq_matrix = []
    obs_freq_vector = []
    
    for idx, row in panel_df.iterrows():
        marker_key = f"{row['CHROM']}:{row['POS']}:{row['REF']}:{row['ALT']}"
        
        if marker_key in pool_freqs:
            matched_markers.append(marker_key)
            obs_freq_vector.append(pool_freqs[marker_key])
            
            # Extract reference frequencies for this marker (across all clades)
            ref_freqs = []
            for freq_col in panel_df.columns:
                if freq_col.endswith('_FREQ'):
                    freq_val = row[freq_col]
                    if freq_val == 'NA' or pd.isna(freq_val):
                        ref_freqs.append(0.0)  # Treat missing as 0
                    else:
                        ref_freqs.append(float(freq_val))
            
            ref_freq_matrix.append(ref_freqs)
    
    print(f"Matched {len(matched_markers)} markers between panel and pool")
    
    if len(matched_markers) == 0:
        sys.exit("ERROR: No markers matched between panel and pool VCF")
    
    return np.array(ref_freq_matrix), np.array(obs_freq_vector), matched_markers

def deconvolve_pool(ref_matrix, obs_vector, clades, method='nnls'):
    """
    Deconvolve pool composition using non-negative least squares
    
    Solves: obs_vector = ref_matrix × proportions
    where proportions are the clade proportions we want to estimate
    
    Returns: proportions, residual, quality metrics
    """
    n_markers, n_clades = ref_matrix.shape
    
    print(f"\nDeconvolving with {n_markers} markers and {n_clades} clades")
    print(f"Method: {method}")
    
    if method == 'nnls':
        # Non-negative least squares
        proportions, residual = nnls(ref_matrix, obs_vector)
        
    elif method == 'constrained':
        # Constrained optimization: proportions sum to 1 and are non-negative
        from scipy.optimize import minimize
        
        def objective(props):
            predicted = ref_matrix @ props
            return np.sum((obs_vector - predicted) ** 2)
        
        # Constraints: sum to 1, all >= 0
        constraints = {'type': 'eq', 'fun': lambda x: np.sum(x) - 1}
        bounds = [(0, 1) for _ in range(n_clades)]
        
        # Initial guess: equal proportions
        x0 = np.ones(n_clades) / n_clades
        
        result = minimize(objective, x0, method='SLSQP', 
                         bounds=bounds, constraints=constraints)
        proportions = result.x
        residual = result.fun
    
    else:
        sys.exit(f"ERROR: Unknown method {method}")
    
    # Normalize proportions to sum to 1
    prop_sum = proportions.sum()
    if prop_sum > 0:
        proportions_norm = proportions / prop_sum
    else:
        proportions_norm = proportions
    
    # Calculate quality metrics
    predicted = ref_matrix @ proportions_norm
    
    # R-squared
    ss_res = np.sum((obs_vector - predicted) ** 2)
    ss_tot = np.sum((obs_vector - obs_vector.mean()) ** 2)
    r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0
    
    # RMSE
    rmse = np.sqrt(ss_res / n_markers)
    
    metrics = {
        'r_squared': r_squared,
        'rmse': rmse,
        'n_markers': n_markers
    }
    
    return proportions_norm, metrics, predicted

def bootstrap_confidence(ref_matrix, obs_vector, n_bootstrap=100):
    """
    Bootstrap resampling to estimate confidence intervals
    """
    n_markers = len(obs_vector)
    n_clades = ref_matrix.shape[1]
    
    bootstrap_props = []
    
    for _ in range(n_bootstrap):
        # Resample markers with replacement
        indices = np.random.choice(n_markers, size=n_markers, replace=True)
        ref_boot = ref_matrix[indices]
        obs_boot = obs_vector[indices]
        
        # Deconvolve
        props_boot, _ = nnls(ref_boot, obs_boot)
        props_boot = props_boot / props_boot.sum() if props_boot.sum() > 0 else props_boot
        
        bootstrap_props.append(props_boot)
    
    bootstrap_props = np.array(bootstrap_props)
    
    # Calculate 95% confidence intervals
    ci_lower = np.percentile(bootstrap_props, 2.5, axis=0)
    ci_upper = np.percentile(bootstrap_props, 97.5, axis=0)
    
    return ci_lower, ci_upper

def main():
    parser = argparse.ArgumentParser(
        description="Deconvolve pooled sample composition using diagnostic markers"
    )
    parser.add_argument("--panel", required=True, 
                       help="Diagnostic marker panel TSV (from diagnostic marker script)")
    parser.add_argument("--pool-vcf", required=True,
                       help="VCF file from pooled sequencing")
    parser.add_argument("--out", default="pool_composition.txt",
                       help="Output file for estimated proportions")
    parser.add_argument("--method", choices=['nnls', 'constrained'], default='nnls',
                       help="Deconvolution method (default: nnls)")
    parser.add_argument("--bootstrap", type=int, default=100,
                       help="Number of bootstrap iterations for confidence intervals (default: 100)")
    parser.add_argument("--min-markers", type=int, default=10,
                       help="Minimum number of markers required for deconvolution (default: 10)")
    
    args = parser.parse_args()
    
    # Read diagnostic panel
    panel_df, clades, freq_cols = read_diagnostic_panel(args.panel)
    
    # Match markers and get frequencies
    ref_matrix, obs_vector, matched_markers = match_markers(panel_df, args.pool_vcf)
    
    # Check minimum markers
    if len(matched_markers) < args.min_markers:
        sys.exit(f"ERROR: Only {len(matched_markers)} markers matched. "
                f"Minimum required: {args.min_markers}")
    
    # Deconvolve
    proportions, metrics, predicted = deconvolve_pool(
        ref_matrix, obs_vector, clades, method=args.method
    )
    
    # Bootstrap confidence intervals
    print("\nCalculating confidence intervals...")
    ci_lower, ci_upper = bootstrap_confidence(ref_matrix, obs_vector, args.bootstrap)
    
    # Print results
    print("\n" + "="*60)
    print("POOL COMPOSITION ESTIMATES")
    print("="*60)
    
    for i, clade in enumerate(clades):
        print(f"{clade:10s}: {proportions[i]:6.2%}  "
              f"(95% CI: {ci_lower[i]:6.2%} - {ci_upper[i]:6.2%})")
    
    print("\n" + "="*60)
    print("QUALITY METRICS")
    print("="*60)
    print(f"R-squared:     {metrics['r_squared']:.4f}")
    print(f"RMSE:          {metrics['rmse']:.4f}")
    print(f"Markers used:  {metrics['n_markers']}")
    
    # Write results to file
    with open(args.out, 'w') as f:
        f.write("# Pool Composition Estimates\n")
        f.write(f"# Pool VCF: {args.pool_vcf}\n")
        f.write(f"# Panel: {args.panel}\n")
        f.write(f"# Method: {args.method}\n")
        f.write(f"# Markers: {metrics['n_markers']}\n")
        f.write(f"# R-squared: {metrics['r_squared']:.4f}\n")
        f.write(f"# RMSE: {metrics['rmse']:.4f}\n\n")
        
        f.write("Clade\tProportion\tCI_Lower\tCI_Upper\n")
        for i, clade in enumerate(clades):
            f.write(f"{clade}\t{proportions[i]:.6f}\t"
                   f"{ci_lower[i]:.6f}\t{ci_upper[i]:.6f}\n")
        
        f.write("\n# Observed vs Predicted Frequencies\n")
        f.write("Marker\tObserved\tPredicted\tResidual\n")
        for i, marker in enumerate(matched_markers):
            residual = obs_vector[i] - predicted[i]
            f.write(f"{marker}\t{obs_vector[i]:.4f}\t"
                   f"{predicted[i]:.4f}\t{residual:.4f}\n")
    
    print(f"\nResults written to: {args.out}")

if __name__ == "__main__":
    main()

