import re
import pandas as pd

def parse_clade_deconvolution(file_path, filter_samples=False, 
                              min_ci_lower=0.05, max_ci_upper=0.10, 
                              max_rmse=0.2):
    """
    Parse clade deconvolution output file and create a summary table.
    
    Parameters:
    -----------
    file_path : str
        Path to the clade deconvolution output file
    filter_samples : bool
        Whether to filter samples and clades based on quality metrics (default: False)
    min_ci_lower : float
        Minimum CI_Lower threshold - clades with CI_Lower < this are set to 0 (default: 0.05)
    max_ci_upper : float
        Maximum CI_Upper threshold - clades with CI_Upper < this are set to 0 (default: 0.10)
    max_rmse : float
        Maximum RMSE threshold - entire samples with RMSE > this are excluded (default: 0.2)
    
    Returns:
    --------
    tuple
        (detailed_df, simple_df, filtered_info) - DataFrames with detailed and simple summaries,
        and a dict with filtering statistics
    """
    
    with open(file_path, 'r') as f:
        content = f.read()
    
    # Split into individual sample sections
    sections = re.split(r'\n(?=\d+-\w+_estimated_prop)', content.strip())
    
    detailed_results = []
    simple_results = []
    filtered_samples = []
    clade_filtering_stats = []
    
    for section in sections:
        if not section.strip():
            continue
        
        lines = section.strip().split('\n')
        
        # Extract sample name
        sample_name = lines[0].replace('_estimated_prop', '')
        
        # Extract metadata
        markers = None
        r_squared = None
        rmse = None
        
        for line in lines:
            if line.startswith('# Markers:'):
                markers = int(line.split(':')[1].strip())
            elif line.startswith('# R-squared:'):
                r_squared = float(line.split(':')[1].strip())
            elif line.startswith('# RMSE:'):
                rmse = float(line.split(':')[1].strip())
        
        # STEP 1: Filter entire sample if RMSE is too high
        if filter_samples and rmse is not None and rmse > max_rmse:
            filtered_samples.append({
                'Sample': sample_name,
                'RMSE': rmse,
                'Reason': f'RMSE > {max_rmse} (RMSE={rmse:.4f})'
            })
            continue  # Skip this entire sample
        
        # Parse clade data
        clade_data = {}  # Store {clade: (proportion, ci_lower, ci_upper)}
        data_started = False
        
        for line in lines:
            if line.startswith('Clade\t'):
                data_started = True
                continue
            
            if data_started and line.strip() and not line.startswith('#'):
                parts = line.split('\t')
                if len(parts) == 4:
                    clade = parts[0].strip()
                    proportion = float(parts[1].strip())
                    ci_lower = float(parts[2].strip())
                    ci_upper = float(parts[3].strip())
                    clade_data[clade] = (proportion, ci_lower, ci_upper)
        
        # STEP 2: Set clades to zero if CI thresholds not met
        zeroed_clades = []
        adjusted_proportions = {}
        
        for clade, (prop, ci_lower, ci_upper) in clade_data.items():
            if filter_samples and (ci_lower < min_ci_lower or ci_upper < max_ci_upper):
                adjusted_proportions[clade] = 0.0
                zeroed_clades.append(f"{clade} (CI_L={ci_lower:.3f}, CI_U={ci_upper:.3f})")
            else:
                adjusted_proportions[clade] = prop
        
        # STEP 3: Renormalize remaining proportions to sum to 1
        total_prop = sum(adjusted_proportions.values())
        
        if total_prop > 0:
            for clade in adjusted_proportions:
                adjusted_proportions[clade] = adjusted_proportions[clade] / total_prop
        
        # Record clade filtering stats for this sample
        if zeroed_clades:
            clade_filtering_stats.append({
                'Sample': sample_name,
                'Zeroed_Clades': ', '.join(zeroed_clades),
                'Original_Sum': sum(p for p, _, _ in clade_data.values()),
                'Final_Sum': sum(adjusted_proportions.values())
            })
        
        # Create output data
        clade_data_detailed = {}
        clade_data_simple = {}
        
        for clade in sorted(clade_data.keys()):
            original_prop, ci_lower, ci_upper = clade_data[clade]
            final_prop = adjusted_proportions[clade]
            
            # Format as percentage with CI for detailed table
            # Show final proportion but keep original CI values for reference
            formatted = f"{final_prop*100:.2f}% ({ci_lower*100:.2f}–{ci_upper*100:.2f})"
            clade_data_detailed[f'Clade {clade}'] = formatted
            
            # Just the adjusted proportion value for simple table
            clade_data_simple[f'Clade_{clade}'] = final_prop
        
        # Combine all data for detailed table
        detailed_row = {
            'Sample': sample_name,
            'Markers': markers,
            'R²': r_squared,
            'RMSE': rmse,
            **clade_data_detailed
        }
        detailed_results.append(detailed_row)
        
        # Combine data for simple table
        simple_row = {
            'Sample': sample_name,
            **clade_data_simple
        }
        simple_results.append(simple_row)
    
    # Create DataFrames
    detailed_df = pd.DataFrame(detailed_results)
    simple_df = pd.DataFrame(simple_results)
    
    # Reorder columns to ensure clades are in A, B, C, D, E, R order
    if not detailed_df.empty:
        base_cols = ['Sample', 'Markers', 'R²', 'RMSE']
        clade_cols_detailed = [f'Clade {c}' for c in ['A', 'B', 'C', 'D', 'E', 'R'] if f'Clade {c}' in detailed_df.columns]
        detailed_df = detailed_df[base_cols + clade_cols_detailed]
    
    # Reorder simple table columns
    if not simple_df.empty:
        simple_base = ['Sample']
        clade_cols_simple = [f'Clade_{c}' for c in ['A', 'B', 'C', 'D', 'E', 'R'] if f'Clade_{c}' in simple_df.columns]
        simple_df = simple_df[simple_base + clade_cols_simple]
    
    # Compile filtering info
    filtered_info = {
        'filtered_samples': filtered_samples,
        'clade_adjustments': clade_filtering_stats
    }
    
    return detailed_df, simple_df, filtered_info

def save_table(df, output_path, format='markdown'):
    """
    Save the table in specified format.
    
    Parameters:
    -----------
    df : pd.DataFrame
        The summary table
    output_path : str
        Path to save the output file
    format : str
        Output format: 'markdown', 'csv', or 'excel'
    """
    
    if format == 'markdown':
        with open(output_path, 'w') as f:
            f.write(df.to_markdown(index=False))
    elif format == 'csv':
        df.to_csv(output_path, index=False)
    elif format == 'excel':
        df.to_excel(output_path, index=False)
    else:
        raise ValueError("Format must be 'markdown', 'csv', or 'excel'")

if __name__ == '__main__':
    import argparse
    import sys
    import os
    
    parser = argparse.ArgumentParser(
        description='Parse clade deconvolution output and generate summary table',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s -i input.txt -o output.md
  %(prog)s -i input.txt -o output.csv -f csv
  %(prog)s -i input.txt -o output.xlsx -f excel
  %(prog)s -i input.txt -o output.md --simple  # Also creates output.txt with simple table
  %(prog)s -i input.txt -o output.md --filter  # Filter low-quality samples
  %(prog)s -i input.txt -o output.md --filter --min-ci-lower 0.03 --max-rmse 0.25
  %(prog)s -i input.txt  # Print to stdout
        """
    )
    
    parser.add_argument(
        '-i', '--input',
        required=True,
        help='Input file containing clade deconvolution output'
    )
    
    parser.add_argument(
        '-o', '--output',
        help='Output file path (if not specified, prints to stdout)'
    )
    
    parser.add_argument(
        '-f', '--format',
        choices=['markdown', 'csv', 'excel'],
        default='markdown',
        help='Output format (default: markdown)'
    )
    
    parser.add_argument(
        '--simple',
        action='store_true',
        help='Also create a simple tab-delimited table with only proportions (no CI values)'
    )
    
    parser.add_argument(
        '--filter',
        action='store_true',
        help='Filter out samples that do not meet quality thresholds'
    )
    
    parser.add_argument(
        '--min-ci-lower',
        type=float,
        default=0.05,
        help='Minimum CI_Lower threshold - filter samples with ANY clade CI_Lower < this (default: 0.05)'
    )
    
    parser.add_argument(
        '--max-ci-upper',
        type=float,
        default=0.10,
        help='Maximum CI_Upper threshold - filter samples with ANY clade CI_Upper < this (default: 0.10)'
    )
    
    parser.add_argument(
        '--max-rmse',
        type=float,
        default=0.2,
        help='Maximum RMSE threshold - filter samples with RMSE > this (default: 0.2)'
    )
    
    args = parser.parse_args()
    
    try:
        # Parse the input file
        detailed_df, simple_df, filtered_info = parse_clade_deconvolution(
            args.input,
            filter_samples=args.filter,
            min_ci_lower=args.min_ci_lower,
            max_ci_upper=args.max_ci_upper,
            max_rmse=args.max_rmse
        )
        
        # Report filtering results
        if args.filter:
            filtered_samples = filtered_info['filtered_samples']
            clade_adjustments = filtered_info['clade_adjustments']
            
            if filtered_samples:
                print(f"\n=== Filtered out {len(filtered_samples)} complete samples (RMSE > {args.max_rmse}) ===", file=sys.stderr)
                for fs in filtered_samples:
                    print(f"  {fs['Sample']}: {fs['Reason']}", file=sys.stderr)
                print("", file=sys.stderr)
            
            if clade_adjustments:
                print(f"\n=== Adjusted clades in {len(clade_adjustments)} samples ===", file=sys.stderr)
                for ca in clade_adjustments:
                    print(f"  {ca['Sample']}:", file=sys.stderr)
                    print(f"    Zeroed clades: {ca['Zeroed_Clades']}", file=sys.stderr)
                    print(f"    Renormalized: {ca['Original_Sum']:.4f} → {ca['Final_Sum']:.4f}", file=sys.stderr)
                print("", file=sys.stderr)
            
            if not filtered_samples and not clade_adjustments:
                print("\n=== No filtering applied (all samples passed thresholds) ===\n", file=sys.stderr)
        
        if args.output:
            # Save detailed table to file
            save_table(detailed_df, args.output, format=args.format)
            print(f"Detailed summary table saved to {args.output}", file=sys.stderr)
            
            # Save simple table if requested
            if args.simple:
                # Get base name without extension and add .txt
                base_name = os.path.splitext(args.output)[0]
                simple_output = f"{base_name}.txt"
                simple_df.to_csv(simple_output, sep='\t', index=False)
                print(f"Simple table saved to {simple_output}", file=sys.stderr)
            
            # Save filtering reports if filtering was applied
            if args.filter:
                base_name = os.path.splitext(args.output)[0]
                
                if filtered_info['filtered_samples']:
                    filtered_output = f"{base_name}_filtered_samples.csv"
                    filtered_df = pd.DataFrame(filtered_info['filtered_samples'])
                    filtered_df.to_csv(filtered_output, index=False)
                    print(f"Filtered samples list saved to {filtered_output}", file=sys.stderr)
                
                if filtered_info['clade_adjustments']:
                    adjustments_output = f"{base_name}_clade_adjustments.csv"
                    adjustments_df = pd.DataFrame(filtered_info['clade_adjustments'])
                    adjustments_df.to_csv(adjustments_output, index=False)
                    print(f"Clade adjustments list saved to {adjustments_output}", file=sys.stderr)
        else:
            # Print to stdout
            if args.format == 'markdown':
                print(detailed_df.to_markdown(index=False))
                if args.simple:
                    print("\n# Simple table:", file=sys.stderr)
                    print(simple_df.to_csv(sep='\t', index=False))
            elif args.format == 'csv':
                print(detailed_df.to_csv(index=False))
                if args.simple:
                    print("\n# Simple table:", file=sys.stderr)
                    print(simple_df.to_csv(sep='\t', index=False))
            else:
                print("Error: Excel format requires an output file", file=sys.stderr)
                sys.exit(1)
                
    except FileNotFoundError:
        print(f"Error: Input file '{args.input}' not found", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Error: {str(e)}", file=sys.stderr)
        sys.exit(1) 
