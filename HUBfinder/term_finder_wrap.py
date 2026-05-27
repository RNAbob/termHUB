#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 21 10:59:42 2026

Wrapper to process multi-chromosome genomes

@author: robertbattaglia
"""

from Bio import SeqIO
import subprocess
import os
import pandas as pd

def process_multi_chromosome(fasta, model, output_dir, label='A', **kwargs):
    """
    Process each chromosome separately and combine results
    
    Args:
        fasta: FASTA file with multiple sequences
        model: Path to trained model
        output_dir: Directory to save outputs
        **kwargs: Additional arguments (window_size, threshold, etc.)
    """
    os.makedirs(output_dir, exist_ok=True)
    
    # Parse all chromosomes
    chromosomes = list(SeqIO.parse(fasta, "fasta"))
    print(f"Found {len(chromosomes)} chromosome(s)")
    
    strand = kwargs.get('strand', 'plus')
    
    all_bedgraphs = []
    all_term_beds = []
    
    for chrom in chromosomes:
        chrom_name = chrom.id
        print(f"\n{'='*60}")
        print(f"Processing: {chrom_name}")
        print(f"{'='*60}")
        
        
        # Output files for this chromosome
        bedgraph = os.path.join(output_dir, f"{chrom_name}_{strand}_{label}.bedgraph")
        term_bed = os.path.join(output_dir, f"{chrom_name}_{strand}_{label}.preds.bedgraph")
        
        # Build command
        cmd = [
            "python", "term_finder.py",  # Replace with your script name
            "--fasta", fasta,
            "--chrom_name", chrom_name,
            "--model", model,
            "--output", bedgraph,
            "--output_TE", term_bed,
        ]
        
        # Add optional arguments
        if 'window_size' in kwargs:
            cmd.extend(["--window_size", str(kwargs['window_size'])])
        if 'window_size_TE' in kwargs:
            cmd.extend(["--window_size_TE", str(kwargs['window_size_TE'])])
        if 'threshold' in kwargs:
            cmd.extend(["--threshold", str(kwargs['threshold'])])
        if 'strand' in kwargs:
            cmd.extend(["--strand", str(kwargs['strand'])])
        if 'upstream' in kwargs:
            cmd.extend(["--upstream", str(kwargs['upstream'])])
        if 'downstream' in kwargs:
            cmd.extend(["--downstream", str(kwargs['downstream'])])
        if 'step' in kwargs:
            cmd.extend(["--step", str(kwargs['step'])])
        if 'n_jobs' in kwargs:
            cmd.extend(["--n_jobs", str(kwargs['n_jobs'])])
        if kwargs.get('fold'):
            cmd.append("--fold")
        
        # Run
        try:
            subprocess.run(cmd, check=True)
            all_bedgraphs.append(bedgraph)
            all_term_beds.append(term_bed)
        except subprocess.CalledProcessError as e:
            print(f"ERROR processing {chrom_name}: {e}")
            continue
    
    # Combine BED files
    print(f"\n{'='*60}")
    print("Combining results...")
    print(f"{'='*60}")
    
    combined_bedgraph = os.path.join(output_dir, f"combined_{strand}_{label}.bedgraph")
    combined_term_bed = os.path.join(output_dir, f"combined_{strand}_{label}.preds.bedgraph")
    
    # Combine bedgraphs
    dfs_bedgraph = []
    for bedgraph in all_bedgraphs:
        df = pd.read_csv(bedgraph, sep="\t", header=None)
        dfs_bedgraph.append(df)
    
    if dfs_bedgraph:
        df_combined = pd.concat(dfs_bedgraph, ignore_index=False)
        df_combined.to_csv(combined_bedgraph, sep="\t", header=False, index=False)
        print(f"Saved combined bedgraph: {combined_bedgraph}")
    
    # Combine terminator BED files
    dfs_term = []
    for term_bed in all_term_beds:
        if os.path.exists(term_bed) and os.path.getsize(term_bed) > 0:
            df = pd.read_csv(term_bed, sep="\t", header=None)
            dfs_term.append(df)
    
    if dfs_term:
        df_combined_term = pd.concat(dfs_term, ignore_index=False)
        df_combined_term.to_csv(combined_term_bed, sep="\t", header=False, index=False)
        print(f"Saved combined terminators: {combined_term_bed}")
    
    print("Done!")

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--fasta', required=True)
    parser.add_argument('--model', required=True)
    parser.add_argument('--output-dir', required=True)
    parser.add_argument('--window_size', type=int, default=70)
    parser.add_argument('--threshold', type=float, default=0.4)
    parser.add_argument('--downstream', type=int, default=0)
    parser.add_argument('--upstream', type=int, default=11)
    parser.add_argument('--step', type=int, default=1)
    parser.add_argument('--window_size_TE', type=int, default=4)
    parser.add_argument('--fold', action='store_true')
    parser.add_argument('--strand', choices=['plus', 'minus'], default='plus')
    parser.add_argument('--n_jobs', type=int, default=12)
    parser.add_argument('--label', default='A')
    args = parser.parse_args()
    
    process_multi_chromosome(
        args.fasta,
        args.model,
        args.output_dir,
        label=args.label,
        window_size=args.window_size,
        window_size_TE=args.window_size_TE,
        threshold=args.threshold,
        fold=args.fold,
        strand=args.strand,
        upstream=args.upstream,
        downstream=args.downstream,
        n_jobs=args.n_jobs
    )