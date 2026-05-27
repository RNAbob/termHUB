#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Sep  8 12:37:17 2025

@author: robertbattaglia
"""

import pandas as pd
import numpy as np
import re
from Bio import SeqIO
from Bio.Seq import Seq
import RNA
from multiprocessing import Pool
from sklearn.preprocessing import LabelEncoder

# ----------------------------------------------------------
# Precompiled regexes (performance-critical)
SINGLE_STEM_RE = re.compile(r"\(+[^()]*\)+")
OUTER_STEM_RE  = re.compile(r"\(+.*\)+")
LOOP_RE        = re.compile(r"\(+(\.+)\)+")
DOT_RUN_RE     = re.compile(r"\.{1,}")

# ----------------------------------------------------------
# Logit transform functions for model
def logit_transform(y, eps=5e-4):
    y = np.clip(y, eps, 1 - eps)
    return np.log(y / (1 - y))

def inverse_logit(z):
    return 1 / (1 + np.exp(-z))

# ----------------------------------------------------------
# Load genome sequence
def load_genome(fasta, chrom_name=None):
    """
    Load a specific chromosome from FASTA file.
    
    Args:
        fasta: Path to FASTA file
        chrom_name: Specific chromosome ID to load. If None, loads first sequence.
    
    Returns:
        Seq object of the specified chromosome
    """
    if chrom_name is None:
        # Original behavior: load first sequence
        return next(SeqIO.parse(fasta, "fasta")).seq
    
    # Search for specific chromosome
    for record in SeqIO.parse(fasta, "fasta"):
        if record.id == chrom_name:
            return record.seq
    
    # If not found, raise informative error
    available = [r.id for r in SeqIO.parse(fasta, "fasta")]
    raise ValueError(
        f"Chromosome '{chrom_name}' not found in {fasta}.\n"
        f"Available chromosomes: {available}"
    )

# ----------------------------------------------------------
# Find best co-transcriptional hairpin fold
def foldsinglestem(seq):
    def is_single_stem(fold):
        stems = SINGLE_STEM_RE.findall(fold) # single stem re
        return len(stems) == 1

    def constrainfold(fc):
        """
        fc is a pre-created RNA.fold_compound for a fixed sequence
        """
        L = fc.length
        last_10_start = L - 9
        pairing_pos = L - 10
    
        # Clear old constraints
        fc.hc_init()
        fc.sc_init()
    
        # Hard constraints: last 10 nts unpaired
        for i in range(last_10_start, L + 1):
            fc.hc_add_up(i)
    
        # Soft constraints: force pairing to hybrid position
        for i in range(1, L + 1):
            if i != pairing_pos:
                fc.sc_add_bp(i, pairing_pos, -5.0)
    
        mfe_structure, mfe = fc.mfe()
        return mfe_structure, mfe

    def bulge_count(structure):
        """
        Counts bulged / internal-loop nts inside the stem,
        excluding the hairpin loop.
        Assumes a single-stem hairpin.
        """
        # Find outermost stem
        m = OUTER_STEM_RE.search(structure) # outer stem re
        if not m:
            return np.inf
    
        stem_region = m.group()
    
        # Find hairpin loop: innermost run of dots
        loop_match = DOT_RUN_RE.search(stem_region) # dot run re
        if not loop_match:
            return 0
    
        loop_start, loop_end = loop_match.span()
    
        # Count dots in stem excluding loop
        bulges = (
            stem_region[:loop_start].count('.') +
            stem_region[loop_end:].count('.')
        )
    
        return bulges

    def get_loop_size(structure):
        """
        Returns hairpin loop size for a single-stem hairpin.
        """
        m = LOOP_RE.search(structure) # loop re
        if not m:
            return np.inf
        return len(m.group(1))

    def loop_penalty(loop_size, tri_weight=1.5):
        if loop_size == 4:
            return 0
        elif loop_size < 4:
            return tri_weight * (4 - loop_size)
        else:
            return loop_size - 4

    def terminator_score(structure, mfe, stem_bp,
                         alpha=1.0, beta=0.6, gamma=0.3):
        """
        Lower score = better terminator candidate
        """
    
        if not is_single_stem(structure):
            return np.inf
    
        loop_size = get_loop_size(structure)
        bulges = bulge_count(structure)
    
        # Prefer 4-nt loops
        lp = loop_penalty(loop_size)
    
        # Penalize stems that only become strong late
        late_penalty = max(0, stem_bp - 8)
    
        score = (
            mfe
            + alpha * bulges
            + beta * lp
            + gamma * late_penalty
        )
    
        return score


    # re-work to capture best hybrid folds in all cases
    def hybridfold(fc):

        L = fc.length
        last_10_start = L - 9
        pairing_pos = L - 10
            
        if L < 11:
            return 0, ""
        
        bp_count = 0
        best_structure = ""  # Initialize here to avoid UnboundLocalError

        records = []
        
        for i in range(1,11):
            fc.hc_init()
            fc.sc_init()
            
            pos = last_10_start + i
            
            for j in range(pos, L + 1):
                fc.hc_add_up(j)
            for k in range(1, L + 1):
                if k != pairing_pos:
                    fc.sc_add_bp(k, pairing_pos, -5.0)
                    
            mfe_structure, mfe = fc.mfe()
            last_pair = mfe_structure.rfind(')')
    
            # is it a single stem?
            single_stem = is_single_stem(mfe_structure)
            
            # if stem is folded right to constraint boundary, gap = 0 
            gap = (last_pair + 1) - (pos - 1)
            no_gap = gap == 0

            # is 
            
            # metric for bulges in folded hybrid:
            fold_trim = mfe_structure[:last_pair + 1]
            first_gap = fold_trim.rfind('.')
            rel_bulge_pos = (pairing_pos - 1) - first_gap # pairing_pos is 1-base coord. for RNAfold
            is_bulge = rel_bulge_pos < 0
    
            # add bp if no gap nor bulge
            if single_stem and no_gap and not is_bulge:
                bp_count += 1 #((last_pair + 1) - pairing_pos) - bp_count
    
            # add info to records
            records.append((mfe_structure, 
                            bp_count,
                            single_stem,
                            no_gap,
                            is_bulge
                           ))
        
        # make dataframe from records
        df = pd.DataFrame(data=[r for r in records])
        df.columns = ['struc',
                      'bp_count',
                      'is_single_stem',
                      'no_gap',
                      'is_bulge'
                     ]
        
        # find best hybrid fold
        if len(df) > 0:
            df_best = df[(df['is_single_stem'] == True) & (df['no_gap'] == True) & (df['is_bulge'] == False)]
            if len(df_best) > 0:
                best_idx = max(df_best.index)
                bp_count = best_idx + 1
                best_structure = df_best.loc[best_idx, 'struc']
                return bp_count, best_structure
            else:
                best_idx = df['bp_count'].idxmax()
                best_structure = df.loc[best_idx, 'struc']
                return 0, best_structure
    
        else:
            return 0, ""
            

    start = len(seq) - 20
    d = {'struc': [],
         'stem bp': [],
         'mfe': [],  
         'score': [],
         'reaches_hybrid': []
        }
    for i in range(len(seq) - 19): # setting 20 here bc figure minimal structure is 9 bp (9 + 10 hybrid)
        testseq = seq[start - i:len(seq)]
        if testseq:
            fc = RNA.fold_compound(testseq)
            fold, mfe = constrainfold(fc)
            stem_bp = fold.count(')')
            
            # compute effective dG (score) for fold
            score = terminator_score(
                structure=fold,
                mfe=mfe,
                stem_bp=stem_bp
            )
            
            # does fold reach hybrid?
            reaches_hybrid = (fold[len(fold) - 11] == ')')
            
            # add fold metrics to dict
            d['struc'].append(fold)
            d['stem bp'].append(stem_bp)
            d['mfe'].append(mfe)
            d['score'].append(score)
            d['reaches_hybrid'].append(reaches_hybrid)

    df = pd.DataFrame(d)
    
    # Keep only single-stem folds
    df['stem'] = df['struc'].apply(is_single_stem)
    df = df[df['stem'] == True]
    
    if len(df) == 0:
        return '', '', 0.0, 0
    
    # Prefer folds that reach hybrid
    df_hy = df[df['reaches_hybrid'] == True]
    
    if len(df_hy) > 0:
        # prefer folds with stems >= 4 bp
        df_hy_4 = df_hy[df_hy['stem bp'] >= 4]
        
        if len(df_hy_4) > 0:
            best_idx = df_hy_4['score'].idxmin()
            df = df_hy_4
        else:
            best_idx = df_hy['score'].idxmin()
            df = df_hy

        # fold best with hybrid to compute stem growth (bpcount)
        fold = df.loc[best_idx, 'struc']
        ibase5p = len(fold) - fold.find('(')
        hybrid_seq = seq[(len(seq) - ibase5p) - 10:len(seq)]
        hybrid_fc = RNA.fold_compound(hybrid_seq)
        bpcount, foldnc = hybridfold(hybrid_fc)
        
        return (
            fold,
            foldnc,
            df.loc[best_idx, 'mfe'],
            bpcount
        )
    
    else:
        best_idx = df['score'].idxmin()
        
        # fold best with hybrid to compute stem growth (bpcount)
        fold = df.loc[best_idx, 'struc']
        ibase5p = len(fold) - fold.find('(')
        hybrid_seq = seq[(len(seq) - ibase5p) - 10:len(seq)]
        hybrid_fc = RNA.fold_compound(hybrid_seq)
        bpcount, foldnc = hybridfold(hybrid_fc)
        
        return fold, foldnc, 0.0, 0


    # fallback
    return '', '', 0.0, 0

# ----------------------------------------------------------
# get loop sequence
def identify_terminator_stem(structure: str):
    """
    Identify the terminator stem region.
    
    Args:
        structure: constrained stem structure
    
    Returns:
        Tuple of (5' stem positions, 3' stem positions)
    """
    # Find the hairpin (stem-loop) in the structure
    # The structure uses dot-bracket notation: '(' and ')' for pairs, '.' for unpaired
    stem_5p = []
    stem_3p = []
    
    stack = []
    for i, char in enumerate(structure):
        if char == '(':
            stack.append(i)
        elif char == ')' and stack:
            j = stack.pop()
            stem_5p.append(len(structure) - j)
            stem_3p.append(len(structure) - i)
    
    return stem_5p, stem_3p

def stem_features(
    full_sequence: str,
    structure: str
):
    """
    Calculate base-pairing probability ratio for a terminator.
    
    Args:
        sequence: Full RNA sequence including upstream region and terminator
        structure: constrained stem structure
    
    Returns:
        Dictionary with statistics including the pairing ratio score
    """
    # Get terminator stem positions
    stem_5p, stem_3p = identify_terminator_stem(structure)

    # Adjust terminator stem positions relative to analysis window
    stem_5p = [len(full_sequence) - i for i in stem_5p]
    stem_3p = [len(full_sequence) - i for i in stem_3p]

    if not stem_5p:
        return "", 0
    
    stem_3p_start = min(stem_3p)
    stem_5p_end = max(stem_5p) + 1
    loop_sequence = full_sequence[stem_5p_end:stem_3p_start]
    stem_len = len(stem_5p) # bps in stem
    return loop_sequence, stem_len
# ----------------------------------------------------------
# One-hot encoding helper functions
def seq_to_columns(seq):
    return list(seq)

# ----------------------------------------------------------
# Main batch feature extraction
# Define worker function to accept tuple
def extract_features_for_window(args):
    fold_seq, idx, seq = args
    struc, nc_struc, mfe, bp_count = foldsinglestem(fold_seq)
    loop_seq, stem_len = stem_features(fold_seq, struc)
    return {
        'index': idx,
        'seq': seq,
        'Full dG': mfe,
        'Stem Growth': bp_count,
        'loop_sequence': loop_seq,
        'stem length': stem_len
    }
    
def extract_features_from_genome(genome, window_size, step, downstream, upstream, n_jobs=12, fold=False):
    def get_circseq(genome, pos, left, right):
        """Extract sequence with wraparound for circular genome"""
        indices = [i % len(genome) for i in range(pos - left, pos + right)]
        seq = Seq("".join([str(genome[i]) for i in indices]))
        return seq

    # Prepare all windows & positions
    windows = []
    fold_windows = []
    positions = []
    for i in range(0, len(genome), step):
        subseq = get_circseq(genome, i, 80, 20)
        center = len(subseq) - 20
        subseq_trim = subseq[center - upstream:center + downstream].transcribe()
        fold_subseq = subseq[center - window_size:-20].transcribe()
        windows.append(str(subseq_trim))
        fold_windows.append(str(fold_subseq))
        positions.append(i)

    # Make list of (seq, idx) tuples
    window_tuples = list(zip(fold_windows, positions, windows))
    print(len(window_tuples[0][0]))
    print(len(window_tuples[2][0]))
    
    if fold:
        # Parallel fold
        print(f"Folding {len(windows)} windows on {n_jobs} cores...")
        with Pool(processes=n_jobs) as pool:
            fold_results = pool.map(extract_features_for_window, window_tuples, chunksize=100)
    
        # Build dataframe
        df = pd.DataFrame(fold_results)
        df['index'] = positions
        df.set_index('index', inplace=True)

    else:
        # Build dataframe
        df = pd.DataFrame(data=[r[2] for r in window_tuples],
                          index=[r[1] for r in window_tuples]
                         )
        df.columns = ['seq']
    
    print(df.iloc[0])

    #########################################
    # U-tract features
    #########################################
    # Split sequences to columns
    columns = [str(i) for i in list(range(-upstream,0)) + list(range(1,downstream + 1))]
    df[columns] = \
        df['seq'].apply(seq_to_columns).apply(pd.Series, dtype='object')
    
    # Drop non-feature columns not needed for the model
    df_encoded = df.drop(
    columns=['seq', 'loop_sequence'],
    errors='ignore'
    )

    # One-hot encode
    df_encoded = pd.get_dummies(
        df_encoded,
        columns=columns
    ).astype(float)
    print(df.columns)
    print(df_encoded.columns)
    # U-tract count
    df['U-tract count'] = \
        df_encoded['-9_U'] + df_encoded['-8_U'] + df_encoded['-7_U'] + df_encoded['-6_U'] + df_encoded['-5_U'] + \
        df_encoded['-4_U'] + df_encoded['-3_U'] 
    
    # continuous U stretch
    def Ustretch(row):
        Utract = \
            str(int(row['-9_U'])) + str(int(row['-8_U'])) + str(int(row['-7_U'])) + str(int(row['-6_U'])) + \
            str(int(row['-5_U'])) + str(int(row['-4_U'])) + str(int(row['-3_U']))
        U_stretch = max(len(run) for run in Utract.split('0'))
        return U_stretch
    df['U-tract length'] = df_encoded.apply(Ustretch, axis=1).apply(pd.Series)
    
    # add U-tract stability to feature set
    d={'diNT':[], 'dG':[]}
    d['diNT']=['AA', 'AC', 'AG', 'AU', 'CA', 'CC', 'CG', 'CU', 'GA', 'GC', 'GG', 'GU', 'UA', 'UC', 'UG', 'UU']
    d['dG']=[-1.0, -2.1, -1.8, -0.9, -0.9, -2.1, -1.7, -0.9, -1.3, -2.7, -2.9, -1.1, -0.6, -1.5, -1.6, -0.2]
    RNADNAdf=pd.DataFrame(data=d)
    RNADNAdf=RNADNAdf.set_index('diNT')
    table=RNADNAdf
    
    def dGstabilitystats(row): #upstream=9, downstream=1
        intterm = 3.1
        Utractstab = []
        
        if upstream == 0:
            seq = row['seq'][-10:]
        else:
            seq = row['seq'][-10:-upstream]
        dGlist = []
        for n in range(len(seq) - 1):
            diNT = seq[n:n + 2]
            dG = table.loc[diNT, 'dG']
            dGlist.append(dG)
        Utractstab.append(intterm+sum(dGlist))
    
        return Utractstab
    
    df['U-tract dG'] = df.apply(dGstabilitystats, axis=1).apply(pd.Series)
    
    #########################################
    # sequence encoding
    #########################################
    # loop sequence
    # Initialize LabelEncoder
    le = LabelEncoder()
    # Fit and transform 'loop_sequence' column in place
    df['loop_sequence'] = le.fit_transform(df['loop_sequence'])

    # encode sequence into columns
    nt_range = list(range(-upstream,0)) + list(range(1,downstream + 1))
    for i in nt_range:
        pos = nt_range.index(i)
        df[str(i)] = (
                    df['seq']
                    .str[pos]
                    .fillna('N')
                    .map(lambda x: ord(x))
                    .astype(np.int16)
                )

    df.drop(columns=['seq'], inplace=True)

    return df

# ----------------------------------------------------------
# Predict & save
def predict_and_save(features, model, genome, chrom_name, window_size, output_bed, strand='plus'):
    print("Predicting with model...")
    features = features[model.feature_names_in_]
    features['Predicted TE'] = model.predict(features)

    print(f"Writing BED to {output_bed}...")
    genome_len = len(genome)
    #strand_symbol = '+' if strand == 'plus' else '-'
    
    with open(output_bed, "w") as f:
        for pos, score in zip(features.index, features['Predicted TE']):
            if strand == 'minus':
                base = genome_len - pos #previously pos + 1
                start = base
                end = base + 1  #genome_len - (pos - window_size)
            else:
                start = pos - 1 #pos - window_size, previously pos -1
                end = pos  #previously pos
            #f.write(f"NC_000964.3\t{start}\t{end}\t{score:.4f}\t.\t{strand_symbol}\n")
            f.write(f"{chrom_name}\t{start}\t{end}\t{score:.4f}\n") #line for bedgraph


# ----------------------------------------------------------
def terminator_assignment(
    bedgraph,
    threshold,
    window_size_TE,
    chrom_name,
    term_bed=None, # name of .bed file
    strand='plus'
):
    """
    Identify predicted terminators using overlapping windows (stride=1),
    collapse contiguous above-threshold windows, and assign one site per region.

    Returns
    -------
    df_sites : pandas.DataFrame
        Index = genomic position of predicted terminator
        Column 'Total TE' = window-based total TE score
    """
    # --- import bedgraph ---
    features_TE = pd.read_csv(bedgraph, sep="\t", header=None)
    features_TE.columns = columns
    features_TE.sort_values(by='end', inplace=True)
    features_TE.set_index('end', inplace=True)
    
    # --- Extract TE values ---
    te_series = features_TE['Predicted TE']
    positions = te_series.index.to_numpy()
    te_values = te_series.to_numpy()

    n = len(te_values)
    te_start = min(positions)

    if n < window_size_TE:
        return pd.DataFrame(columns=['Total TE'])

    # --- Compute overlapping window Total TE (stride = 1) ---
    window_totals = []
    window_positions = []

    for i in range(te_start, n - window_size_TE + 1):
        row = te_values[i:i + window_size_TE]
        total_te = 1 - np.prod(1 - row)

        # Position of max TE within window
        max_offset = np.argmax(row)
        pos = positions[i + max_offset]

        window_totals.append(total_te)
        window_positions.append(pos)

    window_df = pd.DataFrame({
        'pos': window_positions,
        'Total TE': window_totals
    })

    # --- Apply threshold ---
    window_df = window_df[window_df['Total TE'] >= threshold]

    if window_df.empty:
        return pd.DataFrame(columns=['Total TE'])

    window_df = window_df.sort_values('pos').reset_index(drop=True)

    # --- Collapse contiguous windows ---
    collapsed_sites = []
    current_group = [window_df.iloc[0]]

    for i in range(1, len(window_df)):
        prev = window_df.iloc[i - 1]
        curr = window_df.iloc[i]

        # If positions are adjacent or same → same region
        if curr['pos'] <= prev['pos'] + 10:
            current_group.append(curr)
        else:
            # Finalize previous group
            group_df = pd.DataFrame(current_group)
            best_row = group_df.loc[group_df['Total TE'].idxmax()]
            collapsed_sites.append(best_row)
            current_group = [curr]

    # Final group
    group_df = pd.DataFrame(current_group)
    best_row = group_df.loc[group_df['Total TE'].idxmax()]
    collapsed_sites.append(best_row)

    df_sites = pd.DataFrame(collapsed_sites)
    df_sites = df_sites.set_index('pos')
    df_sites = df_sites.sort_index()

    # --- Optional BED output ---
    if term_bed is not None:
        print(f"Writing BED to {term_bed}...")
        with open(term_bed, "w") as f:
            for pos, score in zip(df_sites.index, df_sites['Total TE']):
                end = int(pos)
                start = end - 1 

                f.write(f"{chrom_name}\t{start}\t{end}\t{score:.6f}\n")
    
# ----------------------------------------------------------
# Usage
if __name__ == "__main__":
    import multiprocessing
    multiprocessing.set_start_method('spawn')
    
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--fasta', required=True)
    parser.add_argument('--chrom_name', required=True)
    parser.add_argument('--window_size', type=int, default=70)
    parser.add_argument('--downstream', type=int, default=0)
    parser.add_argument('--upstream', type=int, default=11)
    parser.add_argument('--step', type=int, default=1)
    parser.add_argument('--window_size_TE', type=int, default=4)
    parser.add_argument('--threshold', type=float, default=0.4)
    parser.add_argument('--n_jobs', type=int, default=12)
    parser.add_argument('--fold', action='store_true', help='Enable folding')
    parser.add_argument('--stem_length', action='store_true', help='Enable stem measurement')
    parser.add_argument('--model', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--output_TE', required=True)
    parser.add_argument('--strand', choices=['plus', 'minus'], default='plus')
    args = parser.parse_args()

    # Load genome
    genome = load_genome(args.fasta, chrom_name=args.chrom_name)
    if args.strand == 'minus':
        genome = genome.reverse_complement()

    # Load model
    import joblib
    model = joblib.load(args.model)

    # Run
    features = extract_features_from_genome(genome, 
                                            args.window_size, 
                                            args.step,
                                            args.downstream,
                                            args.upstream,
                                            n_jobs=args.n_jobs,
                                            fold=args.fold
                                           )
    
    predict_and_save(features, 
                     model, 
                     genome,
                     args.chrom_name,
                     args.window_size, 
                     args.output, 
                     strand=args.strand,
                     )
                                   
    columns = ['chrom_name', 'start', 'end', 'Predicted TE']                        

    terminator_assignment(args.output, 
                          args.threshold, 
                          args.window_size_TE, 
                          args.chrom_name,
                          args.output_TE, 
                          strand=args.strand
                          ) 

    print("Done!")