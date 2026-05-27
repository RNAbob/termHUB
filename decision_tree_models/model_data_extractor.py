#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Aug 28 16:13:46 2025

@author: robertbattaglia
"""

import pandas as pd
import numpy as np
import re
import RNA
from multiprocessing import Pool
from itertools import chain

# ----------------------------------------------------------
# Precompiled regexes (performance-critical)
SINGLE_STEM_RE = re.compile(r"\(+[^()]*\)+")
OUTER_STEM_RE  = re.compile(r"\(+.*\)+")
LOOP_RE        = re.compile(r"\(+(\.+)\)+")
DOT_RUN_RE     = re.compile(r"\.{1,}")

# ----------------------------------------------------------
# Load terminator sequences
def load_sequences(csv):
    # Collect all sequences into a list
    df = pd.read_csv(csv, index_col=1)
    
    sequence_tuples = list(zip(df.index.to_list(),
                               df['position'].to_list(),
                               df['sequence'].to_list(),
                               df['full sequence'].to_list(),
                               df['TE'].to_list()
                               ))
    

    return sequence_tuples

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
        fold_len = len(fold)
        ibase5p = fold_len - fold.find('(')
        ibase3p = fold_len - fold.rfind(')')
        hybrid_seq = seq[(len(seq) - ibase5p) - 10:len(seq)]
        hybrid_fc = RNA.fold_compound(hybrid_seq)
        bpcount, foldnc = hybridfold(hybrid_fc)
        foldnc_len = len(foldnc)
        hbase5p = foldnc_len - foldnc.find('(')
        hbase3p = foldnc_len - foldnc.rfind(')')

        # ensure bpcount reflects growth of the same hairpin structure
        up_diff = hbase5p - ibase5p
        down_diff = ibase3p - hbase3p

        if up_diff == down_diff:
            stem_growth = bpcount
        else:
            stem_growth = 0
        
        return (
            fold,
            foldnc,
            df.loc[best_idx, 'mfe'],
            stem_growth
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
# Calculate base-pairing probability ratios for RNA terminators to assess
# anti-terminator structure formation propensity.
def identify_terminator_stem(structure: str):
    """
    Identify the terminator stem region.
    
    Args:
        structure: constrained stem structure
        term_start: Start position of terminator (0-indexed)
        term_end: End position of terminator (0-indexed)
    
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
    
    return stem_5p, stem_3p # the output here are lists of positions relative to termination site of 5p and 3p halves of stem
    # so for an output of [9, 10, 11, 12], [4, 3, 2, 1], the top of the stem is at -9 and -4 of the termination site


def calculate_terminator_pairing_ratio(
    full_sequence: str,
    structure: str
):
    """
    Calculate base-pairing probability ratio for a terminator.
    
    Args:
        sequence: Full RNA sequence including upstream region and terminator
        term_start: Start position of terminator in sequence (0-indexed)
        term_end: End position of terminator in sequence (0-indexed)
        upstream_window: Number of nucleotides upstream to consider
    
    Returns:
        Dictionary with statistics including the pairing ratio score
    """
    # Define barcode window
    barcode_window = list(range(44,54))
    
    # Get terminator stem positions
    stem_5p, stem_3p = identify_terminator_stem(structure)

    # Adjust terminator stem positions relative to analysis window
    stem_5p = [len(full_sequence) - i for i in stem_5p]
    stem_3p = [len(full_sequence) - i for i in stem_3p]

    if not stem_5p:
        return 0.0, 0.0, 0.0, 0.0, ""
    
    adjusted_term_start = (min(stem_5p) + 1) - 3
    start_0 = adjusted_term_start - 1
    stem_3p_start = min(stem_3p)
    stem_5p_end = max(stem_5p) + 1
    stem_5p_end_0 = stem_5p_end - 1
    loop_sequence = full_sequence[stem_5p_end:stem_3p_start]
    half_stem_sequence = full_sequence[:stem_5p_end]
    
    # Calculate partition function and base-pairing probabilities
    # equilibrium
    fc = RNA.fold_compound(full_sequence)
    fc.pf()  # Calculate partition function
    # co-transcription fold
    fc2 = RNA.fold_compound(half_stem_sequence)
    fc2.pf()
    
    # Get base-pairing probability matrix
    bpp_matrix = fc.bpp()
    bpp_matrix_2 = fc2.bpp()
    
    # Calculate probability of terminator stem forming
    # equilibrium structure
    terminator_prob = 0.0
    for i, j in zip(stem_5p, stem_3p):
        # ViennaRNA uses 1-indexed positions in bpp
        terminator_prob += bpp_matrix[i + 1][j + 1]
    
    if stem_5p:
        terminator_prob /= len(stem_5p)  # Average probability
    
    # Calculate probability of alternative pairings with 5p-stem
    # (terminator nucleotides paired with upstream sequences)
    # co-transcriptional fold
    alternative_prob = 0.0
    count = 0
    
    for pos in stem_5p:
        # Check pairing with upstream positions
        for upstream_pos in range(adjusted_term_start):
            if upstream_pos < pos:
                alternative_prob += bpp_matrix_2[upstream_pos + 1][pos + 1]
                count += 1
    
    if count > 0:
        alternative_prob /= count

    # Calculate probability of barcode pairing
    # (barcode nucleotides paired with stem sequences)
    barcode_prob = 0.0
    count = 0
    
    for pos in stem_5p:
        # Check pairing with upstream positions
        for bc_pos in barcode_window:
            if bc_pos < pos:
                barcode_prob += bpp_matrix_2[bc_pos + 1][pos + 1]
                count += 1
    
    if count > 0:
        barcode_prob /= count
    
    
    return terminator_prob, alternative_prob, barcode_prob, (start_0 ,stem_5p_end_0), loop_sequence
# ----------------------------------------------------------
# One-hot encoding helper functions
def seq_to_columns(seq):
    return list(seq)

def seq_to_columns_upstream(seq):
    trim_seq = seq[-5:-1]
    return list(trim_seq)

def struc_to_columns(struc):
    trim_struc = struc[-15:-10]
    return list(trim_struc)

# ----------------------------------------------------------
# Main batch feature extraction
# Define worker function to accept tuple
def extract_features_for_window(args):
    ID, pos, fold_seq, seq, full_seq, TE = args
    fold, foldnc, mfe, foldg = foldsinglestem(fold_seq)
    terminator_prob, alternative_prob, barcode_prob, stem_tuple, loop_seq = \
        calculate_terminator_pairing_ratio(full_seq, fold)
    return {
        'ID': ID,
        'position': pos,
        'TE': TE,
        'fold seq': fold_seq,
        'seq': seq,
        'Secondary Structure': fold,
        'No Constraint Structure': foldnc,
        'Full dG': mfe,
        'Stem Growth': foldg,
        'terminator_prob': terminator_prob,
        'alternative_prob': alternative_prob,
        'barcode_prob': barcode_prob,
        'stem_boundaries': stem_tuple,
        'loop_sequence': loop_seq
    }
    
def extract_features_from_sequences(sequence_tuples, window_size, encode_window_size, n_jobs=4, 
                                    no_down=False, stem_length=False, stem_base_seq=False):
    # Prepare all windows & positions
    fold_windows = [seq[2][(len(seq[2])-19) - window_size:-19] for seq in sequence_tuples]
    if no_down:
        windows = [seq[2][:-19][-(encode_window_size):] for seq in sequence_tuples]
    else:
        windows = [seq[2][-(encode_window_size):] for seq in sequence_tuples]
    full_sequence = [seq[3] for seq in sequence_tuples]
    TE_list = [seq[4] for seq in sequence_tuples]
    pos_list = [seq[1] for seq in sequence_tuples]
    ID_list = [seq[0] for seq in sequence_tuples]
    
    print(f"Prepared {len(windows)} windows for folding")

    # Make list of (seq, idx) tuples
    window_tuples = list(zip(ID_list, pos_list, fold_windows, windows, full_sequence, TE_list))
    
    # Parallel fold
    print(f"Folding {len(windows)} windows on {n_jobs} cores...")
    chunksize = max(500, len(window_tuples) // (n_jobs * 8))
    with Pool(processes=n_jobs) as pool:
        fold_results = pool.map(extract_features_for_window, window_tuples, chunksize=chunksize)

    # Build dataframe
    df = pd.DataFrame(fold_results)

    # Add stem base sequences
    def continuous_stem_length(row):
        struc = row['Secondary Structure']
        # skip if struc is not valid
        if not isinstance(struc, str) or ')' not in struc:
            return 0
        stem_base_seq = struc[:-10]
        stem_base = len(struc) - 11
        if stem_base_seq[-1]==')':
            stem_gap = struc[:-(len(struc) - (stem_base + 1))].rfind('.')
            stem_length = stem_base - stem_gap
        else:
            return 0
        #if stem_length >= 5:
            #return True
        #else:
            #return False
        
        return stem_length
    
    def full_stem_length(row):
        struc = row['Secondary Structure']
        # skip if struc is not valid
        if not isinstance(struc, str) or ')' not in struc:
            return 0
        stem_base_seq = struc[:-10]
        if stem_base_seq[-1]==')':
            m = re.search(r"\(+.*\)+", struc)
            stem_length = m.group().count(')')
        else:
            return 0
        
        return stem_length
        
    
    if stem_length:
        df['continuous stem length'] = df.apply(continuous_stem_length, axis=1)
        df['stem length'] = df.apply(full_stem_length, axis=1)
        
    # Add stem base sequences
    def compute_stem_base_seq(row):
        struc = row['Secondary Structure']
        
        # skip if struc is not valid
        if not isinstance(struc, str) or '(' not in struc:
            return ''
        base_coord = -(len(struc) - struc.find('(')) #row.name = index
        seq = row['fold seq']
        
        # Make sure index is in bounds
        #start = max(len(seq) + (base_coord - 3), 0)
        start = len(seq) + (base_coord - 3)
        end = len(seq) + (base_coord + 1)
        
        return seq[start:end]
     
    if stem_base_seq:
        df['stem base seq'] = df.apply(compute_stem_base_seq, axis=1)
        df[['stem_-3', 'stem_-2', 'stem_-1', 'stem_1']] = \
            df['stem base seq'].apply(seq_to_columns).apply(pd.Series, dtype='object')

    if no_down:
        columns = list(range(-(encode_window_size),0))
    else:
        columns = list(chain(range(-(encode_window_size-20)-1,0), range(1,20)))

    # Split sequences to columns
    df[columns] = \
        df['seq'].apply(seq_to_columns).apply(pd.Series, dtype='object')
        
    # make an info df to concat to encoded df later
    info_df = df[['ID', 
                  'position', 
                  'seq', 
                  'Secondary Structure', 
                  'No Constraint Structure',
                  'stem_boundaries',
                  'loop_sequence'
                  ]]
    
    # Drop non-feature columns not needed for the model
    df = df.drop(columns=['fold seq', 
                          'stem base seq',
                          'ID',
                          'position',
                          'seq',
                          'Secondary Structure',
                          'No Constraint Structure',
                          'stem_boundaries', 
                          'loop_sequence'
                          ])
    
    # One-hot encode
    columns_to_encode = (columns
                         + ['stem_-3', 'stem_-2', 'stem_-1', 'stem_1']
                         )
    
    df_encoded = pd.get_dummies(
        df,
        columns=columns_to_encode
    ).astype(float)
    
    df_encoded_info = pd.concat([info_df, df_encoded], axis=1)

    return df_encoded_info

# ----------------------------------------------------------
# Export csv
def export_csv(features, output_csv):
    features.to_csv(output_csv)

# ----------------------------------------------------------
# Usage
if __name__ == "__main__":
    import multiprocessing
    multiprocessing.set_start_method('fork')
    
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--csv', required=True)
    parser.add_argument('--window-size', type=int, default=55)
    parser.add_argument('--encode_window_size', type=int, default=60)
    parser.add_argument('--n-jobs', type=int, default=8)
    parser.add_argument('--no_down', action='store_true', help='trim downstream sequence')
    parser.add_argument('--stem_length', action='store_true', help='Enable stem measurement')
    parser.add_argument('--stem_base_seq', action='store_true', help='record upstream stem base seq')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()

    # Load genome
    sequence_tuples = load_sequences(args.csv)
    print(f"Loaded {len(sequence_tuples)} sequences from FASTA")

    # Run
    features = extract_features_from_sequences(sequence_tuples, 
                                               args.window_size,
                                               args.encode_window_size,
                                               n_jobs=args.n_jobs,
                                               no_down=args.no_down,
                                               stem_length=args.stem_length,
                                               stem_base_seq=args.stem_base_seq
                                              )
    export_csv(features, args.output)

    print("Done!")