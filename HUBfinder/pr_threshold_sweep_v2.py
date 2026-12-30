#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Feb 26 10:54:00 2026

@author: robertbattaglia
"""

import pandas as pd
import numpy as np
import subprocess
import os
from numpy.lib.stride_tricks import sliding_window_view

# ----------------------------------------------------------
def nms_collapse(window_df, min_dist=10):
    """
    Greedy non-maximum suppression. window_df must be sorted by 'end'.
    Repeatedly keeps the highest-scoring window and suppresses all windows
    within +/- min_dist nt of it. Unlike chaining, a group can never grow
    beyond 2*min_dist+1 nt, regardless of how many windows pass threshold.
    """
    pos = window_df['end'].to_numpy()
    score = window_df['Total TE'].to_numpy()
    suppressed = np.zeros(len(pos), dtype=bool)
    keep = []
    for idx in np.argsort(-score, kind='stable'):
        if suppressed[idx]:
            continue
        keep.append(idx)
        lo = np.searchsorted(pos, pos[idx] - min_dist, side='left')
        hi = np.searchsorted(pos, pos[idx] + min_dist, side='right')
        suppressed[lo:hi] = True
    return window_df.iloc[sorted(keep)]


# ----------------------------------------------------------
def terminator_assignment(
    chrom_name,
    features_TE,
    threshold,
    window_size_TE,
    min_dist=10
):
    """
    Identify predicted terminators using overlapping windows (stride=1),
    then collapse above-threshold windows by greedy non-maximum suppression
    (one site per +/- min_dist nt neighborhood).

    Returns
    -------
    df_sites : pandas.DataFrame
        Index = row index of retained window
        Columns: chrom_name, start, end (position of predicted terminator),
        'Total TE' = window-based total TE score
    """
    # --- Extract TE values ---
    te_series = features_TE['Predicted TE']
    positions = te_series.index.to_numpy()
    te_values = te_series.to_numpy()

    n = len(te_values)

    if n < window_size_TE:
        return pd.DataFrame(columns=['Total TE'])

    # --- Compute overlapping window Total TE (stride = 1), vectorized ---
    # Assumes positions are contiguous and sorted ascending.
    rows = sliding_window_view(te_values, window_size_TE)
    window_totals = 1 - np.prod(1 - rows, axis=1)
    # Position of max TE within each window
    window_positions = positions[np.arange(len(rows)) + rows.argmax(axis=1)]

    window_df = pd.DataFrame({
        'chrom_name': chrom_name,
        'start': window_positions - 1,
        'end': window_positions,
        'Total TE': window_totals
    })

    # --- Apply threshold ---
    window_df = window_df[window_df['Total TE'] >= threshold]

    if window_df.empty:
        return pd.DataFrame(columns=['Total TE'])

    window_df = window_df.sort_values('end').reset_index(drop=True)

    # --- Collapse via non-maximum suppression ---
    df_sites = nms_collapse(window_df, min_dist=min_dist)

    return df_sites.sort_values('end')


# ----------------------------------------------------------
def compute_tp_fp_fn(pred_positions, peak_positions, tolerance=10):
    """
    pred_positions : sorted 1D numpy array
    peak_positions : sorted 1D numpy array
    tolerance : int (e.g., 10)

    Returns: TP, FP, FN
    """

    i = 0  # index for predictions
    j = 0  # index for peaks

    tp = 0

    while i < len(pred_positions) and j < len(peak_positions):

        pred = pred_positions[i]
        peak = peak_positions[j]

        distance = pred - peak

        if abs(distance) <= tolerance:
            # Match found
            tp += 1
            i += 1
            j += 1

        elif pred < peak - tolerance:
            # Prediction too far left → false positive
            i += 1

        else:
            # Peak too far left → false negative
            j += 1

    fp = len(pred_positions) - tp
    fn = len(peak_positions) - tp

    return tp, fp, fn
# ----------------------------------------------------------
def threshold_sweep(plus_TE, minus_TE, thresh_regions, window_size_TE, tp_bed, csv_name):
    print("Entered threshold_sweep", flush=True)
    # input TE bedgraph
    columns = ['chrom_name', 'start', 'end', 'Predicted TE']
    plus = pd.read_csv(plus_TE, sep="\t", header=None)
    plus.columns = columns
    plus_TE_pos = plus.drop(columns=['chrom_name', 'start']).set_index('end')
    minus = pd.read_csv(minus_TE, sep="\t", header=None)
    minus.columns = columns
    minus_TE_pos = minus.drop(columns=['chrom_name', 'start']).set_index('end')

    # input true positives
    # U-tract adjacent peaks
    columns = ['chrom_name', 'start', 'end', 'TE', 'col_5', 'strand']
    peaks = pd.read_csv(tp_bed, sep="\t", header=None)
    peaks.columns = columns
    F_peaks = peaks[peaks['strand'] == '+']['end'].to_numpy()
    R_peaks = peaks[peaks['strand'] == '-']['end'].to_numpy()

    # set chrom_name
    chrom_name = peaks.iloc[0]['chrom_name']

    # set up sweep
    thresholds = np.linspace(0.01, 0.9, 100)
    record = []
    for t in thresholds:
        print("Starting threshold", t, flush=True)
        temp_a = "temp_a.bed"
        temp_out = "temp_out.bed"
        
        # call terminators at threshold t
        preds_plus = terminator_assignment(chrom_name, plus_TE_pos, t, window_size_TE)
        preds_plus['col_5'] = ['.'] * len(preds_plus)
        preds_plus['strand'] = ['+'] * len(preds_plus)
        preds_minus = terminator_assignment(chrom_name, minus_TE_pos, t, window_size_TE)
        preds_minus['col_5'] = ['.'] * len(preds_minus)
        preds_minus['strand'] = ['-'] * len(preds_minus)
        preds_combo = pd.concat([preds_plus, preds_minus]).sort_values('end')

        preds_combo.to_csv(temp_a, sep="\t", header=False, index=False)
        print("About to run bedtools", flush=True)
        # map predictions to regions above peak call threshold
        subprocess.run([
            "bedtools", "map",
            "-a", thresh_regions,
            "-b", temp_a,
            "-c", "1,3",
            "-o", "count,collapse",
            "-s"
        ], stdout=open(temp_out, "w"), check=True)
        print("Finished bedtools", flush=True)
        # import and parse count .bed
        columns = ['chrom_name', 
           'start', 
           'end', 
           'col_4', 
           'TE', 
           'strand', 
           'count', 
           'pos'
          ]
        preds = pd.read_csv(temp_out, sep='\t', header=None)
        preds.columns = columns
        preds.drop(columns=['col_4'], inplace=True)
        preds = preds[preds['count'] > 0]
        preds['pos'] = preds['pos'].apply(lambda x: tuple(map(int, x.split(","))))
        preds_record = []
        for pos, strand in zip(preds['pos'], preds['strand']):
            for i in range(len(pos)):
                preds_record.append((pos[i], strand))
        preds_full = pd.DataFrame(data=[r[1] for r in preds_record],
                                  index=[r[0] for r in preds_record]
                                 ) 
        preds_full.columns = ['strand']
        preds_plus = preds_full[preds_full['strand']=='+'].index.to_numpy()
        preds_minus = preds_full[preds_full['strand']=='-'].index.to_numpy()

        preds_plus = np.sort(preds_plus)
        preds_minus = np.sort(preds_minus)
        F_peaks = np.sort(F_peaks)
        R_peaks = np.sort(R_peaks)

        os.remove(temp_a)
        os.remove(temp_out)

        # find true positives, false positives, and false negatives
        stats_plus = compute_tp_fp_fn(preds_plus, F_peaks, tolerance=10)
        stats_minus = compute_tp_fp_fn(preds_minus, R_peaks, tolerance=10)
        stats_total = tuple(x + y for x, y in zip(stats_plus, stats_minus))
        stats_total = (t,) + stats_total
    
        record.append(stats_total)
        
        print(f"PR calculated at threshold {t}...")

    # Compute precision / recall
    
    df = pd.DataFrame(record, columns=['threshold', 'TP', 'FP', 'FN']).set_index('threshold')
    df['precision'] = df['TP'] / (df['TP'] + df['FP'])
    df['recall'] = df['TP'] / (df['TP'] + df['FN'])
    df['F1'] = (2 * df['precision'] * df['recall']) / (df['precision'] + df['recall'])

    # output file
    df.to_csv(csv_name + '.csv')
# ----------------------------------------------------------
# Usage
if __name__ == "__main__":
    
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--plus_TE', required=True)
    parser.add_argument('--minus_TE', required=True)
    parser.add_argument('--thresh_regions', required=True)
    parser.add_argument('--tp_bed', required=True)
    parser.add_argument('--window_size_TE', type=int, default=4)
    parser.add_argument('--csv_name', required=True)
    args = parser.parse_args()

# run sweep
threshold_sweep(args.plus_TE, 
                args.minus_TE,
                args.thresh_regions,
                args.window_size_TE, 
                args.tp_bed, 
                args.csv_name
               )
print("Done!")