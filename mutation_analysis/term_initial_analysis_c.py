#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jul 29 09:11:06 2025

@author: robertbattaglia
"""

import pandas as pd
import numpy as np
from itertools import chain
import statistics as stat

def libnormcluster(wig, anchor, output, correction=True, term_idx=206):    
    
    #get data from wig-like file
    df = pd.read_csv(
        wig,
        comment='#',
        sep='\s+',
        header=None,
        names=['term','position', 'value']
        )
    df = df[['term', 'position', 'value']].set_index('term')
    term_list=list(set(df.index))
    term_list.sort()
    
    #build array of values -9 and +9 of anchor site
    records = []
    for i in term_list:
        sub_df = df.loc[i].set_index('position')
        total = sub_df['value'].tolist()
        termval = sub_df.loc[list(range(anchor-9, len(sub_df)+1)), 'value'].tolist()
        termreg = termval[0:19]
        
        #different types of arrays
        if sum(termval) > 0:
            #percent reads at each postition
            if output == 'percent':
                percentages = [val / sum(total) for val in termreg]
                records.append((i, percentages))
            
            #Total TE contribution at each postition
            if output == 'contribution' and sum(termreg) > 0:
                contributions = [val / sum(termreg) for val in termreg]
                records.append((i, contributions))
                
            #site-specific TE    
            elif output == 'TE':
                cumsum = np.cumsum(termval[::-1])[::-1][0:19]
                if correction:
                    t = 0.88
                    D = sum(termval[(term_idx - (anchor - 9)):])    # observed reads at the strong terminator
                    hidden = D * (1 - t) / t
                    cumsum = cumsum + hidden
                denom = np.where(cumsum == 0, 1, cumsum)
                TE_list = list(termreg / denom)
                records.append((i, TE_list))
                
            #normalized reads (fraction of max value)
            elif output=='reads':
                norm_reads = [val / max(termval) for val in termval]
                records.append((i, norm_reads))
                
            #not normalized
            elif output=='rawreads':
                reads = [val for val in termval]
                records.append((i, reads))
        else:
            pass
        
    #make dataframe
    Sumdf=pd.DataFrame(data=[r[1] for r in records],
                       index=[r[0] for r in records]
                       )

    if output=='reads' or output=='rawreads':
        return Sumdf
    else:
        Sumdf.columns = [-9, -8, -7, -6, -5, -4, -3, -2, -1, 
                         0, 1, 2, 3, 4, 5, 6, 7, 8, 9
                         ]
        return Sumdf
    
def libstatcalc(wig, anchor, anchor2, correction=True):

    #get data from wig-like file
    df = pd.read_csv(
        wig,
        comment='#',
        sep='\s+',
        header=None,
        names=['term','position', 'value']
        )
    df = df[['term', 'position', 'value']].set_index('term')
    term_list=list(set(df.index))
    term_list.sort()
    
    #build dataframe of terminator stats
    d = {'ID':[], 'StdDev':[], 'mean':[], 'median':[], 'mode':[], 'Total TE':[]}
    for i in term_list:
        sub_df = df.loc[i].set_index('position')
        total = sub_df['value'].tolist()
        termval = sub_df.loc[range(anchor - 9, anchor + 10), 'value'].tolist()
        if sum(total) > 50:
            dh = list(chain.from_iterable(
                [v] * int(c) for v, c in zip(range(-9, 10), termval) if int(c) > 0
                ))
            d['ID'].append(i)
            if sum(termval) == 0:
                d['StdDev'].append(np.nan)
                d['mode'].append(0)
                d['mean'].append(np.nan)
                d['median'].append(np.nan)
            else:
                d['mode'].append(stat.mode(dh))
                d['StdDev'].append(np.std(dh))
                d['mean'].append(np.mean(dh))
                d['median'].append(np.median(dh))
       
    #calculate total TE for each terminator
            termval = sub_df.loc[range(anchor2 - 5, anchor2 + 5), 'value'].tolist()
            if correction:
                D = sum(termval)
                t = .88
                hidden = D * (1 - t) / t
                total_term = D + hidden
            else:
                total_term = sum(termval)
            total_TE = 1 - total_term / sum(total)
            d['Total TE'].append(total_TE)
            
        else:
            pass

    statdf = pd.DataFrame(data=d)
    statdf['Peak'] = statdf['mode'] + anchor
    return statdf
