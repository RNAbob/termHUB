import pandas as pd

# position column used for each terminator family
FAMILY_POS = {'bsu_1102': 3, 'bsu_462': 0, 'bsu_614': 0}


def _collect(df, mask, label):
    """Select rows in `mask` for each family and keep identifying information."""
    parts = []
    for fam, pos in FAMILY_POS.items():
        sub = df[mask & df.index.str.contains(fam)]
        parts.append(pd.DataFrame({
            'Group': label,
            'TE': sub[pos].to_numpy(),               # value at this family's position
            'mut_type': sub.index.to_numpy(),        # e.g. bsu_614_GC-RU_AA-AT
            'mut_name': sub['mut_name'].to_numpy(),  # e.g. IT_mut3637
            'family': fam,
            'pos': pos,
        }))
    return pd.concat(parts, ignore_index=True)


def group_terms(df):
    # motif identity: -11G and -10C, and -2 G/A and -1U
    motif = ((df['-11'] == 'G') & (df['-10'] == 'C')) & \
            ((df['-2'].isin(['G', 'A'])) & (df['-1'] == 'U'))

    # no identity at any of the four positions
    none = ~(df['-11'] == 'G') & ~(df['-10'] == 'C') & \
           ~(df['-2'].isin(['G', 'A'])) & ~(df['-1'] == 'U')

    return pd.concat([_collect(df, motif, 'Motif'),
                      _collect(df, none, 'No Motif Identity')], ignore_index=True)


# TEdf = group_terms(GCRU_TE)
# SD lookup from the site-level SD dataframe (index = variant ID such as 'IT_mut0'):
# TEdf['SD'] = [site_sd.loc[n, p] for n, p in zip(TEdf['mut_name'], TEdf['pos'])]
