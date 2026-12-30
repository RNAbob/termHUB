import os
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from matplotlib.colors import Normalize

# position column used for each terminator family (as in your original code)
FAMILY_POS = {'bsu_1102': 3, 'bsu_462': 0, 'bsu_614': 0}


def align_sd(df, sd_df, id_map=None):
    """Re-index a site-level SD dataframe (indexed by library variant ID, e.g. 'IT_mut0')
    to match df's index (mut_type names).

    id_map : Series or dict mapping df's index (mut_type) -> variant ID in sd_df.
             If None, df's index is assumed to already use the same names as sd_df."""
    sd_df = sd_df.copy()
    sd_df.columns = [int(c) if str(c).lstrip('-').isdigit() else c for c in sd_df.columns]
    ids = df.index if id_map is None else pd.Index(pd.Series(id_map).reindex(df.index))
    found = ids.isin(sd_df.index)
    if not found.any():
        raise ValueError("No overlap between plot-dataframe names and SD-dataframe index. "
                         "Pass id_map (mut_type -> variant ID).")
    if (~found).any():
        print(f"Warning: {(~found).sum()} of {len(ids)} terminators have no SD entry "
              f"(no whisker drawn), e.g. {list(df.index[~found][:3])}")
    out = sd_df.reindex(ids)
    out.index = df.index
    return out


def _collect(df, sd_df, mask, label):
    """One row per terminator in `mask`: Group, TE (barcode mean at the family's
    position), SEM (SEM across barcodes for that same value)."""
    rows = []
    for fam, pos in FAMILY_POS.items():
        sub = df[mask & df.index.str.contains(fam)]
        if sd_df is not None:
            sds = sd_df.loc[sub.index, pos]      # site-level SEM, same position as TE
        else:
            sds = sub['TE_sem']                  # SEM of Total TE (see note below)
        rows += [{'Group': label, 'TE': te, 'SEM': sd}
                 for te, sd in zip(sub[pos], sds)]
    return rows


def group_terms(df, sd_df=None):
    mask = (df['-11'] == 'G') | (df['-10'] == 'C')
    rows = _collect(df, sd_df, mask, '-11G or -10C') + _collect(df, sd_df, ~mask, 'Neither')
    return pd.DataFrame(rows)


def group_terms_RU(df, sd_df=None):
    mask = (df['-2'].isin(['G', 'A'])) | (df['-1'] == 'U')
    rows = _collect(df, sd_df, mask, '-2R or -1U') + _collect(df, sd_df, ~mask, 'Neither')
    return pd.DataFrame(rows)


def swarmplot(mut_input, filename, mut_type='GC', sd_input=None, id_map=None,
              clip_lower_at_zero=True, marker_size=5):
    """
    mut_input : dataframe as in your example (barcode-averaged positions, TE_mean, TE_sd, ...)
    sd_input  : OPTIONAL dataframe of site-level SEM across barcodes (index = variant ID such as
                'IT_mut0', columns = positions). If None, 'TE_sem' (SEM of Total TE) is used.
    id_map    : Series/dict mapping mut_type (mut_input's index) -> variant ID in sd_input.
                Not needed if both dataframes already share the same names.
    """
    if sd_input is None:
        print("Note: no sd_input given, so whiskers use 'TE_sem' (SEM of Total TE). "
              "That matches the plotted y-values only if they are Total TE; for site-level "
              "values pass the site-level SEM dataframe as sd_input.")

    if sd_input is not None:
        if id_map is None and 'mut_name' in mut_input.columns:
            id_map = mut_input['mut_name']          # mut_type -> library variant ID
        sd_input = align_sd(mut_input, sd_input, id_map)

    data = (group_terms(mut_input, sd_input) if mut_type == 'GC'
            else group_terms_RU(mut_input, sd_input))
    data = data.dropna(subset=['TE']).reset_index(drop=True)
    groups = list(dict.fromkeys(data['Group']))          # order of appearance

    vmin, vmax = 0, 1 # data['TE'].max()
    norm = Normalize(vmin=vmin, vmax=vmax)

    if os.path.exists('paper.mplstyle'):
        plt.style.use('paper.mplstyle')

    # y-range is fixed up front (includes the whiskers) so the layout never changes later
    sem_all = data['SEM'].to_numpy(dtype=float)
    top = np.nanmax(data['TE'].to_numpy() + np.where(np.isfinite(sem_all), sem_all, 0))
    top = max(vmax, top)
    pad = 0.05 * top                                    # room so markers at TE ~ 0 clear the x-axis

    plt.figure()
    ax = sns.swarmplot(
        data=data, x='Group', y='TE', order=groups,
        hue='TE', hue_norm=norm, palette='Blues',
        size=marker_size, edgecolor='k', linewidth=0.2, legend=False,
    )
    for coll in ax.collections:
        coll.set_clip_on(False)

    sm = cm.ScalarMappable(cmap=cm.Blues, norm=norm)
    sm.set_array([])
    cbar = plt.colorbar(sm, ax=ax, pad=0.08)            # pad keeps the colorbar clear of the swarm
    cbar.set_label('TE')

    sns.despine()
    # fix the limits explicitly: errorbar() would otherwise re-autoscale x and clip the swarm edges
    ax.set_ylim(vmin - pad, top + pad)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ticks = [t for t in ax.get_yticks() if vmin - 1e-9 <= t <= top + 1e-9]
    ax.set_yticks(ticks)
    ax.spines['left'].set_bounds(ticks[0], ticks[-1])   # no axis line below TE = 0
    plt.xticks(rotation=45, ha='right')
    plt.xlabel('Motif')
    plt.ylabel('TE')
    plt.tight_layout()

    # ---- seaborn places swarm points at DRAW time (they depend on axes size, limits and dpi),
    # so the layout must be final before the x positions are read. Draw once, read the jittered
    # positions, then freeze them (remove the draw-time repositioning) so the whiskers and the
    # markers cannot drift apart when the figure is redrawn for show/savefig.
    fig = ax.figure
    fig.canvas.draw()

    # ---- SEM whiskers: match each data point to its jittered x position ----
    for coll in list(ax.collections):
        off = np.asarray(coll.get_offsets())
        if len(off) == 0:
            continue
        gi = int(round(np.median(off[:, 0])))             # category index of this collection
        g = data[data['Group'] == groups[gi]]
        te, sd = g['TE'].to_numpy(), g['SEM'].to_numpy()
        assert len(te) == len(off), "point count mismatch between data and swarm"
        if np.allclose(off[:, 1], te):                    # points kept in data order
            x = off[:, 0].copy()
        else:                                             # swarm only moves x, so y identifies points
            o_pt, o_sw = np.argsort(te, kind='stable'), np.argsort(off[:, 1], kind='stable')
            assert np.allclose(te[o_pt], off[o_sw, 1]), "could not match swarm points to data"
            x = np.empty(len(te))
            x[o_pt] = off[o_sw, 0]

        if 'draw' in coll.__dict__:                       # freeze: drop seaborn's draw-time repositioning
            del coll.draw

        ok = np.isfinite(sd)
        lower = np.minimum(sd, te) if clip_lower_at_zero else sd   # TE can't go below 0
        ax.errorbar(x[ok], te[ok], yerr=[lower[ok], sd[ok]], fmt='none',
                    ecolor='k', elinewidth=0.6, capsize=1.5, capthick=0.6, zorder=3)

    plt.savefig(filename + '.pdf', format='pdf', bbox_inches='tight')
    plt.show()
    plt.close()
