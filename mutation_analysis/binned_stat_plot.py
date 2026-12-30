import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats


def _weighted_median(vals, W):
    """Median of vals under integer weights W (n_boot x n_units); averages the two middle values
    for an even total, like np.median."""
    o = np.argsort(vals, kind='stable')
    cs = np.cumsum(W[:, o], axis=1, dtype=np.float64)
    tot = cs[:, -1]
    half = (tot / 2)[:, None]
    lo, hi = (cs >= half).argmax(axis=1), (cs > half).argmax(axis=1)
    out = (vals[o][lo] + vals[o][hi]) / 2
    out[tot == 0] = np.nan
    return out


def binned_stat_plot(df, stat='cv', summary='median', te_col='TE_mean', sd_col='SD', cv_col='CV',
                     n_bins=10, min_units_per_bin=5, log_x=False, xmin=1e-3, n_boot=1000, seed=0,
                     n_rep=2, correct_median=False, ax=None, show_counts=True, save_prefix=None):
    """Bin units by mean TE and plot the per-bin median (or pooled) CV or SD.

    df : DataFrame indexed by (variant, position) with columns for mean TE, SD and CV (precomputed).
    stat : 'cv' (uses cv_col), 'sd' (uses sd_col) or 'cv_readthrough' (SD / (1 - mean TE)).
    summary : 'median' of the per-unit values, or 'pooled' (sqrt of mean variance; for CVs divided by
              the bin's mean TE / readthrough).
    Bands: 95% bootstrap over VARIANTS (index level 0), so sites from one variant stay together.
    n_rep : replicates behind each SD (2 here). correct_median : divide the median SD / CV by the
            expected median(s)/sigma for n_rep (0.6745 when n_rep = 2). See the note below.
    """
    assert stat in ('cv', 'sd', 'cv_readthrough') and summary in ('median', 'pooled')
    d = df[[te_col, sd_col, cv_col]].replace([np.inf, -np.inf], np.nan).dropna(subset=[te_col, sd_col])
    if log_x:
        print(f"log axis: {int((d[te_col] < xmin).sum())} units with mean TE < {xmin} left out")
        d = d[d[te_col] >= xmin]
    te, sd = d[te_col].to_numpy(), d[sd_col].to_numpy()
    with np.errstate(invalid='ignore', divide='ignore'):
        vals = {'cv': d[cv_col].to_numpy(),
                'sd': sd,
                'cv_readthrough': np.where(te < 1, sd / (1 - te), np.nan)}[stat]
    codes = pd.factorize(np.asarray(d.index.get_level_values(0)))[0]

    edges = np.geomspace(xmin, 1, n_bins + 1) if log_x else np.linspace(0, 1, n_bins + 1)
    which = np.clip(np.digitize(te, edges) - 1, 0, n_bins - 1)
    cnt = np.bincount(which, minlength=n_bins)
    nvar = np.array([len(np.unique(codes[which == b])) for b in range(n_bins)])
    keep = cnt >= min_units_per_bin

    rng = np.random.default_rng(seed)
    V = codes.max() + 1
    W = np.vstack([np.bincount(rng.integers(0, V, V), minlength=V) for _ in range(n_boot)])[:, codes]

    def per_bin(w):
        """Summary per bin for weights w of shape (n_units,) or (n_boot, n_units)."""
        w2 = np.atleast_2d(w).astype(float)
        out = np.full((w2.shape[0], n_bins), np.nan)
        for b in range(n_bins):
            idx = np.flatnonzero(which == b)
            if len(idx) == 0:
                continue
            wb = w2[:, idx]
            if summary == 'median':
                ok = np.isfinite(vals[idx])
                if ok.any():
                    out[:, b] = _weighted_median(vals[idx][ok], wb[:, ok])
            else:
                den = wb.sum(axis=1)
                with np.errstate(invalid='ignore', divide='ignore'):
                    psd = np.sqrt((wb * sd[idx] ** 2).sum(axis=1) / den)
                    if stat == 'sd':
                        out[:, b] = psd
                    else:
                        mt = (wb * te[idx]).sum(axis=1) / den
                        out[:, b] = psd / (mt if stat == 'cv' else 1 - mt)
        return out if np.ndim(w) > 1 else out[0]

    obs = per_bin(np.ones(len(te)))
    lo, hi = np.nanpercentile(per_bin(W), [2.5, 97.5], axis=0)
    factor = 1.0
    if correct_median and summary == 'median':
        factor = np.sqrt(stats.chi2.median(n_rep - 1) / (n_rep - 1))
        obs, lo, hi = obs / factor, lo / factor, hi / factor
    bin_m = np.array([te[which == b].mean() if cnt[b] else np.nan for b in range(n_bins)])

    name = {'cv': 'CV', 'sd': 'SD', 'cv_readthrough': 'CV of readthrough'}[stat]
    table = pd.DataFrame({'bin_mean_TE': bin_m, 'n_units': cnt, 'n_variants': nvar,
                          f'{summary}_{stat}': obs, 'ci_lo': lo, 'ci_hi': hi, 'drawn': keep})
    if summary == 'median':
        print(f"Expected median(s)/sigma for {n_rep} replicates = "
              f"{np.sqrt(stats.chi2.median(n_rep - 1) / (n_rep - 1)):.3f} "
              f"({'correction applied' if correct_median else 'not applied'}).")
    if save_prefix:
        table.to_csv(f'{save_prefix}_bins_{stat}_{summary}.csv', index=False)

    if ax is None:
        fig, ax = plt.subplots(figsize=(3.8, 3.3))
    show = np.isfinite(vals) & (vals > 0 if stat != 'sd' else True) & \
           ((te > 0.01) if stat == 'cv' else ((te < 0.99) if stat == 'cv_readthrough' else True))
    ax.scatter(te[show], vals[show], s=4, color='0.7', alpha=0.45, linewidths=0, zorder=1)
    ax.fill_between(bin_m[keep], lo[keep], hi[keep], color='k', alpha=0.15, lw=0, zorder=2)
    ax.plot(bin_m[keep], obs[keep], 'o-', color='k', ms=4, lw=1, zorder=3)
    ax.set(xlabel='Mean TE', ylabel=f'{summary.capitalize()} {name}' +
           (' (TE units)' if stat == 'sd' else ''))
    if stat != 'sd':
        ax.set_yscale('log')
    else:
        ax.set_ylim(0, None)
    if log_x:
        ax.set_xscale('log'); ax.set_xlim(xmin, 1)
    else:
        ax.set_xlim(0, 1)
    ax.spines[['top', 'right']].set_visible(False)

    if show_counts:                                   # sites per bin, light bars = bin too sparse to draw
        strip = ax.inset_axes([0, 1.02, 1, 0.13], sharex=ax)
        ctr = np.sqrt(edges[:-1] * edges[1:]) if log_x else (edges[:-1] + edges[1:]) / 2
        wid = (edges[1:] - edges[:-1]) * 0.85
        strip.bar(ctr, cnt, width=wid, color=np.where(keep, '0.45', '0.8'))
        for c, k_ in zip(ctr, cnt):
            strip.text(c, k_, str(k_), ha='center', va='bottom', fontsize=5.5)
        strip.set_ylim(0, max(cnt.max(), 1) * 1.6)
        strip.set_axis_off()
        strip.text(-0.02, 0.3, 'sites\nper bin', transform=strip.transAxes, ha='right',
                   va='center', fontsize=6)
    return ax, table


# usage:
#   fig, ax = plt.subplots(figsize=(3.8, 3.3))
#   ax, tab = binned_stat_plot(df, stat='cv', summary='median', ax=ax)       # median CV
#   ax, tab = binned_stat_plot(df, stat='sd', summary='median')              # switch to SD
#   ax, tab = binned_stat_plot(df, stat='cv', summary='pooled')              # pooled alternative
#   fig.savefig('binned_cv.pdf', bbox_inches='tight')
