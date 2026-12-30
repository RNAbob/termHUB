import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats


def _boot_median(vals, which, W, n_bins):
    """Bootstrap distribution of the per-bin MEDIAN. W[i, j] = how many times unit j's variant was
    drawn in bootstrap i (so units from one variant are resampled together). Weighted median."""
    out = np.full((W.shape[0], n_bins), np.nan)
    for b in range(n_bins):
        idx = np.flatnonzero((which == b) & np.isfinite(vals))
        if len(idx) == 0:
            continue
        o = idx[np.argsort(vals[idx], kind='stable')]
        cs = np.cumsum(W[:, o], axis=1, dtype=np.float64)
        tot = cs[:, -1]
        half = (tot / 2)[:, None]
        lo_pos = (cs >= half).argmax(axis=1)          # for an even total the median averages the two
        hi_pos = (cs > half).argmax(axis=1)           # middle values, as np.median does
        out[:, b] = (vals[o][lo_pos] + vals[o][hi_pos]) / 2
        out[tot == 0, b] = np.nan
    return out


def _bin_median(vals, which, n_bins):
    return np.array([np.median(vals[(which == b) & np.isfinite(vals)])
                     if ((which == b) & np.isfinite(vals)).any() else np.nan for b in range(n_bins)])


def _site_table(X, m_all, sd_all, n_all, ok, which, psd, msd, bin_ref, cnt, min_n, log_x, xmin,
                include_values):
    """One row per unit (site/variant): SD, CV and related statistics across its barcodes."""
    t = pd.DataFrame(index=X.index)
    t['n_barcodes'] = n_all
    t['mean_TE'] = m_all
    t['median_TE'] = X.median(axis=1).to_numpy()
    t['sd'] = sd_all
    t['sem'] = sd_all / np.sqrt(n_all)
    with np.errstate(invalid='ignore', divide='ignore'):
        t['cv_TE'] = np.where(m_all > 0, sd_all / m_all, np.nan)
        t['cv_readthrough'] = np.where(m_all < 1, sd_all / (1 - m_all), np.nan)
    t['min_TE'] = X.min(axis=1).to_numpy()
    t['max_TE'] = X.max(axis=1).to_numpy()
    t['range_TE'] = t['max_TE'] - t['min_TE']
    dfree = np.where(n_all >= 2, n_all - 1, np.nan)
    t['mean_ci95_halfwidth'] = stats.t.ppf(0.975, dfree) * t['sem']
    t['sd_ci95_lo'] = sd_all * np.sqrt(dfree / stats.chi2.ppf(0.975, dfree))
    t['sd_ci95_hi'] = sd_all * np.sqrt(dfree / stats.chi2.ppf(0.025, dfree))
    b = np.full(len(t), np.nan)
    b[ok] = which
    t['TE_bin'] = b
    fin = np.isfinite(b)
    bi = np.where(fin, b, 0).astype(int)
    t['bin_n_units'] = np.where(fin, cnt[bi], np.nan)
    t['bin_pooled_sd'] = np.where(fin, psd[bi], np.nan)
    t['bin_median_sd'] = np.where(fin, msd[bi], np.nan)
    t['sd_over_bin_sd'] = t['sd'] / np.where(fin, bin_ref[bi], np.nan)   # relative to the chosen summary
    t['sd_pctile_in_bin'] = t.groupby('TE_bin')['sd'].rank(pct=True)
    t['included'] = ok
    t['reason_excluded'] = np.where(n_all < max(min_n, 2), f'fewer than {min_n} barcodes',
                                    np.where(log_x & ~(m_all >= xmin), 'mean TE < xmin', ''))
    t.loc[ok, 'reason_excluded'] = ''
    if include_values:
        t = t.join(X.add_prefix('bc_'))
    return t


def sd_cv_vs_te(X, spread_label='barcodes', n_bins=10, min_units_per_bin=5, min_n=3,
                n_boot=1000, seed=0, cluster=None, plot=True, log_x=False, xmin=1e-3,
                include_values=True, save_prefix=None, summary='median'):
    """SD and CV across measurements (barcodes or replicates) as a function of mean TE.

    X : DataFrame, rows = units (variants, or sites with a (variant, pos) MultiIndex),
        columns = measurements (e.g. the 5 barcodes, or replicates); NaN allowed.
    summary : 'median' (default) -> black line = per-bin MEDIAN of per-unit SD / CV;
              'pooled' -> black line = pooled SD (sqrt of df-weighted mean variance), CV = pooled SD
              divided by the bin's mean TE (or readthrough). The red dashed line is the other summary.
    Bands are 95% bootstrap intervals that resample VARIANTS (index level 0, or `cluster`).
    log_x : TE on a log axis, log-spaced bins between xmin and 1; units with mean TE < xmin left out.
    Returns dict: 'table' (per TE bin, both summaries), 'site_table' (one row per unit).
    save_prefix='out' writes out_bins.csv and out_sites.csv.
    """
    assert summary in ('median', 'pooled')
    X = pd.DataFrame(X)
    n = X.notna().sum(axis=1).to_numpy()
    m, sd = X.mean(axis=1).to_numpy(), X.std(axis=1, ddof=1).to_numpy()
    ok = (n >= max(min_n, 2)) & np.isfinite(sd)
    m_all, sd_all, n_all = m.copy(), sd.copy(), n.copy()
    if log_x:
        print(f"log axis: {int((ok & ~(m >= xmin)).sum())} units with mean TE < {xmin} not shown/used")
        ok &= (m >= xmin)
    if cluster is None:
        cluster = np.asarray(X.index.get_level_values(0))
    codes = pd.factorize(np.asarray(cluster)[ok])[0]
    m, sd, n = m[ok], sd[ok], n[ok]
    df_ = n - 1
    rt = 1 - m

    edges = np.geomspace(xmin, 1, n_bins + 1) if log_x else np.linspace(0, 1, n_bins + 1)
    which = np.clip(np.digitize(m, edges) - 1, 0, n_bins - 1)
    cnt = np.bincount(which, minlength=n_bins)
    keep = cnt >= min_units_per_bin
    bin_m = np.array([m[which == b].mean() if cnt[b] else np.nan for b in range(n_bins)])
    bin_rt = 1 - bin_m

    with np.errstate(invalid='ignore', divide='ignore'):
        cv_unit = np.where(m > 0, sd / m, np.nan)               # per-unit CV of TE
        cv_rt_unit = np.where(rt > 0, sd / rt, np.nan)          # per-unit CV of readthrough

    # --- bootstrap over variants (shared resampling for every statistic) ---
    rng = np.random.default_rng(seed)
    V = codes.max() + 1
    counts = np.vstack([np.bincount(rng.integers(0, V, V), minlength=V) for _ in range(n_boot)])
    W = counts[:, codes]                                         # (n_boot, n_units)

    def pooled_sd(w):
        num = np.bincount(which, weights=w * df_ * sd ** 2, minlength=n_bins)
        den = np.bincount(which, weights=w * df_, minlength=n_bins)
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.sqrt(num / den)

    psd = pooled_sd(np.ones(len(m)))
    p_lo, p_hi = np.nanpercentile(np.array([pooled_sd(w.astype(float)) for w in W]), [2.5, 97.5], axis=0)

    msd = _bin_median(sd, which, n_bins)
    mcv = _bin_median(cv_unit, which, n_bins)
    mcv_rt = _bin_median(cv_rt_unit, which, n_bins)
    ci = lambda v: np.nanpercentile(_boot_median(v, which, W, n_bins), [2.5, 97.5], axis=0)
    msd_lo, msd_hi = ci(sd)
    mcv_lo, mcv_hi = ci(cv_unit)
    mcvrt_lo, mcvrt_hi = ci(cv_rt_unit)

    with np.errstate(invalid='ignore', divide='ignore'):
        pcv, pcv_rt = psd / bin_m, psd / bin_rt
    table = pd.DataFrame({
        'bin_mean_TE': bin_m, 'n_units': cnt,
        'median_sd': msd, 'median_sd_ci_lo': msd_lo, 'median_sd_ci_hi': msd_hi,
        'pooled_sd': psd, 'pooled_sd_ci_lo': p_lo, 'pooled_sd_ci_hi': p_hi,
        'median_cv_TE': mcv, 'median_cv_TE_ci_lo': mcv_lo, 'median_cv_TE_ci_hi': mcv_hi,
        'median_cv_readthrough': mcv_rt, 'median_cv_rt_ci_lo': mcvrt_lo, 'median_cv_rt_ci_hi': mcvrt_hi,
        'pooled_cv_TE': pcv, 'pooled_cv_readthrough': pcv_rt, 'drawn': keep})

    bin_ref = msd if summary == 'median' else psd
    site_table = _site_table(X, m_all, sd_all, n_all, ok, which, psd, msd, bin_ref, cnt, min_n,
                             log_x, xmin, include_values)
    if save_prefix:
        table.to_csv(f'{save_prefix}_bins.csv', index=False)
        site_table.to_csv(f'{save_prefix}_sites.csv')
    result = {'table': table, 'site_table': site_table, 'n_units': int(ok.sum())}
    if not plot:
        return result

    k = keep
    if summary == 'median':
        main = dict(sd=(msd, msd_lo, msd_hi), cv=(mcv, mcv_lo, mcv_hi), cvrt=(mcv_rt, mcvrt_lo, mcvrt_hi))
        alt = dict(sd=psd, cv=pcv, cvrt=pcv_rt)
        main_lab, alt_lab = 'median of per-unit values', 'pooled SD (/ mean)'
    else:
        main = dict(sd=(psd, p_lo, p_hi), cv=(pcv, p_lo / bin_m, p_hi / bin_m),
                    cvrt=(pcv_rt, p_lo / bin_rt, p_hi / bin_rt))
        alt = dict(sd=msd, cv=mcv, cvrt=mcv_rt)
        main_lab, alt_lab = 'pooled SD (/ mean)', 'median of per-unit values'

    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.2))
    specs = [('sd', sd, np.ones(len(m), bool), 'SD', f'SD across {spread_label} (TE units)', 'linear'),
             ('cv', cv_unit, m > 0.01, 'CV of TE (explodes at low TE)', 'CV of TE', 'log'),
             ('cvrt', cv_rt_unit, rt > 0.01, 'CV of readthrough (explodes at high TE)',
              'CV of readthrough (1 − TE)', 'log')]
    for ax, (key, vals, show, title, ylab, ysc) in zip(axs, specs):
        ax.scatter(m[show], vals[show], s=3, color='0.7', alpha=0.4, linewidths=0)
        y, lo_, hi_ = main[key]
        ax.fill_between(bin_m[k], lo_[k], hi_[k], color='k', alpha=0.15, lw=0)
        ax.plot(bin_m[k], y[k], 'o-', color='k', ms=4, lw=1, label=main_lab)
        ax.plot(bin_m[k], alt[key][k], '--', color='C3', lw=1, label=alt_lab)
        ax.set(xlabel='Mean TE', ylabel=ylab, title=title, yscale=ysc)
        if ysc == 'linear':
            ax.set_ylim(0, None)
        if log_x:
            ax.set_xscale('log'); ax.set_xlim(xmin, 1)
        else:
            ax.set_xlim(0, 1)
        ax.spines[['top', 'right']].set_visible(False)
    axs[0].legend(frameon=False, fontsize=6.5, loc='upper right')
    fig.tight_layout()
    result['fig'] = fig
    return result


# usage:
#   res = sd_cv_vs_te(te, spread_label='barcodes')                 # median (default)
#   res = sd_cv_vs_te(te, summary='pooled')                        # previous behaviour
#   print(res['table']); res['fig'].savefig('sd_cv_vs_te.pdf', bbox_inches='tight')
