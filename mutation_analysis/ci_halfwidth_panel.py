import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def sites_to_te(s, n_barcodes=5, min_barcodes=3):
    """Convert site-specific TEs into a (variant, position) x barcode table.

    s : Series (or 1-column DataFrame) with MultiIndex (ID like 'IT_mut0_3', position)
        and the site TE as the value. Barcode = trailing _0.._4 of the ID.
    min_barcodes : drop sites measured in fewer barcodes (SD from 1-2 values is unreliable).
    Returns a DataFrame indexed by (variant, pos) with columns 0..n_barcodes-1 (NaN = missing)."""
    if isinstance(s, pd.DataFrame):
        s = s.iloc[:, 0]
    d = pd.DataFrame({'ID': s.index.get_level_values(0),
                      'pos': s.index.get_level_values(1),
                      'te': s.to_numpy()})
    parts = d['ID'].str.extract(r"^(?P<variant>.+)_(?P<barcode>[0-4])$")
    d = d.join(parts).dropna(subset=['variant', 'te'])
    d['barcode'] = d['barcode'].astype(int)
    te = d.pivot(index=['variant', 'pos'], columns='barcode', values='te')  # errors on duplicates
    te = te.reindex(columns=range(n_barcodes))
    n = te.notna().sum(axis=1)
    print(f"{len(te)} sites; barcodes per site:\n{n.value_counts().sort_index().to_string()}")
    return te[n >= min_barcodes]


def ci_halfwidth_panel(te, ax=None, z=1.96, n_bins=10, tolerance=None, min_barcodes=3,
                       n_ref=None, n_boot=1000, seed=0, show_model=True, min_sites_per_bin=5):
    """95% CI half-width of the barcode-averaged TE as a function of mean TE.

    te : DataFrame, rows = sites (MultiIndex: variant, pos) or variants (plain index),
         columns = barcodes (NaN allowed)
    n_ref : number of barcodes the binned/model curves refer to (default: number of columns)
    Bootstrap: resamples VARIANTS (level 0 of the index) with replacement, so sites that share a
    variant's barcodes are kept together. Gray dots use each site's own n; curves use n_ref.
    Bins with fewer than min_sites_per_bin sites are not drawn.
    Returns (ax, dict) where dict['table'] has per-bin mean TE, n_sites, n_variants, half-width, CI."""
    n_ref = n_ref or te.shape[1]
    n = te.notna().sum(axis=1).to_numpy()
    m, sd = te.mean(axis=1).to_numpy(), te.std(axis=1, ddof=1).to_numpy()
    ok = (n >= max(min_barcodes, 2)) & np.isfinite(sd)
    codes = pd.factorize(np.asarray(te.index.get_level_values(0))[ok])[0]    # variant id per site
    m, sd, n = m[ok], sd[ok], n[ok]
    df_ = n - 1                                                   # degrees of freedom of each SD
    hw_site = z * sd / np.sqrt(n)                                 # noisy per-site half-width

    edges = np.linspace(0, 1, n_bins + 1)
    which = np.clip(np.digitize(m, edges) - 1, 0, n_bins - 1)
    n_sites = np.bincount(which, minlength=n_bins)
    n_var = np.array([len(np.unique(codes[which == b])) for b in range(n_bins)])
    keep = n_sites >= min_sites_per_bin
    xb = np.array([m[which == b].mean() if n_sites[b] else np.nan for b in range(n_bins)])

    def pooled_hw(w):
        """Half-width per bin from pooled variance, with per-site weights w (df-weighted)."""
        num = np.bincount(which, weights=w * df_ * sd ** 2, minlength=n_bins)
        den = np.bincount(which, weights=w * df_, minlength=n_bins)
        with np.errstate(invalid='ignore', divide='ignore'):
            return z * np.sqrt(num / den) / np.sqrt(n_ref)

    hb = pooled_hw(np.ones(len(m)))

    # bootstrap over variants: each draw gives every site a weight = times its variant was drawn
    rng = np.random.default_rng(seed)
    V = codes.max() + 1
    boots = np.array([pooled_hw(np.bincount(rng.integers(0, V, V), minlength=V)[codes].astype(float))
                      for _ in range(n_boot)])
    lo, hi = np.nanpercentile(boots, [2.5, 97.5], axis=0)

    # smooth model: variance proportional to m(1-m), one scale factor fitted to the library
    a = np.sum(df_ * sd ** 2) / np.sum(df_ * m * (1 - m))
    grid = np.linspace(0, 1, 200)
    hw_model = z * np.sqrt(a * grid * (1 - grid) / n_ref)

    if ax is None:
        fig, ax = plt.subplots(figsize=(3.4, 3.0))
    ax.scatter(m, hw_site, s=4, color='0.7', alpha=0.5, linewidths=0, label='individual sites', zorder=1)
    if show_model:
        ax.plot(grid, hw_model, color='C0', lw=1.2, ls='--', label='model: SD² ∝ TE(1−TE)', zorder=2)
    ax.fill_between(xb[keep], lo[keep], hi[keep], color='k', alpha=0.15, lw=0,
                    label='bootstrap 95% CI (over variants)', zorder=2)
    ax.plot(xb[keep], hb[keep], 'o-', color='k', ms=4, lw=1, label=f'binned (pooled SD, n={n_ref})', zorder=3)
    if tolerance is not None:
        ax.axhline(tolerance, color='C3', lw=0.8, ls=':')
        ax.text(1.0, tolerance, f' ±{tolerance}', color='C3', fontsize=7, va='bottom', ha='right')
    ax.set(xlim=(0, 1), ylim=(0, None), xlabel='Mean site TE',
           ylabel='95% CI half-width (TE units)')
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, fontsize=6, loc='upper right', bbox_to_anchor=(1.0, 0.98))

    # per-bin site counts as a strip above the panel (light bars = bin too sparse to draw)
    strip = ax.inset_axes([0, 1.02, 1, 0.13], sharex=ax)
    centers = (edges[:-1] + edges[1:]) / 2
    strip.bar(centers, n_sites, width=(edges[1] - edges[0]) * 0.85,
              color=np.where(keep, '0.45', '0.8'))
    for c, k in zip(centers, n_sites):
        strip.text(c, k, str(k), ha='center', va='bottom', fontsize=5.5)
    strip.set_ylim(0, max(n_sites.max(), 1) * 1.6)
    strip.set_axis_off()
    strip.text(-0.02, 0.3, 'sites\nper bin', transform=strip.transAxes, ha='right', va='center', fontsize=6)

    table = pd.DataFrame({'bin_mean_TE': xb, 'n_sites': n_sites, 'n_variants': n_var,
                          'halfwidth': hb, 'ci_lo': lo, 'ci_hi': hi, 'drawn': keep})
    return ax, {'bin_mean_TE': xb[keep], 'halfwidth': hb[keep], 'table': table,
                'model_scale_a': a, 'n_sites_used': int(ok.sum())}
