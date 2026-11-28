"""Post-process PMR-term MC/ED curves; validation-only."""
import csv, math, sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def analyze(root: Path, model: str):
    p = root / f"plots_{model}" / "comparison.csv"
    d = pd.read_csv(p)
    sr = d.stderr_Re.to_numpy(float); si = d.stderr_Im.to_numpy(float)
    # Exact-zero channels (for example an identically vanishing imaginary
    # component) have no meaningful standardized residual.  Treat values at
    # floating-point noise level as undefined rather than manufacturing huge z.
    ztol = 1e-12
    zr = np.divide(d.diff_Re.to_numpy(float), sr, out=np.full(len(d), np.nan), where=sr>ztol)
    zi = np.divide(d.diff_Im.to_numpy(float), si, out=np.full(len(d), np.nan), where=si>ztol)
    zn = np.sqrt(np.nan_to_num(zr, nan=0.0)**2 + np.nan_to_num(zi, nan=0.0)**2)
    zn[(~np.isfinite(zr)) & (~np.isfinite(zi))] = np.nan
    d['z_Re'] = zr; d['z_Im'] = zi; d['z_norm'] = zn
    d.to_csv(root / f"plots_{model}" / "comparison_z.csv", index=False)

    comp = np.concatenate([zr[np.isfinite(zr)], zi[np.isfinite(zi)]])
    pts = zn[np.isfinite(zn)]
    maxrow = d.loc[d.abs_error.idxmax()]
    late = d.groupby(['a','b']).apply(lambda x: pd.Series({
        'early_mean_abs_error': x.loc[x.t <= .60, 'abs_error'].mean(),
        'late_mean_abs_error': x.loc[x.t >= 1.50, 'abs_error'].mean(),
        'late_minus_early': x.loc[x.t >= 1.50, 'abs_error'].mean() - x.loc[x.t <= .60, 'abs_error'].mean()
    }), include_groups=False).reset_index()
    late.to_csv(root / f"plots_{model}" / "late_time_drift.csv", index=False)
    t0 = d[d.t == 0].copy(); t0.to_csv(root / f"plots_{model}" / "t0_check.csv", index=False)
    summary = {
        'N': int(d.N.iloc[0]), 'samples': int(d.samples.iloc[0]),
        'pairs': int(d[['a','b']].drop_duplicates().shape[0]), 'points': int(len(d)),
        'mean_abs_error': float(d.abs_error.mean()), 'max_abs_error': float(d.abs_error.max()),
        'rms_normalized_residual_component': float(np.sqrt(np.mean(comp*comp))) if len(comp) else float('nan'),
        'max_abs_z_component': float(np.max(np.abs(comp))) if len(comp) else float('nan'),
        'max_z_norm': float(np.max(pts)) if len(pts) else float('nan'),
        'fraction_z_norm_lt_1': float(np.mean(pts < 1)) if len(pts) else float('nan'),
        'fraction_z_norm_lt_2': float(np.mean(pts < 2)) if len(pts) else float('nan'),
        'fraction_z_norm_lt_3': float(np.mean(pts < 3)) if len(pts) else float('nan'),
        'worst_a': int(maxrow.a), 'worst_b': int(maxrow.b), 'worst_t': float(maxrow.t),
        'worst_z_Re': float(maxrow.z_Re), 'worst_z_Im': float(maxrow.z_Im),
        't0_max_abs_error': float(t0.abs_error.max()),
        'early_mean_abs_error': float(d[d.t <= .60].abs_error.mean()),
        'late_mean_abs_error': float(d[d.t >= 1.50].abs_error.mean()),
    }
    with (root / f"plots_{model}" / "summary_1m.json").open('w') as f:
        import json; json.dump(summary, f, indent=2)

    out = root / f"plots_{model}"
    # Global residual cloud by time, with real and imaginary residuals.
    fig, ax = plt.subplots(figsize=(10,5))
    for (a,b), x in d.groupby(['a','b']):
        ax.plot(x.t, x.diff_Re, alpha=.25, lw=.6, color='tab:blue')
        ax.plot(x.t, x.diff_Im, alpha=.25, lw=.6, color='tab:orange')
    ax.axhline(0,color='k',lw=.7); ax.set(xlabel='t', ylabel='MC - ED', title=f'N={int(d.N.iloc[0])} residuals (blue Re, orange Im)')
    fig.tight_layout(); fig.savefig(out/'residuals_all_pairs.png', dpi=150); plt.close(fig)
    fig, ax = plt.subplots(figsize=(7,5)); ax.hist(comp, bins=40, density=True, alpha=.8); ax.axvline(0,color='k',lw=.7); ax.set(xlabel='normalized residual z', ylabel='density', title=f'N={int(d.N.iloc[0])} normalized residuals'); fig.tight_layout(); fig.savefig(out/'normalized_residual_histogram.png', dpi=150); plt.close(fig)

    for col, name in [('abs_error','max_error_heatmap.png'), ('abs_error','mean_error_heatmap.png')]:
        agg = d.groupby(['a','b']).abs_error.max() if name.startswith('max') else d.groupby(['a','b']).abs_error.mean()
        n=int(d.N.iloc[0]); mat=np.zeros((int(math.sqrt(len(agg))),)*2)
        for (a,b),v in agg.items(): mat[int(a),int(b)]=v
        fig, ax=plt.subplots(figsize=(6,5)); im=ax.imshow(mat, cmap='magma'); ax.set_xlabel('b'); ax.set_ylabel('a'); ax.set_title(f'N={n} {name[:-4].replace("_"," ")}'); fig.colorbar(im, ax=ax); fig.tight_layout(); fig.savefig(out/name,dpi=160); plt.close(fig)
    return summary

def main():
    if len(sys.argv)!=2: raise SystemExit('usage: analyze_1m_results.py root')
    root=Path(sys.argv[1]); summaries=[]
    for model in ('n2','n4','n6'):
        summaries.append(analyze(root, model))
    pd.DataFrame(summaries).to_csv(root/'summary_1m.csv', index=False)
    print(pd.DataFrame(summaries).to_string(index=False))

if __name__=='__main__': main()
