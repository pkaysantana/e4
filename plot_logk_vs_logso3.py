"""Plot log10 k' against log10 [SO3^2-] for the constant-ionic-strength
mixtures (I-IV, I = 0.30 mol dm^-3), with the best-fit straight line."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

files = {
    1: 'data/Mixture1.TimeSeries',
    2: 'data/Mixture2.TimeSeries',
    3: 'data/Mixture 3.TimeSeries',
    4: 'data/Mixture 4.TimeSeries',
}
so3 = {1: 0.04, 2: 0.06, 3: 0.08, 4: 0.10}  # mol dm^-3
tfit = 600.0

kps = {}
for m, path in files.items():
    t, A = [], []
    with open(path) as f:
        lines = f.readlines()[5:]
    for ln in lines:
        parts = ln.strip().split('\t')
        if len(parts) < 3:
            continue
        try:
            tt, aa = float(parts[1]), float(parts[2])
        except ValueError:
            continue
        if aa > 0 and tt <= tfit:
            t.append(tt)
            A.append(aa)
    t = np.array(t)
    lnA = np.log(np.array(A))
    slope, intercept = np.polyfit(t, lnA, 1)
    kps[m] = -slope
    print(f'Mixture {m}: k\' = {kps[m]:.4e} s^-1 (n={len(t)})')

x = np.log10([so3[m] for m in sorted(files)])
y = np.log10([kps[m] for m in sorted(files)])

slope, intercept = np.polyfit(x, y, 1)
# R^2
yhat = slope * x + intercept
ss_res = np.sum((y - yhat) ** 2)
ss_tot = np.sum((y - y.mean()) ** 2)
r2 = 1 - ss_res / ss_tot
print(f'Best fit: log10 k\' = {slope:.3f} log10[SO3] + {intercept:.3f}, R^2 = {r2:.4f}')
print(f'Reaction order in sulfite = {slope:.2f}')

fig, ax = plt.subplots(figsize=(6.4, 4.8))
ax.scatter(x, y, s=45, color='#3355aa', zorder=3, label='Mixtures I–IV (I = 0.30 mol dm$^{-3}$)')
xx = np.linspace(x.min() - 0.05, x.max() + 0.05, 100)
ax.plot(xx, slope * xx + intercept, '-', color='#d8552a', lw=1.8, zorder=2,
        label=f'Best fit: slope = {slope:.2f}, $R^2$ = {r2:.3f}')
for m, xi, yi in zip(sorted(files), x, y):
    ax.annotate(f'  {m}', (xi, yi), fontsize=9, va='center')
ax.set_xlabel('log$_{10}$ [SO$_3^{2-}$] / mol dm$^{-3}$')
ax.set_ylabel("log$_{10}$($k^{\prime}$ / s$^{-1}$)")
ax.set_title("log$_{10}$($k^{\prime}$) vs log$_{10}$[SO$_3^{2-}$] at constant $I$ = 0.30 mol dm$^{-3}$", fontsize=11)
ax.legend()
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig('plots/logk_vs_logso3.png', dpi=300)
print('saved plots/logk_vs_logso3.png')
