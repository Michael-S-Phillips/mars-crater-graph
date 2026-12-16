"""Sheets of older (top) and younger (bottom) interiors, three pairs each, with no group labels.

  python scripts/secondaries/render_reversed_sheets.py work/reversed N_PER_GROUP
"""
import sys, os
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R, k = sys.argv[1], int(sys.argv[2]); S = pd.read_csv(f"{R}/reversed_pairs.csv")
has = lambda c, s: os.path.exists(f"{R}/chips/{c}_{s}.npz"); S = S[[has(c, "older") and has(c, "younger") for c in S.case]]
# strongest reversals first, then their controls: the control rows were drawn in the order of the reversed rows' diameters
A = S[S.group == "reversed"].sort_values("p_rev").head(k); B = S[S.group == "control"].sort_values("p_ord").head(k)
T = pd.concat([A, B]).sort_values("case").reset_index(drop=True); T[["case"]].to_csv(f"{R}/sheet_cases.csv"); os.makedirs(f"{R}/sheets", exist_ok=True)
for i in range(0, len(T), 3):
    fig, ax = plt.subplots(2, 3, figsize=(15.6, 10.8), dpi=100)
    for a in ax.ravel(): a.axis("off")
    for j, r in enumerate(T.iloc[i:i + 3].itertuples()):
        for m, s in enumerate(("older", "younger")):
            z = np.load(f"{R}/chips/{r.case}_{s}.npz"); im = z["ctx"].astype(float); v = im[im > 0]; lo, hi = np.percentile(v, [1, 99]) if v.size else (0, 1); hw = float(z["hw_km"])
            ax[m, j].imshow(im, cmap="gray", vmin=lo, vmax=hi, extent=(-hw, hw, -hw, hw)); t = np.linspace(0, 6.3, 300); ax[m, j].plot(hw / 1.15 * np.cos(t), hw / 1.15 * np.sin(t), lw=.5, c="c", alpha=.6)
            ax[m, j].set_title(f"case {r.case} {s}  {2 * hw / 1.15:.0f} km", fontsize=10)
    plt.subplots_adjust(0, 0, 1, .97, .01, .05); fig.savefig(f"{R}/sheets/sheet_{i // 3:02d}.jpg", pil_kwargs={"quality": 85}); plt.close(fig)
print(len(T), "cases")
