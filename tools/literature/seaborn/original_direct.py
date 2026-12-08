"""Direct source calls, independent of the packaged plotting worker."""
import os
os.environ["MPLBACKEND"] = "Agg"
import argparse
import json
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, PathCollection
import numpy as np
import pandas as pd
import seaborn as sns

# Each direct call below independently expresses the intended historical Python analysis.
def main(root, output):
    output.mkdir(parents=True, exist_ok=True)
    p = pd.read_csv(root / "data/penguins.tsv", sep="\t", dtype=str, keep_default_na=False)
    for name in ("bill_length_mm", "flipper_length_mm", "body_mass_g"):
        p[name] = pd.to_numeric(p[name].replace("NA", np.nan))
    matrix = pd.read_csv(root / "data/pasilla-matrix.tsv", sep="\t", dtype=str, index_col="gene").apply(pd.to_numeric)
    q = pd.read_csv(root / "data/pasilla-quantiles.tsv", sep="\t", dtype=str).apply(pd.to_numeric)
    for case in ("regression", "regression-hue", "density", "weighted-density", "scatter", "relplot", "facet-density", "qq",
                 "heatmap", "average", "row-z", "col-range", "rows-only"):
        dest = output / case
        dest.mkdir(exist_ok=True)
        grid = None
        labels = []
        if case in ("regression", "regression-hue"):
            f, ax = plt.subplots()
            d = p.dropna(subset=["flipper_length_mm", "body_mass_g"])
            if case == "regression":
                sns.regplot(data=d, x="flipper_length_mm", y="body_mass_g", ci=95, n_boot=1000,
                            seed=0, truncate=True, ax=ax)
            else:
                groups = list(d.groupby("species", sort=False))
                for (name, group), color in zip(groups, sns.color_palette(n_colors=len(groups))):
                    sns.regplot(data=group, x="flipper_length_mm", y="body_mass_g", ci=90, n_boot=160,
                                seed=17, truncate=False, ax=ax, color=color, label=name)
                ax.legend()
                labels = [str(name) for name, group in groups]
        elif case in ("density", "weighted-density"):
            f, ax = plt.subplots()
            d = p.dropna(subset=["bill_length_mm", "body_mass_g"] if case == "weighted-density" else ["bill_length_mm"])
            if case == "density":
                sns.kdeplot(data=d, x="bill_length_mm", hue="species", bw_adjust=1, gridsize=200, cut=3,
                            common_norm=True, common_grid=False, ax=ax)
            else:
                sns.kdeplot(data=d, x="bill_length_mm", hue="species", weights="body_mass_g", bw_adjust=.8,
                            gridsize=128, cut=2, common_norm=False, common_grid=True, ax=ax)
            # Seaborn stacks hue levels in reverse artist order; identify each color from the legend.
            legend = ax.get_legend()
            colors = {mpl.colors.to_hex(h.get_color()): t.get_text() for h,t in zip(legend.legendHandles, legend.texts)}
            labels = [colors[mpl.colors.to_hex(line.get_color())] for line in ax.lines]
        elif case == "facet-density":
            d = p.dropna(subset=["bill_length_mm"])
            g = sns.displot(data=d, x="bill_length_mm", hue="species", col="island", kind="kde", col_wrap=2,
                            height=2.6, aspect=1.1, linewidth=2, common_norm=False,
                            facet_kws={"sharex":False,"sharey":False},
                            hue_order=["Adelie","Chinstrap","Gentoo"], palette=["#4c72b0","#dd8452","#55a868"])
            f = g.fig
            legend = g.legend
            color_names = {mpl.colors.to_hex(h.get_color()): t.get_text() for h,t in zip(legend.legendHandles,legend.texts)}
            curves, limits, panels = [], [], []
            for panel, axis in g.axes_dict.items():
                limits.append([*axis.get_xlim(), *axis.get_ylim()])
                for line in axis.lines:
                    curves.extend(line.get_xydata())
                    panels.extend([[panel, color_names[mpl.colors.to_hex(line.get_color())]]] * len(line.get_xydata()))
            np.savez_compressed(dest/"artists.npz", curve=np.asarray(curves), **{"facet-limits":np.asarray(limits)})
            (dest/"curve-groups.json").write_text(json.dumps([]))
            (dest/"facet-groups.json").write_text(json.dumps(panels))
            f.savefig(str(dest/"figure.png"), dpi=100)
            plt.close(f)
            continue
        elif case in ("scatter", "relplot"):
            d = p.dropna(subset=["flipper_length_mm", "body_mass_g"])
            if case == "relplot":
                g = sns.relplot(data=d, x="flipper_length_mm", y="body_mass_g", hue="species", kind="scatter")
                f, ax = g.fig, g.ax
            else:
                f, ax = plt.subplots()
                sns.scatterplot(data=d, x="flipper_length_mm", y="body_mass_g", hue="species", ax=ax)
        elif case == "qq":
            f, ax = plt.subplots()
            sns.scatterplot(data=q, x="untreated", y="treated", ax=ax)
            low, high = q[["untreated","treated"]].min().min(), q[["untreated","treated"]].max().max()
            ax.plot([low, high], [low, high], color=".4", ls="--")
        elif case == "heatmap":
            f, ax = plt.subplots()
            sns.heatmap(matrix, ax=ax)
        else:
            settings = {"average": {}, "row-z": {"z_score": 0, "method": "complete"},
                        "col-range": {"standard_scale": 1, "metric": "cityblock"},
                        "rows-only": {"col_cluster": False}}
            grid = sns.clustermap(matrix, **settings[case])
            f, ax = grid.fig, grid.ax_heatmap
        if case in ("heatmap", "average", "row-z", "col-range", "rows-only"):
            starts = [np.arange(matrix.shape[axis]) for axis in (0,1)]
            arrays = {"matrix": np.asarray(ax.collections[0].get_array()).reshape(matrix.shape)}
            for name, start, side in zip(("row", "column"), starts, ("row", "col")):
                tree = getattr(grid, "dendrogram_" + side, None)
                if tree:
                    arrays[name + "-linkage"] = tree.linkage
                    start = tree.reordered_ind
                arrays[name + "-order"] = np.array(start)
        else:
            arrays = {}
            for name, paths in (("curve", [np.asarray(line.get_xydata()) for line in ax.lines]),
                                ("band", [np.asarray(path.vertices) for a in ax.collections if isinstance(a, PolyCollection) for path in a.get_paths()]),
                                ("points", [np.asarray(a.get_offsets()) for a in ax.collections if isinstance(a, PathCollection)])):
                arrays[name] = np.vstack(paths) if paths else np.empty((0,2))
        np.savez_compressed(dest / "artists.npz", **arrays)
        (dest / "curve-groups.json").write_text(json.dumps(labels))
        f.savefig(str(dest / "figure.png"), dpi=100)
        plt.close(f)

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    main(args.root, args.output)
