"""Figures of the feature reports: boxplot, injection order, QC dilution and XIC."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

GROUPS = {"cc": "Control", "pqc": "Pooled QC", "inf": "Infected"}
COLORS = {"Control": "orange", "Pooled QC": "blue", "Infected": "green"}
DILUTIONS = ["d_1x", "d_1/2x", "d_1/4x", "d_1/8x", "d_1/16x"]
SIZE, DPI = (8, 5.6), 150


# ---------------------------------------------------------------- input files
def find_inputs(folder):
    """Finds the four files of one ionisation mode by their type and name."""
    folder = Path(folder)
    csvs = list(folder.glob("*.csv"))
    found = {
        "features": [p for p in csvs if "significant" in p.name.lower()],
        "metadata": [p for p in csvs if "metadata" in p.name.lower()],
        "matrix": list(folder.glob("*.pickle")),
        "mzml": [p for p in folder.iterdir() if p.suffix.lower() == ".mzml"],
    }
    wanted = {"features": "CSV with 'significant' in its name", "metadata": "CSV with 'metadata' in its name",
              "matrix": ".pickle file", "mzml": ".mzML file"}
    problems = [f"  {folder}: expected one {wanted[k]}, found {len(v)}" for k, v in found.items() if len(v) != 1]
    if problems:
        raise FileNotFoundError("Check the data folder:\n" + "\n".join(problems))
    return {k: v[0] for k, v in found.items()}


# ---------------------------------------------------------------- figures
def _save(fig, folder, feature, fid, kind):
    path = Path(folder) / f"{kind}s"
    path.mkdir(parents=True, exist_ok=True)
    fig.savefig(path / f"{fid}_{feature.replace('/', '')}_{kind}.png", bbox_inches="tight", dpi=DPI)
    plt.close(fig)


def _labels(ax, x, y):
    ax.set_xlabel(x, fontsize=16)
    ax.set_ylabel(y, fontsize=16)


def boxplot(df, order=("Control", "Pooled QC", "Infected")):
    fig, ax = plt.subplots(figsize=SIZE)
    sns.boxplot(data=df, x="group", y="area", hue="group", order=order, hue_order=order,
                palette=COLORS, showfliers=False, legend=False, ax=ax)
    x = df["group"].map({g: i for i, g in enumerate(order)}).astype(float)
    x = x + np.random.default_rng(42).uniform(-0.15, 0.15, len(df))
    for batch, marker in zip(sorted(df["batch"].unique()), "oXs^D"):
        sel = df["batch"] == batch
        ax.scatter(x[sel], df["area"][sel], marker=marker, s=50, color="black", alpha=0.7,
                   edgecolor="white", linewidth=0.5, zorder=10, label=batch)
    ax.legend(title="Batch", loc="upper left", bbox_to_anchor=(1.03, 1), borderaxespad=0, frameon=False)
    _labels(ax, "", "Peak area")
    sns.despine(fig)
    return fig


def injection_order(df):
    fig, ax = plt.subplots(figsize=SIZE)
    for group, color in COLORS.items():
        d = df[df["group"] == group]
        ax.scatter(d["order"], d["area"], s=60, color=color, alpha=0.8, edgecolor="k", linewidth=0.6, label=group)
    ax.legend(loc="upper left", bbox_to_anchor=(1.03, 1), borderaxespad=0, frameon=False)
    _labels(ax, "Injection order", "Peak area")
    sns.despine(fig)
    return fig


def dilution(x, y):
    fig, ax = plt.subplots(figsize=SIZE)
    ax.scatter(x, y, s=60)
    ax.grid(True)
    ax.set_axisbelow(True)
    _labels(ax, "Dilution factor", "Peak area")
    return fig


def xic(time, intensity, rt, half_width=2, apex_window=0.2):
    fig, ax = plt.subplots(figsize=SIZE)
    ax.plot(time, intensity, color="black", linewidth=1)
    ax.axvline(rt, color="red", linestyle="--", linewidth=1)
    near = intensity[np.abs(time - rt) <= apex_window]
    apex = near.max() if near.size else 0
    ax.set_ylim(0, apex * 1.3 if apex > 0 else 1)      # scaled to the peak of this feature
    ax.set_xlim(rt - half_width, rt + half_width)
    _labels(ax, "Retention time (min)", "Intensity")
    return fig


# ---------------------------------------------------------------- all the features of one mode
def make_all(files, out, batches, mz_window=0.02):
    import tidyms as ms

    sns.set_context("notebook", font_scale=1.5)
    feats = pd.read_csv(files["features"], index_col=0)
    ids = feats["id"].to_dict()
    data = ms.DataContainer.from_pickle(files["matrix"])
    X, samples, info = data.data_matrix, data.sample_metadata, data.feature_metadata

    absent = [f for f in ids if f not in X.columns]
    if absent:
        raise ValueError(f"{len(absent)} features of {files['features'].name} are not in {files['matrix'].name}, "
                         f"for example {absent[:3]}. Check that both files belong to the same analysis.")

    # study samples and pooled QCs of the selected batches
    s = samples[samples["class"].isin(GROUPS) & samples["batch"].isin(batches)]
    base = pd.DataFrame({"group": s["class"].map(GROUPS), "order": s["order"],
                         "batch": s["batch"].map(lambda b: str(int(float(b))))})
    print("  Samples:", ", ".join(f"{n} {g}" for g, n in base["group"].value_counts().items()))
    if set(base["group"]) != set(GROUPS.values()):
        raise ValueError(f"Some groups have no samples in batches {batches}. "
                         f"Batches in the file: {sorted(samples['batch'].dropna().unique())}")

    # QC dilution series
    meta = pd.read_csv(files["metadata"]).set_index("sample")
    dil = meta[meta["class"].isin(DILUTIONS)]
    dil = dil.loc[dil.index.intersection(X.index)]
    if dil.empty:
        raise ValueError(f"No QC dilution samples of {files['metadata'].name} are in the data matrix.")

    # one pass over the pooled QC file extracts every chromatogram
    raw = ms.MSData.create_MSData_instance(str(files["mzml"]), ms_mode="centroid", instrument="qtof", separation="uplc")
    chroms = ms.make_chromatograms(raw, info.loc[list(ids), "mz"].to_numpy(), window=mz_window)

    for n, ((feature, fid), c) in enumerate(zip(ids.items(), chroms), 1):
        df = base.assign(area=X.loc[base.index, feature])
        _save(boxplot(df), out, feature, fid, "boxplot")
        _save(injection_order(df), out, feature, fid, "intplot")
        _save(dilution(dil["dilfactor"], X.loc[dil.index, feature]), out, feature, fid, "dilplot")
        _save(xic(c.time / 60, c.spint, info.loc[feature, "rt"] / 60), out, feature, fid, "xic")
        if n % 50 == 0 or n == len(ids):
            print(f"  {n}/{len(ids)} features")
