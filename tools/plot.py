#!/usr/bin/env python3
"""Render the README figures from mpcsim CSV output.

Every figure is written twice, for GitHub's light and dark themes:
    <out>/<figure>_light.png and <out>/<figure>_dark.png

usage:
    python tools/plot.py <csv_dir> <out_dir>
"""
import argparse
import csv
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

# Robot limits, as in include/mpc/types.hpp.
V_MAX = 1.0        # m/s
W_MAX = 1.5        # rad/s
WHEEL_MAX = 1.2    # m/s, wheel rim speed
TRACK = 0.45       # m
A_LAT_MAX = 0.8    # m/s^2

SCENARIOS = ["warehouse", "hairpin", "slalom", "figure8", "offset_start"]
TITLES = {
    "warehouse": "Warehouse route",
    "hairpin": "Hairpin, radius 0.45 m",
    "slalom": "Slalom, radius 1.0 m",
    "figure8": "Figure eight, radius 1.0 m",
    "offset_start": "Start 0.5 m off the path",
}

# Two series, MPC and RPP, in the first two categorical slots, checked with a
# colour-vision validator against both surfaces. The path is the neutral
# reference. Every chart with both series has a legend or direct labels.
THEMES = {
    "light": {
        "surface": "#ffffff", "ink": "#191919", "ink2": "#666666",
        "grid": "#e7e7e7", "axis": "#c2c2c2", "band": "#191919",
        "mpc": "#257de0", "rpp": "#f47230", "ref": "#8c8c8c",
    },
    "dark": {
        "surface": "#191919", "ink": "#efefef", "ink2": "#9c9c9c",
        "grid": "#303030", "axis": "#474747", "band": "#efefef",
        "mpc": "#338ced", "rpp": "#e76624", "ref": "#7a7a7a",
    },
}
NAMES = {"mpc": "MPC", "rpp": "Regulated Pure Pursuit"}

LINE = 1.5      # data lines [pt]
REF_LINE = 1.1  # reference lines [pt]
HAIR = 0.75     # grid / axis [pt]
DPI = 200


def load(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    out = {}
    for k in rows[0]:
        try:
            out[k] = np.array([float(r[k]) for r in rows])
        except ValueError:
            out[k] = [r[k] for r in rows]
    return out


def style(theme):
    t = THEMES[theme]
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Inter", "Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 9,
        "figure.facecolor": t["surface"],
        "axes.facecolor": t["surface"],
        "savefig.facecolor": t["surface"],
        "axes.edgecolor": t["axis"],
        "axes.linewidth": HAIR,
        "axes.labelcolor": t["ink2"],
        "axes.titlecolor": t["ink"],
        "axes.titlesize": 10,
        "axes.titleweight": "semibold",
        "axes.titlelocation": "left",
        "axes.titlepad": 8,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": t["grid"],
        "grid.linewidth": HAIR,
        "grid.linestyle": "-",
        "xtick.color": t["ink2"],
        "ytick.color": t["ink2"],
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "legend.frameon": False,
        "legend.labelcolor": t["ink2"],
        "lines.solid_capstyle": "round",
        "lines.solid_joinstyle": "round",
    })
    return t


def tidy(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def save(fig, out, name, theme):
    path = os.path.join(out, f"{name}_{theme}.png")
    fig.savefig(path, dpi=DPI, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    return path


def allowed_speed(kappa):
    """Fastest steady speed on curvature kappa within all the limits."""
    k = np.maximum(np.abs(kappa), 1e-9)
    return np.minimum.reduce([
        np.full_like(k, V_MAX), np.sqrt(A_LAT_MAX / k), W_MAX / k,
        WHEEL_MAX / (1.0 + 0.5 * TRACK * k)])


def segments(s, kappa):
    """[start, end) arc-length intervals where the path is curved."""
    out, start = [], None
    curved = np.abs(kappa) > 1e-9
    for i, c in enumerate(curved):
        if c and start is None:
            start = s[i]
        if not c and start is not None:
            out.append((start, s[i]))
            start = None
    if start is not None:
        out.append((start, s[-1]))
    return out


def curve_bands(ax, path, t, label=True):
    for i, (a, b) in enumerate(segments(path["s"], path["kappa"])):
        ax.axvspan(a, b, color=t["band"], alpha=0.06, lw=0)
        if label and i == 0:
            ax.text((a + b) / 2, 0.97, "curve", transform=ax.get_xaxis_transform(),
                    ha="center", va="top", fontsize=8, color=t["ink2"])


def legend_handles(t, path=True):
    h = [plt.Line2D([], [], color=t["mpc"], lw=LINE),
         plt.Line2D([], [], color=t["rpp"], lw=LINE)]
    labels = [NAMES["mpc"], NAMES["rpp"]]
    if path:
        h.append(plt.Line2D([], [], color=t["ref"], lw=REF_LINE, ls=(0, (4, 2))))
        labels.append("path")
    return h, labels


def summary_row(summary, scenario, controller):
    for i, sc in enumerate(summary["scenario"]):
        if sc == scenario and summary["controller"][i] == controller:
            return {k: v[i] for k, v in summary.items()}
    raise KeyError((scenario, controller))


# ---------------------------------------------------------------- figures ---

def fig_hairpin(d, summary, theme):
    t = style(theme)
    path, mpc, rpp, pred = d["path"], d["mpc"], d["rpp"], d["pred"]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), gridspec_kw={"width_ratios": [1.15, 1, 1]})

    # Top view of the U-turn, with one MPC prediction made before the turn.
    ax = axes[0]
    ax.plot(path["x"], path["y"], color=t["ref"], lw=REF_LINE, ls=(0, (4, 2)))
    ax.plot(rpp["x"], rpp["y"], color=t["rpp"], lw=LINE)
    ax.plot(mpc["x"], mpc["y"], color=t["mpc"], lw=LINE)
    times = np.unique(pred["t"])
    s_at = np.interp(times, mpc["t"], mpc["s"])
    t0 = times[np.argmin(np.abs(s_at - 2.3))]
    sel = pred["t"] == t0
    px, py = pred["x"][sel], pred["y"][sel]
    ax.plot(px[::2], py[::2], "o", ms=3.2, color=t["surface"], mec=t["mpc"], mew=1.0)
    ax.plot(px[0], py[0], "o", ms=6, color=t["mpc"], mec=t["surface"], mew=1.2)
    ax.annotate("MPC prediction made here,\n2 s ahead (every 0.1 s)", xy=(px[0], py[0]),
                xytext=(1.68, 0.36), fontsize=8, color=t["ink2"],
                arrowprops=dict(arrowstyle="-", color=t["ink2"], lw=HAIR))
    ax.set_xlim(1.6, 3.75)
    ax.set_ylim(-0.3, 1.2)
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title("U-turn of radius 0.45 m, top view")

    # Cross-track error along the path.
    m_mpc = summary_row(summary, "hairpin", "MPC")
    m_rpp = summary_row(summary, "hairpin", "RPP")
    ax = axes[1]
    curve_bands(ax, path, t)
    ax.axhline(0, color=t["axis"], lw=HAIR)
    ax.plot(rpp["s"], 100 * rpp["lateral_error"], color=t["rpp"], lw=LINE)
    ax.plot(mpc["s"], 100 * mpc["lateral_error"], color=t["mpc"], lw=LINE)
    ax.set_xlim(0, path["s"][-1])
    ax.set_xlabel("distance along the path [m]")
    ax.set_ylabel("cross-track error [cm]")
    ax.set_title(f"Max error {100 * m_mpc['max_lateral_m']:.1f} cm (MPC), "
                 f"{100 * m_rpp['max_lateral_m']:.1f} cm (RPP)")

    # Speed along the path against the fastest speed the limits allow.
    ax = axes[2]
    curve_bands(ax, path, t)
    ax.plot(path["s"], allowed_speed(path["kappa"]), color=t["ref"], lw=REF_LINE,
            ls=(0, (4, 2)))
    ax.plot(rpp["s"], rpp["v"], color=t["rpp"], lw=LINE)
    ax.plot(mpc["s"], mpc["v"], color=t["mpc"], lw=LINE)
    ax.text(4.45, 0.62, "limit", fontsize=8, color=t["ink2"], va="bottom")
    ax.set_xlim(0, path["s"][-1])
    ax.set_ylim(0, 1.08)
    ax.set_xlabel("distance along the path [m]")
    ax.set_ylabel("speed [m/s]")
    ax.set_title(f"Goal reached in {m_mpc['time_s']:.1f} s (MPC), {m_rpp['time_s']:.1f} s (RPP)")

    for ax in axes:
        tidy(ax)
    h, labels = legend_handles(t)
    h.append(plt.Line2D([], [], color=t["ref"], lw=REF_LINE, ls=(0, (4, 2))))
    labels[-1] = "path / speed limit"
    fig.legend(h[:3], labels, loc="upper right", ncol=3, bbox_to_anchor=(1.0, 1.06))
    fig.tight_layout(w_pad=2.0)
    return fig


def fig_scenarios(data, summary, theme):
    t = style(theme)
    fig = plt.figure(figsize=(12, 7.4))
    gs = fig.add_gridspec(2, 6, height_ratios=[1.35, 1])
    slots = {"warehouse": gs[0, 0:2], "hairpin": gs[0, 2:4], "figure8": gs[0, 4:6],
             "slalom": gs[1, 0:3], "offset_start": gs[1, 3:6]}
    # The two long, flat scenarios get a stretched vertical axis; the others
    # are drawn to scale.
    stretched = {"slalom": (-0.35, 0.75), "offset_start": (-0.3, 0.85)}
    for name in SCENARIOS:
        ax = fig.add_subplot(slots[name])
        d = data[name]
        ax.plot(d["path"]["x"], d["path"]["y"], color=t["ref"], lw=REF_LINE, ls=(0, (4, 2)))
        ax.plot(d["rpp"]["x"], d["rpp"]["y"], color=t["rpp"], lw=LINE)
        ax.plot(d["mpc"]["x"], d["mpc"]["y"], color=t["mpc"], lw=LINE)
        ax.plot(d["mpc"]["x"][0], d["mpc"]["y"][0], "o", ms=5, color=t["ink2"],
                mec=t["surface"], mew=1.0)
        ax.plot(d["path"]["x"][-1], d["path"]["y"][-1], "s", ms=5, color=t["ink2"],
                mec=t["surface"], mew=1.0)
        m = summary_row(summary, name, "MPC")
        r = summary_row(summary, name, "RPP")
        note = f"RMS error {100 * m['rms_lateral_m']:.1f} cm (MPC), {100 * r['rms_lateral_m']:.1f} cm (RPP)"
        if name in stretched:
            ax.set_ylim(*stretched[name])
            note += ", vertical axis stretched"
        else:
            ax.set_aspect("equal", adjustable="datalim")
        ax.set_title(TITLES[name], pad=18)
        ax.text(0.0, 1.02, note, transform=ax.transAxes, fontsize=8, color=t["ink2"],
                va="bottom")
        ax.tick_params(labelsize=8)
        tidy(ax)
    h, labels = legend_handles(t)
    h += [plt.Line2D([], [], ls="", marker="o", ms=5, color=t["ink2"]),
          plt.Line2D([], [], ls="", marker="s", ms=5, color=t["ink2"])]
    labels += ["start", "goal"]
    fig.legend(h, labels, loc="upper right", ncol=5, bbox_to_anchor=(1.0, 1.04))
    fig.tight_layout(h_pad=2.0, w_pad=2.0)
    return fig


def limit_region(ax, t):
    """Outline of the (v, w) commands allowed by all the limits, for v >= 0."""
    v = np.linspace(0.0, V_MAX, 400)
    w_top = np.minimum.reduce([np.full_like(v, W_MAX), (WHEEL_MAX - v) / (0.5 * TRACK),
                               A_LAT_MAX / np.maximum(v, 1e-9)])
    ax.fill_between(v, -w_top, w_top, color=t["band"], alpha=0.05, lw=0)
    ax.plot(v, w_top, color=t["ref"], lw=REF_LINE)
    ax.plot(v, -w_top, color=t["ref"], lw=REF_LINE)
    ax.plot([V_MAX, V_MAX], [-w_top[-1], w_top[-1]], color=t["ref"], lw=REF_LINE)
    # Label the bounds that shape the upper edge. With the default limits the
    # wheel-speed bound lies outside the other two and never binds.
    ax.text(0.05, W_MAX + 0.04, "yaw rate", fontsize=8, color=t["ink2"], va="bottom")
    ax.text(0.83, A_LAT_MAX / 0.83 + 0.08, "lateral\nacceleration", fontsize=8,
            color=t["ink2"], va="bottom")


def fig_limits(data, theme):
    t = style(theme)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.0), sharey=True)
    for ax, key in zip(axes, ["mpc", "rpp"]):
        limit_region(ax, t)
        for name in SCENARIOS:
            d = data[name][key]
            ax.plot(d["v_cmd"], d["w_cmd"], color=t[key], lw=0.9, alpha=0.85)
        ax.set_xlim(-0.02, 1.12)
        ax.set_ylim(-1.75, 1.95)
        ax.set_xlabel("linear velocity command [m/s]")
        tidy(ax)
    axes[0].set_ylabel("yaw rate command [rad/s]")
    axes[0].set_title("MPC: drives each curve on the limit")
    axes[1].set_title("RPP: its regulation caps the yaw rate at 0.8 rad/s")
    h, labels = legend_handles(t, path=False)
    h.append(plt.Line2D([], [], color=t["ref"], lw=REF_LINE))
    labels.append("limits of the robot")
    fig.legend(h, labels, loc="upper right", ncol=3, bbox_to_anchor=(1.0, 1.07))
    fig.tight_layout(w_pad=2.0)
    return fig


def fig_timing(data, theme):
    t = style(theme)
    us = np.concatenate([data[name]["mpc"]["compute_us"][1:] for name in SCENARIOS])
    iters = np.concatenate([data[name]["mpc"]["qp_iterations"][1:] for name in SCENARIOS])
    ms = us / 1000.0
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.4), gridspec_kw={"width_ratios": [1.6, 1]})

    ax = axes[0]
    bins = np.logspace(np.log10(0.05), np.log10(80), 60)
    ax.hist(ms, bins=bins, color=t["mpc"], edgecolor=t["surface"], linewidth=0.6)
    ax.set_xscale("log")
    ax.axvline(50, color=t["ref"], lw=REF_LINE, ls=(0, (4, 2)))
    ax.text(46, 0.95, "control period\n50 ms", transform=ax.get_xaxis_transform(),
            ha="right", va="top", fontsize=8, color=t["ink2"])
    ax.set_xticks([0.1, 1, 10, 50])
    ax.set_xticklabels(["0.1", "1", "10", "50"])
    ax.set_xlabel("time per control period [ms], log scale")
    ax.set_ylabel("control periods")
    ax.set_title(f"MPC compute time: median {np.median(ms):.2f} ms, "
                 f"99th percentile {np.percentile(ms, 99):.2f} ms")
    tidy(ax)

    ax = axes[1]
    values, counts = np.unique(iters.astype(int), return_counts=True)
    ax.bar(values, counts, width=0.7, color=t["mpc"])
    ax.set_xlabel("interior-point iterations per period")
    ax.set_ylabel("control periods")
    ax.set_xticks(values)
    ax.set_title(f"QP iterations: median {int(np.median(iters))}")
    ax.grid(axis="x", visible=False)
    tidy(ax)
    fig.tight_layout(w_pad=2.5)
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("csv_dir")
    ap.add_argument("out_dir")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    data = {}
    for name in SCENARIOS:
        base = os.path.join(args.csv_dir, name)
        data[name] = {"path": load(f"{base}_path.csv"), "mpc": load(f"{base}_mpc.csv"),
                      "rpp": load(f"{base}_rpp.csv"), "pred": load(f"{base}_mpc_pred.csv")}
    summary = load(os.path.join(args.csv_dir, "summary.csv"))

    figures = {
        "hairpin": lambda th: fig_hairpin(data["hairpin"], summary, th),
        "scenarios": lambda th: fig_scenarios(data, summary, th),
        "limits": lambda th: fig_limits(data, th),
        "timing": lambda th: fig_timing(data, th),
    }
    for name, make in figures.items():
        for theme in THEMES:
            print(save(make(theme), args.out_dir, name, theme))


if __name__ == "__main__":
    main()
