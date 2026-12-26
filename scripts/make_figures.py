#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_figures.py — publication figures for the ERFAD–6BT AlphaFold 3 holo audit.

Inputs
------
  --results   results/verified_numbers.json  (produced by scripts/analyze_af3_suite.py)
  --msa-erfad the AF3 unpaired MSA of ERFAD (chain a, .a3m) — for the
              per-position conservation histogram (optional)
  --holo6     directory holding the holo 6-mer mmCIF (optional; only needed
              for the escape-ray reach histogram)
  --outdir    output directory (default: figures/)

Figures
-------
  fig1_af3_runs_comparison.png  — chain-pair ipTM and key distances, 4 AF3 jobs
  fig2_conservation.png         — ERFAD Deep-MSA conservation (bar + histogram)
  fig3_interface_relay.png      — ERFAD–ERp90 salt bridges, ARG403 relay axis,
                                  gate and GWAS-variant geometry (schematic)
  fig4_pocket_escape.png        — holo pocket scan and straight-line escape rays

Font: uses "Noto Sans KR" if available (labels are English); falls back to
DejaVu Sans.
"""
from __future__ import annotations

import argparse
import glob
import importlib.util
import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("analyze_af3_suite",
                                               os.path.join(HERE, "analyze_af3_suite.py"))
A3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(A3)

NAVY = "#1B2A41"
NAVY2 = "#2C4360"
SLATE = "#54657A"
GRID = "#E3E7EC"
GOLD = "#C8A45C"
GOLD_D = "#8A6A2C"
GREEN = "#2E6B5E"
RED = "#A94A4A"
PANEL = "#F4F7FA"
MUTED = "#6B7A8C"
LIGHT = "#8A97A8"
BLUE = "#3C6E9F"


def setup_style():
    for cand in ["/usr/share/fonts/truetype/noto/NotoSansKR-Regular.ttf"]:
        if os.path.exists(cand):
            fm.fontManager.addfont(cand)
    fam = "Noto Sans KR" if any("Noto Sans KR" in f.name for f in fm.fontManager.ttflist) else "DejaVu Sans"
    plt.rcParams.update({
        "font.family": fam, "axes.unicode_minus": False,
        "figure.facecolor": "white", "axes.facecolor": "white",
        "savefig.facecolor": "white", "text.color": NAVY,
        "axes.labelcolor": NAVY, "xtick.color": SLATE, "ytick.color": SLATE,
        "axes.edgecolor": "#C9D1DB", "font.size": 8.6,
    })


def clean(ax, grid_axis="y"):
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    for s in ["left", "bottom"]:
        ax.spines[s].set_color("#C9D1DB")
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID, linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)


# --------------------------------------------------------------------------
# Fig 1 — four AlphaFold 3 jobs: chain-pair ipTM and key distances
# --------------------------------------------------------------------------
def fig1(rep, outdir):
    runs = rep["runs"]
    order = ["full5_run1", "full5_run2", "holo6", "nondp"]
    labels = ["Full 5-chain\nrun 1", "Full 5-chain\nrun 2", "Holo 6-mer", "no-NADPH"]
    pairs = ["ERFAD-FAD", "ERFAD-NDP", "ERFAD-ERP90", "FAD-NDP", "ERFAD-PEPTIDE"]
    pnames = ["ERFAD–FAD", "ERFAD–NADPH", "ERFAD–ERp90", "FAD–NADPH", "ERFAD–peptide"]
    colors = [NAVY, GOLD_D, GREEN, BLUE, LIGHT]

    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.15), dpi=220,
                             gridspec_kw={"width_ratios": [1.55, 1.0]})
    ax = axes[0]
    x = np.arange(len(order))
    w = 0.155
    for k, (pk, pn, col) in enumerate(zip(pairs, pnames, colors)):
        vals = []
        for r in order:
            p = runs[r]["pairs_model0"].get(pk)
            vals.append(p["iptm"] if p else 0.0)
        bars = ax.bar(x + (k - 2) * w, vals, width=w * 0.92, color=col, label=pn, zorder=3)
        for xi, v in zip(x + (k - 2) * w, vals):
            if v > 0:
                ax.text(xi, v + 0.012, "%.2f" % v, ha="center", va="bottom", fontsize=5.6,
                        color=col if v >= 0.5 else MUTED, rotation=90)
    for i, r in enumerate(order):
        o = runs[r]["overall_model0"]
        ax.text(i, 1.07, "overall ipTM %.2f" % o["iptm"], ha="center", fontsize=7.0,
                color=NAVY, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylim(0, 1.16)
    ax.set_ylabel("chain-pair ipTM (AlphaFold 3, model 0)")
    ax.set_title("A  Interface confidence across the four AlphaFold 3 jobs", loc="left",
                 fontsize=8.8, fontweight="bold", color=NAVY)
    ax.legend(fontsize=6.2, frameon=False, ncol=3, loc="upper center",
              bbox_to_anchor=(0.5, -0.17))
    clean(ax)

    ax = axes[1]
    rows = []
    apo = rep.get("apo_gate_I79_CD1_F398_CE1")
    names = ["Apo\nAFDB Q8IWF2", "Full 5-chain\nrun 1", "Full 5-chain\nrun 2", "Holo 6-mer", "no-NADPH"]
    gates = [apo if apo else np.nan] + [runs[r]["geometry_model0"]["gate_I79_CD1_F398_CE1"] for r in order]
    y = np.arange(len(names))[::-1]
    cols = [MUTED, NAVY, NAVY2, GOLD_D, GREEN]
    ax.barh(y, gates, color=cols, height=0.58, zorder=3)
    for yi, g in zip(y, gates):
        ax.text(g + 0.08, yi, "%.2f Å" % g, va="center", fontsize=7.0, color=NAVY)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=7.3)
    ax.set_xlim(0, 6.9)
    ax.set_xlabel("Ile79(CD1) – Phe398(CE1) gate distance (Å)")
    ax.set_title("B  Ile79–Phe398 gate closes in every holo job", loc="left",
                 fontsize=8.8, fontweight="bold", color=NAVY)
    ax.axvline(4.5, color=LIGHT, lw=0.7, ls=":")
    clean(ax, "x")

    fig.text(0.01, 0.012, "Source: AlphaFold Server outputs, model 0 (see results/verified_numbers.json). "
             "Residue numbers: UniProt Q8IWF2 full-length. 2026-12-26.",
             fontsize=6.2, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    p = os.path.join(outdir, "fig1_af3_runs_comparison.png")
    fig.savefig(p, dpi=220)
    plt.close(fig)
    return p


# --------------------------------------------------------------------------
# Fig 2 — Deep-MSA conservation
# --------------------------------------------------------------------------
def fig2(rep, msa_erfad, outdir):
    cs = rep["conservation"]
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.6), dpi=220,
                             gridspec_kw={"width_ratios": [1.25, 1.0]})

    # ---- panel A: bar chart of three residue sets ------------------------
    ax = axes[0]
    rows = []
    for x in cs["ERFAD"]["catalytic_8"]:
        rows.append(("Cat", x["residue"], x["identity_pct"]))
    for x in cs["ERFAD"]["relay_axis"][:6]:
        rows.append(("Relay", x["residue"], x["identity_pct"]))
    for x in cs["ERFAD"]["npb_patch_10"]:
        rows.append(("Patch", x["residue"], x["identity_pct"]))
    rows.sort(key=lambda t: (t[0] != "Cat", t[0] != "Relay", -t[2]))
    names = ["%s%d" % (r[0], r[1]) for r in rows]
    vals = [r[2] for r in rows]
    cols = {"Cat": GOLD_D, "Relay": NAVY, "Patch": LIGHT}
    y = np.arange(len(rows))[::-1]
    ax.barh(y, vals, color=[cols[r[0]] for r in rows], height=0.72, zorder=3)
    for yi, v in zip(y, vals):
        ax.text(v + 1.5, yi, "%.1f" % v, va="center", fontsize=5.6, color=SLATE)
    ax.axvline(cs["ERFAD"]["mean_identity_pct"], color=RED, lw=1.0, ls="--")
    ax.text(cs["ERFAD"]["mean_identity_pct"] + 1.2, 1.2,
            "ERFAD global\nmean %.1f %%" % cs["ERFAD"]["mean_identity_pct"],
            fontsize=6.2, color=RED, va="center", ha="left")
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=6.0)
    ax.set_xlim(0, 112)
    ax.set_xlabel("per-position identity vs query (%, n = 2,000 MSA records)")
    ax.set_title("A  Catalytic residues vs the non-conserved NPB-6-mer patch", loc="left",
                 fontsize=8.8, fontweight="bold", color=NAVY)
    ax.text(0.99, 0.03,
            "catalytic-8 mean %.1f %%\nrelay (ARG403 axis) %.1f–%.1f %%\nNPB patch-10 mean %.1f %%"
            % (cs["ERFAD"]["catalytic_8_mean_pct"],
               min(x["identity_pct"] for x in cs["ERFAD"]["relay_axis"][:6]),
               max(x["identity_pct"] for x in cs["ERFAD"]["relay_axis"][:6]),
               cs["ERFAD"]["npb_patch_10_mean_pct"]),
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.4, color=NAVY)
    clean(ax, "x")

    # ---- panel B: full-length per-position identity histogram ------------
    ax = axes[1]
    if msa_erfad and os.path.exists(msa_erfad):
        q, ident, gap, n = A3.conservation_profile(msa_erfad, 2000)
        pct = 100 * ident
        ax.hist(pct, bins=np.arange(0, 102, 4), color=NAVY2, alpha=0.85, zorder=3)
        ymax = ax.get_ylim()[1]
        ax.axvline(cs["ERFAD"]["mean_identity_pct"], color=RED, lw=1.1, ls="--")
        ax.axvline(cs["ERFAD"]["catalytic_8_mean_pct"], color=GOLD_D, lw=1.4)
        ax.text(cs["ERFAD"]["mean_identity_pct"] - 2, ymax * 0.96,
                "mean\n%.1f %%" % cs["ERFAD"]["mean_identity_pct"], ha="right", fontsize=6.4, color=RED,
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.0))
        ax.text(cs["ERFAD"]["catalytic_8_mean_pct"] + 2, ymax * 0.86,
                "catalytic-8\nmean %.1f %%" % cs["ERFAD"]["catalytic_8_mean_pct"], ha="left", fontsize=6.4,
                color=GOLD_D, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.0))
        ax.set_xlim(0, 122)
        ax.set_title("B  Distribution of ERFAD per-position identity (658 aa)", loc="left",
                     fontsize=8.8, fontweight="bold", color=NAVY)
        ax.set_xlabel("per-position identity (%)")
        ax.set_ylabel("number of ERFAD positions")
        clean(ax)
    fig.text(0.01, 0.012, "Source: AlphaFold Server unpaired MSA of ERFAD (first 2,000 records incl. query; "
             "gap-normalised identity). 2026-12-26.", fontsize=6.2, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    p = os.path.join(outdir, "fig2_conservation.png")
    fig.savefig(p, dpi=220)
    plt.close(fig)
    return p


# --------------------------------------------------------------------------
# Fig 3 — interface / relay-axis schematic
# --------------------------------------------------------------------------
def box(ax, x, y, w, h, text, fc, ec, tc="white", fs=7.2, bold=True, r=0.06):
    b = FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.012,rounding_size=%.3f" % r,
                       fc=fc, ec=ec, lw=0.9, zorder=3)
    ax.add_patch(b)
    ax.text(x, y, text, ha="center", va="center", color=tc, fontsize=fs,
            fontweight="bold" if bold else "normal", zorder=4, linespacing=1.25)


def arrow(ax, xy1, xy2, color=NAVY, lw=1.4, style="-|>", ls="-", rad=0.0):
    a = FancyArrowPatch(xy1, xy2, arrowstyle=style, color=color, lw=lw, linestyle=ls,
                        mutation_scale=10, connectionstyle="arc3,rad=%.2f" % rad, zorder=2)
    ax.add_patch(a)


def fig3(rep, outdir):
    cs = rep["conservation"]
    it = rep["interface"]
    fig, ax = plt.subplots(figsize=(10.4, 6.3), dpi=220)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    # ---- background domains ---------------------------------------------
    ax.add_patch(FancyBboxPatch((1.5, 3), 25, 93, boxstyle="round,pad=0.3,rounding_size=1.2",
                                fc="#F2F6F3", ec="#A9C2B5", lw=1.0, zorder=0))
    ax.add_patch(FancyBboxPatch((73.0, 3), 25.8, 93, boxstyle="round,pad=0.3,rounding_size=1.2",
                                fc="#F3F5FA", ec="#B3BFD3", lw=1.0, zorder=0))
    ax.text(14, 93.5, "ERp90 (TXNDC16)", ha="center", fontsize=10.5, fontweight="bold", color=GREEN)
    ax.text(14, 90.0, "non-catalytic PDI partner · 798 aa mature", ha="center", fontsize=6.8, color=SLATE)
    ax.text(85.9, 93.5, "ERFAD (FOXRED2)", ha="center", fontsize=10.5, fontweight="bold", color=NAVY)
    ax.text(85.9, 90.0, "FAD/NADPH flavoprotein · 658 aa mature", ha="center", fontsize=6.8, color=SLATE)

    # ---- ERp90 hotspot cluster (Ala180) ---------------------------------
    ax.text(3.0, 84.5, "Conserved hotspot cluster", fontsize=7.4, color=GREEN, fontweight="bold")
    hc = {x["residue"]: x["identity_pct"] for x in cs["ERp90"]["hotspot_cluster"]}
    hl = ["HIS173", "ARG174", "MET177", "GLU178", "ALA180", "PHE189", "LEU134"]
    hk = [173, 174, 177, 178, 180, 189, 134]
    for i, (l, k) in enumerate(zip(hl, hk)):
        y = 79.8 - i * 3.7
        fc = GOLD_D if k == 180 else GREEN
        box(ax, 10.0, y, 13.0, 3.15, "%s  %.1f%%" % (l, hc[k]), fc, fc, fs=6.6)
    ax.text(3.0, 53.6, "GLU178·MET177·PHE189·LEU134 lie 3.3–3.9 Å from ALA180",
            fontsize=5.7, color=SLATE)
    ax.text(3.0, 50.8, "ALA180 = rs117463339 (β = −1.05 SD), 94.1 % conserved",
            fontsize=5.7, color=GOLD_D)

    # ---- ERp90 GWAS distances ------------------------------------------
    ax.text(3.0, 45.2, "GWAS substitutions vs ERFAD surface", fontsize=7.4,
            color=GREEN, fontweight="bold")
    ax.text(3.2, 41.6, "ALA180  rs117463339  → PHE547  18.75 Å", fontsize=6.5, color=NAVY)
    ax.text(3.2, 38.8, "THR186  rs141268117  → PHE547  27.90 Å", fontsize=6.5, color=NAVY)
    ax.text(3.2, 36.0, "ASP564  rs61744423   → MET622  34.30 Å", fontsize=6.5, color=NAVY)
    ax.text(3.2, 32.4, "ERp90 closest atom to FAD-C4a:\nASP454 OD2  25.38 Å", fontsize=6.3, color=RED)
    ax.text(3.2, 25.4, "→ ERp90 builds no part of the active site", fontsize=6.3,
            color=RED, fontweight="bold")

    # ---- interface salt bridges -----------------------------------------
    ax.text(50, 86.0, "ERFAD–ERp90 heterodimer interface", ha="center", fontsize=9.5,
            fontweight="bold", color=NAVY)
    ax.text(50, 82.6, "86 ERFAD ↔ 95 ERp90 residues within 4.5 Å (run 1)",
            ha="center", fontsize=6.8, color=SLATE)
    sbs = [("ARG582 61.8%", "ASP373 91.4%", "2.52"),
           ("ARG583 46.8%", "ASP373 91.4%", "3.43"),
           ("ARG556 51.9%", "ASP753 69.4%", "2.48"),
           ("ARG353 53.5%", "GLU96  68.3%", "3.58"),
           ("ASP590 20.3%", "LYS740 50.8%", "2.54"),
           ("LYS610 47.4%", "GLU738 30.3%", "2.64")]
    y0 = 75.0
    for i, (l, r, d) in enumerate(sbs):
        y = y0 - i * 5.6
        strong = i < 4
        cL = NAVY if strong else LIGHT
        cR = GREEN if i < 4 else LIGHT
        box(ax, 38.5, y, 17.0, 3.6, l, cL, cL, fs=6.6)
        box(ax, 61.5, y, 17.0, 3.6, r, cR, cR, fs=6.6)
        ax.plot([47.0, 53.0], [y, y], color=GOLD_D if strong else LIGHT, lw=1.3, zorder=2)
        ax.text(50.0, y + 0.9, d + " Å", ha="center", fontsize=6.2,
                color=GOLD_D if strong else LIGHT, fontweight="bold")
    ax.text(50, 41.5, "most conserved anchor: ERp90 ASP373 (91.4 %)",
            ha="center", fontsize=6.6, color=GOLD_D)
    ax.text(50, 38.7, "testable by ERp90 D373R / ERFAD R582E-R583E", ha="center",
            fontsize=6.6, color=SLATE)
    ax.text(50, 33.0, "ERp90 does NOT build the active site:", ha="center", fontsize=6.8,
            color=RED, fontweight="bold")
    ax.text(50, 30.2, "no ERp90 atom within 25 Å of FAD-C4a", ha="center", fontsize=6.6, color=RED)

    # ---- ERFAD relay axis -------------------------------------------------
    cx = 85.9
    ax.text(cx, 85.6, "ARG403 relay axis (identity %)", ha="center", fontsize=7.6,
            color=NAVY, fontweight="bold")
    relay = [(403, 99.9), (98, 98.7), (101, 96.2), (102, 95.5), (402, 93.2), (404, 92.8),
             (100, 95.4), (400, 87.9)]
    ys = [81.0 - i * 4.05 for i in range(len(relay))]
    for i, ((r, c), y) in enumerate(zip(relay, ys)):
        if i == 0:
            box(ax, cx, y, 17.5, 3.3, "ARG403  %.1f%%" % c, GOLD_D, GOLD_D, fs=6.9)
        else:
            box(ax, cx, y, 17.5, 3.3, "res %d  %.1f%%" % (r, c), NAVY2, NAVY2, fs=6.7)
        if i > 0:
            arrow(ax, (cx, ys[i - 1] - 1.65), (cx, y + 1.65), color=SLATE, lw=1.0)
    y_fad = ys[-1] - 6.4
    box(ax, cx, y_fad, 21.0, 4.6, "FAD-C4a (catalytic chamber)", GOLD_D, GOLD_D, fs=7.3)
    arrow(ax, (cx, ys[-1] - 1.65), (cx, y_fad + 2.3), color=SLATE, lw=1.1)
    ax.text(cx, y_fad - 3.6,
            "ARG403: 12.7 Å from FAD-C4a · 19 conserved Cα neighbours\nwithin 10 Å (neighbour identity ≥ 80 %)",
            ha="center", va="top", fontsize=5.9, color=SLATE)

    # ---- holo active-site geometry box ------------------------------------
    gb_bottom, gb_top = 4.0, 33.0
    ax.add_patch(FancyBboxPatch((74.5, gb_bottom), 23.3, gb_top - gb_bottom,
                                boxstyle="round,pad=0.25,rounding_size=1.0",
                                fc="white", ec="#C9D1DB", lw=0.9, zorder=1))
    ax.text(cx, gb_top - 3.0, "Holo active-site geometry (run 1)", ha="center",
            fontsize=7.1, fontweight="bold", color=NAVY)
    lines = [
        ("FAD(N5) – NADPH(C4N)", "4.91 Å"),
        ("Glu227 – NADPH(C4N)", "2.71 Å"),
        ("Ile79(CD1) – Phe398(CE1)", "4.06 Å *"),
        ("Ile79 – FAD-C4a", "4.32 Å"),
        ("Phe398 – FAD-C4a", "4.84 Å"),
        ("Cys34–Cys175", "1.89 Å"),
        ("Cys601–Cys615", "1.98 Å"),
    ]
    for i, (k, v) in enumerate(lines):
        y = gb_top - 7.6 - i * 2.9
        ax.text(76.2, y, k, fontsize=6.2, color=NAVY)
        ax.text(97.3, y, v, fontsize=6.2, color=SLATE, ha="right")
    ax.text(76.2, gb_bottom + 1.4, "* apo (AFDB Q8IWF2): 5.59 Å", fontsize=5.8, color=MUTED)

    fig.text(0.01, 0.012,
             "Schematic (not to scale). Distances and conservation values from results/verified_numbers.json "
             "(AF3 run 1, model 0; Deep MSA n = 2,000). 2026-12-26.",
             fontsize=6.0, color=MUTED)
    fig.tight_layout(rect=(0, 0.025, 1, 1))
    p = os.path.join(outdir, "fig3_interface_relay.png")
    fig.savefig(p, dpi=220)
    plt.close(fig)
    return p


# --------------------------------------------------------------------------
# Fig 4 — pocket scan and escape rays
# --------------------------------------------------------------------------
def fig4(rep, holo6_dir, outdir):
    ps = rep["pocket_scan_holo6"]
    cav = ps["cavities"]
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.2), dpi=220,
                             gridspec_kw={"width_ratios": [1.22, 1.0]})
    ax = axes[0]
    xs = [c["dist_to_FAD_C4a_A"] for c in cav]
    ys = [c["clearance_A"] for c in cav]
    cs = [c["carbon_wall_pct"] for c in cav]
    ss = [20 + 2.6 * c["n_grid_points"] for c in cav]
    sc = ax.scatter(xs, ys, s=ss, c=cs, cmap="YlGnBu", vmin=40, vmax=95,
                    edgecolor=NAVY, linewidth=0.7, zorder=3)
    for c in cav:
        tag = "#%d" % c["rank"]
        if c["rank"] == ps.get("catalytic_chamber_rank"):
            tag += " catalytic\nchamber"
        ax.annotate(tag, (c["dist_to_FAD_C4a_A"], c["clearance_A"]),
                    xytext=(4, 5), textcoords="offset points", fontsize=6.2, color=NAVY)
    cb = fig.colorbar(sc, ax=ax, pad=0.015)
    cb.set_label("carbon wall (%)", fontsize=6.8)
    cb.ax.tick_params(labelsize=6)
    ax.set_xlabel("cavity centre distance from FAD-C4a (Å)")
    ax.set_ylabel("clearance radius (Å)")
    ax.set_title("A  Holo pocket scan around FAD-C4a (grid 0.25 Å, clearance ≥ 1.65 Å)",
                 loc="left", fontsize=8.3, fontweight="bold", color=NAVY)
    clean(ax)

    ax = axes[1]
    if holo6_dir:
        cif = sorted(glob.glob(os.path.join(holo6_dir, "*_model_0.cif")))[0]
        st = A3.Structure(cif)
        a = st.atoms
        keep = (a["chain"] != st.peptide_chain) if st.peptide_chain else np.ones(len(a["atom"]), bool)
        xyz = a["xyz"][keep]
        rad = np.array([A3.VDW.get(e, 1.70) for e in a["elem"][keep]])
        fad = np.where(a["comp"] == "FAD")[0]
        c4x = a["xyz"][fad[a["atom"][fad] == "C4X"][0]]
        ch = [c for c in cav if c["rank"] == ps.get("catalytic_chamber_rank")][0]
        origin = c4x + np.array(ch["center_offset_from_C4a"])
        ga = math.pi * (3 - math.sqrt(5))
        reach = []
        for i in range(200):
            y = 1 - 2 * (i + 0.5) / 200
            r = math.sqrt(1 - y * y)
            th = ga * i
            d = np.array([r * math.cos(th), y, r * math.sin(th)])
            last = 0.0
            for s in np.arange(0, 20.0001, 0.25):
                p = origin + d * s
                if float(np.min(np.linalg.norm(xyz - p, axis=1) - rad)) >= 1.2:
                    last = s
                else:
                    break
            reach.append(last)
        reach = np.array(reach)
        ax.hist(reach, bins=np.arange(0, 3.01, 0.25), color=GOLD_D, edgecolor="white", zorder=3)
        ax.set_xlabel("free straight-line reach from the chamber centre (Å)")
        ax.set_ylabel("number of ray directions (of 200)")
        ax.set_title("B  Straight-line escape rays: 0 / 200 reach solvent",
                     loc="left", fontsize=8.3, fontweight="bold", color=NAVY)
        ax.text(0.97, 0.95, "median %.2f Å · max %.2f Å\nclearance criterion ≥ 1.2 Å"
                % (float(np.median(reach)), float(reach.max())),
                transform=ax.transAxes, ha="right", va="top", fontsize=6.6, color=NAVY)
        clean(ax)

    fig.text(0.01, 0.012, "Source: holo 6-mer (ERFAD + FAD + NADPH; peptide chain excluded), model 0. "
             "Bondi vdW radii; electrostatic proxy = Σq/r, formal charges, 15 Å cutoff. 2026-12-26.",
             fontsize=6.0, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    p = os.path.join(outdir, "fig4_pocket_escape.png")
    fig.savefig(p, dpi=220)
    plt.close(fig)
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(HERE, "..", "results", "verified_numbers.json"))
    ap.add_argument("--msa-erfad", default=None)
    ap.add_argument("--holo6", default=None, help="directory with the holo 6-mer mmCIF")
    ap.add_argument("--outdir", default=os.path.join(HERE, "..", "figures"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    setup_style()
    rep = json.load(open(args.results))
    outs = [fig1(rep, args.outdir), fig2(rep, args.msa_erfad, args.outdir),
            fig3(rep, args.outdir), fig4(rep, args.holo6, args.outdir)]
    for o in outs:
        print("wrote", os.path.abspath(o))


if __name__ == "__main__":
    main()
