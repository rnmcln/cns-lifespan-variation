"""Figures 1 to 3 and the four supplementary figures.

Figure 1: years of life lost under national and common references, with the percentage change in
each country's rate. Figure 2: size of the gap
between the two countries of every pair under each reference, with reversed pairs marked.
Figure 3: rank sensitivity to the reference across nine causes. Figure S1: the reference effect
on YLL per death across nine causes. Figure S2: reduction in life disparity by country.
Figure S3: age-specific contributions. Figure S4: age contributions under both removal
orderings, by country.

Design (version 1.6.0): minimal ink, monospace type, thin rules, no gridlines, no enclosing
boxes, no legends (series are labelled directly), Nord colours: polar-night ink, one muted frost
blue for comparison marks and one aurora red accent. Vector PDF is the primary output; PNG is
written at 600 dpi for convenience. Figures are drawn at the 170 mm BMC full-page width with no
text smaller than 7 pt.
"""
import pandas as pd, numpy as np, matplotlib, json
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from engine import KEYS

INK = "#2E3440"      # Nord0: text and point estimates
RULE = "#4C566A"     # Nord3: axis lines, interval whiskers, secondary text
FAINT = "#D8DEE9"    # Nord4: connectors, bands, reference lines
BLUE = "#5E81AC"     # Nord10: comparison marks
ACC = "#BF616A"      # Nord11: single accent for marks
ACC_TXT = "#A3444E"  # darker shade of the accent for text (4.5:1 on white)

plt.rcParams.update({
    "font.family": "monospace",
    "font.monospace": ["DejaVu Sans Mono", "Menlo", "Consolas", "Liberation Mono"],
    "mathtext.fontset": "dejavusans",
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.edgecolor": RULE, "axes.linewidth": 0.5,
    "xtick.color": RULE, "ytick.color": RULE,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "text.color": INK, "axes.labelcolor": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": False, "legend.frameon": False,
    "figure.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

NAME = {"AT":"Austria","BE":"Belgium","BG":"Bulgaria","HR":"Croatia","CZ":"Czechia",
"DK":"Denmark","EE":"Estonia","FI":"Finland","FR":"France","DE":"Germany","EL":"Greece",
"HU":"Hungary","IS":"Iceland","IE":"Ireland","IT":"Italy","LV":"Latvia","LT":"Lithuania",
"LU":"Luxembourg","NL":"Netherlands","NO":"Norway","PL":"Poland","PT":"Portugal",
"SK":"Slovakia","SI":"Slovenia","ES":"Spain","SE":"Sweden","CH":"Switzerland",
"UK":"United Kingdom"}

S = pd.read_csv("country_summary_all.csv")
P = S[(S.frame == "primary_2012_2018") & (S.sex == "T")].set_index("geo")
P = P.join(pd.read_csv("official_reference_country.csv").set_index("geo")[["asyr_off", "ypd_off"]])
U = pd.read_csv("uncertainty_country.csv").set_index("geo")
CS = pd.read_csv("contrib_symmetric.csv")
J = json.load(open("RESULTS.json"))

MM = 1 / 25.4
# label offsets in points, chosen after inspecting the rendered figures
LABEL_OFFSETS = {"HU": (-4, 2), "CZ": (4, -4), "HR": (-4, 4), "EL": (-4, -5), "LU": (4, -6), "BG": (4, -5)}
CAUSE_OFFSETS = {("mad", "Transport accidents"): (-4, -3), ("mad", "Intentional self-harm"): (-4, 4),
                 ("mad", "Chronic liver disease"): (-4, 4), ("mad", "Malignant CNS neoplasms"): (4, -4),
                 ("mad", "Ischaemic heart disease"): (-4, -4), ("mad", "Cerebrovascular disease"): (-4, 5),
                 ("mad", "Dementia"): (-4, 0), ("noise_ratio", "Malignant CNS neoplasms"): (-5, 0)}



def save(fig, stem, extra=None, tight=True):
    # matplotlib stamps a wall-clock /CreationDate into PDF output, which would make the
    # figures differ byte for byte between otherwise identical runs. Fixing it keeps the
    # declared outputs reproducible.
    # bbox_inches="tight" crops to drawn content, and a label placed over the blank part
    # of an axes with hidden spines is not part of that content, so text set outside the
    # plotted data would be cropped unless it is declared here.
    kw = {"bbox_extra_artists": extra} if extra else {}
    if not tight:
        # a figure whose labels are positioned inside the axes is emitted at its declared
        # size; cropping to drawn content would cut a label sitting over the blank part of
        # an axes with hidden spines, which is not part of that content
        kw = {"bbox_inches": None}
    fig.savefig(stem + ".pdf", metadata={"CreationDate": None}, **kw)
    fig.savefig(stem + ".png", **kw)
    plt.close(fig)


# --------------------------------------------------------- Figure 2: life disparity
d = U.join(P[["below"]]).sort_values("ded")
xmax = float(np.ceil(d.dhi.max() * 1000) / 1000) + 0.004
fig, ax = plt.subplots(figsize=(140 * MM, 150 * MM))
y = np.arange(len(d))
ax.axvline(0, color=FAINT, lw=0.5, zorder=1)
ax.hlines(y, d.dlo, d.dhi, color=RULE, lw=0.7, zorder=2)
ax.scatter(d.ded, y, s=9, facecolors="white", edgecolors=INK, linewidths=0.7, zorder=3)
lab_x = -0.0035
for i, g in enumerate(d.index):
    ax.text(lab_x, i, NAME[g], ha="right", va="center", fontsize=7, color=INK)
    ax.text(xmax, i, f"{100 * d.below[g]:.0f}", ha="right", va="center", fontsize=7, color=INK)
ax.text(xmax, len(d) - 0.1, "% below $a^{\\dagger}$", ha="right", va="center", fontsize=7, color=RULE)
ax.set_yticks([])
ax.set_ylim(-1, len(d) + 0.7)
ax.set_xlim(-0.005, xmax)
ax.set_xticks([0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12])
ax.set_xlabel("reduction in life disparity $e^{\\dagger}$ (years)")
for s in ["left", "top", "right"]:
    ax.spines[s].set_visible(False)
save(fig, "figS2_life_disparity")
assert d.dhi.max() < xmax, "interval clipped"

# ------------------------------------------------- Figure 3: age-specific contributions
piv = CS.pivot_table(index="geo", columns="k", values="sym", aggfunc="mean").reindex(columns=KEYS)
x = np.arange(21)
med, q1, q3 = piv.median(axis=0), piv.quantile(.25), piv.quantile(.75)
fig, ax = plt.subplots(figsize=(140 * MM, 68 * MM))
ax.axhline(0, color=RULE, lw=0.5, zorder=1)
ax.fill_between(x, q1, q3, color=FAINT, lw=0, zorder=2)
ax.plot(x, med, color=INK, lw=0.9, zorder=3)
thr = KEYS.index("80-84") - 0.5   # the boundary at exact age 80
ax.axvline(thr, color=ACC, lw=0.6, ls=(0, (3, 2)), zorder=2)
ax.text(thr - 0.3, q3.max() * 0.95, "median $a^{\\dagger}$", fontsize=7,
        color=ACC_TXT, ha="right", va="top")
ax.set_xticks(x[::2])
ax.set_xticklabels([KEYS[i] for i in x[::2]], rotation=45, ha="right")
ax.set_xlabel("age group (years)")
ax.set_ylabel("contribution to the reduction\nin $e^{\\dagger}$ (years)")
ax.set_xlim(-0.6, 20.6)
save(fig, "figS3_age_contributions")

# ------------------------------------------------------- Figure 1: reference dependence
# Each country is one point: its age-standardised YLL rate under its national life table (x) and
# under the GBD 2023 reference (y). The vertical distance from the identity line is the reference
# effect; the dotted rays mark proportional increases of 25% and 50%, so that the proportional
# effect can be read directly and compared between countries.
CEE = ["BG", "HR", "CZ", "EE", "HU", "LV", "LT", "PL", "SK", "SI"]
CHG = pd.read_csv("asyr_change_country.csv").set_index("geo")
d = P[["asyr_nat", "asyr_off"]].copy()
fig, ax = plt.subplots(figsize=(170 * MM, 112 * MM))
x0 = float(np.floor(d.asyr_nat.min() / 10) * 10) - 5
x1 = float(np.ceil(d.asyr_nat.max() / 10) * 10) + 5
y0 = float(np.floor(d.asyr_off.min() / 10) * 10) - 20
y1 = float(np.ceil(d.asyr_off.max() / 10) * 10) + 10
xx = np.array([x0, x1])
for k, lab in ((1.0, "no change"), (1.25, "+25%"), (1.5, "+50%")):
    ax.plot(xx, k * xx, color=RULE, lw=0.6 if k > 1 else 0.5,
            ls=(0, (1, 2)) if k > 1 else "-", zorder=1)
    # label each ray where it leaves the plotting area, just below and right of the line
    xe = min(x1, y1 / k)
    ax.annotate(lab, (xe, k * xe), xytext=(-2, -9), textcoords="offset points", ha="right",
                va="top", fontsize=7, color=RULE)
isc = d.index.isin(CEE)
ax.scatter(d.asyr_nat[~isc], d.asyr_off[~isc], s=16, facecolors=BLUE, edgecolors="white",
           linewidths=0.4, zorder=3)
ax.scatter(d.asyr_nat[isc], d.asyr_off[isc], s=16, facecolors=ACC, edgecolors="white",
           linewidths=0.4, zorder=3)
# sparing labels: the extremes of each axis and of the proportional change, and the two
# countries named in the Discussion
lab = set([d.asyr_nat.idxmax(), d.asyr_nat.idxmin(), d.asyr_off.idxmax(), d.asyr_off.idxmin(),
           CHG.change_gbd_pct.idxmax(), CHG.change_gbd_pct.idxmin(), "HU", "CZ"])
OFF = {g: (4, -1) for g in lab}
OFF.update({k: v for k, v in LABEL_OFFSETS.items() if k in lab})
for g in sorted(lab):
    dx, dy = OFF[g]
    ax.annotate(NAME[g], (d.asyr_nat[g], d.asyr_off[g]), xytext=(dx, dy),
                textcoords="offset points", ha="left" if dx >= 0 else "right", va="center",
                fontsize=7, color=ACC_TXT if g in CEE else INK)
ax.set_xlim(x0, x1)
ax.set_ylim(y0, y1)
ax.set_xlabel("national life table: age-standardised YLL per 100 000")
ax.set_ylabel("GBD 2023 reference:\nage-standardised YLL per 100 000")
# direct group labels in place of a legend
ax.text(0.02, 0.97, "Central and Eastern Europe", transform=ax.transAxes, ha="left", va="top",
        fontsize=8, color=ACC_TXT)
ax.text(0.02, 0.91, "other countries", transform=ax.transAxes, ha="left", va="top", fontsize=8,
        color="#4C6A8F")
save(fig, "fig1_reference_dependence")

# --------------------------------- Figure S2: contributions under both orderings
CA = pd.read_csv("contrib_symmetric.csv")
geos = sorted(P.index, key=lambda g: NAME[g])   # alphabetical by country name
fig, axes = plt.subplots(7, 4, figsize=(170 * MM, 200 * MM), sharex=True, sharey=True)
for a, g in zip(axes.ravel(), geos):
    s = CA[CA.geo == g]
    f = s.pivot_table(index="k", values="fwd", aggfunc="mean").reindex(KEYS).values.ravel()
    r = s.pivot_table(index="k", values="rev", aggfunc="mean").reindex(KEYS).values.ravel()
    a.axhline(0, color=FAINT, lw=0.4)
    a.plot(np.arange(21), f, color=INK, lw=0.7)
    a.plot(np.arange(21), r, color=ACC, lw=0.7, ls=(0, (2, 1.6)))
    a.set_title(NAME[g], fontsize=7, color=INK, pad=2)
    a.tick_params(labelsize=7)
    for sp in ["top", "right"]:
        a.spines[sp].set_visible(False)
for a in axes[-1, :]:
    a.set_xticks([0, 5, 10, 15, 20])
    a.set_xticklabels([KEYS[i] for i in [0, 5, 10, 15, 20]], rotation=45, ha="right",
                      fontsize=7)
fig.supxlabel("age group (years)", fontsize=7, color=INK)
fig.supylabel("contribution to the reduction in $e^{\\dagger}$ (years)", fontsize=7, color=INK)
fig.tight_layout()
save(fig, "figS4_orderings")

# ------------------- Figure S1: reference choice across nine causes
# An aligned two-panel graphic table. Ordering the rows by mean age at death carries the age
# gradient without spending a second spatial dimension on it, and cause names are the row
# labels, so nothing has to be decoded from a legend.
# The common frame of the countries available for every cause, as in Table 5 of the main text,
# so the figure and the table report the same values.
GC = pd.read_csv("generalisation_common.csv").sort_values("mad").reset_index(drop=True)

fig = plt.figure(figsize=(170 * MM, 84 * MM))
gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.25], wspace=0.42,
                      left=0.245, right=0.745, bottom=0.175, top=0.965)
axA, axB = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
rows = np.arange(len(GC))
IS_CNS = ["cns" in c.lower() for c in GC["cause"]]

for ax, xmax, ticks in ((axA, 100, [0, 25, 50, 75, 100]),
                        (axB, 120, [0, 25, 50, 75, 100])):
    ax.set_xlim(-2, xmax)
    ax.set_ylim(len(GC) - 0.5, -0.5)
    ax.set_xticks(ticks)
    ax.tick_params(axis="x", labelsize=7, length=2.5, width=0.5, colors=RULE)
    ax.tick_params(axis="y", length=0)
    for sp in ["top", "right", "left"]:
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(RULE)
    ax.spines["bottom"].set_linewidth(0.5)

# left panel: mean age at death
axA.scatter(GC["mad"], rows, s=13, facecolors=[ACC if c else INK for c in IS_CNS],
            edgecolors="none", zorder=3)
axA.set_yticks(rows)
axA.set_yticklabels(GC["cause"], fontsize=7)
for lab, cns in zip(axA.get_yticklabels(), IS_CNS):
    lab.set_color(ACC_TXT if cns else INK)

# right panel: country range as a thin rule, mean as the dot
for k, r in GC.iterrows():
    col = ACC if IS_CNS[k] else INK
    # smallest effective difference: the row is distinguished by its name and its dots,
    # so the range rule stays the same neutral grey as every other row
    axB.hlines(k, r["infl_lo"], r["infl_hi"], color=RULE, lw=0.6, zorder=2)
    axB.scatter([r["infl_mean"]], [k], s=13, facecolors=col, edgecolors="none", zorder=3)
axB.set_yticks([])

# exact values, so the figure serves as a lookup table as well as a graphic
for k, r in GC.iterrows():
    col = ACC_TXT if IS_CNS[k] else INK
    axA.text(1.10, k, "%.0f" % r["mad"], transform=axA.get_yaxis_transform(),
             ha="right", va="center", fontsize=7, color=col, clip_on=False)
    axB.text(1.03, k, "%.1f (%.1f to %.1f)" % (r["infl_mean"], r["infl_lo"], r["infl_hi"]),
             transform=axB.get_yaxis_transform(), ha="left", va="center",
             fontsize=7, color=col, clip_on=False)

axA.set_xlabel("mean age at death (years)", fontsize=7, color=INK)
axB.set_xlabel("increase in YLL per death (%)", fontsize=7,
               color=INK)
save(fig, "figS1_reference_gradient", tight=False)

# --------------------------- Figure 2: size of the gaps between countries in each pair
# Each pair is oriented so that its gap under the national reference is positive; its gap under
# the GBD 2023 reference then has the same sign if the ordering is kept and the opposite sign if
# it reverses. Reversed pairs therefore lie below the horizontal rule.
RP = pd.read_csv("reversal_pairs.csv")
sgn = np.sign(RP.asyr_nat_1 - RP.asyr_nat_2)
xg = RP.gap_nat_rel_pct
yg = sgn * (RP.asyr_gbd_1 - RP.asyr_gbd_2) / ((RP.asyr_gbd_1 + RP.asyr_gbd_2) / 2) * 100
rev = RP.reversed.values
stab = rev & (RP.p_reversal_recurs.values >= 0.95)
RV = json.load(open("REVERSALS.json"))["nat_vs_gbd"]
fig, ax = plt.subplots(figsize=(120 * MM, 92 * MM))
ax.axhline(0, color=RULE, lw=0.5, zorder=1)
ax.scatter(xg[~rev], yg[~rev], s=5, facecolors="white", edgecolors=RULE, linewidths=0.45,
           zorder=2)
ax.scatter(xg[rev & ~stab], yg[rev & ~stab], s=6, facecolors="white", edgecolors=ACC,
           linewidths=0.6, zorder=3)
ax.scatter(xg[stab], yg[stab], s=6, facecolors=ACC, edgecolors=ACC, linewidths=0.6, zorder=4)
xm = float(RP.loc[rev, "gap_nat_rel_pct"].max())
ax.axvline(xm, color=FAINT, lw=0.5, ls=(0, (3, 2)), zorder=1)
ax.set_xlim(0, float(np.ceil(xg.max() / 10) * 10))
ylo = float(np.floor(yg.min() / 5) * 5)
ax.set_ylim(ylo, float(np.ceil(yg.max() / 10) * 10))
ax.set_xlabel("gap between the two countries under the national reference (% of pair mean)")
ax.set_ylabel("gap under the GBD 2023 reference\n(% of pair mean; negative if reversed)")
ax.text(xm + 0.8, ylo + 0.6, "largest gap reversed: %.1f%%" % xm, fontsize=7, color=RULE,
        ha="left", va="bottom")
# placed in the empty lower right of the panel, below the zero rule, where no pair falls
ax.text(1.0, float(np.ceil(yg.max() / 10) * 10) - 1, "ordering kept: %d pairs (above the rule)"
        % (len(RP) - rev.sum()), fontsize=7, color=RULE, ha="left", va="top")
assert not ((xg > 30) & (yg.between(0, 6))).any(), "label would overlie data"
ax.text(xm + 0.8, -1.2, "ordering reversed: %d pairs, %d filled\n(reversal recurs in at least 95%%"
        " of perturbation replicates)" % (rev.sum(), stab.sum()), fontsize=7, color=ACC_TXT,
        ha="left", va="top", linespacing=1.15)
assert stab.sum() == RV["rev_recur_ge95"] and rev.sum() == RV["n_pairs_reversed"]
save(fig, "fig2_reversal_gaps")

# ------------------------------- Figure 3: magnitude and comparative sensitivity, nine causes
# Panel a: the median increase in the age-standardised rate against mean age at death (magnitude
# sensitivity). Panel b: the share of country pairs reversed against the ratio of the
# between-country spread of the reference effect to the spread of the national rates
# (comparative sensitivity). The causes with the largest increases are not those whose
# orderings change.
RC = pd.read_csv("rank_by_cause.csv").sort_values("mad").reset_index(drop=True)
SHORT = {"Perinatal conditions": "perinatal", "Transport accidents": "transport",
         "Intentional self-harm": "self-harm", "Chronic liver disease": "liver disease",
         "Malignant CNS neoplasms": "CNS neoplasms", "Lung cancer": "lung cancer",
         "Ischaemic heart disease": "ischaemic heart", "Cerebrovascular disease": "cerebrovascular",
         "Dementia": "dementia"}
IS_CNS = (RC.icd == "C70-C72").values
fig, (axA, axB) = plt.subplots(1, 2, figsize=(170 * MM, 78 * MM))
fig.subplots_adjust(wspace=0.32, left=0.085, right=0.975, bottom=0.17, top=0.93)
for ax, xc, yc, xl, yl in ((axA, "mad", "asyr_chg_median", "mean age at death (years)",
                            "median increase in rate (%)"),
                           (axB, "noise_ratio", "pct_pairs_reversed",
                            "ratio of between-country SDs",
                            "country pairs reversed (%)")):
    ax.scatter(RC[xc][~IS_CNS], RC[yc][~IS_CNS], s=16, facecolors=BLUE, edgecolors="white",
               linewidths=0.4, zorder=3)
    ax.scatter(RC[xc][IS_CNS], RC[yc][IS_CNS], s=16, facecolors=ACC, edgecolors="white",
               linewidths=0.4, zorder=3)
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)
    ax.margins(0.08)
    if ax is axB:
        # the seven causes with ratios below 0.25 lie close together: their names are stacked
        # in a column to the right, joined to their points by thin leaders, in point order
        cl = RC[RC.noise_ratio < 0.25].sort_values("pct_pairs_reversed")
        ys = 0.9 + 1.15 * np.arange(len(cl))
        for (k, r), yl in zip(cl.iterrows(), ys):
            ax.annotate(SHORT[r["cause"]], (r[xc], r[yc]), xytext=(0.27, yl), textcoords="data",
                        ha="left", va="center", fontsize=7, color=INK,
                        arrowprops=dict(arrowstyle="-", color=RULE, lw=0.4, shrinkA=1, shrinkB=2))
    for k, r in RC.iterrows():
        if ax is axB and r["noise_ratio"] < 0.25:
            continue
        dx, dy = CAUSE_OFFSETS.get((xc, r["cause"]), (4, 0))
        ax.annotate(SHORT[r["cause"]], (r[xc], r[yc]), xytext=(dx, dy), textcoords="offset points",
                    ha="left" if dx >= 0 else "right", va="center", fontsize=7,
                    color=ACC_TXT if IS_CNS[k] else INK)
axA.set_xlim(-5, 100)
axA.set_ylim(0, 95)
axB.set_xlim(0, 0.72)
axB.set_ylim(0, 19.5)
for ax, l in ((axA, "a"), (axB, "b")):
    ax.text(-0.16, 1.04, l, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")
save(fig, "fig3_cause_rank_sensitivity")

print("figures written")
