#!/usr/bin/env python3
"""Muon analysis of the VETO-only test stand MC (outntuple tree `output`).

One row of `output` = one generated muon (rows with no PMT hit are kept), so
    live time = rows / RATE        (RATE = 3111.4 mu/s into the generation box)
which also holds for any subset of finished chunks.

Panel boxes and the PMT <-> panel-end map come from test/teststand_layout.json
(never from id parity: the +y tube is the odd channel in B1 but the even one in
B2). The `meta` tree's PMT positions are checked against the layout.

Computes
  (a) geometric crossing rate per panel (straight primary track vs scintillator box)
  (b) PE per PMT for muons crossing its panel; A: PE vs x, B: PE vs distance to tube
  (c) panel signal = both PMTs >= N PE; threshold scan; efficiency = signal / crossed
  (d) coincidences: A multiplicity, A 9-fold, A top&bottom, B1/B2 3-fold, group pairs
  (e) middle-panel efficiency given top & bottom signals (A 2..8, B middle)
  (f) zenith-angle distributions of crossing muons

Usage (uproot + matplotlib; on this Mac ~/opt/anaconda3/bin/python):
  python test/analyze_teststand.py OUTDIR INPUT [INPUT ...] [--thr 10] [--tag prod]
INPUT = .root files, directories (all nt_*.root inside, *.tmp skipped) or globs.
Writes OUTDIR/figures/sim_*.png, OUTDIR/tables/sim_*.{csv,md}, OUTDIR/tables/sim_summary.json
"""

import argparse
import csv
import glob
import json
import os
import sys

import numpy as np
import awkward as ak
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("outdir")
ap.add_argument("inputs", nargs="+")
ap.add_argument("--layout", default=os.path.join(HERE, "teststand_layout.json"))
ap.add_argument("--rate", type=float, default=3111.4,
                help="muons/s into the generation box (guan_muon_gen.py --stats)")
ap.add_argument("--flux-h", type=float, default=125.27,
                help="horizontal-plane flux /m2/s (01b_leader_generator_fix.md)")
ap.add_argument("--flux-v", type=float, default=62.25,
                help="vertical-face flux /m2/s per opposite face pair: (RATE - flux_h*A_top)/(A_yz + A_xz) "
                     "of the generation box; checked against the layout box at run time")
ap.add_argument("--thr", type=int, default=10, help="reference PE threshold N (both PMTs >= N)")
ap.add_argument("--scan", default="1,2,3,5,7,10,15,20,30,50,75,100,150,200,300")
ap.add_argument("--tag", default="", help="sample label for titles and file names")
args = ap.parse_args()

FIG = os.path.join(args.outdir, "figures")
TAB = os.path.join(args.outdir, "tables")
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)
SUF = f"_{args.tag}" if args.tag else ""

for f in ("/System/Library/Fonts/AppleSDGothicNeo.ttc",):
    if os.path.exists(f):
        font_manager.fontManager.addfont(f)
plt.rcParams["font.family"] = "Apple SD Gothic Neo"
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["font.size"] = 12
C_A, C_B1, C_B2 = "#1f5fbf", "#2e9e44", "#8fbf3a"
# log-axis labels as plain numbers: mathtext 10^-1 needs U+2212, missing in the Korean font
_orig_set_xscale, _orig_set_yscale = matplotlib.axes.Axes.set_xscale, matplotlib.axes.Axes.set_yscale


def _plain(fmt_axis):
    fmt_axis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))


def _sx(self, v, **kw):
    _orig_set_xscale(self, v, **kw)
    if v == "log":
        _plain(self.xaxis)


def _sy(self, v, **kw):
    _orig_set_yscale(self, v, **kw)
    if v == "log":
        _plain(self.yaxis)


matplotlib.axes.Axes.set_xscale, matplotlib.axes.Axes.set_yscale = _sx, _sy

# ---- input -------------------------------------------------------------------
files = []
for s in args.inputs:
    if os.path.isdir(s):
        files += sorted(glob.glob(os.path.join(s, "nt_*.root")),
                        key=lambda p: int(os.path.basename(p)[3:-5]))
    elif any(c in s for c in "*?["):
        files += sorted(glob.glob(s))
    else:
        files.append(s)
files = [f for f in files if f.endswith(".root")]
if not files:
    sys.exit("no input .root files")

BR = ["mcpdg", "mcx", "mcy", "mcz", "mcu", "mcv", "mcw", "mcke", "scintEdep", "mcPMTID", "mcPMTNPE"]
parts, meta_pos = [], None
for f in files:
    with uproot.open(f) as r:
        parts.append(r["output"].arrays(BR))
        if meta_pos is None and "meta" in r:
            m = r["meta"].arrays(["pmtId", "pmtX", "pmtY", "pmtZ"], library="np")
            meta_pos = np.stack([m["pmtX"][0], m["pmtY"][0], m["pmtZ"][0]], axis=1)
arr = ak.concatenate(parts)
N = len(arr)
LIVE = N / args.rate
assert np.all(np.abs(ak.to_numpy(arr["mcpdg"])) == 13), "non-muon primary"

lay = json.load(open(args.layout))
panels = {p["panel"]: p for p in lay["panels"]}
PN = sorted(panels)
pmt_of = {k: [q for q in lay["pmts"] if q["panel"] == k] for k in PN}
lay_pos = np.array([q["pos"] for q in sorted(lay["pmts"], key=lambda q: q["idx"])])
if meta_pos is not None:
    assert np.allclose(meta_pos, lay_pos, atol=0.01), "meta PMT positions != teststand_layout.json"
GROUP = {k: panels[k]["group"] for k in PN}
A_P = [k for k in PN if GROUP[k] == "A"]
B1_P = [k for k in PN if GROUP[k] == "B1"]
B2_P = [k for k in PN if GROUP[k] == "B2"]
tier_sorted = lambda ks: sorted(ks, key=lambda k: panels[k]["tier"])
A_P, B1_P, B2_P = tier_sorted(A_P), tier_sorted(B1_P), tier_sorted(B2_P)
SAMPLE = (f"{args.tag or 'sample'}: {len(files)} 파일, {N} 뮤온, 라이브타임 {LIVE:.3f} s "
          f"(= {N} / {args.rate} μ/s)")
print("[input]", SAMPLE)

# PE matrix (N x 30)
ids = arr["mcPMTID"]
npe = arr["mcPMTNPE"]
rows = np.repeat(np.arange(N), ak.to_numpy(ak.num(ids)))
PE = np.zeros((N, len(lay["pmts"])))
np.add.at(PE, (rows, ak.to_numpy(ak.flatten(ids))), ak.to_numpy(ak.flatten(npe)))

P0 = np.stack([ak.to_numpy(arr[k]) for k in ("mcx", "mcy", "mcz")], axis=1)
D = np.stack([ak.to_numpy(arr[k]) for k in ("mcu", "mcv", "mcw")], axis=1)
COS = -D[:, 2]


# ---- straight-line crossing of each scintillator box ----------------------------
def crossing(c, h):
    c, h = np.asarray(c, float), np.asarray(h, float)
    lo = np.full(N, 0.0)               # forward only: the muon starts on the box surface
    hi = np.full(N, np.inf)
    for a in range(3):
        d = D[:, a]
        with np.errstate(divide="ignore", invalid="ignore"):
            t1 = (c[a] - h[a] - P0[:, a]) / d
            t2 = (c[a] + h[a] - P0[:, a]) / d
        par = d == 0
        inside = np.abs(P0[:, a] - c[a]) <= h[a]
        tmin = np.where(par, np.where(inside, -np.inf, np.inf), np.minimum(t1, t2))
        tmax = np.where(par, np.where(inside, np.inf, -np.inf), np.maximum(t1, t2))
        lo, hi = np.maximum(lo, tmin), np.minimum(hi, tmax)
    ok = hi > lo
    mid = P0 + D * ((lo + np.where(ok, hi, lo)) / 2)[:, None]
    return ok, np.where(ok, hi - lo, 0.0), mid


X, L, MID = {}, {}, {}
for k in PN:
    X[k], L[k], MID[k] = crossing(panels[k]["center"], panels[k]["half"])


def pair(k):
    """the panel's two PMT ids, A: (+x tip, -x tip); B: (+y tube = A side, -y tube)."""
    q = pmt_of[k]
    ax = 0 if panels[k]["type"] == "A" else 1
    q = sorted(q, key=lambda r: -r["pos"][ax])
    return q[0]["idx"], q[1]["idx"]


def sig(k, n):
    i, j = pair(k)
    return (PE[:, i] >= n) & (PE[:, j] >= n)


def rate(n):
    return n / LIVE, np.sqrt(n) / LIVE


def rate_pairs(masks):
    """rate summed over (panel, muon) pairs; one muon can count in several panels,
    so the error is sqrt(sum m_i^2)/T with m_i = pairs contributed by muon i."""
    m = np.sum(np.asarray(masks, dtype=int), axis=0)
    return m.sum() / LIVE, np.sqrt((m.astype(float) ** 2).sum()) / LIVE


def eff(k, n):
    return (k / n, np.sqrt(max(k / n * (1 - k / n), 0) / n)) if n else (np.nan, np.nan)


def efs(k, n, nd=4):
    """efficiency text; the binomial error vanishes at k = n or 0, so give a 68 % one-sided limit."""
    if n == 0:
        return "-"
    if k == n:
        return f"1 (68 % 하한 {0.32 ** (1 / n):.{nd}f})"
    if k == 0:
        return f"0 (68 % 상한 {1 - 0.32 ** (1 / n):.{nd}f})"
    return fmt(*eff(k, n), nd)


def fmt(v, e, nd=2):
    return f"{v:.{nd}f} ± {e:.{nd}f}"


def write_table(name, header, rows_, title, note=""):
    base = os.path.join(TAB, name + SUF)
    with open(base + ".csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows_)
    with open(base + ".md", "w") as f:
        f.write(f"# {title}\n\n- 입력: {SAMPLE}\n")
        if note:
            f.write(note.strip() + "\n")
        f.write("- 출처: `test/analyze_teststand.py`\n\n")
        f.write("| " + " | ".join(header) + " |\n|" + "---|" * len(header) + "\n")
        for r in rows_:
            f.write("| " + " | ".join(str(c) for c in r) + " |\n")
    print("[tab]", base + ".csv/.md")


def save(fig, name):
    p = os.path.join(FIG, name + SUF + ".png")
    fig.savefig(p, dpi=200, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)
    print("[fig]", p)


def pcolor(k):
    return {"A": C_A, "B1": C_B1, "B2": C_B2}[GROUP[k]]


summary = {"sample": SAMPLE, "rows": N, "live_s": LIVE, "rate_box": args.rate, "thr": args.thr,
           "files": len(files)}

# ---- (a) geometric crossing -----------------------------------------------------
gb = lay["generation_box"]["half"]
_atop = 4 * gb[0] * gb[1] * 1e-6
_aside = (4 * gb[1] * gb[2] + 4 * gb[0] * gb[2]) * 1e-6
JV_CHECK = (args.rate - args.flux_h * _atop) / _aside
assert abs(JV_CHECK - args.flux_v) < 0.05, f"--flux-v {args.flux_v} != box-derived {JV_CHECK:.3f}"
print(f"[check] J_v from box = ({args.rate} - {args.flux_h}*{_atop:.2f}) / {_aside:.2f} = {JV_CHECK:.3f} /m2/s")


def expect_rates(k):
    h = np.array(panels[k]["half"]) * 1e-3
    top = args.flux_h * 4 * h[0] * h[1]
    side = args.flux_v * (4 * h[1] * h[2] + 4 * h[0] * h[2])
    return top, top + side


ra = []
geo = {}
for k in PN:
    n = int(X[k].sum())
    r, e = rate(n)
    area = 4 * panels[k]["half"][0] * panels[k]["half"][1] * 1e-6
    exp, exp2 = expect_rates(k)
    geo[k] = (n, r, e)
    ra.append([k, GROUP[k], panels[k]["tier"], f"{area:.3f}", n, fmt(r, e, 1), f"{exp:.1f}",
               fmt(r / exp, e / exp, 3), f"{exp2:.1f}", fmt(r / exp2, e / exp2, 3), f"{(r - exp2) / e:+.1f}"])
any_cross = np.any([X[k] for k in PN], axis=0)
nany = int(any_cross.sum())
nedep = int((ak.to_numpy(arr["scintEdep"]) > 0).sum())
summary["a"] = {"any_cross": [nany, *rate(nany)], "edep_gt0": [nedep, *rate(nedep)],
                "per_panel": {k: list(v) for k, v in geo.items()}}
write_table("sim_a_geo_rate", ["패널", "그룹", "단", "윗면 면적(m²)", "통과 뮤온 수", "통과율 (Hz)",
                               "기대(윗면만) (Hz)", "통과율 ÷ 기대(윗면만)",
                               "기대(옆면 포함) (Hz)", "통과율 ÷ 기대(옆면 포함)", "(율 − 기대(옆면 포함))/σ"], ra,
            "(a) 패널별 기하학적 통과율 (1차 뮤온 직선 궤적 vs 신틸레이터 상자)",
            note=f"""- 통과 = 직선 궤적이 신틸레이터 상자(라이트가이드 제외)와 만남. 오차 = √n / 라이브타임.
- 기대(윗면만) = 수평면 플럭스 {args.flux_h} /m²/s (01b_leader_generator_fix.md) × 윗면 면적.
- 기대(옆면 포함) = 위 값 + J_v × (마주 보는 옆면 두 쌍 각각의 한 면 면적 합). J_v = (상자 유입률 {args.rate} − {args.flux_h} × 윗면 {_atop:.2f} m²) ÷ 옆면 쌍 면적 {_aside:.2f} m² = {JV_CHECK:.2f} /m²/s (인자 --flux-v {args.flux_v}). 얇은 판 한 장이 생성 상자와 같은 각분포 안에 있다고 보는 근사.
- 하나 이상 패널 통과: {nany}개 = {fmt(*rate(nany), 1)} Hz. 참고: scintEdep > 0 행 {nedep}개 = {fmt(*rate(nedep), 1)} Hz (2차 입자 포함).""")

fig, ax = plt.subplots(figsize=(12, 5.5))
xs = np.arange(len(PN))
r_ = np.array([geo[k][1] for k in PN])
e_ = np.array([geo[k][2] for k in PN])
exp_ = np.array([expect_rates(k)[0] for k in PN])
exp2_ = np.array([expect_rates(k)[1] for k in PN])
ax.bar(xs, r_, yerr=e_, color=[pcolor(k) for k in PN], alpha=0.85, capsize=3, label="MC 통과율 (±1σ)")
ax.step(np.r_[xs - 0.5, xs[-1] + 0.5], np.r_[exp_, exp_[-1]], where="post", color="k", lw=1.6,
        label=f"기대(윗면만): {args.flux_h} /m²/s × 윗면 면적")
ax.step(np.r_[xs - 0.5, xs[-1] + 0.5], np.r_[exp2_, exp2_[-1]], where="post", color="#b00020", lw=1.6, ls="--",
        label=f"기대(옆면 포함): + {args.flux_v} /m²/s × 옆면 쌍 면적")
ax.set_xticks(xs)
ax.set_xticklabels([f"{k}\n{GROUP[k]}" for k in PN])
ax.set_ylabel("기하학적 통과율 (Hz)")
ax.set_xlabel("패널 번호 / 그룹")
ax.set_title(f"(a) 패널별 기하학적 통과율 — {SAMPLE}", fontsize=11.5, loc="left")
ax.legend(loc="upper right")
ax.set_ylim(0, max(r_ + e_) * 1.25)
ax.grid(axis="y", alpha=0.3)
save(fig, "sim_a_geo_rate")

# ---- (b) PE per PMT --------------------------------------------------------------
rng = np.random.default_rng(1)


def boot_median(v, nb=300):
    if len(v) < 2:
        return np.nan
    return np.std([np.median(rng.choice(v, len(v))) for _ in range(nb)])


rb = []
pe_stat = {}
for k in PN:
    for side, i in zip(("+x 팁" if panels[k]["type"] == "A" else "+y(A 쪽)",
                        "-x 팁" if panels[k]["type"] == "A" else "-y"), pair(k)):
        v = PE[X[k], i]
        q = next(q for q in lay["pmts"] if q["idx"] == i)
        m, sm = (v.mean(), v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else (np.nan, np.nan)
        md, smd = (np.median(v), boot_median(v)) if len(v) else (np.nan, np.nan)
        zero = (v == 0).mean() if len(v) else np.nan
        pe_stat[i] = (m, sm, md, smd)
        rb.append([i, k, GROUP[k], side, q["label"], q["sadc_ch"], len(v), fmt(m, sm, 1), fmt(md, smd, 1),
                   efs(int((v >= 1).sum()), len(v)), efs(int((v >= args.thr).sum()), len(v))])
write_table("sim_b_pe_per_pmt", ["PMT id", "패널", "그룹", "끝", "라벨(가정 포함)", "SADC", "통과 뮤온 수",
                                 "평균 PE", "중앙값 PE", "응답률 PE≥1", f"응답률 PE≥{args.thr}"], rb,
            "(b) PMT별 광전자 수 (그 패널을 기하학적으로 지난 뮤온 한정)",
            note="- 평균 오차 = σ/√n, 중앙값 오차 = 부트스트랩 300회 표준편차, 응답률 오차 = 이항. PE = MC 진리 광전자 수(`mcPMTNPE`).\n"
                 "- 끝↔PMT id 대응은 teststand_layout.json의 PMT 위치로 정함(id 짝홀 아님).")

fig, axs = plt.subplots(2, 1, figsize=(13, 9))
for ax, ids_, ttl in ((axs[0], [q["idx"] for q in lay["pmts"] if GROUP[q["panel"]] == "A"], "Type A (PMT id 0–17)"),
                      (axs[1], [q["idx"] for q in lay["pmts"] if GROUP[q["panel"]] != "A"], "Type B (PMT id 18–29)")):
    ids_ = sorted(ids_)
    for i in ids_:
        k = next(q["panel"] for q in lay["pmts"] if q["idx"] == i)
        m, sm, md, smd = pe_stat[i]
        ax.errorbar(i, m, yerr=sm, fmt="o", color=pcolor(k), ms=6, capsize=2)
        ax.errorbar(i, md, yerr=smd, fmt="_", color="k", ms=12, mew=2, capsize=0)
    ax.plot([], [], "o", color="gray", label="평균 (±σ/√n)")
    ax.plot([], [], "_", color="k", ms=12, mew=2, label="중앙값 (±부트스트랩)")
    ax.set_xticks(ids_)
    ax.set_xticklabels([f"{i}\n({next(q['panel'] for q in lay['pmts'] if q['idx'] == i)})" for i in ids_], fontsize=9)
    ax.set_ylim(0, None)
    ax.set_ylabel("광전자 수 (패널 통과 뮤온)")
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right")
    ax.set_title(ttl, loc="left", fontsize=12)
axs[1].set_xlabel("PMT id (괄호: 패널)")
fig.suptitle(f"(b) PMT별 PE (선형 축, 0부터) — 파랑 A, 초록 B1, 연두 B2 — {SAMPLE}", fontsize=11.5)
fig.tight_layout()
save(fig, "sim_b_pe_per_pmt")


def profile(x, y, edges):
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        s = (x >= a) & (x < b)
        v = y[s]
        out.append((v.mean(), v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else (np.nan, np.nan))
    return np.array(out)


# A: PE vs muon x (panel mid-plane), summed over A panels and per panel
edges = np.linspace(-1250, 1250, 11)
cen = (edges[:-1] + edges[1:]) / 2
fig, axs = plt.subplots(1, 2, figsize=(15, 5.5))
xs_all, pp_all, pm_all = [], [], []
for k in A_P:
    ip, im = pair(k)
    s = X[k]
    xs_all.append(MID[k][s, 0])
    pp_all.append(PE[s, ip])
    pm_all.append(PE[s, im])
xa, pa, ma = np.concatenate(xs_all), np.concatenate(pp_all), np.concatenate(pm_all)
for y, lab, c in ((pa, "+x 팁 PMT", "#d62728"), (ma, "-x 팁 PMT", "#1f77b4"), (pa + ma, "두 PMT 합", "k")):
    pr = profile(xa, y, edges)
    axs[0].errorbar(cen / 10, pr[:, 0], yerr=pr[:, 1], fmt="o-", color=c, capsize=3, label=lab)
axs[0].set_xlabel("뮤온의 패널 중간면 x (cm)  (신틸레이터 -125 … +125)")
axs[0].set_ylabel("평균 PE")
axs[0].set_title(f"A 패널 1–9 합산 (통과 {len(xa)}건)", fontsize=12, loc="left")
axs[0].legend()
axs[0].grid(alpha=0.3)
# ratio -> attenuation-like asymmetry
with np.errstate(divide="ignore", invalid="ignore"):
    asym = (pa - ma) / (pa + ma)
ok = (pa + ma) > 0
pr = profile(xa[ok], asym[ok], edges)
axs[1].errorbar(cen / 10, pr[:, 0], yerr=pr[:, 1], fmt="o-", color="#6a1b9a", capsize=3)
axs[1].axhline(0, color="gray", lw=0.8)
axs[1].set_xlabel("뮤온의 패널 중간면 x (cm)")
axs[1].set_ylabel("(PE(+x) - PE(-x)) / (PE(+x) + PE(-x))")
axs[1].set_title("A 패널 양끝 비대칭 (위치 민감도)", fontsize=12, loc="left")
axs[1].grid(alpha=0.3)
fig.suptitle(f"(b) Type A: 뮤온 위치에 따른 양끝 PMT의 PE — {SAMPLE}", fontsize=12)
fig.tight_layout()
save(fig, "sim_b_A_pe_vs_x")

# B: PE vs in-plane distance from the tube
dedges = np.linspace(0, 1300, 14)
dcen = (dedges[:-1] + dedges[1:]) / 2
fig, ax = plt.subplots(figsize=(10, 5.5))
for grp, ks, c in (("B1", B1_P, C_B1), ("B2", B2_P, C_B2)):
    dd, yy = [], []
    for k in ks:
        for i in pair(k):
            q = next(r for r in lay["pmts"] if r["idx"] == i)
            s = X[k]
            dd.append(np.hypot(MID[k][s, 0] - q["pos"][0], MID[k][s, 1] - q["pos"][1]))
            yy.append(PE[s, i])
    dd, yy = np.concatenate(dd), np.concatenate(yy)
    pr = profile(dd, yy, dedges)
    ax.errorbar(dcen / 10, pr[:, 0], yerr=pr[:, 1], fmt="o-", color=c, capsize=3, label=f"{grp} (관-뮤온 쌍 {len(dd)})")
ax.set_xlabel("패널 중간면에서 뮤온과 관 축 사이 거리 (cm)")
ax.set_ylabel("평균 PE")
ax.set_yscale("log")
ax.grid(alpha=0.3, which="both")
ax.legend()
ax.set_title(f"(b) Type B: 관에서의 거리에 따른 PE — {SAMPLE}", fontsize=11.5, loc="left")
save(fig, "sim_b_B_pe_vs_dist")

# ---- (c) threshold scan, signal rate, efficiency ---------------------------------
scan = [int(s) for s in args.scan.split(",")]
if args.thr not in scan:
    scan = sorted(scan + [args.thr])
effs = {k: [] for k in PN}
fake = {k: [] for k in PN}
for n in scan:
    for k in PN:
        s = sig(k, n)
        effs[k].append(eff(int((s & X[k]).sum()), int(X[k].sum())))
        fake[k].append(rate(int((s & ~X[k]).sum())))
rc = []
for k in PN:
    s = sig(k, args.thr)
    ns, nx = int(s.sum()), int(X[k].sum())
    nsx = int((s & X[k]).sum())
    e, ee = eff(nsx, nx)
    rc.append([k, GROUP[k], nx, ns, fmt(*rate(ns), 1), nsx, efs(nsx, nx), int((s & ~X[k]).sum()),
               fmt(*rate(int((s & ~X[k]).sum())), 2)])
write_table("sim_c_signal_eff", ["패널", "그룹", "기하 통과", "신호 수", "신호율 (Hz)", "신호∧통과",
                                 "효율 = 신호∧통과 ÷ 통과", "통과 없는 신호", "그 율 (Hz)"], rc,
            f"(c) 패널 신호율과 효율 (신호 = 두 PMT 모두 ≥ {args.thr} PE)",
            note="- 효율 오차 = 이항 √(ε(1−ε)/n). 율 오차 = √n / 라이브타임 (패널 하나라 뮤온 단위).\n"
                 "- '통과 없는 신호' = 직선 궤적이 그 패널 신틸레이터를 지나지 않았는데 신호. 무엇을 지난 뮤온인지는 `sim_g3_noncross_origin`.")
rs = []
for j, n in enumerate(scan):
    eA = [effs[k][j][0] for k in A_P]
    eB = [effs[k][j][0] for k in B1_P + B2_P]
    fA = rate_pairs([sig(k, n) & ~X[k] for k in A_P])
    fB = rate_pairs([sig(k, n) & ~X[k] for k in B1_P + B2_P])
    nxA = sum(int(X[k].sum()) for k in A_P)
    nsA = sum(int((sig(k, n) & X[k]).sum()) for k in A_P)
    nxB = sum(int(X[k].sum()) for k in B1_P + B2_P)
    nsB = sum(int((sig(k, n) & X[k]).sum()) for k in B1_P + B2_P)
    rs.append([n, efs(nsA, nxA), f"{min(eA):.4f}", efs(nsB, nxB), f"{min(eB):.4f}",
               fmt(*fA, 2), fmt(*fB, 2)])
write_table("sim_c_thr_scan", ["N (PE)", "A 효율(9장 합산)", "A 최저 패널", "B 효율(6장 합산)", "B 최저 패널",
                               "A 통과 없는 신호 합 (Hz, 패널×뮤온 쌍)", "B 통과 없는 신호 합 (Hz, 패널×뮤온 쌍)"], rs,
            "(c) 문턱 N 훑기: 신호 = 두 PMT 모두 ≥ N PE",
            note="- 효율 = 뮤온 단위 이항. 통과 없는 신호 합은 (패널, 뮤온) 쌍 단위이고 오차 = √(Σ m²) / 라이브타임 (m = 뮤온 하나가 낸 쌍 수).")
fig, axs = plt.subplots(1, 2, figsize=(15, 5.5))
for k in PN:
    e = np.array(effs[k])
    axs[0].errorbar(scan, e[:, 0], yerr=e[:, 1], fmt="o-", ms=3, lw=1, color=pcolor(k), alpha=0.8)
    f_ = np.array(fake[k])
    axs[1].plot(scan, f_[:, 0], "o-", ms=3, lw=1, color=pcolor(k), alpha=0.8)
for a in axs:
    a.set_xscale("log")
    a.axvline(args.thr, color="#b00020", ls="--", lw=1.2)
    a.set_xlabel("문턱 N (두 PMT 모두 ≥ N PE)")
    a.grid(alpha=0.3, which="both")
axs[0].set_ylabel("효율 = 신호∧통과 ÷ 통과")
axs[0].set_title("패널별 효율 (파랑 A, 초록 B1, 연두 B2)", fontsize=12, loc="left")
axs[1].set_ylabel("통과 없는 신호율 (Hz)")
axs[1].set_title("직선 궤적이 신틸레이터를 안 지났는데 생긴 신호", fontsize=12, loc="left")
axs[0].text(args.thr * 1.05, 0.02, f"기준 N = {args.thr}", color="#b00020", transform=axs[0].get_xaxis_transform())
fig.suptitle(f"(c) 문턱 훑기 — {SAMPLE}", fontsize=12)
fig.tight_layout()
save(fig, "sim_c_thr_scan")

# ---- (d) coincidences -------------------------------------------------------------
S = {k: sig(k, args.thr) for k in PN}
nA = np.sum([S[k] for k in A_P], axis=0)
mult = [int((nA == m).sum()) for m in range(len(A_P) + 1)]
grp_any = {"A": np.any([S[k] for k in A_P], axis=0), "B1": np.any([S[k] for k in B1_P], axis=0),
           "B2": np.any([S[k] for k in B2_P], axis=0)}
grp_all = {"A": np.all([S[k] for k in A_P], axis=0), "B1": np.all([S[k] for k in B1_P], axis=0),
           "B2": np.all([S[k] for k in B2_P], axis=0)}
coin = [
    ("A 9중 (패널 1–9 모두)", grp_all["A"]),
    (f"A 최상단∧최하단 (패널 {A_P[0]}∧{A_P[-1]})", S[A_P[0]] & S[A_P[-1]]),
    (f"B1 3중 (패널 {'·'.join(map(str, B1_P))})", grp_all["B1"]),
    (f"B2 3중 (패널 {'·'.join(map(str, B2_P))})", grp_all["B2"]),
    ("A(1장 이상) ∧ B1(1장 이상)", grp_any["A"] & grp_any["B1"]),
    ("A(1장 이상) ∧ B2(1장 이상)", grp_any["A"] & grp_any["B2"]),
    ("B1(1장 이상) ∧ B2(1장 이상)", grp_any["B1"] & grp_any["B2"]),
    ("A 9중 ∧ B1 3중", grp_all["A"] & grp_all["B1"]),
    ("A 9중 ∧ B2 3중", grp_all["A"] & grp_all["B2"]),
    ("B1 3중 ∧ B2 3중", grp_all["B1"] & grp_all["B2"]),
]
rd = []
summary["d"] = {}
for lab, m in coin:
    n = int(m.sum())
    r, e = rate(n)
    if n == 0:
        note = f"0건: 90 % 상한 < {2.303 / LIVE:.3g} Hz"
        rd.append([lab, n, f"< {2.303 / LIVE:.3g} (90 % CL)", "-", note])
    else:
        note = "사건 수 적음(n<10), 상대오차 >30 %" if n < 10 else ("n<100, 상대오차 >10 %" if n < 100 else "")
        rd.append([lab, n, fmt(r, e, 3 if r < 1 else 2), f"{e / r * 100:.0f} %", note])
    summary["d"][lab] = [n, r, e]
write_table("sim_d_coinc", ["조건", "사건 수", "율 (Hz)", "상대 오차", "비고"], rd,
            f"(d) 동시계수율 (패널 신호 = 두 PMT 모두 ≥ {args.thr} PE)",
            note="- 율 오차 = √n / 라이브타임 (포아송). 시간 창은 없음: MC 사건 하나 = 뮤온 하나 안의 동시.")
rm = [[m, mult[m], fmt(*rate(mult[m]), 3)] for m in range(len(mult))]
write_table("sim_d_A_multiplicity", ["신호 난 A 패널 수", "사건 수", "율 (Hz)"], rm,
            f"(d) A 묶음에서 신호가 난 패널 수 분포 (신호 = 두 PMT 모두 ≥ {args.thr} PE)",
            note="- 0은 A에 신호가 없는 모든 뮤온(A를 안 지난 뮤온 포함).")
summary["d"]["A_multiplicity"] = mult
_gv = []
summary["d"]["geo_vs_sig"] = {}
for lab, ks in (("A 9중", A_P), ("B1 3중", B1_P), ("B2 3중", B2_P)):
    g_ = np.all([X[k] for k in ks], axis=0)
    s_ = np.all([S[k] for k in ks], axis=0)
    _gv.append([lab, int(g_.sum()), int(s_.sum()), int((g_ & s_).sum()), int((g_ & ~s_).sum()), int((s_ & ~g_).sum())])
    summary["d"]["geo_vs_sig"][lab] = _gv[-1][1:]
write_table("sim_d_geo_vs_sig", ["조건", "기하(직선이 모두 통과)", f"신호(모두 ≥ {args.thr} PE)", "둘 다", "기하만", "신호만"], _gv,
            "(d) 스택 전부 통과: 기하 사건과 신호 사건의 겹침",
            note="- 같은 수라도 같은 사건 집합이 아닐 수 있다. '신호만' = 직선 궤적이 묶음 전체를 지나지 않았는데 모든 단에 신호.")
fig, ax = plt.subplots(figsize=(10, 5.5))
mr = np.array([rate(c) for c in mult])
ax.bar(range(1, len(mult)), mr[1:, 0], yerr=mr[1:, 1], color=C_A, alpha=0.85, capsize=3)
ax.set_xticks(range(1, len(mult)))
ax.set_xlabel(f"신호가 난 A 패널 수 (두 PMT 모두 ≥ {args.thr} PE)")
ax.set_ylabel("율 (Hz)")
ax.set_ylim(0, max(mr[1:, 0] + mr[1:, 1]) * 1.15)
ax.grid(axis="y", alpha=0.3)
ax.set_title(f"(d) A 묶음 다중도 (0개: {fmt(*rate(mult[0]), 0)} Hz, 그림 밖) — {SAMPLE}", fontsize=11, loc="left")
save(fig, "sim_d_A_multiplicity")

# ---- (e) middle-panel efficiency given top & bottom -------------------------------
re_ = []
summary["e"] = {}
for grp, ks in (("A", A_P), ("B1", B1_P), ("B2", B2_P)):
    T = S[ks[0]] & S[ks[-1]]
    nT = int(T.sum())
    for k in ks[1:-1]:
        nk = int((T & S[k]).sum())
        ng = int((T & X[k]).sum())
        e, ee = eff(nk, nT)
        g, ge = eff(ng, nT)
        re_.append([grp, f"{ks[0]}∧{ks[-1]}", nT, fmt(*rate(nT), 2), k, nk, efs(nk, nT), efs(ng, nT)])
        summary["e"][k] = [nT, nk, e, ee, g, ge]
write_table("sim_e_middle_eff", ["그룹", "조건(최상단∧최하단 신호)", "조건 사건 수", "조건율 (Hz)", "가운데 패널",
                                 "가운데도 신호", "측정 가능한 효율", "가운데 기하 통과 비율"], re_,
            f"(e) 스탠드에서 측정 가능한 효율: 최상단∧최하단 신호를 조건으로 한 가운데 패널 효율 (N = {args.thr})",
            note="- 오차 = 이항. 같은 평면 크기의 판을 수직으로 쌓았으므로 최상단·최하단을 지난 직선은 가운데 판도 지난다(기하 비율 ≈ 1). "
                 "1보다 작으면 조건 신호 중 직선 궤적이 아닌 사건(2차 입자 등)이 섞인 것.")
fig, ax = plt.subplots(figsize=(11, 5.5))
ks_ = [r[4] for r in re_]
ev = np.array([[summary["e"][k][2], summary["e"][k][3]] for k in ks_])
lo_err = []
for k in ks_:
    nT_, nk_ = summary["e"][k][0], summary["e"][k][1]
    lo_err.append(1 - 0.32 ** (1 / nT_) if nk_ == nT_ else summary["e"][k][3])
up_err = [0 if summary["e"][k][1] == summary["e"][k][0] else summary["e"][k][3] for k in ks_]
ax.errorbar(range(len(ks_)), ev[:, 0], yerr=[lo_err, up_err], fmt="o", ms=7, capsize=3, color="k")
ax.text(0.01, 0.03, "100 % 점의 아래 막대 = 68 % 단측 하한, 나머지 = 이항 ±1σ", transform=ax.transAxes, fontsize=10)
for j, k in enumerate(ks_):
    ax.plot(j, ev[j, 0], "o", ms=9, color=pcolor(k))
ax.set_xticks(range(len(ks_)))
ax.set_xticklabels([f"패널 {k}\n({GROUP[k]})" for k in ks_])
ax.set_ylabel("효율 (조건: 최상단∧최하단 신호)")
ax.grid(alpha=0.3)
ax.set_title(f"(e) 가운데 단 패널의 측정 가능한 효율 (N = {args.thr}) — {SAMPLE}", fontsize=11, loc="left")
save(fig, "sim_e_middle_eff")

# ---- (f) zenith angle ---------------------------------------------------------------
A9g = np.all([X[k] for k in A_P], axis=0)
B13g = np.all([X[k] for k in B1_P], axis=0) | np.all([X[k] for k in B2_P], axis=0)
cls = [("생성 전체", np.ones(N, bool), "#888888"), ("패널 1장 이상 통과", any_cross, "k"),
       ("A 9장 모두 통과", A9g, C_A), ("B1 또는 B2 3장 모두 통과", B13g, C_B1)]
rf = []
fig, ax = plt.subplots(figsize=(10, 5.5))
bins = np.linspace(0, 90, 19)
for lab, m, c in cls:
    th = np.degrees(np.arccos(np.clip(COS[m], -1, 1)))
    n = int(m.sum())
    if n:
        h, _ = np.histogram(th, bins)
        ax.step(bins[:-1], np.r_[h / n][: len(bins) - 1], where="post", color=c, lw=2 if c != "#888888" else 1.2,
                label=f"{lab} (n={n})")
        mc, sc = COS[m].mean(), COS[m].std(ddof=1) / np.sqrt(n) if n > 1 else np.nan
        rf.append([lab, n, (f"{args.rate} (정의값)" if lab == "생성 전체" else fmt(*rate(n), 2)), fmt(mc, sc, 4),
                   f"{np.median(th):.1f}"])
ax.set_xlabel("천정각 θ (도)")
ax.set_ylabel("비율 (각 분류 안에서 정규화, 5도 간격)")
ax.legend()
ax.grid(alpha=0.3)
ax.set_title(f"(f) 통과 뮤온의 천정각 — {SAMPLE}", fontsize=11, loc="left")
save(fig, "sim_f_zenith")
write_table("sim_f_zenith", ["분류(기하 통과)", "뮤온 수", "율 (Hz)", "평균 cosθ", "중앙값 θ (도)"], rf,
            "(f) 통과 뮤온의 천정각 분포 요약",
            note="- θ = arccos(-mcw), 1차 뮤온 방향. 평균 cosθ 오차 = σ/√n.")


# ---- threshold study: pair-minimum PE, crossed vs not crossed --------------------
# The panel signal needs BOTH tubes >= N, i.e. min(PE_i, PE_j) >= N, so that is the
# variable whose crossed / not-crossed distributions decide N.
fig, axs = plt.subplots(1, 2, figsize=(15, 5.5))
lb = np.r_[np.arange(0.5, 10.6, 1.0), np.logspace(np.log10(10.5), 4, 30)]
rt = []
for ax, (gname, ks) in zip(axs, (("A (패널 1–9)", A_P), ("B (패널 10–15)", B1_P + B2_P))):
    mc, mn, pmall = [], [], {}
    for k in ks:
        i, j = pair(k)
        pm = np.minimum(PE[:, i], PE[:, j])
        pmall[k] = pm
        mc.append(pm[X[k]])
        mn.append(pm[~X[k]])
    mc, mn = np.concatenate(mc), np.concatenate(mn)
    ax.hist(mc[mc > 0], lb, histtype="step", lw=2, color="k",
            weights=np.full(int((mc > 0).sum()), 1 / LIVE),
            label=f"패널 통과 (패널×뮤온 {len(mc)}, 그중 min = 0: {int((mc == 0).sum())})")
    ax.hist(mn[mn > 0], lb, histtype="step", lw=2, color="#d62728",
            weights=np.full(int((mn > 0).sum()), 1 / LIVE), label=f"통과 안 함, 두 PMT 모두 PE>0 ({int((mn > 0).sum())})")
    ax.axvline(args.thr, color="#b00020", ls="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("min(두 PMT의 PE)   (칸: 1–10은 정수 PE마다 1칸, 그 위는 로그 칸)")
    ax.set_ylabel("율 (Hz / 칸, 패널 합; 칸 폭이 다름)")
    ax.set_title(gname, loc="left", fontsize=12)
    ax.grid(alpha=0.3, which="both")
    ax.set_ylim(top=ax.get_ylim()[1] * 8)   # headroom so the legend does not cover the peak
    ax.legend(fontsize=10, loc="upper right")
    for n in sorted(set([1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 100, args.thr])):
        a, b = int((mc >= n).sum()), int((mn >= n).sum())
        rb_ = rate_pairs([(pmall[k] >= n) & ~X[k] for k in ks])
        rt.append([gname, n, efs(a, len(mc)), fmt(*rb_, 2), b])
fig.suptitle(f"문턱 근거: 패널 신호 변수 min(PE) 분포, 통과 vs 미통과 — {SAMPLE}", fontsize=12)
fig.tight_layout()
save(fig, "sim_c_pe_min_dist")
write_table("sim_c_pe_min_thr", ["그룹", "N", "통과 뮤온 중 min(PE) ≥ N 비율", "미통과인데 min(PE) ≥ N 율 (Hz, 패널 합)",
                                 "그 사건 수(패널×뮤온)"], rt,
            "문턱 근거: 두 PMT 중 작은 PE가 N 이상인 비율(통과) vs 미통과 잡음율",
            note="- 통과 = 1차 뮤온 직선 궤적이 그 패널 신틸레이터를 지남. 미통과 = 안 지남(무엇을 지났는지는 `sim_g3_noncross_origin`).\n"
                 "- 미통과 율은 (패널, 뮤온) 쌍 단위, 오차 = √(Σ m²) / 라이브타임.")

# ---- sensitivity of the main numbers to N ------------------------------------------
sens_N = sorted(set([3, 5, 10, 20, 30, args.thr]))
rsn = []
for n in sens_N:
    Sn = {k: sig(k, n) for k in PN}
    eA = eff(sum(int((Sn[k] & X[k]).sum()) for k in A_P), sum(int(X[k].sum()) for k in A_P))
    eB = eff(sum(int((Sn[k] & X[k]).sum()) for k in B1_P + B2_P), sum(int(X[k].sum()) for k in B1_P + B2_P))
    a9 = int(np.all([Sn[k] for k in A_P], axis=0).sum())
    a19 = int((Sn[A_P[0]] & Sn[A_P[-1]]).sum())
    b1 = int(np.all([Sn[k] for k in B1_P], axis=0).sum())
    b2 = int(np.all([Sn[k] for k in B2_P], axis=0).sum())
    ab = int((np.any([Sn[k] for k in A_P], axis=0) & np.any([Sn[k] for k in B1_P + B2_P], axis=0)).sum())
    fk = sum(int((Sn[k] & ~X[k]).sum()) for k in PN)
    fkr = rate_pairs([Sn[k] & ~X[k] for k in PN])
    T = Sn[A_P[0]] & Sn[A_P[-1]]
    emk, emn = sum(int((T & Sn[k]).sum()) for k in A_P[1:-1]), int(T.sum()) * (len(A_P) - 2)
    rsn.append([n, fmt(*eA, 4), fmt(*eB, 4), f"{a9} / {fmt(*rate(a9), 1)}", f"{a19} / {fmt(*rate(a19), 1)}",
                f"{b1} / {fmt(*rate(b1), 1)}", f"{b2} / {fmt(*rate(b2), 1)}", f"{ab} / {fmt(*rate(ab), 1)}",
                efs(emk, emn), f"{fk} / {fmt(*fkr, 1)}"])
write_table("sim_c_thr_sensitivity", ["N", "A 효율(합산)", "B 효율(합산)", "A 9중 n / Hz", "A 1∧9 n / Hz",
                                      "B1 3중 n / Hz", "B2 3중 n / Hz", "A(1+)∧B(1+) n / Hz",
                                      "A 가운데 효율(1∧9 조건, 7장 합산)", "미통과 신호 n / Hz (15장 합, 패널×뮤온 쌍)"], rsn,
            "문턱 N에 따른 주요 수치 변화",
            note="- 효율·율 오차 = 이항·포아송(뮤온 단위). 미통과 신호는 쌍 단위, 오차 √(Σ m²)/T. "
                 "A 가운데 효율은 패널 2–8을 한데 모은 값(같은 조건 사건을 7번 쓰므로 오차는 상관 무시한 근사). 자세한 것은 `sim_e_middle_eff_vs_thr`.")

# ---- (g) self-checks ----------------------------------------------------------------
# g1: panel-1 scintillator top face vs all crossings (side entries)
p1 = panels[A_P[0]]
c1, h1 = np.array(p1["center"]), np.array(p1["half"])
ztop = c1[2] + h1[2]
with np.errstate(divide="ignore", invalid="ignore"):
    tt = (ztop - P0[:, 2]) / D[:, 2]
xt = P0 + D * tt[:, None]
top = (tt > 0) & (np.abs(xt[:, 0] - c1[0]) <= h1[0]) & (np.abs(xt[:, 1] - c1[1]) <= h1[1])
n_top, n_all1 = int(top.sum()), int(X[A_P[0]].sum())
exp1 = args.flux_h * 4 * h1[0] * h1[1] * 1e-6
g1 = [["윗면(z = %.0f mm)을 지남" % ztop, n_top, fmt(*rate(n_top), 1), f"{exp1:.1f}",
       fmt(rate(n_top)[0] / exp1, rate(n_top)[1] / exp1, 3), f"{(rate(n_top)[0] - exp1) / rate(n_top)[1]:+.1f}"],
      ["신틸레이터 상자를 지남(옆면 진입 포함)", n_all1, fmt(*rate(n_all1), 1), f"{exp1:.1f}",
       fmt(rate(n_all1)[0] / exp1, rate(n_all1)[1] / exp1, 3), f"{(rate(n_all1)[0] - exp1) / rate(n_all1)[1]:+.1f}"],
      ["  그중 옆면으로만 진입(윗면 안 지남)", int((X[A_P[0]] & ~top).sum()), fmt(*rate(int((X[A_P[0]] & ~top).sum())), 1),
       "-", "-", "-"]]
write_table("sim_g1_top_panel_flux", ["계수", "뮤온 수", "율 (Hz)", "기대 (Hz)", "율 ÷ 기대", "(율 − 기대)/σ"], g1,
            f"자체 점검 1: 패널 {A_P[0]}(A 최상단) 윗면 통과율 vs 수평 플럭스 × 면적",
            note=f"- 기대 = {args.flux_h} /m²/s × {4 * h1[0] * h1[1] * 1e-6:.3f} m². 오차 = √n / 라이브타임.")
summary["g1"] = {"top": [n_top, *rate(n_top)], "all": [n_all1, *rate(n_all1)], "exp": exp1}

# g2: why do more muons hit a PMT than leave energy in a scintillator?
import re as _re
_shape = open(os.path.join(os.path.dirname(HERE), "ratdb", "VETO_ONLY", "VETO_SHAPE.ratdb")).read()
_m = _re.search(r'name:\s*"VP_A_guide_shape".*?x:\s*\[([^\]]*)\].*?y:\s*\[([^\]]*)\]', _shape, _re.S)
GPOLY = np.array([[float(v) for v in _m.group(g).split(",") if v.strip()] for g in (1, 2)]).T
from matplotlib.path import Path as _Path
_gpath = _Path(GPOLY)
LG_X = GPOLY[:, 0].max()


def guide_cross(k, nsamp=41):
    p = panels[k]
    c, h = np.array(p["center"]), np.array(p["half"])
    lo_ax, th_ax = int(np.argmax(h)), int(np.argmin(h))
    wd_ax = 3 - lo_ax - th_ax
    he = h.copy()
    he[lo_ax] = LG_X
    ok, _, _ = crossing(c, he)
    out = np.zeros(N, bool)
    idx = np.where(ok)[0]
    if len(idx) == 0:
        return out
    # re-derive entry/exit t for the envelope slab and sample the chord
    lo = np.zeros(len(idx))
    hi = np.full(len(idx), np.inf)
    for a in range(3):
        d = D[idx, a]
        with np.errstate(divide="ignore", invalid="ignore"):
            t1 = (c[a] - he[a] - P0[idx, a]) / d
            t2 = (c[a] + he[a] - P0[idx, a]) / d
        par = d == 0
        lo = np.maximum(lo, np.where(par, -np.inf, np.minimum(t1, t2)))
        hi = np.minimum(hi, np.where(par, np.inf, np.maximum(t1, t2)))
    f = np.linspace(0, 1, nsamp)
    t = lo[:, None] + (hi - lo)[:, None] * f[None, :]
    pts = P0[idx, None, :] + D[idx, None, :] * t[..., None]
    u = pts[..., lo_ax] - c[lo_ax]
    v = pts[..., wd_ax] - c[wd_ax]
    inside = _gpath.contains_points(np.stack([u.ravel(), v.ravel()], 1)).reshape(u.shape) & (np.abs(u) > h[lo_ax])
    out[idx] = inside.any(axis=1)
    return out


GX = np.any([guide_cross(k) for k in A_P], axis=0)
PB = lay["pmt_body"]


def cyl_cross(q):
    """exact straight-line test against the PMT body cylinder (radius, front, back from the layout)."""
    pos, d = np.array(q["pos"]), np.array(q["dir"])
    a = int(np.argmax(np.abs(d)))
    z1, z2 = sorted([pos[a] + d[a] * PB["front"], pos[a] - d[a] * PB["back"]])
    with np.errstate(divide="ignore", invalid="ignore"):
        t1 = (z1 - P0[:, a]) / D[:, a]
        t2 = (z2 - P0[:, a]) / D[:, a]
    par = D[:, a] == 0
    ins = (P0[:, a] >= z1) & (P0[:, a] <= z2)
    lo = np.where(par, np.where(ins, -np.inf, np.inf), np.minimum(t1, t2))
    hi = np.where(par, np.where(ins, np.inf, -np.inf), np.maximum(t1, t2))
    b, c = [x for x in range(3) if x != a]
    db, dc = P0[:, b] - pos[b], P0[:, c] - pos[c]
    A_ = D[:, b] ** 2 + D[:, c] ** 2
    B_ = 2 * (db * D[:, b] + dc * D[:, c])
    C_ = db ** 2 + dc ** 2 - PB["radius"] ** 2
    disc = B_ ** 2 - 4 * A_ * C_
    with np.errstate(divide="ignore", invalid="ignore"):
        r1 = (-B_ - np.sqrt(np.maximum(disc, 0))) / (2 * A_)
        r2 = (-B_ + np.sqrt(np.maximum(disc, 0))) / (2 * A_)
    zeroA = A_ == 0
    r1 = np.where(zeroA, np.where(C_ <= 0, -np.inf, np.inf), np.where(disc >= 0, r1, np.inf))
    r2 = np.where(zeroA, np.where(C_ <= 0, np.inf, -np.inf), np.where(disc >= 0, r2, -np.inf))
    lo, hi = np.maximum(np.maximum(lo, r1), 0), np.minimum(hi, r2)
    return hi > lo


pmt_hitbox = [cyl_cross(q) for q in sorted(lay["pmts"], key=lambda r: r["idx"])]
PX = np.any(pmt_hitbox, axis=0)
EDEP = ak.to_numpy(arr["scintEdep"]) > 0
HIT = PE.sum(axis=1) > 0
SX = any_cross
cat = [("PMT 맞음 (PE 합 > 0)", HIT), ("scintEdep > 0", EDEP), ("직선 궤적이 신틸레이터 통과", SX),
       ("PMT 맞음 ∧ scintEdep = 0", HIT & ~EDEP),
       ("  └ 라이트가이드만 통과(신틸·PMT 몸통 미통과)", HIT & ~EDEP & GX & ~PX & ~SX),
       ("  └ PMT 몸통 통과(가이드·신틸 미통과)", HIT & ~EDEP & PX & ~GX & ~SX),
       ("  └ 가이드·PMT 몸통 모두 통과(신틸 미통과)", HIT & ~EDEP & PX & GX & ~SX),
       ("  └ 신틸 직선 통과인데 scintEdep = 0", HIT & ~EDEP & SX),
       ("  └ 어느 부피도 직선 통과 안 함", HIT & ~EDEP & ~GX & ~PX & ~SX),
       ("scintEdep > 0 ∧ PMT 안 맞음", EDEP & ~HIT),
       ("scintEdep > 0 ∧ 신틸 직선 미통과", EDEP & ~SX),
       ("신틸 직선 통과 ∧ scintEdep = 0", SX & ~EDEP)]
g2 = [[lab, int(m.sum()), fmt(*rate(int(m.sum())), 1)] for lab, m in cat]
g2.insert(4, ["  (차이 PMT 맞음 − scintEdep>0 = 위 행 − 'scintEdep>0 ∧ PMT 안 맞음' 행)", int(HIT.sum()) - int(EDEP.sum()),
              fmt((HIT.sum() - EDEP.sum()) / LIVE, np.nan, 1).replace(" ± nan", "")])
write_table("sim_g2_hit_vs_edep", ["분류", "뮤온 수", "율 (Hz)"], g2,
            "자체 점검 2: PMT가 맞은 뮤온과 신틸레이터 에너지 손실이 있는 뮤온의 차이 분해",
            note="- 통과 판정은 1차 뮤온 직선 궤적. 라이트가이드 = VETO_SHAPE.ratdb 다각형(신틸 부분 제외), "
                 "PMT 몸통 = 반지름 30 mm, 유리 앞면 앞 4.02 mm ~ 뒤 211 mm 원기둥과 정확히 교차 판정(v1은 정사각 상자 근사).\n"
                 "- '어느 부피도 직선 통과 안 함'의 원인은 트리에 2차 입자 궤적이 없어 확인할 수 없다(해석: 2차 입자나 다중 산란).")
summary["g2"] = {lab: int(m.sum()) for lab, m in cat}

# ---- (g3) where do the non-crossing panel signals come from? ------------------------
GXk = {k: guide_cross(k) for k in A_P}


def min_dist(k, idx, iters=80):
    """minimum distance from the straight track (t >= 0) to panel k's scintillator box."""
    c, h = np.array(panels[k]["center"]), np.array(panels[k]["half"])
    lo = np.zeros(len(idx))
    hi = np.full(len(idx), 8000.0)
    f = lambda t: np.linalg.norm(np.maximum(np.abs(P0[idx] + D[idx] * t[:, None] - c) - h, 0), axis=1)
    for _ in range(iters):
        m1, m2 = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        sel = f(m1) < f(m2)
        hi = np.where(sel, m2, hi)
        lo = np.where(sel, lo, m1)
    return f((lo + hi) / 2)


g3cats = ["(i) 자기 PMT 몸통을 지남", "(ii) 자기 라이트가이드를 지남 (A만)",
          "(iii) 같은 묶음 다른 단 신틸레이터를 지남", "(iv) 다른 묶음 신틸레이터만 지남",
          "(v) 스탠드의 어느 신틸레이터도 안 지남"]
g3 = {t: {c: [] for c in g3cats} for t in ("A", "B")}
for k in PN:
    t = "A" if GROUP[k] == "A" else "B"
    nc = S[k] & ~X[k]
    if not nc.any():
        continue
    own_pmt = pmt_hitbox[pair(k)[0]] | pmt_hitbox[pair(k)[1]]
    own_lg = GXk[k] if t == "A" else np.zeros(N, bool)
    same = np.any([X[j] for j in PN if GROUP[j] == GROUP[k] and j != k], axis=0)
    other = np.any([X[j] for j in PN if GROUP[j] != GROUP[k]], axis=0)
    rest = nc.copy()
    for cname, m in zip(g3cats, (own_pmt, own_lg, same, other & ~same, np.ones(N, bool))):
        sel = rest & m
        idx = np.where(sel)[0]
        if len(idx):
            g3[t][cname] += list(zip([k] * len(idx), idx, min_dist(k, idx)))
        rest &= ~sel
r3 = []
summary["g3"] = {}
for t in ("A", "B"):
    tot = sum(len(v) for v in g3[t].values())
    alld = np.array([d for v in g3[t].values() for _, _, d in v])
    for cname in g3cats:
        v = g3[t][cname]
        dd = np.array([d for _, _, d in v])
        r3.append([t, cname, len(v), f"{len(v) / tot:.3f}" if tot else "-",
                   f"{np.median(dd):.0f}" if len(dd) else "-",
                   ", ".join(f"{k}:{c}" for k, c in sorted(
                       {k: sum(1 for kk, _, _ in v if kk == k) for k in {kk for kk, _, _ in v}}.items()))])
        summary["g3"][f"{t} {cname}"] = [len(v), float(np.median(dd)) if len(dd) else None]
    r3.append([t, "합계", tot, "1", f"{np.median(alld):.0f}" if len(alld) else "-", ""])
write_table("sim_g3_noncross_origin", ["유형", "분류(위에서부터 우선, 겹치지 않게)", "(패널, 뮤온) 쌍 수", "비율",
                                       "패널까지 최소 거리 중앙값 (mm)", "패널별 쌍 수"], r3,
            f"패널 신호(두 PMT 모두 ≥ {args.thr} PE)가 났는데 그 패널을 직선으로 지나지 않은 경우의 분류",
            note="- 판정은 1차 뮤온 직선 궤적. PMT 몸통 = 원기둥 정확 교차, 라이트가이드 = VETO_SHAPE.ratdb 다각형(신틸 제외).\n"
                 "- 최소 거리 = 직선 궤적(t ≥ 0)과 그 패널 신틸레이터 상자 사이 최단 거리.\n"
                 "- 신호를 실제로 만든 입자(2차 입자 등)는 트리에 궤적이 없어 확인할 수 없다.")

# ---- (g4) inter-group coincidences: did the straight track cross both groups? -------
GXg = {g: np.any([X[k] for k in PN if GROUP[k] == g], axis=0) for g in ("A", "B1", "B2")}
r4 = []
summary["g4"] = {}
for g1_, g2_ in (("A", "B1"), ("A", "B2"), ("B1", "B2")):
    m = grp_any[g1_] & grp_any[g2_]
    both = int((m & GXg[g1_] & GXg[g2_]).sum())
    only1 = int((m & GXg[g1_] & ~GXg[g2_]).sum())
    only2 = int((m & ~GXg[g1_] & GXg[g2_]).sum())
    none = int((m & ~GXg[g1_] & ~GXg[g2_]).sum())
    r4.append([f"{g1_}∧{g2_}", int(m.sum()), both, only1, only2, none])
    summary["g4"][f"{g1_}∧{g2_}"] = [int(m.sum()), both, only1, only2, none]
for n_ in (5, 30):
    Sn_ = {k: sig(k, n_) for k in PN}
    ga = {g: np.any([Sn_[k] for k in PN if GROUP[k] == g], axis=0) for g in ("A", "B1", "B2")}
    m = ga["A"] & (ga["B1"] | ga["B2"])
    Bg = GXg["B1"] | GXg["B2"]
    r4.append([f"참고 N = {n_}: A∧(B1∨B2)", int(m.sum()), int((m & GXg["A"] & Bg).sum()),
               int((m & GXg["A"] & ~Bg).sum()), int((m & ~GXg["A"] & Bg).sum()), int((m & ~GXg["A"] & ~Bg).sum())])
m = grp_any["A"] & (grp_any["B1"] | grp_any["B2"])
Bg = GXg["B1"] | GXg["B2"]
r4.insert(3, [f"A∧(B1∨B2) (N = {args.thr})", int(m.sum()), int((m & GXg["A"] & Bg).sum()),
              int((m & GXg["A"] & ~Bg).sum()), int((m & ~GXg["A"] & Bg).sum()), int((m & ~GXg["A"] & ~Bg).sum())])
write_table("sim_g4_AB_coinc_origin", ["조건(각 묶음 1장 이상 신호)", "사건 수", "두 묶음 신틸 모두 직선 통과",
                                       "앞 묶음만 통과", "뒤 묶음만 통과", "둘 다 통과 안 함"], r4,
            f"그룹 간 동시계수의 기하 분류 (N = {args.thr}, 참고로 N = 5, 30)",
            note="- '통과' = 1차 뮤온 직선 궤적이 그 묶음의 신틸레이터 한 장 이상을 지남.")

# ---- (e2) middle-panel efficiency vs threshold ----------------------------------------
r5 = []
summary["e_vs_thr"] = {}
for n_ in sorted(set([3, 5, 7, 10, 15, 20, 30, args.thr])):
    Sn_ = {k: sig(k, n_) for k in PN}
    row = [n_]
    for grp, ks in (("A", A_P), ("B1", B1_P), ("B2", B2_P)):
        T = Sn_[ks[0]] & Sn_[ks[-1]]
        nT = int(T.sum())
        ng = int((T & X[ks[0]] & X[ks[-1]]).sum())
        kk = sum(int((T & Sn_[k]).sum()) for k in ks[1:-1])
        nn = nT * (len(ks) - 2)
        row += [nT, ng, efs(kk, nn)]
        summary["e_vs_thr"][f"{grp} N={n_}"] = [nT, ng, kk, nn]
    r5.append(row)
write_table("sim_e_middle_eff_vs_thr",
            ["N", "A 조건(1∧9 신호)", "그중 1·9 둘 다 직선 통과", "A 가운데(2–8 합산) 효율",
             "B1 조건(10∧12)", "그중 둘 다 직선 통과", "B1 가운데(11) 효율",
             "B2 조건(13∧15)", "그중 둘 다 직선 통과", "B2 가운데(14) 효율"], r5,
            "최상단∧최하단 조건 가운데 단 효율의 문턱 의존성",
            note="- 조건 사건 중 최상단·최하단을 직선으로 둘 다 지나지 않은 것(= 조건 − 둘 다 통과)이 많을수록 조건 표본이 불순하다.\n"
                 "- A 합산 효율은 같은 조건 사건을 7번 쓰므로 오차는 상관을 무시한 근사.")
summary["c_ref"] = {k: r for k, r in zip(PN, rc)}
json.dump(summary, open(os.path.join(TAB, "sim_summary" + SUF + ".json"), "w"), ensure_ascii=False, indent=1,
          default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
print("done")
