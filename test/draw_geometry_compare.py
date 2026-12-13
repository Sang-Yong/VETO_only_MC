#!/usr/bin/env python3
"""RENE VETO geometry: before (detector installation) vs after (floor test stand).

Draws the before/after comparison figures and writes the panel / PMT map tables.
Every coordinate is read from the geometry files of the two trees; nothing is
typed in by hand except the before-geometry SADC channel order, which has no
file in the before tree (it comes from the upstream run-4302 VETO_CHMAP; see
request.md section 5).

  before : <before>/ratdb/RENE/rene_veto.geo        (panels, lead roof, shields)
           <before>/ratdb/RENE/PMTINFO_VETO.ratdb    (PMT 0..29 -> MC id 2..31)
           <before>/ratdb/RENE/VETO_SHAPE.ratdb      (light-guide outline)
  after  : <after>/test/teststand_layout.json        (panels, PMTs, gen box)
           cross-checked against <after>/ratdb/VETO_ONLY/{veto_teststand.geo,
           PMTINFO_VETO.ratdb, VETO_CHMAP.ratdb}
  rates  : test/guan_muon_gen.py --stats of the after tree (same flux model)

Usage (needs matplotlib; on this Mac use ~/opt/anaconda3/bin/python):
  python test/draw_geometry_compare.py OUTDIR \
      [--before ~/MC_test/updated_renesim_2026] [--after ~/MC_test/VETO_only_MC]
Writes OUTDIR/figures/geo_*.png and OUTDIR/tables/*.{csv,md}.
"""

import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle, Polygon, Circle, Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, FuncFormatter
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("outdir", help="work folder; figures/ and tables/ are made in it")
ap.add_argument("--before", default=os.path.expanduser("~/MC_test/updated_renesim_2026"))
ap.add_argument("--after", default=os.path.dirname(HERE))
ap.add_argument("--dpi", type=int, default=200)
args = ap.parse_args()

FIG = os.path.join(args.outdir, "figures")
TAB = os.path.join(args.outdir, "tables")
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)

# ---- Korean font -----------------------------------------------------------
for f in ("/System/Library/Fonts/AppleSDGothicNeo.ttc",):
    if os.path.exists(f):
        font_manager.fontManager.addfont(f)
plt.rcParams["font.family"] = "Apple SD Gothic Neo"
plt.rcParams["axes.unicode_minus"] = False     # the font has no U+2212
plt.rcParams["font.size"] = 12

# ---- colours: one per panel type, the same before and after ----------------
C_A, C_LG, C_B, C_PMT = "#1f5fbf", "#9cc3ee", "#2e9e44", "#e8590c"
C_LEAD, C_BPE, C_SUS, C_PAL, C_ROOF = "#8c8c8c", "#c9b27c", "#5b6b7a", "#b07a4a", "#3c3c46"
C_BOX = "#d62728"


# ---- RATDB reader ----------------------------------------------------------
def strip_comments(txt):
    txt = re.sub(r"/\*.*?\*/", "", txt, flags=re.S)
    out = []
    for line in txt.splitlines():
        q, res = False, []
        for i, c in enumerate(line):
            if c == '"':
                q = not q
            if not q and line.startswith("//", i):
                break
            res.append(c)
        out.append("".join(res))
    return "\n".join(out)


def conv(x):
    x = x.strip()
    if x.startswith('"'):
        return x.strip('"')
    try:
        return float(x.rstrip("d"))
    except ValueError:
        return x


def parse_ratdb(path):
    txt = strip_comments(open(path).read())
    blocks, depth, start = [], 0, 0
    for i, c in enumerate(txt):
        if c == "{":
            if depth == 0:
                start = i
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                d = {}
                for m in re.finditer(r'(\w+)\s*:\s*(\[[^\]]*\]|"[^"]*"|[^,\n]+)', txt[start + 1:i]):
                    v = m.group(2).strip()
                    if v.startswith("["):
                        d[m.group(1)] = [conv(t) for t in v[1:-1].split(",") if t.strip()]
                    else:
                        d[m.group(1)] = conv(v)
                blocks.append(d)
    return blocks


def table(blocks, name, index=None):
    for b in blocks:
        if b.get("name") == name and (index is None or b.get("index") == index):
            return b
    raise KeyError(f"{name}[{index}]")


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ---- geometry model ---------------------------------------------------------
class Panel:
    def __init__(self, num, ptype, name, c, h, group="", tier=""):
        self.num, self.type, self.name = num, ptype, name
        self.c, self.h = np.array(c, float), np.array(h, float)
        self.group, self.tier = group, tier
        self.long = int(np.argmax(self.h))
        self.thin = int(np.argmin(self.h))
        self.wide = 3 - self.long - self.thin

    def pose(self):
        ax = "xyz"
        return ("눕힘" if self.thin == 2 else "세움"), ax[self.thin], ax[self.long]


class Pmt:
    def __init__(self, mcid, panel, ch, pos, d, label=""):
        self.mcid, self.panel, self.ch, self.label = mcid, panel, ch, label
        self.pos, self.dir = np.array(pos, float), np.array(d, float)


B_RAT = os.path.join(args.before, "ratdb", "RENE")
A_RAT = os.path.join(args.after, "ratdb", "VETO_ONLY")

shape = parse_ratdb(os.path.join(A_RAT, "VETO_SHAPE.ratdb"))
LG_POLY = np.array([table(shape, "VP_A_guide_shape")["x"], table(shape, "VP_A_guide_shape")["y"]]).T
h7195 = table(parse_ratdb(os.path.join(A_RAT, "PMT.ratdb")), "PMT", "h7195")
PMT_FRONT, PMT_BACK, PMT_R = h7195["z_edge"][0], -h7195["z_edge"][-1], max(h7195["rho_edge"])

# -- before -------------------------------------------------------------------
bgeo = [b for b in parse_ratdb(os.path.join(B_RAT, "rene_veto.geo")) if b.get("name") == "GEO"]
bidx = {b["index"]: b for b in bgeo}
b_scint = [b for b in bgeo if re.fullmatch(r"veto_[AB]_(top|left|right|front|back)_\d", b["index"])
           and b.get("type") == "box"]
assert len(b_scint) == 15, len(b_scint)
bpi = table(parse_ratdb(os.path.join(B_RAT, "PMTINFO_VETO.ratdb")), "PMTINFO_VETO")
# SADC channel of each before PMTINFO_VETO entry (idx 0..29); request.md sec. 5
SADC_BEFORE = [7, 8, 9, 10, 11, 12, 1, 2, 3, 4, 5, 6, 17, 18, 15, 16, 13, 14,
               20, 19, 22, 21, 24, 23, 30, 29, 28, 27, 26, 25]
# expected panel -> volume (request.md sec. 5 table); checked, not used to place
EXPECT_BEFORE = {1: "veto_A_left_1", 2: "veto_A_left_2", 3: "veto_A_left_3",
                 4: "veto_A_top_1", 5: "veto_A_top_2", 6: "veto_A_top_3",
                 7: "veto_A_right_3", 8: "veto_A_right_2", 9: "veto_A_right_1",
                 10: "veto_B_front_1", 11: "veto_B_front_2", 12: "veto_B_front_3",
                 13: "veto_B_back_3", 14: "veto_B_back_2", 15: "veto_B_back_1"}
before_panels, before_pmts = {}, []
for i in range(30):
    ch = SADC_BEFORE[i]
    num = (ch + 1) // 2
    blk = b_scint[i // 2]                       # gen_veto.py writes 2 PMTs per panel in panel order
    if num not in before_panels:
        before_panels[num] = Panel(num, blk["index"][5], blk["index"], blk["position"], blk["size"])
    assert before_panels[num].name == blk["index"]
    before_pmts.append(Pmt(i + 2, num, ch, [bpi[k][i] for k in "xyz"],
                           [bpi["dir_" + k][i] for k in "xyz"]))
assert {k: p.name for k, p in before_panels.items()} == EXPECT_BEFORE, "panel map mismatch"
b_shield = {k: bidx[k] for k in ("leadbricks", "neutron_shielding", "gc_tank", "Palette", "lead_roof")}
B_ROOF_ON = int(b_shield["lead_roof"].get("enable", 1))

# -- after --------------------------------------------------------------------
lay = json.load(open(os.path.join(args.after, "test", "teststand_layout.json")))
after_panels = {p["panel"]: Panel(p["panel"], p["type"], p["volume"], p["center"], p["half"],
                                  p["group"], p["tier"]) for p in lay["panels"]}
after_pmts = [Pmt(p["idx"], p["panel"], p["sadc_ch"], p["pos"], p["dir"], p["label"]) for p in lay["pmts"]]
GB_A = lay["generation_box"]
# cross-check the JSON against the generated geometry the MC actually reads
ageo = {b["index"]: b for b in parse_ratdb(os.path.join(A_RAT, "veto_teststand.geo")) if b.get("name") == "GEO"}
api = table(parse_ratdb(os.path.join(A_RAT, "PMTINFO_VETO.ratdb")), "PMTINFO_VETO")
achm = table(parse_ratdb(os.path.join(A_RAT, "VETO_CHMAP.ratdb")), "VETO_CHMAP")
for p in after_panels.values():
    g = ageo[p.name]
    assert np.allclose(g["position"], p.c) and np.allclose(g["size"], p.h), p.name
for q in after_pmts:
    assert np.allclose([api[k][q.mcid] for k in "xyz"], q.pos, atol=1e-3), q.mcid
    assert np.allclose([api["dir_" + k][q.mcid] for k in "xyz"], q.dir), q.mcid
    assert achm["mc_sadc_ch"][q.mcid] == q.ch and achm["mc_pmt_label"][q.mcid] == q.label
    assert achm["mc_panel"][q.mcid] == q.panel
assert abs(lay["pmt_body"]["back"] - PMT_BACK) < 1e-6 and abs(lay["pmt_body"]["radius"] - PMT_R) < 1e-6
assert abs(lay["light_guide_tip_x"] - LG_POLY[:, 0].max()) < 1e-6
print("[check] after JSON == veto_teststand.geo / PMTINFO_VETO / VETO_CHMAP : OK")
print("[check] before panel map from PMTINFO order + SADC channels == request table : OK")


def gen_rate(half, center=(0, 0, 0)):
    cmd = [sys.executable, os.path.join(args.after, "test", "guan_muon_gen.py"), "1", "--stats",
           "--half", *map(str, half), "--center", *map(str, center)]
    err = subprocess.run(cmd, capture_output=True, text=True).stderr
    return float(re.search(r"whole box : ([\d.]+)", err).group(1)), \
        float(re.search(r"top alone: ([\d.]+)", err).group(1))


# before box: guan_muon_gen.py defaults of the before tree (centre 0, half below)
_gsrc = open(os.path.join(args.before, "test", "guan_muon_gen.py")).read()
GB_B = {"center": [0.0, 0.0, 0.0],
        "half": [float(v) for v in re.search(r'"--half".*?default=\[([^\]]+)\]', _gsrc, re.S).group(1).split(",")]}
RATE_B, RATE_B_TOP = gen_rate(GB_B["half"], GB_B["center"])
RATE_A, RATE_A_TOP = gen_rate(GB_A["half"], GB_A["center"])
print(f"[rate] before box {GB_B} -> {RATE_B} mu/s   after box {GB_A} -> {RATE_A} mu/s")

AX = {"x": 0, "y": 1, "z": 2}
TITLE_B = "전: 검출기 설치 배치 (원점 = 검출기 중심)"
TITLE_A = "후: 바닥 테스트 스탠드 (원점 = 바닥, z = 0)"


# ---- 2D drawing ------------------------------------------------------------
def rect(ax, x0, x1, y0, y1, **kw):
    ax.add_patch(Rectangle((min(x0, x1), min(y0, y1)), abs(x1 - x0), abs(y1 - y0), **kw))


def depth_key(view):
    """order to draw (far first). viewer: +z for xy, -y for xz, +x for yz"""
    k = 3 - AX[view[0]] - AX[view[1]]
    sign = {2: 1, 1: -1, 0: 1}[k]
    return lambda c: sign * c[k]


def draw_panel(ax, p, view, z0, alpha=0.92, lw=0.8, mono=None):
    i, j = AX[view[0]], AX[view[1]]
    col = mono or (C_A if p.type == "A" else C_B)
    lgc = mono or C_LG
    if p.type == "A":
        if {i, j} == {p.long, p.wide}:
            pts = np.zeros((len(LG_POLY), 3))
            pts[:] = p.c
            pts[:, p.long] += LG_POLY[:, 0]
            pts[:, p.wide] += LG_POLY[:, 1]
            ax.add_patch(Polygon(pts[:, [i, j]], closed=True, fc=lgc, ec="k", lw=lw, alpha=alpha, zorder=z0))
        elif p.long in (i, j):
            e = np.array(p.h)
            e[p.long] = LG_POLY[:, 0].max()
            rect(ax, p.c[i] - e[i], p.c[i] + e[i], p.c[j] - e[j], p.c[j] + e[j],
                 fc=lgc, ec="k", lw=lw, alpha=alpha, zorder=z0)
    rect(ax, p.c[i] - p.h[i], p.c[i] + p.h[i], p.c[j] - p.h[j], p.c[j] + p.h[j],
         fc=col, ec="k", lw=lw, alpha=alpha, zorder=z0 + 0.1)


def draw_pmt(ax, q, view, z0, mono=None):
    i, j = AX[view[0]], AX[view[1]]
    k = int(np.argmax(np.abs(q.dir)))
    col = mono or C_PMT
    if k in (i, j):
        a = q.pos[k] + q.dir[k] * PMT_FRONT
        b = q.pos[k] - q.dir[k] * PMT_BACK
        o = j if k == i else i
        if k == i:
            rect(ax, a, b, q.pos[o] - PMT_R, q.pos[o] + PMT_R, fc=col, ec="k", lw=0.5, zorder=z0)
        else:
            rect(ax, q.pos[o] - PMT_R, q.pos[o] + PMT_R, a, b, fc=col, ec="k", lw=0.5, zorder=z0)
    else:
        ax.add_patch(Circle((q.pos[i], q.pos[j]), PMT_R, fc=col, ec="k", lw=0.5, zorder=z0))


def draw_shields(ax, view, plan=False):
    i, j = AX[view[0]], AX[view[1]]
    sh = b_shield
    for key, fc, ec, ls, lab in (("Palette", "none", C_PAL, ":", None),
                                 ("leadbricks", "#e6e6e6", C_LEAD, "-", None),
                                 ("neutron_shielding", "none", C_BPE, "--", None),
                                 ("gc_tank", "none", C_SUS, "--", None)):
        if plan and key in ("neutron_shielding", "gc_tank"):
            continue
        c, h = np.array(sh[key]["position"], float), np.array(sh[key]["size"], float)
        rect(ax, c[i] - h[i], c[i] + h[i], c[j] - h[j], c[j] + h[j], fc=fc, ec=ec, ls=ls,
             lw=1.6 if key == "leadbricks" else 1.2, zorder=1)
    if B_ROOF_ON:
        c, h = np.array(sh["lead_roof"]["position"], float), np.array(sh["lead_roof"]["size"], float)
        if plan:
            rect(ax, c[i] - h[i], c[i] + h[i], c[j] - h[j], c[j] + h[j], fc="none", ec=C_ROOF,
                 hatch="////", lw=1.4, alpha=0.35, zorder=30)
        else:
            rect(ax, c[i] - h[i], c[i] + h[i], c[j] - h[j], c[j] + h[j], fc="#cfcfd6", ec=C_ROOF,
                 hatch="////", lw=1.0, zorder=2)


def proj_groups(panels, view):
    """panels sharing one footprint in this view -> one label (near first)."""
    i, j = AX[view[0]], AX[view[1]]
    k = 3 - i - j
    near = {2: -1, 1: 1, 0: -1}[k]           # sort key so the nearest panel comes first
    groups = {}
    for p in panels.values():
        key = (round(p.c[i]), round(p.c[j]), round(p.h[i]), round(p.h[j]))
        groups.setdefault(key, []).append(p)
    out = []
    for key, ps in groups.items():
        ps.sort(key=lambda p: near * p.c[k])
        out.append((ps, key))
    return out


def label_text(ps):
    nums = [p.num for p in ps]
    if len(nums) > 3 and sorted(nums) == list(range(min(nums), max(nums) + 1)):
        return f"{min(nums)}–{max(nums)}"
    return "/".join(str(n) for n in nums)


BBOX = dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.85)


def label_panels(ax, panels, view, override=None, fs=13):
    override = override or {}
    for ps, (ci, cj, hi, hj) in proj_groups(panels, view):
        t = label_text(ps)
        if t in override:
            x, y, ha = override[t]
            if x is None:
                continue
        elif min(hi, hj) >= 60:
            x, y, ha = ci, cj, "center"
        elif hi < hj:                       # thin and upright in this view: label outside
            s = 1 if ci >= 0 else -1
            x, y, ha = ci + s * 110, cj, ("left" if s > 0 else "right")
        else:                               # thin and flat: label past the right end
            x, y, ha = ci + 2330, cj, "left"
        ax.text(x, y, t, ha=ha, va="center", fontsize=fs, fontweight="bold", bbox=BBOX, zorder=60)


def draw_scene(ax, which, view, labels=True, override=None, shields=True, mono=False):
    panels = before_panels if which == "before" else after_panels
    pmts = before_pmts if which == "before" else after_pmts
    if which == "before" and shields:
        draw_shields(ax, view, plan=(view == "xy"))
    key = depth_key(view)
    items = [("p", p, key(p.c)) for p in panels.values()] + [("q", q, key(q.pos)) for q in pmts]
    items.sort(key=lambda t: t[2])
    for n, (kind, obj, _) in enumerate(items):
        z0 = 5 + n * 0.3
        if kind == "p":
            draw_panel(ax, obj, view, z0, mono=("#b8b8b8" if mono else None),
                       alpha=(0.55 if mono else 0.92))
        else:
            draw_pmt(ax, obj, view, z0 + 0.2, mono=("#9a9a9a" if mono else None))
    if which == "after" and view != "xy" and not mono:
        ax.axhline(0, color="k", lw=1.6, zorder=3)
        ax.axhspan(-400, 0, fc="#efe9dc", ec="none", zorder=0)
        ax.text(0.99, 0.015, "바닥 z = 0", transform=ax.get_yaxis_transform() if False else ax.transAxes,
                ha="right", va="bottom", fontsize=11, color="#5a4a2a", zorder=61)
    if labels:
        label_panels(ax, panels, view, override)


def extent(which, view, with_box=False):
    i, j = AX[view[0]], AX[view[1]]
    panels = before_panels if which == "before" else after_panels
    pmts = before_pmts if which == "before" else after_pmts
    pts = []
    for p in panels.values():
        e = np.array(p.h)
        if p.type == "A":
            e[p.long] = LG_POLY[:, 0].max()
        pts += [p.c - e, p.c + e]
    for q in pmts:
        pts += [q.pos + q.dir * PMT_FRONT - PMT_R, q.pos - q.dir * PMT_BACK + PMT_R,
                q.pos + q.dir * PMT_FRONT + PMT_R, q.pos - q.dir * PMT_BACK - PMT_R]
    if which == "before":
        for k in ("leadbricks", "Palette", "lead_roof"):
            c, h = np.array(b_shield[k]["position"], float), np.array(b_shield[k]["size"], float)
            pts += [c - h, c + h]
    if with_box:
        gb = GB_B if which == "before" else GB_A
        c, h = np.array(gb["center"]), np.array(gb["half"])
        pts += [c - h, c + h]
    if which == "after" and view != "xy":
        pts.append(np.zeros(3))
    pts = np.array(pts)
    return pts[:, i].min(), pts[:, i].max(), pts[:, j].min(), pts[:, j].max()


def cm_axes(ax, view, step=500):
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_locator(MultipleLocator(step))
        a.set_major_formatter(FuncFormatter(lambda v, _: f"{v / 10:g}"))
    ax.set_xlabel(f"{view[0]} (cm)")
    ax.set_ylabel(f"{view[1]} (cm)")
    ax.set_aspect("equal", adjustable="box")
    ax.grid(alpha=0.25, lw=0.6)


def set_lims(ax, lim, span_x=None, span_y=None, margin=220, pad_lo_y=None):
    x0, x1, y0, y1 = lim
    sx = span_x or (x1 - x0 + 2 * margin)
    sy = span_y or (y1 - y0 + 2 * margin)
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    ax.set_xlim(cx - sx / 2, cx + sx / 2)
    if pad_lo_y is not None:                  # keep the floor near the bottom
        ax.set_ylim(pad_lo_y, pad_lo_y + sy)
    else:
        ax.set_ylim(cy - sy / 2, cy + sy / 2)


def legend_handles(before=True, roof=True, box=False):
    h = [Patch(fc=C_A, ec="k", label="Type A 신틸레이터 (250×60×3 cm)"),
         Patch(fc=C_LG, ec="k", label="Type A 라이트가이드 (양끝, 전체 410 cm)"),
         Patch(fc=C_B, ec="k", label="Type B 신틸레이터 (168×60×5 cm)"),
         Patch(fc=C_PMT, ec="k", label="PMT H7195 (2인치, 패널당 2개)")]
    if before:
        h += [Patch(fc="#e6e6e6", ec=C_LEAD, lw=1.6, label="(전) 납 차폐 외곽 (321×161×161 cm)"),
              Line2D([], [], color=C_PAL, ls=":", lw=1.4, label="(전) 팔레트(받침대)")]
        if roof:
            h.append(Patch(fc="#cfcfd6", ec=C_ROOF, hatch="////", label="(전) 납 지붕 10 cm (기본 켜짐; 평면도에서는 옅은 빗금)"))
    if box:
        h.append(Patch(fc=(0.84, 0.15, 0.16, 0.06), ec=C_BOX, ls="--", lw=2, label="뮤온 생성 상자"))
    return h


def check_scale(axs, name):
    s = []
    for ax in axs:
        ax.figure.canvas.draw()
        p0 = ax.transData.transform((0, 0))
        p1 = ax.transData.transform((1000, 1000))
        s += [abs(p1[0] - p0[0]), abs(p1[1] - p0[1])]
    ok = max(s) / min(s) < 1.01
    print(f"[scale] {name}: px per m = {', '.join(f'{v:.1f}' for v in s)}  -> {'OK' if ok else 'MISMATCH'}")
    assert ok, name


def fit_height(fig, axs, mode, bottom_in, top_in, notes=None, notes_in=None, h_pad=None):
    """shrink the figure height until the equal-aspect axes fill their slots."""
    txt = fig.text(0.5, 0, notes, ha="center", fontsize=11, color="#444444") if notes else None
    for _ in range(4):
        H = fig.get_figheight()
        if txt is not None:
            txt.set_y(notes_in / H)
        kw = dict(rect=(0, bottom_in / H, 1, 1 - top_in / H))
        if h_pad is not None:
            kw["h_pad"] = h_pad
        fig.tight_layout(**kw)
        fig.canvas.draw()
        sl = [a.get_position(original=True).height - a.get_position().height for a in axs]
        cut = (min(sl) if mode == "h" else sum(sl)) * H
        if cut < 0.05:
            break
        fig.set_figheight(H - cut * 0.98)


def save(fig, name):
    path = os.path.join(FIG, name)
    fig.savefig(path, dpi=args.dpi)
    plt.close(fig)
    print("[fig]", path)


def compare_2d(view, name, layout, title, ovr_b=None, ovr_a=None, notes=None, figw=16):
    lb, la = extent("before", view), extent("after", view)
    m = 400
    sx_b, sx_a = lb[1] - lb[0] + 2 * m, la[1] - la[0] + 2 * m
    sy_b, sy_a = lb[3] - lb[2] + 2 * m, la[3] - la[2] + 2 * m
    if layout == "h":
        sy = max(sy_b, sy_a)
        ratios = [sx_b, sx_a]
        figh = figw * sy / (sx_b + sx_a) + 4.0
        fig, axs = plt.subplots(1, 2, figsize=(figw, figh), gridspec_kw=dict(width_ratios=ratios))
        spans = [(sx_b, sy), (sx_a, sy)]
    else:
        sx = max(sx_b, sx_a)
        ratios = [sy_b, sy_a]
        figh = figw * (sy_b + sy_a) / sx + 4.0
        fig, axs = plt.subplots(2, 1, figsize=(figw, figh), gridspec_kw=dict(height_ratios=ratios))
        spans = [(sx, sy_b), (sx, sy_a)]
    for ax, which, lim, (sx_, sy_), ttl, ovr in ((axs[0], "before", lb, spans[0], TITLE_B, ovr_b),
                                                 (axs[1], "after", la, spans[1], TITLE_A, ovr_a)):
        draw_scene(ax, which, view, override=ovr)
        floor = (la[2] - m) if (which == "after" and view != "xy") else None
        set_lims(ax, lim, sx_, sy_, pad_lo_y=floor)
        cm_axes(ax, view)
        ax.set_title(ttl, fontsize=15, fontweight="bold", loc="left",
                     color="#333333" if which == "before" else "#0b3d91")
    fig.suptitle(title, fontsize=17, fontweight="bold")
    fig.legend(handles=legend_handles(), loc="lower center", ncol=4, fontsize=11, frameon=False)
    fit_height(fig, axs, layout, 1.45, 0.75, notes, 1.05)
    check_scale(axs, name)
    save(fig, name)


# ---- figure 1-3 -------------------------------------------------------------
compare_2d("xy", "geo_plan_before_after.png", "h",
           "VETO 평면도 (위에서 본 모습, x–y) — 같은 축척",
           ovr_b={"12/11/10": (1740, -1090, "center"), "13/14/15": (-1740, -1090, "center"),
                  "3/2/1": (0, -1090, "center"), "7/8/9": (0, 1090, "center")},
           ovr_a={"1–9": (0, 1240, "center")},
           notes="겹쳐 보이는 패널 번호는 위(가까운 쪽)부터 적었다. 전: 옆면 패널(1·2·3, 7·8·9)과 앞뒤 패널(10–15)은 세워져 있어 선처럼 보인다. "
                 "후: A 9장이 같은 자리에 수직으로 쌓여 하나로 보인다.")
compare_2d("xz", "geo_side_xz_before_after.png", "v",
           "VETO 입면도 (긴 축 x를 옆에서 본 모습, x–z) — 같은 축척, 보는 방향 -y → +y",
           ovr_b={"4/5/6": (0, 1250, "center"),
                  **{str(k): ((2330 if k <= 12 else -2330), before_panels[k].c[2], ("left" if k <= 12 else "right"))
                     for k in range(10, 16)}},
           ovr_a={str(k): (after_panels[k].c[0] - 330, after_panels[k].c[2], "right") for k in range(10, 16)},
           notes="겹쳐 보이는 패널 번호는 보는 사람(-y 쪽)에 가까운 것부터 적었다. 후: B1(x<0)·B2(x>0)가 A 묶음보다 앞(-y)에 있다.",
           figw=14)
compare_2d("yz", "geo_side_yz_before_after.png", "h",
           "VETO 입면도 (가로 방향을 본 모습, y–z) — 같은 축척, 보는 방향 +x → -x",
           ovr_b={str(k): (before_panels[k].c[1], 1250, "center") for k in (4, 5, 6)},
           ovr_a={**{str(k): (1600, after_panels[k].c[2], "left") for k in range(1, 10)},
                  **{f"{k + 3}/{k}": (-1600, after_panels[k].c[2], "right") for k in (10, 11, 12)}},
           notes="겹쳐 보이는 패널 번호는 보는 사람(+x 쪽)에 가까운 것부터 적었다. 후: B1과 B2는 x만 다르므로 이 방향에서는 겹친다(앞이 B2).")


# ---- figure 4: after plan with dimensions -----------------------------------
def dim(ax, p0, p1, text, off=(0, 0), fs=12, color="#b00020", ha="center", va="center", rot=0):
    ax.annotate("", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="<|-|>", color=color, lw=1.4,
                                                      shrinkA=0, shrinkB=0, mutation_scale=12), zorder=70)
    m = ((p0[0] + p1[0]) / 2 + off[0], (p0[1] + p1[1]) / 2 + off[1])
    ax.text(*m, text, ha=ha, va=va, fontsize=fs, color=color, rotation=rot, zorder=71,
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.9))


def ext_line(ax, p0, p1, color="#b00020"):
    ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=color, lw=0.8, ls=(0, (3, 2)), zorder=69)


def fcm(v):
    s = f"{v / 10:.1f}"
    return s[:-2] if s.endswith(".0") else s


A1, B10, B13 = after_panels[1], after_panels[10], after_panels[13]
TIP = LG_POLY[:, 0].max()
fig, ax = plt.subplots(figsize=(16, 12.2))
draw_scene(ax, "after", "xy", labels=False)
la = extent("after", "xy")
ax.set_xlim(-2900, 2900)
ax.set_ylim(-2350, 2250)
cm_axes(ax, "xy")
yA_lo, yA_hi = A1.c[1] - A1.h[1], A1.c[1] + A1.h[1]
yB_hi, yB_lo = B10.c[1] + B10.h[1], B10.c[1] - B10.h[1]
# A overall, scintillator
ext_line(ax, (-TIP, yA_hi), (-TIP, 2000)); ext_line(ax, (TIP, yA_hi), (TIP, 2000))
dim(ax, (-TIP, 1950), (TIP, 1950), f"Type A 전체 {fcm(2 * TIP)} cm (신틸레이터 + 라이트가이드 양쪽)")
ext_line(ax, (-A1.h[0], yA_hi), (-A1.h[0], 1730)); ext_line(ax, (A1.h[0], yA_hi), (A1.h[0], 1730))
dim(ax, (-A1.h[0], 1700), (A1.h[0], 1700), f"신틸레이터 {fcm(2 * A1.h[0])} cm")
dim(ax, (2380, yA_lo), (2380, yA_hi), f"폭 {fcm(2 * A1.h[1])} cm", off=(60, 0), ha="left")
ext_line(ax, (TIP, yA_lo), (2420, yA_lo)); ext_line(ax, (TIP, yA_hi), (2420, yA_hi))
# A-B gap
ext_line(ax, (B13.c[0] + B13.h[0], yB_hi), (2000, yB_hi)); ext_line(ax, (TIP * 0 + 1250, yA_lo), (2000, yA_lo))
dim(ax, (1900, yB_hi), (1900, yA_lo), f"A–B 간격 {fcm(yA_lo - yB_hi)} cm", off=(60, 0), ha="left")
# B length / width
dim(ax, (-1700, yB_lo), (-1700, yB_hi), f"Type B 길이\n{fcm(2 * B10.h[1])} cm", off=(-60, 0), ha="right")
ext_line(ax, (B10.c[0] - B10.h[0], yB_lo), (-1760, yB_lo)); ext_line(ax, (B10.c[0] - B10.h[0], yB_hi), (-1760, yB_hi))
dim(ax, (B10.c[0] - B10.h[0], -1900), (B10.c[0] + B10.h[0], -1900), f"폭 {fcm(2 * B10.h[0])} cm", off=(0, -110))
ext_line(ax, (B10.c[0] - B10.h[0], yB_lo), (B10.c[0] - B10.h[0], -1950))
ext_line(ax, (B10.c[0] + B10.h[0], yB_lo), (B10.c[0] + B10.h[0], -1950))
# B1-B2 gap
gx0, gx1 = B10.c[0] + B10.h[0], B13.c[0] - B13.h[0]
dim(ax, (gx0, -1250), (gx1, -1250), f"B1–B2 틈\n{fcm(gx1 - gx0)} cm", off=(0, 0))
# 1/3, 2/3 points
for xc, t in ((B10.c[0], "1/3 지점"), (B13.c[0], "2/3 지점")):
    ax.plot([xc, xc], [-2150, 1560], color="#6a1b9a", lw=1.0, ls=(0, (6, 3)), zorder=68)
dim(ax, (B10.c[0], -2120), (0, -2120), f"{fcm(-B10.c[0])} cm", color="#6a1b9a", off=(0, 0))
dim(ax, (0, -2120), (B13.c[0], -2120), f"{fcm(B13.c[0])} cm", color="#6a1b9a", off=(0, 0))
ax.plot([0, 0], [-2200, 1560], color="#6a1b9a", lw=0.8, ls=":", zorder=68)
ax.text(0, -2290, "A 중심(x = 0)", ha="center", va="center", fontsize=11, color="#6a1b9a")
ax.text(B10.c[0], 560, f"1/3 지점\n(A 왼끝에서 {fcm(B10.c[0] + TIP)} cm)", ha="center", va="center",
        fontsize=10.5, color="#6a1b9a", zorder=71, bbox=BBOX)
ax.text(B13.c[0], 560, f"2/3 지점\n(A 왼끝에서 {fcm(B13.c[0] + TIP)} cm)", ha="center", va="center",
        fontsize=10.5, color="#6a1b9a", zorder=71, bbox=BBOX)
# panel labels
ax.text(-342, A1.c[1], "A 묶음\n패널 1–9\n(9단, 1이 맨 위)", ha="center", va="center", fontsize=12,
        fontweight="bold", color="white", zorder=72)
for p, g in ((B10, "B1"), (B13, "B2")):
    ax.text(p.c[0], p.c[1], f"{g}\n패널\n{p.num}/{p.num + 1}/{p.num + 2}\n(위→아래)", ha="center",
            va="center", fontsize=12, fontweight="bold", color="white", zorder=72)
# the shape itself
ax.text(-2550, -1050, "ㅠ", fontsize=110, color="#0b3d91", alpha=0.18, ha="center", va="center", zorder=0)
ax.text(-2550, -1700, "위에서 보면\n'ㅠ' 모양", fontsize=12, color="#0b3d91", ha="center", va="center")
ax.set_title("후: 테스트 스탠드 평면도 치수 (위에서 본 모습, x–y; 원점 = 평면 배치 중심)",
             fontsize=16, fontweight="bold", loc="left")
ax.legend(handles=legend_handles(before=False), loc="lower right", fontsize=10.5, framealpha=0.92)
fig.tight_layout()
save(fig, "geo_after_plan_dims.png")


# ---- figure 5: after elevations with dimensions -----------------------------
A_tops = [after_panels[k].c[2] + after_panels[k].h[2] for k in range(1, 10)]
B_tops = [after_panels[k].c[2] + after_panels[k].h[2] for k in (10, 11, 12)]
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(16, 16))
# (a) y-z
draw_scene(ax1, "after", "yz", labels=False)
ax1.set_xlim(-2700, 2500)
ax1.set_ylim(-250, 1850)
cm_axes(ax1, "yz", step=250)
yA_out = A1.c[1] + A1.h[1]
for k in range(1, 10):
    p = after_panels[k]
    ax1.text(yA_out + 40, p.c[2], f"{k}", ha="left", va="center", fontsize=11, fontweight="bold")
for k, t in ((1, A_tops[0]), (9, A_tops[-1])):
    ax1.annotate(f"패널 {k} 윗면 {fcm(t)} cm", xy=(yA_out + 160, t), xytext=(yA_out + 330, t),
                 va="center", fontsize=11.5, color="#b00020", zorder=71, bbox=BBOX,
                 arrowprops=dict(arrowstyle="->", color="#b00020"))
dim(ax1, (yA_out + 250, A_tops[2]), (yA_out + 250, A_tops[1]), f"단 간격(윗면-윗면) {fcm(A_tops[1] - A_tops[2])} cm\n(빈 틈 {fcm(A_tops[1] - A_tops[2] - 2 * A1.h[2])} cm)",
    off=(80, 0), ha="left", fs=11)
for t, p in zip(B_tops, (after_panels[10], after_panels[11], after_panels[12])):
    ax1.text(p.c[1] - p.h[1] - 50, p.c[2], f"{p.num + 3}/{p.num}", ha="right", va="center",
             fontsize=11, fontweight="bold")
    ax1.text(p.c[1], t + 240, f"윗면 {fcm(t)} cm", ha="center", va="bottom", fontsize=11.5, color="#b00020",
             bbox=BBOX, zorder=71)
yb = B10.c[1] + B10.h[1] + 150
for t0, t1 in zip(B_tops[1:], B_tops[:-1]):
    dim(ax1, (yb, t0), (yb, t1), f"단 간격 {fcm(t1 - t0)} cm\n(윗면-윗면)\n빈 틈 {fcm(t1 - t0 - 2 * B10.h[2])} cm", off=(60, 0), ha="left", fs=11)
ax1.text(B10.c[1], 1800, "B1·B2 3단 (x만 달라 이 방향에서 겹침, 번호 = B2/B1)", ha="center", va="top", fontsize=11)
ax1.text(A1.c[1], 1800, "A 9단 (패널 1이 맨 위)", ha="center", va="top", fontsize=11)
q = [q for q in after_pmts if q.panel == 10][1]
ax1.annotate("PMT를 B 윗면에 세움\n(아래를 봄, 몸통 21.5 cm)", xy=(q.pos[1] - 40, q.pos[2] + 120),
             xytext=(-2650, 1450), fontsize=11, color=C_PMT, zorder=72, va="center",
             arrowprops=dict(arrowstyle="->", color=C_PMT), bbox=BBOX)
ax1.set_title("(a) y–z 입면 (보는 방향 +x → -x): A 9단 · B 3단 높이", fontsize=14, fontweight="bold", loc="left")
# (b) x-z
draw_scene(ax2, "after", "xz", labels=False)
ax2.set_xlim(-2550, 2650)
ax2.set_ylim(-250, 1850)
cm_axes(ax2, "xz", step=500)
for k in range(1, 10):
    p = after_panels[k]
    ax2.text(TIP + PMT_BACK + 50, p.c[2], f"{k}", ha="left", va="center", fontsize=11, fontweight="bold")
for g, base in (("B1", 10), ("B2", 13)):
    for t in range(3):
        p = after_panels[base + t]
        ax2.text(p.c[0] - p.h[0] - 40, p.c[2], f"B{p.num}", ha="right", va="center", fontsize=12, fontweight="bold",
                 color=C_B, bbox=BBOX, zorder=72)
    ax2.text(after_panels[base].c[0], 1700, f"{g} (패널 {base}·{base + 1}·{base + 2})", ha="center",
             fontsize=12, fontweight="bold", color=C_B)
dim(ax2, (B10.c[0] + B10.h[0], 1520), (B13.c[0] - B13.h[0], 1520), f"틈 {fcm(gx1 - gx0)} cm", fs=11)
ax2.text(-2450, 1700, "A 패널 1–9\n(B 뒤쪽 +y)", ha="left", va="top", fontsize=11)
ax2.set_title("(b) x–z 입면: B1·B2 그룹과 패널 번호 (보는 방향 -y → +y)", fontsize=14, fontweight="bold", loc="left")
fig.suptitle("후: 테스트 스탠드 높이 치수 (z = 0 바닥, 윗면 기준)", fontsize=17, fontweight="bold")
fig.legend(handles=legend_handles(before=False), loc="lower center", ncol=4, fontsize=11, frameon=False)
fit_height(fig, [ax1, ax2], "v", 0.8, 0.75)
check_scale([ax1, ax2], "geo_after_elevation_dims.png")
save(fig, "geo_after_elevation_dims.png")


# ---- figure 6: generation boxes ----------------------------------------------
def draw_box(ax, gb, view, rate, rate_top):
    i, j = AX[view[0]], AX[view[1]]
    c, h = gb["center"], gb["half"]
    rect(ax, c[i] - h[i], c[i] + h[i], c[j] - h[j], c[j] + h[j], fc=(0.84, 0.15, 0.16, 0.05),
         ec=C_BOX, ls="--", lw=2.2, zorder=40)
    ax.plot([c[i]], [c[j]], marker="+", ms=14, mew=2, color=C_BOX, zorder=41)
    ax.text(c[i] + 60, c[j] + 60, f"중심 ({fcm(c[0])}, {fcm(c[1])}, {fcm(c[2])}) cm", color=C_BOX,
            fontsize=10.5, zorder=41, bbox=BBOX)


rows = (("before", GB_B, RATE_B, RATE_B_TOP, "전"), ("after", GB_A, RATE_A, RATE_A_TOP, "후"))
lims = {(w, v): extent(w, v, with_box=True) for w, *_ in rows for v in ("xz", "yz")}
m = 250
sx = {v: max(lims[(w, v)][1] - lims[(w, v)][0] for w, *_ in rows) + 2 * m for v in ("xz", "yz")}
sy = {w: max(lims[(w, v)][3] - lims[(w, v)][2] for v in ("xz", "yz")) + 2 * m for w, *_ in rows}
fig, axs = plt.subplots(2, 2, figsize=(18, 18 * (sy["before"] + sy["after"]) / (sx["xz"] + sx["yz"]) + 3.2),
                        gridspec_kw=dict(width_ratios=[sx["xz"], sx["yz"]],
                                         height_ratios=[sy["before"], sy["after"]]))
for r, (w, gb, rate, rtop, tag) in enumerate(rows):
    for cidx, v in enumerate(("xz", "yz")):
        ax = axs[r, cidx]
        draw_scene(ax, w, v, labels=False)
        draw_box(ax, gb, v, rate, rtop)
        l = lims[(w, v)]
        set_lims(ax, l, sx[v], sy[w])
        cm_axes(ax, v)
        h = gb["half"]
        ax.set_title(f"{tag} ({v[0]}–{v[1]})", fontsize=14, fontweight="bold", loc="left",
                     color="#333333" if w == "before" else "#0b3d91")
    h, c = gb["half"], gb["center"]
    txt = (f"{tag}: 중심 ({c[0]:g}, {c[1]:g}, {c[2]:g}) mm, 반치수 {h[0]:g}×{h[1]:g}×{h[2]:g} mm "
           f"→ 상자 전체 유입률 {rate:.1f} μ/s (윗면만 {rtop:.1f})")
    axs[r, 0].text(0.0, 1.10, txt, transform=axs[r, 0].transAxes, fontsize=13, fontweight="bold",
                   color=C_BOX, ha="left", va="bottom")
fig.suptitle("뮤온 생성 상자와 형상 외곽 (Guan 모형, 0.3–1000 GeV, test/guan_muon_gen.py --stats) — 같은 축척",
             fontsize=16, fontweight="bold")
fig.legend(handles=legend_handles(box=True), loc="lower center", ncol=4, fontsize=11, frameon=False)
fig.tight_layout(rect=(0, 0.07, 1, 0.95), h_pad=4.0)
check_scale(axs.ravel(), "geo_genbox_before_after.png")
save(fig, "geo_genbox_before_after.png")


# ---- figure 7: 3-D sketch -----------------------------------------------------
def box_faces(c, h):
    c, h = np.array(c, float), np.array(h, float)
    v = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]) * h + c
    f = [[0, 1, 3, 2], [4, 5, 7, 6], [0, 1, 5, 4], [2, 3, 7, 6], [0, 2, 6, 4], [1, 3, 7, 5]]
    return [v[q] for q in f]


def prism_faces(p, poly):
    top, bot = [], []
    for u, w in poly:
        for s, lst in ((1, top), (-1, bot)):
            pt = p.c.copy()
            pt[p.long] += u
            pt[p.wide] += w
            pt[p.thin] += s * p.h[p.thin]
            lst.append(pt)
    faces = [np.array(top), np.array(bot)]
    n = len(top)
    for k in range(n):
        faces.append(np.array([top[k], top[(k + 1) % n], bot[(k + 1) % n], bot[k]]))
    return faces


def pmt_box(q):
    k = int(np.argmax(np.abs(q.dir)))
    a = q.pos[k] + q.dir[k] * PMT_FRONT
    b = q.pos[k] - q.dir[k] * PMT_BACK
    c = q.pos.copy()
    c[k] = (a + b) / 2
    h = np.array([PMT_R] * 3)
    h[k] = abs(a - b) / 2
    return box_faces(c, h)


def draw3d(ax, which):
    panels = before_panels if which == "before" else after_panels
    pmts = before_pmts if which == "before" else after_pmts
    if which == "before":
        for key, fc, a in (("leadbricks", "#9a9a9a", 0.10), ("Palette", C_PAL, 0.10)):
            ax.add_collection3d(Poly3DCollection(box_faces(b_shield[key]["position"], b_shield[key]["size"]),
                                                 fc=fc, ec="#555555", lw=0.4, alpha=a))
        if B_ROOF_ON:
            ax.add_collection3d(Poly3DCollection(box_faces(b_shield["lead_roof"]["position"],
                                                           b_shield["lead_roof"]["size"]),
                                                 fc="#555560", ec="#333333", lw=0.4, alpha=0.18))
    # All panel and guide faces go into ONE collection so mplot3d depth-sorts them
    # face by face; the PMTs come after it with a higher zorder and
    # computed_zorder off, so a tube is never buried behind its own panel.
    faces, fcs = [], []
    for p in panels.values():
        if p.type == "A":
            for sgn in (-1, 1):       # the two trapezoidal guide ends, not the scintillator
                end = LG_POLY[sgn * LG_POLY[:, 0] >= p.h[p.long] - 1e-6]
                f = prism_faces(p, end)
                faces += f
                fcs += [matplotlib.colors.to_rgba(C_LG, 0.6)] * len(f)
        f = box_faces(p.c, p.h + 0.5)
        faces += f
        fcs += [matplotlib.colors.to_rgba(C_A if p.type == "A" else C_B, 0.85)] * len(f)
    ax.add_collection3d(Poly3DCollection(faces, facecolors=fcs, edgecolors="k", lw=0.3, zorder=5))
    pf = []
    for q in pmts:
        pf += pmt_box(q)
    ax.add_collection3d(Poly3DCollection(pf, fc=C_PMT, ec="#7a2a00", lw=0.3, alpha=1.0, zorder=10))
    for p in panels.values():
        pos = p.c.copy()
        if which == "after" and p.type == "A":
            pos[0] = TIP + PMT_BACK + 150
            if p.num not in (1, 5, 9):
                continue
        ax.text(*pos, str(p.num), fontsize=9, fontweight="bold", zorder=100)


L3 = {"before": extent("before", "xy") + extent("before", "xz")[2:],
      "after": extent("after", "xy") + extent("after", "xz")[2:]}
span = [max(L3[w][1] - L3[w][0] for w in L3), max(L3[w][3] - L3[w][2] for w in L3),
        max(L3[w][5] - L3[w][4] for w in L3)]
fig = plt.figure(figsize=(18, 8.5))
for n, (w, ttl) in enumerate((("before", TITLE_B), ("after", TITLE_A))):
    ax = fig.add_subplot(1, 2, n + 1, projection="3d")
    ax.computed_zorder = False
    draw3d(ax, w)
    l = L3[w]
    for k, setter in enumerate((ax.set_xlim, ax.set_ylim, ax.set_zlim)):
        c = (l[2 * k] + l[2 * k + 1]) / 2
        setter(c - span[k] / 2 - 100, c + span[k] / 2 + 100)
    ax.set_box_aspect([s + 200 for s in span])
    ax.view_init(elev=24, azim=-58)
    for a, lab in ((ax.xaxis, "x (cm)"), (ax.yaxis, "y (cm)"), (ax.zaxis, "z (cm)")):
        a.set_major_locator(MultipleLocator(1000))
        a.set_major_formatter(FuncFormatter(lambda v, _: f"{v / 10:g}"))
    ax.set_xlabel("x (cm)"); ax.set_ylabel("y (cm)"); ax.set_zlabel("z (cm)")
    ax.set_title(ttl, fontsize=14, fontweight="bold", color="#333333" if w == "before" else "#0b3d91")
fig.suptitle("VETO 3차원 개략도 — 같은 축척 (PMT는 상자로 단순화, 패널에 가려지지 않게 맨 위에 그림)", fontsize=17, fontweight="bold")
fig.legend(handles=legend_handles(), loc="lower center", ncol=4, fontsize=11, frameon=False)
fig.tight_layout(rect=(0, 0.08, 1, 0.95))
save(fig, "geo_3d_before_after.png")


# ---- tables -------------------------------------------------------------------
def xyz(v, nd=1):
    return "(" + ", ".join(f"{a:.{nd}f}".rstrip("0").rstrip(".") if nd else f"{a:.0f}" for a in v) + ")"


def dirs(v):
    ax = "xyz"
    k = int(np.argmax(np.abs(v)))
    return ("+" if v[k] > 0 else "-") + ax[k]


def write_table(name, header, rows, title, note=""):
    with open(os.path.join(TAB, name + ".csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    with open(os.path.join(TAB, name + ".md"), "w") as f:
        f.write(f"# {title}\n\n")
        if note:
            f.write(note.strip() + "\n\n")
        f.write("| " + " | ".join(header) + " |\n|" + "---|" * len(header) + "\n")
        for r in rows:
            f.write("| " + " | ".join(str(c).replace("|", "/") for c in r) + " |\n")
    print("[tab]", os.path.join(TAB, name + ".csv"), "+ .md")


rows = []
for k in range(1, 16):
    b, a = before_panels[k], after_panels[k]
    bp, ap_ = b.pose(), a.pose()
    rows.append([k, b.type, b.name, xyz(b.c), bp[0], bp[1], bp[2],
                 a.name, xyz(a.c), ap_[0], ap_[1], ap_[2], a.group, a.tier])
write_table("panel_map_before_after",
            ["패널", "타입", "전_볼륨", "전_중심(mm)", "전_자세", "전_판법선축", "전_긴축",
             "후_볼륨", "후_중심(mm)", "후_자세", "후_판법선축", "후_긴축", "후_그룹", "후_단(1=위)"],
            rows, "패널 1~15 대응표: 전(검출기 설치) → 후(테스트 스탠드)",
            note=f"""
- 좌표는 신틸레이터 중심(mm). 전: 원점 = 검출기 중심, z 위. 후: 원점 = 평면 배치 중심의 바닥(z = 0).
- 전: `{B_RAT}/rene_veto.geo`(gen_veto.py 생성 구역), 패널 번호는 PMTINFO_VETO 순서와 SADC 채널(패널 = (채널+1)//2, request.md 5절)로 정함.
- 후: `{args.after}/test/teststand_layout.json` (veto_teststand.geo와 일치 확인).
- 자세: 판 법선이 z이면 눕힘, 아니면 세움. Type A는 라이트가이드 포함 전체 길이 4100 mm가 긴 축 방향.""")

pb = {q.ch: q for q in before_pmts}
rows = []
for q in sorted(after_pmts, key=lambda q: q.mcid):
    b = pb[q.ch]
    assert b.panel == q.panel
    rows.append([q.ch, q.panel, b.mcid, b.mcid - 2, xyz(b.pos, 2), dirs(b.dir),
                 q.mcid, xyz(q.pos, 2), dirs(q.dir), q.label,
                 "가정(i): run 4302 DAQ 라벨" if q.panel <= 9 else "쌍은 사용자 지정, 끝 배정은 가정(ii)"])
write_table("pmt_map_before_after",
            ["SADC채널", "패널", "전_MC_id", "전_PMTINFO_idx", "전_위치(mm)", "전_방향",
             "후_MC_id", "후_위치(mm)", "후_방향", "후_라벨", "후_라벨_근거"],
            rows, "PMT 30개 대응표: 전 MC id 2..31 → 후 MC id 0..29 (열쇠: 패널 번호 + SADC 채널)",
            note=f"""
- 위치는 PMT 기준점(유리 앞면에서 {PMT_FRONT} mm 뒤), 방향은 PMT가 바라보는 쪽(광전면 법선).
- 전: `{B_RAT}/PMTINFO_VETO.ratdb`(MC id = idx + 2; 0, 1은 20인치 내부 PMT). SADC 채널은 request.md 5절의 run 4302 순서.
- 후: `{args.after}/test/teststand_layout.json` = `ratdb/VETO_ONLY/PMTINFO_VETO.ratdb` + `VETO_CHMAP.ratdb`.
- 라벨(관 번호)은 후 형상의 VETO_CHMAP에만 있다. 전 트리에는 라벨 표가 없어서, 같은 SADC 채널 = 같은 관이라는 가정으로 잇는다.
- **후_라벨은 다음 세 가지 가정 위에 있다** (사용자가 정하지 않은 것; 라벨만 바뀌고 좌표·PE 물리에는 영향 없음):
  - (i) A 패널(1–9)의 라벨은 사용자가 주지 않았다. 상류 run 4302 DAQ 채널맵(cpnr/renesim rat4.4.x VETO_CHMAP) 값을 쓰고, 홀수 채널을 +x 팁에 두었다.
  - (ii) B 패널은 쌍(예: 패널 10 = 29+28)만 사용자가 주었다. 먼저 적은 번호를 A 쪽(+y) 끝에 두었다.
  - (iii) B1(패널 10–12)을 -x 쪽 1/3 지점, B2(13–15)를 +x 쪽 2/3 지점에 두었다.
- 결과: A 쪽(+y) 관의 채널이 B1은 홀수(19, 21, 23), B2는 짝수(26, 28, 30)다. PMT id 짝홀로 끝을 판단하지 말 것.
- 전 형상에서는 B의 y=+420 관이 front(10–12)·back(13–15) 모두 짝수 채널이었다.""")

files = ["ELEMENTS", "MATERIALS", "OPTICS", "PMT", "VETO_MATERIALS", "VETO_OPTICS", "VETO_SHAPE"]
same = []
for f in files:
    h1, h2 = sha(os.path.join(B_RAT, f + ".ratdb")), sha(os.path.join(A_RAT, f + ".ratdb"))
    same.append((f, h1 == h2, h1[:12]))
all_same = all(s for _, s, _ in same)
sha_txt = "; ".join(f"{f} {'동일' if s else '다름'} ({h})" for f, s, h in same)
bgen = open(os.path.join(args.before, "test", "gen_veto.py")).read()
agen = open(os.path.join(args.after, "test", "gen_teststand.py")).read()
gap_b = re.search(r"^PMT_GAP\s*=\s*([\d.]+)", bgen, re.M).group(1)
gap_a = re.search(r"^PMT_GAP\s*=\s*([\d.]+)", agen, re.M).group(1)
gone = [k for k in ("leadbricks", "neutron_shielding", "gc_tank", "gc_ls", "target_GdLS", "inner_pmts",
                    "Palette", "lead_roof") if k in bidx and k not in ageo]
rows = [
    ["패널 치수", "A 2500×600×30 + 라이트가이드, B 1680×600×50 mm", "같음", "그대로",
     "rene_veto.geo / veto_teststand.geo의 size, VETO_SHAPE.ratdb"],
    ["재질·광학 표", "ELEMENTS, MATERIALS, OPTICS, PMT, VETO_MATERIALS, VETO_OPTICS, VETO_SHAPE",
     "같음" if all_same else "다름 있음", "그대로" if all_same else "확인 필요",
     "sha256 비교: " + sha_txt],
    ["반사 포장", "패널·라이트가이드 ↔ world 경계에 tyvek_wrap border", "같음", "그대로",
     "rene_veto.geo / veto_teststand.geo의 *_wrap 블록"],
    ["PMT 모델", "H7195 (2인치), 30개, 패널당 2개", "같음", "그대로", "PMT.ratdb h7195, veto_pmts 블록"],
    ["위치·자세", "A: 윗면 3 눕힘 + 옆면 6 세움 / B: 앞뒤 6 세움(법선 x)",
     "A 9장 눕혀 수직 9단(14 cm 간격) / B 6장 눕혀 B1·B2 각 3단(53 cm 간격), 위에서 보면 ㅠ", "바뀜",
     "panel_map_before_after 표"],
    ["좌표 원점", "검출기 중심", "평면 배치 중심의 바닥 (z = 0)", "바뀜", "gen_veto.py 주석 / teststand_layout.json frame"],
    ["볼륨 이름", "veto_A_top_1, veto_A_left_1, veto_B_front_1 …", "veto_A_1..9, veto_B_10..15", "바뀜",
     "rene_veto.geo / veto_teststand.geo"],
    ["PMT id", "2..31 (0, 1은 20인치 내부 PMT)", "0..29 (패널 k → 2k-2, 2k-1)", "바뀜",
     "PMTINFO_VETO.ratdb 두 판, VETO_CHMAP.ratdb"],
    ["PMT_GAP", f"{gap_b} mm", f"{gap_a} mm",
     "그대로" if gap_a == gap_b else "바뀜",
     "gen_veto.py / gen_teststand.py의 PMT_GAP. 유리 앞면은 패널 면에 닿고, PMT 공기 외피(envelope)는 faceGap 0.1 mm만큼 "
     "패널 안으로 겹친다(ratpac-two ToroidalPMTConstruction.cc 28행 faceGap = 0.1 mm, 339행 zTop = z_edge[0] + faceGap). "
     "0.1 mm로 띄우면 tyvek_wrap 경계면이 끝면에도 걸려 광전자가 0이 된다(01_sim-runner_runlog.md 3절 실측). "
     "상류 cpnr/renesim #122는 0.1 mm를 쓴다."],
    ["B 패널 PMT 부착", "바깥쪽 큰 면(x = ±1765)에 붙여 검출기 쪽(안쪽 x)을 봄, y = ±420, 몸통은 바깥으로 x = ±1980까지",
     "윗면에 세워 아래(-z)를 봄, 긴 축 ±420", "바뀜", "PMTINFO_VETO.ratdb 두 판"],
    ["뮤온 생성 상자", f"중심 (0,0,0), 반치수 {GB_B['half'][0]:g}×{GB_B['half'][1]:g}×{GB_B['half'][2]:g} mm, {RATE_B:.1f} μ/s",
     f"중심 ({GB_A['center'][0]:g},{GB_A['center'][1]:g},{GB_A['center'][2]:g}), 반치수 {GB_A['half'][0]:g}×{GB_A['half'][1]:g}×{GB_A['half'][2]:g} mm, {RATE_A:.1f} μ/s",
     "바뀜", "guan_muon_gen.py --stats (전: 기본값, 후: teststand_layout.json generation_box)"],
    ["뮤온 생성기 각분포", "방향을 flux×cosθ(수평면 분포)에서 추출 — 상자 옆면 몫 누락. 후 상자로 뽑으면 윗면 진입 비율 0.7514 ± 0.0008",
     "방향을 flux×투영 면적 A_proj(θ,φ)에서 추출. 윗면 진입 비율 0.7255 ± 0.0008 (기대 0.7247), 수평 조각 통과율 ÷ 기대 = 0.998–1.010",
     "바뀜", "_workspace/01b_leader_generator_fix.md (후 상자, 300,000개, 시드 11). 유입률 3111.4 / 3221.2 μ/s는 그대로. "
     "전 기본 상자에서는 윗면 진입 비율 0.6356 ± 0.0024 (기대 0.5880). 전 트리 생성기는 고치지 않았다"],
    ["없어진 부피", "내부 검출기(타깃·감마캐처·20인치 PMT), 차폐(납·붕소PE·SUS), 팔레트, 납 지붕(기본 켜짐)",
     "없음 (world + VETO만)", "바뀜", "rene_veto.geo에 있고 veto_teststand.geo에 없는 index: " + ", ".join(gone)],
]
write_table("changes_summary", ["항목", "전", "후", "변화", "근거"], rows,
            "형상 전후: 바뀐 것과 그대로인 것",
            note=f"- 전 = `{args.before}` (f580e9a), 후 = `{args.after}`. 재질·광학 표 비교는 이 스크립트가 sha256으로 매번 다시 확인한다.")
print("done")
