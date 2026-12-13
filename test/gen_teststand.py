#!/usr/bin/env python3
"""Generate the VETO-only test-stand geometry (the "ㅠ" layout) and its tables.

The 15 RENE VETO panels, taken off the detector and stacked on the floor.

  Type A  2500 x 600 x 30 mm EJ-200 + 550 mm light guides + 250 mm tips
          (4100 mm overall), one H7195 on each tip.
          9 panels lying flat, one above the other, long axis along x.
          Panel 1 is the top tier and panel 9 the bottom tier, 140 mm apart,
          the top face of panel 1 at 1300 mm above the floor.

  Type B  1680 x 600 x 50 mm EJ-200, two H7195 coupled straight onto a face.
          Two groups of 3 panels lying flat, long axis along y (a quarter turn
          from Type A), 530 mm apart, the top face of the top tier at 1250 mm.
            B1 = panels 10, 11, 12  (top, middle, bottom)
            B2 = panels 13, 14, 15  (top, middle, bottom)
          The tubes stand on the top face, looking down. An h7195 is 215 mm
          long and the bottom panel is only 140 mm off the floor, so they
          cannot hang underneath, and 530 mm between tiers is what a panel with
          tubes standing on it needs.

Seen from above the stand is the letter "ㅠ": the A stack is the bar and the
two B groups hang below it, 800 mm clear of the A panels' long edge, centred on
the 1/3 and 2/3 points of the 4100 mm Type A length.

Frame: x along Type A, y across it (A at +y, B at -y), z UP with z = 0 on the
floor. The origin is under the centre of the footprint.

The panels, light guides, wrapping, tubes and optics are the ones of the
installed detector (renesim test/gen_veto.py). Only where they stand changed.
"""

import argparse
import json
import os

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--install", action="store_true",
                help="write veto_teststand.geo, PMTINFO_VETO.ratdb and "
                     "VETO_CHMAP.ratdb into ratdb/VETO_ONLY/, and "
                     "teststand_layout.json into test/")
ap.add_argument("-o", "--outdir", default=".",
                help="where to write when not using --install (default .)")
args = ap.parse_args()

# ---- the panels: unchanged from the installed detector ----------------------
SCINT_HALF_L = 1250.0   # 2500/2  Type A scintillator length
SCINT_HALF_W = 300.0    # 600/2   panel width, both types
A_HALF_T     = 15.0     # 30/2    Type A thickness
TIP_X        = 2050.0   # 4100/2  end of the Type A light-guide tip
B_HALF_L     = 840.0    # 1680/2  Type B length
B_HALF_T     = 25.0     # 50/2    Type B thickness
B_PMT_OFF    = 420.0    # Type B tubes: the centre of each half of the 1680 mm
PMT_FRONT    = 4.02     # h7195 z_edge[0]: glass front in the PMT local frame
PMT_BODY     = 211.0    # h7195 z_edge[-1]: the tube reaches this far behind
PMT_GAP      = 0.0      # the glass sits flush on the panel, as in the
                        # installed-detector MC. ratpac's PMT envelope (air)
                        # reaches 0.1 mm past the glass and so overlaps the
                        # panel by 0.1 mm, and that overlap is what lets the
                        # light through. With 0.1 mm clearance (cpnr/renesim
                        # #122) the envelope only touches the panel, a photon
                        # leaves the panel into the world, and the reflective
                        # wrap border turns it back: every tube then reads
                        # zero photoelectrons in this ratpac build (measured).

# ---- the stand, as measured on the floor ------------------------------------
# Heights are taken to the TOP FACE of the top panel. Read that way the lowest
# panel of every stack is centred 165 mm above the floor.
A_TOP_FACE = 1300.0     # top face of panel 1
A_PITCH    = 140.0      # tier to tier, 9 tiers: centres 1285 ... 165
B_TOP_FACE = 1250.0     # top face of panels 10 and 13
B_PITCH    = 530.0      # tier to tier, 3 tiers: centres 1225, 695, 165
GAP_AB     = 800.0      # clear floor between A's long edge and the B groups

# Plan view. The footprint is centred on y = 0: A's 600 mm, the 800 mm gap and
# B's 1680 mm add up to 3080 mm.
FOOT_HALF_Y = (2 * SCINT_HALF_W + GAP_AB + 2 * B_HALF_L) / 2.0
Y_A = FOOT_HALF_Y - SCINT_HALF_W        # +1240: A spans y = 940 .. 1540
Y_B = -FOOT_HALF_Y + B_HALF_L           # -700:  B spans y = -1540 .. 140
X_B = {"B1": -TIP_X + 2 * TIP_X / 3.0,  # -683.3: the 1/3 point of the 4100 mm
       "B2": -TIP_X + 4 * TIP_X / 3.0}  # +683.3: the 2/3 point

# ---- tube labels ------------------------------------------------------------
# Type B: as given with the stand layout, (first, second) for each tier. Which
# end of the panel the first one sits on was not stated; it is put on the end
# nearer the A stack (+y). Swap the pair here if the stand says otherwise.
B_LAYOUT = {"B1": ((10, (29, 28)), (11, (11, 26)), (12, (23, 25))),
            "B2": ((13, (21, 13)), (14, (16, 17)), (15, (20, 6)))}
# Type A: not given with the stand. These are the DAQ labels of run 4302
# (cpnr/renesim rat4.4.x VETO_CHMAP.ratdb), odd SADC channel on the +x tip.
A_LABELS = {1: (38, 27), 2: (9, 24), 3: (15, 30), 4: (4, 5), 5: (2, 18),
            6: (1, 3), 7: (12, 33), 8: (7, 10), 9: (19, 8)}
# SADC channels 1..30 -> tube label, run 4302. Panel k is channels 2k-1, 2k.
SADC_PMT_ID = [38, 27, 9, 24, 15, 30, 4, 5, 2, 18, 1, 3, 12, 33, 7,
               10, 19, 8, 29, 28, 11, 26, 23, 25, 13, 21, 17, 16, 6, 20]

# ---- box the cosmic muons are thrown onto -----------------------------------
# For test/guan_muon_gen.py --center/--half. It clears every volume:
# |x| < 2266 (tips plus tube bodies), |y| < 1540, 135 < z < 1466 (the tubes of
# panel 9 up to the tubes standing on panels 10 and 13).
GEN_CENTER = (0.0, 0.0, 800.0)
GEN_HALF   = (2500.0, 1800.0, 800.0)

A_COL = "[0.1, 0.9, 0.1, 0.35]"
G_COL = "[0.6, 0.8, 1.0, 0.35]"
B_COL = "[0.1, 0.7, 0.3, 0.35]"

geo, wrapped, panels, pmts = [], [], [], []


def scint(index, half, position, color):
    geo.append(f'''{{
  name: "GEO",
  index: "{index}",
  valid_begin: [0, 0],
  valid_end: [0, 0],
  mother: "world",
  type: "box",
  size: [{half[0]}, {half[1]}, {half[2]}], // mm, half-lengths
  position: [{position[0]:.3f}, {position[1]:.3f}, {position[2]:.3f}],
  material: "ej200",
  color: {color},
  drawstyle: "solid",
}}''')
    wrapped.append(index)


def guide(index, position):
    # genpoly extrudes its polygon along local z. The polygon has the panel
    # length along local x and the width along local y, so a panel lying flat
    # with its long axis along x needs no rotation.
    geo.append(f'''{{
  name: "GEO",
  index: "{index}",
  valid_begin: [0, 0],
  valid_end: [0, 0],
  mother: "world",
  type: "genpoly",
  poly_table: "VP_A_guide_shape",
  n_subpolygon: 1,
  subpolygon_table_1: "VP_A_core_shape",
  size_z: {A_HALF_T}, // mm, half thickness
  position: [{position[0]:.3f}, {position[1]:.3f}, {position[2]:.3f}],
  rotation: [0.0, 0.0, 0.0], // deg
  material: "acrylic_uvt",
  color: {G_COL},
  drawstyle: "solid",
}}''')
    wrapped.append(index)


def tube(panel, label, position, direction):
    pmts.append({"idx": len(pmts), "panel": panel, "label": label,
                 "sadc_ch": SADC_PMT_ID.index(label) + 1,
                 "pos": [round(v, 3) for v in position],
                 "dir": list(direction)})


# ---- Type A: nine tiers, panel 1 on top -------------------------------------
for k in range(1, 10):
    z = A_TOP_FACE - A_HALF_T - (k - 1) * A_PITCH
    name = f"veto_A_{k}"
    scint(name, (SCINT_HALF_L, SCINT_HALF_W, A_HALF_T), (0.0, Y_A, z), A_COL)
    guide(f"{name}_lg", (0.0, Y_A, z))
    panels.append({"panel": k, "type": "A", "group": "A", "tier": k,
                   "volume": name, "center": [0.0, Y_A, z],
                   "half": [SCINT_HALF_L, SCINT_HALF_W, A_HALF_T]})
    for sign, label in zip((1.0, -1.0), A_LABELS[k]):
        tube(k, label, (sign * (TIP_X + PMT_GAP + PMT_FRONT), Y_A, z),
             (-sign, 0.0, 0.0))

# ---- Type B: two groups of three tiers, a quarter turn from Type A ----------
for group in ("B1", "B2"):
    x = X_B[group]
    for t, (k, labels) in enumerate(B_LAYOUT[group]):
        z = B_TOP_FACE - B_HALF_T - t * B_PITCH
        name = f"veto_B_{k}"
        scint(name, (SCINT_HALF_W, B_HALF_L, B_HALF_T), (x, Y_B, z), B_COL)
        panels.append({"panel": k, "type": "B", "group": group, "tier": t + 1,
                       "volume": name, "center": [round(x, 3), Y_B, z],
                       "half": [SCINT_HALF_W, B_HALF_L, B_HALF_T]})
        z_tube = z + B_HALF_T + PMT_GAP + PMT_FRONT     # on the top face
        for sign, label in zip((1.0, -1.0), labels):
            tube(k, label, (x, Y_B + sign * B_PMT_OFF, z_tube), (0.0, 0.0, -1.0))

# ---- Reflective wrapping ----------------------------------------------------
# Tyvek + aluminium foil + black sheet, applied as a reflective optical border
# on each panel's boundary with the world, as in the installed-detector MC.
for name in wrapped:
    geo.append(f'''{{
  name: "GEO",
  index: "{name}_wrap",
  valid_begin: [0, 0],
  valid_end: [0, 0],
  mother: "world",
  type: "border",
  volume1: "{name}",
  volume2: "world",
  reverse: 1,
  surface: "tyvek_wrap",
  invisible: 1,
}}''')

# ---- PMT array --------------------------------------------------------------
geo.append(f'''{{
  name: "GEO",
  index: "veto_pmts",
  enable: 1,
  valid_begin: [0, 0],
  valid_end: [0, 0],
  mother: "world",
  type: "pmtarray",
  pmt_model: "h7195",
  pmt_detector_type: "idpmt",
  sensitive_detector: "/mydet/pmt/inner",
  efficiency_correction: 1.0,
  pos_table: "PMTINFO_VETO",
  start_idx: 0,
  end_idx: {len(pmts) - 1},
  orientation: "manual",
  color: [0.9, 0.5, 0.1, 0.8],
}}''')

WORLD = '''{
  name: "GEO",
  index: "world",
  valid_begin: [0, 0],
  valid_end: [0, 0],
  mother: "", // world volume has no mother
  type: "box",
  size: [5000.0, 5000.0, 5000.0], // mm, half-lengths
  material: "air",
  color: [0, 0, 0],
  invisible: 1,
}'''

RULE = "/" * 76
GEO_HEADER = f"""// VETO-only test stand: the 15 RENE VETO panels stacked on the floor.
// Generated by test/gen_teststand.py -- edit that, not this.
{RULE}
//
//   Type A  2500 x 600 x 30 mm EJ-200 + 550 mm light guides + 250 mm tips
//           9 panels flat, long axis along x, at y = {Y_A:.0f}
//           panel 1 (top) .. panel 9 (bottom), {A_PITCH:.0f} mm apart,
//           top face of panel 1 at z = {A_TOP_FACE:.0f}
//   Type B  1680 x 600 x 50 mm EJ-200, tubes standing on the top face
//           2 groups x 3 panels flat, long axis along y, centred at y = {Y_B:.0f}
//           B1 = panels 10-12 at x = {X_B["B1"]:.1f}, B2 = panels 13-15 at x = {X_B["B2"]:.1f}
//           {B_PITCH:.0f} mm apart, top face of the top tier at z = {B_TOP_FACE:.0f}
//   Gap     {GAP_AB:.0f} mm of clear floor between the A stack and the B groups
//   PMTs    {len(pmts)} x 2-inch HAMAMATSU H7195, two per panel
//
// x runs along Type A, y across it, z is up and z = 0 is the floor.
// There is no detector, shielding, pallet or lead roof here, and no floor slab.
//
{RULE}

"""


def col(key, idx):
    return ", ".join(f"{p[key][idx]:.3f}" for p in pmts)


pmt_tbl = f"""// 2-inch HAMAMATSU H7195 PMTs of the VETO-only test stand.
// Generated by test/gen_teststand.py -- {len(pmts)} PMTs, two per panel.
// MC PMT id = index here (0..{len(pmts) - 1}); panel k owns ids 2k-2 and 2k-1.
//   id  0-17 : Type A panels 1..9, +x tip then -x tip
//   id 18-23 : Type B group B1, panels 10..12, +y tube then -y tube
//   id 24-29 : Type B group B2, panels 13..15, +y tube then -y tube
// Tube labels and SADC channels are in VETO_CHMAP.ratdb.
{{
name: "PMTINFO_VETO",
valid_begin: [0, 0],
valid_end: [0, 0],
"""
for name, idx in (("x", 0), ("y", 1), ("z", 2)):
    pmt_tbl += f"{name}: [{col('pos', idx)}, ],\n"
for name, idx in (("dir_x", 0), ("dir_y", 1), ("dir_z", 2)):
    pmt_tbl += f"{name}: [{col('dir', idx)}, ],\n"
pmt_tbl += "type: [" + ", ".join("2" for _ in pmts) + "],\n}\n"


def ints(vals):
    return ", ".join(str(v) for v in vals)


def strs(vals):
    return ", ".join(f'"{v}"' for v in vals)


chmap = f"""// Channel map of the VETO-only test stand. Generated by test/gen_teststand.py.
//
// Type B tube labels are the ones given with the stand layout. Which end of a
// panel the first tube of each pair sits on was not stated: it is put on the
// end nearer the A stack (+y).
// Type A tube labels were not given with the stand. They are the DAQ labels
// of run 4302 (cpnr/renesim rat4.4.x VETO_CHMAP.ratdb), with the odd SADC
// channel put on the +x tip.
// SADC channels follow run 4302: panel k is read by channels 2k-1 and 2k.
{{
name: "VETO_CHMAP",
valid_begin: [0, 0],
valid_end: [0, 0],

// one entry per MC PMT id 0..{len(pmts) - 1} (PMTINFO_VETO order)
mc_panel: [{ints(p["panel"] for p in pmts)}],
mc_pmt_label: [{ints(p["label"] for p in pmts)}],
mc_sadc_ch: [{ints(p["sadc_ch"] for p in pmts)}],

// one entry per panel 1..{len(panels)}
panel_volume: [{strs(p["volume"] for p in panels)}],
panel_group: [{strs(p["group"] for p in panels)}],
panel_tier: [{ints(p["tier"] for p in panels)}],
}}
"""

layout = {
    "units": "mm",
    "frame": "x along Type A, y across it (A at +y, B at -y), z up, z = 0 on the floor",
    "panels": panels,
    "pmts": pmts,
    "pmt_body": {"radius": 30.0, "front": PMT_FRONT, "back": PMT_BODY},
    "light_guide_tip_x": TIP_X,
    "generation_box": {"center": list(GEN_CENTER), "half": list(GEN_HALF)},
}

if args.install:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    db_dir = os.path.join(root, "ratdb", "VETO_ONLY")
    json_dir = os.path.join(root, "test")
else:
    db_dir = json_dir = args.outdir
    os.makedirs(args.outdir, exist_ok=True)

open(os.path.join(db_dir, "veto_teststand.geo"), "w").write(
    GEO_HEADER + WORLD + "\n\n" + "\n\n".join(geo) + "\n")
open(os.path.join(db_dir, "PMTINFO_VETO.ratdb"), "w").write(pmt_tbl)
open(os.path.join(db_dir, "VETO_CHMAP.ratdb"), "w").write(chmap)
with open(os.path.join(json_dir, "teststand_layout.json"), "w") as f:
    json.dump(layout, f, indent=1)
    f.write("\n")

print(f"panels: {len(panels)}   guides: {sum(1 for g in geo if 'genpoly' in g)}   "
      f"pmts: {len(pmts)}\n"
      f"A tiers z = {', '.join(str(int(p['center'][2])) for p in panels if p['type'] == 'A')}\n"
      f"B tiers z = {', '.join(str(int(p['center'][2])) for p in panels if p['group'] == 'B1')}\n"
      f"y: A = {Y_A:.0f}, B = {Y_B:.0f}   x: B1 = {X_B['B1']:.1f}, B2 = {X_B['B2']:.1f}\n"
      f"muons: guan_muon_gen.py N --center {' '.join(f'{v:g}' for v in GEN_CENTER)} "
      f"--half {' '.join(f'{v:g}' for v in GEN_HALF)}\n"
      f"-> {db_dir}")
