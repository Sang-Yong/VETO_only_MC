#!/usr/bin/env python3
"""생성기만으로 패널의 기하 통과율을 높은 통계로 확인한다 (Geant4를 돌리지 않는다).

생성기(guan_muon_gen.py)를 씨앗마다 돌려, 1차 뮤온의 직선 궤적이 패널 상자를 지나는 수를 세고
기대값 R = J_h * 윗면 + J_v * (x에 수직인 면 하나 + y에 수직인 면 하나) 와 비교한다.
뮤온 수 N이 고정이므로(라이브타임 = N / 유입률) 통과 수 합의 분산은 N * Var(k)이다
(k = 뮤온 하나가 지난 패널 수).

usage: python check_generator_rates.py GEN.py LAYOUT.json N_PER_SEED SEED0 NSEED [SEEDS.tsv]

  python test/check_generator_rates.py test/guan_muon_gen.py test/teststand_layout.json 500 20261215 186
      본 생산과 같은 씨앗: analyze_teststand.py가 ROOT 파일에서 센 통과 수와 같아야 한다
  python test/check_generator_rates.py test/guan_muon_gen.py test/teststand_layout.json 500000 100000 400
      독립 표본 2억 개 (10병렬로 7분쯤)

SEEDS.tsv를 주면 씨앗별 기록을 남긴다. 열: 씨앗, 뮤온 수, 15장 통과 합, 그 제곱 합,
패널 1장 이상, A 9장 모두, B1 3장 모두, B2 3장 모두. numpy가 필요하다.
"""
import json, subprocess, sys
from multiprocessing import Pool

import numpy as np

RATE, JH = 3111.4, 125.27            # 생성 상자의 유입률(muons/s)과 수평면 플럭스(/m2/s): guan_muon_gen.py --stats
JV = (RATE - JH * 18.0) / 13.76      # 옆면 플럭스: 상자 윗면 18.0 m2, 옆면 5.76 + 8.00 m2
BOX = ["--center", "0", "0", "800", "--half", "2500", "1800", "800"]
GEN, LAYOUT, N_PER, SEED0, NSEED = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
PANELS = sorted(json.load(open(LAYOUT))["panels"], key=lambda p: p["panel"])
GROUP = np.array([p["group"][0] for p in PANELS])          # 'A' / 'B' (B1, B2 합침)
SETS = {"A": GROUP == "A", "B": GROUP == "B", "A+B": np.ones(len(PANELS), bool)}


def cross(P0, D, c, h):
    lo, hi = np.zeros(len(P0)), np.full(len(P0), np.inf)
    for a in range(3):
        with np.errstate(divide="ignore", invalid="ignore"):
            t1, t2 = (c[a] - h[a] - P0[:, a]) / D[:, a], (c[a] + h[a] - P0[:, a]) / D[:, a]
        lo, hi = np.maximum(lo, np.minimum(t1, t2)), np.minimum(hi, np.maximum(t1, t2))
    return hi > lo


def one_seed(seed):
    out = subprocess.run(["python3", GEN, str(N_PER), *BOX, "--seed", str(seed)],
                         capture_output=True, text=True, check=True).stdout
    a = np.array(" ".join(out.split("\n")[1::2]).split(), dtype=float).reshape(-1, 15)
    P0, D = a[:, 9:12], a[:, 4:7] / np.linalg.norm(a[:, 4:7], axis=1)[:, None]
    X = np.array([cross(P0, D, np.array(p["center"], float), np.array(p["half"], float)) for p in PANELS])
    res = {"n": len(P0), "panel": X.sum(axis=1)}
    res["geo"] = [int(X.any(axis=0).sum())] + [   # 패널 1장 이상, A 9장 모두, B1 3장 모두, B2 3장 모두
        int(X[np.array([p["group"] == g for p in PANELS])].all(axis=0).sum()) for g in ("A", "B1", "B2")]
    for name, sel in SETS.items():
        k = X[sel].sum(axis=0)
        res[name] = (int(k.sum()), int((k.astype(np.int64) ** 2).sum()))
    return res


if __name__ == "__main__":
    with Pool(min(NSEED, 10)) as pool:
        parts = pool.map(one_seed, range(SEED0, SEED0 + NSEED))
    if len(sys.argv) > 6:
        with open(sys.argv[6], "w") as f:
            for s, r in zip(range(SEED0, SEED0 + NSEED), parts):
                f.write(f"{s}\t{r['n']}\t{r['A+B'][0]}\t{r['A+B'][1]}\t" + "\t".join(map(str, r["geo"])) + "\n")
    N = sum(r["n"] for r in parts)
    T = N / RATE
    hx, hy, hz = np.array([p["half"] for p in PANELS]).T / 1000.0
    exp_one = (JH * 4 * hx * hy + JV * (4 * hy * hz + 4 * hx * hz)) * T
    print(f"N = {N} ({NSEED} seeds x {N_PER}, seed {SEED0}..{SEED0 + NSEED - 1}), T = {T:.1f} s, J_v = {JV:.3f} /m2/s")
    cnt = sum(r["panel"] for r in parts)
    for p, c, e in zip(PANELS, cnt, exp_one):
        err = np.sqrt(c * (1 - c / N))
        print(f"  panel {p['panel']:2d} {p['group']:2s}  관측 {c:7d}  기대 {e:9.1f}  비 {c/e:.4f} +- {err/e:.4f}  ({(c-e)/err:+.2f} sigma)")
    for name, sel in SETS.items():
        s1, s2 = sum(r[name][0] for r in parts), sum(r[name][1] for r in parts)
        e, sig = exp_one[sel].sum(), np.sqrt(s2 - s1 * s1 / N)
        print(f"{name:4s} 패널 {int(sel.sum()):2d}장  관측 합 {s1:8d}  기대 합 {e:10.1f}  비 {s1/e:.4f} +- {sig/e:.4f}  편차 {(s1-e)/sig:+.2f} sigma")
    geo = np.sum([r["geo"] for r in parts], axis=0)
    for name, c in zip(("패널 1장 이상", "A 9장 모두", "B1 3장 모두", "B2 3장 모두"), geo):
        print(f"기하 통과, {name}: {c} = {c / T:.2f} +- {np.sqrt(c * (1 - c / N)) / T:.2f} Hz")
    # 씨앗별 흩어짐이 오차 모형(N * Var(k))과 맞는지: 15장 합의 씨앗별 편차
    s1, s2 = sum(r["A+B"][0] for r in parts), sum(r["A+B"][1] for r in parts)
    e1, v1 = exp_one.sum() / N, (s2 - s1 * s1 / N) / N      # 뮤온 하나당 기대 통과 수와 분산(전체 표본에서)
    dev = [(r["A+B"][0] - e1 * r["n"]) / np.sqrt(v1 * r["n"]) for r in parts]
    print(f"씨앗별 15장 합의 편차(기대값 기준): chi2 = {np.sum(np.square(dev)):.1f} / {len(dev)},"
          f" 평균 {np.mean(dev):+.3f}, 표준편차 {np.std(dev):.3f}")
