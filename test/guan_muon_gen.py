#!/usr/bin/env python3
"""Sea-level cosmic-muon generator for ratpac's `external` vertex source.

Writes HEPEvt rows on stdout, so it can be piped straight into rat:

    /generator/add external external:poisson:"test/guan_muon_gen.py 100000 |"

The trailing "|" is what tells ratpac to run the argument as a program instead
of opening it as a file.

Three parametrisations of the sea-level muon flux are available:

  guan     modified Gaisser as given by Guan et al., arXiv:1509.06176.
           Gaisser's formula with the Earth-curvature corrected cos(theta*)
           and a low-energy term, E -> E(1 + 3.64/(E cos(theta*)^1.29)).
           This is the default, and it is the one that reproduces the
           spectrum in ratpac_external.dat (chi2/ndf = 0.13 over 1-100 GeV).

  tang     Tang et al., PRD 74, 053007 (2006). Same cos(theta*), but the
           low-energy behaviour is handled by adding back the energy the muon
           loses crossing the atmosphere. NOTE: the coefficients below were
           not checked against the paper -- verify before using for physics.

  gaisser  the original Gaisser formula, with plain cos(theta). Only valid for
           E >> 100/cos(theta) GeV; it diverges at low energy and should not be
           used near the horizon. Included for comparison.

Muons are thrown on the surface of a box surrounding the detector. The
direction is sampled by rejection from the flux times the area the box presents
to it,
    dN/dE dOmega  =  flux(E, theta) * A_proj(theta, phi),
    A_proj = A_top cos(t) + sin(t) (A_0 |cos(p)| + A_1 |sin(p)|),
and the entry point uniformly over that projected area, which gives the uniform
flux field inside the box. The charge ratio mu+/mu- is 1.27 (PDG).

Coordinates follow rene_veto.geo: **z is up**, x is the long axis, y is the
remaining transverse direction. That is the convention the 2026 rene.geo was
written in (upstream's own vis_rene.mac sets upVector 0 0 1). Use --up x or
--up y if you are feeding a geometry built the other way round -- get this
wrong and the muons travel horizontally through the detector instead of
falling on it.

This is also ratpac's own convention, so the output needs no rotation before
being handed to the external generator. The 2024 geometry had x up and needed
test/rotate_external.py in between; that step is gone.

Examples:
    python3 guan_muon_gen.py 50000 > muons.dat
    python3 guan_muon_gen.py 50000 --model tang --seed 7 > tang.dat
    python3 guan_muon_gen.py 1000 --stats        # print rate, no HEPEvt output
"""

import argparse
import math
import random
import sys

MU_MASS = 0.1056583715           # GeV
CHARGE_RATIO = 1.27              # N(mu+)/N(mu-), PDG

# Chirkin's curvature-corrected zenith, used by both Tang and Guan
_P = (0.102573, -0.068287, 0.958633, 0.0407253, 0.817285)


def cos_theta_star(ct):
    p1, p2, p3, p4, p5 = _P
    num = ct * ct + p1 * p1 + p2 * ct ** p3 + p4 * ct ** p5
    den = 1.0 + p1 * p1 + p2 + p4
    return math.sqrt(max(num, 0.0) / den)


def _gaisser_core(E, c):
    return 0.14 * E ** -2.7 * (1.0 / (1.0 + 1.1 * E * c / 115.0)
                               + 0.054 / (1.0 + 1.1 * E * c / 850.0))


def flux_gaisser(E, ct):
    """cm^-2 s^-1 sr^-1 GeV^-1"""
    return _gaisser_core(E, ct) if ct > 0 else 0.0


def flux_guan(E, ct):
    c = cos_theta_star(ct)
    if c <= 0:
        return 0.0
    Eeff = E * (1.0 + 3.64 / (E * c ** 1.29))
    return 0.14 * Eeff ** -2.7 * (1.0 / (1.0 + 1.1 * E * c / 115.0)
                                  + 0.054 / (1.0 + 1.1 * E * c / 850.0))


def flux_tang(E, ct):
    c = cos_theta_star(ct)
    if c <= 0:
        return 0.0
    return _gaisser_core(E + 2.06e-3 * (950.0 / c - 90.0), c)


MODELS = {"guan": flux_guan, "tang": flux_tang, "gaisser": flux_gaisser}


# ---------------------------------------------------------------------------
# Overburden. A muon crossing X g/cm^2 loses energy at dE/dX = a + bE, so a
# muon seen at the detector with residual energy Er started at the surface with
#     Es = (Er + eps) exp(bX) - eps ,      eps = a/b
# and needs at least eps (exp(bX) - 1) to arrive at all.
#
# Rather than transport muons through the shield -- 120 m of water is 12000
# g/cm^2, which Geant4 would take days to track and which would stop almost
# every muon we generated -- we fold the shield into the SPECTRUM. Writing the
# flux in terms of the residual energy the detector actually sees,
#     dPhi/dEr = dPhi/dEs * dEs/dEr = flux(Es, ct) * exp(bX),
# lets the existing sampler, the flux integral and the rate calculation all
# work unchanged. This is the standard way shallow-site rates are computed.
#
# a and b are the water values; for rock scale the depth to metres water
# equivalent first, which is what --depth takes.
DEDX_A = 2.10e-3      # GeV /(g/cm^2), ionisation
DEDX_B = 3.00e-6      # 1 /(g/cm^2), radiative
DEDX_EPS = DEDX_A / DEDX_B     # 700 GeV


def surface_energy(Er, X):
    """Energy at the surface of a muon arriving with Er after X g/cm^2."""
    return (Er + DEDX_EPS) * math.exp(DEDX_B * X) - DEDX_EPS


def threshold_energy(X):
    """Surface energy needed to cross X g/cm^2 at all."""
    return DEDX_EPS * (math.expm1(DEDX_B * X))


def with_overburden(base, depth_gcm2):
    """Wrap a sea-level flux into the residual-energy flux under a flat shield.

    The slant depth of a flat overburden is X = X_vertical / cos(theta), so a
    muon arriving at 60 degrees has crossed twice the material of a vertical
    one and needs roughly twice the energy. That is what narrows the angular
    distribution underground.
    """
    if depth_gcm2 <= 0:
        return base

    def f(Er, ct):
        if ct <= 1e-6:
            return 0.0
        bx = DEDX_B * depth_gcm2 / ct
        if bx > 40.0:                 # so deep nothing arrives; avoid overflow
            return 0.0
        jac = math.exp(bx)
        return base(surface_energy(Er, depth_gcm2 / ct), ct) * jac

    return f


def integral_flux(flux, emin, emax, nE=400, nC=200):
    """Muons per cm^2 per s through a horizontal plane."""
    total = 0.0
    for j in range(nC):
        ct = (j + 0.5) / nC
        s = 0.0
        for i in range(nE):
            E = emin * (emax / emin) ** ((i + 0.5) / nE)
            s += flux(E, ct) * E * math.log(emax / emin) / nE
        total += s * ct * 2 * math.pi / nC
    return total


def sample(flux, rng, emin, emax, fmax, areas):
    """Rejection-sample (E, cos theta, phi) of a muon entering the box.

    The weight is the flux times the area the box presents to that direction,
    not flux * cos(theta). The latter is the distribution through the lid
    alone: used for the whole box it keeps the total rate but throws the muons
    too close to the vertical, because the side faces add inclined ones.
    """
    a_top, a_0, a_1 = areas
    logr = math.log(emax / emin)
    while True:
        E = emin * math.exp(rng.random() * logr)
        ct = rng.random()
        phi = rng.uniform(0.0, 2 * math.pi)
        st = math.sqrt(1.0 - ct * ct)
        proj = a_top * ct + st * (a_0 * abs(math.cos(phi)) + a_1 * abs(math.sin(phi)))
        # E in the weight undoes the log sampling in energy
        w = flux(E, ct) * proj * E
        if rng.random() * fmax < w:
            return E, ct, phi


def find_fmax(flux, emin, emax, areas, nE=600, nC=300):
    a_top, a_0, a_1 = areas
    side = math.hypot(a_0, a_1)       # the most the side faces can present
    best = 0.0
    for i in range(nE):
        E = emin * (emax / emin) ** (i / (nE - 1))
        for j in range(nC + 1):
            ct = j / nC
            st = math.sqrt(1.0 - ct * ct)
            best = max(best, flux(E, ct) * (a_top * ct + st * side) * E)
    return best * 1.35        # headroom so rejection stays correct


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("nevents", type=int, help="number of muons to generate")
    ap.add_argument("--model", choices=sorted(MODELS), default="guan")
    ap.add_argument("--emin", type=float, default=0.3, help="GeV, default 0.3")
    ap.add_argument("--emax", type=float, default=1000.0, help="GeV, default 1000")
    ap.add_argument("--half", type=float, nargs=3, default=[2700.0, 1400.0, 1300.0],
                    metavar=("HX", "HY", "HZ"),
                    help="half-sizes in mm of the box muons are thrown onto. The "
                         "default 2700 1400 1300 clears rene_veto.geo, whose "
                         "volumes span |x| < 2265 (Type A light guides plus the "
                         "211 mm h7195 bodies), |y| < 975 and -1155 < z < 1168 "
                         "(the palette underneath and the lead roof on top).")
    ap.add_argument("--center", type=float, nargs=3, default=[0.0, 0.0, 0.0],
                    metavar=("CX", "CY", "CZ"),
                    help="centre of that box in mm (default 0 0 0). The "
                         "VETO-only stand has z = 0 on the floor, so its box "
                         "is --center 0 0 800 --half 2500 1800 800.")
    ap.add_argument("--up", choices="xyz", default="z",
                    help="which axis points at the sky (default z, as in the "
                         "2026 rene.geo and rene_veto.geo)")
    ap.add_argument("--depth", type=float, default=0.0, metavar="MWE",
                    help="flat overburden in metres water equivalent (1 m.w.e. "
                         "= 100 g/cm2). Muons are emitted with the energy they "
                         "still have after crossing it, and the ones that could "
                         "not cross are gone. 120 gives the 120 m water case.")
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--stats", action="store_true",
                    help="print flux and rate to stderr and exit")
    a = ap.parse_args()

    depth_gcm2 = a.depth * 100.0          # m.w.e. -> g/cm^2
    flux = with_overburden(MODELS[a.model], depth_gcm2)
    rng = random.Random(a.seed)
    hx, hy, hz = a.half
    up = "xyz".index(a.up)
    horiz = [i for i in range(3) if i != up]

    phi = integral_flux(flux, a.emin, a.emax)          # cm^-2 s^-1

    # Muons enter through the sides as well as the top, so the live time has to
    # come from the rate through the whole box surface, not just the lid. For a
    # convex body that is the flux folded with the projected area,
    #     A_proj(theta, phi) = A_top cos(t) + A_0 |sin(t)cos(p)| + A_1 |sin(t)sin(p)|
    # and integrating over the azimuth gives
    #     2 pi A_top cos(t) + 4 sin(t) (A_0 + A_1).
    cm2 = lambda mm2: mm2 / 100.0
    A_top = cm2(4.0 * a.half[horiz[0]] * a.half[horiz[1]])
    A_0 = cm2(4.0 * a.half[up] * a.half[horiz[1]])
    A_1 = cm2(4.0 * a.half[up] * a.half[horiz[0]])
    rate = 0.0
    nC = 400
    for j in range(nC):
        ct = (j + 0.5) / nC
        st = math.sqrt(max(0.0, 1.0 - ct * ct))
        s = 0.0
        nE = 400
        for i in range(nE):
            E = a.emin * (a.emax / a.emin) ** ((i + 0.5) / nE)
            s += flux(E, ct) * E * math.log(a.emax / a.emin) / nE
        rate += s * (2 * math.pi * A_top * ct + 4 * st * (A_0 + A_1)) / nC

    rate_top = phi * A_top
    print(f"# model={a.model}  E={a.emin}-{a.emax} GeV", file=sys.stderr)
    print(f"# flux through a horizontal plane : {phi:.4e} cm^-2 s^-1"
          f"  ({phi*1e4:.1f} m^-2 s^-1)", file=sys.stderr)
    print(f"# box faces: top {A_top/1e4:.2f} m^2, sides {A_0/1e4:.2f} + {A_1/1e4:.2f} m^2",
          file=sys.stderr)
    print(f"# rate into the whole box : {rate:.1f} muons/s"
          f"   (through the top alone: {rate_top:.1f})", file=sys.stderr)
    print(f"# {a.nevents} muons  ->  live time {a.nevents/rate*1e3:.1f} ms",
          file=sys.stderr)
    print(f"# put this in the macro:  /generator/rate/set {rate:.1f}", file=sys.stderr)
    if a.stats:
        return

    areas = (A_top, A_0, A_1)
    fmax = find_fmax(flux, a.emin, a.emax, areas)
    frac_plus = CHARGE_RATIO / (1.0 + CHARGE_RATIO)
    out = sys.stdout.write

    for _ in range(a.nevents):
        E, ct, phi_az = sample(flux, rng, a.emin, a.emax, fmax, areas)
        st = math.sqrt(max(0.0, 1.0 - ct * ct))
        p = math.sqrt(max(E * E - MU_MASS * MU_MASS, 0.0))

        # direction: downward along the up-axis, azimuth as sampled (a box
        # that is not square presents more area to some azimuths)
        d = [0.0, 0.0, 0.0]
        d[up] = -ct
        d[horiz[0]] = st * math.cos(phi_az)
        d[horiz[1]] = st * math.sin(phi_az)

        # start on whichever face of the box the track enters through: pick the
        # top face weighted by its projected area, otherwise a side face
        pos = [0.0, 0.0, 0.0]
        wtop = abs(ct) * a.half[horiz[0]] * a.half[horiz[1]]
        w0 = abs(d[horiz[0]]) * a.half[up] * a.half[horiz[1]]
        w1 = abs(d[horiz[1]]) * a.half[up] * a.half[horiz[0]]
        pick = rng.random() * (wtop + w0 + w1)
        if pick < wtop:
            pos[up] = a.half[up]
            pos[horiz[0]] = rng.uniform(-a.half[horiz[0]], a.half[horiz[0]])
            pos[horiz[1]] = rng.uniform(-a.half[horiz[1]], a.half[horiz[1]])
        elif pick < wtop + w0:
            pos[horiz[0]] = -math.copysign(a.half[horiz[0]], d[horiz[0]])
            pos[up] = rng.uniform(-a.half[up], a.half[up])
            pos[horiz[1]] = rng.uniform(-a.half[horiz[1]], a.half[horiz[1]])
        else:
            pos[horiz[1]] = -math.copysign(a.half[horiz[1]], d[horiz[1]])
            pos[up] = rng.uniform(-a.half[up], a.half[up])
            pos[horiz[0]] = rng.uniform(-a.half[horiz[0]], a.half[horiz[0]])

        pdg = -13 if rng.random() < frac_plus else 13   # -13 is mu+
        out("1\n")
        out(f"1 {pdg} 0 0 {p*d[0]:.7g} {p*d[1]:.7g} {p*d[2]:.7g} "
            f"{MU_MASS:.10g} 0 {pos[0] + a.center[0]:.6g} {pos[1] + a.center[1]:.6g} "
            f"{pos[2] + a.center[2]:.6g} 0 0 0\n")


if __name__ == "__main__":
    main()
