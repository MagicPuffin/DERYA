#!/usr/bin/env python3
"""Generate exact-solution oracle data for the V&V regression suite.

Writes tests/oracle_data/<case>.json. Each entry is checked into the repo
(small, decouples C++ test runs from needing Python+ExactPack installed) but
this script is kept so the data is reproducible/regenerable.

Usage: python3 scripts/gen_oracle_data.py [case ...]   (default: all cases)

Regenerating a case on another machine can change values by 1 ulp (see
docs/SETUP.md), so name only the cases you mean to regenerate.
"""
import json
import pathlib
import sys
import warnings

import numpy as np
from exactpack.solvers.guderley import Guderley
from exactpack.solvers.guderley.eexp import eexp
from exactpack.solvers.guderley.ramsey import get_shock_position
from exactpack.solvers.noh import PlanarNoh
from exactpack.solvers.riemann.ep_riemann import IGEOS_Solver
from exactpack.solvers.sedov import Sedov

OUT_DIR = pathlib.Path(__file__).parent.parent / "tests" / "oracle_data"


def gen_sod():
    """Standard Sod shocktube. IGEOS_Solver's defaults ARE the Sod problem
    (xd0=0.5, rho_l=1/p_l=1 vs rho_r=0.125/p_r=0.1, gamma=1.4 both sides) —
    note the class is *not* named `Sod`; it's the general ideal-gas Riemann
    solver, Sod-configured by default."""
    solver = IGEOS_Solver()
    x = np.linspace(0.0, 1.0, 201)
    result = solver(x, t=0.2)
    return {
        "case": "sod",
        "description": "Sod shocktube, ExactPack IGEOS_Solver defaults",
        "t": 0.2,
        "x": x.tolist(),
        "density": result["density"].tolist(),
        "pressure": result["pressure"].tolist(),
        "velocity": result["velocity"].tolist(),
    }


def gen_leblanc():
    """LeBlanc shock tube (decisions.md, "v0.3 test problems"): gamma = 5/3,
    (rho, eps) = (1, 0.1) for x < 3 and (1e-3, 1e-7) beyond, at rest, x in
    [0, 9], t = 6. Sampled every 0.005 (the 900-cell mesh's cell is 0.01).
    IGEOS_Solver gives no jump positions, so they come from its own star
    state: the contact moves at u*, the shock at rho2 u* / (rho2 - rho_r)
    (mass conservation across it, the gas ahead at rest). The rarefaction's
    ends are continuous, not jumps."""
    gamma, t, x0 = 5.0 / 3.0, 6.0, 3.0
    rho_l, eps_l, rho_r, eps_r = 1.0, 0.1, 1e-3, 1e-7
    solver = IGEOS_Solver(xmin=0.0, xd0=x0, xmax=9.0, gl=gamma, gr=gamma,
                          rl=rho_l, ul=0.0, pl=(gamma - 1.0) * rho_l * eps_l,
                          rr=rho_r, ur=0.0, pr=(gamma - 1.0) * rho_r * eps_r)
    x = np.linspace(0.0, 9.0, 1801)
    with warnings.catch_warnings():
        # Its JWL branch divides by zero for an ideal gas.
        warnings.simplefilter("ignore", RuntimeWarning)
        result = solver(x, t=t)
        # Between the contact and the shock at t = 6 (6.731, 7.975).
        star = solver(np.array([7.5]), t=t)
    u_star, rho_2 = float(star["velocity"][0]), float(star["density"][0])
    jumps = [x0 + u_star * t, x0 + rho_2 * u_star / (rho_2 - rho_r) * t]
    return {
        "case": "leblanc",
        "description": "LeBlanc shock tube, ExactPack IGEOS_Solver, gamma = 5/3, "
                       "(rho, eps) = (1, 0.1) | (1e-3, 1e-7) at x = 3",
        "t": t,
        "gamma": gamma,
        "x": x.tolist(),
        "density": result["density"].tolist(),
        "pressure": result["pressure"].tolist(),
        "velocity": result["velocity"].tolist(),
        "specific_internal_energy": result["specific_internal_energy"].tolist(),
        "jumps": jumps,
    }


def gen_noh():
    """Planar Noh: cold gas, rho0 = 1, u0 = -1 toward a wall at x = 0,
    gamma = 5/3. The shock is at x = t/3 = 0.2 at t = 0.6, with rho = 4,
    eps = 1/2, P = 4/3 and u = 0 behind it. ExactPack's pressure formula
    hard-codes gamma = 5/3 (it is not (gamma-1) rho eps for other gamma), so
    keep gamma = 5/3 here."""
    gamma = 5.0 / 3.0
    # PlanarNoh takes only gamma; rho0 = 1 and u0 = -1 are fixed defaults.
    solver = PlanarNoh(gamma=gamma)
    assert solver.rho0 == 1.0 and solver.u0 == -1.0
    x = np.linspace(0.0, 1.0, 201)
    with warnings.catch_warnings():
        # Its unused spherical-convergence branch divides by x = 0.
        warnings.simplefilter("ignore", RuntimeWarning)
        result = solver(x, t=0.6)
    return {
        "case": "noh",
        "description": "Planar Noh, ExactPack PlanarNoh, gamma = 5/3, rho0 = 1, u0 = -1",
        "t": 0.6,
        "gamma": gamma,
        "x": x.tolist(),
        "density": result["density"].tolist(),
        "pressure": result["pressure"].tolist(),
        "velocity": result["velocity"].tolist(),
        "specific_internal_energy": result["specific_internal_energy"].tolist(),
        # Discontinuity positions: comparisons must not interpolate across them.
        "jumps": [float(j) for j in result.jumps],
    }


def gen_saltzman():
    """Saltzman piston: cold gas, rho0 = 1, at rest, gamma = 5/3, pushed by a
    piston at x = t (velocity 1). It is planar Noh in the piston's frame
    (x' = x - t, u' = u - 1), so it comes from PlanarNoh shifted back: shock at
    x = 4t/3 = 0.8 at t = 0.6, rho = 4, u = 1, eps = 1/2, P = 4/3 behind it.
    Sampled only where there is gas, x in [t, 1]."""
    gamma = 5.0 / 3.0
    t = 0.6
    solver = PlanarNoh(gamma=gamma)
    assert solver.rho0 == 1.0 and solver.u0 == -1.0
    x = np.linspace(t, 1.0, 81)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        result = solver(x - t, t=t)
    return {
        "case": "saltzman",
        "description": "Saltzman piston (u = 1, gamma = 5/3, rho0 = 1), from ExactPack "
                       "PlanarNoh in the piston frame",
        "t": t,
        "gamma": gamma,
        "x": x.tolist(),
        "density": result["density"].tolist(),
        "pressure": result["pressure"].tolist(),
        "velocity": (result["velocity"] + 1.0).tolist(),
        "specific_internal_energy": result["specific_internal_energy"].tolist(),
        "jumps": [float(j) + t for j in result.jumps],
    }


def sedov_at_own_points(name, geometry, gamma, eblast, t, r_max):
    """ExactPack's Sedov (rho0 = 1, cold, at rest) at t on r in [0, r_max], at
    its own evaluation points, 3001 of them (its default npts): it evaluates
    the solution on that grid and interpolates linearly to the points asked
    for, so a point between its last one behind the shock and its first ahead
    would get a value interpolated across the jump (v0.3's cylindrical oracle
    had 2.46 for ~6 at r = 1 that way, until Task 46b). Checked: the shock is
    the one jump, the density rises monotonically behind it to within 0.1 of
    the strong-shock jump (g+1)/(g-1) = 6 at the last point before it, and the
    mass inside the shock is the gas it swept (printed). Returns the radii,
    ExactPack's result and the shock radius."""
    solver = Sedov(geometry=geometry, gamma=gamma, rho0=1.0, omega=0.0, eblast=eblast)
    r = np.linspace(0.0, r_max, 3001)
    with warnings.catch_warnings():
        # Its self-similar integrals overflow toward the origin.
        warnings.simplefilter("ignore", RuntimeWarning)
        result = solver(r, t=t)
    assert len(result.jumps) == 1
    jump = float(result.jumps[0])
    behind = r < jump
    rho = result["density"]
    rho_shock = (gamma + 1.0) / (gamma - 1.0)
    assert np.all(np.diff(rho[behind]) > 0.0) and abs(rho[behind][-1] - rho_shock) < 0.1
    # The trapezoid closed with the strong-shock value at the shock.
    rs, rhos = np.append(r[behind], jump), np.append(rho[behind], rho_shock)
    if geometry == 2:
        swept, label = np.pi * jump ** 2, "pi r_s^2"
        mass = np.trapezoid(2.0 * np.pi * rs * rhos, rs)
    else:
        swept, label = 4.0 / 3.0 * np.pi * jump ** 3, "4/3 pi r_s^3"
        mass = np.trapezoid(4.0 * np.pi * rs ** 2 * rhos, rs)
    print(f"{name}: shock at {jump:.9f}, rho behind it {rho[behind][-1]:.4f}, mass "
          f"inside / ({label}) - 1 = {mass / swept - 1.0:.1e}", flush=True)
    return r, result, jump


def gen_sedov():
    """Cylindrical Sedov (decisions.md, "v0.3 test problems"): gamma = 1.4,
    rho0 = 1, a cold gas at rest, the blast at the origin. ExactPack's
    eblast is for the full plane, so it is 4 x 0.246019, the quarter plane's
    energy per unit length (shock at r = 1 at t = 1; CylindricalSedov's
    default energy puts it at 0.75). Sampled on r in [0, 1.7] (the box
    [0, 1.2]^2 reaches r = 1.697) at ExactPack's own evaluation points (every
    5.7e-4; the 120 mesh's cell is 0.01), with the shock (at 1.0000005) as
    the one jump: see sedov_at_own_points (Task 46b; before it, every 0.001,
    so the sample at r = 1 was interpolated across the shock)."""
    gamma, t, e_quarter = 1.4, 1.0, 0.246019
    r, result, jump = sedov_at_own_points("sedov", 2, gamma, 4.0 * e_quarter, t, 1.7)
    return {
        "case": "sedov",
        "description": "Cylindrical Sedov, ExactPack Sedov(geometry=2), gamma = 1.4, "
                       "rho0 = 1, eblast = 4 x 0.246019 (quarter plane 0.246019 per "
                       "unit length); x is the radius, sampled at ExactPack's own "
                       "evaluation points",
        "t": t,
        "gamma": gamma,
        "energy_per_length_quarter": e_quarter,
        "x": r.tolist(),
        "density": result["density"].tolist(),
        "pressure": result["pressure"].tolist(),
        "velocity": result["velocity"].tolist(),
        "specific_internal_energy": result["specific_internal_energy"].tolist(),
        "jumps": [jump],
    }


def gen_sedov_sphere():
    """Spherical Sedov (decisions.md, "v0.5 setups"): gamma = 1.4, rho0 = 1,
    a cold gas at rest, the blast at the origin. The thesis's cube (Sec. 3.5)
    and the paper's eighth sphere hold an eighth of the sphere, E = 0.106384,
    so ExactPack's eblast is 8 x 0.106384 = 0.851072 (the paper's E0): shock
    at r = 1 at t = 1, rho = 6 behind it. Sampled on r in [0, 2.1] (the cube
    [0, 1.2]^3 reaches r = 2.078) at ExactPack's own evaluation points (every
    7e-4; the 80^3 cube's cell is 0.015): see sedov_at_own_points."""
    gamma, t, e_eighth = 1.4, 1.0, 0.106384
    r, result, jump = sedov_at_own_points("sedov_sphere", 3, gamma, 8.0 * e_eighth, t, 2.1)
    return {
        "case": "sedov_sphere",
        "description": "Spherical Sedov, ExactPack Sedov(geometry=3), gamma = 1.4, rho0 = 1, "
                       "eblast = 8 x 0.106384 = 0.851072 (an eighth of the sphere 0.106384); "
                       "x is the radius, sampled at ExactPack's own evaluation points",
        "t": t,
        "gamma": gamma,
        "energy_eighth": e_eighth,
        "x": r.tolist(),
        "density": result["density"].tolist(),
        "pressure": result["pressure"].tolist(),
        "velocity": result["velocity"].tolist(),
        "specific_internal_energy": result["specific_internal_energy"].tolist(),
        "jumps": [jump],
    }


# ExactPack's Guderley takes t in Caramana-Whalen time, t = F (t_L + 1), but
# returns velocities and pressures in Lazarus time t_L (ramsey.state: the
# shock moves at dr/dt_L = -1/lambda at r = 1, and u = -0.696 just behind it
# is 2/(gamma + 1) of that). A run started from its t = 0 profile would then
# reach its t = 0.6 profile at t = 0.6 / F. The oracle is rescaled to
# Caramana-Whalen time instead (Task 24): u and the sound speed / F, P and
# eps / F^2, rho unchanged, so a run's clock is t, the converging shock is at
# r_s(t) = (1 - t / F)^(1/lambda) and reaches the axis at t = F.
GUDERLEY_F = 0.750024322


def gen_guderley():
    """Cylindrical Guderley (decisions.md, "v0.3 test problems"): gamma =
    1.4, rho0 = 1, a cold gas at rest ahead of a converging shock at r = 1 at
    t = 0, collapse on the axis at t = F = 0.750024322, reflected after.
    Three profiles, each every 0.001 on r in [0, 3] (the mesh's r range), in
    Caramana-Whalen time (rescaled, see GUDERLEY_F): t = 0, the initial data
    (initial.radial_profile), and t = 0.6 and 0.9, the comparison times. At
    t = 0.9 the samples start at r = 0.001: after the reflection r = 0 is the
    similarity variable's x = infinity, where the solver does not converge
    (it gives rho 0.11 at r = 1e-6 and 1e-4, 16 at 1e-3). The jumps: the
    converging shock (t = 0 and 0.6), the reflected one at (t_L / B)^(1/lambda)
    (t = 0.9; B = 2.8156, ExactPack's root of its Guderley function)."""
    gamma, f = 1.4, GUDERLEY_F
    lam = eexp(2, gamma)
    b = get_shock_position(2, gamma, lam)
    solver = Guderley(geometry=2, gamma=gamma, rho0=1.0)
    profiles = []
    for t in (0.0, 0.6, 0.9):
        t_lazarus = t / f - 1.0
        r = np.linspace(0.0, 3.0, 3001)
        if t_lazarus > 0.0:
            r = r[1:]
        with warnings.catch_warnings():
            # r = 0 before the collapse: x = -inf, the cold state.
            warnings.simplefilter("ignore", RuntimeWarning)
            result = solver(r, t=t)
        if t_lazarus < 0.0:
            jumps = [(-t_lazarus) ** (1.0 / lam)]
        else:
            jumps = [(t_lazarus / b) ** (1.0 / lam)]
        profiles.append({
            "t": t,
            "x": r.tolist(),
            "density": result["density"].tolist(),
            "velocity": (result["velocity"] / f).tolist(),
            "pressure": (result["pressure"] / f**2).tolist(),
            "sound_speed": (result["sound_speed"] / f).tolist(),
            "specific_internal_energy": (result["specific_internal_energy"] / f**2).tolist(),
            "jumps": jumps,
        })
        print(f"guderley: t = {t} done, jump at {jumps[0]:.6f}", flush=True)
    return {
        "case": "guderley",
        "description": "Cylindrical Guderley, ExactPack Guderley(geometry=2), gamma = 1.4, "
                       "rho0 = 1; x is the radius, velocity the radial velocity. Rescaled "
                       "to Caramana-Whalen time t (ExactPack's own values are in Lazarus "
                       "time): velocity and sound speed / 0.750024322, pressure and "
                       "internal energy / 0.750024322^2. Converging shock at "
                       "(1 - t / 0.750024322)^(1 / lambda), lambda = %.10f" % lam,
        "gamma": gamma,
        "lambda": lam,
        "B": b,
        "t_collapse": f,
        "profiles": profiles,
    }


CASES = {
    "sod": gen_sod,
    "noh": gen_noh,
    "saltzman": gen_saltzman,
    "leblanc": gen_leblanc,
    "sedov": gen_sedov,
    "sedov_sphere": gen_sedov_sphere,
    "guderley": gen_guderley,
}


def main():
    names = sys.argv[1:] or list(CASES)
    unknown = [n for n in names if n not in CASES]
    if unknown:
        sys.exit(f"unknown case(s) {unknown}; known: {list(CASES)}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for name in names:
        data = CASES[name]()
        out_path = OUT_DIR / f"{name}.json"
        out_path.write_text(json.dumps(data, indent=2))
        points = (len(data["x"]) if "x" in data
                  else " + ".join(str(len(p["x"])) for p in data["profiles"]))
        print(f"wrote {out_path} ({points} points)")


if __name__ == "__main__":
    main()
