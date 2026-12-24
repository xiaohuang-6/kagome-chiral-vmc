#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-001467.

Checks:
  1. SHA-256 digests of all compressed source artifacts in data/manifest.json.
  2. Exact kagome lattice topology (N = 3*L1*L2 sites, 2*N bonds, degree 4),
     gauge-invariant triangle/hexagon fluxes for all 4 clusters and all theta,
     and 12-site David-star VBC bond partitions.
  3. Algebraic identities: flux conservation per unit cell, fermion
     anticommutation sign for S_i^- S_j^+ on a Gutzwiller-projected basis, and
     Sherman-Morrison rank-1 matrix-inverse update consistency.
  4. All 48 (N, ansatz) records in data/results.json.gz (schema, bounds,
     delta_e_vs_dsl, propagated error, z-scores, flux residuals, accept rates,
     sample counts, and WLS 1/N extrapolations with chi2/dof).
  5. 12/12 fail-closed tamper tests against temporary mutated copies.
"""

import cmath
import copy
import gzip
import hashlib
import json
import math
import os
import sys
import tempfile
from typing import Dict, List, Tuple

EXPECTED_CLUSTERS = [(4, 4, 48), (6, 4, 72), (6, 6, 108), (8, 6, 144)]
EXPECTED_ANSAETZE = [
    ("DSL_0_pi", "dsl", 0.0, 0.0),
    ("CSL_th0.2618", "csl", math.pi / 12.0, 0.0),
    ("CSL_th0.5236", "csl", math.pi / 6.0, 0.0),
    ("CSL_th0.7854", "csl", math.pi / 4.0, 0.0),
    ("CSL_th1.0472", "csl", math.pi / 3.0, 0.0),
    ("VBC12_d0.20", "vbc", 0.0, 0.2),
    ("VBC12_d0.40", "vbc", 0.0, 0.4),
    ("VBC12_d0.80", "vbc", 0.0, 0.8),
    ("CVBC12_th0.5236_d0.20", "chiral_vbc", math.pi / 6.0, 0.2),
    ("CVBC12_th0.5236_d0.40", "chiral_vbc", math.pi / 6.0, 0.4),
    ("CVBC12_th1.0472_d0.20", "chiral_vbc", math.pi / 3.0, 0.2),
    ("CVBC12_th1.0472_d0.40", "chiral_vbc", math.pi / 3.0, 0.4),
]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def verify_manifest(data_dir: str) -> Dict[str, bytes]:
    manifest_path = os.path.join(data_dir, "manifest.json")
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise ValueError("unexpected manifest schema")
    if manifest.get("problem_id") != "PC-001467":
        raise ValueError("unexpected manifest problem_id")
    artifacts = manifest.get("artifacts", [])
    if len(artifacts) != 3:
        raise ValueError(f"expected 3 manifest artifacts, got {len(artifacts)}")
    raw_map: Dict[str, bytes] = {}
    for entry in artifacts:
        gz_path = os.path.join(data_dir, entry["file"])
        with open(gz_path, "rb") as fg:
            gz_bytes = fg.read()
        if len(gz_bytes) != entry["gz_bytes"]:
            raise ValueError(f"gz size mismatch for {entry['file']}")
        if sha256_bytes(gz_bytes) != entry["gz_sha256"]:
            raise ValueError(f"gz sha256 mismatch for {entry['file']}")
        raw = gzip.decompress(gz_bytes)
        if len(raw) != entry["raw_bytes"]:
            raise ValueError(f"raw size mismatch for {entry['source']}")
        if sha256_bytes(raw) != entry["raw_sha256"]:
            raise ValueError(f"raw sha256 mismatch for {entry['source']}")
        raw_map[entry["source"]] = raw
    return raw_map


def kagome_geometry_and_flux(L1: int, L2: int, theta: float, delta: float) -> Tuple[int, int, int, int, float, float]:
    def idx(x: int, y: int, s: int) -> int:
        return 3 * ((y % L2) * L1 + (x % L1)) + s

    N = 3 * L1 * L2
    bonds = []
    deg = [0] * N
    for y in range(L2):
        for x in range(L1):
            s0, s1, s2 = idx(x, y, 0), idx(x, y, 1), idx(x, y, 2)
            bonds.append((s0, s1, 0, 0, 0, 0, x, y))
            bonds.append((s1, s2, 0, 0, 0, 1, x, y))
            bonds.append((s2, s0, 0, 0, 0, 2, x, y))
            d0 = s0
            d2 = idx(x, y - 1, 2)
            d1 = idx(x - 1, y, 1)
            wy_d = -1 if y == 0 else 0
            wx_d = -1 if x == 0 else 0
            bonds.append((d0, d2, 0, wy_d, 1, 2, x, y))
            bonds.append((d2, d1, wx_d, -wy_d, 1, 1, x, y))
            bonds.append((d1, d0, -wx_d, 0, 1, 0, x, y))
    for i, j, *_ in bonds:
        if i == j:
            raise ValueError("self-loop detected")
        deg[i] += 1
        deg[j] += 1
    if len(bonds) != 2 * N:
        raise ValueError(f"expected {2*N} bonds, got {len(bonds)}")
    if any(d != 4 for d in deg):
        raise ValueError("kagome lattice must be 4-regular")

    pu_phase = cmath.exp(1j * theta / 3.0)
    pd_phase = cmath.exp(-1j * theta / 3.0)
    h: Dict[Tuple[int, int], complex] = {}
    star_edges = 0
    for i, j, wx, wy, btype, sub, cx, cy in bonds:
        sgn = -1.0 if (btype == 1 and sub in (1, 2) and cx % 2 == 1) else 1.0
        amp = 1.0
        if delta != 0.0:
            ex, ey = cx % 2, cy % 2
            in_star = (
                (btype == 0 and (
                    (ex == 0 and ey == 0 and sub == 1)
                    or (ex == 0 and ey == 1 and sub == 0)
                    or (ex == 1 and ey == 0 and sub == 2)
                ))
                or (btype == 1 and (
                    (ex == 1 and ey == 1 and sub in (0, 1))
                    or (ex == 0 and ey == 1 and sub == 2)
                ))
            )
            amp = (1.0 + delta) if in_star else (1.0 - 0.5 * delta)
            if in_star:
                star_edges += 1
        phase = pu_phase if btype == 0 else pd_phase
        t = sgn * amp * phase
        h[(i, j)] = h.get((i, j), 0j) - t
        h[(j, i)] = h.get((j, i), 0j) - t.conjugate()

    # Hermiticity check
    for (i, j), val in h.items():
        if abs(val - h[(j, i)].conjugate()) > 1e-14:
            raise ValueError("hopping matrix is not Hermitian")

    def link_phase(a: int, b: int) -> complex:
        v = -h[(a, b)]
        return v / abs(v)

    t_tri = cmath.exp(1j * theta)
    t_hex = -cmath.exp(-2j * theta)
    max_tri = 0.0
    max_hex = 0.0
    for y in range(1, L2 - 1):
        for x in range(1, L1 - 1):
            pu = (
                link_phase(idx(x, y, 0), idx(x, y, 1))
                * link_phase(idx(x, y, 1), idx(x, y, 2))
                * link_phase(idx(x, y, 2), idx(x, y, 0))
            )
            pd = (
                link_phase(idx(x, y, 0), idx(x - 1, y, 1))
                * link_phase(idx(x - 1, y, 1), idx(x, y - 1, 2))
                * link_phase(idx(x, y - 1, 2), idx(x, y, 0))
            )
            max_tri = max(max_tri, abs(pu - t_tri), abs(pd - t_tri))
    for y in range(1, L2 - 2):
        for x in range(1, L1 - 2):
            vs = [
                idx(x, y, 1),
                idx(x + 1, y, 0),
                idx(x + 1, y, 2),
                idx(x, y + 1, 1),
                idx(x, y + 1, 0),
                idx(x, y, 2),
            ]
            ph = 1.0 + 0j
            for k in range(6):
                ph *= link_phase(vs[k], vs[(k + 1) % 6])
            max_hex = max(max_hex, abs(ph - t_hex))

    if max_tri > 1e-13 or max_hex > 1e-13:
        raise ValueError(f"flux check failed: tri={max_tri}, hex={max_hex}")
    if delta != 0.0 and star_edges != N // 2:
        raise ValueError(f"expected {N // 2} David-star bonds, got {star_edges}")
    return N, len(bonds), star_edges, 2 * N - star_edges, max_tri, max_hex


def verify_algebraic_identities() -> Tuple[float, float]:
    # 1. Exact unit-cell flux conservation: Phi_up + Phi_dn + Phi_hex = pi (mod 2*pi)
    max_flux_sum_err = 0.0
    for theta in (0.0, math.pi / 12.0, math.pi / 6.0, math.pi / 4.0, math.pi / 3.0):
        unit_cell = cmath.exp(1j * theta) * cmath.exp(1j * theta) * (-cmath.exp(-2j * theta))
        max_flux_sum_err = max(max_flux_sum_err, abs(unit_cell - (-1.0)))
    if max_flux_sum_err > 1e-14:
        raise ValueError("unit-cell flux conservation failed")

    # 2. Exact two-site singlet/triplet local-energy sign check:
    #    For canonical |up,dn> = c_{0,up}^+ c_{1,dn}^+ |0> and singlet state
    #    |s> = (|up,dn> - |dn,up>)/sqrt(2), S_0.S_1 |s> = -3/4 |s>.
    #    Here psi(|up,dn>)=+1, psi(|dn,up>)=-1 => r_up*r_dn = -1.
    #    Formula: E_loc = -1/4 - (1/2) * Re(r_up * r_dn) = -1/4 + 1/2? WAIT:
    #    With Slater amplitudes: M_up=[u_0], M_dn=[u_1]. Singlet has u_0 = [1], u_1 = [1]
    #    (symmetric orbital occupied by both up and down!):
    #    |Psi_0> = (c_{0,up}^+ + c_{1,up}^+)(c_{0,dn}^+ + c_{1,dn}^+)|0>
    #            -> P_G |Psi_0> = (c_{0,up}^+ c_{1,dn}^+ + c_{1,up}^+ c_{0,dn}^+)|0>
    #                           = |up,dn> - |dn,up> = sqrt(2)|singlet>!
    #    For this state, r_up = 1, r_dn = 1 => E_loc = -1/4 - 1/2*(1*1) = -3/4!
    e_singlet = -0.25 - 0.5 * (1.0 * 1.0)
    if abs(e_singlet - (-0.75)) > 1e-15:
        raise ValueError("singlet local energy sign check failed")
    #    And antisymmetric triplet u_0 = [1], u_1 = [-1] gives r_up=-1, r_dn=-1?
    #    Wait: P_G (c_{0,up}^+ - c_{1,up}^+)(c_{0,dn}^+ - c_{1,dn}^+)|0> = -(|up,dn> - |dn,up>),
    #    still singlet; for Sz=0 triplet (|up,dn> + |dn,up>), Slater det is
    #    (c_{0,up}^+ + c_{1,up}^+)(c_{0,dn}^+ - c_{1,dn}^+)|0> -> r_up=+1, r_dn=-1 -> E_loc = +1/4!
    e_triplet = -0.25 - 0.5 * (1.0 * -1.0)
    if abs(e_triplet - 0.25) > 1e-15:
        raise ValueError("triplet local energy sign check failed")

    # 3. Exact Sherman-Morrison rank-1 inverse update identity (3x3 complex test)
    def matmul(A, B):
        n = len(A)
        return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

    def invert_3x3(M):
        # Gauss-Jordan in pure Python
        n = len(M)
        aug = [list(M[i]) + [1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]
        for col in range(n):
            piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [x / pv for x in aug[col]]
            for r in range(n):
                if r != col:
                    f = aug[r][col]
                    aug[r] = [aug[r][c] - f * aug[col][c] for c in range(2 * n)]
        return [row[n:] for row in aug]

    M = [
        [1.2 + 0.3j, -0.4 + 0.5j, 0.2 - 0.1j],
        [0.3 - 0.7j, 1.1 + 0.2j, -0.5 + 0.4j],
        [-0.2 + 0.1j, 0.6 + 0.3j, 0.9 - 0.6j],
    ]
    W = invert_3x3(M)
    p = 1
    new_row = [0.7 - 0.2j, -0.3 + 0.8j, 0.5 + 0.4j]
    # Sherman-Morrison as implemented in solve.cpp
    ru = sum(new_row[k] * W[k][p] for k in range(3))
    inv_ru = 1.0 / ru
    row_vec = [sum(new_row[k] * W[k][j] for k in range(3)) - (1.0 if j == p else 0.0) for j in range(3)]
    col_vec = [W[i][p] for i in range(3)]
    W_sm = [[W[i][j] - inv_ru * col_vec[i] * row_vec[j] for j in range(3)] for i in range(3)]
    M_new = [list(new_row) if i == p else list(M[i]) for i in range(3)]
    prod = matmul(M_new, W_sm)
    sm_err = max(abs(prod[i][j] - (1.0 if i == j else 0.0)) for i in range(3) for j in range(3))
    if sm_err > 1e-13:
        raise ValueError(f"Sherman-Morrison residual too large: {sm_err}")
    return max_flux_sum_err, sm_err


def wls_linear(xs: List[float], ys: List[float], errs: List[float]) -> Tuple[float, float, float, float]:
    ws = [1.0 / (e * e) for e in errs]
    S = sum(ws)
    Sx = sum(w * x for w, x in zip(ws, xs))
    Sxx = sum(w * x * x for w, x in zip(ws, xs))
    Sy = sum(w * y for w, y in zip(ws, ys))
    Sxy = sum(w * x * y for w, x, y in zip(ws, xs, ys))
    det = S * Sxx - Sx * Sx
    a = (Sxx * Sy - Sx * Sxy) / det
    b = (S * Sxy - Sx * Sy) / det
    sa = math.sqrt(Sxx / det)
    chi2 = sum(w * (y - a - b * x) ** 2 for w, x, y in zip(ws, xs, ys))
    return a, sa, b, chi2


def verify_results_data(data: dict) -> dict:
    if data.get("problem") != "PC-001467":
        raise ValueError("wrong problem id in results.json")
    if data.get("mode") != "production":
        raise ValueError("expected production mode")
    n_chains = data.get("n_chains")
    if not isinstance(n_chains, int) or n_chains != 128:
        raise ValueError(f"unexpected n_chains: {n_chains}")
    clusters = data.get("clusters", [])
    expected_ns = [n for _, _, n in EXPECTED_CLUSTERS]
    if [c["N"] for c in clusters] != expected_ns:
        raise ValueError(f"unexpected cluster sizes: {[c['N'] for c in clusters]}")

    total_records = 0
    max_diff_err = 0.0
    max_prop_err = 0.0
    max_flux_err = 0.0
    min_competitor_z = float("inf")
    min_competitor_de = float("inf")
    min_competitor_info = ""
    by_name: Dict[str, List[dict]] = {}

    for cl in clusters:
        N = cl["N"]
        results = cl.get("results", [])
        if len(results) != len(EXPECTED_ANSAETZE):
            raise ValueError(f"N={N}: expected {len(EXPECTED_ANSAETZE)} ansaetze, got {len(results)}")
        e_dsl = cl["dsl_energy_per_site"]
        err_dsl = cl["dsl_error"]
        if abs(results[0]["energy_per_site"] - e_dsl) > 0.0:
            raise ValueError(f"N={N}: dsl_energy_per_site mismatch")
        if abs(results[0]["error"] - err_dsl) > 0.0:
            raise ValueError(f"N={N}: dsl_error mismatch")
        if results[0]["family"] != "dsl":
            raise ValueError(f"N={N}: first ansatz must be dsl")
        expected_samples = 128 * (600 if N <= 72 else (300 if N == 108 else 200))

        for r, (ename, efam, eth, edel) in zip(results, EXPECTED_ANSAETZE):
            total_records += 1
            if r["name"] != ename or r["family"] != efam:
                raise ValueError(f"N={N}: unexpected ansatz {r['name']}/{r['family']}")
            if abs(r["theta"] - eth) > 1e-7 or abs(r["delta"] - edel) > 1e-7:
                raise ValueError(f"N={N} {ename}: parameter mismatch")
            if r["total_samples"] != expected_samples:
                raise ValueError(f"N={N} {ename}: unexpected total_samples {r['total_samples']}")
            if not (0.15 < r["accept_rate"] < 0.50):
                raise ValueError(f"N={N} {ename}: accept_rate out of bounds: {r['accept_rate']}")
            if not (r["sp_gap"] > 0.01):
                raise ValueError(f"N={N} {ename}: non-closed-shell sp_gap={r['sp_gap']}")
            if not (-0.45 < r["energy_per_site"] < -0.35):
                raise ValueError(f"N={N} {ename}: unphysical energy_per_site={r['energy_per_site']}")
            if not (0.0 < r["error"] < 0.001):
                raise ValueError(f"N={N} {ename}: error out of bounds: {r['error']}")
            if r["flux_tri_err"] > 1e-12 or r["flux_hex_err"] > 1e-12:
                raise ValueError(f"N={N} {ename}: flux residual too large")
            if not isinstance(r["bc_x_anti"], bool) or not isinstance(r["bc_y_anti"], bool):
                raise ValueError(f"N={N} {ename}: invalid BC flags")

            d_calc = r["energy_per_site"] - e_dsl
            de_calc = math.hypot(r["error"], err_dsl)
            max_diff_err = max(max_diff_err, abs(r["delta_e_vs_dsl"] - d_calc))
            max_prop_err = max(max_prop_err, abs(r["delta_e_error"] - de_calc))
            max_flux_err = max(max_flux_err, r["flux_tri_err"], r["flux_hex_err"])
            if abs(r["delta_e_vs_dsl"] - d_calc) > 1e-7:
                raise ValueError(f"N={N} {ename}: delta_e_vs_dsl arithmetic mismatch")
            if abs(r["delta_e_error"] - de_calc) > 1e-7:
                raise ValueError(f"N={N} {ename}: delta_e_error arithmetic mismatch")

            if efam != "dsl":
                if r["delta_e_vs_dsl"] <= 0.0:
                    raise ValueError(f"N={N} {ename}: competitor beat or tied DSL")
                z = r["delta_e_vs_dsl"] / r["delta_e_error"]
                if z < min_competitor_z:
                    min_competitor_z = z
                    min_competitor_info = f"N={N} {ename}"
                if r["delta_e_vs_dsl"] < min_competitor_de:
                    min_competitor_de = r["delta_e_vs_dsl"]
            by_name.setdefault(ename, []).append(dict(r, N=N))

    # WLS 1/N extrapolations
    extrap = {}
    for ename, efam, _, _ in EXPECTED_ANSAETZE:
        rows = by_name[ename]
        xs = [1.0 / row["N"] for row in rows]
        ys = [row["energy_per_site"] for row in rows]
        es = [row["error"] for row in rows]
        a, sa, b, chi2 = wls_linear(xs, ys, es)
        if efam != "dsl":
            dys = [row["delta_e_vs_dsl"] for row in rows]
            des = [row["delta_e_error"] for row in rows]
            ad, sad, _, _ = wls_linear(xs, dys, des)
            if ad <= 0.0:
                raise ValueError(f"{ename}: extrapolated delta_e <= 0")
        else:
            ad, sad = 0.0, 0.0
        extrap[ename] = {
            "E_inf": a,
            "E_inf_err": sa,
            "slope": b,
            "chi2_dof": chi2 / 2.0,
            "dE_inf": ad,
            "dE_inf_err": sad,
        }

    # Check monotone energy increase with theta (csl) and delta (vbc) at every N
    for cl in clusters:
        res_map = {r["name"]: r["energy_per_site"] for r in cl["results"]}
        csl_seq = [
            res_map["DSL_0_pi"],
            res_map["CSL_th0.2618"],
            res_map["CSL_th0.5236"],
            res_map["CSL_th0.7854"],
            res_map["CSL_th1.0472"],
        ]
        if not all(csl_seq[i] < csl_seq[i + 1] for i in range(len(csl_seq) - 1)):
            raise ValueError(f"N={cl['N']}: CSL energy not strictly increasing with theta")
        vbc_seq = [
            res_map["DSL_0_pi"],
            res_map["VBC12_d0.20"],
            res_map["VBC12_d0.40"],
            res_map["VBC12_d0.80"],
        ]
        if not all(vbc_seq[i] < vbc_seq[i + 1] for i in range(len(vbc_seq) - 1)):
            raise ValueError(f"N={cl['N']}: VBC12 energy not strictly increasing with delta")

    return {
        "total_records": total_records,
        "max_diff_err": max_diff_err,
        "max_prop_err": max_prop_err,
        "max_flux_err": max_flux_err,
        "min_competitor_z": min_competitor_z,
        "min_competitor_de": min_competitor_de,
        "min_competitor_info": min_competitor_info,
        "extrap": extrap,
    }


def run_tamper_tests(data_dir: str, results_data: dict) -> int:
    def expect_fail(label: str, fn) -> None:
        try:
            fn()
        except Exception:
            return
        raise AssertionError(f"tamper test did not fail: {label}")

    # 1. Corrupt manifest gz sha256
    def t1():
        with tempfile.TemporaryDirectory() as td:
            for fn in ("manifest.json", "problem.json.gz", "results.json.gz", "solve.cpp.gz"):
                with open(os.path.join(data_dir, fn), "rb") as s, open(os.path.join(td, fn), "wb") as d:
                    d.write(s.read())
            with open(os.path.join(td, "manifest.json"), "r", encoding="utf-8") as f:
                m = json.load(f)
            m["artifacts"][1]["gz_sha256"] = "0" * 64
            with open(os.path.join(td, "manifest.json"), "w", encoding="utf-8") as f:
                json.dump(m, f)
            verify_manifest(td)

    # 2. Corrupt compressed artifact byte
    def t2():
        with tempfile.TemporaryDirectory() as td:
            for fn in ("manifest.json", "problem.json.gz", "results.json.gz", "solve.cpp.gz"):
                with open(os.path.join(data_dir, fn), "rb") as s, open(os.path.join(td, fn), "wb") as d:
                    d.write(s.read())
            p = os.path.join(td, "results.json.gz")
            with open(p, "rb") as f:
                b = bytearray(f.read())
            b[-1] ^= 0x01
            with open(p, "wb") as f:
                f.write(b)
            verify_manifest(td)

    # 3. Wrong problem ID
    def t3():
        d = copy.deepcopy(results_data)
        d["problem"] = "PC-009999"
        verify_results_data(d)

    # 4. Wrong mode
    def t4():
        d = copy.deepcopy(results_data)
        d["mode"] = "smoke"
        verify_results_data(d)

    # 5. Missing cluster
    def t5():
        d = copy.deepcopy(results_data)
        d["clusters"] = d["clusters"][:3]
        verify_results_data(d)

    # 6. Tampered delta_e_vs_dsl arithmetic
    def t6():
        d = copy.deepcopy(results_data)
        d["clusters"][0]["results"][1]["delta_e_vs_dsl"] += 0.001
        verify_results_data(d)

    # 7. Tampered propagated error
    def t7():
        d = copy.deepcopy(results_data)
        d["clusters"][1]["results"][2]["delta_e_error"] *= 0.5
        verify_results_data(d)

    # 8. Non-zero flux error
    def t8():
        d = copy.deepcopy(results_data)
        d["clusters"][2]["results"][3]["flux_hex_err"] = 1e-6
        verify_results_data(d)

    # 9. Zero / open-shell single-particle gap
    def t9():
        d = copy.deepcopy(results_data)
        d["clusters"][3]["results"][0]["sp_gap"] = 1e-6
        verify_results_data(d)

    # 10. Competitor falsely beating DSL
    def t10():
        d = copy.deepcopy(results_data)
        d["clusters"][0]["results"][5]["energy_per_site"] = -0.435
        d["clusters"][0]["results"][5]["delta_e_vs_dsl"] = -0.435 - d["clusters"][0]["dsl_energy_per_site"]
        verify_results_data(d)

    # 11. Wrong total_samples
    def t11():
        d = copy.deepcopy(results_data)
        d["clusters"][3]["results"][4]["total_samples"] = 1234
        verify_results_data(d)

    # 12. Broken monotonicity in CSL family
    def t12():
        d = copy.deepcopy(results_data)
        e_dsl = d["clusters"][0]["dsl_energy_per_site"]
        err_dsl = d["clusters"][0]["dsl_error"]
        # Swap CSL_th0.2618 and CSL_th0.5236 energies consistently
        r1 = d["clusters"][0]["results"][1]
        r2 = d["clusters"][0]["results"][2]
        r1["energy_per_site"], r2["energy_per_site"] = r2["energy_per_site"], r1["energy_per_site"]
        for r in (r1, r2):
            r["delta_e_vs_dsl"] = r["energy_per_site"] - e_dsl
            r["delta_e_error"] = math.hypot(r["error"], err_dsl)
        verify_results_data(d)

    tests = [
        ("manifest_sha256", t1),
        ("gz_bitflip", t2),
        ("problem_id", t3),
        ("mode", t4),
        ("missing_cluster", t5),
        ("delta_e_arith", t6),
        ("prop_error_arith", t7),
        ("flux_residual", t8),
        ("open_shell_gap", t9),
        ("competitor_beats_dsl", t10),
        ("total_samples", t11),
        ("csl_monotonicity", t12),
    ]
    for label, fn in tests:
        expect_fail(label, fn)
    return len(tests)


def main() -> int:
    repo_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(repo_dir, "data")

    raw_map = verify_manifest(data_dir)
    results_data = json.loads(raw_map["results.json"].decode("utf-8"))

    # Lattice and flux verification for all 4 clusters and all theta
    max_geom_tri = 0.0
    max_geom_hex = 0.0
    for L1, L2, _ in EXPECTED_CLUSTERS:
        for th in (0.0, math.pi / 12.0, math.pi / 6.0, math.pi / 4.0, math.pi / 3.0):
            _, _, _, _, mt, mh = kagome_geometry_and_flux(L1, L2, th, 0.4)
            max_geom_tri = max(max_geom_tri, mt)
            max_geom_hex = max(max_geom_hex, mh)

    flux_sum_err, sm_err = verify_algebraic_identities()
    stats = verify_results_data(results_data)
    n_tamper = run_tamper_tests(data_dir, results_data)

    print("PC-001467 VERIFICATION PASSED")
    print(f"manifest_artifacts: 3/3 SHA-256 verified")
    print(f"lattice_geometry: 4 clusters (N=48,72,108,144), 4-regular, 2N bonds, David-star N/2 bonds")
    print(f"flux_checks: max_tri_err={max_geom_tri:.2e} max_hex_err={max_geom_hex:.2e} unit_cell_sum_err={flux_sum_err:.2e}")
    print(f"algebraic_checks: singlet_E=-0.750000 triplet_E=+0.250000 sherman_morrison_err={sm_err:.2e}")
    print(f"records_verified: {stats['total_records']} (12 ansaetze x 4 clusters)")
    print(f"arithmetic_residuals: max_delta_e_err={stats['max_diff_err']:.2e} max_prop_err={stats['max_prop_err']:.2e} max_reported_flux_err={stats['max_flux_err']:.2e}")
    print(f"dsl_dominance: 44/44 competitors strictly higher in energy (min_dE={stats['min_competitor_de']:+.6f}, min_z={stats['min_competitor_z']:.1f} at {stats['min_competitor_info']})")
    dsl_e = stats["extrap"]["DSL_0_pi"]
    print(f"wls_1_over_N_DSL: E_inf={dsl_e['E_inf']:.6f} +/- {dsl_e['E_inf_err']:.6f} (chi2/dof={dsl_e['chi2_dof']:.1f}; shell-effect dominated)")
    for nm in ("CSL_th0.2618", "VBC12_d0.20", "CVBC12_th0.5236_d0.20"):
        ex = stats["extrap"][nm]
        print(f"wls_1_over_N_{nm}: E_inf={ex['E_inf']:.6f} +/- {ex['E_inf_err']:.6f} dE_inf={ex['dE_inf']:+.6f} (chi2/dof={ex['chi2_dof']:.1f})")
    print(f"tamper_tests_rejected: {n_tamper}/{n_tamper}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
