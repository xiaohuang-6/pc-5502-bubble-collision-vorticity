#!/usr/bin/env python3
"""Independent pure-stdlib verifier for PC-5502 (3D Higgsless vortical flow & GW split)."""
import copy
import gzip
import hashlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")


def is_finite_tree(x):
    if isinstance(x, bool) or isinstance(x, int) or isinstance(x, str) or x is None:
        return True
    if isinstance(x, float):
        return math.isfinite(x)
    if isinstance(x, list):
        return all(is_finite_tree(v) for v in x)
    if isinstance(x, dict):
        return all(is_finite_tree(v) for v in x.values())
    return False


def kappa_espinosa(alpha, vw):
    cs = 1.0 / math.sqrt(3.0)
    vJ = (cs + math.sqrt(alpha * alpha + 2.0 * alpha / 3.0)) / (1.0 + alpha)
    kA = (vw ** 1.2) * 6.9 * alpha / (1.36 - 0.037 * math.sqrt(alpha) + alpha)
    kB = alpha ** 0.4 / (0.017 + (0.997 + alpha) ** 0.4)
    kC = math.sqrt(alpha) / (0.135 + math.sqrt(0.98 + alpha))
    kD = alpha / (0.73 + 0.083 * math.sqrt(alpha) + alpha)
    ds = -0.9 * math.log(math.sqrt(alpha) / (1.0 + alpha))
    if vw < cs:
        val = (cs ** 2.2 * kA * kB) / ((cs ** 2.2 - vw ** 2.2) * kB + vw * cs ** 1.2 * kA)
        reg = "deflagration"
    elif vw < vJ:
        val = kB + (vw - cs) * ds + ((vw - cs) / (vJ - cs)) ** 3 * (kC - kB - (vJ - cs) * ds)
        reg = "hybrid"
    else:
        val = ((vJ - 1.0) ** 3 * vJ ** 2.5 * vw ** (-2.5) * kC * kD) / (
            ((vJ - 1.0) ** 3 - (vw - 1.0) ** 3) * vJ ** 2.5 * kC + (vw - 1.0) ** 3 * kD
        )
        reg = "detonation"
    return val, vJ, reg


def validate_shard(r, expected_pair=None):
    """Raise AssertionError on any physics, conservation, spectral, or schema violation."""
    assert is_finite_tree(r), "non-finite value (NaN/Inf)"
    assert r["problem"] == "PC-5502", "wrong problem id"
    assert r["N"] == 512 and r["final"] is True, "incomplete or wrong grid"
    assert r["Nbubbles"] == len(r["bubbles"]) == 86, "bubble count mismatch"
    assert abs(r["Rstar"] - r["N"] / (r["Nbubbles"] ** (1.0 / 3.0))) < 1e-3, "Rstar mismatch"
    beta_exp = r["vw"] * ((8.0 * math.pi * 100.0) ** (1.0 / 3.0)) / r["N"]
    assert abs(r["beta"] - beta_exp) / beta_exp < 1e-4, "beta mismatch"
    if expected_pair is not None:
        assert (r["alpha"], r["vw"]) == expected_pair, "grid parameter mismatch"

    ts = r["timeseries"]
    assert len(ts) >= 100, "timeseries too short"
    E0 = ts[0][3]
    dE_rel = max(abs(row[3] - E0) for row in ts) / abs(E0)
    assert abs(E0 - (1.0 + r["alpha"])) / (1.0 + r["alpha"]) < 1e-9, "initial energy mismatch"
    assert dE_rel <= 5.0e-11, f"energy drift too large: {dE_rel:.3e}"

    Px_max = max(abs(row[4]) for row in ts)
    assert Px_max <= 5.0e-15, f"momentum drift too large: {Px_max:.3e}"

    # False-vacuum fraction bounded, non-increasing, ends at 0
    for j, row in enumerate(ts):
        assert 0.0 <= row[1] <= 1.0, "fv out of [0,1]"
        assert row[2] >= 0.0 and row[11] >= 0.0, "negative K or <ST2>"
        assert 0.0 <= row[5] <= 1.0 and 0.0 <= row[6] <= 1.0 and 0.0 <= row[7] <= 1.0, "fT out of [0,1]"
        if j > 0:
            assert row[0] >= ts[j - 1][0], "non-monotone time"
            assert row[1] <= ts[j - 1][1] + 1e-12, f"fv increased at step {j}"
        if row[1] == 0.0:
            assert row[10] == 0.0, "nonzero rate_sym after fv==0"
    assert ts[-1][1] == 0.0, "phase transition incomplete"

    # Snapshot spectral L/T fractions and Parseval bound against K = <|q|^2>
    ts_by_t = {round(row[0], 4): row for row in ts}
    max_ft_err = 0.0
    max_parseval_gap = 0.0
    for sn in r["snapshots"]:
        sLv, sTv = sum(sn["PL_v"]), sum(sn["PT_v"])
        sLq, sTq = sum(sn["PL_q"]), sum(sn["PT_q"])
        assert min(sn["PL_v"]) >= 0.0 and min(sn["PT_v"]) >= 0.0, "negative v spectrum"
        assert min(sn["PL_q"]) >= 0.0 and min(sn["PT_q"]) >= 0.0, "negative q spectrum"
        ftv = sTv / (sLv + sTv) if (sLv + sTv) > 0 else 0.0
        ftq = sTq / (sLq + sTq) if (sLq + sTq) > 0 else 0.0
        err_v = abs(ftv - sn["fT_v"])
        err_q = abs(ftq - sn["fT_q"])
        assert err_v <= 1e-7 and err_q <= 1e-7, f"fT spectral mismatch: {err_v:.2e}, {err_q:.2e}"
        max_ft_err = max(max_ft_err, err_v, err_q)
        tk = round(sn["t"], 4)
        if tk in ts_by_t:
            K = ts_by_t[tk][2]
            assert sLq + sTq <= K * (1.0 + 1e-6), f"Parseval violated: {sLq+sTq:.6e} > {K:.6e}"
            gap = (K - (sLq + sTq)) / K if K > 0 else 0.0
            assert gap <= 5e-4, f"Parseval k=0 gap too large: {gap:.3e}"
            max_parseval_gap = max(max_parseval_gap, gap)

    # GW spectral invariants: non-negativity, k=0 & k>pi zero, exact Cauchy-Schwarz triangle inequality
    gw = r["gw"]
    kb = r["k_bins"]
    assert len(kb) == len(gw["LL"]) == len(gw["TT"]) == len(gw["MIX_LT"]) == len(gw["FULL"])
    for b, k in enumerate(kb):
        ll, tt, mx, fu = gw["LL"][b], gw["TT"][b], gw["MIX_LT"][b], gw["FULL"][b]
        assert min(ll, tt, mx, fu) >= 0.0, f"negative GW bin {b}"
        if k == 0.0 or k > math.pi:
            assert ll == 0.0 and tt == 0.0 and mx == 0.0 and fu == 0.0, f"out-of-band GW bin {b}"
            continue
        sL, sT, sM = math.sqrt(ll), math.sqrt(tt), math.sqrt(mx)
        hi = (sL + sT + sM) ** 2
        lo = max(0.0, sL - sT - sM, sT - sL - sM, sM - sL - sT) ** 2
        assert fu <= hi * (1.0 + 1e-6) + 1e-30 and fu >= lo * (1.0 - 1e-6) - 1e-30, (
            f"GW Cauchy-Schwarz violated at bin {b}"
        )

    # Global S_T rate budget: integrated numerical/shock residual must be strictly dissipative (<0)
    iw = 0.0
    ib = 0.0
    isym = 0.0
    dst = 0.0
    for j in range(len(ts) - 1):
        dt = ts[j + 1][0] - ts[j][0]
        if dt <= 0.0:
            continue
        iw += 0.5 * (ts[j][8] + ts[j + 1][8]) * dt
        ib += 0.5 * (ts[j][9] + ts[j + 1][9]) * dt
        isym += 0.5 * (ts[j][10] + ts[j + 1][10]) * dt
        dst += 0.5 * (ts[j + 1][11] - ts[j][11])
    ir = iw + ib + isym
    assert ir > 0.0 and (dst - ir) < 0.0, "expected strictly dissipative S_T residual"

    sLL, sTT, sMX, sFU = sum(gw["LL"]), sum(gw["TT"]), sum(gw["MIX_LT"]), sum(gw["FULL"])
    return {
        "dE_rel": dE_rel,
        "Px_max": Px_max,
        "max_ft_err": max_ft_err,
        "max_parseval_gap": max_parseval_gap,
        "Kmax_over_alpha": max(row[2] for row in ts) / r["alpha"],
        "fTv_end": ts[-1][5],
        "fTq_end": ts[-1][6],
        "fTS_end": ts[-1][7],
        "LL_over_FULL": sLL / sFU,
        "TT_over_FULL": sTT / sFU,
        "MIX_over_FULL": sMX / sFU,
        "nonLL_over_FULL": 1.0 - sLL / sFU,
        "diss_over_ir": (dst - ir) / ir,
        "int_rate_retained_frac": dst / ir,
        "int_rate_total": ir,
        "int_rate_wall_frac": iw / ir,
        "int_rate_broken_frac": ib / ir,
        "int_rate_sym_frac": isym / ir,
        "int_rate_l1_over_total": (abs(iw) + abs(ib) + abs(isym)) / ir,
        "int_rate_opp_signs": min(iw, ib, isym) < -1e-6 * ir,
        "n_bins": len(kb),
        "n_snaps": len(r["snapshots"]),
    }


def main():
    # 1. Verify data/manifest.json SHA-256 digests
    with open(os.path.join(DATA, "manifest.json"), "r") as f:
        dman = json.load(f)
    for fn, meta in sorted(dman["files"].items()):
        raw = open(os.path.join(DATA, fn), "rb").read()
        assert len(raw) == meta["bytes"], f"size mismatch: {fn}"
        assert hashlib.sha256(raw).hexdigest() == meta["sha256"], f"sha256 mismatch: {fn}"
        if fn.endswith(".gz"):
            dec = gzip.decompress(raw)
            assert len(dec) == meta["decompressed_bytes"], f"decompressed size mismatch: {fn}"
            assert hashlib.sha256(dec).hexdigest() == meta["decompressed_sha256"], f"decompressed sha256 mismatch: {fn}"
    print(f"PASS manifest: {len(dman['files'])} files SHA-256 verified")

    # 2. Load summary.json and verify all 16 shards
    with open(os.path.join(ROOT, "summary.json"), "r") as f:
        summary = json.load(f)
    alphas = [0.01, 0.05, 0.1, 0.3]
    vws = [0.4, 0.56, 0.7, 0.85]
    max_dE = 0.0
    max_Px = 0.0
    max_ft = 0.0
    max_pg = 0.0
    total_snaps = 0
    total_bins = 0
    loaded = []

    for i in range(16):
        fn = f"results_{i}.json.gz"
        with gzip.open(os.path.join(DATA, fn), "rt") as g:
            r = json.load(g)
        exp = (alphas[i // 4], vws[i % 4])
        m = validate_shard(r, exp)
        if i == 12:
            sample_s12 = r
        srow = summary["shards"][i]
        assert srow["file"] == fn and srow["alpha"] == exp[0] and srow["vw"] == exp[1]
        assert abs(srow["fTv_end"] - m["fTv_end"]) < 1e-6, f"summary fTv mismatch {fn}"
        assert abs(srow["GW_TT_over_FULL"] - m["TT_over_FULL"]) / m["TT_over_FULL"] < 1e-4, f"summary TT mismatch {fn}"
        assert abs(srow["GW_nonLL_over_FULL"] - m["nonLL_over_FULL"]) < 1e-5, f"summary nonLL mismatch {fn}"
        assert abs(m["int_rate_wall_frac"] + m["int_rate_broken_frac"] + m["int_rate_sym_frac"] - 1.0) < 1e-12
        assert abs(srow["int_rate_wall_over_total"] - m["int_rate_wall_frac"]) < 1e-5, f"summary wall frac mismatch {fn}"
        assert abs(srow["int_rate_broken_over_total"] - m["int_rate_broken_frac"]) < 1e-5, f"summary broken frac mismatch {fn}"
        assert abs(srow["int_rate_sym_over_total"] - m["int_rate_sym_frac"]) < 1e-5, f"summary sym frac mismatch {fn}"
        assert abs(srow["int_rate_l1_over_total"] - m["int_rate_l1_over_total"]) < 1e-5, f"summary L1/Ir mismatch {fn}"
        assert srow["int_rate_opposite_sign_cancellation"] is m["int_rate_opp_signs"], f"summary opp sign mismatch {fn}"
        assert abs(srow["int_rate_retained_frac"] - m["int_rate_retained_frac"]) < 1e-5, f"summary retained frac mismatch {fn}"
        assert abs(srow["diss_over_int_rate"] - m["diss_over_ir"]) < 1e-4, f"summary diss/Ir mismatch {fn}"
        assert "int_rate_dominant" not in srow, f"withdrawn int_rate_dominant key still present in {fn}"
        max_signed = max(
            [("wall", m["int_rate_wall_frac"]), ("broken", m["int_rate_broken_frac"]), ("sym", m["int_rate_sym_frac"])],
            key=lambda kv: kv[1],
        )[0]
        assert srow["int_rate_max_signed_N512_diagnostic"] == max_signed, f"summary max_signed mismatch {fn}"
        kE, vJ, reg = kappa_espinosa(exp[0], exp[1])
        assert srow["regime"] == reg and abs(srow["kappa_espinosa"] - kE) < 1e-5
        max_dE = max(max_dE, m["dE_rel"])
        max_Px = max(max_Px, m["Px_max"])
        max_ft = max(max_ft, m["max_ft_err"])
        max_pg = max(max_pg, m["max_parseval_gap"])
        total_snaps += m["n_snaps"]
        total_bins += m["n_bins"]
        loaded.append((exp[0], exp[1], r, m, kE))

    print(
        f"PASS shards: 16/16 complete (N=512, Nbub=86), snaps={total_snaps}, gw_bins={total_bins}, "
        f"max_dE/E={max_dE:.2e}, max_|Px|={max_Px:.2e}, max_fT_err={max_ft:.2e}, max_Parseval_gap={max_pg:.2e}"
    )

    # 3. Verify U_f^2 scaling exponents across alpha in {0.05, 0.10, 0.30}
    slopes_fTv = []
    for vw in vws:
        sub = [(a, m) for a, v, _, m, _ in loaded if v == vw and a >= 0.05]
        xs = [math.log(math.sqrt(m["Kmax_over_alpha"] * a / (4.0 / 3.0 + a))) for a, m in sub]
        ys = [math.log(m["fTv_end"]) for _, m in sub]
        xm, ym = sum(xs) / len(xs), sum(ys) / len(ys)
        sl = sum((x - xm) * (y - ym) for x, y in zip(xs, ys)) / sum((x - xm) ** 2 for x in xs)
        assert 1.7 <= sl <= 2.2, f"unexpected U_f scaling slope {sl:.3f} at vw={vw}"
        key = f"vw_{vw:.2f}"
        assert abs(sl - summary["scaling_fits_alpha_005_to_030"][key]["fTv_end_vs_Uf"]) < 0.01
        slopes_fTv.append((vw, sl))
    print("PASS scaling: fT_v vs U_f exponents = " + ", ".join(f"vw={v:.2f}:{s:.2f}" for v, s in slopes_fTv))

    # 4. Print alpha=0.30 summary observables (deterministic formatting)
    print("OBS alpha=0.30:")
    for a, v, _, m, kE in loaded:
        if a == 0.3:
            print(
                f"  vw={v:.2f} Kmax/a={m['Kmax_over_alpha']:.4f} (Esp={kE:.4f}) "
                f"fTv_end={m['fTv_end']:.5f} fTq_end={m['fTq_end']:.5f} fTS_end={m['fTS_end']:.5f} "
                f"TT/FULL={m['TT_over_FULL']:.3e} MIX/FULL={m['MIX_over_FULL']:.4f} "
                f"1-LL/FULL={m['nonLL_over_FULL']:.4f} diss/ir={m['diss_over_ir']:+.3f}"
            )

    # 5. Verify auxiliary convergence_checks.json.gz loads and matches N=512 anchors + d=1 growth factors
    with gzip.open(os.path.join(DATA, "convergence_checks.json.gz"), "rt") as g:
        conv = json.load(g)
    assert is_finite_tree(conv)
    assert conv["resolution_and_dwall_sweep_a030"]["vw040"][-1]["N"] == 512
    assert abs(conv["resolution_and_dwall_sweep_a030"]["vw040"][-1]["fTv_end"] - loaded[12][3]["fTv_end"]) < 1e-6
    assert conv["nyquist_fix_differential_N64"]["a030_v085"]["orig"]["GW_FULL"] == conv["nyquist_fix_differential_N64"]["a030_v085"]["fixed"]["GW_FULL"]
    g_parts = []
    for key in ["vw040", "vw056", "vw070", "vw085"]:
        byN = {row["N"]: row for row in conv["resolution_and_dwall_sweep_a030"][key] if row["wall_width"] == 1}
        g64 = byN[512]["fTv_end"] / byN[64]["fTv_end"]
        assert abs(g64 - summary["convergence_growth_d1_a030"][key]["N64_to_512"]["fTv_end"]) < 1e-3
        if 96 in byN:
            g96 = byN[512]["fTv_end"] / byN[96]["fTv_end"]
            assert abs(g96 - summary["convergence_growth_d1_a030"][key]["N96_to_512"]["fTv_end"]) < 1e-3
            g_parts.append(f"{key}:{g64:.2f}x/{g96:.2f}x")
        else:
            g_parts.append(f"{key}:{g64:.2f}x/n/a")
    print("PASS auxiliary: convergence_checks.json.gz consistent (d=1 fTv_end 64->512/96->512 = " + ", ".join(g_parts) + ")")

    # 5b. Verify kR*-binned GW sign flip at alpha=0.30 and phase-rate dominance at results_12
    k_bins_spec = [(1, 5), (5, 10), (10, 20), (20, 50), (50, 100), (100, 1e9)]
    flip_parts = []
    for idx_s in range(12, 16):
        _, vw_s, r_s, _, _ = loaded[idx_s]
        kR = [k * r_s["Rstar"] for k in r_s["k_bins"]]
        gw = r_s["gw"]
        skey = f"vw_{vw_s:.2f}"
        lo_val = hi_val = None
        for bidx, (lo, hi) in enumerate(k_bins_spec):
            sel = [b for b, x in enumerate(kR) if lo < x <= hi and gw["FULL"][b] > 0]
            sL = sum(gw["LL"][b] for b in sel)
            sF = sum(gw["FULL"][b] for b in sel)
            nonll_b = 1.0 - sL / sF
            assert abs(nonll_b - summary["gw_kRstar_binned_a030"][skey]["bins"][bidx]["nonLL_over_FULL"]) < 1e-5
            if (lo, hi) == (1, 5):
                lo_val = nonll_b
            if (lo, hi) == (20, 50):
                hi_val = nonll_b
        assert lo_val > 0.0 and hi_val < 0.0, f"expected low-k positive / high-k negative 1-LL/FULL at vw={vw_s}"
        flip_parts.append(f"vw={vw_s:.2f}:{lo_val:+.3f}/{hi_val:+.3f}")
    assert summary["phase_partition_status"] == "regional_dominance_claims_withdrawn_diagnostic_only"
    opp_n = sum(1 for _, _, _, mm, _ in loaded if mm["int_rate_opp_signs"])
    max_l1 = max(mm["int_rate_l1_over_total"] for _, _, _, mm, _ in loaded)
    assert opp_n == summary["phase_partition_caveats"]["all_16_shards_opposite_sign_count"] == 14
    assert abs(max_l1 - summary["phase_partition_caveats"]["all_16_shards_max_l1_over_ir"]) < 1e-4
    a030_hi = [loaded[i][3]["diss_over_ir"] for i in (13, 14, 15)]
    assert all(-0.90 <= d <= -0.55 for d in a030_hi), f"unexpected alpha=0.30 vw>=0.56 diss/Ir: {a030_hi}"
    pp_chk = summary["phase_partition_resolution_check_a030_vw070"]
    c64_v070 = next(row for row in conv["resolution_and_dwall_sweep_a030"]["vw070"] if row["N"] == 64)
    assert abs(pp_chk["N64_solve_cpp_repro"]["diss_over_int_r"] - c64_v070["diss_over_int_r"]) < 1e-4
    assert abs(pp_chk["N64_solve_cpp_repro"]["fTv_end"] - c64_v070["fTv_end"]) < 1e-6
    assert abs(pp_chk["N512_results_14"]["int_rate_wall_over_total"] - loaded[14][3]["int_rate_wall_frac"]) < 1e-5
    assert abs(pp_chk["N512_results_14"]["int_rate_broken_over_total"] - loaded[14][3]["int_rate_broken_frac"]) < 1e-5
    assert abs(pp_chk["N512_results_14"]["int_rate_sym_over_total"] - loaded[14][3]["int_rate_sym_frac"]) < 1e-5
    assert pp_chk["N64_solve_cpp_repro"]["max_signed_diagnostic_only"] != pp_chk["N512_results_14"]["max_signed_diagnostic_only"]
    print("PASS gw_kRstar: alpha=0.30 1-LL/FULL (1,5]/(20,50] = " + ", ".join(flip_parts))
    print(
        f"PASS phase_diag: a=0.30,vw>=0.56 diss/ir={a030_hi[0]:+.3f},{a030_hi[1]:+.3f},{a030_hi[2]:+.3f} "
        f"(58.3%-87.9% not in d<ST^2>/2); opposite-sign={opp_n}/16, max_L1/Ir={max_l1:.2f}; "
        f"a=0.30,vw=0.70 N64->N512 flips {pp_chk['N64_solve_cpp_repro']['max_signed_diagnostic_only']}"
        f"->{pp_chk['N512_results_14']['max_signed_diagnostic_only']} (dominance withdrawn; diagnostic-only)"
    )

    # 6. Seven fail-closed mutation-based tamper tests on real physical observables
    def expect_reject(name, mutator):
        mut = copy.deepcopy(sample_s12)
        mutator(mut)
        try:
            validate_shard(mut, (0.3, 0.4))
        except AssertionError:
            return
        raise AssertionError(f"tamper test FAILED to reject: {name}")

    expect_reject("T1_energy_drift", lambda d: d["timeseries"][-1].__setitem__(3, d["timeseries"][-1][3] + 1e-6))
    expect_reject("T2_gw_cauchy_schwarz", lambda d: d["gw"]["FULL"].__setitem__(2, d["gw"]["FULL"][2] * 5.0))
    expect_reject("T3_snapshot_fTv_mismatch", lambda d: d["snapshots"][5].__setitem__("fT_v", d["snapshots"][5]["fT_v"] + 1e-4))
    expect_reject("T4_parseval_exceed_K", lambda d: d["snapshots"][-1]["PT_q"].__setitem__(1, d["snapshots"][-1]["PT_q"][1] + 0.05))
    expect_reject("T5_fv_non_monotone", lambda d: d["timeseries"][60].__setitem__(1, min(1.0, d["timeseries"][59][1] + 0.05)))
    expect_reject("T6_momentum_drift", lambda d: d["timeseries"][10].__setitem__(4, 1e-10))
    expect_reject("T7_non_dissipative_ST_rate", lambda d: [d["timeseries"][k].__setitem__(11, d["timeseries"][k][11] + 0.1) for k in (-2, -1)])
    print("PASS tamper: 7/7 real-observable mutations rejected")
    print("OVERALL: PASS")


if __name__ == "__main__":
    main()
