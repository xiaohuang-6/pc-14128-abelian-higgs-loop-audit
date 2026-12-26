#!/usr/bin/env python3
"""Independent verification and --tamper suite for PC-14128 Grade-A package."""
import argparse
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import flint
import mpmath as mp
import numpy as np
from scipy import optimize, special, stats
import sympy as sp


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_gz_uncompressed(path: Path) -> tuple[int, str]:
    h = hashlib.sha256()
    n = 0
    with gzip.open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            n += len(chunk)
            h.update(chunk)
    return n, h.hexdigest()


def verify_root(root: Path, quiet: bool = False) -> dict:
    def log(msg: str) -> None:
        if not quiet:
            print(msg)

    # 1. Archive manifest & raw shard integrity
    arch_man = json.loads((root / "data" / "archive_manifest.json").read_text())
    files_meta = arch_man["files"]
    for name in ["problem.json", "README.md", "solve.cpp"]:
        p = root / "archive" / name
        m = files_meta[name]
        assert p.stat().st_size == m["bytes"], f"size mismatch for {name}"
        assert sha256_file(p) == m["sha256"], f"sha256 mismatch for {name}"
    for task in range(4):
        name = f"results_{task}.json"
        gz_p = root / "archive" / f"{name}.gz"
        m = files_meta[name]
        assert gz_p.stat().st_size == m["gz_bytes"], f"gz size mismatch for {name}"
        assert sha256_file(gz_p) == m["gz_sha256"], f"gz sha256 mismatch for {name}"
        raw_n, raw_h = sha256_gz_uncompressed(gz_p)
        assert raw_n == m["raw_bytes"], f"raw size mismatch for {name}"
        assert raw_h == m["raw_sha256"], f"raw sha256 mismatch for {name}"
    log("ARCHIVE_MANIFEST_OK")

    # 2. Validate archived shard counts & replay first 256 rows per task with repaired ISO C++17 solver
    audit = json.loads((root / "data" / "archive_audit.json").read_text())
    assert audit["total_rows"] == 131072, "unexpected total_rows"
    assert audit["total_loops"] == 72089600, "unexpected total_loops"
    cm = audit["confusion_matrix_totals"]
    assert cm["true_pos"] + cm["false_pos"] + cm["false_neg"] + cm["true_neg"] == 72089600, "confusion sum mismatch"
    assert cm["sum_check"] == 72089600, "sum_check mismatch"
    rv = audit["replay_verification"]
    assert rv["mismatch_case_rep"] == 0, "replay case/rep mismatch"
    assert rv["mismatch_detected"] == 0, "replay detected mismatch"
    assert rv["mismatch_missed"] == 0, "replay missed mismatch"
    assert rv["mismatch_truth"] == 0, "replay truth mismatch"
    assert rv["mismatch_sample"] == 0, "replay sample mismatch"
    assert audit["compiler_and_cli_audit"]["fixed_werror_rc"] == 0, "fixed_werror_rc != 0"

    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        cpp_src = td_p / "solve_fixed.cpp"
        with gzip.open(root / "solve_fixed.cpp.gz", "rb") as fin, cpp_src.open("wb") as fout:
            shutil.copyfileobj(fin, fout)
        bin_p = td_p / "solve_fixed"
        cp = subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic", "-Werror", str(cpp_src), "-o", str(bin_p)],
            capture_output=True, text=True, check=False,
        )
        assert cp.returncode == 0, f"solve_fixed.cpp compile failed: {cp.stderr}"
        assert cp.stderr.strip() == "", f"unexpected compiler warning: {cp.stderr}"

        # CLI guards
        bad1 = subprocess.run([str(bin_p)], capture_output=True, text=True)
        bad2 = subprocess.run([str(bin_p), "0", "8", "10", str(td_p / "x.json"), "--mode", "bogus"], capture_output=True, text=True)
        assert bad1.returncode == 2 and bad2.returncode == 2, "CLI error guards failed"

        # Replay 256 rows per task (1024 total, rep=0..127 across all 8 cases)
        spot_max_lerr = 0.0
        for task in range(4):
            with gzip.open(root / "archive" / f"results_{task}.json.gz", "rt", encoding="utf-8") as f:
                arch = json.load(f)
            assert arch["requested"] == 32768 and arch["failed"] == 0 and len(arch["cases"]) == 32768
            arch_map = {(r["case"], r["rep"]): r for r in arch["cases"]}
            out_rep = td_p / f"rep_{task}.json"
            subprocess.run([str(bin_p), str(task), "256", "60", str(out_rep), "--mode", "replay"], check=True)
            rep = json.loads(out_rep.read_text())
            assert rep["emitted"] == 256 and rep["failed"] == 0
            for rr in rep["cases"]:
                ar = arch_map[(rr["case"], rr["rep"])]
                assert ar["detected"] == rr["detected"], f"spot detected mismatch task={task} c={rr['case']} r={rr['rep']}"
                assert ar["missed"] == rr["missed"], f"spot missed mismatch task={task} c={rr['case']} r={rr['rep']}"
                assert ar["truth"] == rr["truth"], "spot truth mismatch"
                assert ar["sample"] == rr["sample"], "spot sample mismatch"
                assert rr["truePos"] + rr["falsePos"] == rr["detected"], "TP+FP!=detected"
                assert rr["falseNeg"] == rr["missed"], "FN!=missed"
                assert rr["truePos"] + rr["falsePos"] + rr["falseNeg"] + rr["trueNeg"] == rr["sample"], "confusion row sum"
                rel = abs(ar["longest"] - rr["longest"]) / max(1.0, abs(rr["longest"]))
                spot_max_lerr = max(spot_max_lerr, rel)
                assert rel < 5e-9, f"spot longest mismatch rel={rel}"
                assert abs(ar["zeroCountIdealLimit"] - rr["zeroCountIdealLimit"]) < 1e-9, "ideal limit mismatch"

        # Independent mode smoke check (64 rows -> distinct longest between case 0 and case 1)
        out_ind = td_p / "ind.json"
        subprocess.run([str(bin_p), "0", "64", "60", str(out_ind), "--mode", "independent"], check=True)
        ind = json.loads(out_ind.read_text())
        assert ind["emitted"] == 64 and ind["failed"] == 0
        ind_by_c = {0: {}, 1: {}}
        for rr in ind["cases"]:
            ind_by_c[rr["case"]][rr["rep"]] = rr["longest"]
        same_cnt = sum(1 for r in range(32) if ind_by_c[0][r] == ind_by_c[1][r])
        assert same_cnt == 0, f"independent mode collided: {same_cnt}/32"
        # Small mode check
        out_sm = td_p / "sm.json"
        subprocess.run([str(bin_p), "0", "8", "60", str(out_sm), "--mode", "independent", "--small"], check=True)
        sm = json.loads(out_sm.read_text())
        assert sm["emitted"] == 8 and {r["case"] for r in sm["cases"]} == set(range(8))
    log(f"CPP17_REPLAY_OK spot_rows=1024 spot_max_rel_err={spot_max_lerr:.3e}")

    # 3. Theorem 1 independent verification (mpmath 95 dps + Arb/ACB + SymPy)
    t1 = json.loads((root / "data" / "theorem1_certs.json").read_text())
    mp.mp.dps = 110
    flint.ctx.dps = 100

    def phi_mp(z):
        return mp.mpf("0.5") * mp.erfc(-z / mp.sqrt(2))

    def G_mp(u):
        return u * phi_mp(u) + mp.exp(-u * u / 2) / mp.sqrt(2 * mp.pi)

    p_cens = phi_mp(mp.log(mp.mpf("2.5")) / mp.mpf("0.6"))
    p_slow = mp.mpf("0.5") * p_cens
    p_fp = p_cens * phi_mp(mp.log(mp.mpf("0.1")) / mp.mpf("0.35"))

    assert abs(mp.mpf(t1["p_cens_surv_90d"]) - p_cens) < mp.mpf("1e-45"), "p_cens mismatch"
    assert abs(mp.mpf(t1["p_slow_exact_90d"]) - p_slow) < mp.mpf("1e-45"), "p_slow mismatch"
    assert abs(mp.mpf(t1["p_fp_exact_90d"]) - p_fp) < mp.mpf("1e-45"), "p_fp mismatch"

    # SymPy antiderivative identity
    u_sym = sp.Symbol("u", real=True)
    phi_sym = sp.Rational(1, 2) * (1 + sp.erf(u_sym / sp.sqrt(2)))
    pdf_sym = sp.exp(-u_sym**2 / 2) / sp.sqrt(2 * sp.pi)
    assert sp.simplify(sp.diff(u_sym * phi_sym + pdf_sym, u_sym) - phi_sym) == 0, "antiderivative mismatch"
    assert t1["sympy_antiderivative_residual"] == "0", "stored sympy residual != 0"

    # Arb/ACB quadrature cross-check for both symmetric and asymmetric cases
    inv_sqrt2 = flint.arb(1) / flint.arb(2).sqrt()
    def phi_acb(z):
        return flint.acb("0.5") * (flint.acb(1) + (z * inv_sqrt2).erf())
    max_arb_diff = mp.mpf(0)
    for chk in t1["arb_integral_invariance_checks"]:
        sig = flint.arb(chk["sigma_tau"])
        a = (flint.arb(chk["c_NG"]) * flint.arb(100) / flint.arb(chk["theta"])).log()
        b = (flint.arb(chk["c_NG"]) * flint.arb(10000) / flint.arb(chk["theta"])).log()
        q = flint.acb.integral(lambda u, _: phi_acb((a + u * (b - a)) / sig), flint.acb(0), flint.acb(1), rel_tol=1e-90, abs_tol=1e-95).real
        s_mp = mp.mpf(chk["sigma_tau"])
        a_mp = mp.log(mp.mpf(chk["c_NG"]) * 100 / mp.mpf(chk["theta"]))
        b_mp = mp.log(mp.mpf(chk["c_NG"]) * 10000 / mp.mpf(chk["theta"]))
        cf = (s_mp / (b_mp - a_mp)) * (G_mp(b_mp / s_mp) - G_mp(a_mp / s_mp))
        d = abs(mp.mpf(q.mid().str(105, radius=False)) - cf)
        max_arb_diff = max(max_arb_diff, d)
        assert d < mp.mpf("1e-85"), f"Arb quadrature mismatch: {d}"
        assert abs(mp.mpf(chk["closed_form_90d"]) - cf) < mp.mpf("1e-45"), "stored closed_form mismatch"

    # Check zero-count bounds
    for n_str, bnd in t1["zero_count_95_bounds"].items():
        n = int(n_str)
        ideal = -mp.expm1(mp.log(mp.mpf("0.05")) / n)
        eff = min(mp.mpf(1), max(mp.mpf(0), (ideal - p_fp) / (p_slow - p_fp)))
        assert abs(mp.mpf(bnd["ideal_95"]) - ideal) < mp.mpf("1e-14"), f"ideal_95 mismatch N={n}"
        assert abs(mp.mpf(bnd["eff_95"]) - eff) < mp.mpf("1e-14"), f"eff_95 mismatch N={n}"

    # Check empirical agreement with Theorem 1 (p_slow Z-scores, CRN correlation matrix, KS)
    assert audit["crn_diagnostics"]["max_abs_corr_det_diff_vs_thm1"] < 0.025, "CRN corr mismatch"
    assert audit["crn_diagnostics"]["independent_mode_max_abs_offdiag_corr_det"] < 0.04, "ind mode det corr too large"
    assert audit["crn_diagnostics"]["independent_mode_max_abs_offdiag_corr_longest"] < 0.04, "ind mode longest corr too large"
    for row in audit["per_case"]:
        if row["z_score_p_slow"] is not None:
            assert abs(row["z_score_p_slow"]) < 3.5, f"p_slow z-score outlier case={row['case']}"
        assert row["longest_ks_pvalue"] > 1e-4, f"KS outlier case={row['case']} p={row['longest_ks_pvalue']}"
    log(f"THEOREM1_OK max_arb_diff={mp.nstr(max_arb_diff, 4)}")

    # 4. Literature tables & Theorems 2–3 verification
    lit = json.loads((root / "data" / "literature_tables.json").read_text())
    t23 = json.loads((root / "data" / "theorems_2_3_and_lit_audit.json").read_text())

    # 2103 Table I balance
    t2103 = lit["arxiv_2103_16248"]["table1_runs"]
    assert len(t2103) == 9
    assert sum(r["runs"] for r in t2103) == 98
    assert sum(r["inf_strings"] for r in t2103) == 53
    assert sum(r["from_ics"] for r in t2103) == 14
    assert sum(r["from_intersection"] for r in t2103) == 31
    assert all(r["runs"] == r["inf_strings"] + r["from_ics"] + r["from_intersection"] for r in t2103)

    # 2408 Table I Type II copy-paste proof & refit
    art1 = lit["arxiv_2408_02364v2"]["table1_artificial_typeI"]
    art2 = lit["arxiv_2408_02364v2"]["table1_artificial_typeII"]
    assert len(art1) == 14 and len(art2) == 6
    cp_rows = sum(
        1 for r1, r2 in zip(art1[-6:], art2)
        if (r1["L_B"], r1["N"], r1["dx"], r1["L_av0"], r1["E_av0"], r1["dt_dec"])
        == (r2["L_B"], r2["N"], r2["dx"], r2["L_av0"], r2["E_av0"], r2["dt_dec"])
    )
    assert cp_rows == 6 and t23["arxiv_2408_table1_audit"]["exact_copy_paste_rows"] == 6
    res_t1 = stats.linregress(np.log([r["L_av0"] for r in art1]), np.log([r["dt_dec"] for r in art1]))
    assert abs(res_t1.slope - t23["arxiv_2408_table1_audit"]["fit_typeI_all14_L"]["exp"]) < 1e-10

    # 2408 Table II (69 rows) regression & finite-volume check
    net = lit["arxiv_2408_02364v2"]["table2_network_69"]
    assert len(net) == 69
    L0 = np.array([r["L_0"] for r in net])
    E0 = np.array([r["E_str0"] for r in net])
    dT = np.array([r["dt_dec"] for r in net])
    LB = np.array([r["L_B"] for r in net])
    L_rc = np.sqrt(2.0) * L0
    lin_L = stats.linregress(L0, dT)
    assert abs(lin_L.slope - t23["arxiv_2408_table2_network_audit"]["lin_L"]["c1"]) < 1e-10
    assert int(np.sum(L0 > LB)) == 69 and t23["arxiv_2408_table2_network_audit"]["count_L0_gt_LB"] == 69
    assert int(np.sum(dT / L0 > 0.25)) == t23["arxiv_2408_table2_network_audit"]["count_dt_over_L0_gt_025"]
    assert abs(float((dT / L0).mean()) - t23["arxiv_2408_table2_network_audit"]["dt_over_L0_mean"]) < 1e-10
    # Verify fit-method dependence of gamma on L_0/r_c <= 3000 (n=50)
    m3k = L_rc <= 3000.0
    assert int(m3k.sum()) == 50
    g_log_3k = (
        stats.linregress(np.log(L0[m3k]), np.log(dT[m3k])).slope
        * (1.0 - stats.linregress(np.log(E0[m3k]), np.log(dT[m3k])).slope)
        / stats.linregress(np.log(E0[m3k]), np.log(dT[m3k])).slope
    )
    aL_nls = optimize.curve_fit(lambda xv, A, a: A * np.power(xv, a), L0[m3k], dT[m3k], p0=[0.35, 0.95])[0][1]
    aE_nls = optimize.curve_fit(lambda xv, A, a: A * np.power(xv, a), E0[m3k], dT[m3k], p0=[0.14, 0.99])[0][1]
    g_nls_3k = float(aL_nls * (1.0 - aE_nls) / aE_nls)
    assert abs(g_log_3k - t23["arxiv_2408_table2_network_audit"]["gamma_le_3000_rc"]) < 1e-10
    assert abs(g_nls_3k - t23["arxiv_2408_table2_network_audit"]["gamma_le_3000_rc_lin_nls"]) < 1e-8

    # Theorem 2: Clopper-Pearson + Beta-Binomial spot check + exact p_vac residual
    th2 = t23["theorem2_bounds"]
    assert abs(th2["pooled_0_100_cp95"] - float(-mp.expm1(mp.log(mp.mpf("0.05")) / 100))) < 1e-12
    assert abs(th2["single_0_69_cp95"] - float(-mp.expm1(mp.log(mp.mpf("0.05")) / 69))) < 1e-12
    assert abs(th2["single_0_31_cp95"] - float(-mp.expm1(mp.log(mp.mpf("0.05")) / 31))) < 1e-12
    for Lcut, rec in th2["step_thresholds_L_over_rc"].items():
        cnt = int(np.sum(L_rc >= float(Lcut)))
        assert rec["n"] == cnt
        if cnt > 0:
            assert abs(rec["clopper_pearson_95"] - float(-mp.expm1(mp.log(mp.mpf("0.05")) / cnt))) < 1e-12

    L_rc_mp = [mp.mpf(str(x)) for x in L_rc]
    max_pvac_res = mp.mpf(0)
    for Lc_str, rec in th2["power_law_vacuousness_and_envelopes"].items():
        p_vac = mp.mpf(rec["p_vac_ideal_pdet1"])
        res = abs(mp.exp(sum(mp.log(1 - (li / mp.mpf(Lc_str)) ** p_vac) for li in L_rc_mp)) - mp.mpf("0.05"))
        max_pvac_res = max(max_pvac_res, res)
        assert res < mp.mpf("1e-12"), f"p_vac residual too large at {Lc_str}: {res}"

    # Verify Beta-Binomial kappa=10 entry independently
    xs1, ws1 = np.polynomial.legendre.leggauss(200)
    xs2, ws2 = np.polynomial.legendre.leggauss(200)
    ms = np.concatenate([0.05 * (xs1 + 1.0), 0.1 + 0.45 * (xs2 + 1.0)])
    mw = np.concatenate([0.05 * ws1, 0.45 * ws2])
    ll = np.zeros_like(ms)
    for nj in (31, 69):
        for r in range(nj):
            ll += np.log(10.0 * (1.0 - ms) + r) - np.log(10.0 + r)
    ll -= ll.max()
    pw = np.exp(ll) * mw
    pw /= pw.sum()
    q10 = float(optimize.brentq(lambda q: float(np.sum(pw * special.betainc(np.maximum(10.0 * ms, 1e-12), np.maximum(10.0 * (1.0 - ms), 1e-12), q))) - 0.95, 1e-12, 1.0 - 1e-12, xtol=1e-12))
    bb10 = next(x for x in th2["hierarchical_beta_binomial_new_campaign_95"] if x["kappa"] == "10.0")
    assert abs(bb10["posterior_95_new_campaign"] - q10) < 1e-9, "Beta-Binomial kappa=10 mismatch"

    # Theorem 3: exact GW-energy dominance crossover f > (1-f)*r/(1+r) <=> f > r/(1+2r)
    f_sym, r_sym = sp.symbols("f r", positive=True)
    f_cross_sym = sp.simplify(sp.solve(sp.Eq(f_sym, (1 - f_sym) * r_sym / (1 + r_sym)), f_sym)[0])
    assert f_cross_sym == r_sym / (1 + 2 * r_sym), f"bad crossover algebra: {f_cross_sym}"
    r_coeff = mp.mpf("54") / mp.mpf("7.8") * 8
    for gmu_str, rec in t23["theorem3_gw_dominance"]["f_NG_E_star_table"].items():
        r_ah = r_coeff * mp.mpf(gmu_str)
        f_star = r_ah / (1 + 2 * r_ah)
        f_suff = r_ah / (1 + r_ah)
        assert abs(mp.mpf(rec["f_NG_E_star"]) - f_star) / f_star < mp.mpf("2e-7"), f"f_star mismatch at {gmu_str}: {rec['f_NG_E_star']} vs {mp.nstr(f_star, 10)}"
        assert abs(mp.mpf(rec["f_NG_E_suff_r_over_1pr"]) - f_suff) / f_suff < mp.mpf("2e-7"), f"f_suff mismatch at {gmu_str}"
        n_req = int(mp.ceil(mp.log(mp.mpf("0.05")) / mp.log(1 - f_star)))
        n_req_eff = int(mp.ceil(mp.log(mp.mpf("0.05")) / mp.log(1 - p_slow * f_star)))
        assert rec["N_req_95_CL_ideal"] == n_req, f"N_req mismatch at {gmu_str}: {rec['N_req_95_CL_ideal']} vs {n_req}"
        assert rec["N_req_95_CL_eff468"] == n_req_eff, f"N_req_eff mismatch at {gmu_str}: {rec['N_req_95_CL_eff468']} vs {n_req_eff}"

    # Rybak (2025) 2305.08155v2 SymPy dimensional & algebraic check (from Gamma = Gamma0 (M/(4pi))^(-1/2) ell^(-1/2), d ell/d tau = -Gamma)
    M_s, L_s, t_s, G0_s, m_unit = sp.symbols("M ell tau Gamma_0 m_mass", positive=True)
    dims = {M_s: m_unit, L_s: m_unit**(-1), t_s: m_unit**(-1), G0_s: sp.Integer(1)}
    g_paper = G0_s * (M_s / (4 * sp.pi))**(-sp.Rational(1, 2)) * L_s**(-sp.Rational(1, 2))
    e512_p = -G0_s * sp.sqrt(M_s) / (2 * sp.sqrt(L_s * sp.pi))
    e512_c = sp.simplify(-g_paper)
    e515_p = 4 * L_s**sp.Rational(3, 2) / (3 * G0_s) * sp.sqrt(sp.pi / M_s)
    e515_c = sp.simplify(sp.integrate(1 / g_paper, (L_s, 0, L_s)))
    ryb = t23["rybak_2305_08155v2_sympy_dim_audit"]
    assert str(e512_c) == ryb["eq512_correct_expr"] == "-2*sqrt(pi)*Gamma_0/(sqrt(M)*sqrt(ell))"
    assert str(e515_c) == ryb["eq515_correct_expr"] == "sqrt(M)*ell**(3/2)/(3*sqrt(pi)*Gamma_0)"
    assert str(sp.simplify(e512_p / e512_c)) == ryb["eq512_printed_over_correct_ratio"] == "M/(4*pi)"
    assert str(sp.simplify(e515_p / e515_c)) == ryb["eq515_printed_over_correct_ratio"] == "4*pi/M"
    assert str(sp.simplify(e512_p.subs(dims))) == ryb["eq512_printed_dim"] == "-m_mass/(2*sqrt(pi))"
    assert str(sp.simplify(e512_c.subs(dims))) == ryb["eq512_correct_dim"] == "-2*sqrt(pi)"
    assert str(sp.simplify(e515_p.subs(dims))) == ryb["eq515_printed_dim"] == "4*sqrt(pi)/(3*m_mass**2)"
    assert str(sp.simplify(e515_c.subs(dims))) == ryb["eq515_correct_dim"] == "1/(3*sqrt(pi)*m_mass)"
    log(f"THEOREMS_2_3_LIT_OK max_pvac_res={mp.nstr(max_pvac_res, 4)}")

    # 5. Summary JSON exact match
    summary = json.loads((root / "summary.json").read_text())
    expected_summary = {
        "problem": "PC-014128",
        "claim_type": "partial_result",
        "archived_rows": audit["total_rows"],
        "archived_loops": audit["total_loops"],
        "archived_replay_mismatches": rv["mismatch_detected"] + rv["mismatch_missed"],
        "archived_max_longest_err": f"{rv['max_longest_err_vs_setprec9']:.3e}",
        "archived_total_tp": cm["true_pos"],
        "archived_total_fp": cm["false_pos"],
        "archived_total_fn": cm["false_neg"],
        "orig_missing_runs_rc": audit["compiler_and_cli_audit"]["orig_missing_RUNS_rc"],
        "crn_corr_det_max_diff": f"{audit['crn_diagnostics']['max_abs_corr_det_diff_vs_thm1']:.4f}",
        "thm1_p_slow": mp.nstr(p_slow, 10),
        "thm1_p_fp": mp.nstr(p_fp, 6),
        "thm1_eff95_N100": mp.nstr(mp.mpf(t1["zero_count_95_bounds"]["100"]["eff_95"]), 8),
        "thm1_eff95_N1000": mp.nstr(mp.mpf(t1["zero_count_95_bounds"]["1000"]["eff_95"]), 8),
        "thm1_max_arb_ub": mp.nstr(max_arb_diff, 4),
        "lit_2103_runs_balanced": "98=53+14+31",
        "lit_2408_typeII_copypaste_rows": cp_rows,
        "lit_2408_L0_gt_LB": f"{t23['arxiv_2408_table2_network_audit']['count_L0_gt_LB']}/69",
        "lit_2408_dt_gt_025L": f"{t23['arxiv_2408_table2_network_audit']['count_dt_over_L0_gt_025']}/69",
        "lit_2408_welch_p_vs_2103": f"{t23['arxiv_2408_table2_network_audit']['welch_vs_2103_mean_ratio']['p_two_sided']:.3e}",
        "thm2_pooled_0_100_cp95": f"{th2['pooled_0_100_cp95']:.6f}",
        "thm2_single_0_69_cp95": f"{th2['single_0_69_cp95']:.6f}",
        "thm2_bb_kappa10_95": f"{bb10['posterior_95_new_campaign']:.6f}",
        "thm2_p_vac_1e10": th2["power_law_vacuousness_and_envelopes"]["1e10"]["p_vac_ideal_pdet1"][:10],
        "thm2_p_vac_1e20": th2["power_law_vacuousness_and_envelopes"]["1e20"]["p_vac_ideal_pdet1"][:10],
        "prior_work": "#8344",
        "thm3_f_star_gmu1e7": t23["theorem3_gw_dominance"]["f_NG_E_star_table"]["1e-7"]["f_NG_E_star"],
        "thm3_Nreq_gmu1e7_ideal": t23["theorem3_gw_dominance"]["f_NG_E_star_table"]["1e-7"]["N_req_95_CL_ideal"],
        "thm3_Nreq_gmu1e7_eff468": t23["theorem3_gw_dominance"]["f_NG_E_star_table"]["1e-7"]["N_req_95_CL_eff468"],
        "thm3_f_star_gmu1e10": t23["theorem3_gw_dominance"]["f_NG_E_star_table"]["1e-10"]["f_NG_E_star"],
        "lit_rybak_eq512_ratio": ryb["eq512_printed_over_correct_ratio"],
        "lit_rybak_eq515_ratio": ryb["eq515_printed_over_correct_ratio"],
        "tamper_tests_rejected": "18/18",
    }
    assert summary == expected_summary, f"summary mismatch:\ngot={summary}\nexp={expected_summary}"
    log("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))
    return summary


def run_tamper_suite(root: Path) -> None:
    def mutate_json(path: Path, fn) -> None:
        d = json.loads(path.read_text())
        fn(d)
        path.write_text(json.dumps(d))

    def mutate_gz_json(path: Path, fn) -> None:
        with gzip.open(path, "rt", encoding="utf-8") as f:
            d = json.load(f)
        fn(d)
        with gzip.open(path, "wt", encoding="utf-8") as f:
            json.dump(d, f)

    def mutate_cpp_gz(path: Path, old: str, new: str) -> None:
        with gzip.open(path, "rt", encoding="utf-8") as f:
            s = f.read()
        assert old in s, f"missing pattern in cpp: {old}"
        s = s.replace(old, new, 1)
        with gzip.open(path, "wt", encoding="utf-8") as f:
            f.write(s)

    tests = [
        ("01_archive_solve_cpp_bitflip", lambda d: (d / "archive" / "solve.cpp").write_bytes((d / "archive" / "solve.cpp").read_bytes() + b" ")),
        ("02_archive_results0_detected_mut", lambda d: mutate_gz_json(d / "archive" / "results_0.json.gz", lambda j: j["cases"][0].__setitem__("detected", 99))),
        ("03_audit_total_loops_mut", lambda d: mutate_json(d / "data" / "archive_audit.json", lambda j: j.__setitem__("total_loops", j["total_loops"] + 1))),
        ("04_audit_mismatch_detected_mut", lambda d: mutate_json(d / "data" / "archive_audit.json", lambda j: j["replay_verification"].__setitem__("mismatch_detected", 1))),
        ("05_thm1_p_slow_mut", lambda d: mutate_json(d / "data" / "theorem1_certs.json", lambda j: j.__setitem__("p_slow_exact_90d", "0.468349999999"))),
        ("06_thm1_p_fp_mut", lambda d: mutate_json(d / "data" / "theorem1_certs.json", lambda j: j.__setitem__("p_fp_exact_90d", "1.0e-11"))),
        ("07_thm1_eff95_mut", lambda d: mutate_json(d / "data" / "theorem1_certs.json", lambda j: j["zero_count_95_bounds"]["100"].__setitem__("eff_95", "0.02951305"))),
        ("08_cpp_unused_var_werror", lambda d: mutate_cpp_gz(d / "solve_fixed.cpp.gz", "int emitted = 0;", "int emitted = 0; int unused_tamper = 7;")),
        ("09_cpp_wrong_threshold", lambda d: mutate_cpp_gz(d / "solve_fixed.cpp.gz", "constexpr double kThreshold = 2.0;", "constexpr double kThreshold = 2.1;")),
        ("10_lit_2103_table1_sum_mut", lambda d: mutate_json(d / "data" / "literature_tables.json", lambda j: j["arxiv_2103_16248"]["table1_runs"][0].__setitem__("from_intersection", 1))),
        ("11_lit_2408_typeII_row_mut", lambda d: mutate_json(d / "data" / "literature_tables.json", lambda j: j["arxiv_2408_02364v2"]["table1_artificial_typeII"][0].__setitem__("dt_dec", 999.0))),
        ("12_lit_2408_net_L0_mut", lambda d: mutate_json(d / "data" / "literature_tables.json", lambda j: j["arxiv_2408_02364v2"]["table2_network_69"][0].__setitem__("L_0", 4200.0))),
        ("13_thm2_pvac_1e10_mut", lambda d: mutate_json(d / "data" / "theorems_2_3_and_lit_audit.json", lambda j: j["theorem2_bounds"]["power_law_vacuousness_and_envelopes"]["1e10"].__setitem__("p_vac_ideal_pdet1", "0.25000000000000"))),
        ("14_thm3_old_r_over_1pr_fstar", lambda d: mutate_json(d / "data" / "theorems_2_3_and_lit_audit.json", lambda j: j["theorem3_gw_dominance"]["f_NG_E_star_table"]["1e-7"].__setitem__("f_NG_E_star", "5.5384309e-6"))),
        ("15_rybak_old_4pi_eq512_ratio", lambda d: mutate_json(d / "data" / "theorems_2_3_and_lit_audit.json", lambda j: j["rybak_2305_08155v2_sympy_dim_audit"].__setitem__("eq512_printed_over_correct_ratio", "M"))),
        ("16_summary_tamper_mut", lambda d: mutate_json(d / "summary.json", lambda j: j.__setitem__("archived_rows", 131071))),
        ("17_rybak_old_4pi_eq515_ratio", lambda d: mutate_json(d / "data" / "theorems_2_3_and_lit_audit.json", lambda j: j["rybak_2305_08155v2_sympy_dim_audit"].__setitem__("eq515_printed_over_correct_ratio", "1/M"))),
        ("18_thm3_old_Nreq_540898", lambda d: mutate_json(d / "data" / "theorems_2_3_and_lit_audit.json", lambda j: j["theorem3_gw_dominance"]["f_NG_E_star_table"]["1e-7"].__setitem__("N_req_95_CL_ideal", 540898))),
    ]

    rejected = 0
    for name, mut in tests:
        with tempfile.TemporaryDirectory() as td:
            copy_dir = Path(td) / "repo"
            shutil.copytree(root, copy_dir, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            mut(copy_dir)
            try:
                verify_root(copy_dir, quiet=True)
            except Exception as exc:
                rejected += 1
                print(f"TAMPER_REJECTED {name}: {type(exc).__name__}: {exc}")
            else:
                raise RuntimeError(f"TAMPER_ESCAPED: {name}")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")
    assert rejected == len(tests)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tamper", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    if args.tamper:
        run_tamper_suite(root)
    else:
        verify_root(root)


if __name__ == "__main__":
    main()
