#!/usr/bin/env python3
"""
Unified Ceramic Materials R&D-to-Production Capstone Dataset Generator & Verifier (v2)
======================================================================================
Empirical synthetic teaching dataset for Al2O3-MgO-SiO2 structural ceramics.
NOTE: The underlying response generator is an empirical synthetic model designed
for statistical, DOE, ML, and Bayesian optimization training — NOT a verified
thermodynamic phase-equilibrium calculation, Arrhenius kinetics fit, or universal
fracture mechanics law.

Common Mechanical & Physical Test Protocol (for consistent comparison):
  - Flexural Strength: ASTM C1161 Size B four-point bending (3 x 4 x 45 mm bars,
    20 mm inner / 40 mm outer span, longitudinally ground surface).
  - Theoretical Density (rho_th): Rule-of-mixtures reference density computed per
    composition using Al2O3=3.987, MgO=3.580, SiO2=2.650 g/cm^3.
  - Green Density (OrganicFree_Green_Density_pctTD): Binder-free dry ceramic
    skeleton relative density (% of rho_th), so organic binder burnout is NOT
    double-counted in mass conservation.
  - Linear Shrinkage: Strict isotropic volume conservation from dry green
    skeleton relative density and sintered relative density:
        S_lin(%) = (1 - (D_green_dry / D_sintered)^(1/3)) * 100

Project Specifications (Al2O3-MgO-SiO2 Ceramic Teaching Case):
  - Flexural Strength >= 400 MPa
  - Relative Density  >= 98.0 %TD
  - Linear Shrinkage  16.0 - 18.0 %
  - Sintering Temp    <= 1600 C
  - R&D Furnace Slot  <= 4 formulations per furnace, 1 setpoint temp per furnace

Separates:
  - data/student_data/      : Raw trainee tables (zero answer leakage, zero hidden causes,
                              zero future staged rounds).
  - data/reference_answers/ : Staged follow-up rounds, hidden defect/fractography records,
                     full BO rounds + confirmation, 2x2 root-cause control, and
                     ground-truth JSON verified strictly by RE-READING exported CSVs.

Pure Python stdlib (zero external dependencies) for 100% reproducibility.
"""

import csv
import json
import math
import os
import random
import statistics

SEED = 20261218
rng = random.Random(SEED)

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STUDENT_DIR = os.path.join(REPO_DIR, "data", "student_data")
TEACHER_DIR = os.path.join(REPO_DIR, "data", "reference_answers")
os.makedirs(STUDENT_DIR, exist_ok=True)
os.makedirs(TEACHER_DIR, exist_ok=True)


# =============================================================================
# 0. Pure-Python Linear Algebra, Stats, OLS/Ridge (Unpenalized Intercept),
#    Exact GPR (Fixed Prior Support), Regression Tree & Bagged Forest
# =============================================================================

def norm_pdf(x):
    return math.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)


def norm_cdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def solve_linear_system(A, b):
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[pivot][col]) < 1e-12:
            raise ValueError(f"Singular matrix at column {col}")
        M[col], M[pivot] = M[pivot], M[col]
        div = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= div
        for r in range(n):
            if r != col:
                factor = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= factor * M[col][j]
    return [M[i][n] for i in range(n)]


def mat_transpose(M):
    return [list(col) for col in zip(*M)]


def mat_mul(A, B):
    m, k, n = len(A), len(A[0]), len(B[0])
    out = [[0.0] * n for _ in range(m)]
    for i in range(m):
        for p in range(k):
            aip = A[i][p]
            if aip != 0.0:
                for j in range(n):
                    out[i][j] += aip * B[p][j]
    return out


def mat_vec(A, v):
    return [sum(row[j] * v[j] for j in range(len(v))) for row in A]


def mat_inv(A):
    n = len(A)
    inv_cols = []
    for j in range(n):
        e = [1.0 if i == j else 0.0 for i in range(n)]
        inv_cols.append(solve_linear_system(A, e))
    return mat_transpose(inv_cols)


def ols_fit(X, y, ridge=0.0, penalize_intercept=False):
    """Fit OLS/Ridge regression y = X beta. By default intercept (col 0) is NOT penalized."""
    n = len(y)
    p = len(X[0])
    Xt = mat_transpose(X)
    XtX = mat_mul(Xt, X)
    start_pen = 0 if penalize_intercept else 1
    for i in range(start_pen, p):
        XtX[i][i] += ridge
    Xty = mat_vec(Xt, y)
    beta = solve_linear_system(XtX, Xty)
    yhat = mat_vec(X, beta)
    resid = [y[i] - yhat[i] for i in range(n)]
    ybar = sum(y) / n
    sse = sum(e * e for e in resid)
    sst = sum((yi - ybar) ** 2 for yi in y)
    r2 = 1.0 - sse / sst if sst > 0 else 0.0
    adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / max(1, (n - p))
    rmse = math.sqrt(sse / n)
    s2 = sse / max(1, (n - p))
    XtX_inv = mat_inv(XtX)
    return {
        "beta": beta, "yhat": yhat, "resid": resid, "sse": sse, "sst": sst,
        "r2": r2, "adj_r2": adj_r2, "rmse": rmse, "s2": s2, "XtX_inv": XtX_inv,
        "n": n, "p": p,
    }


def ols_predict_pi(model, x_new, t_crit):
    mean = sum(model["beta"][j] * x_new[j] for j in range(len(x_new)))
    v = mat_vec(model["XtX_inv"], x_new)
    leverage = sum(x_new[j] * v[j] for j in range(len(x_new)))
    se_pred = math.sqrt(model["s2"] * (1.0 + leverage))
    return mean, mean - t_crit * se_pred, mean + t_crit * se_pred, se_pred


def t_crit_95(df):
    table = {
        1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447,
        7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179,
        15: 2.131, 20: 2.086, 30: 2.042,
    }
    if df in table:
        return table[df]
    if df > 30:
        return 1.96
    keys = sorted(table.keys())
    for i in range(len(keys) - 1):
        if keys[i] < df < keys[i + 1]:
            f = (df - keys[i]) / (keys[i + 1] - keys[i])
            return table[keys[i]] + f * (table[keys[i + 1]] - table[keys[i]])
    return 1.96


def gpr_fit_predict(X_train, y_train, X_test, length_scales,
                    signal_var=900.0, noise_var=36.0, fixed_prior_mean=None):
    """
    Exact ARD-RBF Gaussian Process Regression.
    Supports fixed_prior_mean so Kriging Believer virtual fantasy updates DO NOT
    alter the real-data prior mean or hyperparameters.
    Returns:
      means, latent_sds (sigma_f), pred_sds (sqrt(sigma_f^2 + noise_var)),
      K_inv, alpha, prior_mean, weights_list
    """
    n = len(X_train)
    d = len(X_train[0])
    prior_mean = (sum(y_train) / n) if fixed_prior_mean is None else fixed_prior_mean
    yc = [yi - prior_mean for yi in y_train]

    def kernel(a, b):
        sq = sum(((a[j] - b[j]) / length_scales[j]) ** 2 for j in range(d))
        return signal_var * math.exp(-0.5 * sq)

    K = [[kernel(X_train[i], X_train[j]) + (noise_var if i == j else 0.0) for j in range(n)] for i in range(n)]
    K_inv = mat_inv(K)
    alpha = mat_vec(K_inv, yc)

    means, latent_sds, pred_sds, weights_list = [], [], [], []
    for x in X_test:
        k_star = [kernel(x, X_train[i]) for i in range(n)]
        w = mat_vec(K_inv, k_star)
        mu = prior_mean + sum(k_star[i] * alpha[i] for i in range(n))
        var_f = max(1e-6, signal_var - sum(k_star[i] * w[i] for i in range(n)))
        var_y = var_f + noise_var
        means.append(mu)
        latent_sds.append(math.sqrt(var_f))
        pred_sds.append(math.sqrt(var_y))
        weights_list.append(w)
    return means, latent_sds, pred_sds, K_inv, alpha, prior_mean, weights_list


def expected_improvement(mu, sigma, best_y):
    if sigma < 1e-9:
        return max(0.0, mu - best_y)
    z = (mu - best_y) / sigma
    return (mu - best_y) * norm_cdf(z) + sigma * norm_pdf(z)


# Pure-Python Regression Tree & Bagged Forest (for Bookmark #15 & #17)
def _sse_list(vals):
    if not vals:
        return 0.0
    m = sum(vals) / len(vals)
    return sum((v - m) ** 2 for v in vals)


def fit_reg_tree(X, y, max_depth=4, min_leaf=4, feat_subset=None, rng_local=None):
    mean_val = sum(y) / len(y)
    if max_depth <= 0 or len(y) < 2 * min_leaf or _sse_list(y) < 1e-9:
        return {"leaf": True, "val": mean_val, "n": len(y)}

    d = len(X[0])
    cand_feats = list(range(d))
    if feat_subset is not None and feat_subset < d and rng_local is not None:
        cand_feats = rng_local.sample(cand_feats, feat_subset)

    best_sse = _sse_list(y)
    best_split = None
    for j in cand_feats:
        pairs = sorted(zip([row[j] for row in X], y, range(len(y))), key=lambda t: t[0])
        # Test candidate midpoints between distinct feature values
        for k in range(min_leaf, len(pairs) - min_leaf + 1):
            if pairs[k - 1][0] == pairs[k][0]:
                continue
            ly = [p[1] for p in pairs[:k]]
            ry = [p[1] for p in pairs[k:]]
            sse = _sse_list(ly) + _sse_list(ry)
            if sse < best_sse - 1e-9:
                best_sse = sse
                thr = 0.5 * (pairs[k - 1][0] + pairs[k][0])
                l_idx = [p[2] for p in pairs[:k]]
                r_idx = [p[2] for p in pairs[k:]]
                best_split = (j, thr, l_idx, r_idx)

    if best_split is None:
        return {"leaf": True, "val": mean_val, "n": len(y)}

    j, thr, l_idx, r_idx = best_split
    left = fit_reg_tree([X[i] for i in l_idx], [y[i] for i in l_idx], max_depth - 1, min_leaf, feat_subset, rng_local)
    right = fit_reg_tree([X[i] for i in r_idx], [y[i] for i in r_idx], max_depth - 1, min_leaf, feat_subset, rng_local)
    return {"leaf": False, "feat": j, "thr": thr, "val": mean_val, "n": len(y), "left": left, "right": right}


def predict_tree_with_path_contrib(node, x, d):
    """Returns (prediction, baseline_root_mean, per_feature_Saabas_path_contribs)."""
    contribs = [0.0] * d
    root_val = node["val"]
    cur = node
    while not cur["leaf"]:
        j = cur["feat"]
        nxt = cur["left"] if x[j] <= cur["thr"] else cur["right"]
        contribs[j] += (nxt["val"] - cur["val"])
        cur = nxt
    return cur["val"], root_val, contribs


def fit_bagged_forest(X, y, n_trees=30, max_depth=4, min_leaf=4, seed=101):
    rf_rng = random.Random(seed)
    n = len(y)
    d = len(X[0])
    mtry = max(3, int(round(d * 0.7)))
    trees = []
    for _ in range(n_trees):
        boot = [rf_rng.randrange(n) for _ in range(n)]
        Xb = [X[i] for i in boot]
        yb = [y[i] for i in boot]
        trees.append(fit_reg_tree(Xb, yb, max_depth=max_depth, min_leaf=min_leaf, feat_subset=mtry, rng_local=rf_rng))
    return trees


def predict_forest_explain(trees, x, d):
    preds, roots = [], []
    sum_c = [0.0] * d
    for t in trees:
        p, r, c = predict_tree_with_path_contrib(t, x, d)
        preds.append(p)
        roots.append(r)
        for j in range(d):
            sum_c[j] += c[j]
    nt = len(trees)
    return sum(preds) / nt, sum(roots) / nt, [v / nt for v in sum_c]


def write_csv(directory, filename, headers, rows):
    path = os.path.join(directory, filename)
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(headers)
        w.writerows(rows)
    return path


def read_csv_dicts(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


# =============================================================================
# 1. Empirical Synthetic Ceramic Generator (Strict Isotropic Mass Conservation)
# =============================================================================

def calc_theoretical_density(al2o3_wt, mgo_wt, sio2_wt):
    """Rule-of-mixtures reference theoretical density (g/cm^3)."""
    inv_rho = (al2o3_wt / 100.0) / 3.987 + (mgo_wt / 100.0) / 3.580 + (sio2_wt / 100.0) / 2.650
    return 1.0 / inv_rho


def exact_isotropic_shrinkage(green_dry_pct_td, sintered_pct_td):
    """Exact isotropic mass conservation shrinkage (%) from binder-free dry green skeleton %TD."""
    ratio = (green_dry_pct_td / 100.0) / (sintered_pct_td / 100.0)
    return (1.0 - (ratio ** (1.0 / 3.0))) * 100.0


def ceramic_empirical_model(mgo_wt, sio2_wt, temp_c, hold_h, ramp_cmin=5.0,
                            green_dry_pct_td=56.8, raw_powder_d50_um=0.66,
                            dew_point_c=-35.0, press_mpa=150.0,
                            zone_temp_offset=0.0, furnace_temp_drift=0.0):
    """
    Empirical synthetic response generator (Al2O3-MgO-SiO2):
    1. Higher balanced total aid (4% -> 6% -> 9%) monotonically lowers the
       densification temperature (reaching 98% TD ~1550 -> 1528 -> 1512 C),
       while asymmetric ratios (e.g. 4.5% MgO / 1.5% SiO2) densify slower.
    2. Excess total aid (> 6%) increases residual glass phase and reduces peak
       flexural strength (6% balanced peaks ~434 MPa, 9% peaks ~406 MPa).
    3. Strict isotropic mass conservation links OrganicFree_Green_Density_pctTD
       and Rel_Density_pct to Linear_Shrinkage_pct with ZERO ad-hoc offset!
    """
    al2o3_wt = 100.0 - mgo_wt - sio2_wt
    t_eff = temp_c + zone_temp_offset + furnace_temp_drift
    total_aid = mgo_wt + sio2_wt
    # Ratio balance factor (peaks near MgO:SiO2 = 1:1)
    mgo_frac = mgo_wt / max(0.01, total_aid)
    balance = math.exp(-0.5 * ((mgo_frac - 0.50) / 0.16) ** 2)

    # Effective liquid-phase densification shift (C): higher balanced aid lowers required T!
    # 4% bal -> -0 C, 6% bal -> +20 C equiv drive, 9% bal -> +36 C equiv drive
    aid_t_shift = (8.8 * (total_aid - 4.0) * (0.45 + 0.55 * balance))
    # Empirical logistic densification curve
    powder_pen = -4.2 * (raw_powder_d50_um - 0.66)
    press_eff = 0.009 * (press_mpa - 150.0)
    dew_pen = -0.055 * max(0.0, dew_point_c - (-27.0))
    moisture_coarse_interact = -0.10 * max(0.0, dew_point_c - (-26.0)) * max(0.0, (raw_powder_d50_um - 0.74) / 0.08)

    logit = (0.058 * (t_eff + aid_t_shift - 1518.0)
             + 0.48 * (hold_h - 1.5)
             + 0.20 * (green_dry_pct_td - 56.8)
             + powder_pen + press_eff + dew_pen + moisture_coarse_interact)
    rel_density = 91.2 + 8.30 / (1.0 + math.exp(-logit))
    # Empirical over-sintering bloating above 1598 C (worse at higher SiO2)
    if t_eff > 1598.0:
        bloat = 0.0020 * ((t_eff - 1598.0) ** 2) * (1.0 + 0.15 * max(0.0, sio2_wt - 2.5))
        rel_density -= bloat
    rel_density = max(88.0, min(99.5, rel_density))

    # Empirical grain-size index (um): grows faster at high T and high SiO2, inhibited by MgO
    mgo_pin = 1.0 / (1.0 + 0.30 * max(0.0, mgo_wt - 1.5))
    sio2_coarse = 1.0 + 0.10 * max(0.0, sio2_wt - 2.5)
    grain_um = 1.5 + 0.025 * math.exp(0.045 * (t_eff - 1475.0)) * (hold_h ** 0.42) * mgo_pin * sio2_coarse
    if t_eff > 1585.0:
        grain_um += 0.015 * ((t_eff - 1585.0) ** 1.90) * (1.0 + 0.22 * max(0.0, sio2_wt - 2.5))
    grain_um = max(1.4, min(32.0, grain_um))

    # Exact isotropic linear shrinkage (%) — ZERO ad-hoc fudge term!
    shrinkage_pct = exact_isotropic_shrinkage(green_dry_pct_td, rel_density)

    # Empirical flexural strength (MPa): porosity sensitivity + grain size + liquid-phase optimum vs excess glass penalty
    porosity_frac = max(0.0, (100.0 - rel_density) / 100.0)
    porosity_factor = math.exp(-7.4 * porosity_frac)
    grain_term = 320.0 + 185.0 / math.sqrt(grain_um)
    # Optimum aid benefit around 5.8-6.0% balanced; excess glass (>6.2%) or severe under-aid (<4.5%) hurts peak strength
    aid_opt_bonus = 24.0 * balance * math.exp(-0.5 * ((total_aid - 5.8) / 1.8) ** 2)
    excess_glass_pen = -9.5 * max(0.0, total_aid - 6.2) - 4.0 * max(0.0, sio2_wt - 3.2)
    ramp_pen = -2.2 * max(0.0, ramp_cmin - 7.0)
    dew_excess = max(0.0, dew_point_c - (-27.0))
    d50_excess = max(0.0, raw_powder_d50_um - 0.74)
    # Main effects + interaction of high dew point & coarse powder
    flaw_pen = -2.3 * dew_excess - 250.0 * d50_excess - 24.0 * (dew_excess / 10.0) * (d50_excess / 0.08)

    strength_mpa = grain_term * porosity_factor + aid_opt_bonus + excess_glass_pen + ramp_pen + flaw_pen
    if t_eff > 1595.0:
        strength_mpa -= 0.048 * ((t_eff - 1595.0) ** 2)

    return {
        "Al2O3_wt": round(al2o3_wt, 2),
        "Rel_Density_pct": rel_density,
        "Linear_Shrinkage_pct": shrinkage_pct,
        "Grain_Size_um": grain_um,
        "Strength_MPa": strength_mpa,
    }


# =============================================================================
# 2. Build Table 01: Granulation Batches (Student + Teacher 2x2 Follow-up)
# =============================================================================

hidden_log = {"granulation_defects": [], "sintering_defects": [], "mp_incidents": []}

gran_headers = [
    "Record_ID", "SubStudy", "Powder_Supplier", "Raw_Powder_Lot_ID",
    "Granule_Lot_ID", "Bag_ID", "Measurement_No", "Slurry_Solid_wt",
    "PVA_Binder_wt", "PEG_Lubricant_wt", "Inlet_Temp_C",
    "Granule_D50_um", "Bulk_Density_gcm3", "OrganicFree_Green_Density_pctTD",
    "Sieve_Residue_200mesh_pct", "Record_Status"
]
gran_student_rows = []
gran_followup_rows = []
rid = 1

L9 = [
    (1, 1, 1, 1), (1, 2, 2, 2), (1, 3, 3, 3),
    (2, 1, 2, 3), (2, 2, 3, 1), (2, 3, 1, 2),
    (3, 1, 3, 2), (3, 2, 1, 3), (3, 3, 2, 1),
]
solid_lv = {1: 50.0, 2: 55.0, 3: 60.0}
pva_lv = {1: 1.0, 2: 1.5, 3: 2.0}
peg_lv = {1: 0.5, 2: 1.0, 3: 1.5}
inlet_lv = {1: 180, 2: 200, 3: 220}


def gran_empirical(solid, pva, peg, inlet_t, sup_shift=0.0):
    # Interaction penalty when high solid (60%) meets high PEG (1.5%) at PVA 1.5%
    visc_pen = -2.6 if (solid >= 59.0 and 1.4 <= pva <= 1.6 and peg >= 1.4) else 0.0
    d50 = 62.0 + 1.30 * (solid - 55.0) + 7.2 * (pva - 1.5) - 0.11 * (inlet_t - 200.0) + rng.gauss(0, 1.0)
    bulk = 1.06 + 0.010 * (solid - 55.0) - 0.024 * (pva - 1.5) + 0.014 * (peg - 1.0) + 0.014 * visc_pen + rng.gauss(0, 0.011)
    gd = (56.8
          + 0.15 * (solid - 55.0)
          + 0.25 * (pva - 1.5) - 1.7 * ((pva - 1.5) ** 2)
          + 0.85 * (peg - 1.0)
          - 0.022 * abs(inlet_t - 200.0)
          + visc_pen + sup_shift + rng.gauss(0, 0.12))
    return round(d50, 1), round(bulk, 3), round(gd, 2)


# 1A: 9 L9 runs
l9_records = []
for idx, (a, b, c, d) in enumerate(L9, start=1):
    s, pv, pg, it = solid_lv[a], pva_lv[b], peg_lv[c], inlet_lv[d]
    d50, bulk, gd = gran_empirical(s, pv, pg, it, sup_shift=0.35)
    l9_records.append((f"GR-{rid:03d}", a, b, c, d, s, pv, pg, it, gd))
    gran_student_rows.append([
        f"GR-{rid:03d}", "1A_L9_Screen", "P-A", "PA-R01", f"GL-L9-{idx:02d}",
        f"Bag-{idx:02d}", 1, s, pv, pg, it, d50, bulk, gd, "0.17", "正常"
    ])
    rid += 1

# 1A initial confirmation (NaiveBest 60/1.5/1.5/200 vs Balanced 55/1.5/1.0/200 vs GR-007 60/1.0/1.5/200)
# Put 3 independent batches each for NaiveBest and Balanced in student table;
# Put GR-007 confirmation + missing 2x2 cells (55/1.5/1.5 & 60/1.5/1.0) in teacher_key/01b_granulation_2x2_followup.csv!
for rep in range(1, 4):
    d50, bulk, gd = gran_empirical(60.0, 1.5, 1.5, 200, sup_shift=0.35)
    gran_student_rows.append([
        f"GR-{rid:03d}", "1A_Confirm_Set1", "P-A", "PA-R01", f"GL-CF1-{rep:02d}",
        f"Bag-C1-{rep}", 1, 60.0, 1.5, 1.5, 200, d50, bulk, gd, "0.39", "正常"
    ])
    rid += 1
for rep in range(1, 4):
    d50, bulk, gd = gran_empirical(55.0, 1.5, 1.0, 200, sup_shift=0.35)
    gran_student_rows.append([
        f"GR-{rid:03d}", "1A_Confirm_Set2", "P-A", "PA-R01", f"GL-CF2-{rep:02d}",
        f"Bag-C2-{rep}", 1, 55.0, 1.5, 1.0, 200, d50, bulk, gd, "0.14", "正常"
    ])
    rid += 1

# Teacher staged follow-up 1A_2x2 (fixed PVA=1.5%, Inlet=200 C; test Solid 55/60 x PEG 1.0/1.5 + GR-007 60/1.0/1.5)
fu_rid = 1
for label, s, pv, pg, it in [
    ("1A_Followup_2x2_Cell_55_1.5", 55.0, 1.5, 1.5, 200),
    ("1A_Followup_2x2_Cell_60_1.0", 60.0, 1.5, 1.0, 200),
    ("1A_Followup_GR007_Confirm", 60.0, 1.0, 1.5, 200),
]:
    for rep in range(1, 4):
        d50, bulk, gd = gran_empirical(s, pv, pg, it, sup_shift=0.35)
        gran_followup_rows.append([
            f"GRF-{fu_rid:03d}", label, "P-A", "PA-R02", f"GL-FU-{fu_rid:02d}",
            f"Bag-FU-{fu_rid:02d}", 1, s, pv, pg, it, d50, bulk, gd, "0.16", "正常"
        ])
        fu_rid += 1

# 1B: Supplier QC — 3 suppliers x 3 INDEPENDENT lots x 2 bags x 2 replicate measurements = 36 rows!
# Genuine lot-to-lot variance (SD ~ 0.28) + bag-to-bag variance (SD ~ 0.16) + measurement noise (SD ~ 0.08)
sup_lot_gd_map = {}
for sup, base_gd, d50_off, bulk_off in [
    ("P-A", 57.65, -1.2, 0.020),
    ("P-B", 56.95, 0.0, 0.000),
    ("P-C", 56.05, 2.3, -0.025),
]:
    for lot in range(1, 4):
        raw_lot = f"{sup}-R0{lot}"
        gran_lot = f"GL-{sup}-L0{lot}"
        lot_shift = rng.gauss(0, 0.28)
        lot_gds = []
        for bag in range(1, 3):
            bag_id = f"{gran_lot}-B0{bag}"
            bag_shift = rng.gauss(0, 0.16)
            for meas in [1, 2]:
                d50 = round(63.0 + d50_off + rng.gauss(0, 0.8), 1)
                bulk_val = round(1.06 + bulk_off + rng.gauss(0, 0.010), 3)
                gd_val = round(base_gd + lot_shift + bag_shift + rng.gauss(0, 0.08), 2)
                sieve = f"{round(max(0.06, 0.14 + rng.gauss(0, 0.03)), 2)}"
                status = "正常"

                if sup == "P-B" and lot == 2 and bag == 2 and meas == 1:
                    gd_val = 53.60
                    hidden_log["granulation_defects"].append({
                        "Record_ID": f"GR-{rid:03d}",
                        "type": "hollow_granule_true_defect",
                        "scenario_note": "情境设定：后续SEM复检确认为空心团聚真缺陷，非录入错误",
                        "value_pctTD": 53.60,
                    })
                elif sup == "P-C" and lot == 2 and bag == 1 and meas == 2:
                    bulk_val = ""
                    status = "缺失_未记录"
                    hidden_log["granulation_defects"].append({
                        "Record_ID": f"GR-{rid:03d}",
                        "type": "missing_bulk_density",
                        "scenario_note": "情境假设：夜班漏记松装密度（表内无完整班次字段，MAR仅作情境假设）",
                    })
                elif sup == "P-A" and lot == 3 and bag == 1 and meas == 1:
                    sieve = "<0.10"
                    status = "左删失_低于检出限"

                if isinstance(gd_val, float) and gd_val > 54.0:
                    lot_gds.append(gd_val)
                gran_student_rows.append([
                    f"GR-{rid:03d}", "1B_Supplier_Lot_QC", sup, raw_lot, gran_lot,
                    bag_id, meas, 55.0, 1.5, 1.0, 200, d50, bulk_val, gd_val, sieve, status
                ])
                rid += 1
        sup_lot_gd_map[raw_lot] = round(statistics.mean(lot_gds), 2)

write_csv(STUDENT_DIR, "01_granulation_batches.csv", gran_headers, gran_student_rows)
write_csv(TEACHER_DIR, "01b_granulation_2x2_followup.csv", gran_headers, gran_followup_rows)


# =============================================================================
# 3. Build Table 02: Formulations Master (Unique Composition_IDs, zero duplicates)
# =============================================================================

form_headers = [
    "Composition_ID", "Family", "Al2O3_wt", "MgO_wt", "SiO2_wt",
    "Sum_Check_wt", "Total_Aid_wt", "MgO_SiO2_Molar_Ratio",
    "Ref_Theoretical_Density_gcm3"
]
comp_registry = {}  # (mgo, sio2) -> Composition_ID
form_rows = []


def register_composition(comp_id, family, mgo, sio2):
    mgo_r = round(mgo, 2)
    sio2_r = round(sio2, 2)
    al2o3_r = round(100.0 - mgo_r - sio2_r, 2)
    key = (mgo_r, sio2_r)
    if key in comp_registry:
        return comp_registry[key]
    molar = round((mgo_r / 40.304) / (sio2_r / 60.084), 3)
    rho_th = round(calc_theoretical_density(al2o3_r, mgo_r, sio2_r), 4)
    form_rows.append([
        comp_id, family, al2o3_r, mgo_r, sio2_r,
        round(al2o3_r + mgo_r + sio2_r, 2), round(mgo_r + sio2_r, 2), molar, rho_th
    ])
    comp_registry[key] = comp_id
    return comp_id


base_comps = [
    ("C-S0", "RD_Screen", 2.00, 2.00),
    ("C-F1", "RD_Screen", 1.80, 2.20),
    ("C-F2", "RD_Screen", 3.00, 2.80),
    ("C-F3", "RD_Screen", 4.20, 3.80),
    ("C-M1", "Mixture_Vertex", 1.50, 1.50),
    ("C-M2", "Mixture_Vertex", 4.50, 1.50),
    ("C-M3", "Mixture_Vertex", 1.50, 4.50),
    ("C-M4", "Mixture_Vertex", 4.50, 4.50),
    ("C-M5", "Mixture_Center", 3.00, 3.00),
    # 3 Fixed Trial-Production Compositions (for Table 05)
    ("C-P1", "TrialProd_Std", 2.50, 2.50),
    ("C-P2", "TrialProd_Std", 3.00, 2.80),  # same as C-F2 -> will reuse C-F2! Wait, use (3.00, 2.70) to keep 3 distinct trial prod recipes cleanly
    ("C-P3", "TrialProd_Std", 3.50, 3.30),
]
# Adjust C-P2 to (2.90, 2.70) so all 12 base entries are strictly unique compositions!
base_comps[10] = ("C-P2", "TrialProd_Std", 2.90, 2.70)
for cid, fam, mgo, sio2 in base_comps:
    register_composition(cid, fam, mgo, sio2)

comp_to_wt = {r[0]: (r[3], r[4]) for r in form_rows}


# =============================================================================
# 4. Build Table 03: R&D Sintering Specimens (Clean Traceability, Zone-Balanced,
#    <= 4 Recipes/Furnace, CCF strictly <= 1600 C) + 03b Additive-Temp Control
# =============================================================================

rd_headers = [
    "Specimen_Row_ID", "Stage_ID", "Furnace_ID", "Fire_Date", "Furnace_Zone",
    "Temp_C", "Hold_h", "Ramp_Cmin", "Composition_ID", "Powder_Supplier",
    "Raw_Powder_Lot_ID", "Granule_Lot_ID", "Batch_Prep_ID", "Pressing_Lot_ID",
    "Raw_Powder_D50_um", "OrganicFree_Green_Density_pctTD", "Specimen_No",
    "Test_Standard", "Specimen_Status", "Flexural_Strength_MPa",
    "Rel_Density_pct", "Linear_Shrinkage_pct", "Grain_Size_um"
]
rd_rows = []
srid = 1

SUP_RAW_D50 = {"P-A": 0.65, "P-B": 0.70, "P-C": 0.78}
SUP_GD_FALLBACK = {"P-A": 57.5, "P-B": 56.8, "P-C": 55.8}


def make_rd_row(target_list, prefix, counter_box, stage, fid, fdate, zone, temp, hold, ramp,
                comp_id, sup, raw_lot, gran_lot, prep_id, press_id, sno,
                f_drift, f_st_shift=0.0, status="完好", forced_strength=None,
                gd_override=None):
    mgo, sio2 = comp_to_wt[comp_id]
    zone_off = -5.0 if zone == "前排(靠门)" else 5.0
    gd_base = gd_override if gd_override is not None else sup_lot_gd_map.get(raw_lot, SUP_GD_FALLBACK[sup])
    # Small realistic specimen-to-specimen dry green density variation
    gd_spec = round(gd_base + rng.gauss(0, 0.14), 2)
    d50 = round(SUP_RAW_D50[sup] + rng.gauss(0, 0.006), 3)
    res = ceramic_empirical_model(
        mgo, sio2, temp, hold, ramp, gd_spec, d50, -35.0, 150.0,
        zone_temp_offset=zone_off, furnace_temp_drift=f_drift
    )
    row_id = f"{prefix}-{counter_box[0]:04d}"
    counter_box[0] += 1
    if status != "完好":
        target_list.append([
            row_id, stage, fid, fdate, zone, temp, hold, ramp, comp_id, sup,
            raw_lot, gran_lot, prep_id, press_id, d50, gd_spec, sno,
            "ASTM_C1161_B_4pt", status, "", "", "", ""
        ])
    else:
        st = forced_strength if forced_strength is not None else round(res["Strength_MPa"] + f_st_shift + rng.gauss(0, 3.6), 1)
        dn = round(min(99.5, res["Rel_Density_pct"] + rng.gauss(0, 0.10)), 2)
        # Strict isotropic mass conservation computed directly from this specimen's dry green density & sintered density!
        sh = round(exact_isotropic_shrinkage(gd_spec, dn), 2)
        gs = round(max(1.3, res["Grain_Size_um"] + rng.gauss(0, 0.13)), 2)
        target_list.append([
            row_id, stage, fid, fdate, zone, temp, hold, ramp, comp_id, sup,
            raw_lot, gran_lot, prep_id, press_id, d50, gd_spec, sno,
            "ASTM_C1161_B_4pt", status, st, dn, sh, gs
        ])
    return row_id


rd_counter = [1]

# Stage 2A: 4 Furnaces x 4 Recipes (C-S0, C-F1, C-F2, C-F3) x 4 bars (EXACTLY 2 Front + 2 Back per recipe per furnace!)
# Separate independent Batch_Prep_ID per furnace to support cross-batch discussion cleanly
drifts_2a = [
    ("RD-F01", "2026-03-02", 0.0, -23.0, "P-A-R01", "GL-P-A-L01", "BP-2A-01", "PR-2A-01"),
    ("RD-F02", "2026-03-05", 0.0, -8.5,  "P-A-R01", "GL-P-A-L01", "BP-2A-02", "PR-2A-02"),
    ("RD-F03", "2026-03-09", 0.0, 10.5,  "P-A-R02", "GL-P-A-L02", "BP-2A-03", "PR-2A-03"),
    ("RD-F04", "2026-03-12", 0.0, 21.0,  "P-A-R02", "GL-P-A-L02", "BP-2A-04", "PR-2A-04"),
]
for fid, fdate, fdrift, fst, rlot, glot, bpid, prid in drifts_2a:
    for rec in ["C-S0", "C-F1", "C-F2", "C-F3"]:
        cell_noise = rng.gauss(0, 2.2)
        for sno, zone in [(1, "前排(靠门)"), (2, "前排(靠门)"), (3, "后排(靠里)"), (4, "后排(靠里)")]:
            make_rd_row(rd_rows, "SP", rd_counter, "2A_Block_Paired", fid, fdate, zone,
                        1558.0, 2.0, 5.0, rec, "P-A", rlot, glot, bpid, prid, sno,
                        fdrift, f_st_shift=fst + cell_noise, gd_override=56.8)

# Stage 2B: Split-Plot (2 furnaces at 1525 C + 2 furnaces at 1565 C, 4 recipes x 4 bars balanced zones)
split_furnaces = [
    ("RD-F05", "2026-03-16", 1525.0, 0.0, -16.0, "P-A-R02", "GL-P-A-L02", "BP-2B-01", "PR-2B-01"),
    ("RD-F06", "2026-03-19", 1565.0, 0.0, 15.0,  "P-A-R02", "GL-P-A-L02", "BP-2B-02", "PR-2B-02"),
    ("RD-F07", "2026-03-23", 1565.0, 0.0, -15.0, "P-A-R03", "GL-P-A-L03", "BP-2B-03", "PR-2B-03"),
    ("RD-F08", "2026-03-26", 1525.0, 0.0, 16.0,  "P-A-R03", "GL-P-A-L03", "BP-2B-04", "PR-2B-04"),
]
for fid, fdate, temp, fdrift, fst, rlot, glot, bpid, prid in split_furnaces:
    for rec in ["C-S0", "C-F1", "C-F2", "C-F3"]:
        for sno, zone in [(1, "前排(靠门)"), (2, "前排(靠门)"), (3, "后排(靠里)"), (4, "后排(靠里)")]:
            make_rd_row(rd_rows, "SP", rd_counter, "2B_SplitPlot", fid, fdate, zone,
                        temp, 2.0, 5.0, rec, "P-A", rlot, glot, bpid, prid, sno,
                        fdrift, f_st_shift=fst, gd_override=56.8)

# Stage 2C-1: Mixture Midpoint Synergy — STRICTLY <= 4 recipes per furnace!
# RD-F09: C-M2, C-M3, C-M5, C-M1; RD-F10: C-M2, C-M3, C-M5, C-M4 (M2, M3, M5 paired in both furnaces!)
mix_furnaces = [
    ("RD-F09", "2026-04-01", -2.5, ["C-M2", "C-M3", "C-M5", "C-M1"], "BP-2C-01", "PR-2C-01"),
    ("RD-F10", "2026-04-04", 2.5,  ["C-M2", "C-M3", "C-M5", "C-M4"], "BP-2C-02", "PR-2C-02"),
]
for fid, fdate, fdrift, recs, bpid, prid in mix_furnaces:
    for rec in recs:
        for sno, zone in [(1, "前排(靠门)"), (2, "前排(靠门)"), (3, "后排(靠里)"), (4, "后排(靠里)")]:
            make_rd_row(rd_rows, "SP", rd_counter, "2C_Mixture_Midpoint", fid, fdate, zone,
                        1560.0, 2.0, 5.0, rec, "P-A", "P-A-R02", "GL-P-A-L02", bpid, prid, sno,
                        fdrift, gd_override=56.8)

# Stage 2C-2: Face-Centered CCF RSM on C-M5 — ALL 11 furnaces strictly <= 1600 C!
# Temp in (1515, 1555, 1595 C) x Hold in (1.0, 2.0, 3.0 h), 3 center replicates, 4 bars/furnace (2 Front + 2 Back)
ccf_runs = [
    ("RD-F11", "2026-04-08", 1515.0, 1.0),
    ("RD-F12", "2026-04-10", 1595.0, 1.0),
    ("RD-F13", "2026-04-13", 1515.0, 3.0),
    ("RD-F14", "2026-04-15", 1595.0, 3.0),
    ("RD-F15", "2026-04-17", 1555.0, 2.0),  # Center 1 (contains 1 verified internal pore defect SP)
    ("RD-F16", "2026-04-20", 1555.0, 2.0),  # Center 2
    ("RD-F17", "2026-04-22", 1555.0, 2.0),  # Center 3
    ("RD-F18", "2026-04-25", 1515.0, 2.0),
    ("RD-F19", "2026-04-27", 1595.0, 2.0),
    ("RD-F20", "2026-04-29", 1555.0, 1.0),
    ("RD-F21", "2026-05-02", 1555.0, 3.0),
]
pore_sp_id = None
for idx_c, (fid, fdate, temp, hold) in enumerate(ccf_runs, start=1):
    fdrift = rng.gauss(0, 2.0)
    for sno, zone in [(1, "前排(靠门)"), (2, "前排(靠门)"), (3, "后排(靠里)"), (4, "后排(靠里)")]:
        forced = 290.0 if (fid == "RD-F15" and sno == 4) else None
        sp_id = make_rd_row(rd_rows, "SP", rd_counter, "2C_RSM_CCF", fid, fdate, zone,
                            temp, hold, 5.0, "C-M5", "P-A", "P-A-R03", "GL-P-A-L03",
                            f"BP-CCF-{idx_c:02d}", f"PR-CCF-{idx_c:02d}", sno,
                            fdrift, forced_strength=forced, gd_override=56.8)
        if forced is not None:
            pore_sp_id = sp_id
            hidden_log["sintering_defects"].append({
                "Specimen_Row_ID": sp_id,
                "Furnace_ID": fid,
                "type": "internal_large_pore_true_defect",
                "scenario_note": "情境设定：断口SEM确认内部大气孔真缺陷（主分析必须保留，条件敏感性分析按此明确编号单列）",
                "value_MPa": 290.0,
            })

# Stage 2C-3: Historic Out-of-Spec Over-Sintering Failure (1635 C > 1600 C limit, forbidden to recommend)
# 5 bars: 3 cracked/warped (empty mech fields) + 2 intact (< 300 MPa -> Finished Pass = 0/5!)
for sno in range(1, 6):
    if sno <= 3:
        make_rd_row(rd_rows, "SP", rd_counter, "2C_Historic_OutOfSpec_Fail", "RD-F22", "2026-05-05",
                    "后排(靠里)", 1635.0, 2.0, 5.0, "C-M5", "P-A", "P-A-R03", "GL-P-A-L03",
                    "BP-OOS-01", "PR-OOS-01", sno, 0.0, status="过烧开裂失效", gd_override=56.8)
    else:
        make_rd_row(rd_rows, "SP", rd_counter, "2C_Historic_OutOfSpec_Fail", "RD-F22", "2026-05-05",
                    "前排(靠门)", 1635.0, 2.0, 5.0, "C-M5", "P-A", "P-A-R03", "GL-P-A-L03",
                    "BP-OOS-01", "PR-OOS-01", sno, 0.0, status="完好", gd_override=56.8)

# Stage 2D: Redesigned Confirmation & Boundary Verification (4 Furnaces)
# RD-F23 (1558 C): Same-furnace balanced P-A vs P-B (2 Front + 2 Back each = 8 bars)
# RD-F24 (1558 C): Independent second furnace with fresh P-A-R04 & P-B-R04 lots (2 Front + 2 Back each = 8 bars)
#                  P-B-R04 has slightly lower dry green density (~54.7% TD) so furnace mean shrinkage <= 18.0%
#                  while 2 back-row individual bars cross > 18.0% (teaching furnace-mean vs single-bar pass!)
# RD-F25 (1535 C): Lower temperature boundary verification on C-M5 (P-A, 4 bars)
# RD-F26 (1580 C): Upper temperature boundary verification on C-M5 (P-A, 4 bars)
conf_setup = [
    ("RD-F23", "2026-05-10", 1558.0, [("P-A", "P-A-R03", "GL-P-A-L03", 56.8), ("P-B", "P-B-R03", "GL-P-B-L03", 55.6)]),
    ("RD-F24", "2026-05-13", 1558.0, [("P-A", "P-A-R04", "GL-P-A-L04", 56.8), ("P-B", "P-B-R04", "GL-P-B-L04", 54.4)]),
    ("RD-F25", "2026-05-16", 1535.0, [("P-A", "P-A-R04", "GL-P-A-L04", 56.8)]),
    ("RD-F26", "2026-05-19", 1580.0, [("P-A", "P-A-R04", "GL-P-A-L04", 56.8)]),
]
for idx_f, (fid, fdate, temp, sup_list) in enumerate(conf_setup, start=1):
    fdrift = rng.gauss(0, 1.8)
    for sup, rlot, glot, gd_ov in sup_list:
        for sno, zone in [(1, "前排(靠门)"), (2, "前排(靠门)"), (3, "后排(靠里)"), (4, "后排(靠里)")]:
            # On RD-F24 P-B, give back-row bars realistic lower pressed green density edge (54.15 vs 55.55) -> furnace mean shrinkage <= 18.0% while 2 individual back-row bars exceed > 18.0%!
            gd_use = (54.15 if zone == "后排(靠里)" else 55.55) if (fid == "RD-F24" and sup == "P-B") else gd_ov
            make_rd_row(rd_rows, "SP", rd_counter, "2D_Confirmation_Boundary", fid, fdate, zone,
                        temp, 2.0, 5.0, "C-M5", sup, rlot, glot,
                        f"BP-CF-{idx_f}-{sup}", f"PR-CF-{idx_f}-{sup}", sno,
                        fdrift, gd_override=gd_use)

write_csv(STUDENT_DIR, "03_rd_sintering_specimens.csv", rd_headers, rd_rows)

# Supplementary Staged Dataset 03b: Additive-Total Cross-Temp Control
# 6 Furnaces across 3 staged rounds: 4 recipes per furnace = C-S0 (4% 1:1), C-M5 (6% 1:1), C-M4 (9% 1:1), C-M2 (6% 3:1)
# 3 bars/recipe/furnace (72 rows total)
supp_rows = []
supp_counter = [1]
supp_plan = [
    ("Round1_Screen",  "AC-F01", "2026-06-01", 1530.0),
    ("Round1_Screen",  "AC-F02", "2026-06-03", 1560.0),
    ("Round2_Probe",   "AC-F03", "2026-06-06", 1590.0),
    ("Round2_Probe",   "AC-F04", "2026-06-08", 1515.0),
    ("Round3_Confirm", "AC-F05", "2026-06-11", 1535.0),
    ("Round3_Confirm", "AC-F06", "2026-06-13", 1575.0),
]
for idx_s, (st_lbl, fid, fdate, temp) in enumerate(supp_plan, start=1):
    fdrift = rng.gauss(0, 1.8)
    for rec in ["C-S0", "C-M5", "C-M4", "C-M2"]:
        for sno, zone in [(1, "前排(靠门)"), (2, "后排(靠里)"), (3, "前排(靠门)")]:
            make_rd_row(supp_rows, "AC", supp_counter, st_lbl, fid, fdate, zone,
                        temp, 2.0, 5.0, rec, "P-A", "P-A-R04", "GL-P-A-L04",
                        f"BP-AC-{idx_s:02d}-{rec}", f"PR-AC-{idx_s:02d}", sno,
                        fdrift, gd_override=56.8)

write_csv(TEACHER_DIR, "03b_additive_temp_control.csv", rd_headers, supp_rows)


# =============================================================================
# 5. Build Table 04, 04b, 04c: Furnace-Constrained Batch BO & Active Learning
#    STRICTLY <= 2 Temperatures (<= 2 Furnaces) per round, <= 4 Slots total!
#    Kriging Believer holds real-data prior mean & hyperparameters FIXED!
#    Round 4 tests 1540 C vs 1520 C on the SAME composition!
# =============================================================================

bo_candidates = []
for tc in [1510.0, 1520.0, 1540.0, 1555.0, 1570.0, 1585.0, 1600.0]:
    for mgo in [1.8, 2.4, 3.0, 3.6, 4.2]:
        for sio2 in [1.8, 2.4, 3.0, 3.6, 4.2]:
            bo_candidates.append((tc, mgo, sio2))


def eval_bo_furnace_batch(furnace_id, temp_c, slots_list):
    """Simulate a single furnace firing up to 4 recipes with shared furnace drift."""
    f_drift = rng.gauss(0, 2.0)
    out = []
    for mgo, sio2 in slots_list:
        gd_use = round(56.8 + rng.gauss(0, 0.12), 2)
        res = ceramic_empirical_model(mgo, sio2, temp_c, hold_h=2.0, ramp_cmin=5.0,
                                      green_dry_pct_td=gd_use, raw_powder_d50_um=0.66,
                                      dew_point_c=-35.0, press_mpa=150.0,
                                      zone_temp_offset=0.0, furnace_temp_drift=f_drift)
        st = round(res["Strength_MPa"] + rng.gauss(0, 2.6), 1)
        dn = round(min(99.5, res["Rel_Density_pct"] + rng.gauss(0, 0.09)), 2)
        sh = round(exact_isotropic_shrinkage(gd_use, dn), 2)
        ok = (st >= 400.0) and (dn >= 98.0) and (16.0 <= sh <= 18.0) and (temp_c <= 1600.0)
        out.append((st, dn, sh, gd_use, ok))
    return out


bo_headers = [
    "BO_Round", "Furnace_ID", "Schedule_Slot", "Selection_Step", "Trial_ID", "Composition_ID",
    "Temp_C", "Al2O3_wt", "MgO_wt", "SiO2_wt", "OrganicFree_Green_Density_pctTD",
    "Pred_Train_Cutoff_N", "Pred_Strength_Mean", "Pred_Latent_SD", "Pred_NewFurnace_SD",
    "Pred_P_Density_Shrink_Approx", "Pred_P_All3_Approx", "Acq_cEI",
    "Actual_Strength_MPa", "Actual_Density_pct", "Actual_Shrinkage_pct",
    "All_Specs_Pass", "Strategy_Tag"
]

bo_rows = []
bo_X, bo_y_st, bo_y_dn, bo_y_sh = [], [], [], []
bo_used = set()
bo_trial_idx = 1
bo_comp_idx = 1
bo_furnace_idx = 1
LS = [42.0, 1.4, 1.4]
SIG_ST, NOISE_ST = 900.0, 16.0
SIG_DN, NOISE_DN = 2.2, 0.04
SIG_SH, NOISE_SH = 0.6, 0.02


def get_or_register_bo_comp(mgo, sio2):
    global bo_comp_idx
    key = (round(mgo, 2), round(sio2, 2))
    if key in comp_registry:
        return comp_registry[key]
    cid = f"C-BO{bo_comp_idx:02d}"
    bo_comp_idx += 1
    return register_composition(cid, "BO_Candidate", mgo, sio2)


def prob_dn_sh_approx(mu_dn, sd_dn, mu_sh, sd_sh):
    """Independent-normal approximation (explicitly documented as approximate since shrinkage & density share mass conservation)."""
    p_dn = 1.0 - norm_cdf((98.0 - mu_dn) / max(1e-6, sd_dn))
    p_sh = norm_cdf((18.0 - mu_sh) / max(1e-6, sd_sh)) - norm_cdf((16.0 - mu_sh) / max(1e-6, sd_sh))
    return max(0.0, min(1.0, p_dn * p_sh))


# Round 1 (Visible to student): 2 Furnaces (1520 C & 1585 C) x 2 recipes each = 4 slots!
r1_batches = [
    (1520.0, [(1.8, 3.6), (4.2, 1.8)]),
    (1585.0, [(2.4, 4.2), (3.6, 2.4)]),
]
slot_counter = 1
for tc, rec_list in r1_batches:
    fid = f"BO-F{bo_furnace_idx:02d}"
    bo_furnace_idx += 1
    results = eval_bo_furnace_batch(fid, tc, rec_list)
    for (mgo, sio2), (st, dn, sh, gd_u, ok) in zip(rec_list, results):
        cid = get_or_register_bo_comp(mgo, sio2)
        tid = f"BOT-{bo_trial_idx:02d}"
        bo_trial_idx += 1
        bo_X.append([tc, mgo, sio2])
        bo_y_st.append(st)
        bo_y_dn.append(dn)
        bo_y_sh.append(sh)
        bo_used.add((tc, mgo, sio2))
        bo_rows.append([
            "1", fid, slot_counter, slot_counter, tid, cid, tc, round(100.0 - mgo - sio2, 2), mgo, sio2, gd_u,
            "", "", "", "", "", "", "", st, dn, sh, "达标" if ok else "未达标", "R1_2Furnace_SpaceFill"
        ])
        slot_counter += 1

# Rounds 2 & 3: Batch cEI with Kriging Believer (FIXED prior mean from real data ONLY!)
# Strictly constrained to <= 2 temperatures (<= 2 furnaces) per round, 4 slots total!
kb_trace_rows = []
for rnd, strat in [(2, "R2_Batch_cEI_KB_Max2Furnace"), (3, "R3_Batch_cEI_KB_Max2Furnace")]:
    # Freeze prior means from real observed data BEFORE Kriging Believer virtual fill!
    fixed_pm_st = sum(bo_y_st) / len(bo_y_st)
    fixed_pm_dn = sum(bo_y_dn) / len(bo_y_dn)
    fixed_pm_sh = sum(bo_y_sh) / len(bo_y_sh)

    best_feas_st = max([bo_y_st[i] for i in range(len(bo_X))
                        if (bo_y_dn[i] >= 98.0 and 16.0 <= bo_y_sh[i] <= 18.0)],
                       default=max(bo_y_st))

    X_work = [x[:] for x in bo_X]
    y_st_work = bo_y_st[:]
    y_dn_work = bo_y_dn[:]
    y_sh_work = bo_y_sh[:]
    train_cutoff_n = len(bo_X)
    chosen_pts = []
    chosen_temps = set()

    for step in range(1, 5):
        # Enforce max 2 distinct temperatures per round!
        pool = [c for c in bo_candidates
                if c not in bo_used and c not in [x[0] for x in chosen_pts]
                and (len(chosen_temps) < 2 or c[0] in chosen_temps)]
        X_pool = [list(c) for c in pool]
        mu_st, lsd_st, psd_st, _, _, _, _ = gpr_fit_predict(
            X_work, y_st_work, X_pool, LS, SIG_ST, NOISE_ST, fixed_prior_mean=fixed_pm_st)
        mu_dn, lsd_dn, psd_dn, _, _, _, _ = gpr_fit_predict(
            X_work, y_dn_work, X_pool, LS, SIG_DN, NOISE_DN, fixed_prior_mean=fixed_pm_dn)
        mu_sh, lsd_sh, psd_sh, _, _, _, _ = gpr_fit_predict(
            X_work, y_sh_work, X_pool, LS, SIG_SH, NOISE_SH, fixed_prior_mean=fixed_pm_sh)

        scored = []
        for idx_c, c in enumerate(pool):
            ei = expected_improvement(mu_st[idx_c], lsd_st[idx_c], best_feas_st)
            # Constraint probability uses new-furnace predictive SD (includes observation noise)
            p_ds = prob_dn_sh_approx(mu_dn[idx_c], psd_dn[idx_c], mu_sh[idx_c], psd_sh[idx_c])
            p_st = 1.0 - norm_cdf((400.0 - mu_st[idx_c]) / max(1e-6, psd_st[idx_c]))
            p_all = max(0.0, min(1.0, p_st * p_ds))
            cei = ei * p_ds
            scored.append((cei, ei, p_ds, p_all, mu_st[idx_c], lsd_st[idx_c], psd_st[idx_c], mu_dn[idx_c], mu_sh[idx_c], c))

        scored.sort(key=lambda t: t[0], reverse=True)
        top = scored[0]
        if rnd == 2:
            for rk, item in enumerate(scored[:3], start=1):
                kb_trace_rows.append([
                    rnd, step, rk, "", item[9][0], item[9][1], item[9][2],
                    train_cutoff_n, step - 1,
                    round(fixed_pm_st, 2), round(item[4], 2), round(item[5], 2), round(item[6], 2),
                    round(item[1], 2), round(item[2], 3), round(item[0], 2),
                    "选中(固定先验均值并虚拟填充预测均值)" if rk == 1 else "备选对照"
                ])

        chosen_pts.append((top[9], top[4], top[5], top[6], top[2], top[3], top[0], step))
        chosen_temps.add(top[9][0])
        # Virtual Kriging Believer fill (prior mean remains strictly FIXED!)
        X_work.append(list(top[9]))
        y_st_work.append(top[4])
        y_dn_work.append(top[7])
        y_sh_work.append(top[8])

    # Group chosen slots by temperature (<= 2 furnaces!) and fire each furnace
    by_temp = {}
    for item in chosen_pts:
        by_temp.setdefault(item[0][0], []).append(item)
    assert len(by_temp) <= 2, f"Round {rnd} exceeded 2 furnaces!"

    slot_num = 1
    pt_to_tid = {}
    for tc, items in sorted(by_temp.items()):
        fid = f"BO-F{bo_furnace_idx:02d}"
        bo_furnace_idx += 1
        rec_pairs = [(it[0][1], it[0][2]) for it in items]
        results = eval_bo_furnace_batch(fid, tc, rec_pairs)
        for it, (st, dn, sh, gd_u, ok) in zip(items, results):
            pt, pmu, plsd, ppsd, pds, pall, cei, sel_step = it
            _, mgo, sio2 = pt
            cid = get_or_register_bo_comp(mgo, sio2)
            tid = f"BOT-{bo_trial_idx:02d}"
            bo_trial_idx += 1
            pt_to_tid[pt] = tid
            bo_X.append([tc, mgo, sio2])
            bo_y_st.append(st)
            bo_y_dn.append(dn)
            bo_y_sh.append(sh)
            bo_used.add(pt)
            bo_rows.append([
                str(rnd), fid, slot_num, sel_step, tid, cid, tc, round(100.0 - mgo - sio2, 2), mgo, sio2, gd_u,
                train_cutoff_n, round(pmu, 1), round(plsd, 1), round(ppsd, 1), round(pds, 3), round(pall, 3), round(cei, 2),
                st, dn, sh, "达标" if ok else "未达标", strat
            ])
            slot_num += 1
    if rnd == 2:
        for kr in kb_trace_rows:
            if kr[2] == 1:
                kr[3] = pt_to_tid[(kr[4], kr[5], kr[6])]

# Round 4: Controlled Boundary Exploration (2 Furnaces: 1540 C & 1520 C, 2 slots per furnace = 4 slots)
# Tests the EXACT SAME top composition from Rounds 1-3 at BOTH 1540 C and 1520 C + 1 shared reference (C-M5: 3.0/3.0)
# so the "can we drop temperature by 20 C?" question is NOT confounded with changing composition!
best_idx = max([i for i in range(len(bo_X)) if (bo_y_st[i] >= 400 and bo_y_dn[i] >= 98 and 16 <= bo_y_sh[i] <= 18)],
               key=lambda i: bo_y_st[i])
top_mgo, top_sio2 = bo_X[best_idx][1], bo_X[best_idx][2]
ref_mgo, ref_sio2 = (3.0, 3.0) if (top_mgo, top_sio2) != (3.0, 3.0) else (2.4, 2.4)

fixed_pm_st = sum(bo_y_st) / len(bo_y_st)
fixed_pm_dn = sum(bo_y_dn) / len(bo_y_dn)
fixed_pm_sh = sum(bo_y_sh) / len(bo_y_sh)

r4_batches = [
    ("4A", 1540.0, [(top_mgo, top_sio2), (ref_mgo, ref_sio2)], "R4A_SameRecipe_Drop15C_Check"),
    ("4B", 1520.0, [(top_mgo, top_sio2), (ref_mgo, ref_sio2)], "R4B_ActiveBoundary_After4A"),
]
slot_num = 1
r4b_temp_scan = {}
for r4_lbl, tc, rec_pairs, r4_tag in r4_batches:
    fid = f"BO-F{bo_furnace_idx:02d}"
    bo_furnace_idx += 1
    cutoff_r4 = len(bo_X)
    if r4_lbl == "4B":
        # Teaching demo: after receiving 4A (14 real records), compare lower candidate temps 1510 vs 1520 C by avg |P_all3 - 0.5|
        for cand_t in [1510.0, 1520.0, 1530.0]:
            Xq_c = [[cand_t, m, s] for m, s in rec_pairs]
            mst_c, _, psst_c, _, _, _, _ = gpr_fit_predict(bo_X, bo_y_st, Xq_c, LS, SIG_ST, NOISE_ST, fixed_prior_mean=fixed_pm_st)
            mdn_c, _, psdn_c, _, _, _, _ = gpr_fit_predict(bo_X, bo_y_dn, Xq_c, LS, SIG_DN, NOISE_DN, fixed_prior_mean=fixed_pm_dn)
            msh_c, _, pssh_c, _, _, _, _ = gpr_fit_predict(bo_X, bo_y_sh, Xq_c, LS, SIG_SH, NOISE_SH, fixed_prior_mean=fixed_pm_sh)
            p_list = []
            for ki in range(len(rec_pairs)):
                pds_c = prob_dn_sh_approx(mdn_c[ki], psdn_c[ki], msh_c[ki], pssh_c[ki])
                pst_c = 1.0 - norm_cdf((400.0 - mst_c[ki]) / max(1e-6, psst_c[ki]))
                p_list.append(round(max(0.0, min(1.0, pst_c * pds_c)), 3))
            r4b_temp_scan[f"{int(cand_t)}C"] = {
                "P_All3_CBO04_and_CM5": p_list,
                "avg_dist_to_0.5": round(sum(abs(p - 0.5) for p in p_list) / len(p_list), 3),
            }
    X_q = [[tc, m, s] for m, s in rec_pairs]
    mu_st, lsd_st, psd_st, _, _, _, _ = gpr_fit_predict(bo_X, bo_y_st, X_q, LS, SIG_ST, NOISE_ST, fixed_prior_mean=fixed_pm_st)
    mu_dn, lsd_dn, psd_dn, _, _, _, _ = gpr_fit_predict(bo_X, bo_y_dn, X_q, LS, SIG_DN, NOISE_DN, fixed_prior_mean=fixed_pm_dn)
    mu_sh, lsd_sh, psd_sh, _, _, _, _ = gpr_fit_predict(bo_X, bo_y_sh, X_q, LS, SIG_SH, NOISE_SH, fixed_prior_mean=fixed_pm_sh)
    results = eval_bo_furnace_batch(fid, tc, rec_pairs)
    for k_i, ((mgo, sio2), (st, dn, sh, gd_u, ok)) in enumerate(zip(rec_pairs, results)):
        cid = get_or_register_bo_comp(mgo, sio2)
        tid = f"AL-{slot_num:02d}"
        p_ds = prob_dn_sh_approx(mu_dn[k_i], psd_dn[k_i], mu_sh[k_i], psd_sh[k_i])
        p_st = 1.0 - norm_cdf((400.0 - mu_st[k_i]) / max(1e-6, psd_st[k_i]))
        p_all = max(0.0, min(1.0, p_st * p_ds))
        bo_X.append([tc, mgo, sio2])
        bo_y_st.append(st)
        bo_y_dn.append(dn)
        bo_y_sh.append(sh)
        bo_rows.append([
            r4_lbl, fid, k_i + 1, slot_num, tid, cid, tc, round(100.0 - mgo - sio2, 2), mgo, sio2, gd_u,
            cutoff_r4, round(mu_st[k_i], 1), round(lsd_st[k_i], 1), round(psd_st[k_i], 1),
            round(p_ds, 3), round(p_all, 3), "",
            st, dn, sh, "达标" if ok else "未达标", r4_tag
        ])
        slot_num += 1

# 04c: 2 Held-out Independent Confirmation Furnaces (NOT used in BO selection!)
conf_bo_rows = []
for idx_c, tc in enumerate([1555.0, 1540.0], start=1):
    fid = f"BO-CF{idx_c:02d}"
    rec_pairs = [(top_mgo, top_sio2), (ref_mgo, ref_sio2)]
    results = eval_bo_furnace_batch(fid, tc, rec_pairs)
    for slot_k, ((mgo, sio2), (st, dn, sh, gd_u, ok)) in enumerate(zip(rec_pairs, results), start=1):
        cid = get_or_register_bo_comp(mgo, sio2)
        conf_bo_rows.append([
            "Confirm", fid, slot_k, slot_k, f"BOCF-{idx_c}-{slot_k}", cid, tc, round(100.0 - mgo - sio2, 2), mgo, sio2, gd_u,
            "", "", "", "", "", "", "", st, dn, sh, "达标" if ok else "未达标", "HeldOut_Independent_Confirm"
        ])

# Write Master Formulations + BO files (Round 1 only in student_data, full in teacher_key!)
write_csv(STUDENT_DIR, "02_formulations_master.csv", form_headers, form_rows)
write_csv(STUDENT_DIR, "04_bo_round1_visible.csv", bo_headers, [r for r in bo_rows if r[0] == "1"])
write_csv(TEACHER_DIR, "04_bo_all_rounds_full.csv", bo_headers, bo_rows)
write_csv(
    TEACHER_DIR, "04b_bo_round2_kb_trace.csv",
    ["BO_Round", "Selection_Step", "Rank", "Selected_Trial_ID", "Temp_C", "MgO_wt", "SiO2_wt",
     "Real_Train_N", "Virtual_Added_N",
     "Fixed_Prior_Mean_MPa", "Pred_Mean_MPa", "Pred_Latent_SD", "Pred_NewFurnace_SD",
     "EI", "P_Density_Shrink_Approx", "cEI", "Decision"],
    kb_trace_rows,
)
write_csv(TEACHER_DIR, "04c_bo_independent_confirmation.csv", bo_headers, conf_bo_rows)
# Export spoiler-free BO config for Round 1 AI reproducibility (NO future recipes C-BO05..08!)
bo_r1_config = {
    "description": "实战六首轮无答案计算配置（不含后续候选配方 ID，供 AI 复算第 2 轮推荐）",
    "specs": {"Strength_MPa_min": 400.0, "Rel_Density_pct_min": 98.0, "Linear_Shrinkage_pct": [16.0, 18.0], "Temp_C_max": 1600.0},
    "fixed_process_conditions": {"Hold_h": 2.0, "Ramp_Cmin": 5.0, "Composition_Closure_wt": 100.0},
    "round_budget": {"max_furnaces_per_round": 2, "temps_per_furnace": 1, "total_slots_per_round": 4},
    "candidate_grid": {
        "Temp_C": [1510, 1520, 1540, 1555, 1570, 1585, 1600],
        "MgO_wt": [1.8, 2.4, 3.0, 3.6, 4.2],
        "SiO2_wt": [1.8, 2.4, 3.0, 3.6, 4.2],
        "total_grid_points": 175,
        "total_additive_wt_range": [3.6, 8.4],
    },
    "gpr_model_params": {
        "kernel": "ARD_RBF",
        "length_scales_Temp_MgO_SiO2": LS,
        "Strength_signal_var_and_noise_var": [SIG_ST, NOISE_ST],
        "Density_signal_var_and_noise_var": [SIG_DN, NOISE_DN],
        "Shrinkage_signal_var_and_noise_var": [SIG_SH, NOISE_SH],
        "acquisition": "cEI = EI(Strength_mu, Strength_latent_SD, best_feasible) * P_indep(Density>=98, 16<=Shrinkage<=18 using new_obs_SD)",
        "batch_strategy": "Kriging Believer with fixed round real-data prior mean; virtual fill each selected point's own predicted mean; discard virtual points after real firing.",
    },
}
with open(os.path.join(STUDENT_DIR, "04_bo_round1_config.json"), "w", encoding="utf-8") as f:
    json.dump(bo_r1_config, f, ensure_ascii=False, indent=2)


# =============================================================================
# 6. Build Table 05: Multi-Recipe Trial-Production History (120 Furnaces x 3 Bars)
#    + 05b Controlled 4-Furnace 2x2 Root-Cause Follow-up (in teacher_key)
# =============================================================================

mp_headers = [
    "MP_Row_ID", "Furnace_ID", "Run_Order", "Run_Date_Day", "Line_ID",
    "Raw_Powder_Lot_ID", "Target_Composition_ID", "Specimen_No",
    "Temp_C", "Hold_h", "Ramp_Cmin", "Actual_MgO_wt", "Actual_SiO2_wt",
    "Raw_Powder_D50_um", "Powder_BET_m2g", "Slurry_Solid_wt", "Press_MPa",
    "OrganicFree_Green_Density_pctTD", "Atmosphere_DewPoint_C",
    "Operator_ID", "Shift", "Flexural_Strength_MPa", "Rel_Density_pct",
    "Linear_Shrinkage_pct"
]
mp_rows = []
mprid = 1

# 3 Fixed standard recipes with realistic weighing tolerance (+/- 0.06 wt%) & distinct target temp bands
# C-P1 (2.5/2.5) typically run on Line-1 around 1505-1542 C (energy-saving kiln profile; Op_A mostly assigned Line-1)
# C-P2 (2.9/2.7) typically run on Line-2 around 1550-1572 C (optimal profile; Op_B mostly assigned Line-2)
# C-P3 (3.5/3.3) typically run on Line-1/2 around 1518-1555 C
prod_recipes = [
    ("C-P1", 2.50, 2.50, 1505.0, 1542.0),
    ("C-P2", 2.90, 2.70, 1550.0, 1572.0),
    ("C-P3", 3.50, 3.30, 1518.0, 1555.0),
]

for run in range(1, 121):
    fid = f"MP-{run:03d}"
    # Raw powder lots span ~10 consecutive furnaces (realistic industrial lot cadence!)
    lot_num = (run - 1) // 10 + 1
    raw_lot = f"MP-LOT-{lot_num:02d}"

    # Assign recipe & line realistically
    if run % 3 == 0:
        rc_id, mgo_t, sio2_t, t_lo, t_hi = prod_recipes[1]  # C-P2 optimal window
        line = "Line-2"
    elif run % 3 == 1:
        rc_id, mgo_t, sio2_t, t_lo, t_hi = prod_recipes[0]  # C-P1
        line = "Line-1"
    else:
        rc_id, mgo_t, sio2_t, t_lo, t_hi = prod_recipes[2]  # C-P3
        line = "Line-1" if run % 2 == 0 else "Line-2"

    temp_c = round(rng.uniform(t_lo, t_hi), 1)
    mgo = round(mgo_t + rng.gauss(0, 0.05), 2)
    sio2 = round(sio2_t + rng.gauss(0, 0.05), 2)
    hold_h = round(rng.uniform(1.6, 2.4), 2)
    ramp = round(rng.uniform(4.2, 7.2), 1)

    # Non-physical confounder: Op_B predominantly runs Line-2 / higher-T C-P2!
    op = "操作员乙" if (line == "Line-2" and rng.random() < 0.85) or (line == "Line-1" and rng.random() < 0.15) else "操作员甲"
    shift = "白班" if run % 2 == 1 else "夜班"

    # Normal pre/post-incident incoming powder & kiln dew point
    # Slight lot-specific D50 mean so powder lot grouping matters!
    lot_d50_base = 0.65 + 0.008 * ((lot_num % 5) - 2)
    d50 = round(max(0.620, min(0.739, lot_d50_base + rng.gauss(0, 0.022))), 3)
    bet = round(max(4.5, 11.0 - 5.0 * (d50 - 0.60) + rng.gauss(0, 0.22)), 2)
    solid = round(rng.uniform(54.2, 56.0), 1)
    press = round(rng.uniform(143.0, 157.0), 1)
    dew = round(rng.uniform(-40.0, -29.0), 1)

    # Incident event: Runs 112-115 (Lot MP-LOT-12) experience BOTH coarse powder (0.81-0.84) & high dew point (-19.5 to -17.0)
    # Strictly outside Runs 1-111 training domain!
    if 112 <= run <= 115:
        rc_id, mgo_t, sio2_t = "C-P2", 2.90, 2.70
        line = "Line-2"
        temp_c = round(rng.uniform(1558.0, 1568.0), 1)
        mgo = round(mgo_t + rng.gauss(0, 0.04), 2)
        sio2 = round(sio2_t + rng.gauss(0, 0.04), 2)
        d50 = round(rng.uniform(0.810, 0.842), 3)
        bet = round(max(4.5, 11.0 - 5.0 * (d50 - 0.60) + rng.gauss(0, 0.20)), 2)
        dew = round(rng.uniform(-19.5, -17.0), 1)
        hidden_log["mp_incidents"].append({
            "Furnace_ID": fid, "Run_Order": run, "Raw_Powder_Lot_ID": raw_lot,
            "D50_um": d50, "DewPoint_C": dew,
            "scenario_note": "情境设定：粗粉+高露点双因素同时越出前111炉历史范围（事后归因不能拆开两者交互，须做05b 2x2对照验证）"
        })

    f_drift = rng.gauss(0, 6.2)
    gd_furnace = 56.8 + 0.08 * (solid - 55.0) + 0.015 * (press - 150.0) - 2.2 * (d50 - 0.68)

    for sno in range(1, 4):
        gd_bar = round(gd_furnace + rng.gauss(0, 0.12), 2)
        res = ceramic_empirical_model(mgo, sio2, temp_c, hold_h, ramp, gd_bar, d50, dew, press)
        st = round(res["Strength_MPa"] + f_drift + rng.gauss(0, 2.4), 1)
        dn = round(min(99.5, res["Rel_Density_pct"] + f_drift * 0.010 + rng.gauss(0, 0.08)), 2)
        sh = round(exact_isotropic_shrinkage(gd_bar, dn), 2)
        mp_rows.append([
            f"MP-{mprid:04d}", fid, run, run, line, raw_lot, rc_id, sno,
            temp_c, hold_h, ramp, mgo, sio2, d50, bet, solid, press,
            gd_bar, dew, op, shift, st, dn, sh
        ])
        mprid += 1

write_csv(STUDENT_DIR, "05_trial_production_120runs.csv", mp_headers, mp_rows)

# 05b: Staged 4-Furnace Split-Plot 2x2 Root-Cause Control Experiment
# Whole-plot: Atmosphere DewPoint (-35 C vs -18 C), 2 independent furnaces each
# Sub-plot inside EVERY furnace: Normal powder (0.66 um) vs Coarse powder (0.83 um), 3 bars each = 24 rows
rc_headers = [
    "RC_Row_ID", "Furnace_ID", "DewPoint_Level", "Atmosphere_DewPoint_C",
    "Powder_Level", "Raw_Powder_D50_um", "Composition_ID", "Temp_C", "Hold_h",
    "OrganicFree_Green_Density_pctTD", "Specimen_No",
    "Flexural_Strength_MPa", "Rel_Density_pct", "Linear_Shrinkage_pct"
]
rc_rows = []
rc_id_n = 1
rc_plan = [
    ("RC-F01", "低露点(-35C)", -35.0, rng.gauss(0, 2.0)),
    ("RC-F02", "高露点(-18C)", -18.0, rng.gauss(0, 2.0)),
    ("RC-F03", "低露点(-35C)", -35.0, rng.gauss(0, 2.0)),
    ("RC-F04", "高露点(-18C)", -18.0, rng.gauss(0, 2.0)),
]
for fid, dp_lbl, dp_val, fdrift in rc_plan:
    for pw_lbl, d50_val, gd_base in [("常规粉(0.66um)", 0.66, 56.8), ("粗粉(0.83um)", 0.83, 56.4)]:
        for sno in range(1, 4):
            gd_bar = round(gd_base + rng.gauss(0, 0.10), 2)
            res = ceramic_empirical_model(2.90, 2.70, 1560.0, 2.0, 5.0, gd_bar, d50_val, dp_val, 150.0,
                                          furnace_temp_drift=fdrift)
            st = round(res["Strength_MPa"] + rng.gauss(0, 2.5), 1)
            dn = round(min(99.5, res["Rel_Density_pct"] + rng.gauss(0, 0.08)), 2)
            sh = round(exact_isotropic_shrinkage(gd_bar, dn), 2)
            rc_rows.append([
                f"RC-{rc_id_n:03d}", fid, dp_lbl, dp_val, pw_lbl, d50_val, "C-P2", 1560.0, 2.0,
                gd_bar, sno, st, dn, sh
            ])
            rc_id_n += 1

write_csv(TEACHER_DIR, "05b_rootcause_2x2_control.csv", rc_headers, rc_rows)
with open(os.path.join(TEACHER_DIR, "hidden_labels_and_defects.json"), "w", encoding="utf-8") as f:
    json.dump(hidden_log, f, ensure_ascii=False, indent=2)


# =============================================================================
# 7. STRICT CSV RE-READ ASSERTIONS & COMPLETE INDEPENDENT VERIFICATION
#    (Every check reads directly from exported CSVs on disk!)
# =============================================================================

csv_gran = read_csv_dicts(os.path.join(STUDENT_DIR, "01_granulation_batches.csv"))
csv_gran_fu = read_csv_dicts(os.path.join(TEACHER_DIR, "01b_granulation_2x2_followup.csv"))
csv_form = read_csv_dicts(os.path.join(STUDENT_DIR, "02_formulations_master.csv"))
csv_rd = read_csv_dicts(os.path.join(STUDENT_DIR, "03_rd_sintering_specimens.csv"))
csv_supp = read_csv_dicts(os.path.join(TEACHER_DIR, "03b_additive_temp_control.csv"))
csv_bo_r1 = read_csv_dicts(os.path.join(STUDENT_DIR, "04_bo_round1_visible.csv"))
csv_bo_all = read_csv_dicts(os.path.join(TEACHER_DIR, "04_bo_all_rounds_full.csv"))
csv_bo_kb = read_csv_dicts(os.path.join(TEACHER_DIR, "04b_bo_round2_kb_trace.csv"))
csv_bo_cf = read_csv_dicts(os.path.join(TEACHER_DIR, "04c_bo_independent_confirmation.csv"))
csv_mp = read_csv_dicts(os.path.join(STUDENT_DIR, "05_trial_production_120runs.csv"))
csv_rc = read_csv_dicts(os.path.join(TEACHER_DIR, "05b_rootcause_2x2_control.csv"))

# --- Hard Structural & Physics Assertions ---
# A1: Composition closure & unique (MgO, SiO2) pairs
comp_ids_seen = set()
comp_pairs_seen = set()
for r in csv_form:
    s_wt = float(r["Al2O3_wt"]) + float(r["MgO_wt"]) + float(r["SiO2_wt"])
    assert abs(s_wt - 100.0) < 1e-6, f"Composition closure failed: {r}"
    assert r["Composition_ID"] not in comp_ids_seen, f"Duplicate Composition_ID: {r['Composition_ID']}"
    pair = (round(float(r["MgO_wt"]), 2), round(float(r["SiO2_wt"]), 2))
    assert pair not in comp_pairs_seen, f"Duplicate chemical ratio in 02_formulations_master: {pair}"
    comp_ids_seen.add(r["Composition_ID"])
    comp_pairs_seen.add(pair)

# A2: Foreign-key integrity (every Composition_ID in 03, 03b, 04, 05 exists in 02!)
for name, tbl, col in [
    ("03_rd", csv_rd, "Composition_ID"),
    ("03b_supp", csv_supp, "Composition_ID"),
    ("04_bo", csv_bo_all, "Composition_ID"),
    ("05_mp", csv_mp, "Target_Composition_ID"),
]:
    for r in tbl:
        assert r[col] in comp_ids_seen, f"Unknown {col} in {name}: {r[col]}"

# A3: Every furnace in 03_rd, 03b, 04_bo has EXACTLY 1 setpoint Temp_C and <= 4 distinct compositions!
for name, tbl, cid_col in [("03_rd", csv_rd, "Composition_ID"), ("03b_supp", csv_supp, "Composition_ID"), ("04_bo", csv_bo_all, "Composition_ID")]:
    by_f_temp, by_f_comp = {}, {}
    for r in tbl:
        fid = r["Furnace_ID"]
        by_f_temp.setdefault(fid, set()).add(float(r["Temp_C"]))
        by_f_comp.setdefault(fid, set()).add(r[cid_col])
    for fid, ts in by_f_temp.items():
        assert len(ts) == 1, f"{name} furnace {fid} has >1 temperature: {ts}"
    for fid, cs in by_f_comp.items():
        assert len(cs) <= 4, f"{name} furnace {fid} has >4 compositions: {cs}"

# A4: Every BO round has <= 2 distinct furnaces (<= 2 temps) and <= 4 total slots!
for rnd_group in [["1"], ["2"], ["3"], ["4A", "4B"]]:
    sub = [r for r in csv_bo_all if r["BO_Round"] in rnd_group]
    fids = {r["Furnace_ID"] for r in sub}
    assert len(fids) <= 2, f"BO Round {rnd_group} has {len(fids)} furnaces (>2)!"
    assert len(sub) == 4, f"BO Round {rnd_group} has {len(sub)} slots (!=4)!"

# A4b: Re-read 04b (12 rows) and verify every step's Rank-1 matches 04_bo_all_rounds_full!
assert len(csv_bo_kb) == 12, f"04b expected 12 rows, got {len(csv_bo_kb)}"
r2_by_tid = {r["Trial_ID"]: r for r in csv_bo_all if r["BO_Round"] == "2"}
kb_top_tids = []
for kr in csv_bo_kb:
    if kr["Rank"] == "1":
        tid = kr["Selected_Trial_ID"]
        assert tid in r2_by_tid, f"04b Selected_Trial_ID {tid} missing in R2!"
        rr = r2_by_tid[tid]
        assert float(kr["Temp_C"]) == float(rr["Temp_C"]) and float(kr["MgO_wt"]) == float(rr["MgO_wt"]) and float(kr["SiO2_wt"]) == float(rr["SiO2_wt"])
        assert kr["Selection_Step"] == rr["Selection_Step"]
        kb_top_tids.append(tid)
assert kb_top_tids == ["BOT-06", "BOT-07", "BOT-08", "BOT-05"], f"Unexpected R2 selection order: {kb_top_tids}"

# A4c: Re-read 04c confirmation specs & stage label + verify R4B train cutoff = 14 real rows
assert len(csv_bo_cf) == 4 and all(r["BO_Round"] == "Confirm" for r in csv_bo_cf)
for r in csv_bo_cf:
    assert r["Composition_ID"] in comp_ids_seen
    calc_ok = (float(r["Actual_Strength_MPa"]) >= 400.0 and float(r["Actual_Density_pct"]) >= 98.0
               and 16.0 <= float(r["Actual_Shrinkage_pct"]) <= 18.0 and float(r["Temp_C"]) <= 1600.0)
    assert (r["All_Specs_Pass"] == "达标") == calc_ok
r4a_rows_d = [r for r in csv_bo_all if r["BO_Round"] == "4A"]
r4b_rows_d = [r for r in csv_bo_all if r["BO_Round"] == "4B"]
assert all(r["Pred_Train_Cutoff_N"] == "12" for r in r4a_rows_d)
assert all(r["Pred_Train_Cutoff_N"] == "14" for r in r4b_rows_d)

# A5: Exact isotropic mass-conservation shrinkage check (max deviation <= 0.015 pp rounding error!)
max_shrink_err = 0.0
for tbl in [csv_rd, csv_supp, csv_bo_all, csv_mp, csv_rc]:
    for r in tbl:
        if r.get("Specimen_Status", "完好") != "完好":
            continue
        gd = float(r["OrganicFree_Green_Density_pctTD"])
        dn = float(r.get("Rel_Density_pct", r.get("Actual_Density_pct")))
        sh = float(r.get("Linear_Shrinkage_pct", r.get("Actual_Shrinkage_pct")))
        exp_sh = exact_isotropic_shrinkage(gd, dn)
        err = abs(sh - exp_sh)
        max_shrink_err = max(max_shrink_err, err)
assert max_shrink_err <= 0.015, f"Shrinkage mass conservation violated: max err = {max_shrink_err}"

# A6: Zero answer-leak keywords in student_data CSVs!
leak_words = ["近最优", "真异常", "气孔真缺陷", "突发掉强", "交互劣化", "漏记", "选点追踪"]
for fn in os.listdir(STUDENT_DIR):
    if fn.endswith(".csv"):
        with open(os.path.join(STUDENT_DIR, fn), "r", encoding="utf-8-sig") as f:
            txt = f.read()
        for lw in leak_words:
            assert lw not in txt, f"Answer leak keyword '{lw}' found in student_data/{fn}!"

# A7: CCF strictly <= 1600 C
ccf_rows_disk = [r for r in csv_rd if r["Stage_ID"] == "2C_RSM_CCF"]
assert all(float(r["Temp_C"]) <= 1600.0 for r in ccf_rows_disk), "CCF contains Temp > 1600 C!"


# --- Re-Compute Ground-Truth Metrics Strictly from Exported CSVs ---
audit = {"0_Assertions_Passed": {
    "all_structural_and_physics_assertions": True,
    "max_isotropic_shrinkage_error_pp": round(max_shrink_err, 5),
    "unique_compositions": len(csv_form),
    "student_data_files": sorted(os.listdir(STUDENT_DIR)),
    "reference_answer_files": sorted(fn for fn in os.listdir(TEACHER_DIR) if fn != "audit_ground_truth.json"),
    "row_counts": {
        "01_granulation_batches": len(csv_gran),
        "01b_granulation_2x2_followup": len(csv_gran_fu),
        "02_formulations_master": len(csv_form),
        "03_rd_sintering_specimens": len(csv_rd),
        "03b_additive_temp_control": len(csv_supp),
        "04_bo_round1_visible": len(csv_bo_r1),
        "04_bo_all_rounds_full": len(csv_bo_all),
        "04b_bo_round2_kb_trace": len(csv_bo_kb),
        "04c_bo_independent_confirmation": len(csv_bo_cf),
        "05_trial_production_120runs": len(csv_mp),
        "05b_rootcause_2x2_control": len(csv_rc),
    }
}}

# 1. Granulation 1A & 1B (measurement-equal vs bag-equal vs lot-equal!)
g1a_l9 = [r for r in csv_gran if r["SubStudy"] == "1A_L9_Screen"]
g1a_s1 = [float(r["OrganicFree_Green_Density_pctTD"]) for r in csv_gran if r["SubStudy"] == "1A_Confirm_Set1"]
g1a_s2 = [float(r["OrganicFree_Green_Density_pctTD"]) for r in csv_gran if r["SubStudy"] == "1A_Confirm_Set2"]
fu_summary = {}
for lbl in sorted({r["SubStudy"] for r in csv_gran_fu}):
    vals = [float(r["OrganicFree_Green_Density_pctTD"]) for r in csv_gran_fu if r["SubStudy"] == lbl]
    fu_summary[lbl] = round(statistics.mean(vals), 2)

# 1B P-B explicit ID exclusion (NEVER by threshold!)
pb_defect_id = hidden_log["granulation_defects"][0]["Record_ID"]
pb_rows = [r for r in csv_gran if r["SubStudy"] == "1B_Supplier_Lot_QC" and r["Powder_Supplier"] == "P-B"]
pb_all_meas = [float(r["OrganicFree_Green_Density_pctTD"]) for r in pb_rows]
pb_excl_rows = [r for r in pb_rows if r["Record_ID"] != pb_defect_id]
pb_excl_meas = [float(r["OrganicFree_Green_Density_pctTD"]) for r in pb_excl_rows]

def agg_mean_by(rows_in, key_col):
    grp = {}
    for r in rows_in:
        grp.setdefault(r[key_col], []).append(float(r["OrganicFree_Green_Density_pctTD"]))
    return round(statistics.mean([statistics.mean(v) for v in grp.values()]), 3)

audit["1_Granulation"] = {
    "L9_best_single_run": max([(r["Record_ID"], float(r["OrganicFree_Green_Density_pctTD"])) for r in g1a_l9], key=lambda x: x[1]),
    "Confirm_NaiveBest_60_1.5_1.5_mean": round(statistics.mean(g1a_s1), 2),
    "Confirm_Balanced_55_1.5_1.0_mean": round(statistics.mean(g1a_s2), 2),
    "Teacher_2x2_Followup_means": fu_summary,
    "PB_defect_Record_ID": pb_defect_id,
    "PB_all12_meas_equal": round(statistics.mean(pb_all_meas), 3),
    "PB_all12_bag_equal": agg_mean_by(pb_rows, "Bag_ID"),
    "PB_all12_lot_equal": agg_mean_by(pb_rows, "Granule_Lot_ID"),
    "PB_exclID_11_meas_equal": round(statistics.mean(pb_excl_meas), 3),
    "PB_exclID_6bag_equal": agg_mean_by(pb_excl_rows, "Bag_ID"),
    "PB_exclID_3lot_equal": agg_mean_by(pb_excl_rows, "Granule_Lot_ID"),
    "missing_MAR_count": sum(1 for r in csv_gran if r["Bulk_Density_gcm3"] == ""),
    "left_censored_count": sum(1 for r in csv_gran if r["Sieve_Residue_200mesh_pct"].startswith("<")),
}

# 2. Stage 2A Paired vs Unpaired & Block ANOVA
f_rec_2a = {}
for r in csv_rd:
    if r["Stage_ID"] == "2A_Block_Paired":
        f_rec_2a.setdefault((r["Furnace_ID"], r["Composition_ID"]), []).append(float(r["Flexural_Strength_MPa"]))
f_rec_2a_m = {k: statistics.mean(v) for k, v in f_rec_2a.items()}
fids_2a = ["RD-F01", "RD-F02", "RD-F03", "RD-F04"]
recs_2a = ["C-S0", "C-F1", "C-F2", "C-F3"]
s0_2a = [f_rec_2a_m[(f, "C-S0")] for f in fids_2a]
f2_2a = [f_rec_2a_m[(f, "C-F2")] for f in fids_2a]
diffs_2a = [f2_2a[i] - s0_2a[i] for i in range(4)]
md_2a = statistics.mean(diffs_2a)
sd_d_2a = statistics.stdev(diffs_2a)
se_p_2a = sd_d_2a / 2.0
se_u_2a = math.sqrt((statistics.stdev(s0_2a) ** 2 + statistics.stdev(f2_2a) ** 2) / 4.0)
loo_2a = [round(statistics.mean([diffs_2a[j] for j in range(4) if j != i]), 2) for i in range(4)]

all16_2a = [f_rec_2a_m[(f, r)] for f in fids_2a for r in recs_2a]
gm_2a = statistics.mean(all16_2a)
sst_2a = sum((v - gm_2a) ** 2 for v in all16_2a)
ssr_2a = sum(4 * (statistics.mean([f_rec_2a_m[(f, r)] for f in fids_2a]) - gm_2a) ** 2 for r in recs_2a)
ssf_2a = sum(4 * (statistics.mean([f_rec_2a_m[(f, r)] for r in recs_2a]) - gm_2a) ** 2 for f in fids_2a)
ms_r_2a = ssr_2a / 3.0
ms_ow_2a = (sst_2a - ssr_2a) / 12.0
ms_bk_2a = (sst_2a - ssr_2a - ssf_2a) / 9.0

audit["2A_Paired_BlockANOVA"] = {
    "S0_means": [round(x, 2) for x in s0_2a],
    "F2_means": [round(x, 2) for x in f2_2a],
    "diffs_F2_minus_S0": [round(x, 2) for x in diffs_2a],
    "mean_diff": round(md_2a, 2),
    "LOO_mean_diffs": loo_2a,
    "paired_SD": round(sd_d_2a, 2),
    "paired_95CI_df3": [round(md_2a - t_crit_95(3) * se_p_2a, 2), round(md_2a + t_crit_95(3) * se_p_2a, 2)],
    "unpaired_95CI_df6": [round(md_2a - t_crit_95(6) * se_u_2a, 2), round(md_2a + t_crit_95(6) * se_u_2a, 2)],
    "OneWay_F_recipe": round(ms_r_2a / ms_ow_2a, 2),
    "Block_F_recipe": round(ms_r_2a / ms_bk_2a, 2),
    "Block_MS_err": round(ms_bk_2a, 2),
}

# 3. Stage 2B Split-Plot ANOVA
f_rec_2b, temp_2b = {}, {}
for r in csv_rd:
    if r["Stage_ID"] == "2B_SplitPlot":
        temp_2b[r["Furnace_ID"]] = float(r["Temp_C"])
        f_rec_2b.setdefault((r["Furnace_ID"], r["Composition_ID"]), []).append(float(r["Flexural_Strength_MPa"]))
f_rec_2b_m = {k: statistics.mean(v) for k, v in f_rec_2b.items()}
fids_2b = ["RD-F05", "RD-F06", "RD-F07", "RD-F08"]
vals_2b = [f_rec_2b_m[(f, r)] for f in fids_2b for r in recs_2a]
gm_2b = statistics.mean(vals_2b)
t_m_2b = {t: statistics.mean([f_rec_2b_m[(f, r)] for f in fids_2b if temp_2b[f] == t for r in recs_2a]) for t in [1525.0, 1565.0]}
ss_t_2b = sum(8 * (t_m_2b[t] - gm_2b) ** 2 for t in [1525.0, 1565.0])
ss_wp_2b = sum(4 * ((statistics.mean([f_rec_2b_m[(f, r)] for r in recs_2a]) - t_m_2b[temp_2b[f]]) ** 2) for f in fids_2b)
ms_wp_2b = ss_wp_2b / 2.0
ss_rec_2b = sum(4 * (statistics.mean([f_rec_2b_m[(f, r)] for f in fids_2b]) - gm_2b) ** 2 for r in recs_2a)
ss_tr_2b = sum(2 * ((statistics.mean([f_rec_2b_m[(f, r)] for f in fids_2b if temp_2b[f] == t]) - gm_2b) ** 2)
               for t in [1525.0, 1565.0] for r in recs_2a) - ss_t_2b - ss_rec_2b
ss_sp_2b = sum((v - gm_2b) ** 2 for v in vals_2b) - ss_t_2b - ss_wp_2b - ss_rec_2b - ss_tr_2b
ms_sp_2b = ss_sp_2b / 6.0

audit["2B_SplitPlot"] = {
    "Temp_means": {str(int(k)): round(v, 2) for k, v in t_m_2b.items()},
    "MS_Temp_df1": round(ss_t_2b, 2),
    "MS_WholePlot_Furnace_df2": round(ms_wp_2b, 2),
    "MS_SubPlot_Residual_df6": round(ms_sp_2b, 2),
    "Correct_SplitPlot_F_Temp": round(ss_t_2b / ms_wp_2b, 3),
    "Invalid_SubPlot_F_Temp": round(ss_t_2b / ms_sp_2b, 2),
    "Correct_F_Recipe": round((ss_rec_2b / 3.0) / ms_sp_2b, 2),
}

# 4. Stage 2C Mixture + CCF RSM (MAIN all-44-bars analysis vs ID-excluded 43-bars sensitivity; ALL 3 RESPONSES!)
mix_m = {}
for c in ["C-M1", "C-M2", "C-M3", "C-M4", "C-M5"]:
    vals = [float(r["Flexural_Strength_MPa"]) for r in csv_rd if r["Stage_ID"] == "2C_Mixture_Midpoint" and r["Composition_ID"] == c]
    mix_m[c] = round(statistics.mean(vals), 2)

def fit_ccf_suite(exclude_ids):
    by_f = {}
    kept_bars = 0
    for r in ccf_rows_disk:
        if r["Specimen_Row_ID"] in exclude_ids:
            continue
        kept_bars += 1
        by_f.setdefault(r["Furnace_ID"], []).append(
            (float(r["Temp_C"]), float(r["Hold_h"]),
             float(r["Flexural_Strength_MPa"]), float(r["Rel_Density_pct"]), float(r["Linear_Shrinkage_pct"]))
        )
    f_list = []
    for fid, lst in sorted(by_f.items()):
        f_list.append((
            fid, lst[0][0], lst[0][1], len(lst),
            statistics.mean([x[2] for x in lst]),
            statistics.mean([x[3] for x in lst]),
            statistics.mean([x[4] for x in lst]),
        ))
    X_lin = [[1.0, (x[1] - 1555.0) / 40.0, (x[2] - 2.0)] for x in f_list]
    X_q = [[1.0, (x[1] - 1555.0) / 40.0, (x[2] - 2.0),
            ((x[1] - 1555.0) / 40.0) ** 2, (x[2] - 2.0) ** 2,
            ((x[1] - 1555.0) / 40.0) * (x[2] - 2.0)] for x in f_list]
    m_lin_st = ols_fit(X_lin, [x[4] for x in f_list])
    m_q_st = ols_fit(X_q, [x[4] for x in f_list])
    m_q_dn = ols_fit(X_q, [x[5] for x in f_list])
    m_q_sh = ols_fit(X_q, [x[6] for x in f_list])
    cp_st = [x[4] for x in f_list if x[1] == 1555.0 and x[2] == 2.0]
    x_1558 = [1.0, (1558.0 - 1555.0) / 40.0, 0.0, ((1558.0 - 1555.0) / 40.0) ** 2, 0.0, 0.0]
    pi_mu, pi_lo, pi_hi, _ = ols_predict_pi(m_q_st, x_1558, t_crit_95(5))
    # Mediator check on 1515 vs 1555 C (explicitly report density ranges too!)
    sub_m = [x for x in f_list if x[1] <= 1555.0]
    m_tot = ols_fit([[1.0, (x[1] - 1515.0) / 40.0] for x in sub_m], [x[4] for x in sub_m])
    m_ctl = ols_fit([[1.0, (x[1] - 1515.0) / 40.0, x[5]] for x in sub_m], [x[4] for x in sub_m])
    dn_1515 = [round(x[5], 2) for x in sub_m if x[1] == 1515.0]
    dn_1555 = [round(x[5], 2) for x in sub_m if x[1] == 1555.0]
    return {
        "n_bars": kept_bars,
        "excluded_ids": sorted(list(exclude_ids)),
        "center_3furnace_SD_MPa": round(statistics.stdev(cp_st), 2),
        "Strength_Linear_R2": round(m_lin_st["r2"], 3),
        "Strength_Quad_R2": round(m_q_st["r2"], 3),
        "Strength_Quad_AdjR2": round(m_q_st["adj_r2"], 3),
        "Density_Quad_R2": round(m_q_dn["r2"], 3),
        "Shrinkage_Quad_R2": round(m_q_sh["r2"], 3),
        "Pred_FurnaceMean_1558C_95PI": [round(pi_lo, 1), round(pi_mu, 1), round(pi_hi, 1)],
        "Mediator_TempSlope_Total_per40C": round(m_tot["beta"][1], 1),
        "Mediator_TempSlope_CtrlDensity_per40C": round(m_ctl["beta"][1], 1),
        "Mediator_DensityRange_1515C": [min(dn_1515), max(dn_1515)],
        "Mediator_DensityRange_1555C": [min(dn_1555), max(dn_1555)],
    }

# Stage 2C-3 Out-of-spec failure & 2D Confirmation single-bar vs furnace-mean pass counts
def spec_pass_bar(r):
    if r["Specimen_Status"] != "完好":
        return False
    return (float(r["Flexural_Strength_MPa"]) >= 400.0 and
            float(r["Rel_Density_pct"]) >= 98.0 and
            16.0 <= float(r["Linear_Shrinkage_pct"]) <= 18.0 and
            float(r["Temp_C"]) <= 1600.0)

oos_rows = [r for r in csv_rd if r["Stage_ID"] == "2C_Historic_OutOfSpec_Fail"]
conf_summary = {}
for r in csv_rd:
    if r["Stage_ID"] == "2D_Confirmation_Boundary":
        k = f"{r['Furnace_ID']}_{r['Powder_Supplier']}_{int(float(r['Temp_C']))}C"
        conf_summary.setdefault(k, []).append(r)

conf_report = {}
for k, lst in sorted(conf_summary.items()):
    st_m = statistics.mean([float(x["Flexural_Strength_MPa"]) for x in lst])
    dn_m = statistics.mean([float(x["Rel_Density_pct"]) for x in lst])
    sh_m = statistics.mean([float(x["Linear_Shrinkage_pct"]) for x in lst])
    sh_max = max(float(x["Linear_Shrinkage_pct"]) for x in lst)
    bar_pass = sum(1 for x in lst if spec_pass_bar(x))
    mean_pass = (st_m >= 400.0 and dn_m >= 98.0 and 16.0 <= sh_m <= 18.0 and float(lst[0]["Temp_C"]) <= 1600.0)
    conf_report[k] = {
        "n_bars": len(lst),
        "mean_MPa": round(st_m, 1), "mean_density": round(dn_m, 2),
        "mean_shrinkage": round(sh_m, 2), "max_bar_shrinkage": round(sh_max, 2),
        "furnace_mean_all_pass": mean_pass,
        "single_bar_pass": f"{bar_pass}/{len(lst)}",
    }

audit["2C_2D_RSM_Confirm"] = {
    "mixture_means": mix_m,
    "mixture_M5_minus_M2M3_mid": round(mix_m["C-M5"] - 0.5 * (mix_m["C-M2"] + mix_m["C-M3"]), 2),
    "CCF_MAIN_all44_no_deletion": fit_ccf_suite(set()),
    "CCF_SENSITIVITY_excl_explicit_pore_ID": fit_ccf_suite({pore_sp_id}),
    "OOS_RD_F22_intact_count": f"{sum(1 for r in oos_rows if r['Specimen_Status']=='完好')}/{len(oos_rows)}",
    "OOS_RD_F22_finished_spec_pass": f"{sum(1 for r in oos_rows if spec_pass_bar(r))}/{len(oos_rows)}",
    "Confirm_2D_furnace_vs_bar": conf_report,
}

# 4b. Supplementary 03b Additive-Total Cross-Temp summary
supp_grid = {}
for r in csv_supp:
    k = f"{int(float(r['Temp_C']))}C_{r['Composition_ID']}"
    supp_grid.setdefault(k, []).append((float(r["Flexural_Strength_MPa"]), float(r["Rel_Density_pct"])))
audit["3b_Additive_Temp_Control"] = {
    k: {"mean_MPa": round(statistics.mean([x[0] for x in v]), 1),
        "mean_density": round(statistics.mean([x[1] for x in v]), 2)}
    for k, v in sorted(supp_grid.items())
}

# 5. BO & Active Learning Verification (explicitly separating Selection_Step vs Schedule_Slot AND R4A vs R4B!)
bo_r1_disk = [r for r in csv_bo_all if r["BO_Round"] == "1"]
bo_r2_bot05 = [r for r in csv_bo_all if r["Trial_ID"] == "BOT-05"][0]
X_r1_d = [[float(r["Temp_C"]), float(r["MgO_wt"]), float(r["SiO2_wt"])] for r in bo_r1_disk]
y_r1_st_d = [float(r["Actual_Strength_MPa"]) for r in bo_r1_disk]
y_r1_dn_d = [float(r["Actual_Density_pct"]) for r in bo_r1_disk]
y_r1_sh_d = [float(r["Actual_Shrinkage_pct"]) for r in bo_r1_disk]
x_t = [[float(bo_r2_bot05["Temp_C"]), float(bo_r2_bot05["MgO_wt"]), float(bo_r2_bot05["SiO2_wt"])]]
mg, lsg, psg, _, _, pmg, wg = gpr_fit_predict(X_r1_d, y_r1_st_d, x_t, LS, SIG_ST, NOISE_ST)
md_t, _, psd_t, _, _, _, _ = gpr_fit_predict(X_r1_d, y_r1_dn_d, x_t, LS, SIG_DN, NOISE_DN)
ms_t, _, pss_t, _, _, _, _ = gpr_fit_predict(X_r1_d, y_r1_sh_d, x_t, LS, SIG_SH, NOISE_SH)
best_r1_feas = max(float(r["Actual_Strength_MPa"]) for r in bo_r1_disk if r["All_Specs_Pass"] == "达标")
ei_r1_bot05 = expected_improvement(mg[0], lsg[0], best_r1_feas)
pds_r1_bot05 = prob_dn_sh_approx(md_t[0], psd_t[0], ms_t[0], pss_t[0])
cei_r1_bot05 = ei_r1_bot05 * pds_r1_bot05
kb_step4_row = [r for r in csv_bo_kb if r["Selection_Step"] == "4" and r["Rank"] == "1"][0]

# Pre-4A simultaneous 12-record prediction for 1520 C (teaching contrast vs 4B 14-record prediction)
bo_r123_disk = [r for r in csv_bo_all if r["BO_Round"] in ("1", "2", "3")]
X_12 = [[float(r["Temp_C"]), float(r["MgO_wt"]), float(r["SiO2_wt"])] for r in bo_r123_disk]
yst_12 = [float(r["Actual_Strength_MPa"]) for r in bo_r123_disk]
ydn_12 = [float(r["Actual_Density_pct"]) for r in bo_r123_disk]
ysh_12 = [float(r["Actual_Shrinkage_pct"]) for r in bo_r123_disk]
Xq_1520 = [[1520.0, top_mgo, top_sio2], [1520.0, ref_mgo, ref_sio2]]
m12_st, _, p12_st, _, _, _, _ = gpr_fit_predict(X_12, yst_12, Xq_1520, LS, SIG_ST, NOISE_ST)
m12_dn, _, p12_dn, _, _, _, _ = gpr_fit_predict(X_12, ydn_12, Xq_1520, LS, SIG_DN, NOISE_DN)
m12_sh, _, p12_sh, _, _, _, _ = gpr_fit_predict(X_12, ysh_12, Xq_1520, LS, SIG_SH, NOISE_SH)
r4b_if_12rec = []
for ki in range(2):
    pds_12 = prob_dn_sh_approx(m12_dn[ki], p12_dn[ki], m12_sh[ki], p12_sh[ki])
    pst_12 = 1.0 - norm_cdf((400.0 - m12_st[ki]) / max(1e-6, p12_st[ki]))
    r4b_if_12rec.append({"Pred_Strength_MPa": round(m12_st[ki], 1), "P_All3_Approx": round(pst_12 * pds_12, 3)})

bo_rnd_summary = {}
for rlbl, rset in [("Round_1", {"1"}), ("Round_2", {"2"}), ("Round_3", {"3"}), ("Round_4A", {"4A"}), ("Round_4B", {"4B"})]:
    sub = [r for r in csv_bo_all if r["BO_Round"] in rset]
    bo_rnd_summary[rlbl] = {
        "furnaces_used": sorted(list({r["Furnace_ID"] for r in sub})),
        "temps_used": sorted(list({float(r["Temp_C"]) for r in sub})),
        "n_pass": sum(1 for r in sub if r["All_Specs_Pass"] == "达标"),
        "max_pass_MPa": max([float(r["Actual_Strength_MPa"]) for r in sub if r["All_Specs_Pass"] == "达标"], default=None),
    }

audit["4_BO_ActiveLearning"] = {
    "round_summary": bo_rnd_summary,
    "R2_selection_order_TrialIDs": kb_top_tids,
    "R2_schedule_order_TrialIDs": [r["Trial_ID"] for r in csv_bo_all if r["BO_Round"] == "2"],
    "GPR_worked_BOT05_R1_only_vs_after_3_KB_steps": {
        "Trial_ID": "BOT-05",
        "target_point_Temp_MgO_SiO2": x_t[0],
        "R1_only_4_real_points_rank18": {
            "fixed_prior_mean": round(pmg, 2),
            "linear_weights": [round(w, 4) for w in wg[0]],
            "pred_mean_MPa": round(mg[0], 2),
            "pred_latent_SD_MPa": round(lsg[0], 2),
            "pred_new_obs_SD_MPa": round(psg[0], 2),
            "EI_MPa": round(ei_r1_bot05, 2),
            "P_Density_Shrink_Approx": round(pds_r1_bot05, 3),
            "cEI_MPa": round(cei_r1_bot05, 2),
        },
        "after_3_KB_virtual_steps_rank1_SelectionStep4": {
            "pred_mean_MPa": float(kb_step4_row["Pred_Mean_MPa"]),
            "pred_latent_SD_MPa": float(kb_step4_row["Pred_Latent_SD"]),
            "pred_new_obs_SD_MPa": float(kb_step4_row["Pred_NewFurnace_SD"]),
            "EI_MPa": float(kb_step4_row["EI"]),
            "P_Density_Shrink_Approx": float(kb_step4_row["P_Density_Shrink_Approx"]),
            "cEI_MPa": float(kb_step4_row["cEI"]),
        },
    },
    "R4A_4B_sequential_boundary_test": [
        {"Round": r["BO_Round"], "Trial": r["Trial_ID"], "Furnace": r["Furnace_ID"], "Comp": r["Composition_ID"],
         "Temp_C": float(r["Temp_C"]), "Train_Cutoff_N": int(r["Pred_Train_Cutoff_N"]),
         "Pred_Strength": float(r["Pred_Strength_Mean"]), "Pred_P_All3": float(r["Pred_P_All3_Approx"]),
         "Actual_Strength": float(r["Actual_Strength_MPa"]), "Actual_Density": float(r["Actual_Density_pct"]),
         "Actual_Shrinkage": float(r["Actual_Shrinkage_pct"]), "Pass": r["All_Specs_Pass"]}
        for r in csv_bo_all if r["BO_Round"] in ("4A", "4B")
    ],
    "R4B_1520C_if_pre_scheduled_on_12_records": r4b_if_12rec,
    "R4B_temp_selection_after_4A_14_records": r4b_temp_scan,
    "HeldOut_Confirm_04c": [
        {"Furnace": r["Furnace_ID"], "Comp": r["Composition_ID"], "Temp_C": float(r["Temp_C"]),
         "Strength": float(r["Actual_Strength_MPa"]), "Density": float(r["Actual_Density_pct"]),
         "Shrinkage": float(r["Actual_Shrinkage_pct"]), "Pass": r["All_Specs_Pass"]}
        for r in csv_bo_cf
    ],
}

# 6. Table 05 Trial-Production: Furnace-level vs Bar-level pass rates, Leak vs Group vs Lot vs Time Split,
#    Unpenalized-Intercept Ridge + Bagged Decision Forest + Extrapolation Alert on Runs 112-115 + 05b 2x2 Control!
mp_by_f = {}
for r in csv_mp:
    mp_by_f.setdefault(r["Furnace_ID"], []).append(r)

f_records = []
bar_pass_all_furnaces = 0
mean_pass_all_furnaces = 0
normal_mean_fail = 0
for fid, lst in sorted(mp_by_f.items(), key=lambda kv: int(kv[1][0]["Run_Order"])):
    r0 = lst[0]
    st_m = statistics.mean([float(x["Flexural_Strength_MPa"]) for x in lst])
    dn_m = statistics.mean([float(x["Rel_Density_pct"]) for x in lst])
    sh_m = statistics.mean([float(x["Linear_Shrinkage_pct"]) for x in lst])
    gd_m = statistics.mean([float(x["OrganicFree_Green_Density_pctTD"]) for x in lst])
    m_pass = (st_m >= 400.0 and dn_m >= 98.0 and 16.0 <= sh_m <= 18.0 and float(r0["Temp_C"]) <= 1600.0)
    b_pass = all(float(x["Flexural_Strength_MPa"]) >= 400.0 and float(x["Rel_Density_pct"]) >= 98.0 and
                 16.0 <= float(x["Linear_Shrinkage_pct"]) <= 18.0 for x in lst)
    if m_pass:
        mean_pass_all_furnaces += 1
    if b_pass:
        bar_pass_all_furnaces += 1
    ro = int(r0["Run_Order"])
    if not (112 <= ro <= 115) and not m_pass:
        normal_mean_fail += 1
    f_records.append({
        "Furnace_ID": fid, "Run_Order": ro, "Raw_Powder_Lot_ID": r0["Raw_Powder_Lot_ID"],
        "Operator_ID": r0["Operator_ID"], "Line_ID": r0["Line_ID"],
        "feats": [float(r0["Temp_C"]), float(r0["Hold_h"]), float(r0["Ramp_Cmin"]),
                  float(r0["Actual_MgO_wt"]), float(r0["Actual_SiO2_wt"]),
                  float(r0["Raw_Powder_D50_um"]), float(r0["Powder_BET_m2g"]),
                  float(r0["Slurry_Solid_wt"]), float(r0["Press_MPa"]),
                  float(r0["Atmosphere_DewPoint_C"])],
        "y": st_m, "dn": dn_m, "sh": sh_m, "gd": gd_m,
    })

mp_feat_names = [
    "Temp_C", "Hold_h", "Ramp_Cmin", "Actual_MgO_wt", "Actual_SiO2_wt",
    "Raw_Powder_D50_um", "Powder_BET_m2g", "Slurry_Solid_wt", "Press_MPa",
    "Atmosphere_DewPoint_C"
]

# Same-algorithm 360-row 2-NN leakage proof: Random-row vs Group-by-Furnace 5-fold pooled OOF!
def knn_eval_360_pooled(rows_raw, group_by_furnace=False, k=2):
    n = len(rows_raw)
    if not group_by_furnace:
        idxs = list(range(n))
        r_cv = random.Random(42)
        r_cv.shuffle(idxs)
        folds = [idxs[i::5] for i in range(5)]
    else:
        fids = sorted(list({r["Furnace_ID"] for r in rows_raw}))
        r_cv = random.Random(42)
        r_cv.shuffle(fids)
        f_map = {fid: i % 5 for i, fid in enumerate(fids)}
        folds = [[i for i, r in enumerate(rows_raw) if f_map[r["Furnace_ID"]] == f] for f in range(5)]
    X_raw = [[float(r[c]) for c in mp_feat_names] for r in rows_raw]
    y_raw = [float(r["Flexural_Strength_MPa"]) for r in rows_raw]
    preds = [0.0] * n
    same_furn_overlap = 0
    for f in range(5):
        val = set(folds[f])
        tr = [i for i in range(n) if i not in val]
        tr_fids = {rows_raw[i]["Furnace_ID"] for i in tr}
        for vi in folds[f]:
            if rows_raw[vi]["Furnace_ID"] in tr_fids:
                same_furn_overlap += 1
        ms = [statistics.mean([X_raw[i][j] for i in tr]) for j in range(10)]
        ss = [max(1e-6, statistics.stdev([X_raw[i][j] for i in tr])) for j in range(10)]
        Xtr = [[(X_raw[i][j] - ms[j]) / ss[j] for j in range(10)] for i in tr]
        for vi in folds[f]:
            xv = [(X_raw[vi][j] - ms[j]) / ss[j] for j in range(10)]
            ds = sorted([(sum((xv[j] - Xtr[ti][j]) ** 2 for j in range(10)), ti, y_raw[tr[ti]]) for ti in range(len(tr))],
                        key=lambda p: (p[0], p[1]))
            preds[vi] = sum(p[2] for p in ds[:k]) / k
    yb = statistics.mean(y_raw)
    sse = sum((y_raw[i] - preds[i]) ** 2 for i in range(n))
    sst = sum((y_raw[i] - yb) ** 2 for i in range(n))
    return {
        "same_furnace_in_train": f"{same_furn_overlap}/{n}",
        "R2": round(1.0 - sse / sst, 3),
        "RMSE": round(math.sqrt(sse / n), 2),
    }

def eval_furnace_models_cv(records, group_key="Furnace_ID"):
    groups = sorted(list({r[group_key] for r in records}))
    r_cv = random.Random(42)
    r_cv.shuffle(groups)
    g_fold = {g: i % 5 for i, g in enumerate(groups)}
    n = len(records)
    y_all = [r["y"] for r in records]
    pred_base, pred_ridge, pred_rf = [0.0] * n, [0.0] * n, [0.0] * n
    for f in range(5):
        val_i = [i for i, r in enumerate(records) if g_fold[r[group_key]] == f]
        tr_i = [i for i, r in enumerate(records) if g_fold[r[group_key]] != f]
        y_tr = [records[i]["y"] for i in tr_i]
        m_tr = statistics.mean(y_tr)
        # Standardize strictly inside training fold
        ms = [statistics.mean([records[i]["feats"][j] for i in tr_i]) for j in range(10)]
        ss = [max(1e-6, statistics.stdev([records[i]["feats"][j] for i in tr_i])) for j in range(10)]
        Xtr_r = [[1.0] + [(records[i]["feats"][j] - ms[j]) / ss[j] for j in range(10)] for i in tr_i]
        m_ridge = ols_fit(Xtr_r, y_tr, ridge=2.0, penalize_intercept=False)
        Xtr_rf = [records[i]["feats"] for i in tr_i]
        rf = fit_bagged_forest(Xtr_rf, y_tr, n_trees=25, max_depth=4, min_leaf=4, seed=42 + f)
        for vi in val_i:
            pred_base[vi] = m_tr
            xv_r = [1.0] + [(records[vi]["feats"][j] - ms[j]) / ss[j] for j in range(10)]
            pred_ridge[vi] = sum(m_ridge["beta"][j] * xv_r[j] for j in range(11))
            pred_rf[vi], _, _ = predict_forest_explain(rf, records[vi]["feats"], 10)
    def score(preds):
        yb = statistics.mean(y_all)
        sse = sum((y_all[i] - preds[i]) ** 2 for i in range(n))
        sst = sum((y_all[i] - yb) ** 2 for i in range(n))
        return {"R2": round(1.0 - sse / sst, 3), "RMSE": round(math.sqrt(sse / n), 2)}
    return {"MeanBaseline": score(pred_base), "Ridge_UnpenIntercept": score(pred_ridge), "BaggedForest": score(pred_rf)}

# Forward Time Split: Train STRICTLY on Runs 1..111 (pre-incident), evaluate Runs 91..111 (normal forward) AND Runs 112..115 (incident + extrapolation alert!)
tr_111 = [r for r in f_records if r["Run_Order"] <= 111]
tr_90 = [r for r in f_records if r["Run_Order"] <= 90]
te_91_111 = [r for r in f_records if 91 <= r["Run_Order"] <= 111]
inc_112_115 = [r for r in f_records if 112 <= r["Run_Order"] <= 115]

# Train on 1..90 -> evaluate BOTH 91..111 (normal forward) AND 91..120 (full forward incl. incident), alarm = pred < 400 MPa!
te_91_120 = [r for r in f_records if 91 <= r["Run_Order"] <= 120]
ms90 = [statistics.mean([r["feats"][j] for r in tr_90]) for j in range(10)]
ss90 = [max(1e-6, statistics.stdev([r["feats"][j] for r in tr_90])) for j in range(10)]
tr90_ranges = {mp_feat_names[j]: [round(min(r["feats"][j] for r in tr_90), 3), round(max(r["feats"][j] for r in tr_90), 3)] for j in range(10)}
m_ridge_90 = ols_fit([[1.0] + [(r["feats"][j] - ms90[j]) / ss90[j] for j in range(10)] for r in tr_90],
                     [r["y"] for r in tr_90], ridge=2.0, penalize_intercept=False)
rf_90 = fit_bagged_forest([r["feats"] for r in tr_90], [r["y"] for r in tr_90], n_trees=30, max_depth=4, min_leaf=4, seed=90)
mean_90 = statistics.mean([r["y"] for r in tr_90])

def eval_forward_slice(slice_recs):
    rb = math.sqrt(statistics.mean([(r["y"] - mean_90) ** 2 for r in slice_recs]))
    rr = math.sqrt(statistics.mean([
        (r["y"] - sum(m_ridge_90["beta"][j] * ([1.0] + [(r["feats"][k] - ms90[k]) / ss90[k] for k in range(10)])[j] for j in range(11))) ** 2
        for r in slice_recs]))
    rf_preds = [predict_forest_explain(rf_90, r["feats"], 10)[0] for r in slice_recs]
    rt = math.sqrt(statistics.mean([(slice_recs[i]["y"] - rf_preds[i]) ** 2 for i in range(len(slice_recs))]))
    actual_lt400 = sum(1 for r in slice_recs if r["y"] < 400.0)
    hits = sum(1 for i, r in enumerate(slice_recs) if r["y"] < 400.0 and rf_preds[i] < 400.0)
    misses = sum(1 for i, r in enumerate(slice_recs) if r["y"] < 400.0 and rf_preds[i] >= 400.0)
    false_alarms = sum(1 for i, r in enumerate(slice_recs) if r["y"] >= 400.0 and rf_preds[i] < 400.0)
    oor_list = []
    for r in slice_recs:
        cols = [mp_feat_names[j] for j in range(10)
                if r["feats"][j] < tr90_ranges[mp_feat_names[j]][0] or r["feats"][j] > tr90_ranges[mp_feat_names[j]][1]]
        if cols:
            oor_list.append({"Furnace_ID": r["Furnace_ID"], "actual_MPa": round(r["y"], 1), "OOR_cols": cols})
    return {
        "MeanBaseline_RMSE": round(rb, 2),
        "Ridge_RMSE": round(rr, 2),
        "BaggedForest_RMSE": round(rt, 2),
        "actual_lt400_count": actual_lt400,
        "BaggedForest_hit_miss_false": f"{hits}/{misses}/{false_alarms}",
        "OOR_vs_Train1to90": oor_list,
    }

fwd_91_111 = eval_forward_slice(te_91_111)
fwd_91_120 = eval_forward_slice(te_91_120)

# Train strictly on pre-incident 1..111 -> replay MP-112 (first incident) & MP-114 (retrospective example)
ms111 = [statistics.mean([r["feats"][j] for r in tr_111]) for j in range(10)]
ss111 = [max(1e-6, statistics.stdev([r["feats"][j] for r in tr_111])) for j in range(10)]
tr111_ranges = {mp_feat_names[j]: [round(min(r["feats"][j] for r in tr_111), 3), round(max(r["feats"][j] for r in tr_111), 3)] for j in range(10)}
m_ridge_111 = ols_fit([[1.0] + [(r["feats"][j] - ms111[j]) / ss111[j] for j in range(10)] for r in tr_111],
                      [r["y"] for r in tr_111], ridge=2.0, penalize_intercept=False)
rf_111 = fit_bagged_forest([r["feats"] for r in tr_111], [r["y"] for r in tr_111], n_trees=30, max_depth=4, min_leaf=4, seed=111)

def replay_pre111(fid_target):
    rec = [r for r in f_records if r["Furnace_ID"] == fid_target][0]
    oor = [mp_feat_names[j] for j in range(10)
           if rec["feats"][j] < tr111_ranges[mp_feat_names[j]][0] or rec["feats"][j] > tr111_ranges[mp_feat_names[j]][1]]
    xr = [1.0] + [(rec["feats"][j] - ms111[j]) / ss111[j] for j in range(10)]
    pr_r = sum(m_ridge_111["beta"][j] * xr[j] for j in range(11))
    pr_rf, _, _ = predict_forest_explain(rf_111, rec["feats"], 10)
    return {
        "Furnace_ID": fid_target,
        "actual_furnace_mean_MPa": round(rec["y"], 1),
        "Out_Of_Training_Range_Features_ALERT": oor,
        "actual_D50_BET_DewPoint": [rec["feats"][5], rec["feats"][6], rec["feats"][9]],
        "Train1to111_D50_BET_DewPoint_ranges": [
            tr111_ranges["Raw_Powder_D50_um"],
            tr111_ranges["Powder_BET_m2g"],
            tr111_ranges["Atmosphere_DewPoint_C"],
        ],
        "Ridge_PreIncident_Pred_MPa": round(pr_r, 1),
        "BaggedForest_PreIncident_Pred_MPa": round(pr_rf, 1),
    }

r114 = [r for r in f_records if r["Furnace_ID"] == "MP-114"][0]
prosp_112 = replay_pre111("MP-112")
prosp_114 = replay_pre111("MP-114")

# Post-hoc diagnostic comparison (clearly labeled retrospective only, NOT prospective warning, tree-path decomposition NOT SHAP!)
rf_all120 = fit_bagged_forest([r["feats"] for r in f_records], [r["y"] for r in f_records], n_trees=30, max_depth=4, min_leaf=4, seed=120)
pred114_rf_post, root114_rf_post, c114_rf_post = predict_forest_explain(rf_all120, r114["feats"], 10)
ms120 = [statistics.mean([r["feats"][j] for r in f_records]) for j in range(10)]
ss120 = [max(1e-6, statistics.stdev([r["feats"][j] for r in f_records])) for j in range(10)]
m_ridge_120 = ols_fit([[1.0] + [(r["feats"][j] - ms120[j]) / ss120[j] for j in range(10)] for r in f_records],
                      [r["y"] for r in f_records], ridge=2.0, penalize_intercept=False)
x114_120 = [1.0] + [(r114["feats"][j] - ms120[j]) / ss120[j] for j in range(10)]
c114_ridge_post = {mp_feat_names[j]: round(m_ridge_120["beta"][j + 1] * x114_120[j + 1], 1) for j in range(10)}
c114_tree_post = {mp_feat_names[j]: round(c114_rf_post[j], 1) for j in range(10)}

# Bar-level spec pass count & non-incident breakdown + stratified operator confounding note
bar_pass_total = sum(1 for r in csv_mp if float(r["Flexural_Strength_MPa"]) >= 400.0
                     and float(r["Rel_Density_pct"]) >= 98.0
                     and 16.0 <= float(r["Linear_Shrinkage_pct"]) <= 18.0
                     and float(r["Temp_C"]) <= 1600.0)
op_strat = {}
for rc_id in ["C-P1", "C-P2", "C-P3"]:
    a_v = [r["y"] for r in f_records if r["Operator_ID"] == "操作员甲" and mp_by_f[r["Furnace_ID"]][0]["Target_Composition_ID"] == rc_id and not (112 <= r["Run_Order"] <= 115)]
    b_v = [r["y"] for r in f_records if r["Operator_ID"] == "操作员乙" and mp_by_f[r["Furnace_ID"]][0]["Target_Composition_ID"] == rc_id and not (112 <= r["Run_Order"] <= 115)]
    op_strat[rc_id] = round(statistics.mean(b_v) - statistics.mean(a_v), 1)
op_a_vals = [r["y"] for r in f_records if r["Operator_ID"] == "操作员甲" and not (112 <= r["Run_Order"] <= 115)]
op_b_vals = [r["y"] for r in f_records if r["Operator_ID"] == "操作员乙" and not (112 <= r["Run_Order"] <= 115)]

# 05b 2x2 Controlled Root-Cause Follow-up: paired within-furnace (Coarse - Normal) & DiD!
rc_cells = {}
rc_by_f = {}
for r in csv_rc:
    k = f"{r['DewPoint_Level']} x {r['Powder_Level']}"
    rc_cells.setdefault(k, []).append(float(r["Flexural_Strength_MPa"]))
    rc_by_f.setdefault((r["Furnace_ID"], r["DewPoint_Level"], r["Powder_Level"]), []).append(float(r["Flexural_Strength_MPa"]))
low_diffs, high_diffs = [], []
for fid in ["RC-F01", "RC-F02", "RC-F03", "RC-F04"]:
    dp_lbl = "低露点(-35C)" if fid in ("RC-F01", "RC-F03") else "高露点(-18C)"
    d_val = statistics.mean(rc_by_f[(fid, dp_lbl, "粗粉(0.83um)")]) - statistics.mean(rc_by_f[(fid, dp_lbl, "常规粉(0.66um)")])
    if fid in ("RC-F01", "RC-F03"):
        low_diffs.append(d_val)
    else:
        high_diffs.append(d_val)
did_05b = statistics.mean(high_diffs) - statistics.mean(low_diffs)

knn_rand_360 = knn_eval_360_pooled(csv_mp, group_by_furnace=False, k=2)
knn_grp_360 = knn_eval_360_pooled(csv_mp, group_by_furnace=True, k=2)

audit["5_TrialProduction_120runs"] = {
    "distinct_target_recipes": sorted(list({r["Target_Composition_ID"] for r in csv_mp})),
    "furnace_mean_all_specs_pass": f"{mean_pass_all_furnaces}/120",
    "all_3bars_pass_furnaces": f"{bar_pass_all_furnaces}/120",
    "individual_bar_all_specs_pass": f"{bar_pass_total}/360",
    "non_incident_furnaces_failing_mean_spec": normal_mean_fail,
    "normal_mean_MPa": round(statistics.mean([r["y"] for r in f_records if not (112 <= r["Run_Order"] <= 115)]), 1),
    "incident_112_115_mean_MPa": round(statistics.mean([r["y"] for r in inc_112_115]), 1),
    "confounding_OpB_minus_OpA_pooled_116": round(statistics.mean(op_b_vals) - statistics.mean(op_a_vals), 1),
    "confounding_OpB_minus_OpA_by_recipe_116": op_strat,
    "SameAlgo_360Bar_2NN_Leakage_Proof_PooledOOF": {
        "RandomRow_5Fold": knn_rand_360,
        "GroupByFurnace_5Fold": knn_grp_360,
    },
    "FurnaceLevel_GroupByFurnace_5FoldCV": eval_furnace_models_cv(f_records, "Furnace_ID"),
    "FurnaceLevel_GroupByPowderLot_5FoldCV": eval_furnace_models_cv(f_records, "Raw_Powder_Lot_ID"),
    "Forward_TimeSplit_Train1to90": {
        "Test_91_to_111": fwd_91_111,
        "Test_91_to_120_full": fwd_91_120,
    },
    "Prospective_Train1to111_Replay": {
        "MP112_first_incident": prosp_112,
        "MP114_retrospective_case": prosp_114,
    },
    "Retrospective_All120_Diagnostic_Only_MP114": {
        "Ridge_UnpenIntercept_Baseline": round(m_ridge_120["beta"][0], 1),
        "Ridge_Linear_Contribs_MPa": c114_ridge_post,
        "BaggedForest_RootMean": round(root114_rf_post, 1),
        "BaggedForest_Pred": round(pred114_rf_post, 1),
        "BaggedForest_TreePath_Decomp_MPa": c114_tree_post,
    },
    "05b_Controlled_2x2_RootCause": {
        "CellMeans_MPa": {k: round(statistics.mean(v), 1) for k, v in sorted(rc_cells.items())},
        "WithinFurnace_CoarseMinusNormal_LowDew_MPa": round(statistics.mean(low_diffs), 2),
        "WithinFurnace_CoarseMinusNormal_HighDew_MPa": round(statistics.mean(high_diffs), 2),
        "Difference_in_Differences_MPa": round(did_05b, 2),
    },
}

with open(os.path.join(TEACHER_DIR, "audit_ground_truth.json"), "w", encoding="utf-8") as f:
    json.dump(audit, f, ensure_ascii=False, indent=2)

print("=== DATASET GENERATION & STRICT CSV RE-READ VERIFICATION PASSED ===")
print(json.dumps(audit, ensure_ascii=False, indent=2))
