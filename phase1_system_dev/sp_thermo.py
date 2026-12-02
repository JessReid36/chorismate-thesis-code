#!/usr/bin/env python3
"""
sp_thermo.py - audit item C1 for the 30-frame stationary-point package: zero-point and thermal corrections, so that the
barrier can be compared with the experimental activation enthalpy (results 05_qmmm/24_sp_barriers/SP_C1_THERMAL.txt,
which fixes everything this script computes; committed with it, before any thermal value of the package is read).
Runs on hpc1 or on a fetched copy. Python 3.6, standard library; deterministic; reads only, except the per-frame table it
writes when given a TSV path (an existing file is not overwritten).

  sp_thermo.py SD BANDS [TSV] [--f820 TS_OUT R_OUT]
      SD, BANDS  as for spa_package.py (the run folders f<FRAME>_r8_a1; c4_bands.tsv gives the 30 frames)
      TSV        optional: write the per-frame table to this new file
      --f820     optional: frame 820's two frequency outputs (05_qmmm/18c_reduced_region/ts_reduced.out and
                 05_qmmm/18e_reactant_reduced/reactant_freq.out), for the value reported beside the ensemble (C1.5)
  sp_thermo.py selftest
      the eigenvalue routine, the frequency conversion and the thermal formulas against reference values computed
      independently (numpy 2.5.3, 1 December 2026; embedded below), and the statistics selftest of spa_package_stats.py

Which frames, and their B_sp and B_eff, come from spa_package.py's frame() unchanged (SP_AMENDMENT2.txt, SP_AMENDMENT4.txt).

PRIMARY (SP_C1_THERMAL.txt C1.2). For each frequency job that the barrier uses (ts_freq, r_irc_freq and, where B_eff
takes R0, r0_freq) the stored numerical Hessian (freq.hess) is read. ORCA's partial-Hessian analysis displaces only the
active atoms (the 24 substrate atoms of freq.inp's ActiveAtoms) and stores them together with the frozen atoms of its
extension shell, which carry a placeholder diagonal block and no coupling. The substrate's 3N x 3N block is taken,
mass-weighted with the masses in the file, and diagonalised as it is: no projection, because the fixed surroundings
leave the substrate no free translation or rotation. Each real mode contributes the harmonic zero-point energy and
thermal vibrational energy at 298.15 K; the TS's reaction mode (its one counted imaginary mode) is left out. Nothing is
added for translation, rotation or pV: the bound substrate has none of its own, and they would cancel between the TS and
the reactant. dH = H_vib(TS) - H_vib(reactant); dH_sp uses R_IRC, dH_eff the reactant that B_eff uses.
dH#_sp = B_sp + dH_sp is compared with the experimental activation enthalpy (A2.3's statistics; dH#_eff beside it).

BESIDE, NOT CHOSEN (C1.4): S1 ORCA's printed totals ("Total Enthalpy" - "Electronic energy"), which include the
placeholder modes of the frozen atoms and the projected substrate modes; S2 the same block frequencies with the
quasi-RRHO enthalpy of Li, Gomes, Sharada, Bell & Head-Gordon 2015 (nu0 = 100 cm-1, alpha = 4); S3 the harmonic sum over
ORCA's printed frequencies of the modes whose displacement lies at least 1% on the displaced atoms (the only route open
for frame 820, whose Hessians were not kept).
Energies in kcal/mol (Eh x 627.5094740631).
"""
import math, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spa_package as PK
import spa_package_stats as ST

H = PK.H                              # 627.5094740631 kcal/mol per Eh
T = ST.T_REF                          # 298.15 K
R = ST.R_KCAL                         # kcal/mol/K
IMAG_MIN = 20.0                       # cm-1, counted imaginary modes (spa_stage.py IMAG_MIN; SP_PLAN P4, P8)
NU0, ALPHA = 100.0, 4                 # S2 (Li et al. 2015)
SHARE_MIN = 0.01                      # S3: a printed mode belongs to the displaced atoms at >= 1% of its squared amplitude
GEOM_TOL = 1.0e-4                     # A: pairwise distances of the substrate in freq.hess against start.xyz
SYM_TOL = 1.0e-8                      # relative asymmetry allowed in the substrate block
# CODATA 2018 (h, c, k exact; Eh, a0, u recommended values)
H_J, C_CM, KB = 6.62607015e-34, 2.99792458e10, 1.380649e-23
EH_J, A0_M, AMU_KG = 4.3597447222071e-18, 5.29177210903e-11, 1.66053906660e-27
BOHR_A = A0_M * 1e10
HC_K = H_J * C_CM / KB                # cm K
AU2CM = math.sqrt(EH_J / (A0_M ** 2 * AMU_KG)) / (2.0 * math.pi * C_CM)   # cm-1 per sqrt(Eh bohr^-2 u^-1)
B820 = 16.00                          # frame 820, BARRIER_FINAL.md (consistent region), named beside (A2.3)
STATES = (("ts", "ts_freq"), ("r_irc", "r_irc_freq"), ("r0", "r0_freq"))

# ----------------------------------------------------------------------------------------------------- numerics
def jacobi_eigenvalues(A, tol=1e-12, max_sweeps=100):
    """eigenvalues of a real symmetric matrix (list of lists), ascending; cyclic Jacobi rotations"""
    n = len(A); a = [list(map(float, r)) for r in A]
    scale = max(abs(x) for r in a for x in r) or 1.0
    for _ in range(max_sweeps):
        off = sum(a[p][q] ** 2 for p in range(n) for q in range(p + 1, n))
        if math.sqrt(off) <= tol * scale: break
        for p in range(n - 1):
            ap = a[p]
            for q in range(p + 1, n):
                apq = ap[q]
                if abs(apq) <= 1e-300: continue
                aq = a[q]
                theta = (aq[q] - ap[p]) / (2.0 * apq)
                t = (1.0 if theta >= 0 else -1.0) / (abs(theta) + math.sqrt(theta * theta + 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0); s = t * c
                for k in range(n):          # columns p, q
                    ak = a[k]; akp, akq = ak[p], ak[q]
                    ak[p] = c * akp - s * akq; ak[q] = s * akp + c * akq
                for k in range(n):          # rows p, q
                    apk, aqk = ap[k], aq[k]
                    ap[k] = c * apk - s * aqk; aq[k] = s * apk + c * aqk
                ap[q] = aq[p] = 0.0
    else:
        raise RuntimeError("Jacobi did not converge")
    return sorted(a[i][i] for i in range(n))

def wavenumber(ev):
    """eigenvalue of the mass-weighted Hessian (Eh bohr^-2 u^-1) -> cm-1, negative for an imaginary mode"""
    return math.copysign(math.sqrt(abs(ev)) * AU2CM, ev)

def h_vib(nu, T=T):
    """harmonic zero-point energy + thermal vibrational energy (= enthalpy) of one real mode, kcal/mol"""
    th = HC_K * nu
    return R * th * (0.5 + 1.0 / math.expm1(th / T))

def zpe(nu): return 0.5 * R * HC_K * nu

def h_qrrho(nu, T=T):
    """S2: Li et al. 2015's damping of the harmonic energy towards the free-rotor 1/2 RT"""
    w = 1.0 / (1.0 + (NU0 / nu) ** ALPHA)
    return w * h_vib(nu, T) + (1.0 - w) * 0.5 * R * T

# ----------------------------------------------------------------------------------------------------- readers
def _int_list(tokens):
    out = []
    for t in tokens:
        if ":" in t: a, b = t.split(":"); out += list(range(int(a), int(b) + 1))
        else: out.append(int(t))
    return out

def read_active(inp):
    """ActiveAtoms { ... } end of an ORCA input (0-based indices, ranges a:b)"""
    txt = open(inp).read()
    m = re.search(r"ActiveAtoms\s*\{([^}]*)\}", txt)
    if not m: raise ValueError("no ActiveAtoms in %s" % inp)
    return _int_list(m.group(1).split())

def read_xyz(p):
    L = open(p).read().split("\n"); n = int(L[0].split()[0])
    return [(L[2 + k].split()[0], float(L[2 + k].split()[1]), float(L[2 + k].split()[2]), float(L[2 + k].split()[3]))
            for k in range(n)]

def _block_matrix(L, j, nrow, ncol):
    """an ORCA column-blocked matrix starting at line j: header line of column indices, then nrow lines"""
    M = [[0.0] * ncol for _ in range(nrow)]; done = 0
    while done < ncol:
        while not L[j].strip(): j += 1
        cols = [int(c) for c in L[j].split()]; j += 1
        for _ in range(nrow):
            parts = L[j].split(); j += 1
            r = int(parts[0]); vals = parts[1:]
            if len(vals) != len(cols): raise ValueError("matrix row %d: %d values for %d columns" % (r, len(vals), len(cols)))
            for c, v in zip(cols, vals): M[r][c] = float(v)
        done += len(cols)
    return M, j

def read_hess(p):
    L = open(p).read().split("\n"); out = {}; i = 0
    while i < len(L):
        s = L[i].strip()
        if s == "$hessian":
            n = int(L[i + 1].split()[0]); out["H"], i = _block_matrix(L, i + 2, n, n); continue
        if s == "$atoms":
            n = int(L[i + 1].split()[0])
            out["atoms"] = [(L[i + 2 + k].split()[0], float(L[i + 2 + k].split()[1]),
                             tuple(float(x) for x in L[i + 2 + k].split()[2:5])) for k in range(n)]
            i += 2 + n; continue
        i += 1
    if "H" not in out or "atoms" not in out: raise ValueError("no $hessian or $atoms in %s" % p)
    return out

_FREQ = re.compile(r"^\s*(\d+):\s+(-?\d+\.\d+)\s+cm\*\*-1")
def read_out(p):
    """the last partial-Hessian frequency analysis of an ORCA output: displaced atoms (0-based), frequencies, normal
    modes, and the thermochemistry totals (Eh) with the number of modes listed there"""
    L = open(p).read().split("\n")
    last = lambda pat: max([k for k, l in enumerate(L) if pat in l] or [-1])
    out = {"file": p}
    iv, inm, idl = last("VIBRATIONAL FREQUENCIES"), last("NORMAL MODES"), last("List of displaced atoms")
    ith, idone = last("THERMOCHEMISTRY AT"), last("OPTIMIZATION RUN DONE")
    if min(iv, inm, idl, ith) < 0: raise ValueError("no complete partial-Hessian frequency analysis in %s" % p)
    if not (idl < iv < inm < ith): raise ValueError("frequency blocks out of order in %s" % p)
    if idone >= 0 and idl < idone: raise ValueError("%s: the last frequency analysis precedes OPTIMIZATION RUN DONE" % p)
    disp = []; j = idl
    while True:
        tail = L[j].split("...", 1)[1] if j == idl else L[j]
        toks = tail.split()
        if not toks or not all(t.isdigit() for t in toks): break
        disp += [int(t) - 1 for t in toks]; j += 1           # the list is 1-based
    out["displaced"] = disp
    F = []; j = iv + 1
    while j < inm:
        m = _FREQ.match(L[j])
        if m: F.append(float(m.group(2)))
        j += 1
    out["freq"] = F; n3 = len(F)
    j = inm + 1
    while not re.match(r"^\s*\d+(\s+\d+)*\s*$", L[j]): j += 1
    out["modes"], _ = _block_matrix(L, j, n3, n3)
    th = L[ith:]
    def val(label):
        for l in th:
            if l.strip().startswith(label): return float(re.findall(r"-?\d+\.\d+", l.split("...", 1)[-1])[0])
        raise ValueError("%s: no '%s' line" % (p, label))
    out["E_el"], out["H_tot"] = val("Electronic energy"), val("Total Enthalpy")
    n = 0
    for l in th:
        if l.strip().startswith("Electronic energy"): break
        if re.match(r"^\s*freq\.", l): n += 1
    out["n_thermo"] = n               # the modes ORCA's thermochemistry sums over
    return out

# ----------------------------------------------------------------------------------------------------- one job
def substrate_block(d):
    """the checks of SP_C1_THERMAL.txt C1.3 (A-E) on one frequency folder; returns (block frequencies, info) or raises
    ValueError with the reason"""
    hp, ip, xp, op = (os.path.join(d, f) for f in ("freq.hess", "freq.inp", "start.xyz", "freq.out"))
    for f in (hp, ip, xp, op):
        if not os.path.isfile(f): raise ValueError("missing %s" % f)
    hs = read_hess(hp); A = hs["atoms"]; Hm = hs["H"]; n = len(A)
    if len(Hm) != 3 * n: raise ValueError("Hessian dimension %d for %d atoms" % (len(Hm), n))
    blk = lambda a, b: max(abs(Hm[3 * a + i][3 * b + j]) for i in range(3) for j in range(3))
    D = [a for a in range(n) if any(blk(a, b) > 0.0 for b in range(n) if b != a)]
    act = read_active(ip)
    # A: the coupled atoms are freq.inp's active atoms
    if len(D) != len(act): raise ValueError("A: %d coupled atoms in freq.hess, %d active atoms in freq.inp" % (len(D), len(act)))
    X = read_xyz(xp)
    if [A[a][0] for a in D] != [X[g][0] for g in act]: raise ValueError("A: element order of the coupled atoms differs from start.xyz's active atoms")
    P = [[c * BOHR_A for c in A[a][2]] for a in D]; Q = [X[g][1:] for g in act]
    dist = lambda U, i, j: math.sqrt(sum((U[i][k] - U[j][k]) ** 2 for k in range(3)))
    worst = max([abs(dist(P, i, j) - dist(Q, i, j)) for i in range(len(D)) for j in range(i + 1, len(D))] or [0.0])
    if worst > GEOM_TOL: raise ValueError("A: substrate geometry in freq.hess differs from start.xyz by %.1e A" % worst)
    # B: the frozen atoms are uncoupled (already implied by D) and carry c * identity
    for a in range(n):
        if a in D: continue
        Bk = [[Hm[3 * a + i][3 * a + j] for j in range(3)] for i in range(3)]
        if any(Bk[i][j] != 0.0 for i in range(3) for j in range(3) if i != j) or not (Bk[0][0] == Bk[1][1] == Bk[2][2]):
            raise ValueError("B: frozen atom %d's diagonal block is not a multiple of the identity" % a)
    # C: freq.out's displaced list is the same set of atoms
    o = read_out(op)
    if o["displaced"] != D: raise ValueError("C: freq.out's displaced atoms differ from the coupled atoms of freq.hess")
    idx = [3 * a + i for a in D for i in range(3)]
    Bm = [[Hm[r][c] for c in idx] for r in idx]
    big = max(abs(x) for r in Bm for x in r)
    asym = max(abs(Bm[i][j] - Bm[j][i]) for i in range(len(idx)) for j in range(i + 1, len(idx)))
    if asym > SYM_TOL * big: raise ValueError("D: substrate block not symmetric (%.1e relative)" % (asym / big))
    m = [A[a][1] for a in D for _ in range(3)]
    W = [[Bm[i][j] / math.sqrt(m[i] * m[j]) for j in range(len(idx))] for i in range(len(idx))]
    W = [[0.5 * (W[i][j] + W[j][i]) for j in range(len(idx))] for i in range(len(idx))]
    nu = [wavenumber(e) for e in jacobi_eigenvalues(W)]
    return nu, {"n_atoms": n, "n_disp": len(D), "out": o, "frozen_c": sorted(set(Hm[3 * a][3 * a] for a in range(n) if a not in D))}

def s3_modes(o):
    """S3: ORCA's printed frequencies of the modes lying at least 1% on the displaced atoms (zero modes left out)"""
    D = o["displaced"]; M = o["modes"]; F = o["freq"]; n3 = len(F)
    idx = set(3 * a + i for a in D for i in range(3)); keep = []
    for k in range(n3):
        if F[k] == 0.0: continue
        col = [M[r][k] for r in range(n3)]; t = sum(c * c for c in col)
        if t and sum(col[r] ** 2 for r in idx) / t >= SHARE_MIN: keep.append(F[k])
    if len(keep) != 3 * len(D):
        raise ValueError("S3: %d printed modes on the displaced atoms, expected %d" % (len(keep), 3 * len(D)))
    return keep

def sums(nu, want_imag, label):
    """E (C1.3): the counted imaginary modes; returns (H_vib, H_qrrho, ZPE, n real, small negatives left out)"""
    cnt = [v for v in nu if v < 0 and -v >= IMAG_MIN]; small = [v for v in nu if v < 0 and -v < IMAG_MIN]
    if len(cnt) != want_imag:
        raise ValueError("E: %s has %d counted imaginary modes, expected %d" % (label, len(cnt), want_imag))
    real = [v for v in nu if v > 0]
    return (sum(h_vib(v) for v in real), sum(h_qrrho(v) for v in real), sum(zpe(v) for v in real), len(real), small,
            cnt[0] if cnt else None)

def job_c1(d, is_ts):
    """everything C1 takes from one frequency folder; {"ok": False, "why": ...} when a check fails"""
    try:
        nu, info = substrate_block(d)
        hv, hq, z, nreal, small, imag = sums(nu, 1 if is_ts else 0, "the substrate block")
        o = info["out"]
        try:
            s3 = s3_modes(o); h3 = sums(s3, 1 if is_ts else 0, "S3's printed modes")[0]; s3why = ""
        except ValueError as e:
            h3, s3why = None, str(e)
        return {"ok": True, "H": hv, "Hq": hq, "ZPE": z, "n_real": nreal, "small_neg": small, "imag": imag,
                "orca_imag": min(o["freq"]) if is_ts else None, "S1": (o["H_tot"] - o["E_el"]) * H, "S3": h3,
                "s3why": s3why, "n_atoms": info["n_atoms"], "n_thermo": o["n_thermo"],
                "placeholders": o["n_thermo"] - nreal, "frozen_c": info["frozen_c"]}
    except (ValueError, OSError, IndexError, KeyError, ZeroDivisionError, RuntimeError) as e:
        return {"ok": False, "why": "%s: %s: %s" % (os.path.basename(d), type(e).__name__, e) if not isinstance(e, ValueError)
                else "%s: %s" % (os.path.basename(d), e)}

# ----------------------------------------------------------------------------------------------------- one frame
def frame_c1(rd, fr):
    """C1 for one run folder, given spa_package.frame()'s result fr"""
    c = {"state": fr["state"], "B_sp": fr["B_sp"], "B_eff": fr["B_eff"], "jobs": {}, "why": ""}
    if fr["state"] != "complete": c["why"] = "no B_sp (%s)" % fr["state"]; return c
    eff_r = "r0" if (fr["r0_used"] and fr["lower_bound"]) else "r_irc"
    c["eff_reactant"] = eff_r if fr["B_eff"] is not None else None
    need = ["ts", "r_irc"] + (["r0"] if c["eff_reactant"] == "r0" else [])
    for s, f in STATES:
        if s in need: c["jobs"][s] = job_c1(os.path.join(rd, f), s == "ts")
    bad = [c["jobs"][s]["why"] for s in ("ts", "r_irc") if not c["jobs"][s]["ok"]]
    if bad: c["why"] = "; ".join(bad); return c
    t, r = c["jobs"]["ts"], c["jobs"]["r_irc"]
    c["dH_sp"] = t["H"] - r["H"]; c["dZPE_sp"] = t["ZPE"] - r["ZPE"]; c["dHq_sp"] = t["Hq"] - r["Hq"]
    c["dS1_sp"] = t["S1"] - r["S1"]
    c["dS3_sp"] = (t["S3"] - r["S3"]) if (t["S3"] is not None and r["S3"] is not None) else None
    c["Hdag_sp"] = fr["B_sp"] + c["dH_sp"]
    c["placeholders_differ"] = t["placeholders"] != r["placeholders"]
    if c["eff_reactant"] is not None:
        re_ = c["jobs"].get(c["eff_reactant"], r)
        if re_["ok"]:
            c["dH_eff"] = t["H"] - re_["H"]; c["Hdag_eff"] = fr["B_eff"] + c["dH_eff"]
        else:
            c["eff_why"] = re_["why"]
    return c

def f820(ts_out, r_out):
    """frame 820 beside the ensemble (C1.5): S3 and S1 from the two printed outputs"""
    res = {}
    for lab, p, is_ts in (("ts", ts_out, True), ("r", r_out, False)):
        o = read_out(p)
        res[lab] = {"S3": sums(s3_modes(o), 1 if is_ts else 0, "S3's printed modes")[0], "S1": (o["H_tot"] - o["E_el"]) * H,
                    "n_disp": len(o["displaced"]), "n_atoms": len(o["freq"]) // 3, "n_thermo": o["n_thermo"]}
    return res

# ----------------------------------------------------------------------------------------------------- report
def fnum(x, f="%.2f"): return "-" if x is None else f % x

def describe_line(name, vals, ref=None):
    d = ST.describe(vals)
    if d is None or d["n"] < 2:
        print("    %s: n = %d, too few for statistics%s" % (name, 0 if d is None else d["n"],
                                                             "" if not vals else " (%s)" % ", ".join("%.2f" % v for v in vals)))
        return d
    print("    %s: n %d   mean %.2f   sd %.2f   sem %.2f   95%% CI %.2f to %.2f   median %.2f   range %.2f to %.2f" % (
        name, d["n"], d["mean"], d["sd"], d["sem"], d["ci95"][0], d["ci95"][1], d["median"], d["min"], d["max"]))
    if ref is not None:
        print("      against the experimental activation enthalpy %.1f +- %.1f: mean minus experiment %+.2f; the experimental"
              " value lies %s the 95%% CI of the mean" % (ref[0], ref[1], d["mean"] - ref[0],
                                                        "inside" if d["ci95"][0] <= ref[0] <= d["ci95"][1] else "outside"))
    return d

def main(sd, bands_path, tsv=None, f820_paths=None):
    if tsv and os.path.exists(tsv): sys.exit("STOP: %s exists; give a new file name" % tsv)
    B = PK.read_bands(bands_path); frames = sorted(B, key=int)
    md, ci, c1 = {}, {}, {}
    for f in frames:
        rd = os.path.join(sd, "f%s_r%d_a1" % (f, PK.RADIUS))
        md[f] = PK.frame(rd); c1[f] = frame_c1(rd, md[f])
        ci[f] = PK.frame(os.path.join(sd, "f%s_r%d_ci_a1" % (f, PK.RADIUS)))
    # undecided exactly as spa_package.py's main() counts it, so that FINAL here means FINAL there (C1.6)
    open_ = [f for f in frames if md[f]["state"] not in ("complete", "failed")]
    comp = [f for f in frames if md[f]["state"] == "complete"]
    side = ["%s %s" % (f, a) for f in comp for a, b in PK.PAIRS if md[f]["pairs"][a][0] in ("stopped", "not finished")]
    pend = PK.surroundings(frames, md, ci)[2]
    undecided = ["frame %s %s" % (f, md[f]["state"]) for f in open_] + side + \
                ["surroundings check place %s" % F for F in pend] + \
                (["records differ from outputs (spa_package.py's PROBLEM lines)"] if PK.SR.PROBLEMS else [])
    print("=" * 120)
    print("C1 THERMAL CORRECTION (SP_C1_THERMAL.txt): %d frames at %d A, S = md; %.2f K; kcal/mol" % (len(frames), PK.RADIUS, T))
    print("dH = H_vib(TS) - H_vib(reactant) from the substrate block of each freq.hess (harmonic ZPE + thermal, real modes,"
          " the TS reaction mode left out); dH#_sp = B_sp + dH_sp; dH#_eff = B_eff + dH_eff (reactant as B_eff)")
    print("beside, not chosen: S1 ORCA's printed totals; S2 quasi-RRHO enthalpy (nu0 %g cm-1); S3 ORCA's printed substrate modes" % NU0)
    print("  %-6s %-12s %7s %7s %7s %7s %7s %7s %7s %7s %7s %7s %9s %9s" % (
        "frame", "state", "B_sp", "dZPE", "dH_sp", "dH#_sp", "B_eff", "R_eff", "dH#_eff", "S1", "S2", "S3", "imag_blk", "imag_orca"))
    for f in frames:
        x = c1[f]; t = x["jobs"].get("ts", {})
        print("  %-6s %-12s %7s %7s %7s %7s %7s %7s %7s %7s %7s %7s %9s %9s" % (
            f, x["state"], fnum(x["B_sp"]), fnum(x.get("dZPE_sp")), fnum(x.get("dH_sp")), fnum(x.get("Hdag_sp")),
            fnum(x["B_eff"]), x.get("eff_reactant") or "-", fnum(x.get("Hdag_eff")), fnum(x.get("dS1_sp")),
            fnum(x.get("dHq_sp")), fnum(x.get("dS3_sp")), fnum(t.get("imag")), fnum(t.get("orca_imag"))))
    for f in frames:
        x = c1[f]
        if x["why"] and x["state"] == "complete": print("  %s: no C1 value: %s" % (f, x["why"]))
        if x.get("eff_why"): print("  %s: no dH#_eff: %s" % (f, x["eff_why"]))
        for s, j in sorted(x["jobs"].items()):
            if j.get("ok") and j["small_neg"]:
                print("  %s %s: block modes with a negative eigenvalue below %g cm-1 left out: %s" % (
                    f, s, IMAG_MIN, " ".join("%.1f" % v for v in j["small_neg"])))
            if j.get("ok") and j["s3why"]: print("  %s %s: no S3: %s" % (f, s, j["s3why"]))
        if x.get("placeholders_differ"):
            t, r = x["jobs"]["ts"], x["jobs"]["r_irc"]
            print("  %s: S1 counts different numbers of frozen-atom placeholder modes at the TS (%d) and R_IRC (%d)" % (
                f, t["placeholders"], r["placeholders"]))
    have = [f for f in frames if c1[f].get("Hdag_sp") is not None]
    pv = "  (PROVISIONAL)" if undecided else ""
    print("=" * 120)
    print("ENSEMBLE (C1.5; frames with a C1 value)%s" % pv)
    describe_line("dH#_sp = B_sp + dH_sp, primary", [c1[f]["Hdag_sp"] for f in have], PK.DH_EXP)
    describe_line("dH_sp", [c1[f]["dH_sp"] for f in have])
    describe_line("dZPE_sp (part of dH_sp)", [c1[f]["dZPE_sp"] for f in have])
    describe_line("B_sp of the same frames", [c1[f]["B_sp"] for f in have])
    he = [f for f in have if c1[f].get("Hdag_eff") is not None]
    describe_line("dH#_eff = B_eff + dH_eff", [c1[f]["Hdag_eff"] for f in he], PK.DH_EXP)
    miss = [f for f in comp if f not in have]
    print("    complete frames without a C1 value: %s" % (", ".join(miss) or "none"))
    print("  beside, not chosen (C1.4):")
    describe_line("S1 ORCA printed dH", [c1[f]["dS1_sp"] for f in have])
    describe_line("S2 quasi-RRHO dH", [c1[f]["dHq_sp"] for f in have])
    describe_line("S3 printed substrate modes dH", [c1[f]["dS3_sp"] for f in have if c1[f]["dS3_sp"] is not None])
    describe_line("S1 - primary", [c1[f]["dS1_sp"] - c1[f]["dH_sp"] for f in have])
    describe_line("S3 - primary", [c1[f]["dS3_sp"] - c1[f]["dH_sp"] for f in have if c1[f]["dS3_sp"] is not None])
    print("  the free-energy estimators of A2.3 stay on potential energies; C1 adds no entropy (C1.7)")
    if f820_paths:
        print("=" * 120)
        try:
            r = f820(*f820_paths)
            d3, d1 = r["ts"]["S3"] - r["r"]["S3"], r["ts"]["S1"] - r["r"]["S1"]
            print("FRAME 820 (C1.5; beside, not averaged; a different model: %d displaced atoms of %d at the TS, %d of %d at the"
                  " reactant): S3 dH %.2f -> %.2f + dH = %.2f; S1 (ORCA printed) dH %.2f, with %d and %d thermochemistry"
                  " modes at the TS and the reactant" % (r["ts"]["n_disp"], r["ts"]["n_atoms"], r["r"]["n_disp"],
                                                        r["r"]["n_atoms"], d3, B820, B820 + d3, d1, r["ts"]["n_thermo"],
                                                        r["r"]["n_thermo"]))
        except (ValueError, OSError, IndexError, KeyError, ZeroDivisionError, RuntimeError) as e:
            print("FRAME 820 (C1.5): no value: %s: %s" % (type(e).__name__, e))
    print("=" * 120)
    print("RESULT: %s" % ("PROVISIONAL (undecided: %s)" % ", ".join(undecided) if undecided else
                          "FINAL (nothing undecided in the package)"))
    print("PROBLEM: " + "\nPROBLEM: ".join(PK.SR.PROBLEMS) if PK.SR.PROBLEMS else "records against outputs (every run folder): no problem")
    if tsv:
        cols = ["frame", "state", "why", "B_sp", "dZPE_sp", "dH_sp", "Hdag_sp", "B_eff", "eff_reactant", "dH_eff",
                "Hdag_eff", "S1_dH_sp", "S2_dH_sp", "S3_dH_sp", "ts_imag_block", "ts_imag_orca", "ts_n_real",
                "r_irc_n_real", "ts_placeholders", "r_irc_placeholders"]
        with open(tsv, "x") as fh:
            fh.write("# sp_thermo.py %s %s (SP_C1_THERMAL.txt); kcal/mol; %s\n" % (sd, bands_path,
                                                                             "PROVISIONAL" if undecided else "FINAL"))
            fh.write("\t".join(cols) + "\n")
            for f in frames:
                x = c1[f]; t = x["jobs"].get("ts", {}); r = x["jobs"].get("r_irc", {})
                v = [f, x["state"], x["why"].replace("\t", " "), fnum(x["B_sp"], "%.4f"), fnum(x.get("dZPE_sp"), "%.4f"),
                     fnum(x.get("dH_sp"), "%.4f"), fnum(x.get("Hdag_sp"), "%.4f"), fnum(x["B_eff"], "%.4f"),
                     x.get("eff_reactant") or "", fnum(x.get("dH_eff"), "%.4f"), fnum(x.get("Hdag_eff"), "%.4f"),
                     fnum(x.get("dS1_sp"), "%.4f"), fnum(x.get("dHq_sp"), "%.4f"), fnum(x.get("dS3_sp"), "%.4f"),
                     fnum(t.get("imag")), fnum(t.get("orca_imag")), str(t.get("n_real", "")), str(r.get("n_real", "")),
                     str(t.get("placeholders", "")), str(r.get("placeholders", ""))]
                fh.write("\t".join(v) + "\n")
        print("per-frame table written: %s" % tsv)

# ----------------------------------------------------------------------------------------------------- selftest
REF_MATS = {   # symmetric test matrices and their eigenvalues (numpy.linalg.eigvalsh, numpy 2.5.3, 1 Dec 2026)
    "diag3": (lambda: [[2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 0.5]], [-1.0, 0.5, 2.0]),
    "tri3": (lambda: [[2.0, -1.0, 0.0], [-1.0, 2.0, -1.0], [0.0, -1.0, 2.0]],
             [0.585786437626905, 1.9999999999999998, 3.414213562373095]),          # 2 - sqrt 2, 2, 2 + sqrt 2
    "hilbert6": (lambda: [[1.0 / (i + j + 1) for j in range(6)] for i in range(6)],
                 [1.0827994844532908e-07, 1.257075712262841e-05, 0.000615748354182639, 0.016321521319875815,
                  0.24236087057520933, 1.618899858924339]),
    "cos12": (lambda: [[math.cos((i + 1) * (j + 1) * 0.37) + (3.0 * i if i == j else 0.0) for j in range(12)]
                       for i in range(12)],
              [0.3662295382169735, 2.978840244255747, 4.816305791696582, 9.346824919788855, 11.302576128329965,
               15.689918746463187, 18.883789976029924, 21.322460159569676, 24.241498262535824, 27.501380106384776,
               31.264487797956917, 32.478976009806416]),
}
REF = {        # mpmath 1.4.1 at 40 digits, 1 Dec 2026, by a separate route: N_A h c nu (1/2 + 1/(e^x - 1)) / 4184,
               # x = h c nu / (k T), T = 298.15 K, CODATA 2018; S2 with nu0 = 100 cm-1, alpha = 4, and N_A k T / 2 / 4184
    "au2cm:": 5140.4871437158268, "hc_k:": 1.4387768775039338,
    "hvib:5": 0.592513693842124, "zpe:5": 0.0071478588455244389, "hq:5": 0.29624432654042763,
    "hvib:50": 0.59535660523067785, "zpe:50": 0.071478588455244389, "hq:50": 0.31383742370239939,
    "hvib:100": 0.60393833349683957, "zpe:100": 0.14295717691048878, "hq:100": 0.45009040417686078,
    "hvib:312.5": 0.70073005265666165, "zpe:312.5": 0.44674117784527743, "hq:312.5": 0.69653270536916517,
    "hvib:1000": 1.4526906475644994, "zpe:1000": 1.4295717691048878, "hq:1000": 1.4525750143105541,
    "hvib:3200": 4.5746314597265762, "zpe:3200": 4.5746296611356409, "hq:3200": 4.5746273795407769,
}

def selftest(tol=1e-9):
    bad = 0; n = 0
    def chk(name, got, want, rel=tol):
        nonlocal bad, n
        n += 1
        ok = abs(got - want) <= rel * max(1.0, abs(want))
        if not ok: bad += 1; print("FAIL %s: got %.12g, want %.12g" % (name, got, want))
    for k, (mk, ev) in sorted(REF_MATS.items()):
        got = jacobi_eigenvalues(mk())
        for i, (g, w) in enumerate(zip(got, ev)): chk("eig %s[%d]" % (k, i), g, w)
    for k, v in sorted(REF.items()):
        kind, arg = k.split(":", 1)
        if kind == "au2cm": chk(k, AU2CM, v)
        elif kind == "hc_k": chk(k, HC_K, v)
        elif kind == "hvib": chk(k, h_vib(float(arg)), v)
        elif kind == "zpe": chk(k, zpe(float(arg)), v)
        elif kind == "hq": chk(k, h_qrrho(float(arg)), v)
    print("sp_thermo selftest: %d of %d values agree" % (n - bad, n))
    return bad

if __name__ == "__main__":
    a = sys.argv[1:]
    if a == ["selftest"]:
        b = selftest(); b2 = ST.selftest(); sys.exit(1 if (b or b2) else 0)
    f8 = None
    if "--f820" in a:
        k = a.index("--f820"); f8 = a[k + 1:k + 3]; a = a[:k] + a[k + 3:]
        if len(f8) != 2: sys.exit(__doc__)
    if len(a) in (2, 3): main(*(a + [None] * (3 - len(a))), f820_paths=f8)
    else: sys.exit(__doc__)
