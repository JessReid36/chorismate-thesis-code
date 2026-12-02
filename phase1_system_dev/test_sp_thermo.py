#!/usr/bin/env python3
"""
test_sp_thermo.py - checks of sp_thermo.py (results 05_qmmm/24_sp_barriers/SP_C1_THERMAL.txt C1.8) on synthetic ORCA
files, so no package value is read.

  python3 test_sp_thermo.py DIR

DIR holds sp_thermo.py with the committed spa_package.py, spa_report.py and spa_package_stats.py. Each case writes a
synthetic frequency folder (freq.hess, freq.inp, start.xyz, freq.out in ORCA's layouts) whose substrate block is built
from chosen frequencies: the block is M^1/2 Q diag(lambda) Q^T M^1/2 with Q a fixed orthogonal matrix, so the expected
frequencies and sums are known without sp_thermo.py's own eigenvalue routine. The frozen atoms carry ORCA's placeholder
(1e-6 times the identity, no coupling). The frame-level logic and the report run on stand-ins for spa_package.frame().
Every case prints ok or FAIL; exit 0 only if all pass. Python 3.6, standard library.
"""
import importlib.util, io, math, os, random, shutil, sys, tempfile, contextlib

D = os.path.abspath(sys.argv[1]); sys.path.insert(0, D)
spec = importlib.util.spec_from_file_location("sp_thermo", os.path.join(D, "sp_thermo.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
MASS = {"C": 12.011, "H": 1.008, "O": 15.999, "N": 14.007, "S": 32.06}
SUB = ["C", "H", "O", "C", "O"]                       # a 5-atom stand-in for the substrate (15 modes)
NU_R = [55.0, 80.0, 120.0, 210.0, 330.0, 480.0, 640.0, 900.0, 1100.0, 1250.0, 1500.0, 1700.0, 2900.0, 3050.0, 3150.0]
NU_TS = [-380.0] + NU_R[1:]
RESULTS = []

def check(title, cond, detail=""):
    RESULTS.append(bool(cond)); print("%s  %s%s" % ("ok  " if cond else "FAIL", title, "" if cond else "  [" + detail + "]"))

def orth(n, seed=7):
    """a fixed orthogonal matrix: the product of three Householder reflections"""
    rnd = random.Random(seed); Q = [[float(i == j) for j in range(n)] for i in range(n)]
    for _ in range(3):
        v = [rnd.uniform(-1, 1) for _ in range(n)]; vv = sum(x * x for x in v)
        Hh = [[float(i == j) - 2 * v[i] * v[j] / vv for j in range(n)] for i in range(n)]
        Q = [[sum(Q[i][k] * Hh[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    return Q

def block_from(nu, masses):
    n = len(nu); Q = orth(n)
    lam = [math.copysign((v / S.AU2CM) ** 2, v) for v in nu]
    W = [[sum(Q[i][k] * lam[k] * Q[j][k] for k in range(n)) for j in range(n)] for i in range(n)]
    m = [x for x in masses for _ in range(3)]
    return [[W[i][j] * math.sqrt(m[i] * m[j]) for j in range(n)] for i in range(n)]

def write_folder(root, name, nu, couple=False, elem_swap=False, shift=0.0, bad_frozen=False, out_list=None,
                 asym=False, s3_bad=False, drop=None, opt_after=False, small_neg=None, frozen=("N", "H", "S")):
    d = os.path.join(root, name); os.makedirs(d)
    nu = list(nu) if small_neg is None else list(nu[:-1]) + [small_neg]
    # .hess order: frozen[0], frozen[1], the substrate (positions 2-6), frozen[2:]
    atoms = [frozen[0], frozen[1]] + SUB + list(frozen[2:]); n = len(atoms); pos = list(range(2, 2 + len(SUB)))
    rnd = random.Random(3)
    xyz_b = [(rnd.uniform(-8, 8), rnd.uniform(-8, 8), rnd.uniform(-8, 8)) for _ in range(n)]   # bohr, ORCA's frame
    Hm = [[0.0] * (3 * n) for _ in range(3 * n)]
    for a in range(n):
        if a not in pos:
            for i in range(3): Hm[3 * a + i][3 * a + i] = 1e-6
    if bad_frozen: Hm[0][1] = Hm[1][0] = 1e-6
    Bk = block_from(nu, [MASS[e] for e in SUB]); idx = [3 * a + i for a in pos for i in range(3)]
    for i, r in enumerate(idx):
        for j, c in enumerate(idx): Hm[r][c] = Bk[i][j]
    if couple: Hm[0][3 * pos[0]] = Hm[3 * pos[0]][0] = 1e-3
    if asym: Hm[idx[0]][idx[1]] += 1e-4
    with open(os.path.join(d, "freq.hess"), "w") as fh:
        fh.write("\n$orca_hessian_file\n\n$act_atom\n  0\n\n$hessian\n%d\n" % (3 * n))
        for c0 in range(0, 3 * n, 5):
            cols = list(range(c0, min(c0 + 5, 3 * n)))
            fh.write("".join("%19d" % c for c in cols) + "\n")
            for r in range(3 * n): fh.write("%5d   " % r + "".join("%19.10E" % Hm[r][c] for c in cols) + "\n")
        fh.write("\n$atoms\n%d\n" % n)
        for e, (x, y, z) in zip(atoms, xyz_b): fh.write(" %s %12.5f %18.12f %18.12f %18.12f\n" % (e, MASS[e], x, y, z))
        fh.write("\n$end\n")
    # start.xyz: 20 atoms, the substrate at 10-14, rotated about z by 30 degrees and shifted (distances unchanged)
    c, s = math.cos(math.pi / 6), math.sin(math.pi / 6); X = []
    for g in range(20):
        if 10 <= g < 15:
            x, y, z = (v * S.BOHR_A for v in xyz_b[pos[g - 10]])
            X.append((SUB[g - 10], c * x - s * y + 5.0, s * x + c * y - 2.0, z + 1.0))
        else: X.append(("H", 30.0 + g, 0.0, 0.0))
    if elem_swap: X[11] = ("C",) + X[11][1:]
    if shift: X[12] = (X[12][0], X[12][1] + shift, X[12][2], X[12][3])
    with open(os.path.join(d, "start.xyz"), "w") as fh:
        fh.write("20\ncomment\n" + "".join("%s %.10f %.10f %.10f\n" % a for a in X))
    with open(os.path.join(d, "freq.inp"), "w") as fh:
        fh.write("! QMMM NumFreq\n%%qmmm\n  QMAtoms {10:14} end\n  ActiveAtoms {10 11 12 13 14} end\nend\n")
    # freq.out: displaced list (1-based), frequencies, normal modes (unit columns), thermochemistry
    lst = [p + 1 for p in (pos if out_list is None else out_list)]
    F = [0.0] * 6 + sorted(nu) + [1.5 + 0.1 * k for k in range(3 * n - 6 - len(nu))]   # then placeholder-like modes
    # mode k: the 6 zero modes and the placeholder modes on frozen coordinates, the substrate modes on substrate ones
    fro = [3 * a + i for a in range(n) if a not in pos for i in range(3)]
    cols = fro[:6] + idx + fro[6:]
    M = [[0.0] * (3 * n) for _ in range(3 * n)]
    for k, r in enumerate(cols): M[r][k] = 1.0
    if s3_bad:   # one substrate mode printed with 99.5% of its amplitude on a frozen coordinate
        k = 6; M[idx[0]][k] = math.sqrt(0.005); M[fro[0]][k] = math.sqrt(0.995)
    L = ["Total Number of atoms          ... %d" % n, "Number of displaced atoms      ... %d" % len(lst)]
    L.append("List of displaced atoms        ... " + "  ".join(str(v) for v in lst[:3]))
    if len(lst) > 3: L.append("                                   " + "  ".join(str(v) for v in lst[3:]))
    L += ["Central differences            ... used", "", "-----------------------", "VIBRATIONAL FREQUENCIES",
          "-----------------------", "", "Scaling factor for frequencies =  1.000000000  (already applied!)", ""]
    L += ["%6d:   %10.2f cm**-1" % (k, v) for k, v in enumerate(F)]
    L += ["", "------------", "NORMAL MODES", "------------", "", "These modes are ...", ""]
    for c0 in range(0, 3 * n, 6):
        cc = list(range(c0, min(c0 + 6, 3 * n)))
        L.append("          " + "".join("%11d" % k for k in cc))
        for r in range(3 * n): L.append("%7d    " % r + "".join("%11.6f" % M[r][k] for k in cc))
    L += ["", "THERMOCHEMISTRY AT 298.15K", "--------------------------", ""]
    L += [" freq.  %9.2f  E(vib)   ...       0.50 " % v for v in F if v > 0]
    L += ["", "Electronic energy                ...  -100.00000000 Eh",
          "Total Enthalpy                    ...   -99.90000000 Eh", "",
          "the program has created the file freq.bibtex"]
    if opt_after: L.append("                                *** OPTIMIZATION RUN DONE ***")
    with open(os.path.join(d, "freq.out"), "w") as fh: fh.write("\n".join(L) + "\n")
    if drop: os.remove(os.path.join(d, drop))
    return d

def main():
    root = tempfile.mkdtemp()
    try:
        # --- the numerics
        check("selftest of sp_thermo.py (eigenvalues, conversion, formulas)", S.selftest() == 0)
        want_r = sum(S.h_vib(v) for v in NU_R); want_ts = sum(S.h_vib(v) for v in NU_TS if v > 0)
        # --- one job
        j = S.job_c1(write_folder(root, "r_ok", NU_R), False)
        check("reactant: checks pass", j["ok"], j.get("why", ""))
        check("reactant: H_vib equals the sum over the chosen frequencies", j["ok"] and abs(j["H"] - want_r) < 1e-7,
              "%s vs %s" % (j.get("H"), want_r))
        check("reactant: 15 real modes, no imaginary", j["ok"] and j["n_real"] == 15 and j["imag"] is None)
        check("reactant: ZPE equals the sum of h nu / 2", j["ok"] and abs(j["ZPE"] - sum(S.zpe(v) for v in NU_R)) < 1e-7)
        check("reactant: S2 equals the sum of the quasi-RRHO terms",
              j["ok"] and abs(j["Hq"] - sum(S.h_qrrho(v) for v in NU_R)) < 1e-7)
        check("reactant: S3 from the printed frequencies", j["ok"] and abs(j["S3"] - want_r) < 1e-3, str(j.get("S3")))
        check("reactant: S1 = (Total Enthalpy - Electronic energy) x 627.509...",
              j["ok"] and abs(j["S1"] - 0.1 * S.H) < 1e-6, str(j.get("S1")))
        check("reactant: thermochemistry count and placeholders (frozen atoms' modes)",
              j["ok"] and j["n_thermo"] == 3 * 8 - 6 and j["placeholders"] == 3 * 8 - 6 - 15, "%s %s" % (j.get("n_thermo"), j.get("placeholders")))
        t = S.job_c1(write_folder(root, "ts_ok", NU_TS), True)
        check("TS: checks pass, the reaction mode left out", t["ok"] and t["n_real"] == 14, t.get("why", ""))
        check("TS: H_vib over the 14 real modes", t["ok"] and abs(t["H"] - want_ts) < 1e-7)
        check("TS: the block's imaginary mode is the chosen one", t["ok"] and abs(t["imag"] + 380.0) < 1e-6, str(t.get("imag")))
        x = S.job_c1(write_folder(root, "ts_two", [-380.0, -45.0] + NU_R[2:]), True)
        check("TS with two counted imaginary modes: no value (E)", not x["ok"] and "E:" in x["why"] and "2 counted" in x["why"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "r_imag", NU_TS), False)
        check("reactant with a counted imaginary mode: no value (E)", not x["ok"] and "E:" in x["why"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "r_small", NU_R, small_neg=-12.0), False)
        check("reactant with a small negative (-12 cm-1): value, the mode left out and listed",
              x["ok"] and len(x["small_neg"]) == 1 and abs(x["small_neg"][0] + 12.0) < 1e-6 and x["n_real"] == 14, x.get("why", ""))
        x = S.job_c1(write_folder(root, "couple", NU_R, couple=True), False)
        check("a frozen atom coupled to the substrate: no value (A)", not x["ok"] and "A: 6 coupled" in x["why"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "elem", NU_R, elem_swap=True), False)
        check("element order differs from start.xyz: no value (A)", not x["ok"] and "element order" in x["why"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "geom", NU_R, shift=0.01), False)
        check("substrate geometry differs from start.xyz by 0.01 A: no value (A)", not x["ok"] and "geometry" in x["why"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "geom_ok", NU_R, shift=0.00005), False)
        check("a difference of 5e-5 A is within the tolerance", x["ok"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "frozen", NU_R, bad_frozen=True), False)
        check("a frozen atom's block not c x identity: no value (B)", not x["ok"] and "B:" in x["why"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "list", NU_R, out_list=[2, 3, 4, 5, 7]), False)
        check("freq.out's displaced list differs: no value (C)", not x["ok"] and "C:" in x["why"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "asym", NU_R, asym=True), False)
        check("asymmetric substrate block: no value (D)", not x["ok"] and "D:" in x["why"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "nohess", NU_R, drop="freq.hess"), False)
        check("freq.hess missing: no value", not x["ok"] and "missing" in x["why"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "s3bad", NU_R, s3_bad=True), False)
        check("S3's partition not clean: primary kept, S3 none with its reason",
              x["ok"] and x["S3"] is None and "S3:" in x["s3why"], str(x.get("s3why")))
        x = S.job_c1(write_folder(root, "optafter", NU_R, opt_after=True), False)
        check("frequency analysis before OPTIMIZATION RUN DONE: no value", not x["ok"] and "precedes" in x["why"], x.get("why", ""))
        x = S.job_c1(write_folder(root, "fr4", NU_R, frozen=("N", "H", "S", "O")), False)
        check("one more frozen atom: same H_vib, three more placeholders", x["ok"] and abs(x["H"] - want_r) < 1e-7
              and x["placeholders"] == j["placeholders"] + 3, x.get("why", ""))
        # --- one frame (stand-ins for spa_package.frame())
        def rd(name, ts=NU_TS, r=NU_R, r0=None, **kw):
            p = os.path.join(root, name); os.makedirs(p)
            for s, nu in (("ts_freq", ts), ("r_irc_freq", r), ("r0_freq", r0)):
                if nu is not None: os.rename(write_folder(root, name + "_" + s, nu, **kw), os.path.join(p, s))
            return p
        fr = lambda **k: dict({"folder": "x", "why": "", "state": "complete", "B_sp": 14.0, "B_eff": 14.0, "r0_used": True,
                               "lower_bound": False, "pairs": {"p_irc": ("pass", ""), "r0": ("pass", "")}}, **k)
        NU_R0 = [v * 1.01 for v in NU_R]
        c = S.frame_c1(rd("fa", r0=NU_R0), fr())
        check("frame: dH_sp, dH#_sp = B_sp + dH_sp", abs(c["dH_sp"] - (want_ts - want_r)) < 1e-7 and abs(c["Hdag_sp"] - 14.0 - c["dH_sp"]) < 1e-12)
        check("frame: R0 above R_IRC -> B_eff's reactant is R_IRC, dH_eff = dH_sp",
              c["eff_reactant"] == "r_irc" and abs(c["dH_eff"] - c["dH_sp"]) < 1e-12 and "r0" not in c["jobs"])
        c = S.frame_c1(rd("fb", r0=NU_R0), fr(B_eff=13.0, lower_bound=True))
        want_r0 = sum(S.h_vib(v) for v in NU_R0)
        check("frame: R0 below R_IRC -> dH_eff from r0_freq", c["eff_reactant"] == "r0" and abs(c["dH_eff"] - (want_ts - want_r0)) < 1e-7
              and abs(c["Hdag_eff"] - 13.0 - c["dH_eff"]) < 1e-12)
        c = S.frame_c1(rd("fc"), fr(B_eff=None, r0_used=None, lower_bound=None))
        check("frame: R0 not decided -> no dH#_eff, dH#_sp given", c["eff_reactant"] is None and "Hdag_eff" not in c and c["Hdag_sp"] is not None)
        c = S.frame_c1(rd("fd"), fr(state="failed", B_sp=None, B_eff=None))
        check("frame not complete: no C1, no job read", c["why"].startswith("no B_sp") and not c["jobs"])
        c = S.frame_c1(rd("fe", ts=[-380.0, -45.0] + NU_R[2:]), fr())
        check("frame whose TS fails E: no dH#_sp, reason kept", "Hdag_sp" not in c and "E:" in c["why"], c["why"])
        c = S.frame_c1(rd("ff", r0=[-50.0] + NU_R[1:]), fr(B_eff=13.0, lower_bound=True))
        check("frame whose R0 frequencies fail E: dH#_sp kept, no dH#_eff with its reason",
              c.get("Hdag_sp") is not None and "Hdag_eff" not in c and "E:" in c.get("eff_why", ""), str(c.get("eff_why")))
        # --- the report, end to end, on stand-ins
        sd = os.path.join(root, "sd"); os.makedirs(sd)
        frames = ["20000", "42436", "44388", "59999"] + [str(30000 + k) for k in range(26)]
        with open(os.path.join(root, "bands.tsv"), "w") as fh:
            fh.write("frame\tbarrier_image0\tbarrier_klow\n" + "".join("%s\t13.0\t15.0\n" % f for f in frames))
        states = {}
        for k, f in enumerate(frames):
            p = os.path.join(sd, "f%s_r8_a1" % f); os.makedirs(p)
            for s, nu in (("ts_freq", NU_TS), ("r_irc_freq", [v * (1 + 0.002 * k) for v in NU_R])):
                os.rename(write_folder(root, "e%s_%s" % (f, s), nu), os.path.join(p, s))
            states[p] = fr(B_sp=12.0 + 0.1 * k, B_eff=12.0 + 0.1 * k)
        for f in ("20000", "44388", "59999"):     # the surroundings check's S = ci runs, complete
            states[os.path.join(sd, "f%s_r8_ci_a1" % f)] = fr(B_sp=12.5, B_eff=12.5)
        absent = {"folder": "-", "state": "absent", "why": "run folder not present", "B_sp": None, "B_eff": None,
                  "r0_used": None, "lower_bound": None, "pairs": {}}
        S.PK.frame = lambda p: dict(states[p]) if p in states else dict(absent)
        def run(tsv=None):
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf): S.main(sd, os.path.join(root, "bands.tsv"), tsv)
            return buf.getvalue()
        out = run(os.path.join(root, "t.tsv"))
        check("report: FINAL when nothing is undecided", "RESULT: FINAL" in out)
        check("report: the primary ensemble line with n 30 and the experimental comparison",
              "dH#_sp = B_sp + dH_sp, primary: n 30" in out and "against the experimental activation enthalpy 12.7 +- 0.4" in out)
        tl = open(os.path.join(root, "t.tsv")).read().split("\n")
        check("report: TSV written, 30 rows plus comment and header", len([l for l in tl if l]) == 32 and tl[0].endswith("FINAL"))
        try:
            with contextlib.redirect_stdout(io.StringIO()): S.main(sd, os.path.join(root, "bands.tsv"), os.path.join(root, "t.tsv"))
            check("report: an existing TSV is not overwritten", False)
        except SystemExit as e:
            check("report: an existing TSV is not overwritten", "exists" in str(e))
        keep = states[os.path.join(sd, "f30003_r8_a1")]
        states[os.path.join(sd, "f30003_r8_a1")] = fr(state="not finished", B_sp=None, B_eff=None)
        out = run()
        check("report: PROVISIONAL while a frame is not finished, n 29", "RESULT: PROVISIONAL" in out and "primary: n 29" in out
              and "(PROVISIONAL)" in out)
        states[os.path.join(sd, "f30003_r8_a1")] = keep
        states[os.path.join(sd, "f44388_r8_ci_a1")] = fr(state="not finished", B_sp=None, B_eff=None)
        out = run()
        check("report: PROVISIONAL while a surroundings-check run is not finished (as spa_package.py)",
              "RESULT: PROVISIONAL" in out and "surroundings check place 44388" in out and "primary: n 30" in out)
        states[os.path.join(sd, "f44388_r8_ci_a1")] = fr(B_sp=12.5, B_eff=12.5)
        states[os.path.join(sd, "f30005_r8_a1")] = fr(B_sp=12.5, B_eff=12.5, pairs={"p_irc": ("not finished", "w"), "r0": ("pass", "")})
        out = run()
        check("report: PROVISIONAL while a complete frame's P_IRC pair is not finished (as spa_package.py)",
              "RESULT: PROVISIONAL" in out and "30005 p_irc" in out)
        # --- frame 820's route: the last frequency analysis of an OptTS output
        a = write_folder(root, "f8ts", NU_TS); b = write_folder(root, "f8r", NU_R)
        txt = open(os.path.join(a, "freq.out")).read()
        first = txt.replace("-380.00", "-999.00")      # a starting-Hessian analysis before the optimisation, then the final one
        with open(os.path.join(a, "freq.out"), "w") as fh:
            fh.write(first + "\n                                *** OPTIMIZATION RUN DONE ***\n" + txt)
        r = S.f820(os.path.join(a, "freq.out"), os.path.join(b, "freq.out"))
        check("frame 820: the last analysis is used, S3 dH over printed substrate modes",
              abs((r["ts"]["S3"] - r["r"]["S3"]) - (want_ts - want_r)) < 1e-3 and r["ts"]["n_disp"] == 5, str(r))
    finally:
        shutil.rmtree(root)
    print("%d of %d checks pass" % (sum(RESULTS), len(RESULTS)))
    return 0 if all(RESULTS) else 1

if __name__ == "__main__":
    sys.exit(main())
