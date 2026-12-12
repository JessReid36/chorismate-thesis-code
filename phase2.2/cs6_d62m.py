#!/usr/bin/env python3
"""cs6_d62m.py - reads the folder d62m/ of STAGE 6, DIAGNOSTIC 62: AMENDMENT 1's remedy (A1.4) at the reactant end of
S_n03_k1's held chain, which round 3, part 2b, read NOT A MINIMUM by A1.1. By STAGE6_DIAGNOSTIC62_20261130.txt (section 4
and R62.4 to R62.9), its AMENDMENT 1 (A1.1, A1.4, A1.5) and AMENDMENT 2 (A2.1, A2.4, A2.5), and
STAGE6_DIAGNOSTIC62_NOTE10_20261211.txt (section 5) for what is read. It adds no reading of its own; where the text
leaves a way of forming a number open, the way taken is said in the result.

   python3 cs6_d62m.py --res <results repo> --code <code repo> --prereg <the text> --amend1 <AMENDMENT 1>
                       --amend2 <AMENDMENT 2> --note <NOTE 10> --result <file> --tsv <file>

It is part 2b's committed reader (cs6_d62k.py) with the reactant end exchanged: the routines that read a structure by
section 4, count a frequency job by A1.1 and form R62.6 to R62.9 are that reader's, text for text.
   THE FIRST END  d62k/H_n03_rirc and its frequencies, read again from the committed outputs.
   THE REMEDY     A1.4, a and b: Hp_n03_rirc and Hm_n03_rirc, each by section 4's (a) to (e) as a reactant end of this
                  chain, its frequencies by A1.1, and beside them how far each lies from the first end and what its
                  energies are less the first end's.
   THE CHOICE     A1.4, c: one of the two is a minimum: that one. Both: the one with the lower dianion single point at
                  def2-SVPD; within 0.01 kcal/mol, p. Neither: A2.1's four conditions are printed as they come out; if
                  any fails, NOT RESOLVED and no B.
   R62.4 to R62.9 with the minimum chosen as S_n03_k1's R_IRC, as part 2b formed them for a complete chain: the TS,
                  the path, B, the three lowerings with their legs, f2, the fraction left, the two checks, 2a's
                  prediction beside what was measured, Loss in its three readings, the load on the anchors.
Printed for every optimisation: the thresholds ORCA printed and any item of its last table that reads NO (A2.4); the
shell as the full term and with ORCA's switch, beside ORCA's own (MM) energies (A2.5). Beside P7's form: the word A2.1 c
gives the control's Ht_R0. What cannot be formed is said in capitals and nothing is put in its place.

GATES (a gate that fails writes nothing): the text, the two amendments, NOTE 9 and NOTE 10 by sha256; every program
used committed and unmodified; every input of d62m is what the committed cs6_d62m_prepare.py forms from the committed
files, and its in-job program is the code repository's cs6_d62_stage4.py; part 2b's result and its table are the
committed ones, by sha256, and the result reads S_n03_k1's R_IRC NOT A MINIMUM with A1.4's remedy to follow; every
output of d62k is the collected one (OUTPUTS.sha256, by sha256); and every gate of part 2b's reader, on d62k and on
d62m alike: d62k's inputs, the control at TightOpt and its barrier formed again, 2a's result and table, round 1's first
result, the Hessian routine against ORCA's own list, every echo, every link, the single-point folders, no anchor and
no sphere moved, ORCA's fixed atoms 4, 15 and 23 alone, each Hessian file the one the in-job program recorded, and this
reader's counts those the in-job program recorded. The in-job program's words decide nothing here.
Helpers are loaded from the committed cs6_d62a.py, cs6_d62b.py, cs6_d56.py, cs6_relaxed.py and the programs they use.
Needs numpy."""
import argparse, csv, importlib.util, os, re, subprocess, sys, textwrap

PIN_PREREG = "c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a"
PIN_AMEND1 = "726fdcea9469236950bf7e1d85aeaf08f0bf3aa9ee68ab15b2cc9eccf3951684"
PIN_AMEND2 = "5e111fbce304f77e981acf9ca32a3c330e858c1e9d5e71c348706f22a7b786f0"
PIN_NOTE = "fbc48e2ae7f2c400f6417e35a4a0dca096dd0668a7e41ea2df96c73cbd9c982b"
PIN_NOTE9 = "4b8dc79945675e38c3459d54b04fd64eaf79377b5f24007037bd3cc3425ecca6"
PIN_2B = "f3bd2bd81aebb806ba8e6d648611182b39ecc9f921b5bb76f51c0928a7f60de3"
PIN_2B_TSV = "43d07ea068c62f8a3a602bb67b29396f5375edecd4c1da7be1152c1cbf527ae1"
PIN_SRC_OUT = "72179567f05124424f1fd331223c522315f8827d60579be3466e53fb0fcc518a"
PIN_R1A = "f5d91c4992a1b70884054afb5e2cd3d574ba5579a56474f6886cdc3dc7703c57"
PIN_2A = "7e0dd3cfeaf29c963a5a0834694375ef82b88ff382b0445b12d9616da16383bf"
PIN_2A_TSV = "20525e09e9b1cdd56a5880bce1448727033129d792db24a3f41d1c11fbec9b46"
S6REL = "phase2.2/cs_stage6"
DIR, DG, DR = "d62k", "d62g", "d62r"
DM = "d62m"
TAG = "n03"
PRE = "STAGE6_DIAGNOSTIC62_20261130.txt"
AMEND1 = "STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt"
AMEND2 = "STAGE6_DIAGNOSTIC62_AMENDMENT2_20261209.txt"
NOTE = "STAGE6_DIAGNOSTIC62_NOTE10_20261211.txt"
NOTE9 = "STAGE6_DIAGNOSTIC62_NOTE9_20261209.txt"
R2B = "STAGE6_DIAGNOSTIC62_ROUND3_2B_RESULT_20261211.txt"
SAYS = "S_n03_k1: R62.4 PASSED; R62.5 R_IRC NOT A MINIMUM, A1.4's remedy follows; no B."
R1A = "STAGE6_DIAGNOSTIC62_ROUND1A_RESULT_20261202.txt"
R2A = "STAGE6_DIAGNOSTIC62_ROUND3_2A_RESULT_20261211.txt"
USES = ("cs6_d62m.py", "cs6_d62m_prepare.py", "cs6_d62_prepare3.py", "cs6_d62_stage4.py", "cs6_d62b.py", "cs6_d62a.py", "cs6_d62_prepare.py",
        "cs6_d40.py", "cs6_d33b.py", "cs6_d56.py", "cs6_d53.py", "cs6_audit.py", "wp4_analyse.py", "cs5_grid.py",
        "cs6_relaxed.py", "cs6_analyse.py")
LJ_PRMS = "05_qmmm/13_bridge/complex_solvated.ORCAFF.prms"
HESS_REF = "relax/S6-C/TS_opt2"
HESS_TOL = 0.10                       # cm-1, as round 1's reader
NSUB = 24
BOHR = 0.529177210903
R_BRK_MAX, R_FRM_MIN = 1.80, 2.40     # A, P5's distances
INTEGRITY, COLLAPSE = 0.15, 1.2       # A (section 4, d; STAGE6_CRITERIA)
MOVE_TOL = 1e-6                       # A
PLACE_TOL = 1e-4                      # A
B_TOL = 5e-5                          # kcal/mol
CHECK_TOL = 0.01                      # kcal/mol: R62.6's two checks
CLOSE = 0.01                          # kcal/mol (A1.4, c; A2.1 a, 4)
LIMIT = 50.0                          # cm-1 (A2.1 a)
SAME_PLACE = 0.01                     # A (A2.1 a, 3)
CANDS = (("p", "Hp_n03_rirc", "Hp_n03_rircfreq"), ("m", "Hm_n03_rirc", "Hm_n03_rircfreq"))
SWITCH = (10.0, 12.0)                 # A: ORCA's force switching of the Lennard-Jones term (A2.5)
TIGHT = (("TolE", 1.0e-6), ("TolMAXG", 1.0e-4), ("TolRMSG", 3.0e-5), ("TolMAXD", 1.0e-3), ("TolRMSD", 6.0e-4))   # ORCA's TightOpt
BRK, FRM = (7, 8), (0, 12)
DIH = (7, 8, 17, 19)
# the held control's structures (A1.5), with the step of its frequencies where it has one
CONTROL = {"ts": ("d62t", "Ht_ts", "Ht_tsfreq"), "reactant": ("d62h", "Hm_rirc", "Hm_rircfreq"), "product": ("d62t", "Ht_pirc", None)}
CTL_R0 = ("d62t", "Ht_R0")
KINDWORD = {"ts": "TS", "reactant": "R_IRC", "product": "P_IRC"}
W = 100
LOOK = """A LOOK, DISCLOSED. When this reader was written, on 11 December 2026, the two jobs of d62m had just begun
(20:23), and Claude had seen of them only Jessica's status printout of that minute: both running, one optimisation
cycle begun in each. No energy, no geometry and no frequency of d62m had been seen. Claude had read part 2b's
committed result and, outside any reader, had formed and seen E(TS) less E(H_n03_rirc) and R62.6's second check on that
structure, which is not a minimum (NOTE 10, section 7, has the numbers; they are not readings). The reader was tested in
Claude's sandbox on stand-ins: the first end's own committed outputs put in the folders of the two re-optimisations
by the committed job scripts and the committed in-job program. So the stand-in result showed again the first end's
numbers that NOTE 10 discloses, and with them P7's form for S_n03_k1 (-4.7438 and -4.8053 kcal/mol), which is formed
from the committed TS and round 2's committed R0 and does not depend on the reactant end; part 2b's reader printed
that form only where it formed a B. No number of d62m was seen. Every reading was fixed before, in the text, its
amendments and NOTE 10."""


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def tol_values(t):
    """ORCA's convergence tolerances as it printed them: name -> value"""
    k = t.find("Convergence Tolerances:")
    out = {}
    if k >= 0:
        for l in t[k:].split("\n")[1:8]:
            m = re.match(r"^.*?\s+(Tol\w+)\s+\.+\s+(\S+)", l)
            if m:
                try:
                    out[m.group(1)] = float(m.group(2))
                except ValueError:
                    pass
    return out


def is_tight(tol):
    return all(n in tol and abs(tol[n] - v) <= 1e-12 for n, v in TIGHT)


def last_convergence(t):
    """the last table of geometry convergence: item -> (value, tolerance, converged)"""
    k = t.rfind("|Geometry convergence|")
    if k < 0:
        return {}
    T = {}
    for l in t[k:].split("\n")[3:9]:
        m = re.match(r"^\s+(Energy change|RMS gradient|MAX gradient|RMS step|MAX step)\s+(-?\d\.\d+)\s+(\d\.\d+)\s+(\w+)", l)
        if m:
            T[m.group(1)] = (float(m.group(2)), float(m.group(3)), m.group(4))
    return T


def engrad_file(p):
    """ORCA's gradient file: (gradient in Eh/bohr, one triple for each atom; places in A, one triple for each atom);
    None if it cannot be read"""
    try:
        L = [l.strip() for l in open(p).read().split("\n") if l.strip() and not l.strip().startswith("#")]
        n = int(L[0])
        g = [float(x) for x in L[2:2 + 3 * n]]
        rows = [l.split() for l in L[2 + 3 * n:2 + 4 * n]]
        if len(g) != 3 * n or len(rows) != n or any(len(r) != 4 for r in rows):
            return None
        return [tuple(g[3 * i:3 * i + 3]) for i in range(n)], [tuple(float(v) * BOHR for v in r[1:4]) for r in rows]
    except (OSError, ValueError, IndexError):
        return None


def main():
    ap = argparse.ArgumentParser()
    for x in ("res", "code", "prereg", "amend1", "amend2", "note", "result", "tsv"):
        ap.add_argument("--" + x, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D = os.path.join(S6, DIR)
    DMP = os.path.join(S6, DM)
    P2 = os.path.join(a.code, "phase2.2")

    # ---- gate: the programs
    for f in USES:
        q = subprocess.run(["git", "-C", a.code, "diff", "--quiet", "HEAD", "--", "phase2.2/" + f])
        r = subprocess.run(["git", "-C", a.code, "cat-file", "-e", "HEAD:phase2.2/" + f], stderr=subprocess.DEVNULL)
        if q.returncode or r.returncode:
            print("THE READER STOPPED AT A GATE: %s is not committed, or differs from its committed version.\nNothing was written." % f)
            sys.exit(1)
    a1 = load(os.path.join(P2, "cs6_d62a.py"), "a1")
    b = load(os.path.join(P2, "cs6_d62b.py"), "b")
    stop, rd, sha, dist = a1.stop, a1.rd, a1.sha, a1.dist
    for path, pin, name in ((a.prereg, PIN_PREREG, PRE), (a.amend1, PIN_AMEND1, AMEND1), (a.amend2, PIN_AMEND2, AMEND2), (a.note, PIN_NOTE, NOTE)):
        if not os.path.isfile(path) or sha(path) != pin:
            stop("the file given is not the committed %s." % name)
    try:
        import numpy as np
    except ImportError:
        stop("numpy is not installed; this reader needs it.")
    prep, prep3, d40, d33b, d56, r53, audit, w4, grid, relaxed = (load(os.path.join(P2, f), n) for f, n in (
        ("cs6_d62_prepare.py", "prep"), ("cs6_d62_prepare3.py", "prep3"), ("cs6_d40.py", "d40"), ("cs6_d33b.py", "d33b"),
        ("cs6_d56.py", "d56"), ("cs6_d53.py", "r53"), ("cs6_audit.py", "audit"), ("wp4_analyse.py", "w4"), ("cs5_grid.py", "grid"),
        ("cs6_relaxed.py", "relaxed")))
    mprep = load(os.path.join(P2, "cs6_d62m_prepare.py"), "mprep")
    M = dict(d40=d40, d33b=d33b, r53=r53, audit=audit)
    H2K = d56.H2K
    T4 = (audit.D_LW, audit.R_DIP, audit.GAP_ABS, audit.R_GAP)
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL) for t in tracked if t)
    for f, pin in ((PRE, None), (AMEND1, None), (AMEND2, None), (NOTE, None), (NOTE9, PIN_NOTE9), (R1A, PIN_R1A), (R2A, PIN_2A), (DG + ".tsv", PIN_2A_TSV),
                   (R2B, PIN_2B), (DIR + ".tsv", PIN_2B_TSV), (DIR + "/OUTPUTS.sha256", PIN_SRC_OUT)):
        if f not in tracked:
            stop("%s is not committed in the results repository." % f)
        if pin and sha(os.path.join(S6, f)) != pin:
            stop("%s is not the committed file this reader was written on." % f)
    if len([t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_ROUND3_2A_RESULT_\d{8}\.txt$", t)]) != 1:
        stop("2a is not committed with exactly one result. By R62.7 its prediction is committed before any chain is read.")
    if len([t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_ROUND3_2B_RESULT_\d{8}\.txt$", t)]) != 1:
        stop("part 2b is not committed with exactly one result. The remedy is read after it.")
    if " ".join(rd(os.path.join(S6, R2B)).split()).count(SAYS) != 1:
        stop("%s does not read S_n03_k1's R_IRC NOT A MINIMUM with A1.4's remedy to follow." % R2B)

    # ---- gate: d62k's inputs and its in-job program
    try:
        F = prep3.build(S6)
    except (AssertionError, OSError) as e:
        stop("the committed cs6_d62_prepare3.py does not form d62k/ from the committed files: %s" % e)
    F = dict((p[len(DIR) + 1:], t) for p, t in F.items() if p.startswith(DIR + "/"))
    for p in sorted(F):
        if DIR + "/" + p not in tracked or rd(os.path.join(D, p)) != F[p]:
            stop("d62k/%s is not committed, or is not the file the committed prepare program forms from the committed files." % p)
    if a1.cmp_bytes(os.path.join(P2, prep3.STAGE4), os.path.join(D, prep3.STAGE4)) is False:
        stop("d62k/%s is not the in-job program of the code repository." % prep3.STAGE4)
    designs = [(tag, name) for tag, name in prep3.DESIGNS if tag == TAG]
    MOVING, ANCHORS = list(prep.MOVING), list(prep.ANCHORS)
    if len(designs) != 1:
        stop("the committed prepare program of round 3 does not name the design %s." % TAG)

    # ---- gate: d62m's inputs and its in-job program; every output of d62k is the collected one
    try:
        FM = mprep.build(S6)
    except (AssertionError, OSError) as e:
        stop("the committed cs6_d62m_prepare.py does not form d62m/ from the committed files: %s" % e)
    for p in sorted(FM):
        if DM + "/" + p not in tracked or rd(os.path.join(DMP, p)) != FM[p]:
            stop("d62m/%s is not committed, or is not the file the committed prepare program forms from the committed files." % p)
    if a1.cmp_bytes(os.path.join(P2, mprep.STAGE4), os.path.join(DMP, mprep.STAGE4)) is False:
        stop("d62m/%s is not the in-job program of the code repository." % mprep.STAGE4)
    for l in rd(os.path.join(D, "OUTPUTS.sha256")).split("\n"):
        if l.strip():
            h, p = l.split()[0], l.split()[1]
            if DIR + "/" + p not in tracked or sha(os.path.join(D, p)) != h:
                stop("d62k/%s is not committed, or is not the collected output (OUTPUTS.sha256)." % p)

    # ---- gate: the control at TightOpt, in its own committed words, and its barrier formed again
    seconds = sorted(t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_AMENDMENT1_CONTROL_RESULT_\d{8}\.txt$", t))
    if len(seconds) != 1:
        stop("the control at TightOpt is not committed with exactly one result. By A1.5 round 3 stands on it.")
    flat = " ".join(rd(os.path.join(S6, seconds[0])).split())
    if "T1 and T2 on Ht_ts: THE TS HOLDS" not in flat:
        stop("%s does not say that the control's TS holds; by A1.5 round 3 is then not formed." % seconds[0])
    m = re.search(r"B\(control, held\) = E\(Ht_ts\) - E\(Hm_rirc\), from the dianion single points on the last geometries: (-?\d+\.\d+) kcal/mol at def2-SVPD and (-?\d+\.\d+) kcal/mol at def2-TZVPD", flat)
    if not m:
        stop("%s cannot be read for B(control, held)." % seconds[0])
    B_said = {"sv": float(m.group(1)), "tz": float(m.group(2))}

    def plain(folder):
        r = d40.read(folder, "plain", 118, d33b)
        r["status"] = "measured" if r.get("exists") and r.get("E") is not None else ("NOT RUN" if not r.get("exists") else "NOT MEASURED")
        return r

    def shifted(Xh, X):
        """a Hessian file's places against a geometry: ORCA writes them shifted as a whole"""
        s = np.array(Xh[:NSUB]) * BOHR - np.array(X[:NSUB])
        return float(np.abs(s - s.mean(axis=0)).max())

    C = {}
    for kind, (folder, step, freq) in CONTROL.items():
        base = os.path.join(S6, folder)
        for rel in ["%s/%s/job.xyz" % (folder, step), "%s/%s/job.engrad" % (folder, step), "%s/%s/sp_sv_di/job.out" % (folder, step), "%s/%s/sp_tz_di/job.out" % (folder, step)] + (["%s/%s/job.hess" % (folder, freq)] if freq else []):
            if rel not in tracked:
                stop("%s is not committed." % rel)
        _, X, _ = a1.xyz_file(os.path.join(base, step, "job.xyz"))
        eg = engrad_file(os.path.join(base, step, "job.engrad"))
        if eg is None or len(eg[0]) < NSUB or max(dist(eg[1][i], X[i]) for i in range(NSUB)) > PLACE_TOL:
            stop("%s/%s/job.engrad is not the gradient at the control's last geometry." % (folder, step))
        C[kind] = dict(folder=folder, step=step, X=X[:NSUB], G=eg[0][:NSUB], E=dict((lv, plain(os.path.join(base, step, "sp_%s_di" % lv))) for lv in ("sv", "tz")))
        if any(C[kind]["E"][lv]["status"] != "measured" for lv in ("sv", "tz")):
            stop("a committed single point of the control at %s/%s is not measured." % (folder, step))
        if freq:
            hf = b.hess_file(np, os.path.join(base, freq, "job.hess"))
            if hf is None or len(hf[1]) != NSUB or shifted(hf[2], X) > PLACE_TOL:
                stop("%s/%s holds no readable Hessian file of 24 atoms at the last geometry of %s." % (folder, freq, step))
            wn = b.block_wavenumbers(np, hf[0], hf[1], MOVING)
            if int((wn < 0).sum()) != (1 if kind == "ts" else 0):
                stop("the counted list of %s/%s is not what AMENDMENT 1 has the control." % (folder, freq))
            C[kind]["wn"] = wn
    B_ctl = {}
    for lv in ("sv", "tz"):
        B_ctl[lv] = (C["ts"]["E"][lv]["E"] - C["reactant"]["E"][lv]["E"]) * H2K
        if abs(B_ctl[lv] - B_said[lv]) > B_TOL:
            stop("B(control, held) formed here, %.4f kcal/mol, is not the committed %.4f." % (B_ctl[lv], B_said[lv]))

    # ---- gate: the Hessian routine on the committed control Hessian of relax/S6-C
    ref = b.hess_file(np, os.path.join(S6, HESS_REF, "job.hess"))
    lst = b.orca_list(rd(os.path.join(S6, HESS_REF, "job.out"))) if os.path.isfile(os.path.join(S6, HESS_REF, "job.out")) else None
    if ref is None or not lst:
        stop("the committed %s holds no Hessian file and printed list to test the Hessian routine on." % HESS_REF)
    mine, theirs = b.projected_wavenumbers(np, ref[0], ref[1], ref[2]), np.sort(np.array([v for v in lst if v != 0.0]))
    if len(mine) != len(theirs) or float(np.abs(mine - theirs).max()) > HESS_TOL:
        stop("the Hessian routine does not reproduce the list ORCA printed for %s (limit %.2f cm-1)." % (HESS_REF, HESS_TOL))
    hess_err = float(np.abs(mine - theirs).max())

    # ---- gate: 2a's committed table, and R62.2's values from round 1's first result
    two = {}
    for r in csv.DictReader(open(os.path.join(S6, DG + ".tsv")), delimiter="\t"):
        two[r["run"]] = r

    def num_in(text, label):
        mm = re.search(re.escape(label) + r" ([-+]?\d+\.\d+)", text)
        return float(mm.group(1)) if mm else None

    A2 = {}
    for tag, name in designs:
        A2[name] = {}
        for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
            low, pre = two.get("%s ddE(control's) %s" % (name, lvn)), two.get("%s prediction %s" % (name, lvn))
            d = {}
            if low:
                d.update(ddc=num_in(low["note"], "ddE(control's)"), ddf=num_in(low["note"], "ddE(frame)"), f1=num_in(low["note"], "f1"),
                         ts_leg=num_in(low["note"], "TS leg"), r_leg=num_in(low["note"], "R_IRC leg"),
                         words=(re.search(r"four legs ([^;]+); detachment (.+)$", low["note"]).groups() if re.search(r"four legs ([^;]+); detachment (.+)$", low["note"]) else None))
            if pre:
                d.update(pred=num_in(pre["note"], "predicted ddE(relaxed)"), pf2=num_in(pre["note"], "predicted f2"))
            A2[name][lv] = d
        for x, key in (("ts", "ts"), ("rirc", "reactant")):
            so = two.get("G_%s_%s dE" % (tag, x))
            if so:
                mm = re.search(r"dE ([-+]\d+\.\d+) kcal/mol; RMS displacement (\d+\.\d+) A; largest (\d+\.\d+) A \((\w+)\)", so["note"])
                if mm:
                    A2[name][key] = (float(mm.group(1)), float(mm.group(2)), float(mm.group(3)), mm.group(4))
    r1a = rd(os.path.join(S6, R1A))
    k = r1a.find("held at C4, C15, O23:")
    held_frozen = {}
    if k >= 0:
        for tag, name in designs:
            mm = re.search(r"^\s+%s\s+(-?\d+\.\d{4})\s+(-?\d+\.\d{4})\s" % re.escape(name), r1a[k:k + 600], re.M)
            if mm:
                held_frozen[name] = float(mm.group(1))
    if len(held_frozen) != len(designs):
        stop("%s cannot be read for R62.2's values under the hold at C4, C15, O23." % R1A)
    pre_t = rd(a.prereg)
    k = pre_t.find("15. THE TWO LEGS OF D56's FROZEN LOWERINGS")
    frame_legs = {}
    if k >= 0:
        for tag, name in designs:
            mm = re.search(r"^\s+%s\s+([-+]\d+\.\d{3})\s+([-+]\d+\.\d{3})\s+([-+]\d+\.\d{3})\s+([-+]\d+\.\d{3})\s*$" % re.escape(name), pre_t[k:k + 900], re.M)
            if mm:
                frame_legs[name] = (float(mm.group(4)), float(mm.group(3)))      # with the shell: (TS, reactant)
    if len(frame_legs) != len(designs):
        stop("the text's item 15 cannot be read for the two legs of D56's frozen lowerings.")

    # ---- gate: echoes, links, single-point folders, the hold
    ST = [dict(zip(("step", "arm", "kind", "src", "sp", "job", "tag"), l.split("\t"))) for l in F["STEPS.tsv"].split("\n")[1:] if l]
    STM = [dict(zip(("step", "arm", "kind", "src", "sp", "job", "tag"), l.split("\t"))) for l in FM["STEPS.tsv"].split("\n")[1:] if l]
    MSTEPS = set(s["step"] for s in STM)
    if MSTEPS != set(n for x, a_, b_ in CANDS for n in (a_, b_)) or MSTEPS & set(s["step"] for s in ST):
        stop("the steps of d62m are not the two re-optimisations and their frequencies.")
    for p in ("charges/%s.pc" % TAG,) + tuple("sp_templates/%s.inp" % x for x in ("q_sv_di", "q_sv_mo", "sv_ctl", "q_tz_di", "q_tz_mo", "tz_ctl")):
        if FM[p] != F[p]:
            stop("d62m/%s is not d62k's." % p)
    ST = ST + STM
    forms = (("sv_di", "di", "q_sv_di"), ("sv_mo", "mo", "q_sv_mo"), ("sv_ctl", "ctl", "sv_ctl"), ("tz_di", "di", "q_tz_di"), ("tz_mo", "mo", "q_tz_mo"), ("tz_ctl", "ctl", "tz_ctl"))
    j = lambda s, f: os.path.join(DMP if s in MSTEPS else D, s, f)
    has = lambda s: os.path.isfile(j(s, "job.out"))
    text = {s["step"]: (rd(j(s["step"], "job.out")) if has(s["step"]) else None) for s in ST}

    def same(p, q, what):
        if not os.path.isfile(p) or not os.path.isfile(q) or a1.cmp_bytes(p, q) is False:
            stop("a link: %s." % what)

    def p5(X):
        br, fo = dist(X[BRK[0]], X[BRK[1]]), dist(X[FRM[0]], X[FRM[1]])
        return br, fo, ("reactant" if br <= R_BRK_MAX and fo >= R_FRM_MIN else "product" if fo <= R_BRK_MAX and br >= R_FRM_MIN else "neither")

    def stood(p, q):
        """the largest move of an anchor or a sphere between two files of a step"""
        _, X, _ = a1.xyz_file(p)
        _, Y, _ = a1.xyz_file(q)
        if len(X) != len(Y) or len(X) <= NSUB:
            return None
        return max(dist(X[i], Y[i]) for i in ANCHORS + list(range(NSUB, len(X))))

    ends = {}
    for s in ST:
        n = s["step"]
        if s["arm"] != "held":
            stop("%s is not a step of the held arm; this reader reads held chains." % n)
        if a1.echo_ok(os.path.dirname(j(n, "job.out"))) is False:
            stop("%s/job.out does not echo the committed job.inp beside it." % n)
        for form, kd, tmpl in forms:
            d = j(n, "sp_" + form)
            if not os.path.isdir(d):
                continue
            if not os.path.isfile(os.path.join(d, "job.inp")) or rd(os.path.join(d, "job.inp")) != F["sp_templates/%s.inp" % tmpl]:
                stop("%s/sp_%s/job.inp is not the committed sp_templates/%s.inp." % (n, form, tmpl))
            want = None
            if os.path.isfile(j(n, "job.xyz")):
                want = "%d\n%s: the 24 atoms of its last geometry (job.xyz), lines as ORCA wrote them\n" % (NSUB, n) + "".join("%s\n" % l for l in rd(j(n, "job.xyz")).split("\n")[2:2 + NSUB])
            if want is None or not os.path.isfile(os.path.join(d, "substrate.xyz")) or rd(os.path.join(d, "substrate.xyz")) != want:
                stop("%s/sp_%s/substrate.xyz is not the 24 atoms of %s/job.xyz." % (n, form, n))
            pcp = os.path.join(d, "pc.pc")
            if kd != "ctl" and (not os.path.isfile(pcp) or rd(pcp) != F["charges/%s.pc" % s["tag"]]):
                stop("%s/sp_%s/pc.pc is not D56's committed charge file of that design." % (n, form))
            if kd == "ctl" and os.path.exists(pcp):
                stop("%s/sp_%s holds a charge file; it is the run without charges." % (n, form))
            if a1.echo_ok(d) is False:
                stop("%s/sp_%s/job.out does not echo its job.inp." % (n, form))
        if not has(n):
            continue
        base, _, end = s["src"].partition(":")
        if s["kind"] == "freq":
            same(j(n, "start.xyz"), j(base, "job.xyz"), "%s/start.xyz is not %s/job.xyz" % (n, base))
        elif s["kind"] == "irc":
            same(j(n, "start.xyz"), j(base, "start.xyz"), "%s/start.xyz is not %s/start.xyz" % (n, base))
            same(j(n, "freq.hess"), j(base, "job.hess"), "%s/freq.hess is not %s/job.hess" % (n, base))
            e = {}
            for kk in ("F", "B"):
                p = j(n, "job_IRC_%s.xyz" % kk)
                if os.path.isfile(p):
                    e[kk] = p5(a1.xyz_file(p)[1]) + (p,)
                    mv = stood(p, j(n, "start.xyz"))
                    if mv is None or mv > MOVE_TOL:
                        stop("%s: an anchor or a sphere moved along the IRC (end %s: %s A; limit 1e-6)." % (n, kk, "unreadable" if mv is None else "%.1e" % mv))
            side, how = {}, None
            if len(e) == 2:
                kinds = sorted(v[2] for v in e.values())
                if kinds == ["product", "reactant"]:
                    side, how = dict((v[2][0], kk) for kk, v in e.items()), "P5's distances"
                elif e["F"][0] != e["B"][0]:
                    shorter = min(e, key=lambda kk: e[kk][0])
                    other = "B" if shorter == "F" else "F"
                    if e[shorter][1] > e[other][1]:
                        side, how = {"r": shorter, "p": other}, "the shorter O7-C8 and the longer C0-C12; P5's distances are not reached at both ends"
            ends[n] = (e, side, how)
            rec = b.record(j(n, ""))
            for x in ("r", "p"):
                if os.path.isfile(j(n, "%s_start.xyz" % x)):
                    if x not in side:
                        stop("%s/%s_start.xyz exists, but this reader cannot tell the IRC's ends apart." % (n, x))
                    same(j(n, "%s_start.xyz" % x), e[side[x]][3], "%s/%s_start.xyz is not the end job_IRC_%s.xyz" % (n, x, side[x]))
                if "%s_from" % x in rec and rec["%s_from" % x] != ("job_IRC_%s.xyz" % side.get(x, "?")):
                    stop("%s: the in-job program took %s as the %s's side; this reader takes job_IRC_%s.xyz." % (n, rec["%s_from" % x], "reactant" if x == "r" else "product", side.get(x, "?")))
        elif s["kind"] == "min" and s["src"] == "-":
            if rd(j(n, "start.xyz")) != FM["%s/start.xyz" % n]:
                stop("%s/start.xyz is not the committed start." % n)
        elif s["kind"] == "min":
            same(j(n, "start.xyz"), j(base, "%s_start.xyz" % end.lower()), "%s/start.xyz is not %s/%s_start.xyz" % (n, base, end.lower()))
        if s["kind"] in ("ts", "min"):
            fa = b.fixed_atoms(text[n])
            if fa != ANCHORS and (n not in MSTEPS or "GEOMETRY OPTIMIZATION CYCLE" in text[n]):
                stop("%s: ORCA's fixed atoms in the optimiser are %s, not 4, 15 and 23 alone." % (n, "not named" if fa is None else " ".join(str(y) for y in fa)))
            if os.path.isfile(j(n, "job.xyz")):
                mv = stood(j(n, "job.xyz"), j(n, "start.xyz"))
                if mv is None or mv > MOVE_TOL:
                    stop("%s: an anchor or a sphere is not where it started (%s A; limit 1e-6)." % (n, "unreadable" if mv is None else "%.1e" % mv))

    # ---- readings
    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    rows = []
    els, XR, _ = a1.xyz_file(os.path.join(S6, "frame_42436", "reactant_qm.xyz"))
    if [e[0] for e in els] != [n[0] for n in w4.NAMES]:
        stop("the frame's atoms are not in wp4_analyse.py's order.")
    nm = lambda i: els[i][0] + str(i)
    bonds = [bd for bd in w4.BONDS if tuple(sorted(bd)) not in (tuple(sorted(BRK)), tuple(sorted(FRM)))]
    eps, rmin = grid.load_lj(os.path.join(a.res, LJ_PRMS))
    shell = lambda Q, X: float(grid.lj_energy(np.array(Q), np.array(X), eps, rmin).sum())      # kcal/mol, the full term

    def shell_switched(Q, X):
        """the same term with ORCA's force switching between 10 and 12 A (A2.5)"""
        ron, roff = SWITCH
        Rij = 0.5 * (2 * grid.SPHERE_RSTAR + rmin)
        eij = np.sqrt(grid.SPHERE_EPS * eps)
        e = 0.0
        for q in Q:
            for kk in range(NSUB):
                r = dist(q, X[kk])
                Aa, Bc = eij[kk] * Rij[kk] ** 12, 2.0 * eij[kk] * Rij[kk] ** 6
                if r <= ron:
                    e += Aa * (r ** -12 - (ron * roff) ** -6) - Bc * (r ** -6 - (ron * roff) ** -3)
                elif r < roff:
                    e += Aa * roff ** 6 / (roff ** 6 - ron ** 6) * (r ** -6 - roff ** -6) ** 2 - Bc * roff ** 3 / (roff ** 3 - ron ** 3) * (r ** -3 - roff ** -3) ** 2
        return float(e)

    def points(n, name):
        """the six single points on the last geometry of step n: level -> (dianion with charges, monoanion with charges, dianion without)"""
        o = {}
        for lv in ("sv", "tz"):
            o[lv] = tuple(d56.read_run(M, j(n, "sp_%s_%s" % (lv, f)), f) for f in ("di", "mo", "ctl"))
            for f, r in zip(("di", "mo", "ctl"), o[lv]):
                rows.append(dict(run="%s/sp_%s_%s" % (n, lv, f), design=name, kind="single point", status=r["status"], E_Eh="" if r.get("E") is None else "%.10f" % r["E"],
                                 stability_last=(r.get("stab") or {}).get("last") or "", note="; ".join(r.get("why") or [])))
        return o

    def count(n):
        """a frequency step by A1.1: every imaginary value of the 63 by 63 block of the moving atoms"""
        t = text[n]
        if t is None:
            return dict(ok=False, why="NOT RUN: no output")
        if "ORCA TERMINATED NORMALLY" not in t:
            return dict(ok=False, why="ORCA did not end normally")
        own = b.orca_list(t)
        hf = b.hess_file(np, j(n, "job.hess"))
        if hf is None or len(hf[1]) != NSUB:
            return dict(ok=False, why="no readable Hessian file of 24 atoms")
        _, X, _ = a1.xyz_file(j(n, "start.xyz"))
        w = b.block_wavenumbers(np, hf[0], hf[1], MOVING)
        c = dict(ok=True, n=len(w), imag=[float(v) for v in w if v < 0], own_imag=None if own is None else sorted(v for v in own if v < 0), off=shifted(hf[2], X),
                 rows_a=float(np.abs(hf[0][[3 * q + cc for q in ANCHORS for cc in range(3)], :]).max()), lowest_real=min([float(v) for v in w if v > 0] or [0.0]),
                 central=bool(re.search(r"^Central differences\s+\.\.\.\s+used", t, re.M)), nd=b.num(r"^Number of displacements\s+\.\.\.\s+(\d+)", t))
        r = b.record(j(n, ""))
        if "hess_sha256" in r and r["hess_sha256"] != sha(j(n, "job.hess")):
            stop("%s: job.hess is not the file the in-job program recorded." % n)
        if "imaginary_counted" in r:
            theirs = [float(v) for v in r["imaginary_counted"].split()] if r["imaginary_counted"] != "none" else []
            if len(theirs) != len(c["imag"]) or any(abs(v - y) > 0.011 for v, y in zip(sorted(theirs), sorted(c["imag"]))):
                stop("%s: this reader counts %s and the in-job program recorded %s. One of the two is wrong; nothing is written until it is understood." % (
                    n, " ".join("%.2f" % v for v in c["imag"]) or "none", r["imaginary_counted"]))
        return c

    def said(n, name, c, want):
        rows.append(dict(run=n, design=name, kind="frequencies", status="counted" if c["ok"] else c["why"], counted_imaginary=" ".join("%.2f" % v for v in c.get("imag", [])) or ("none" if c["ok"] else "")))
        if not c["ok"]:
            return ["   the count is not made: %s." % c["why"]], False
        return [P("counted on the 63 by 63 block of the moving atoms, masses from the Hessian file, nothing projected out: %d values. Imaginary values, every one counted (A1.1): %s. ORCA's own printed list for this held run, shown and not counted: %s. The anchors' rows of the Hessian file hold nothing above %.1e. The lowest real value %.2f cm-1. Central differences %s; displacements %s (the text: 126). For the eye: the file's places of the 24 atoms are the step's geometry moved as a whole to %.1e A%s." % (
            c["n"], " ".join("%.2f" % v for v in c["imag"]) or "none", "no list printed" if c["own_imag"] is None else (" ".join("%.2f" % v for v in c["own_imag"]) or "no imaginary value"),
            c["rows_a"], c["lowest_real"], "used" if c["central"] else "NOT said to be used", c["nd"], c["off"],
            "" if c["off"] <= PLACE_TOL else ", WHICH IS MORE THAN THE 1e-4 A THE CONTROL'S FILES KEEP; the count is made on the file as A1.1 has it, and this is said, not judged"), 3)], len(c["imag"]) == want

    def structure(n, kind, name, pc, pts, legs4, legs5, state):
        """section 4 on the optimised structure of step n; kind is ts, reactant or product. legs4 and legs5 are D56's
        readings over R_IRC and the TS together where both exist (state names this structure in them), else None."""
        d, t, c, Q = j(n, ""), text[n], C[kind], [p for q, p in pc]
        if t is None:
            rows.append(dict(run=n, design=name, kind=kind, status="NOT RUN"))
            return "NOT RUN", ["   NOT RUN: no output."], {}
        out, word, why, facts = [], None, [], {}
        cyc, normal, conv = t.count("GEOMETRY OPTIMIZATION CYCLE"), "ORCA TERMINATED NORMALLY" in t, "THE OPTIMIZATION HAS CONVERGED" in t
        have = os.path.isfile(j(n, "job.xyz"))
        E = re.findall(r"^FINAL SINGLE POINT ENERGY \(QM/MM\)\s+(-?\d+\.\d+)", t, re.M)
        MM = re.findall(r"^FINAL SINGLE POINT ENERGY \(MM\)\s+(-?\d+\.\d+)", t, re.M)
        if not (cyc >= 1 and conv and normal and have):
            word = "NOT CONVERGED"
            why.append("%d cycle(s) begun; ORCA's word CONVERGED %s; normal end %s; job.xyz %s" % (cyc, "printed" if conv else "not printed", "yes" if normal else "no", "there" if have else "missing"))
        out.append(P("(a) ran and converged: %d cycle(s) begun; \"THE OPTIMIZATION HAS CONVERGED\" %s; ORCA ended %s." % (cyc, "printed" if conv else "NOT printed", "normally" if normal else "NOT normally"), 3))
        tol, lc = tol_values(t), last_convergence(t)
        saddle = kind != "ts" or bool(re.search(r"^Following TS mode number", t, re.M))
        if word is None and not is_tight(tol):
            word = "NOT AT TIGHTOPT"
        if word is None and not saddle:
            word = "NOT A SEARCH FOR A SADDLE"
        no = ["%s %.2e (tolerance %.2e)" % (key, v[0], v[1]) for key, v in lc.items() if v[2] == "NO"]
        out.append(P("the thresholds ORCA printed: %s. TightOpt's (A1.2): %s.%s Items of its last table that read NO (A2.4): %s." % (
            ", ".join("%s %.1e" % (kk, tol[kk]) for kk, _ in TIGHT if kk in tol) or "not printed", "yes" if is_tight(tol) else "NO",
            "" if kind != "ts" else " ORCA printed that it followed a TS mode: %s." % ("yes" if saddle else "NO"),
            "its last table was not read" if not lc else ("; ".join(no) + "; in NOTE 7's words the setting is \"converged by ORCA's own rule with TightOpt's thresholds, not all five thresholds met\"") if no else "none"), 3))
        cart = "coordsys cartesian" in rd(j(n, "job.inp")) and "The optimization will be done in Cartesian displacement coordinates" in t
        dof = b.num(r"^The number of degrees of freedom\s+\.\.\.\.\s+(\d+)", t)
        fa = b.fixed_atoms(t)
        second = fa == ANCHORS and dof == 72
        if word is None and not (cart or second):
            word = "NOT AT REST"
        out.append(P("(b) coordinates complete, the ways of the text: moved in Cartesians: %s; ORCA's fixed atoms 4, 15, 23 with 72 degrees of freedom: %s. A design carries charges, so one of these two must hold: %s." % (
            "yes" if cart else "no", "yes" if second else "no", "it does" if (cart or second) else "NEITHER DOES"), 3))
        if have:
            _, X1, _ = a1.xyz_file(j(n, "job.xyz"))
            _, X0, _ = a1.xyz_file(j(n, "start.xyz"))
            Xs, X0s, XC = X1[:NSUB], X0[:NSUB], c["X"]
            br, fo, k5 = p5(Xs)
            if kind == "ts":
                out.append(P("(c) is not asked of a TS (R62.4). Its distances: O7-C8 %.3f A, C0-C12 %.3f A; the control's TS has %.3f and %.3f." % (br, fo, dist(XC[BRK[0]], XC[BRK[1]]), dist(XC[FRM[0]], XC[FRM[1]])), 3))
            else:
                if word is None and k5 != kind:
                    word = "REACTED" if kind == "reactant" else "NOT A PRODUCT"
                out.append(P("(c) it is a %s by P5's distances: O7-C8 %.3f A, C0-C12 %.3f A (%s): %s." % (
                    kind, br, fo, "at most 1.80 and at least 2.40" if kind == "reactant" else "at least 2.40 and at most 1.80", "yes" if k5 == kind else "NO"), 3))
            near = min((dist(p, Xs[kk]), nm(kk), q) for q, p in pc for kk in range(NSUB))
            worst, dmax = bonds[0], 0.0
            for i, q in bonds:
                ch = dist(Xs[i], Xs[q]) - dist(XC[i], XC[q])
                if abs(ch) > abs(dmax):
                    dmax, worst = ch, (i, q)
            if word is None and near[0] < COLLAPSE:
                word = "COLLAPSED"
            if word is None and abs(dmax) > INTEGRITY:
                word = "BROKEN"
            out.append(P("(d) no collapse and one molecule: the nearest sphere stands %.3f A from an atom (%s; its charge %+.2f e; limit 1.2): %s. The bond that changed most against the control's %s is %s-%s, by %+.3f A (limit 0.15): %s." % (
                near[0], near[1], near[2], "COLLAPSED" if near[0] < COLLAPSE else "no collapse", c["step"], nm(worst[0]), nm(worst[1]), dmax, "BROKEN" if abs(dmax) > INTEGRITY else "whole"), 3))
            facts.update(X=Xs, br=br, fo=fo, near=near, dbond=dmax, sh=shell(Q, Xs), sw=shell_switched(Q, Xs), mm=float(MM[-1]) * H2K if MM else None)
        else:
            out.append(P("(c), (d): not read, there is no last geometry.", 3))
        # (e) the legs at both levels, against the run without charges at the same geometry
        atoms = [(els[i][0],) + tuple(facts["X"][i]) for i in range(NSUB)] if have else None
        legs_ok, lines = True, []
        for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
            di, mo, c0 = pts[lv]
            if legs4 is not None:
                z = legs4[lv][1][state]
                v, wd = legs5[lv][1][state]
            else:
                z = r53.legs(di, c0, atoms, pc, T4) if atoms is not None and c0["status"] == "measured" and di["status"] in ("measured", "DID NOT CONVERGE") else dict(r53.NOZ)
                v, wd = d56.fifth_leg({"R": di, "TS": di}, {"R": mo, "TS": mo})[1]["R"]
            ok = di["status"] == "measured" and c0["status"] == "measured" and not z["flags"] and wd == "BOUND"
            legs_ok = legs_ok and ok
            lines.append("%s: the dianion with the charges %s, the monoanion with them %s, the dianion without them %s. Flags of the four legs: %s%s.%s Detachment energy %s, the monoanion's last analysis %s: %s" % (
                lvn, di["status"], mo["status"], c0["status"], "; ".join(z["flags"]) or "none", ("; withheld: " + "; ".join(z["held"])) if z["held"] else "",
                "" if z["rise"] is None else " Loewdin rise %+.4f e, dipole %s of the run without charges, gap %s." % (z["rise"], "not formed" if z["ratio"] is None else "%.2f" % z["ratio"], "withheld" if not z["gap_read"] else "%.4f eV" % z["gap"]),
                "not formed" if v is None else "%+.4f eV" % v, (mo.get("stab") or {}).get("last") or "not read", wd))
            if di["status"] == "measured":
                facts["di_" + lv] = di["E"]
            if c0["status"] == "measured":
                facts["c0_" + lv] = c0["E"]
        if word is None and not legs_ok:
            word = "MOVED AND NOT TRUSTED"
        out.append(P("(e) the legs%s: " % (" (read with %s, as D56 reads R and TS)" % ("its R_IRC" if kind == "ts" else "its TS") if legs4 is not None else " (read by this structure alone)") + "; ".join(lines) + ".", 3))
        word = word or "PASSED"
        out.append(P("SECTION 4, WORD: %s%s" % (word, (" (" + "; ".join(why) + ")") if why else ""), 3))
        if have:
            c0x, c1x = w4.centroid([list(p) for p in X0s]), w4.centroid([list(p) for p in Xs])
            ang, rmsd = w4.superpose([list(p) for p in X0s], [list(p) for p in Xs])
            far = max((dist(Xs[i], X0s[i]), i) for i in range(NSUB))
            near0 = min((dist(p, X0s[kk]), nm(kk)) for q, p in pc for kk in range(NSUB))
            out.append(P("printed whatever the word, from its start: the atom that moved most moved %.4f A (%s); the centroid moved %.4f A; rotation %.2f degrees; internal RMSD %.4f A; C0-C12 %.3f A (start %.3f, the control's %.3f); O7-C8 %.3f A (start %.3f, the control's %.3f); the dihedral O7-C8-C17-O19 %+.1f degrees (start %+.1f, the control's %+.1f); the nearest sphere at the start stood %.3f A from an atom (%s)." % (
                far[0], nm(far[1]), dist(c0x, c1x), ang, rmsd, fo, dist(X0s[FRM[0]], X0s[FRM[1]]), dist(XC[FRM[0]], XC[FRM[1]]), br, dist(X0s[BRK[0]], X0s[BRK[1]]), dist(XC[BRK[0]], XC[BRK[1]]),
                a1.dihedral(*[Xs[i] for i in DIH]), a1.dihedral(*[X0s[i] for i in DIH]), a1.dihedral(*[XC[i] for i in DIH]), near0[0], near0[1]), 3))
            dd = [dist(Xs[i], XC[i]) for i in MOVING]
            rms, big = (sum(x * x for x in dd) / len(dd)) ** 0.5, max(zip(dd, MOVING))
            facts.update(rms=rms, big=big)
            out.append(P("against the control's %s (%s/%s), in the frame the three anchors share: the 21 moving atoms differ by %.4f A (RMS) and by %.4f A at most (%s). They are what the charges did to the shape (the text, section 4)." % (KINDWORD[kind], c["folder"], c["step"], rms, big[0], nm(big[1])), 3))
            eg = engrad_file(j(n, "job.engrad"))
            where = {}
            if eg is not None:
                for kk in range(NSUB):
                    hit = [q for q in range(len(eg[1])) if dist(eg[1][q], Xs[kk]) <= PLACE_TOL]
                    if len(hit) == 1:
                        where[kk] = hit[0]
            if eg is not None and len(where) == NSUB:
                G = [eg[0][where[kk]] for kk in range(NSUB)]
                nf, nt = a1.net(Xs, G, MOVING, [e[0] for e in els])
                out.append(P("ORCA's last gradient (job.engrad; it holds %d atoms, the 24 found by their places) on the 21 moving atoms: net force %.3f kcal/mol/A, net torque about their centre of mass %.3f kcal/mol, largest Cartesian component %.2e Eh/bohr. Beside them the committed cases of section 4 (b): at rest 0.005 to 0.217 kcal/mol/A; not at rest 13.056, 14.391 and 72.959." % (
                    len(eg[0]), nf, nt, max(abs(x) for i in MOVING for x in G[i])), 3))
                facts["load"] = a1.anchors_load(np, Xs, G, ANCHORS)
            else:
                out.append(P("ORCA's last gradient: job.engrad is not there, or the 24 atoms are not found in it by their places; the net force, the torque and the load on the anchors are not formed for this structure.", 3))
            out.append(P("the shell at its last geometry (the Lennard-Jones energy of the spheres with the 24 atoms): %+.4f kcal/mol as the full term, which the energies below carry (A2.5); %+.4f with ORCA's switch between 10 and 12 A; ORCA's own last (MM) energy %s." % (
                facts["sh"], facts["sw"], "not read" if facts["mm"] is None else "%+.4f kcal/mol, which also holds what does not change between structures of one design" % facts["mm"]), 3))
        rec = b.record(d)
        if rec:
            out.append(P("the job's own check of this step (it decides nothing here): %s%s." % (rec.get("status", "?"), (": " + rec["reason"]) if rec.get("reason") else ""), 3))
            for key, mine_v in (("xyz_sha256", sha(j(n, "job.xyz")) if have else None), ("cycles", str(cyc))):
                if key in rec and mine_v is not None and rec[key] != mine_v:
                    stop("%s: the in-job program recorded %s=%s and this reader finds %s." % (n, key, rec[key], mine_v))
        rows.append(dict(run=n, design=name, kind=kind, status=word, cycles=cyc, E_Eh=E[-1] if E else "", note="; ".join(why)))
        return word, out, facts

    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - DIAGNOSTIC 62 - NOTE 10 - RESULT",
         "AMENDMENT 1's remedy at the reactant end of S_n03_k1's held chain: the two re-optimisations, the choice, and what follows", "=" * W, "",
         P("Read by cs6_d62m.py under %s (section 4, R62.4 to R62.9), %s (A1.1, A1.4, A1.5), %s (A2.1, A2.4, A2.5) and %s (section 5), after part 2b was committed (%s)." % (PRE, AMEND1, AMEND2, NOTE, R2B)),
         "   results repository at %s" % head[:12]]
    for f in ("cs6_d62m.py", "cs6_d62m_prepare.py", "cs6_d62_stage4.py", "cs6_d62b.py", "cs6_d62a.py", "cs6_d56.py", "cs6_relaxed.py"):
        L.append("   %-22s sha256 %s" % (f, sha(os.path.join(P2, f))))
    L += ["", P("THE GATES, as they held: the text, the two amendments, NOTE 9 and NOTE 10 are the committed ones; the sixteen programs this reader uses are the committed ones; every input of d62m is the file the committed cs6_d62m_prepare.py forms from the committed files, and its in-job program is the code repository's; part 2b's result and its table are the committed ones, and the result reads \"S_n03_k1: R62.4 PASSED; R62.5 R_IRC NOT A MINIMUM, A1.4's remedy follows; no B.\"; every output of d62k is the collected one (its OUTPUTS.sha256); every input of d62k is the file the committed prepare program forms from the committed files, and its in-job program is the code repository's; %s says \"T1 and T2 on Ht_ts: THE TS HOLDS\"; B(control, held) formed here from the committed single points is %.4f kcal/mol at def2-SVPD and %.4f at def2-TZVPD, the committed numbers; 2a's result and its table are the committed ones; %s is the committed result (R62.2's values); the Hessian routine reproduces ORCA's list for %s to %.3f cm-1 (limit %.2f); every output echoes the input beside it; every link of a chain is byte for byte, and each re-optimisation starts from its committed start; each single-point folder holds the committed input, the 24 atoms of its optimisation's last geometry and, where it carries charges, D56's charge file; no anchor and no sphere moved, at the end of an optimisation or at an end of an IRC; ORCA's fixed atoms are 4, 15 and 23 alone; each Hessian file is the one the in-job program recorded; this reader's counts and its sides of each IRC are what the in-job program recorded." % (
        seconds[0], B_ctl["sv"], B_ctl["tz"], R1A, HESS_REF, hess_err, HESS_TOL)), "",
        P("THE CONTROL A DESIGN IS SET BESIDE (A1.5): the TS is d62t/Ht_ts, R_IRC is d62h/Hm_rirc, the product end is d62t/Ht_pirc. A design's chain and the control's differ in the spheres and their charges, and in nothing else (NOTE 9, section 2 c)."), "",
        P("WHAT IS READ FROM WHERE: S_n03_k1's TS, its frequencies, its IRC and its product end are part 2b's, d62k's committed outputs, read again here by the same routines; the two re-optimisations of the reactant end and their frequencies are d62m's."), "",
        P("HOW THE TEXT IS READ HERE. The text's own, repeated for the reader: a design's energy at a structure is its dianion with the charges and the shell (R62.6, the legs), the shell being the full Lennard-Jones term of the spheres with the 24 atoms (A2.5); section 4 (d) compares bonds with \"the control's structure of the same arm and kind\", which A1.5 names; section 4 (e) is read over a chain's R_IRC and TS together, as D56 reads R and TS; the choice between the two re-optimisations is A1.4 c's. SIX WAYS ARE CLAUDE'S, where the text leaves the way open; each is named so that a reader can undo it. (1) A re-optimisation is \"a minimum\" for A1.4 c when section 4's word for it is PASSED and its counted list holds no imaginary value, as NOTE 7's reader read the control's two; a re-optimisation that did not run or did not converge, or that passed section 4 and has no counted frequencies, is not read, and no choice is made until both are read. (2) A1.4 c's \"the lower dianion single point at def2-SVPD\" is read on the dianion single point with the charges, as ORCA gives it, without the shell; the same with the shell is printed beside, and the result says so in capitals if the two orders differ. (3) Section 4 (e) of a re-optimisation is read with the chain's TS; that of the TS with the minimum chosen, and with the first end, as part 2b read it, where none is chosen; that of the product end on that structure alone. (4) STAGE6_CRITERIA's (ii) GEOMETRY is read at R_IRC and the TS: no sphere within 1.2 A, no bond changed by more than 0.15 A against the control's, and exactly one imaginary value at the TS. (5) In R62.8, ddE(frozen) is ddE(frame). (6) Where neither re-optimisation is a minimum, A2.1's four conditions are printed as they come out and decide by A2.1 b; this reader forms no B by A2.1, and stops unwritten if all four hold, which NOTE 10 (section 5) shows the committed numbers exclude for this chain."), "",
        P("R62.7's PREDICTION, as 2a committed it: at the control's R_IRC the second-order estimate moves atoms by 28 to 65 A and is not a displacement of this molecule; nearly all of it comes from the three softest modes of the control's R_IRC. It is outside the range of second order, the failure the text's LIMITS name (\"a soft turning is where it fails first\"). It is set beside what was measured below, as R62.7 asks, and nothing is read from the comparison."), "",
        P("THE TEXT'S WORDS ON THE HELD ARM (section 2): \"TOWARD A LOWER BARRIER than a substrate that is free, and than any softer hold. Three fixed atoms are a hold of unlimited stiffness; a scaffold gives.\" By R62.13 nothing here is quoted as a result on a design, and no design is kept or dropped."), "",
        P(LOOK), ""]

    summary, loads = [], []
    for kind in ("ts", "reactant", "product"):
        loads.append(("the control's %s/%s" % (C[kind]["folder"], C[kind]["step"]), a1.anchors_load(np, C[kind]["X"], C[kind]["G"], ANCHORS)))
    def mode_atoms(n):
        """for each imaginary value of the block: (wavenumber, the atoms that move most in it, relative, 0.20 and above)"""
        hf = b.hess_file(np, j(n, "job.hess"))
        idx = [3 * q + c for q in MOVING for c in range(3)]
        ev, V = np.linalg.eigh(b.weighted(np, hf[0], hf[1])[np.ix_(idx, idx)])
        wn = b.wavenumbers(np, ev)
        out = []
        for k in range(len(ev)):
            if wn[k] < 0:
                d = V[:, k].reshape(len(MOVING), 3) / np.sqrt(np.array([hf[1][q] for q in MOVING]))[:, None]
                size = np.sqrt((d * d).sum(axis=1))
                rel = sorted(((float(x / size.max()), q) for x, q in zip(size, MOVING)), reverse=True)
                out.append((float(wn[k]), [(nm(q), x) for x, q in rel if x >= 0.20]))
        return out

    for tag, name in designs:
        pc = prep.read_pc(F["charges/%s.pc" % tag])
        Q = [p for q, p in pc]
        ts, tf, irc, rr0, rf0, pp = ("H_%s_%s" % (tag, x) for x in ("ts", "tsfreq", "irc", "rirc", "rircfreq", "pirc"))
        L += ["=" * W, "%s  (%d charges)" % (name, len(pc)), "=" * W, ""]
        pts = {ts: points(ts, name), pp: points(pp, name)}
        geom = {}
        if os.path.isfile(j(ts, "job.xyz")):
            Xn = a1.xyz_file(j(ts, "job.xyz"))[1]
            geom[ts] = [(els[i][0],) + tuple(Xn[i]) for i in range(NSUB)]

        def with_ts(n):
            """D56's readings over the structure of step n (as R) and the chain's TS together, where both have their single points"""
            pts[n] = points(n, name)
            if os.path.isfile(j(n, "job.xyz")):
                Xq = a1.xyz_file(j(n, "job.xyz"))[1]
                geom[n] = [(els[i][0],) + tuple(Xq[i]) for i in range(NSUB)]
            if ts in geom and n in geom and all(pts[q][lv][0]["status"] in ("measured", "DID NOT CONVERGE") for q in (ts, n) for lv in ("sv", "tz")):
                return (dict((lv, d56.four_legs(M, {"R": pts[n][lv][0], "TS": pts[ts][lv][0]}, {"R": pts[n][lv][2], "TS": pts[ts][lv][2]}, {"R": geom[n], "TS": geom[ts]}, pc)) for lv in ("sv", "tz")),
                        dict((lv, d56.fifth_leg({"R": pts[n][lv][0], "TS": pts[ts][lv][0]}, {"R": pts[n][lv][1], "TS": pts[ts][lv][1]})) for lv in ("sv", "tz")))
            return None, None

        RES, LEGS = {}, {}

        def end(n, nf, head):
            LEGS[n] = with_ts(n)
            w, ls, f = structure(n, "reactant", name, pc, pts[n], LEGS[n][0], LEGS[n][1], "R")
            c = count(nf)
            lsc, none_n = said(nf, name, c, 0)
            L.append(head)
            L.extend(ls)
            L.append("   its frequencies (%s):" % nf)
            L.extend(lsc)
            RES[n] = dict(w=w, f=f, c=c, none=none_n, nf=nf, minimum=(w == "PASSED" and c["ok"] and none_n),
                          unread=(w in ("NOT RUN", "NOT CONVERGED") or (w == "PASSED" and not c["ok"])))
            if c["ok"] and c["imag"]:
                for wv, who in mode_atoms(nf):
                    L.append(P("the atoms that move most in the mode of %.2f cm-1 (relative; A2.1 a, no line is drawn on them): %s." % (wv, ", ".join("%s %.2f" % (q, x) for q, x in who)), 3))

        # ---- the first end, as part 2b read it
        L.append("THE FIRST END (d62k/%s and its frequencies %s; part 2b's committed outputs, read again)" % (rr0, rf0))
        end(rr0, rf0, "   section 4 on %s:" % rr0)
        f0, c0 = RES[rr0]["f"], RES[rr0]["c"]
        if not (c0["ok"] and len(c0["imag"]) == 1 and abs(c0["imag"][0] - mprep.WANT_WAVE) <= mprep.WAVE_TOL and RES[rr0]["w"] == "PASSED"):
            stop("the first end does not read here as part 2b's result has it (section 4 PASSED, one imaginary value, %.2f cm-1)." % mprep.WANT_WAVE)
        L += [P("So, as part 2b's result has it: \"R62.5: NOT READ TO ITS END: R_IRC is NOT A MINIMUM by A1.1 (%.2f cm-1).\" A1.4's remedy follows." % c0["imag"][0], 3), ""]

        # ---- the remedy (A1.4, a and b)
        L.append("THE REMEDY (A1.4, a and b: two re-optimisations from the first end's last geometry, its moving atoms moved 0.10 A, largest atom, along that mode)")
        for x, n, nf in CANDS:
            end(n, nf, "   %s (%s; C0-C12 %s at its start; its frequencies %s):" % (n, x, "shorter" if x == "p" else "longer", nf))
            f = RES[n]["f"]
            if "X" in f and "X" in f0:
                dd = [dist(f["X"][i], f0["X"][i]) for i in range(NSUB)]
                ang, rmsd = w4.superpose([list(p) for p in f0["X"]], [list(p) for p in f["X"]])
                far = max(zip(dd, range(NSUB)))
                L.append(P("beside it, deciding nothing, against the first end (%s): the atom that lies furthest from its place there lies %.4f A away (%s); the 21 moving atoms differ by %.4f A (RMS); rotation %.2f degrees; internal RMSD %.4f A; C0-C12 %.3f A (the first end's %.3f); O7-C8 %.3f A (%.3f); the dihedral O7-C8-C17-O19 %+.1f degrees (%+.1f)." % (
                    rr0, far[0], nm(far[1]), (sum(dd[i] ** 2 for i in MOVING) / len(MOVING)) ** 0.5, ang, rmsd, f["fo"], f0["fo"], f["br"], f0["br"],
                    a1.dihedral(*[f["X"][i] for i in DIH]), a1.dihedral(*[f0["X"][i] for i in DIH])), 3))
                RES[n]["far"] = far[0]
                en = []
                for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
                    if "di_" + lv in f and "di_" + lv in f0:
                        RES[n]["d_di_" + lv] = (f["di_" + lv] - f0["di_" + lv]) * H2K
                        en.append("%s: the dianion single point with the charges %+.4f kcal/mol, the same with the shell %+.4f, the dianion without the charges %s" % (
                            lvn, RES[n]["d_di_" + lv], RES[n]["d_di_" + lv] + f["sh"] - f0["sh"], "not formed" if "c0_" + lv not in f or "c0_" + lv not in f0 else "%+.4f" % ((f["c0_" + lv] - f0["c0_" + lv]) * H2K)))
                    else:
                        en.append("%s: not formed, a single point is not measured" % lvn)
                L.append(P("its energies less the first end's: %s." % "; ".join(en), 3))
            L.append(P("%s: %s." % (n, "A MINIMUM (section 4 PASSED; no imaginary value by A1.1)" if RES[n]["minimum"] else "%s (section 4: %s; the count: %s)" % (
                "NOT READ TO ITS END" if RES[n]["unread"] else "NOT A MINIMUM",
                RES[n]["w"], "not made" if not RES[n]["c"]["ok"] else "no imaginary value" if RES[n]["none"] else "%d imaginary value(s)" % len(RES[n]["c"]["imag"]))), 3))
            L.append("")

        # ---- the choice (A1.4, c)
        L.append("THE CHOICE (A1.4, c)")
        np_, nm_ = CANDS[0][1], CANDS[1][1]
        mins = [n for n in (np_, nm_) if RES[n]["minimum"]]
        incomplete = [n for n in (np_, nm_) if RES[n]["unread"]]
        chosen, why = None, "neither re-optimisation is a minimum"
        if incomplete:
            why = "the choice is NOT MADE: %s %s not read to %s end (the optimisation did not run or did not converge, or it passed section 4 and its frequencies are not counted). A1.4 c is read when both re-optimisations and their frequencies are there" % (" and ".join(incomplete), "is" if len(incomplete) == 1 else "are", "its" if len(incomplete) == 1 else "their")
        elif len(mins) == 1:
            chosen, why = mins[0], "one of the two is a minimum: that one"
        elif len(mins) == 2:
            fp, fm = RES[np_]["f"], RES[nm_]["f"]
            if "di_sv" not in fp or "di_sv" not in fm:
                stop("both re-optimisations are minima and a dianion single point at def2-SVPD is not measured; A1.4 c cannot choose.")
            dpm = (fp["di_sv"] - fm["di_sv"]) * H2K
            dsh = dpm + fp["sh"] - fm["sh"]
            if abs(dpm) < CLOSE:
                chosen, why = np_, "both are minima and their dianion single points at def2-SVPD differ by %+.4f kcal/mol (p less m), which is less than 0.01: p" % dpm
            else:
                chosen, why = (np_ if dpm < 0 else nm_), "both are minima: the one with the lower dianion single point at def2-SVPD (p less m: %+.4f kcal/mol)" % dpm
            why += "; the same with the shell, p less m: %+.4f kcal/mol%s" % (dsh, "" if abs(dpm) < CLOSE or (dsh < 0) == (dpm < 0) else ", WHICH ORDERS THE TWO THE OTHER WAY; the choice is A1.4 c's, on the single point")
        L.append(P("%s. %s." % (why[0].upper() + why[1:], ("R_IRC of %s is %s" % (name, chosen)) if chosen else "No B is formed for this design here" if incomplete else "By A1.4 c: \"Neither: NOT RESOLVED, and no B for that design\"; AMENDMENT 2 has A2.1 read first"), 3))
        cond = None
        if not chosen and not incomplete:
            trio = [(rr0, RES[rr0])] + [(n, RES[n]) for n in (np_, nm_)]
            c1 = all(r["c"]["ok"] and len(r["c"]["imag"]) == 1 and abs(r["c"]["imag"][0]) < LIMIT for _, r in trio)
            c2 = all(RES[n]["w"] == "PASSED" for n in (np_, nm_))
            c3 = all("far" in RES[n] and RES[n]["far"] <= SAME_PLACE for n in (np_, nm_))
            c4 = all("d_di_" + lv in RES[n] and abs(RES[n]["d_di_" + lv]) <= CLOSE for n in (np_, nm_) for lv in ("sv", "tz"))
            cond = (c1, c2, c3, c4)
            L.append(P("A2.1 a, its four conditions as they come out. 1, one imaginary value each and each smaller in size than %.0f cm-1: %s (%s). 2, each re-optimisation passed section 4: %s (%s). 3, each ended within %.2f A of the first end, every atom: %s (%s). 4, each dianion single point within %.2f kcal/mol of the first end's at both levels: %s (%s)." % (
                LIMIT, "holds" if c1 else "FAILS", "; ".join("%s %s" % (n, " ".join("%.2f" % v for v in r["c"]["imag"]) or "none" if r["c"]["ok"] else "%s not counted" % n) for n, r in trio),
                "holds" if c2 else "FAILS", "; ".join("%s %s" % (n, RES[n]["w"]) for n in (np_, nm_)),
                SAME_PLACE, "holds" if c3 else "FAILS", "; ".join("%s %s" % (n, "%.4f A" % RES[n]["far"] if "far" in RES[n] else "not formed") for n in (np_, nm_)),
                CLOSE, "holds" if c4 else "FAILS", "; ".join("%s %s" % (n, ", ".join("%+.4f" % RES[n]["d_di_" + lv] if "d_di_" + lv in RES[n] else "not formed" for lv in ("sv", "tz"))) for n in (np_, nm_))), 3))
            if all(cond):
                stop("neither re-optimisation is a minimum and A2.1's four conditions all hold. NOTE 10, section 5, shows the committed numbers exclude this for this chain; this reader was not written for it, and nothing is written.")
            L.append(P("A2.1 b: \"If any condition fails, A1.4 c stands as written: NOT RESOLVED, and no B for that design.\" %s: NOT RESOLVED." % name, 3))
        rows.append(dict(run="choice", design=name, kind="A1.4 c", status=chosen or ("NOT MADE" if incomplete else "NOT RESOLVED"), note=why))
        L.append("")
        rr, rf = (chosen, RES[chosen]["nf"]) if chosen else (rr0, rf0)
        legs4, legs5 = LEGS[rr]

        # ---- R62.4
        L.append("R62.4  THE TS (%s; its frequencies %s)" % (ts, tf))
        w_ts, ls, f_ts = structure(ts, "ts", name, pc, pts[ts], legs4, legs5, "TS")
        L += ls
        c_ts = count(tf)
        L.append("   its frequencies (%s):" % tf)
        ls, one = said(tf, name, c_ts, 1)
        L += ls
        if c_ts["ok"]:
            L.append(P("beside it: the control's TS (d62t/Ht_tsfreq) has %s in its counted list." % (" ".join("%.2f" % v for v in C["ts"]["wn"] if v < 0) or "none"), 3))
        ts_ok = w_ts == "PASSED" and one
        ts_word = "PASSED" if ts_ok else "NO TS (section 4: %s; the count: %s)" % (w_ts, "exactly one imaginary value" if one else ("%d imaginary values, not one" % len(c_ts["imag"])) if c_ts["ok"] else "not made")
        L += [P("R62.4: %s%s%s" % (ts_word, "" if ts_ok else ". No B for this design.",
                                 " By A1.1 nothing more is run for it under AMENDMENT 1; whether a new TS search is run is decided in a dated note, with its cost." if c_ts["ok"] and not one else ""), 3), ""]

        # ---- R62.5
        L.append("R62.5  THE PATH (%s; its ends minimised in %s and %s; the frequencies of %s)" % (irc, rr, pp, rf))
        p5ok = False
        if text[irc] is None:
            L.append("   %s NOT RUN: no output." % irc)
        else:
            e, side, how = ends.get(irc, ({}, {}, None))
            kinds = sorted(v[2] for v in e.values())
            p5ok = "ORCA TERMINATED NORMALLY" in text[irc] and kinds == ["product", "reactant"]
            L.append(P("P5 on the IRC's two ends: %s. ORCA ended %s. One end reactant-like and the other product-like: %s.%s" % (
                "; ".join("job_IRC_%s.xyz O7-C8 %.3f A, C0-C12 %.3f A, %s" % (kk, v[0], v[1], v[2] + ("-like" if v[2] != "neither" else "")) for kk, v in sorted(e.items())) or "no end file",
                "normally" if "ORCA TERMINATED NORMALLY" in text[irc] else "NOT normally", "yes, P5 PASSED" if p5ok else "NO, P5 has not passed",
                "" if not how or p5ok else " The ends were told apart by %s." % how), 3))
        rows.append(dict(run=irc, design=name, kind="irc", status="NOT RUN" if text[irc] is None else ("P5 passed" if p5ok else "P5 not passed")))
        L.append("   P6, the reactant end (%s):" % rr)
        w_r, f_r = RES[rr]["w"], RES[rr]["f"]
        L.append(P("SECTION 4, WORD: %s (read above, under %s)." % (w_r, "THE REMEDY" if chosen else "THE FIRST END"), 3))
        L.append("   P6, the product end (%s):" % pp)
        w_p, ls, f_p = structure(pp, "product", name, pc, pts[pp], None, None, None)
        L += ls
        c_r, none = RES[rr]["c"], RES[rr]["none"]
        L.append("   P8, the frequencies at R_IRC (%s):" % rf)
        L.append(P("counted above: %s." % ("not made" if not c_r["ok"] else "no imaginary value" if none else "imaginary " + " ".join("%.2f" % v for v in c_r["imag"])), 3))
        if c_r["ok"]:
            L.append(P("beside it: the lowest value of the control's R_IRC (d62h/Hm_rircfreq) is %.2f cm-1." % float(C["reactant"]["wn"][0]), 3))
        remedy = ts_ok and p5ok and w_r == "PASSED" and w_p == "PASSED" and c_r["ok"] and not none
        path_ok = p5ok and w_r == "PASSED" and w_p == "PASSED" and none
        if not ts_ok and text[irc] is None:
            path_word = "NOT RUN (the chain stopped at the TS)"
        elif remedy:
            path_word = ("NOT READ TO ITS END: the first end is NOT A MINIMUM by A1.1 (%s cm-1) and A1.4's remedy is not read to its end (%s). No B is formed for this design here" % (" ".join("%.2f" % v for v in c_r["imag"]), ", ".join(incomplete))) if incomplete else "NOT RESOLVED: the first end is NOT A MINIMUM by A1.1 (%s cm-1), neither re-optimisation of A1.4's remedy is a minimum, and A2.1's conditions do not all hold. By A1.4 c there is no B for this design, and A1.4 has \"one remedy per chain\"" % " ".join("%.2f" % v for v in c_r["imag"])
        elif path_ok:
            path_word = "PASSED"
        else:
            path_word = "NO PATH (P5: %s; P6, the reactant end: %s; P6, the product end: %s; P8: %s)" % (
                "passed" if p5ok else "not passed", w_r, w_p, "no imaginary value" if none else ("%d imaginary value(s)" % len(c_r["imag"])) if c_r["ok"] else "not counted")
        L += [P("R62.5: %s." % path_word, 3), ""]

        # ---- the shell over the chain (A2.5)
        if "sh" in f_ts and "sh" in f_r:
            L.append(P("A2.5, the shell, TS less R_IRC: %+.4f kcal/mol as the full term; %+.4f with ORCA's switch; ORCA's own last (MM) energies differ by %s." % (
                f_ts["sh"] - f_r["sh"], f_ts["sw"] - f_r["sw"],
                "(not read at both)" if f_ts["mm"] is None or f_r["mm"] is None else "%+.4f. The switched term and ORCA's differ by %.4f; the full term and ORCA's by %.4f" % (
                    f_ts["mm"] - f_r["mm"], abs(f_ts["sw"] - f_r["sw"] - (f_ts["mm"] - f_r["mm"])), abs(f_ts["sh"] - f_r["sh"] - (f_ts["mm"] - f_r["mm"])))), 3))
            L.append("")

        # ---- R62.6
        L.append("R62.6  THE NUMBERS")
        got = {}
        complete = ts_ok and path_ok and all("di_" + lv in f for f in (f_ts, f_r) for lv in ("sv", "tz"))
        if not complete:
            why_not = [x for x in ("R62.4 is NO TS" if not ts_ok else "", "R62.5 is not PASSED" if ts_ok and not path_ok else "", "a single point of the TS or of R_IRC is not measured" if ts_ok and path_ok else "") if x]
            L += [P("NO B HERE: %s. ddE(relaxed), f2, the fraction left and R62.8's Loss are not formed for this design." % "; ".join(why_not), 3)]
            summary.append("%s: R62.4 %s; R62.5 %s; no B." % (name, "PASSED" if ts_ok else "NO TS", "PASSED" if path_ok else (("THE REMEDY IS NOT READ TO ITS END" if incomplete else "NOT RESOLVED (A1.4 c)") if remedy else "NOT RUN" if text[irc] is None else "NO PATH")))
        else:
            for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
                two_lv = A2[name][lv]
                e_ts, e_r = f_ts["di_" + lv] * H2K + f_ts["sh"], f_r["di_" + lv] * H2K + f_r["sh"]
                Bd = e_ts - e_r
                leg_ts, leg_r = e_ts - C["ts"]["E"][lv]["E"] * H2K, e_r - C["reactant"]["E"][lv]["E"] * H2K
                ddr = leg_ts - leg_r
                if abs(ddr - (Bd - B_ctl[lv])) > 1e-6:
                    stop("%s: ddE(relaxed) formed from the legs is not B(design) - B(control)." % name)
                ddc, ddf, f1 = two_lv.get("ddc"), two_lv.get("ddf"), two_lv.get("f1")
                f2 = None if not ddc else ddr / ddc
                frac = None if not ddf else ddr / ddf
                # the two checks on R_IRC
                g_di = d56.read_run(M, os.path.join(S6, DG, "G_%s_rirc" % tag, "sp_%s_di" % lv), "di")
                chk1 = None if g_di["status"] != "measured" else e_r - (g_di["E"] * H2K + shell(Q, C["reactant"]["X"]))
                chk2 = None if "c0_" + lv not in f_r else (C["reactant"]["E"][lv]["E"] - f_r["c0_" + lv]) * H2K
                bad = [x for x in (chk1, chk2) if x is not None and x > CHECK_TOL]
                L.append(P("%s: B(design) = E(TS) - E(R_IRC) = %.4f kcal/mol; B(control, held) = %.4f." % (lvn, Bd, B_ctl[lv]), 3))
                L.append(P("THE FRACTION LEFT = ddE(relaxed) / ddE(frame) = %s, with its two factors f1 = %s and f2 = %s%s." % (
                    "not formed" if frac is None else "%.4f" % frac, "not formed" if f1 is None else "%.4f" % f1, "not formed" if f2 is None else "%.4f" % f2,
                    "" if not bad else "; DIFFERENT MINIMUM OR NOT CONVERGED stands beside f2 (the checks below)"), 6))
                L.append(P("the three lowerings: ddE(frame) %s; ddE(control's) %s (2a); ddE(relaxed) = B(design) - B(control) = %+.4f kcal/mol." % (
                    "not given" if ddf is None else "%+.4f" % ddf, "not formed" if ddc is None else "%+.4f" % ddc, ddr), 6))
                L.append(P("their legs (the energy with the charges and the shell less the control's; a lowering is its TS leg less its reactant leg): ddE(frame): %s; ddE(control's): TS %s, R_IRC %s; ddE(relaxed): TS %+.4f, R_IRC %+.4f. Between the last two, the TS leg changed by %s and the R_IRC leg by %s." % (
                    ("TS %+.3f, reactant %+.3f (the text's item 15, three decimals)" % frame_legs[name]) if lv == "sv" else "the text's item 15 gives them at def2-SVPD only",
                    "not read" if two_lv.get("ts_leg") is None else "%+.4f" % two_lv["ts_leg"], "not read" if two_lv.get("r_leg") is None else "%+.4f" % two_lv["r_leg"], leg_ts, leg_r,
                    "(not formed)" if two_lv.get("ts_leg") is None else "%+.4f" % (leg_ts - two_lv["ts_leg"]), "(not formed)" if two_lv.get("r_leg") is None else "%+.4f" % (leg_r - two_lv["r_leg"])), 6))
                L.append(P("the two checks on R_IRC (each must not be above zero by more than %.2f): with the charges and the shell, the design's R_IRC less the control's R_IRC: %s; without them, the control's R_IRC less the design's: %s. %s" % (
                    CHECK_TOL, "not formed" if chk1 is None else "%+.4f kcal/mol" % chk1, "not formed" if chk2 is None else "%+.4f kcal/mol" % chk2,
                    "DIFFERENT MINIMUM OR NOT CONVERGED." if bad else "Neither has the wrong sign." if chk1 is not None and chk2 is not None else "A check could not be formed."), 6))
                got[lv] = dict(B=Bd, ddr=ddr, f2=f2, frac=frac, bad=bool(bad), ddf=ddf, ddc=ddc, f1=f1)
                rows.append(dict(run="%s numbers %s" % (name, lvn), design=name, kind="numbers", status="formed", note="B(design) %.4f; B(control) %.4f; ddE(relaxed) %+.4f; f2 %s; fraction left %s; checks %s, %s%s" % (
                    Bd, B_ctl[lv], ddr, "not formed" if f2 is None else "%.4f" % f2, "not formed" if frac is None else "%.4f" % frac,
                    "not formed" if chk1 is None else "%+.4f" % chk1, "not formed" if chk2 is None else "%+.4f" % chk2, "; DIFFERENT MINIMUM OR NOT CONVERGED" if bad else "")))
            # beside the fraction, never in its place
            L.append(P("BESIDE THE FRACTION, AND NEVER IN ITS PLACE. Against R62.2's ddE(frozen, held at C4, C15, O23) = %+.4f kcal/mol (def2-SVPD, round 1): ddE(relaxed) / that = %.4f." % (held_frozen[name], got["sv"]["ddr"] / held_frozen[name]), 3))
            r0 = os.path.join(S6, DR, "H_%s_R0" % tag)
            cr0 = os.path.join(S6, CTL_R0[0], CTL_R0[1])
            p7 = []
            if os.path.isfile(os.path.join(r0, "job.xyz")):
                X0d = a1.xyz_file(os.path.join(r0, "job.xyz"))[1][:NSUB]
                for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
                    dr0, cc0 = d56.read_run(M, os.path.join(r0, "sp_%s_di" % lv), "di"), plain(os.path.join(cr0, "sp_%s_di" % lv))
                    if dr0["status"] == "measured" and cc0["status"] == "measured":
                        v = (f_ts["di_" + lv] * H2K + f_ts["sh"] - dr0["E"] * H2K - shell(Q, X0d)) - (C["ts"]["E"][lv]["E"] - cc0["E"]) * H2K
                        p7.append("%s %+.4f kcal/mol" % (lvn, v))
            L.append(P("P7's form, [E(TS) - E(R0)] of the design less the control's, each R0 held where the frame has it (the design's is d62r/H_%s_R0 of round 2, the control's d62t/Ht_R0, which AMENDMENT 1's result reads NOT A MINIMUM and NOTE 7 left NOT RESOLVED, and which by A2.1 c is A MINIMUM WITH A NUMERICAL IMAGINARY VALUE): %s." % (tag, "; ".join(p7) or "not formed, a single point or a geometry is not there"), 3))
            sv = got["sv"]
            summary.append("%s, with %s as its R_IRC (A1.4 c): R62.4 PASSED; R62.5 PASSED; B %.4f kcal/mol at def2-SVPD against the control's %.4f; ddE(relaxed) %+.4f; the fraction left %s = f1 %s x f2 %s%s." % (
                name, rr, sv["B"], B_ctl["sv"], sv["ddr"], "not formed" if sv["frac"] is None else "%.4f" % sv["frac"], "not formed" if sv["f1"] is None else "%.4f" % sv["f1"],
                "not formed" if sv["f2"] is None else "%.4f" % sv["f2"], "; DIFFERENT MINIMUM OR NOT CONVERGED beside f2" if sv["bad"] else ""))
        L.append("")

        # ---- R62.7
        L.append("R62.7  THE PREDICTION OF 2a BESIDE WHAT WAS MEASURED (outside second order's range at R_IRC; nothing is read from it)")
        for kind, f, lab in (("ts", f_ts, "the TS"), ("reactant", f_r, "R_IRC")):
            pr = A2[name].get(kind)
            L.append(P("at %s: predicted displacement of the 21 moving atoms %s; measured against the control's (section 4) %s." % (
                lab, "not in 2a's table" if not pr else "RMS %.4f A, largest %.4f A (%s)" % (pr[1], pr[2], pr[3]),
                "not formed, the structure is not there" if "rms" not in f else "RMS %.4f A, largest %.4f A (%s)" % (f["rms"], f["big"][0], nm(f["big"][1]))), 3))
        for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
            pred, pf2 = A2[name][lv].get("pred"), A2[name][lv].get("pf2")
            L.append(P("%s: predicted ddE(relaxed) %s, predicted f2 %s; measured %s." % (
                lvn, "not in 2a's table" if pred is None else "%+.4f kcal/mol" % pred, "not in 2a's table" if pf2 is None else "%.4f" % pf2,
                "NOT FORMED (no B for this design here)" if lv not in got else "ddE(relaxed) %+.4f kcal/mol, f2 %s; predicted less measured %s" % (
                    got[lv]["ddr"], "not formed" if got[lv]["f2"] is None else "%.4f" % got[lv]["f2"], "not formed" if pred is None else "%+.4f kcal/mol" % (pred - got[lv]["ddr"]))), 3))
        L.append("")

        # ---- R62.8
        L.append("R62.8  Loss IN ITS THREE READINGS (STAGE6_LOSS_SIGN_FINDING_20261103.txt; the reader does not choose)")
        if not got:
            L.append(P("NOT FORMED: there is no ddE(relaxed) for this design here.", 3))
        else:
            for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
                dd_f, dd_r = got[lv]["ddf"], got[lv]["ddr"]
                if dd_f is None:
                    L.append(P("%s: not formed, ddE(frame) is not given." % lvn, 3))
                    continue
                Fm = relaxed.loss_forms({relaxed.CONTROL: 0.0, relaxed.DESIGN: dd_f}, {relaxed.CONTROL: 0.0, relaxed.DESIGN: dd_r})
                e1, e3 = relaxed.effect_verdict(dd_f, dd_r, Fm["loss"]), relaxed.effect_verdict(dd_f, dd_r, Fm["lost"])
                L.append(P("%s: ddE(frozen) = ddE(frame) = %+.4f, ddE(relaxed) = %+.4f kcal/mol. (1) as line 109 writes it, ddE(frozen) - ddE(relaxed): %+.4f. (2) as line 109's clause says: %+.4f, the negative of (1). (3) the magnitude not kept, |ddE(frozen)| - |ddE(relaxed)|: %+.4f. Retained %.2f %%. The tolerance is %.0f %% of |ddE(frozen)|, here %.4f kcal/mol; the floor is %.1f kcal/mol and |ddE(frozen)| is %s it. (i) EFFECT under reading (1): %s; under reading (3): %s.%s" % (
                    lvn, dd_f, dd_r, Fm["loss"], Fm["loss_clause"], Fm["lost"], 100.0 * abs(dd_r) / abs(dd_f), 100 * relaxed.LOSS_FRACTION, relaxed.LOSS_FRACTION * abs(dd_f), relaxed.FLOOR_KCAL,
                    "below" if abs(dd_f) < relaxed.FLOOR_KCAL else "above", e1, e3, "" if e1 == e3 else " THE TWO READINGS DISAGREE; the finding records why and does not resolve it, and resolving it is Jessica's."), 3))
                rows.append(dict(run="%s Loss %s" % (name, lvn), design=name, kind="loss", status="formed", note="(1) %+.4f; (2) %+.4f; (3) %+.4f; EFFECT under (1) %s, under (3) %s" % (Fm["loss"], Fm["loss_clause"], Fm["lost"], e1, e3)))
            gf = []
            for lab, f in (("the TS", f_ts), ("R_IRC", f_r)):
                if f["near"][0] < COLLAPSE:
                    gf.append("%s: a sphere stands %.3f A from the substrate" % (lab, f["near"][0]))
                if abs(f["dbond"]) > INTEGRITY:
                    gf.append("%s: a bond changed by %+.3f A" % (lab, f["dbond"]))
            if not one:
                gf.append("the TS does not have exactly one imaginary value")
            L.append(P("(ii) GEOMETRY (no collapse, bonds intact, and for the TS exactly one imaginary value): %s." % ("PASS" if not gf else "FAIL: " + "; ".join(gf)), 3))
        L.append("")
        for n, f in [(ts, f_ts), (rr0, RES[rr0]["f"])] + [(q, RES[q]["f"]) for x, q, _ in CANDS] + [(pp, f_p)]:
            if "load" in f:
                loads.append((n, f["load"]))

    L += ["=" * W, "R62.9  THE LOAD ON THE ANCHORS at every stationary structure (it decides nothing)", "=" * W, ""]
    for s, (nf, nt, tens, sides, chk) in loads:
        L.append(P("%s: net force on the three %.3f kcal/mol/A, net torque about their centroid %.3f kcal/mol (the push of the charges on the whole body; zero for the control); tensions %s kcal/mol/A (positive: the side would lengthen if freed). What is left after the tensions has the three's net force and torque to %.1e." % (
            s, nf, nt, "; ".join("%s-%s %+.3f" % (nm(ANCHORS[i]), nm(ANCHORS[q]), x) for (i, q), x in zip(sides, tens)), chk), 3))
    L += ["", "=" * W, "IN ONE PARAGRAPH", "=" * W, "",
          P("The first end of S_n03_k1's held chain is not a minimum by A1.1. " + " ".join("%s: %s." % (q, "A MINIMUM" if RES[q]["minimum"] else "NOT READ TO ITS END" if RES[q]["unread"] else "NOT A MINIMUM") for x, q, _ in CANDS) + " " + " ".join(summary) + " In vacuo, one frame, the held arm, which the text places toward a lower barrier than a free substrate. By R62.13 nothing here is quoted as a result on a design, and no design is kept or dropped."), ""]
    cols = ["run", "design", "kind", "status", "cycles", "E_Eh", "stability_last", "counted_imaginary", "note"]
    outs = ((a.result, "\n".join(L) + "\n"), (a.tsv, "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows)))
    for p, _ in outs:
        if os.path.exists(p):
            stop("%s exists already; a result is written once." % p)
    for p, body in outs:
        with open(p, "w") as fh:
            fh.write(body)
    print("\n".join(L))


if __name__ == "__main__":
    main()
