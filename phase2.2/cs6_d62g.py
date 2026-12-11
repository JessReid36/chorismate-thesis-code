#!/usr/bin/env python3
"""cs6_d62g.py - reads ROUND 3, PART 2a, of STAGE 6, DIAGNOSTIC 62 (the folder d62g/): each design's charges on the held
control's own TS and R_IRC, nothing moving. It forms R62.6's ddE(control's) with its two legs and f1, and R62.7's
PREDICTION, which is committed before any chain of 2b is harvested. STAGE6_DIAGNOSTIC62_20261130.txt (R62.6, R62.7), its
AMENDMENT 1 (A1.5: the control's structures) and AMENDMENT 2 (A2.5: the shell), and STAGE6_DIAGNOSTIC62_NOTE9_20261209.txt
for what the inputs are. It adds no reading of its own; where the text leaves a way of forming a number open, the way
taken is said in the result beside the number.

   python3 cs6_d62g.py --res <results repo> --code <code repo> --prereg <the text> --amend1 <AMENDMENT 1>
                       --amend2 <AMENDMENT 2> --note <NOTE 9> --result <file> --tsv <file>

For each design, at the control's TS (d62t/Ht_ts) and at its R_IRC (d62h/Hm_rirc):
   THE LEG (R62.6)  the dianion with the charges and the shell less the control's own dianion at the same geometry, at
                    def2-SVPD and def2-TZVPD. The control's own is its committed single point there, which is the same
                    input without the charges' line. ddE(control's) = the TS leg less the R_IRC leg;
                    f1 = ddE(control's) / ddE(frame).
   g (R62.7)        ORCA's gradient with the charges on the 21 moving atoms (job.engrad of the gradient run, its atoms
                    found by their places, the file set against the last block "CARTESIAN GRADIENT (QM/MM)" ORCA
                    printed) less the control's own last gradient there.
   dE (R62.7)       -(1/2) g H^-1 g, H being the 63 by 63 block of the moving atoms in the control's own Hessian file
                    (d62t/Ht_tsfreq at the TS, d62h/Hm_rircfreq at R_IRC), in Cartesians, symmetrised, nothing projected
                    out; the predicted displacement is -H^-1 g.
   THE PREDICTION   predicted ddE(relaxed) = ddE(control's) + dE(TS) - dE(R_IRC), and f2 from it.
Printed beside: D56's flags of the four legs and its detachment energy, worded over the two structures as D56 words R
and TS (section 4 (e)); the shell as the full Lennard-Jones term and with ORCA's switch (A2.5), beside ORCA's own (MM)
energies; the share of each dE that comes from the three softest modes; the largest predicted move of an atom beside
the RMS, as section 4 prints both for a relaxed structure.
What cannot be formed is said in capitals and nothing is put in its place: a run that did not end normally, a gradient
file that is not there, does not hold the moving atoms or differs from the printed block, a single point not measured.

GATES (a gate that fails writes nothing): the text, the two amendments and the note by sha256; every program used
committed and unmodified; every input of d62g is what the committed cs6_d62_prepare3.py forms from the committed files;
the control at TightOpt is committed with exactly one result, which says the TS holds, and its B(control, held) is formed
again here from the committed single points and must be the committed number; round 1's first result is the committed
one (R62.1's values); the Hessian routine reproduces ORCA's list for relax/S6-C/TS_opt2 (0.10 cm-1); each control
Hessian is at the control's last geometry and its counted list is what AMENDMENT 1 has (one imaginary value at the TS,
none at R_IRC); every output echoes the input beside it; each single point with the charges is the control's own input
at that structure with the charges' line added, on the same 24 atom lines.
Helpers are loaded from the committed cs6_d62a.py, cs6_d62b.py, cs6_d56.py and the programs they use. Needs numpy."""
import argparse, importlib.util, os, re, subprocess, sys, textwrap

PIN_PREREG = "c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a"
PIN_AMEND1 = "726fdcea9469236950bf7e1d85aeaf08f0bf3aa9ee68ab15b2cc9eccf3951684"
PIN_AMEND2 = "5e111fbce304f77e981acf9ca32a3c330e858c1e9d5e71c348706f22a7b786f0"
PIN_NOTE = "4b8dc79945675e38c3459d54b04fd64eaf79377b5f24007037bd3cc3425ecca6"
PIN_R1A = "f5d91c4992a1b70884054afb5e2cd3d574ba5579a56474f6886cdc3dc7703c57"
S6REL = "phase2.2/cs_stage6"
DIR = "d62g"
PRE = "STAGE6_DIAGNOSTIC62_20261130.txt"
AMEND1 = "STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt"
AMEND2 = "STAGE6_DIAGNOSTIC62_AMENDMENT2_20261209.txt"
NOTE = "STAGE6_DIAGNOSTIC62_NOTE9_20261209.txt"
R1A = "STAGE6_DIAGNOSTIC62_ROUND1A_RESULT_20261202.txt"
USES = ("cs6_d62g.py", "cs6_d62_prepare3.py", "cs6_d62_stage4.py", "cs6_d62b.py", "cs6_d62a.py", "cs6_d62_prepare.py",
        "cs6_d40.py", "cs6_d33b.py", "cs6_d56.py", "cs6_d53.py", "cs6_audit.py", "wp4_analyse.py", "cs5_grid.py")
LJ_PRMS = "05_qmmm/13_bridge/complex_solvated.ORCAFF.prms"
HESS_REF = "relax/S6-C/TS_opt2"
HESS_TOL = 0.10                       # cm-1, as round 1's reader
NSUB = 24
BOHR = 0.529177210903
PLACE_TOL = 1e-4                      # A: an atom of the gradient file is the atom of the geometry that stands there
B_TOL = 5e-5                          # kcal/mol: B(control, held) formed here against the committed four decimals
G_TOL = 1.0e-8                        # Eh/bohr: the gradient file against the block ORCA printed, which has nine decimals
SWITCH = (10.0, 12.0)                 # A: ORCA's force switching of the Lennard-Jones term (AMENDMENT 2, A2.5)
# x, the control's folder and step (A1.5), its frequency job, the word for it
CONTROL = (("ts", "d62t", "Ht_ts", "Ht_tsfreq", "the control's TS"), ("rirc", "d62h", "Hm_rirc", "Hm_rircfreq", "the control's R_IRC"))
FRAME_TZ = {"S_n03_k1": -4.1278, "S_n06_k1": -8.0348, "S_n10_k1": -12.6004}     # the text, R62.6, kcal/mol
W = 100
LOOK = """A LOOK, DISCLOSED. On 9 December 2026, after the jobs of round 3 were submitted and before any output of
round 3 was collected, Claude tested this reader in its sandbox on stand-in files: for each gradient run the committed
output of 1a's single point of that design, with a gradient file and a printed gradient block made up for the test (the
control's own last gradient with a gradient added that a chosen displacement gives through the control's Hessian); for
each single point D56's committed run of that form at the frame's R. The stand-in result therefore held no energy and
no gradient of 2a. What that test showed of 2a is formed from committed files alone and is printed in this result: the
shell's energy at the control's two structures, the nearest sphere's distance there, the control's own last gradient
and the softest modes of its two counted lists. No output of round 3 had been seen. Every reading was fixed in the text
before."""


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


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


def printed_gradient(text):
    """the last block ORCA printed under CARTESIAN GRADIENT (QM/MM): one triple for each row, Eh/bohr; None if there is none"""
    T = text.split("\n")
    at = [i for i, l in enumerate(T) if l.strip() == "CARTESIAN GRADIENT (QM/MM)"]
    if not at:
        return None
    rows = []
    for l in T[at[-1] + 2:]:
        m = re.match(r"^\s*\d+\s+\S+\s+:\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", l)
        if m:
            rows.append(tuple(float(m.group(k)) for k in (1, 2, 3)))
        elif rows:
            break
    return rows or None


def main():
    ap = argparse.ArgumentParser()
    for x in ("res", "code", "prereg", "amend1", "amend2", "note", "result", "tsv"):
        ap.add_argument("--" + x, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D = os.path.join(S6, DIR)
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
    prep, prep3, d40, d33b, d56, r53, audit, w4, grid = (load(os.path.join(P2, f), n) for f, n in (
        ("cs6_d62_prepare.py", "prep"), ("cs6_d62_prepare3.py", "prep3"), ("cs6_d40.py", "d40"), ("cs6_d33b.py", "d33b"),
        ("cs6_d56.py", "d56"), ("cs6_d53.py", "r53"), ("cs6_audit.py", "audit"), ("wp4_analyse.py", "w4"), ("cs5_grid.py", "grid")))
    M = dict(d40=d40, d33b=d33b, r53=r53, audit=audit)
    H2K = d56.H2K
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL) for t in tracked if t)
    for f in (PRE, AMEND1, AMEND2, NOTE, R1A):
        if f not in tracked:
            stop("%s is not committed in the results repository." % f)
    if sha(os.path.join(S6, R1A)) != PIN_R1A:
        stop("%s is not the committed result of round 1's first part." % R1A)

    # ---- gate: d62g's inputs
    try:
        F = prep3.build(S6)
    except (AssertionError, OSError) as e:
        stop("the committed cs6_d62_prepare3.py does not form d62g/ from the committed files: %s" % e)
    F = dict((p[len(DIR) + 1:], t) for p, t in F.items() if p.startswith(DIR + "/"))
    for p in sorted(F):
        if DIR + "/" + p not in tracked or rd(os.path.join(D, p)) != F[p]:
            stop("d62g/%s is not committed, or is not the file the committed prepare program forms from the committed files." % p)
    designs = [(tag, name) for tag, name in prep3.DESIGNS]
    MOVING, ANCHORS = list(prep.MOVING), list(prep.ANCHORS)
    idx = [3 * q + c for q in MOVING for c in range(3)]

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

    C = {}
    for x, folder, step, freq, word in CONTROL:
        base = os.path.join(S6, folder)
        for rel in ("%s/%s/job.xyz" % (folder, step), "%s/%s/job.engrad" % (folder, step), "%s/%s/job.hess" % (folder, freq),
                    "%s/%s/sp_sv_di/job.out" % (folder, step), "%s/%s/sp_tz_di/job.out" % (folder, step)):
            if rel not in tracked:
                stop("%s is not committed." % rel)
        els_c, X, _ = a1.xyz_file(os.path.join(base, step, "job.xyz"))
        eg = engrad_file(os.path.join(base, step, "job.engrad"))
        if eg is None or len(eg[0]) < NSUB or max(dist(eg[1][i], X[i]) for i in range(NSUB)) > PLACE_TOL:
            stop("%s/%s/job.engrad is not the gradient at the control's last geometry." % (folder, step))
        hf = b.hess_file(np, os.path.join(base, freq, "job.hess"))
        if hf is None or len(hf[1]) != NSUB:
            stop("%s/%s holds no readable Hessian file of 24 atoms." % (folder, freq))
        Hc, Mc, Xh, _ = hf
        # ORCA writes a Hessian file's places shifted as a whole; the 24 differences must be one and the same vector
        shift = Xh[:NSUB] * BOHR - np.array(X[:NSUB])
        if float(np.abs(shift - shift.mean(axis=0)).max()) > PLACE_TOL:
            stop("the Hessian of %s/%s is not at the last geometry of %s." % (folder, freq, step))
        wn = b.block_wavenumbers(np, Hc, Mc, MOVING)
        want = 1 if x == "ts" else 0
        if int((wn < 0).sum()) != want:
            stop("the counted list of %s/%s holds %d imaginary value(s), not %d as AMENDMENT 1 has the control." % (folder, freq, int((wn < 0).sum()), want))
        C[x] = dict(folder=folder, step=step, freq=freq, word=word, X=X[:NSUB], G=eg[0][:NSUB], H=Hc, M=Mc, wn=wn,
                    E=dict((lv, plain(os.path.join(base, step, "sp_%s_di" % lv))) for lv in ("sv", "tz")),
                    ctl=dict((lv, d56.read_run(M, os.path.join(base, step, "sp_%s_di" % lv), "ctl")) for lv in ("sv", "tz")))
    B_ctl = {}
    for lv in ("sv", "tz"):
        if C["ts"]["E"][lv]["status"] != "measured" or C["rirc"]["E"][lv]["status"] != "measured":
            stop("a committed single point of the control at its TS or R_IRC is not measured.")
        B_ctl[lv] = (C["ts"]["E"][lv]["E"] - C["rirc"]["E"][lv]["E"]) * H2K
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

    # ---- gate: R62.1's values, from the committed result of round 1's first part
    r1a = rd(os.path.join(S6, R1A))
    frame_sv = {}
    for tag, name in designs:
        mm = re.search(r"^\s+%s\s+(-?\d+\.\d{4})\s+(-?\d+\.\d{4})\s+[-+]\d+\.\d{4}\s" % re.escape(name), r1a, re.M)
        if mm:
            frame_sv[name] = float(mm.group(2))
    if any(name in FRAME_TZ and name not in frame_sv for tag, name in designs):
        stop("%s cannot be read for R62.1's values." % R1A)
    if "-4.1278, -8.0348 and -12.6004 kcal/mol at def2-TZVPD" not in " ".join(rd(a.prereg).split()):
        stop("the text does not hold R62.6's values at def2-TZVPD as this reader has them.")

    # ---- gate: echoes; and each leg is one input with the charges' line and the same input without it, on the same atoms
    runs = [l.split("\t") for l in F["RUNS.tsv"].split("\n")[1:] if l]
    for r in runs:
        d = os.path.join(D, r[0])
        if a1.echo_ok(d) is False:
            stop("%s/job.out does not echo the committed job.inp beside it." % r[0])
    for tag, name in designs:
        for x, folder, step, freq, word in CONTROL:
            for lv in ("sv", "tz"):
                own, mine = "%s/%s/sp_%s_di" % (folder, step, lv), "G_%s_%s/sp_%s_di" % (tag, x, lv)
                for f in ("job.inp", "substrate.xyz"):
                    if own + "/" + f not in tracked:
                        stop("%s/%s is not committed." % (own, f))
                if a1.echo_ok(os.path.join(S6, own)) is not True:
                    stop("%s/job.out does not echo the committed job.inp beside it." % own)
                if [l for l in F[mine + "/job.inp"].split("\n") if l.strip() != '%pointcharges "pc.pc"'] != rd(os.path.join(S6, own, "job.inp")).split("\n"):
                    stop("d62g/%s/job.inp is not the input of %s with the charges' line added and nothing else." % (mine, own))
                if F[mine + "/substrate.xyz"].split("\n")[2:2 + NSUB] != rd(os.path.join(S6, own, "substrate.xyz")).split("\n")[2:2 + NSUB]:
                    stop("d62g/%s/substrate.xyz does not hold the 24 atom lines of %s." % (mine, own))
            if a1.xyz_file(os.path.join(D, "G_%s_%s" % (tag, x), "combined.xyz"))[2][:NSUB] != a1.xyz_file(os.path.join(S6, folder, step, "job.xyz"))[2][:NSUB]:
                stop("d62g/G_%s_%s/combined.xyz does not hold the 24 atom lines of %s/%s/job.xyz." % (tag, x, folder, step))

    # ---- readings
    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    els, XR, _ = a1.xyz_file(os.path.join(S6, "frame_42436", "reactant_qm.xyz"))
    if [e[0] for e in els] != [n[0] for n in w4.NAMES]:
        stop("the frame's atoms are not in wp4_analyse.py's order.")
    nm = lambda i: els[i][0] + str(i)
    eps, rmin = grid.load_lj(os.path.join(a.res, LJ_PRMS))
    shell = lambda Q, X: float(grid.lj_energy(np.array(Q), np.array(X), eps, rmin).sum())      # kcal/mol, the full term

    def shell_switched(Q, X):
        """the same term with ORCA's force switching between 10 and 12 A (A2.5)"""
        ron, roff = SWITCH
        Rij = 0.5 * (2 * grid.SPHERE_RSTAR + rmin)
        eij = np.sqrt(grid.SPHERE_EPS * eps)
        e = 0.0
        for q in Q:
            for k in range(NSUB):
                r = dist(q, X[k])
                A, Bc = eij[k] * Rij[k] ** 12, 2.0 * eij[k] * Rij[k] ** 6
                if r <= ron:
                    e += A * (r ** -12 - (ron * roff) ** -6) - Bc * (r ** -6 - (ron * roff) ** -3)
                elif r < roff:
                    e += A * roff ** 6 / (roff ** 6 - ron ** 6) * (r ** -6 - roff ** -6) ** 2 - Bc * roff ** 3 / (roff ** 3 - ron ** 3) * (r ** -3 - roff ** -3) ** 2
        return float(e)

    # the control's Hessian over the moving atoms, in Cartesians and mass-weighted
    for x in C:
        Hs = 0.5 * (C[x]["H"] + C[x]["H"].T)[np.ix_(idx, idx)]
        mw = np.repeat(C[x]["M"], 3)[idx] ** 0.5
        ev, U = np.linalg.eigh(Hs / np.outer(mw, mw))
        C[x].update(Hs=Hs, mw=mw, ev=ev, U=U, soft=np.argsort(np.abs(ev))[:3])

    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - DIAGNOSTIC 62 - ROUND 3, PART 2a - RESULT",
         "Each design's charges on the held control's own TS and R_IRC, nothing moving: ddE(control's), f1, and R62.7's prediction", "=" * W, "",
         P("Read by cs6_d62g.py under %s (R62.6, R62.7), %s (A1.5), %s (A2.5) and %s." % (PRE, AMEND1, AMEND2, NOTE)),
         "   results repository at %s" % head[:12]]
    for f in ("cs6_d62g.py", "cs6_d62_prepare3.py", "cs6_d62b.py", "cs6_d62a.py", "cs6_d56.py"):
        L.append("   %-22s sha256 %s" % (f, sha(os.path.join(P2, f))))
    L += ["", P("THE GATES, as they held: the text, the two amendments and the note are the committed ones; the thirteen programs this reader uses are the committed ones; every input of d62g is the file the committed prepare program forms from the committed files; %s says \"T1 and T2 on Ht_ts: THE TS HOLDS\"; B(control, held) formed here from the committed single points is %.4f kcal/mol at def2-SVPD and %.4f at def2-TZVPD, the committed numbers; %s is the committed result (R62.1's values); the Hessian routine reproduces ORCA's list for %s to %.3f cm-1 (limit %.2f); each control Hessian is at the control's last geometry (its 24 places differ from it by one common shift, as ORCA writes a Hessian file), with one imaginary value in the counted list at the TS (%.2f cm-1) and none at R_IRC (lowest %.2f cm-1); every output echoes the input beside it; each single point with the charges is the control's own input at that structure with the charges' line added, on the same 24 atom lines." % (
        seconds[0], B_ctl["sv"], B_ctl["tz"], R1A, HESS_REF, hess_err, HESS_TOL, float(C["ts"]["wn"][0]), float(C["rirc"]["wn"][0]))), "",
        P("THE CONTROL'S STRUCTURES (A1.5): the TS is d62t/Ht_ts and R_IRC is d62h/Hm_rirc. Nothing moves in 2a. In R62.6's words of ddE(control's): \"Nothing has yet answered the charges.\""), "",
        P("HOW R62.7 IS FORMED HERE, where the text leaves the way open. (1) g is ORCA's gradient through QMMM with the spheres, which holds the charges' pull and the shell's, less the control's own last gradient at that structure. (2) H is the control's Hessian block in Cartesians; \"At the TS the one negative mode enters with its sign\", so dE(TS) may come out positive. (3) The \"three softest modes\" are taken as the three of smallest wavenumber in size among the 63 of the counted list (the mass-weighted block); the split of dE over those modes is exact. (4) dE is formed at the working level, the level of the gradient and of the Hessian, and the one dE is set beside ddE(control's) at both levels. These four are Claude's and are named so that a reader can undo them."), "",
        P("THE TEXT'S LIMITS, said beside every prediction (R62.7): \"second order only; H is the control's, not the design's; a soft turning is where it fails first, which is why the softest modes' share is printed. With three designs nothing is fitted.\" By R62.13 nothing here is quoted as a result on a design, and no design is kept or dropped."), "",
        P(LOOK), ""]

    rows, summary = [], []
    for tag, name in designs:
        pc = prep.read_pc(F["G_%s_ts/sp_sv_di/pc.pc" % tag])
        Q = [p for q, p in pc]
        L += ["=" * W, "%s  (%d charges)" % (name, len(pc)), "=" * W, ""]
        # the single points of the design at the two structures, and D56's words over them (R_IRC as its R)
        SP, W4, W5 = {}, {}, {}
        for lv in ("sv", "tz"):
            SP[lv] = dict((x, (d56.read_run(M, os.path.join(D, "G_%s_%s" % (tag, x), "sp_%s_di" % lv), "di"),
                               d56.read_run(M, os.path.join(D, "G_%s_%s" % (tag, x), "sp_%s_mo" % lv), "mo"), C[x]["ctl"][lv])) for x in C)
            st = {"R": "rirc", "TS": "ts"}
            W4[lv] = d56.four_legs(M, dict((s, SP[lv][st[s]][0]) for s in st), dict((s, SP[lv][st[s]][2]) for s in st),
                                   dict((s, [(els[i][0],) + tuple(C[st[s]]["X"][i]) for i in range(NSUB)]) for s in st), pc)
            W5[lv] = d56.fifth_leg(dict((s, SP[lv][st[s]][0]) for s in st), dict((s, SP[lv][st[s]][1]) for s in st))
        leg, dE, sh, sw, mm_e, ok_g = {}, {}, {}, {}, {}, True
        for x, folder, step, freq, word in CONTROL:
            c, g_run, s56 = C[x], "G_%s_%s" % (tag, x), "TS" if x == "ts" else "R"
            d = os.path.join(D, g_run)
            L.append("at %s (%s/%s):" % (word, folder, step))
            sh[x], sw[x] = shell(Q, c["X"]), shell_switched(Q, c["X"])
            near = min((dist(p, c["X"][k]), nm(k), q) for q, p in pc for k in range(NSUB))
            L.append(P("the nearest sphere stands %.3f A from an atom (%s; its charge %+.2f e)." % near, 3))
            # ---- the gradient
            t = rd(os.path.join(d, "job.out")) if os.path.isfile(os.path.join(d, "job.out")) else None
            g = None
            if t is None:
                L.append(P("the gradient run: NOT RUN (no output).", 3))
                rows.append(dict(run=g_run, design=name, kind="gradient", status="NOT RUN"))
            elif "ORCA TERMINATED NORMALLY" not in t:
                L.append(P("the gradient run: ORCA did NOT end normally.", 3))
                rows.append(dict(run=g_run, design=name, kind="gradient", status="NOT MEASURED", note="ORCA did not end normally"))
            else:
                E = re.findall(r"^FINAL SINGLE POINT ENERGY \(QM/MM\)\s+(-?\d+\.\d+)", t, re.M)
                MM = re.findall(r"^FINAL SINGLE POINT ENERGY \(MM\)\s+(-?\d+\.\d+)", t, re.M)
                mm_e[x] = float(MM[-1]) * H2K if MM else None
                eg = engrad_file(os.path.join(d, "job.engrad"))
                pg = printed_gradient(t)
                if eg is None or pg is None:
                    same, said = None, "ORCA's output prints no block \"CARTESIAN GRADIENT (QM/MM)\" to set the file against"
                elif len(pg) != len(eg[0]):
                    same, said = None, "the last block \"CARTESIAN GRADIENT (QM/MM)\" ORCA printed has %d rows and is not set against the file" % len(pg)
                else:
                    worst = max(abs(u - v) for r1, r2 in zip(eg[0], pg) for u, v in zip(r1, r2))
                    same, said = worst <= G_TOL, "the file and the last block \"CARTESIAN GRADIENT (QM/MM)\" ORCA printed differ by %.1e Eh/bohr at most (limit %.0e)" % (worst, G_TOL)
                where = {}
                if eg is not None:
                    for k in range(NSUB):
                        hit = [q for q in range(len(eg[1])) if dist(eg[1][q], c["X"][k]) <= PLACE_TOL]
                        if len(hit) == 1:
                            where[k] = hit[0]
                if eg is None:
                    L.append(P("the gradient run ended normally; job.engrad is not there or cannot be read. g IS NOT FORMED at this structure.", 3))
                    rows.append(dict(run=g_run, design=name, kind="gradient", status="GRADIENT NOT READ", E_Eh=E[-1] if E else "", note="no readable job.engrad"))
                elif same is False:
                    L.append(P("the gradient run ended normally; job.engrad holds %d atom(s); %s. g IS NOT FORMED at this structure." % (len(eg[0]), said), 3))
                    rows.append(dict(run=g_run, design=name, kind="gradient", status="GRADIENT NOT READ", E_Eh=E[-1] if E else "", note="job.engrad and the printed gradient differ"))
                elif any(k not in where for k in MOVING):
                    L.append(P("the gradient run ended normally; job.engrad holds %d atom(s), and %d of the 21 moving atoms are found in it by their places (within %.0e A). g IS NOT FORMED at this structure." % (len(eg[0]), sum(1 for k in MOVING if k in where), PLACE_TOL), 3))
                    rows.append(dict(run=g_run, design=name, kind="gradient", status="GRADIENT NOT READ", E_Eh=E[-1] if E else "", note="job.engrad holds %d atoms; not all moving atoms found" % len(eg[0])))
                else:
                    gd = np.array([eg[0][where[k]] for k in MOVING]).ravel()
                    gc = np.array([c["G"][k] for k in MOVING]).ravel()
                    g = gd - gc
                    L.append(P("the gradient run ended normally; job.engrad holds %d atom(s); %s; the 21 moving atoms are found in it by their places (within %.0e A)%s. With the charges the largest Cartesian component on a moving atom is %.2e Eh/bohr; the control's own last gradient there has %.2e (the text: \"zero within its convergence\"); g, the difference, has %.2e, and its length over the 63 components is %.4e Eh/bohr." % (
                        len(eg[0]), said, PLACE_TOL, "" if not all(k in where for k in ANCHORS) else ", and the three anchors too", float(np.abs(gd).max()), float(np.abs(gc).max()), float(np.abs(g).max()), float(np.linalg.norm(g))), 3))
                    rows.append(dict(run=g_run, design=name, kind="gradient", status="measured", E_Eh=E[-1] if E else "", note="job.engrad holds %d atoms" % len(eg[0])))
            if g is None:
                ok_g = False
            else:
                step_x = -np.linalg.solve(c["Hs"], g)                    # bohr
                dE[x] = 0.5 * float(g @ step_x) * H2K                    # -(1/2) g H^-1 g, kcal/mol
                per = np.linalg.norm(step_x.reshape(-1, 3), axis=1) * BOHR
                proj = c["U"].T @ (g / c["mw"])
                part = -0.5 * proj ** 2 / c["ev"] * H2K
                if abs(float(part.sum()) - dE[x]) > 1e-6 * max(1.0, abs(dE[x])):
                    stop("%s: the split of dE over the modes does not add up to dE (%.6f against %.6f)." % (g_run, float(part.sum()), dE[x]))
                soft = c["soft"]
                wn_all = np.sign(c["ev"]) * np.sqrt(np.abs(c["ev"])) * b.WAVE
                L.append(P("R62.7 at this structure: dE = -(1/2) g H^-1 g = %+.4f kcal/mol. The predicted displacement -H^-1 g of the 21 moving atoms: RMS %.4f A; the largest %.4f A (%s). The three softest modes of the control's counted list (%s cm-1) give %+.4f kcal/mol of dE, %s." % (
                    dE[x], float((per ** 2).mean() ** 0.5), float(per.max()), nm(MOVING[int(per.argmax())]),
                    ", ".join("%.2f" % float(wn_all[k]) for k in soft), float(part[soft].sum()),
                    "a share of %.1f %%" % (100.0 * float(part[soft].sum()) / dE[x]) if abs(dE[x]) > 1e-9 else "dE being zero"), 3))
                if x == "ts":
                    neg = int(np.argmin(c["ev"]))
                    L.append(P("the one negative mode (%.2f cm-1) gives %+.4f kcal/mol of dE: it enters with its sign.%s" % (
                        float(wn_all[neg]), float(part[neg]), " It is one of the three softest." if neg in list(soft) else " It is not one of the three softest."), 3))
                rows.append(dict(run=g_run + " dE", design=name, kind="second order", status="formed", note="dE %+.4f kcal/mol; RMS displacement %.4f A; largest %.4f A (%s); three softest modes %+.4f kcal/mol" % (
                    dE[x], float((per ** 2).mean() ** 0.5), float(per.max()), nm(MOVING[int(per.argmax())]), float(part[soft].sum()))))
            # ---- the single points and the leg
            leg[x] = {}
            for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
                di, mo, c0 = SP[lv][x]
                z = W4[lv][1][s56]
                v, wd = W5[lv][1][s56]
                for form, r in (("di", di), ("mo", mo)):
                    rows.append(dict(run="%s/sp_%s_%s" % (g_run, lv, form), design=name, kind="single point", status=r["status"], E_Eh="" if r.get("E") is None else "%.10f" % r["E"],
                                     stability_last=(r.get("stab") or {}).get("last") or "", note="; ".join(r.get("why") or [])))
                L.append(P("%s: the dianion with the charges %s, the monoanion with them %s, the control's own dianion there %s. Flags of the four legs: %s%s.%s Detachment energy %s, the monoanion's last analysis %s: %s." % (
                    lvn, di["status"], mo["status"], c0["status"], "; ".join(z["flags"]) or "none", ("; withheld: " + "; ".join(z["held"])) if z["held"] else "",
                    "" if z["rise"] is None else " Loewdin rise %+.4f e, dipole %s of the control's, gap %s." % (z["rise"], "not formed" if z["ratio"] is None else "%.2f" % z["ratio"], "withheld" if not z["gap_read"] else "%.4f eV" % z["gap"]),
                    "not formed" if v is None else "%+.4f eV" % v, (mo.get("stab") or {}).get("last") or "not read", wd), 3))
                if di["status"] == "measured" and c0["status"] == "measured":
                    leg[x][lv] = (di["E"] - c0["E"]) * H2K + sh[x]
                    L.append(P("the leg at %s: the dianion with the charges less the control's own, %+.4f kcal/mol, and the shell, %+.4f: %+.4f kcal/mol." % (lvn, (di["E"] - c0["E"]) * H2K, sh[x], leg[x][lv]), 6))
                else:
                    L.append(P("the leg at %s: NOT FORMED (a single point is not measured)." % lvn, 6))
            L.append(P("the shell at this structure (the Lennard-Jones energy of the spheres with the 24 atoms): %+.4f kcal/mol as the full term, which the legs carry (A2.5: \"The shell stays the full term\"); %+.4f with ORCA's switch between 10 and 12 A.%s" % (
                sh[x], sw[x], "" if mm_e.get(x) is None else " ORCA's own (MM) energy in the gradient run: %+.4f kcal/mol; only its difference between the two structures is set beside the shell's, since the spheres stand at the same places in both." % mm_e[x]), 3))
            L.append("")
        # ---- the design's numbers
        L.append("over the two structures:")
        if mm_e.get("ts") is not None and mm_e.get("rirc") is not None:
            dfull, dsw, dor = sh["ts"] - sh["rirc"], sw["ts"] - sw["rirc"], mm_e["ts"] - mm_e["rirc"]
            L.append(P("the shell, TS less R_IRC: %+.4f kcal/mol as the full term; %+.4f with ORCA's switch; ORCA's own (MM) energies differ by %+.4f. The switched term and ORCA's differ by %.4f; the full term and ORCA's by %.4f." % (
                dfull, dsw, dor, abs(dsw - dor), abs(dfull - dor)), 3))
        else:
            L.append(P("the shell, TS less R_IRC: %+.4f kcal/mol as the full term; %+.4f with ORCA's switch. ORCA's own (MM) energies were not read at both structures." % (sh["ts"] - sh["rirc"], sw["ts"] - sw["rirc"]), 3))
        got = {}
        for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
            fr = frame_sv.get(name) if lv == "sv" else FRAME_TZ.get(name)
            L.append(P("D56's words at %s over the two structures, R_IRC read as its R (section 4 (e)): the four legs %s; the detachment energy %s." % (lvn, W4[lv][0], W5[lv][0]), 3))
            if lv not in leg["ts"] or lv not in leg["rirc"]:
                L.append(P("R62.6 at %s: ddE(control's) NOT FORMED (a leg is missing)." % lvn, 3))
                continue
            dd = leg["ts"][lv] - leg["rirc"][lv]
            f1 = None if not fr else dd / fr
            beside = "" if W4[lv][0] == "RELIABLE" and W5[lv][0] == "PASSED" else " D56's words above stand beside this number."
            L.append(P("R62.6 at %s: the TS leg %+.4f, the R_IRC leg %+.4f; ddE(control's) = the TS leg less the R_IRC leg = %+.4f kcal/mol. ddE(frame) = %s; f1 = ddE(control's) / ddE(frame) = %s.%s" % (
                lvn, leg["ts"][lv], leg["rirc"][lv], dd, "not given for this design" if fr is None else "%+.4f" % fr, "not formed" if f1 is None else "%.4f" % f1, beside), 3))
            rows.append(dict(run="%s ddE(control's) %s" % (name, lvn), design=name, kind="lowering", status="formed", note="TS leg %+.4f; R_IRC leg %+.4f; ddE(control's) %+.4f; ddE(frame) %s; f1 %s; four legs %s; detachment %s" % (
                leg["ts"][lv], leg["rirc"][lv], dd, "none" if fr is None else "%+.4f" % fr, "not formed" if f1 is None else "%.4f" % f1, W4[lv][0], W5[lv][0])))
            got[lv] = (dd, fr, f1)
        if ok_g and "ts" in dE and "rirc" in dE:
            L.append(P("R62.7, THE PREDICTION: dE(TS) = %+.4f, dE(R_IRC) = %+.4f kcal/mol; dE(TS) - dE(R_IRC) = %+.4f." % (dE["ts"], dE["rirc"], dE["ts"] - dE["rirc"]), 3))
            for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
                if lv not in got:
                    L.append(P("at %s: NOT FORMED (ddE(control's) is missing)." % lvn, 6))
                    continue
                dd, fr, f1 = got[lv]
                pred = dd + dE["ts"] - dE["rirc"]
                f2 = pred / dd if abs(dd) > 1e-9 else None
                L.append(P("at %s: predicted ddE(relaxed) = ddE(control's) + dE(TS) - dE(R_IRC) = %+.4f kcal/mol; predicted f2 = %s." % (lvn, pred, "not formed" if f2 is None else "%.4f" % f2), 6))
                rows.append(dict(run="%s prediction %s" % (name, lvn), design=name, kind="prediction", status="formed", note="dE(TS) %+.4f; dE(R_IRC) %+.4f; predicted ddE(relaxed) %+.4f; predicted f2 %s" % (
                    dE["ts"], dE["rirc"], pred, "not formed" if f2 is None else "%.4f" % f2)))
            w = "PREDICTION FORMED" if got else "PREDICTION NOT FORMED: dE at both structures, no ddE(control's)"
            sv = got.get("sv")
            summary.append("%s: %s" % (name, "ddE(control's) %+.4f kcal/mol at def2-SVPD, f1 %s; dE(TS) %+.4f, dE(R_IRC) %+.4f; predicted ddE(relaxed) %+.4f, predicted f2 %s." % (
                sv[0], "not formed" if sv[2] is None else "%.4f" % sv[2], dE["ts"], dE["rirc"], sv[0] + dE["ts"] - dE["rirc"],
                "not formed" if abs(sv[0]) <= 1e-9 else "%.4f" % ((sv[0] + dE["ts"] - dE["rirc"]) / sv[0])) if sv else "ddE(control's) at def2-SVPD NOT FORMED; dE(TS) %+.4f, dE(R_IRC) %+.4f." % (dE["ts"], dE["rirc"])))
        else:
            w = "PREDICTION NOT FORMED"
            L.append(P("R62.7, THE PREDICTION: NOT FORMED for this design: g could not be formed at both structures.%s" % (
                "" if not dE else " " + "; ".join("dE(%s) = %+.4f kcal/mol" % ("TS" if k == "ts" else "R_IRC", v) for k, v in sorted(dE.items())) + "."), 3))
            sv = got.get("sv")
            summary.append("%s: PREDICTION NOT FORMED%s." % (name, "" if not sv else "; ddE(control's) %+.4f kcal/mol at def2-SVPD, f1 %s" % (sv[0], "not formed" if sv[2] is None else "%.4f" % sv[2])))
        L += [P("R62.7, WORD: %s" % w, 3), ""]

    L += ["=" * W, "IN ONE PARAGRAPH", "=" * W, "",
          P(" ".join(summary) + " These are predictions and legs at the control's own structures; by R62.13 nothing here is quoted as a result on a design. After round 3 the text sets each prediction against what was measured (R62.7), and the predicted displacement against section 4's."), ""]
    cols = ["run", "design", "kind", "status", "E_Eh", "stability_last", "note"]
    for p, text in ((a.result, "\n".join(L) + "\n"), (a.tsv, "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows))):
        if os.path.exists(p):
            stop("%s exists already; a result is written once." % p)
    for p, text in ((a.result, "\n".join(L) + "\n"), (a.tsv, "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows))):
        with open(p, "w") as f:
            f.write(text)
    print("\n".join(L))


if __name__ == "__main__":
    main()
